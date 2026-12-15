///|
/// Pure MoonBit Thermal Analysis package (`ks250206/moonMatlib/thermal`):
/// - TGA & DTG: Savitzky-Golay derivative thermogravimetry, multi-step decomposition detection,
///   ISO 11358 / ASTM E2550 extrapolated onset/endset, step mass loss, and residual mass.
/// - DSC / DTA: ASTM E1356 / ISO 11357 glass transition (T_g midpoint, onset, endset, Delta C_p),
///   melting/crystallization peak enthalpy with linear or iterative sigmoidal baselines, and crystallinity.
/// - Non-isothermal kinetics: Kissinger (1957), Ozawa-Flynn-Wall (OFW), and Kissinger-Akahira-Sunose (KAS)
///   isoconversional activation energy analyses.

///|
/// Exact SI 2019 molar gas constant `R` in `J / (mol * K)`.
pub const GAS_CONST_J_MOL_K : Double = 8.314462618

///|
/// Offset from Celsius to Kelvin (`T_K = T_C + 273.15`).
const CELSIUS_TO_KELVIN : Double = 273.15

///|
/// Errors raised by thermal curve validation, preprocessing, and physical analysis.
#derive(Eq, Debug)
pub(all) suberror ThermalError {
  InvalidCurve(String)
  InvalidParameter(String)
  AnalysisFailed(String)
}

///|
/// Thermogravimetric Analysis (TGA) curve stored in strictly ascending temperature order.
/// `mass_pct` is sample mass expressed as a percentage of initial mass (`%`),
/// and `heating_rate_k_min` is the constant heating rate `beta` in `K/min`.
#derive(Debug)
pub(all) struct TgaCurve {
  temp_c : Array[Double]
  mass_pct : Array[Double]
  heating_rate_k_min : Double
}

///|
/// A single detected thermal decomposition / mass-loss step from TGA/DTG analysis.
#derive(Eq, Debug)
pub(all) struct TgaStep {
  onset_c : Double
  peak_dtg_c : Double
  endset_c : Double
  mass_loss_pct : Double
  max_dtg_pct_per_c : Double
}

///|
/// Complete TGA/DTG analysis summary.
/// `dtg_pct_per_c` is the mass-loss rate `-dm/dT` in `%/°C` (positive for mass loss).
#derive(Debug)
pub(all) struct TgaAnalysis {
  dtg_pct_per_c : Array[Double]
  steps : Array[TgaStep]
  total_mass_loss_pct : Double
  residual_mass_pct : Double
}

///|
/// Differential Scanning Calorimetry (DSC) curve stored in strictly ascending temperature order.
/// `heat_flow_mw_mg` is specific heat flow in `mW/mg` (= `W/g` = `J/(g*s)`),
/// `heating_rate_k_min` is the scan rate `beta` in `K/min`, and `endo_up` indicates whether
/// positive heat flow corresponds to endothermic processes (`true`) or exothermic (`false`).
#derive(Debug)
pub(all) struct DscCurve {
  temp_c : Array[Double]
  heat_flow_mw_mg : Array[Double]
  heating_rate_k_min : Double
  endo_up : Bool
}

///|
/// Glass transition analysis result following ASTM E1356 / ISO 11357-2.
#derive(Eq, Debug)
pub(all) struct GlassTransitionResult {
  tg_midpoint_c : Double
  tg_onset_c : Double
  tg_endset_c : Double
  delta_cp_j_g_k : Double
}

///|
/// Melting or crystallization DSC peak analysis result following ASTM E793 / ISO 11357-3.
/// `enthalpy_j_g` is positive for endothermic transitions (melting) and negative for exothermic
/// transitions (crystallization). `baseline` has the same length as `curve.temp_c`, matching the
/// linear or sigmoidal baseline inside `[t_start_c, t_end_c]` in the curve's original sign convention
/// and the curve heat flow outside the integration window.
#derive(Debug)
pub(all) struct DscPeakResult {
  onset_c : Double
  peak_c : Double
  endset_c : Double
  enthalpy_j_g : Double
  is_endothermic : Bool
  baseline : Array[Double]
}

///|
/// Result of Kissinger (1957) non-isothermal activation energy regression:
/// `ln(beta / T_p^2) = ln(A * R / E_a) - (E_a / R) * (1 / T_p)`.
#derive(Eq, Debug)
pub(all) struct KissingerResult {
  activation_energy_kj_mol : Double
  ea_esd_kj_mol : Double
  pre_exponential_min1 : Double
  slope : Double
  intercept : Double
  r_squared : Double
}

///|
/// Result of multi-heating-rate isoconversional analysis comparing
/// Ozawa-Flynn-Wall (OFW) and Kissinger-Akahira-Sunose (KAS) apparent activation energies.
#derive(Debug)
pub(all) struct IsoconversionalResult {
  alpha : Array[Double]
  ea_ofw_kj_mol : Array[Double]
  ea_kas_kj_mol : Array[Double]
  r2_ofw : Array[Double]
  r2_kas : Array[Double]
}

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// Validates that a thermal curve represents a heating scan with strictly ascending
/// temperature (`temp_c[i] > temp_c[i - 1]`), finite matching arrays, and a positive
/// finite `heating_rate_k_min`.
fn validate_heating_curve(
  temp_c : Array[Double],
  values : Array[Double],
  heating_rate_k_min : Double,
  curve_name : String,
  value_name : String,
) -> Unit raise ThermalError {
  let n = temp_c.length()
  if n < 2 || n != values.length() {
    raise InvalidCurve(
      "\{curve_name} requires at least 2 points with matching temp_c and \{value_name} lengths",
    )
  }
  if !is_finite(heating_rate_k_min) || heating_rate_k_min <= 0.0 {
    raise InvalidParameter(
      "heating_rate_k_min must be positive and finite (heating scan expected)",
    )
  }
  for i = 0; i < n; i = i + 1 {
    let t = temp_c[i]
    let v = values[i]
    if !is_finite(t) || !is_finite(v) {
      raise InvalidCurve(
        "non-finite temp_c or \{value_name} value at index \{i}",
      )
    }
    if i > 0 && t <= temp_c[i - 1] {
      raise InvalidCurve(
        "\{curve_name} expects a heating scan with strictly ascending temp_c (cooling or non-ascending step at index \{i})",
      )
    }
  }
}

///|
/// Validates a heating scan allowing consecutive duplicate temperatures (e.g.
/// slow ramps or quantized logger resolution), rejects strictly decreasing
/// cooling steps (`temp_c[i] < temp_c[i - 1]`), and collapses consecutive
/// identical temperatures by averaging their corresponding signal values.
fn normalize_heating_curve(
  temp_c : Array[Double],
  values : Array[Double],
  heating_rate_k_min : Double,
  curve_name : String,
  value_name : String,
) -> (Array[Double], Array[Double]) raise ThermalError {
  let n = temp_c.length()
  if n < 2 || n != values.length() {
    raise InvalidCurve(
      "\{curve_name} requires at least 2 points with matching temp_c and \{value_name} lengths",
    )
  }
  if !is_finite(heating_rate_k_min) || heating_rate_k_min <= 0.0 {
    raise InvalidParameter(
      "heating_rate_k_min must be positive and finite (heating scan expected)",
    )
  }
  for i = 0; i < n; i = i + 1 {
    let t = temp_c[i]
    let v = values[i]
    if !is_finite(t) || !is_finite(v) {
      raise InvalidCurve(
        "non-finite temp_c or \{value_name} value at index \{i}",
      )
    }
    if i > 0 && t < temp_c[i - 1] {
      raise InvalidCurve(
        "\{curve_name} expects a heating scan with non-decreasing temp_c (cooling step at index \{i})",
      )
    }
  }
  let out_t : Array[Double] = []
  let out_v : Array[Double] = []
  let mut i = 0
  while i < n {
    let t0 = temp_c[i]
    let mut sum_v = values[i]
    let mut cnt = 1
    let mut j = i + 1
    while j < n && temp_c[j] == t0 {
      sum_v = sum_v + values[j]
      cnt = cnt + 1
      j = j + 1
    }
    out_t.push(t0)
    out_v.push(sum_v / cnt.to_double())
    i = j
  }
  if out_t.length() < 2 {
    raise InvalidCurve(
      "\{curve_name} requires at least 2 distinct ascending temperatures",
    )
  }
  (out_t, out_v)
}

///|
/// Constructs a validated `TgaCurve` for a heating scan from non-decreasing
/// temperature (`°C`) and mass (`%`) arrays. Consecutive duplicate temperatures
/// are merged by averaging `mass_pct`; cooling steps (`temp_c[i] < temp_c[i-1]`)
/// are rejected with `InvalidCurve`.
pub fn TgaCurve::new(
  temp_c : Array[Double],
  mass_pct : Array[Double],
  heating_rate_k_min~ : Double = 10.0,
) -> TgaCurve raise ThermalError {
  let (t_clean, m_clean) = normalize_heating_curve(
    temp_c, mass_pct, heating_rate_k_min, "TgaCurve", "mass_pct",
  )
  { temp_c: t_clean, mass_pct: m_clean, heating_rate_k_min, }
}

///|
/// Constructs a `TgaCurve` from raw sample mass in milligrams (`mass_mg`),
/// normalizing to percentage of `initial_mass_mg` (or `mass_mg[0]` when omitted).
pub fn TgaCurve::from_mass_mg(
  temp_c : Array[Double],
  mass_mg : Array[Double],
  heating_rate_k_min~ : Double = 10.0,
  initial_mass_mg? : Double,
) -> TgaCurve raise ThermalError {
  let n = temp_c.length()
  if n < 2 || n != mass_mg.length() {
    raise InvalidCurve(
      "TgaCurve::from_mass_mg requires at least 2 points with matching lengths",
    )
  }
  let m0 = match initial_mass_mg {
    Some(v) => v
    None => mass_mg[0]
  }
  if !is_finite(m0) || m0 <= 0.0 {
    raise InvalidParameter("initial mass in mg must be positive and finite")
  }
  let mass_pct = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let m = mass_mg[i]
    if !is_finite(m) {
      raise InvalidCurve("non-finite mass_mg value at index \{i}")
    }
    mass_pct[i] = 100.0 * m / m0
  }
  TgaCurve::new(temp_c, mass_pct, heating_rate_k_min~)
}

///|
pub fn TgaCurve::length(self : TgaCurve) -> Int32 {
  self.temp_c.length()
}

///|
/// Constructs a validated `DscCurve` for a heating scan from non-decreasing
/// temperature (`°C`) and specific heat flow (`mW/mg`). Consecutive duplicate
/// temperatures are merged by averaging `heat_flow_mw_mg`; cooling steps
/// (`temp_c[i] < temp_c[i-1]`) are rejected with `InvalidCurve`.
pub fn DscCurve::new(
  temp_c : Array[Double],
  heat_flow_mw_mg : Array[Double],
  heating_rate_k_min~ : Double = 10.0,
  endo_up~ : Bool = true,
) -> DscCurve raise ThermalError {
  let (t_clean, q_clean) = normalize_heating_curve(
    temp_c, heat_flow_mw_mg, heating_rate_k_min, "DscCurve", "heat_flow_mw_mg",
  )
  { temp_c: t_clean, heat_flow_mw_mg: q_clean, heating_rate_k_min, endo_up, }
}

///|
pub fn DscCurve::length(self : DscCurve) -> Int32 {
  self.temp_c.length()
}

///|
/// Three-point Lagrange parabolic vertex refinement for a discrete extremum at `idx`
/// on arbitrary (uniform or non-uniform) strictly ascending `xs`.
fn parabolic_extremum(
  xs : Array[Double],
  ys : Array[Double],
  idx : Int32,
) -> (Double, Double) {
  let n = xs.length()
  if idx <= 0 || idx >= n - 1 {
    return (xs[idx], ys[idx])
  }
  let x0 = xs[idx - 1]
  let x1 = xs[idx]
  let x2 = xs[idx + 1]
  let y0 = ys[idx - 1]
  let y1 = ys[idx]
  let y2 = ys[idx + 1]
  let h0 = x1 - x0
  let h1 = x2 - x1
  let hsum = h0 + h1
  if h0 <= 1.0e-15 || h1 <= 1.0e-15 {
    return (x1, y1)
  }
  let s0 = (y1 - y0) / h0
  let s1 = (y2 - y1) / h1
  let a = (s1 - s0) / hsum
  let b = (h0 * s1 + h1 * s0) / hsum
  if a.abs() <= 1.0e-30 {
    return (x1, y1)
  }
  let u = -b / (2.0 * a)
  if u <= -h0 || u >= h1 {
    return (x1, y1)
  }
  let xv = x1 + u
  let yv = y1 + b * u + a * u * u
  (xv, yv)
}

///|
/// Linear interpolation on strictly ascending `xs`, clamping to endpoint values outside `[xs[0], xs[n-1]]`.
fn interp_linear(xs : Array[Double], ys : Array[Double], x : Double) -> Double {
  let n = xs.length()
  if n == 0 {
    return 0.0
  }
  if x <= xs[0] {
    return ys[0]
  }
  if x >= xs[n - 1] {
    return ys[n - 1]
  }
  let mut lo = 0
  let mut hi = n - 1
  while hi - lo > 1 {
    let mid = lo + (hi - lo) / 2
    if xs[mid] <= x {
      lo = mid
    } else {
      hi = mid
    }
  }
  let dx = xs[hi] - xs[lo]
  if dx <= 1.0e-30 {
    return ys[lo]
  }
  let frac = (x - xs[lo]) / dx
  ys[lo] + frac * (ys[hi] - ys[lo])
}

///|
/// Simple ordinary least-squares line `y = intercept + slope * x` for `n >= 2`.
/// Returns `(intercept, slope)`.
fn fit_line_ols(
  xs : Array[Double],
  ys : Array[Double],
) -> (Double, Double) raise ThermalError {
  let n = xs.length()
  if n < 2 || n != ys.length() {
    raise AnalysisFailed("linear baseline fit requires at least 2 points")
  }
  let nf = n.to_double()
  let mut mx = 0.0
  let mut my = 0.0
  for i = 0; i < n; i = i + 1 {
    mx += xs[i]
    my += ys[i]
  }
  mx /= nf
  my /= nf
  let mut sxx = 0.0
  let mut sxy = 0.0
  for i = 0; i < n; i = i + 1 {
    let dx = xs[i] - mx
    let dy = ys[i] - my
    sxx += dx * dx
    sxy += dx * dy
  }
  if sxx <= 1.0e-30 {
    raise AnalysisFailed("degenerate x range in linear baseline fit")
  }
  let slope = sxy / sxx
  let intercept = my - slope * mx
  (intercept, slope)
}
