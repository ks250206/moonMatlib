///|
/// Cyclic Voltammetry (CV) analysis: redox peak extraction, temperature-dependent
/// Randles-Sevcik diffusion fitting, Dunn capacitive/diffusive deconvolution, and power-law b-value.

///|
/// Single cyclic voltammogram trace `(potential_v, current_a)` recorded at `scan_rate_v_s` (V/s).
#derive(Debug)
pub(all) struct CvScan {
  potential_v : Array[Double]
  current_a : Array[Double]
  scan_rate_v_s : Double
}

///|
/// Constructs a validated `CvScan`.
pub fn CvScan::new(
  potential_v : Array[Double],
  current_a : Array[Double],
  scan_rate_v_s : Double,
) -> CvScan raise ElectrochemError {
  let n = potential_v.length()
  if n < 3 || n != current_a.length() {
    raise InvalidData(
      "CvScan requires at least 3 points with matching potential_v and current_a lengths",
    )
  }
  validate_finite_array(potential_v, "potential_v")
  validate_finite_array(current_a, "current_a")
  validate_positive_finite(scan_rate_v_s, "scan_rate_v_s")
  {
    potential_v: potential_v.copy(),
    current_a: current_a.copy(),
    scan_rate_v_s,
  }
}

///|
/// Anodic and cathodic redox peak parameters extracted from a cyclic voltammogram.
#derive(Eq, Debug)
pub(all) struct CvPeakAnalysis {
  e_pa_v : Double
  i_pa_a : Double
  e_pc_v : Double
  i_pc_a : Double
  delta_ep_v : Double
  e_half_v : Double
  peak_current_ratio : Double
}

///|
/// Result of Randles-Sevcik linear regression (`I_p` vs `sqrt(nu)`).
#derive(Eq, Debug)
pub(all) struct RandlesSevcikResult {
  diffusion_cm2_s : Double
  slope_a_sqrt_s_v : Double
  intercept_a : Double
  r_squared : Double
}

///|
/// Result of Dunn capacitive/diffusive current deconvolution (`i / sqrt(nu) = k1 * sqrt(nu) + k2`).
#derive(Debug)
pub(all) struct DunnAnalysisResult {
  potential_v : Double
  k1_capacitive : Double
  k2_diffusive : Double
  capacitive_fractions : Array[Double]
  r_squared : Double
}

///|
/// Extracts anodic (maximum current) and cathodic (minimum current) peaks from a CV scan,
/// computing peak-to-peak separation `Delta E_p = E_pa - E_pc`, half-wave potential
/// `E_1/2 = (E_pa + E_pc) / 2`, and absolute peak current ratio `|i_pa / i_pc|`.
///
/// Peak detection locates the global maximum current (`e_pa_v`, `i_pa_a`) and global
/// minimum current (`e_pc_v`, `i_pc_a`) across the scan, corresponding to the dominant
/// anodic (forward) and cathodic (reverse) redox peaks of a single-couple cyclic
/// voltammogram. Capacitive baseline currents are not subtracted prior to computing
/// `peak_current_ratio`; for multi-couple scans or sloped non-Faradaic backgrounds,
/// window around the redox couple of interest and subtract the baseline first.
pub fn analyze_cv_peaks(scan : CvScan) -> CvPeakAnalysis raise ElectrochemError {
  let n = scan.potential_v.length()
  if n < 3 || n != scan.current_a.length() {
    raise InvalidData(
      "CvScan requires at least 3 points with matching potential_v and current_a lengths",
    )
  }
  validate_finite_array(scan.potential_v, "potential_v")
  validate_finite_array(scan.current_a, "current_a")
  validate_positive_finite(scan.scan_rate_v_s, "scan_rate_v_s")
  let mut idx_pa = 0
  let mut idx_pc = 0
  let mut max_i = scan.current_a[0]
  let mut min_i = scan.current_a[0]
  for i = 1; i < n; i = i + 1 {
    let cur = scan.current_a[i]
    if cur > max_i {
      max_i = cur
      idx_pa = i
    }
    if cur < min_i {
      min_i = cur
      idx_pc = i
    }
  }
  if min_i.abs() <= 1.0e-30 {
    raise InvalidData(
      "cathodic peak current is zero; cannot compute peak_current_ratio",
    )
  }
  let e_pa_v = scan.potential_v[idx_pa]
  let e_pc_v = scan.potential_v[idx_pc]
  let delta_ep_v = e_pa_v - e_pc_v
  let e_half_v = 0.5 * (e_pa_v + e_pc_v)
  let peak_current_ratio = (max_i / min_i).abs()
  {
    e_pa_v,
    i_pa_a: max_i,
    e_pc_v,
    i_pc_a: min_i,
    delta_ep_v,
    e_half_v,
    peak_current_ratio,
  }
}

///|
/// Fits the exact temperature-dependent Randles-Sevcik equation:
/// `I_p = 0.4463 * n * F * A * C * sqrt(n * F * nu * D / (R * T))`
/// via linear regression of `peak_currents_a` against `sqrt(scan_rates_v_s)`.
///
/// At `temp_k = 298.15 K`, `0.4463 * F^(3/2) / sqrt(R * T) = 2.6865e5 C mol^-1 V^(-1/2)`.
/// Accepts either anodic (positive) or cathodic (negative) peak currents.
pub fn fit_randles_sevcik(
  scan_rates_v_s : Array[Double],
  peak_currents_a : Array[Double],
  n_electrons : Double,
  area_cm2 : Double,
  conc_mol_cm3 : Double,
  temp_k~ : Double = 298.15,
) -> RandlesSevcikResult raise ElectrochemError {
  let n = scan_rates_v_s.length()
  if n < 2 || n != peak_currents_a.length() {
    raise InvalidData(
      "fit_randles_sevcik requires at least 2 matching (scan_rate, peak_current) pairs",
    )
  }
  validate_finite_array(scan_rates_v_s, "scan_rates_v_s")
  validate_finite_array(peak_currents_a, "peak_currents_a")
  validate_positive_finite(n_electrons, "n_electrons")
  validate_positive_finite(area_cm2, "area_cm2")
  validate_positive_finite(conc_mol_cm3, "conc_mol_cm3")
  validate_positive_finite(temp_k, "temp_k")
  let sqrt_nu = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    if scan_rates_v_s[i] <= 0.0 {
      raise InvalidData("all scan_rates_v_s must be strictly positive")
    }
    sqrt_nu[i] = scan_rates_v_s[i].sqrt()
  }
  let (slope, intercept, r_squared) = ols_linear_fit(sqrt_nu, peak_currents_a)
  let prefactor = 0.4463 *
    n_electrons *
    FARADAY_C_MOL *
    area_cm2 *
    conc_mol_cm3 *
    (n_electrons * FARADAY_C_MOL / (GAS_CONST_J_MOL_K * temp_k)).sqrt()
  let ratio = slope / prefactor
  let diffusion_cm2_s = ratio * ratio
  {
    diffusion_cm2_s,
    slope_a_sqrt_s_v: slope,
    intercept_a: intercept,
    r_squared,
  }
}

///|
/// Dunn capacitive/diffusive charge-storage deconvolution at a fixed potential `potential_v`:
/// `i(V) = k1 * nu + k2 * sqrt(nu)`  <=>  `i(V) / sqrt(nu) = k1 * sqrt(nu) + k2`.
///
/// Returns `(k1_capacitive, k2_diffusive)` and the capacitive current fraction
/// `k1 * nu / (k1 * nu + k2 * sqrt(nu))` (clamped to `[0, 1]`) at each scan rate.
pub fn dunn_capacitive_analysis(
  scan_rates_v_s : Array[Double],
  currents_at_v : Array[Double],
  potential_v : Double,
) -> DunnAnalysisResult raise ElectrochemError {
  let n = scan_rates_v_s.length()
  if n < 2 || n != currents_at_v.length() {
    raise InvalidData(
      "dunn_capacitive_analysis requires at least 2 matching (scan_rate, current) pairs",
    )
  }
  if !is_finite(potential_v) {
    raise InvalidParameter("potential_v must be finite")
  }
  validate_finite_array(scan_rates_v_s, "scan_rates_v_s")
  validate_finite_array(currents_at_v, "currents_at_v")
  let xs = Array::make(n, 0.0)
  let ys = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let nu = scan_rates_v_s[i]
    if nu <= 0.0 {
      raise InvalidData("all scan_rates_v_s must be strictly positive")
    }
    let s = nu.sqrt()
    xs[i] = s
    ys[i] = currents_at_v[i] / s
  }
  let (k1, k2, r_squared) = ols_linear_fit(xs, ys)
  let fractions = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let i_cap = k1 * scan_rates_v_s[i]
    let i_diff = k2 * xs[i]
    let i_tot = i_cap + i_diff
    let frac = if i_tot.abs() <= 1.0e-30 {
      0.0
    } else {
      let raw = i_cap / i_tot
      if raw < 0.0 {
        0.0
      } else if raw > 1.0 {
        1.0
      } else {
        raw
      }
    }
    fractions[i] = frac
  }
  {
    potential_v,
    k1_capacitive: k1,
    k2_diffusive: k2,
    capacitive_fractions: fractions,
    r_squared,
  }
}

///|
/// Computes the power-law kinetic exponent `b` from `|i| = a * nu^b`
/// (`log|i| = b * log(nu) + log(a)`), returning `(b, r_squared)`.
/// `b ~ 0.5` indicates semi-infinite diffusion control; `b ~ 1.0` indicates capacitive/surface control.
pub fn power_law_b_value(
  scan_rates_v_s : Array[Double],
  peak_currents : Array[Double],
) -> (Double, Double) raise ElectrochemError {
  let n = scan_rates_v_s.length()
  if n < 2 || n != peak_currents.length() {
    raise InvalidData(
      "power_law_b_value requires at least 2 matching (scan_rate, peak_current) pairs",
    )
  }
  validate_finite_array(scan_rates_v_s, "scan_rates_v_s")
  validate_finite_array(peak_currents, "peak_currents")
  let log_nu = Array::make(n, 0.0)
  let log_i = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    if scan_rates_v_s[i] <= 0.0 {
      raise InvalidData("all scan_rates_v_s must be strictly positive")
    }
    let abs_i = peak_currents[i].abs()
    if abs_i <= 0.0 {
      raise InvalidData(
        "all peak_currents must be non-zero for power-law log fitting",
      )
    }
    log_nu[i] = @math.ln(scan_rates_v_s[i])
    log_i[i] = @math.ln(abs_i)
  }
  let (b, _intercept, r_squared) = ols_linear_fit(log_nu, log_i)
  (b, r_squared)
}
