///|
/// Pure MoonBit Gas Physisorption & Porosity Analysis package:
/// - BET specific surface area with ISO 9277 / Rouquerol (2007) consistency criteria
/// - Langmuir monolayer surface area
/// - Statistical thickness models (Harkins-Jura & Halsey) and t-plot micropore/external analysis
/// - BJH (Barrett-Joyner-Halenda) mesopore size distribution with film-thinning correction
/// - Dubinin-Radushkevich (DR) micropore volume & characteristic adsorption energy
/// - Gurvich rule total pore volume

///|
/// Avogadro constant [mol^-1] (CODATA 2018 exact).
pub const AVOGADRO : Double = 6.02214076e23

///|
/// Ideal gas molar volume at STP (273.15 K, 1 atm) [cm^3 (STP) / mol].
pub const STP_MOLAR_VOL_CM3 : Double = 22414.0

///|
/// Universal molar gas constant R [J / (mol * K)] (CODATA 2018 exact).
pub const GAS_CONSTANT : Double = 8.31446261815324

///|
const LN_10 : Double = 2.302585092994046

///|
/// Errors raised by isotherm construction, thickness/Kelvin calculations, and sorption models.
#derive(Eq, Debug)
pub(all) suberror SorptionError {
  InvalidIsotherm(String)
  InvalidParameter(String)
  FitFailed(String)
}

///|
/// Adsorbate physical properties for gas physisorption analysis.
/// `Custom(cross_section_nm2, liquid_molar_vol_cm3_mol, surface_tension_n_m, temperature_k)`
/// specifies custom adsorbate parameters.
#derive(Eq, Debug)
pub(all) enum Adsorbate {
  /// N2 at 77.35 K: sigma_m = 0.162 nm^2, V_L = 34.68 cm^3/mol, gamma = 0.00885 N/m.
  Nitrogen77K
  /// Ar at 87.30 K: sigma_m = 0.142 nm^2, V_L = 28.60 cm^3/mol, gamma = 0.01253 N/m.
  Argon87K
  /// CO2 at 273.15 K: sigma_m = 0.170 nm^2, V_L = 47.40 cm^3/mol, gamma = 0.00450 N/m.
  CarbonDioxide273K
  /// Custom adsorbate `(sigma_m [nm^2], V_L [cm^3/mol], gamma [N/m], T [K])`.
  Custom(Double, Double, Double, Double)
}

///|
/// Molecular cross-sectional area sigma_m [nm^2].
pub fn Adsorbate::cross_section_nm2(self : Adsorbate) -> Double {
  match self {
    Nitrogen77K => 0.162
    Argon87K => 0.142
    CarbonDioxide273K => 0.170
    Custom(sigma, _, _, _) => sigma
  }
}

///|
/// Liquid molar volume V_L [cm^3/mol].
pub fn Adsorbate::liquid_molar_vol_cm3_mol(self : Adsorbate) -> Double {
  match self {
    Nitrogen77K => 34.68
    Argon87K => 28.60
    CarbonDioxide273K => 47.40
    Custom(_, vl, _, _) => vl
  }
}

///|
/// Liquid surface tension gamma [N/m].
pub fn Adsorbate::surface_tension_n_m(self : Adsorbate) -> Double {
  match self {
    Nitrogen77K => 0.00885
    Argon87K => 0.01253
    CarbonDioxide273K => 0.00450
    Custom(_, _, gamma, _) => gamma
  }
}

///|
/// Measurement temperature T [K].
pub fn Adsorbate::temperature_k(self : Adsorbate) -> Double {
  match self {
    Nitrogen77K => 77.35
    Argon87K => 87.30
    CarbonDioxide273K => 273.15
    Custom(_, _, _, temp) => temp
  }
}

///|
fn is_finite_positive(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf() && x > 0.0
}

///|
fn is_finite_nonneg(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf() && x >= 0.0
}

///|
fn validate_adsorbate(
  adsorbate : Adsorbate,
) -> (Double, Double, Double, Double) raise SorptionError {
  let sigma = adsorbate.cross_section_nm2()
  let vl = adsorbate.liquid_molar_vol_cm3_mol()
  let gamma = adsorbate.surface_tension_n_m()
  let temp = adsorbate.temperature_k()
  if !is_finite_positive(sigma) ||
    !is_finite_positive(vl) ||
    !is_finite_positive(gamma) ||
    !is_finite_positive(temp) {
    raise InvalidParameter(
      "adsorbate properties (sigma_m, V_L, gamma, T) must be finite and strictly positive",
    )
  }
  (sigma, vl, gamma, temp)
}

///|
/// Measurement branch of a gas physisorption isotherm.
#derive(Eq, Debug)
pub(all) enum IsothermBranch {
  /// Adsorption branch (measured with increasing relative pressure `p / p0`).
  Adsorption
  /// Desorption branch (measured with decreasing relative pressure `p / p0`,
  /// stored normalized in ascending `p / p0` order).
  Desorption
}

///|
/// Physisorption isotherm storing relative pressure `p / p0` (normalized ascending),
/// adsorbed quantity in `mmol / g`, adsorbate properties, and measurement branch.
#derive(Debug)
pub(all) struct Isotherm {
  rel_pressure : Array[Double]
  quantity_mmol_g : Array[Double]
  adsorbate : Adsorbate
  branch : IsothermBranch
}

///|
/// Constructs a validated single-branch `Isotherm` from relative pressure `p / p0`
/// and adsorbed quantity `[mmol/g]`.
///
/// Enforces monotonic relative pressure so mixed adsorption+desorption hysteresis
/// loops are never silently interleaved:
/// - When `branch` is `None` (default), non-decreasing `p / p0` is recorded as
///   `Adsorption`, non-increasing `p / p0` is recorded as `Desorption` (and
///   normalized internally to ascending `p / p0`), and any reversal containing both
///   increases and decreases raises `InvalidIsotherm`.
/// - When `branch` is explicitly specified, `Adsorption` rejects decreases
///   exceeding `monotonic_tol` (`p[i] < run_max - monotonic_tol`, default `1e-4`)
///   and `Desorption` rejects increases exceeding `monotonic_tol`
///   (`p[i] > run_min + monotonic_tol`). Small pressure-transducer jitter within
///   `monotonic_tol` is tolerated cleanly.
///
/// For full adsorption+desorption hysteresis loops, split branches first with
/// `split_isotherm_branches`.
pub fn Isotherm::new(
  rel_pressure : Array[Double],
  quantity_mmol_g : Array[Double],
  adsorbate~ : Adsorbate = Nitrogen77K,
  branch? : IsothermBranch,
  monotonic_tol~ : Double = 1.0e-4,
) -> Isotherm raise SorptionError {
  ignore(validate_adsorbate(adsorbate))
  if !is_finite_nonneg(monotonic_tol) {
    raise InvalidParameter("monotonic_tol must be finite and non-negative")
  }
  let n = rel_pressure.length()
  if n != quantity_mmol_g.length() {
    raise InvalidIsotherm(
      "rel_pressure and quantity_mmol_g must have the same length",
    )
  }
  if n < 2 {
    raise InvalidIsotherm("isotherm requires at least 2 data points")
  }
  let pairs : Array[(Double, Double)] = Array(capacity=n)
  let tol = monotonic_tol
  let mut has_inc = false
  let mut has_dec = false
  let mut run_max = 0.0
  let mut run_min = 0.0
  for i = 0; i < n; i = i + 1 {
    let p = rel_pressure[i]
    let q = quantity_mmol_g[i]
    if p.is_nan() || p.is_inf() || p < 0.0 || p > 1.0 {
      raise InvalidIsotherm(
        "relative pressure values must be finite and within [0, 1]",
      )
    }
    if !is_finite_nonneg(q) {
      raise InvalidIsotherm(
        "adsorbed quantity values must be finite and non-negative",
      )
    }
    if i == 0 {
      run_max = p
      run_min = p
    } else {
      if p > run_min + tol {
        has_inc = true
      }
      if p < run_max - tol {
        has_dec = true
      }
      if p > run_max {
        run_max = p
      }
      if p < run_min {
        run_min = p
      }
    }
    pairs.push((p, q))
  }
  let resolved_branch : IsothermBranch = match branch {
    Some(Adsorption) => {
      if has_dec {
        raise InvalidIsotherm(
          "adsorption isotherm requires non-decreasing relative pressure p/p0; use split_isotherm_branches for mixed loops",
        )
      }
      Adsorption
    }
    Some(Desorption) => {
      if has_inc {
        raise InvalidIsotherm(
          "desorption isotherm requires non-increasing relative pressure p/p0; use split_isotherm_branches for mixed loops",
        )
      }
      Desorption
    }
    None =>
      if has_inc && has_dec {
        raise InvalidIsotherm(
          "non-monotonic relative pressure sequence (mixed adsorption and desorption branches); use split_isotherm_branches to separate branches",
        )
      } else if has_dec {
        Desorption
      } else {
        Adsorption
      }
  }
  if resolved_branch == Desorption {
    pairs.rev_in_place()
  }
  pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  let sorted_p : Array[Double] = Array(capacity=n)
  let sorted_q : Array[Double] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    sorted_p.push(pairs[i].0)
    sorted_q.push(pairs[i].1)
  }
  {
    rel_pressure: sorted_p,
    quantity_mmol_g: sorted_q,
    adsorbate,
    branch: resolved_branch,
  }
}

///|
/// Splits a full physisorption hysteresis loop `(p_rel, uptake)` consisting of an
/// adsorption branch (increasing `p / p0` up to the peak pressure) followed by a
/// desorption branch (decreasing `p / p0` from the peak) into `(adsorption, desorption)`.
///
/// The peak pressure point closes the adsorption branch and starts the desorption
/// branch (if consecutive points share the peak pressure, they are split cleanly
/// between the two branches). Raises `InvalidIsotherm` if either half has fewer
/// than 2 points or fails branch monotonicity.
pub fn split_isotherm_branches(
  p_rel : Array[Double],
  uptake : Array[Double],
  adsorbate~ : Adsorbate = Nitrogen77K,
  monotonic_tol~ : Double = 1.0e-4,
) -> (Isotherm, Isotherm) raise SorptionError {
  ignore(validate_adsorbate(adsorbate))
  let n = p_rel.length()
  if n != uptake.length() {
    raise InvalidIsotherm("p_rel and uptake must have the same length")
  }
  if n < 3 {
    raise InvalidIsotherm(
      "split_isotherm_branches requires at least 3 data points (adsorption + peak + desorption)",
    )
  }
  let mut max_p = -1.0
  for i = 0; i < n; i = i + 1 {
    let p = p_rel[i]
    let q = uptake[i]
    if p.is_nan() || p.is_inf() || p < 0.0 || p > 1.0 {
      raise InvalidIsotherm(
        "relative pressure values must be finite and within [0, 1]",
      )
    }
    if !is_finite_nonneg(q) {
      raise InvalidIsotherm(
        "adsorbed quantity values must be finite and non-negative",
      )
    }
    if p > max_p {
      max_p = p
    }
  }
  let mut peak_first = 0
  while peak_first < n && p_rel[peak_first] < max_p - 1.0e-12 {
    peak_first = peak_first + 1
  }
  let mut peak_last = peak_first
  while peak_last + 1 < n && p_rel[peak_last + 1] >= max_p - 1.0e-12 {
    peak_last = peak_last + 1
  }
  if peak_first == 0 || peak_last == n - 1 {
    raise InvalidIsotherm(
      "cannot split isotherm branches: peak p/p0 occurs at start or end of sequence",
    )
  }
  let n_ads = peak_first + 1
  let p_ads : Array[Double] = Array(capacity=n_ads)
  let q_ads : Array[Double] = Array(capacity=n_ads)
  for i = 0; i <= peak_first; i = i + 1 {
    p_ads.push(p_rel[i])
    q_ads.push(uptake[i])
  }
  let n_des = n - peak_last
  let p_des : Array[Double] = Array(capacity=n_des)
  let q_des : Array[Double] = Array(capacity=n_des)
  for i = peak_last; i < n; i = i + 1 {
    p_des.push(p_rel[i])
    q_des.push(uptake[i])
  }
  let ads = Isotherm::new(
    p_ads,
    q_ads,
    adsorbate~,
    branch=Adsorption,
    monotonic_tol~,
  )
  let des = Isotherm::new(
    p_des,
    q_des,
    adsorbate~,
    branch=Desorption,
    monotonic_tol~,
  )
  (ads, des)
}

///|
/// Constructs an `Isotherm` from adsorbed volume in `cm^3 (STP) / g`,
/// converting to `mmol / g` via `1000.0 / STP_MOLAR_VOL_CM3`.
pub fn Isotherm::from_cm3_stp_g(
  rel_pressure : Array[Double],
  quantity_cm3_stp_g : Array[Double],
  adsorbate~ : Adsorbate = Nitrogen77K,
  branch? : IsothermBranch,
  monotonic_tol~ : Double = 1.0e-4,
) -> Isotherm raise SorptionError {
  let factor = 1000.0 / STP_MOLAR_VOL_CM3
  let n = quantity_cm3_stp_g.length()
  let mmol : Array[Double] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    mmol.push(quantity_cm3_stp_g[i] * factor)
  }
  Isotherm::new(rel_pressure, mmol, adsorbate~, branch?, monotonic_tol~)
}

///|
/// Number of points in the isotherm.
pub fn Isotherm::length(self : Isotherm) -> Int32 {
  self.rel_pressure.length()
}

///|
/// Adsorbed quantity converted to `cm^3 (STP) / g`.
pub fn Isotherm::quantity_cm3_stp_g(self : Isotherm) -> Array[Double] {
  let factor = STP_MOLAR_VOL_CM3 / 1000.0
  let n = self.quantity_mmol_g.length()
  Array::makei(n, fn(i) { self.quantity_mmol_g[i] * factor })
}

///|
/// Adsorbed quantity converted to liquid adsorbate volume `V_liq = n * 1e-3 * V_L [cm^3 / g]`.
pub fn Isotherm::liquid_volume_cm3_g(self : Isotherm) -> Array[Double] {
  let vl = self.adsorbate.liquid_molar_vol_cm3_mol()
  let factor = 1.0e-3 * vl
  let n = self.quantity_mmol_g.length()
  Array::makei(n, fn(i) { self.quantity_mmol_g[i] * factor })
}

///|
/// Centered ordinary least squares linear fit `y = intercept + slope * x`.
/// Returns `(intercept, slope, r_squared)` or `None` if degenerate.
fn linear_regression(
  xs : Array[Double],
  ys : Array[Double],
) -> (Double, Double, Double)? {
  let n = xs.length()
  if n < 2 || n != ys.length() {
    return None
  }
  let nf = n.to_double()
  let mut sum_x = 0.0
  let mut sum_y = 0.0
  for i = 0; i < n; i = i + 1 {
    sum_x = sum_x + xs[i]
    sum_y = sum_y + ys[i]
  }
  let mean_x = sum_x / nf
  let mean_y = sum_y / nf
  let mut sxx = 0.0
  let mut sxy = 0.0
  let mut syy = 0.0
  for i = 0; i < n; i = i + 1 {
    let dx = xs[i] - mean_x
    let dy = ys[i] - mean_y
    sxx = sxx + dx * dx
    sxy = sxy + dx * dy
    syy = syy + dy * dy
  }
  if sxx <= 1.0e-30 || sxx.is_nan() || sxx.is_inf() {
    return None
  }
  let slope = sxy / sxx
  let intercept = mean_y - slope * mean_x
  if slope.is_nan() ||
    slope.is_inf() ||
    intercept.is_nan() ||
    intercept.is_inf() {
    return None
  }
  let r_squared = if syy <= 1.0e-30 {
    1.0
  } else {
    let mut ss_res = 0.0
    for i = 0; i < n; i = i + 1 {
      let resid = ys[i] - (intercept + slope * xs[i])
      ss_res = ss_res + resid * resid
    }
    let raw_r2 = 1.0 - ss_res / syy
    if raw_r2 > 1.0 {
      1.0
    } else {
      raw_r2
    }
  }
  Some((intercept, slope, r_squared))
}

///|
/// Converts monolayer capacity `n_m [mmol/g]` to specific surface area `[m^2/g]`:
/// `S = n_m * 1e-3 * N_A * (sigma_m * 1e-18)`.
fn monolayer_to_surface_area_m2_g(
  n_m_mmol_g : Double,
  sigma_nm2 : Double,
) -> Double {
  n_m_mmol_g * 1.0e-3 * AVOGADRO * (sigma_nm2 * 1.0e-18)
}

///|
/// Extracts points with `0 < p/p0 < 1` and `n > 0` sorted in ascending order of `p/p0`.
fn extract_strict_positive_points(
  iso : Isotherm,
) -> (Array[Double], Array[Double]) {
  let n = iso.rel_pressure.length()
  let xs : Array[Double] = Array(capacity=n)
  let ns : Array[Double] = Array(capacity=n)
  let mut sorted = true
  let mut prev_p = -1.0
  for i = 0; i < n; i = i + 1 {
    let p = iso.rel_pressure[i]
    let q = iso.quantity_mmol_g[i]
    if p > 0.0 && p < 1.0 && q > 0.0 && !p.is_nan() && !q.is_nan() {
      if xs.length() > 0 && p < prev_p {
        sorted = false
      }
      xs.push(p)
      ns.push(q)
      prev_p = p
    }
  }
  if sorted {
    return (xs, ns)
  }
  let m = xs.length()
  let pairs : Array[(Double, Double)] = Array(capacity=m)
  for i = 0; i < m; i = i + 1 {
    pairs.push((xs[i], ns[i]))
  }
  pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  for i = 0; i < m; i = i + 1 {
    xs[i] = pairs[i].0
    ns[i] = pairs[i].1
  }
  (xs, ns)
}

///|
/// Result of BET specific surface area analysis (ISO 9277 / Rouquerol criteria).
#derive(Debug)
pub(all) struct BetResult {
  surface_area_m2_g : Double
  monolayer_mmol_g : Double
  c_constant : Double
  p_min : Double
  p_max : Double
  r_squared : Double
  rouquerol_passed : Bool
  p_nm : Double
  bet_x : Array[Double]
  bet_y : Array[Double]
}

///|
/// Linearly interpolates `p/p0` corresponding to `target_n` on `(xs[lo..=hi], ns[lo..=hi])`.
fn interpolate_p_at_n(
  xs : Array[Double],
  ns : Array[Double],
  target_n : Double,
  lo : Int32,
  hi : Int32,
) -> Double? {
  for i = lo; i < hi; i = i + 1 {
    let n0 = ns[i]
    let n1 = ns[i + 1]
    if (n0 <= target_n && target_n <= n1) || (n1 <= target_n && target_n <= n0) {
      let dn = n1 - n0
      if dn.abs() <= 1.0e-30 {
        return Some(0.5 * (xs[i] + xs[i + 1]))
      }
      let frac = (target_n - n0) / dn
      return Some(xs[i] + frac * (xs[i + 1] - xs[i]))
    }
  }
  None
}

///|
/// Evaluates a contiguous BET window `xs[start..=end]` and all 4 Rouquerol (2007) / ISO 9277 criteria.
fn evaluate_bet_window(
  xs : Array[Double],
  ns : Array[Double],
  start : Int32,
  end : Int32,
  sigma_nm2 : Double,
) -> BetResult? {
  let count = end - start + 1
  if count < 2 {
    return None
  }
  let bet_x : Array[Double] = Array(capacity=count)
  let bet_y : Array[Double] = Array(capacity=count)
  for i = start; i <= end; i = i + 1 {
    let x = xs[i]
    let n = ns[i]
    bet_x.push(x)
    bet_y.push(x / (n * (1.0 - x)))
  }
  let (intercept, slope, r_squared) = match linear_regression(bet_x, bet_y) {
    Some(res) => res
    None => return None
  }
  let denom = intercept + slope
  if denom.abs() <= 1.0e-30 || intercept.abs() <= 1.0e-30 {
    return None
  }
  let n_m = 1.0 / denom
  let c_const = 1.0 + slope / intercept
  if n_m.is_nan() || n_m.is_inf() || c_const.is_nan() || c_const.is_inf() {
    return None
  }
  // Criterion 1: C > 0 and n_m > 0
  let crit1 = c_const > 0.0 && n_m > 0.0
  // Criterion 2: n * (1 - x) strictly increasing over the selected window
  let mut crit2 = true
  for i = start; i < end; i = i + 1 {
    let r0 = ns[i] * (1.0 - xs[i])
    let r1 = ns[i + 1] * (1.0 - xs[i + 1])
    if !(r1 > r0) {
      crit2 = false
      break
    }
  }
  // Criterion 3: p(n_m) lies within [x_start, x_end]
  let p_min_win = xs[start]
  let p_max_win = xs[end]
  let (p_nm, crit3) = match interpolate_p_at_n(xs, ns, n_m, start, end) {
    Some(p_val) => {
      let in_win = p_val >= p_min_win - 1.0e-12 && p_val <= p_max_win + 1.0e-12
      (p_val, in_win)
    }
    None =>
      match interpolate_p_at_n(xs, ns, n_m, 0, xs.length() - 1) {
        Some(p_val) => (p_val, false)
        None => {
          let fallback = if c_const > 0.0 {
            1.0 / (c_const.sqrt() + 1.0)
          } else {
            0.0
          }
          (fallback, false)
        }
      }
  }
  // Criterion 4: 1 / (sqrt(C) + 1) agrees with p(n_m) within 20%
  let crit4 = if c_const > 0.0 && p_nm > 0.0 {
    let p_calc = 1.0 / (c_const.sqrt() + 1.0)
    let rel_err = (p_calc - p_nm).abs() / p_nm
    rel_err <= 0.20
  } else {
    false
  }
  let surface_area = monolayer_to_surface_area_m2_g(n_m, sigma_nm2)
  Some({
    surface_area_m2_g: surface_area,
    monolayer_mmol_g: n_m,
    c_constant: c_const,
    p_min: p_min_win,
    p_max: p_max_win,
    r_squared,
    rouquerol_passed: crit1 && crit2 && crit3 && crit4,
    p_nm,
    bet_x,
    bet_y,
  })
}

///|
priv struct BetPrefixData {
  xs : Array[Double]
  ns : Array[Double]
  ys : Array[Double]
  pref_rouq_bad : Array[Int32]
  inv_counts : Array[Double]
}

///|
fn build_bet_prefix_data(
  xs : Array[Double],
  ns : Array[Double],
) -> BetPrefixData {
  let n = xs.length()
  let ys : Array[Double] = Array(capacity=n)
  let pref_rouq_bad : Array[Int32] = Array(capacity=n)
  let inv_counts : Array[Double] = Array(capacity=n + 1)
  inv_counts.push(0.0)
  let mut bad_count : Int32 = 0
  let mut prev_r = 0.0
  for i = 0; i < n; i = i + 1 {
    let x = xs[i]
    let r = ns[i] * (1.0 - x)
    ys.push(x / r)
    if i > 0 && !(r > prev_r) {
      bad_count = bad_count + 1
    }
    pref_rouq_bad.push(bad_count)
    inv_counts.push(1.0 / (i + 1).to_double())
    prev_r = r
  }
  { xs, ns, ys, pref_rouq_bad, inv_counts, }
}

///|
/// Searches all contiguous windows with `xs[end] <= upper_p` and at least `min_pts` points
/// that pass all 4 Rouquerol consistency criteria, returning the highest-scoring window.
/// Runs in O(n^2) time with zero inner-loop heap allocations using online Welford/Chan OLS
/// updates and O(1) prefix-count Criterion 2 checking.
fn search_rouquerol_window(
  data : BetPrefixData,
  sigma_nm2 : Double,
  upper_p : Double,
  min_pts : Int32,
) -> BetResult? {
  let xs = data.xs
  let ns = data.ns
  let ys = data.ys
  let pref_rouq_bad = data.pref_rouq_bad
  let inv_counts = data.inv_counts
  let n = xs.length()
  let mut best_start : Int32 = -1
  let mut best_end : Int32 = -1
  let mut best_score = -1.0e300
  for start = 0; start < n; start = start + 1 {
    let p_min_win = xs[start]
    if p_min_win > upper_p {
      break
    }
    let bad_start = pref_rouq_bad[start]
    let n_start = ns[start]
    let mut mean_x = p_min_win
    let mut mean_y = ys[start]
    let mut m2_x = 0.0
    let mut m2_y = 0.0
    let mut c_xy = 0.0
    let mut interp_hint = start
    for end = start + 1; end < n; end = end + 1 {
      let p_max_win = xs[end]
      if p_max_win > upper_p + 1.0e-12 {
        break
      }
      if pref_rouq_bad[end] != bad_start {
        // Criterion 2 fails for this end and all larger ends starting at `start`
        break
      }
      let y_end = ys[end]
      let count = end - start + 1
      let dx = p_max_win - mean_x
      let dy = y_end - mean_y
      let inv_k = inv_counts[count]
      mean_x = mean_x + dx * inv_k
      mean_y = mean_y + dy * inv_k
      let dx2 = p_max_win - mean_x
      let dy2 = y_end - mean_y
      m2_x = m2_x + dx * dx2
      m2_y = m2_y + dy * dy2
      c_xy = c_xy + dx * dy2
      if count < min_pts {
        continue
      }
      if m2_x <= 1.0e-30 || m2_x.is_nan() || m2_x.is_inf() {
        continue
      }
      let slope = c_xy / m2_x
      let intercept = mean_y - slope * mean_x
      if slope.is_nan() ||
        slope.is_inf() ||
        intercept.is_nan() ||
        intercept.is_inf() {
        continue
      }
      let denom = intercept + slope
      if denom.abs() <= 1.0e-30 || intercept.abs() <= 1.0e-30 {
        continue
      }
      let n_m = 1.0 / denom
      let c_const = 1.0 + slope / intercept
      // Criterion 1: C > 0 and n_m > 0
      if !(c_const > 0.0 && n_m > 0.0) ||
        n_m.is_nan() ||
        n_m.is_inf() ||
        c_const.is_nan() ||
        c_const.is_inf() {
        continue
      }
      // Criterion 3 O(1) range check: Criterion 2 guarantees ns[start..=end] is strictly increasing
      if n_m < n_start || n_m > ns[end] {
        continue
      }
      let r_squared = if m2_y <= 1.0e-30 {
        1.0
      } else {
        let raw_r2 = slope * c_xy / m2_y
        if raw_r2 > 1.0 {
          1.0
        } else {
          raw_r2
        }
      }
      let count_bonus = 1.0e-5 * count.to_double()
      if r_squared + count_bonus <= best_score {
        continue
      }
      // Locate bracketing interval [idx, idx + 1] in strictly increasing ns[start..=end]
      let idx = if interp_hint >= start &&
        interp_hint < end &&
        ns[interp_hint] <= n_m &&
        n_m <= ns[interp_hint + 1] {
        interp_hint
      } else {
        let mut lo = start
        let mut hi = end - 1
        while lo < hi {
          let mid = lo + (hi - lo) / 2
          if ns[mid + 1] < n_m {
            lo = mid + 1
          } else {
            hi = mid
          }
        }
        interp_hint = lo
        lo
      }
      let n0 = ns[idx]
      let n1 = ns[idx + 1]
      let dn = n1 - n0
      let p_nm = if dn.abs() <= 1.0e-30 {
        0.5 * (xs[idx] + xs[idx + 1])
      } else {
        xs[idx] + (n_m - n0) / dn * (xs[idx + 1] - xs[idx])
      }
      if !(p_nm >= p_min_win - 1.0e-12 && p_nm <= p_max_win + 1.0e-12) {
        continue
      }
      // Criterion 4: 1 / (sqrt(C) + 1) agrees with p(n_m) within 20%
      if p_nm <= 0.0 {
        continue
      }
      let p_calc = 1.0 / (c_const.sqrt() + 1.0)
      let eps4 = (p_calc - p_nm).abs() / p_nm
      if eps4 > 0.20 {
        continue
      }
      // Prioritize linearity (R^2), low Criterion 4 discrepancy, and wider span
      let score = r_squared - 0.02 * eps4 + count_bonus
      if score > best_score {
        best_score = score
        best_start = start
        best_end = end
      }
    }
  }
  if best_start == -1 {
    None
  } else {
    evaluate_bet_window(xs, ns, best_start, best_end, sigma_nm2)
  }
}

///|
/// Fits the linear BET equation `x / [n(1 - x)] = 1/(n_m C) + [(C - 1)/(n_m C)] x`.
///
/// When `auto_rouquerol` is `true` (default), automatically selects the optimal contiguous
/// pressure window satisfying all 4 Rouquerol (2007) / ISO 9277 consistency criteria:
/// 1. `C > 0` (and `n_m > 0`)
/// 2. `n * (1 - x)` strictly increases over the selected window
/// 3. `p(n_m)` lies within `[p_min, p_max]` of the selected window
/// 4. `1 / (sqrt(C) + 1)` agrees with `p(n_m)` within 20%
///
/// For microporous materials where `n * (1 - x)` peaks below `0.05`, `auto_rouquerol = true`
/// automatically explores lower relative pressures to locate a physically consistent BET window.
pub fn fit_bet(
  iso : Isotherm,
  p_min~ : Double = 0.05,
  p_max~ : Double = 0.30,
  auto_rouquerol~ : Bool = true,
) -> BetResult raise SorptionError {
  let (sigma_nm2, _, _, _) = validate_adsorbate(iso.adsorbate)
  if !is_finite_positive(p_min) ||
    !is_finite_positive(p_max) ||
    p_min >= p_max ||
    p_max >= 1.0 {
    raise InvalidParameter("fit_bet requires 0 < p_min < p_max < 1")
  }
  let (xs, ns) = extract_strict_positive_points(iso)
  if xs.length() < 2 {
    raise InvalidIsotherm(
      "fit_bet requires at least 2 points with 0 < p/p0 < 1 and n > 0",
    )
  }
  if auto_rouquerol {
    let prefix_data = build_bet_prefix_data(xs, ns)
    // First search within (0, p_max], preferring >= 4 points, then >= 3, then >= 2
    let caps = if p_max < 0.55 { [p_max, 0.55] } else { [p_max] }
    let min_counts = [4, 3, 2]
    for ci = 0; ci < caps.length(); ci = ci + 1 {
      let cap = caps[ci]
      for mi = 0; mi < min_counts.length(); mi = mi + 1 {
        match
          search_rouquerol_window(prefix_data, sigma_nm2, cap, min_counts[mi]) {
          Some(res) => return res
          None => ()
        }
      }
    }
  }
  // Fixed window [p_min, p_max] (or fallback when no Rouquerol window passed)
  let mut start = -1
  let mut end = -1
  for i = 0; i < xs.length(); i = i + 1 {
    if xs[i] >= p_min - 1.0e-12 && xs[i] <= p_max + 1.0e-12 {
      if start == -1 {
        start = i
      }
      end = i
    }
  }
  if start == -1 || end - start + 1 < 2 {
    raise FitFailed(
      "fewer than 2 isotherm points within the BET pressure range [p_min, p_max]",
    )
  }
  match evaluate_bet_window(xs, ns, start, end, sigma_nm2) {
    Some(res) => {
      if res.monolayer_mmol_g <= 0.0 {
        raise FitFailed("BET fit produced non-positive monolayer capacity")
      }
      res
    }
    None => raise FitFailed("degenerate BET linear regression")
  }
}

///|
/// Result of Langmuir monolayer surface area analysis.
#derive(Debug)
pub(all) struct LangmuirResult {
  surface_area_m2_g : Double
  monolayer_mmol_g : Double
  b_constant : Double
  r_squared : Double
}

///|
/// Fits the linearized Langmuir isotherm `x / n = 1 / (n_m * b) + x / n_m`
/// over points with `p_min <= p/p0 <= p_max`.
pub fn fit_langmuir(
  iso : Isotherm,
  p_min~ : Double = 0.05,
  p_max~ : Double = 0.35,
) -> LangmuirResult raise SorptionError {
  let (sigma_nm2, _, _, _) = validate_adsorbate(iso.adsorbate)
  if !is_finite_positive(p_min) ||
    !is_finite_positive(p_max) ||
    p_min >= p_max ||
    p_max >= 1.0 {
    raise InvalidParameter("fit_langmuir requires 0 < p_min < p_max < 1")
  }
  let (xs, ns) = extract_strict_positive_points(iso)
  let lx : Array[Double] = []
  let ly : Array[Double] = []
  for i = 0; i < xs.length(); i = i + 1 {
    let x = xs[i]
    if x >= p_min - 1.0e-12 && x <= p_max + 1.0e-12 {
      lx.push(x)
      ly.push(x / ns[i])
    }
  }
  if lx.length() < 2 {
    raise FitFailed(
      "fewer than 2 isotherm points within the Langmuir pressure range [p_min, p_max]",
    )
  }
  let (intercept, slope, r_squared) = match linear_regression(lx, ly) {
    Some(res) => res
    None => raise FitFailed("degenerate Langmuir linear regression")
  }
  if slope <= 0.0 || intercept <= 0.0 {
    raise FitFailed(
      "Langmuir fit yielded non-positive monolayer capacity or affinity constant b",
    )
  }
  let n_m = 1.0 / slope
  let b_const = slope / intercept
  let surface_area = monolayer_to_surface_area_m2_g(n_m, sigma_nm2)
  {
    surface_area_m2_g: surface_area,
    monolayer_mmol_g: n_m,
    b_constant: b_const,
    r_squared,
  }
}

///|
/// Statistical multilayer thickness model for t-plot and BJH analysis.
#derive(Eq, Debug)
pub(all) enum ThicknessModel {
  /// Harkins-Jura (1944): `t [nm] = 0.1 * sqrt(13.99 / (0.034 - log10(p/p0)))`.
  HarkinsJura
  /// Halsey (1948): `t [nm] = 0.354 * (-5.0 / ln(p/p0))^(1/3)`.
  Halsey
}

///|
/// Computes adsorbed multilayer statistical thickness `t [nm]` at relative pressure `p / p0`.
pub fn statistical_thickness_nm(
  rel_pressure : Double,
  model~ : ThicknessModel = HarkinsJura,
) -> Double raise SorptionError {
  if !is_finite_positive(rel_pressure) || rel_pressure >= 1.0 {
    raise InvalidParameter(
      "statistical_thickness_nm requires 0 < rel_pressure < 1",
    )
  }
  let ln_p = @math.ln(rel_pressure)
  match model {
    HarkinsJura => {
      let log10_p = ln_p / LN_10
      let denom = 0.034 - log10_p
      if denom <= 0.0 {
        raise InvalidParameter(
          "Harkins-Jura thickness denominator is non-positive",
        )
      }
      0.1 * (13.99 / denom).sqrt()
    }
    Halsey => 0.354 * @math.pow(-5.0 / ln_p, 1.0 / 3.0)
  }
}

///|
/// Result of Lippens & de Boer t-plot micropore and external surface area analysis.
#derive(Debug)
pub(all) struct TPlotResult {
  t_nm : Array[Double]
  liquid_vol_cm3_g : Array[Double]
  micropore_volume_cm3_g : Double
  external_surface_area_m2_g : Double
  r_squared : Double
}

///|
/// Performs t-plot analysis: fits `V_liq = V_micro + S_ext * 1e-3 * t_nm`
/// over points with `t_min_nm <= t <= t_max_nm`, where `V_liq = n_mmol_g * 1e-3 * V_L [cm^3/g]`.
pub fn analyze_t_plot(
  iso : Isotherm,
  t_min_nm~ : Double = 0.35,
  t_max_nm~ : Double = 0.50,
  model~ : ThicknessModel = HarkinsJura,
) -> TPlotResult raise SorptionError {
  let (_, vl, _, _) = validate_adsorbate(iso.adsorbate)
  if !is_finite_positive(t_min_nm) ||
    !is_finite_positive(t_max_nm) ||
    t_min_nm >= t_max_nm {
    raise InvalidParameter("analyze_t_plot requires 0 < t_min_nm < t_max_nm")
  }
  let (xs, ns) = extract_strict_positive_points(iso)
  if xs.length() < 2 {
    raise InvalidIsotherm(
      "analyze_t_plot requires at least 2 points with 0 < p/p0 < 1 and n > 0",
    )
  }
  let vol_factor = 1.0e-3 * vl
  let t_all : Array[Double] = Array(capacity=xs.length())
  let v_all : Array[Double] = Array(capacity=xs.length())
  let t_fit : Array[Double] = []
  let v_fit : Array[Double] = []
  for i = 0; i < xs.length(); i = i + 1 {
    let t = statistical_thickness_nm(xs[i], model~)
    let v = ns[i] * vol_factor
    t_all.push(t)
    v_all.push(v)
    if t >= t_min_nm - 1.0e-12 && t <= t_max_nm + 1.0e-12 {
      t_fit.push(t)
      v_fit.push(v)
    }
  }
  if t_fit.length() < 2 {
    raise FitFailed(
      "fewer than 2 isotherm points within the t-plot thickness range [t_min_nm, t_max_nm]",
    )
  }
  let (intercept, slope, r_squared) = match linear_regression(t_fit, v_fit) {
    Some(res) => res
    None => raise FitFailed("degenerate t-plot linear regression")
  }
  {
    t_nm: t_all,
    liquid_vol_cm3_g: v_all,
    micropore_volume_cm3_g: intercept,
    external_surface_area_m2_g: slope * 1000.0,
    r_squared,
  }
}

///|
/// Computes the cylindrical Kelvin core radius `r_K [nm]` for a hemispherical meniscus:
/// `r_K = -2 * gamma * V_L * 1e3 / (R * T * ln(p / p0))`.
pub fn kelvin_radius_nm(
  rel_pressure : Double,
  adsorbate~ : Adsorbate = Nitrogen77K,
) -> Double raise SorptionError {
  let (_, vl, gamma, temp) = validate_adsorbate(adsorbate)
  if !is_finite_positive(rel_pressure) || rel_pressure >= 1.0 {
    raise InvalidParameter("kelvin_radius_nm requires 0 < rel_pressure < 1")
  }
  let ln_p = @math.ln(rel_pressure)
  -2.0 * gamma * vl * 1000.0 / (GAS_CONSTANT * temp * ln_p)
}

///|
/// Result of BJH (Barrett-Joyner-Halenda) mesopore size distribution analysis.
/// Arrays are ordered by ascending `pore_diameter_nm`.
#derive(Debug)
pub(all) struct BjhResult {
  pore_diameter_nm : Array[Double]
  dv_dd_cm3_g_nm : Array[Double]
  dv_dlogd_cm3_g : Array[Double]
  cumulative_volume_cm3_g : Array[Double]
  total_pore_volume_cm3_g : Double
  mean_pore_diameter_nm : Double
  total_pore_area_m2_g : Double
}

///|
/// Computes the BJH mesopore size distribution from an isotherm over `[p_min, p_max]`.
///
/// Steps from highest `p/p0` downward, applying the Kelvin equation `r_p = r_K + t(p/p0)`
/// and exact cylindrical film-thinning correction from previously emptied larger pores:
/// `V_{p,i} = Q_i * (Delta V_i - 1e-3 * Delta t_i * sum_{j < i} c_{j,i} * A_{p,j})`,
/// where `Q_i = (r_p_bar / (r_K_bar + Delta t_i / 2))^2` and `c_{j,i} = (r_p_j - t_bar_i) / r_p_j`.
///
/// Returned arrays are ordered by ascending `pore_diameter_nm`.
pub fn bjh_pore_distribution(
  iso : Isotherm,
  p_min~ : Double = 0.35,
  p_max~ : Double = 0.995,
  model~ : ThicknessModel = HarkinsJura,
) -> BjhResult raise SorptionError {
  let (_, vl, gamma, temp) = validate_adsorbate(iso.adsorbate)
  if !is_finite_positive(p_min) ||
    !is_finite_positive(p_max) ||
    p_min >= p_max ||
    p_max >= 1.0 {
    raise InvalidParameter(
      "bjh_pore_distribution requires 0 < p_min < p_max < 1",
    )
  }
  let (xs_asc, ns_asc) = extract_strict_positive_points(iso)
  // Collect points within [p_min, p_max], deduplicating identical pressures (keeping last)
  let p_sel : Array[Double] = []
  let v_sel : Array[Double] = []
  let vol_factor = 1.0e-3 * vl
  for i = 0; i < xs_asc.length(); i = i + 1 {
    let x = xs_asc[i]
    if x >= p_min - 1.0e-12 && x <= p_max + 1.0e-12 {
      let v = ns_asc[i] * vol_factor
      if p_sel.length() > 0 && (x - p_sel[p_sel.length() - 1]).abs() <= 1.0e-14 {
        v_sel[v_sel.length() - 1] = v
      } else {
        p_sel.push(x)
        v_sel.push(v)
      }
    }
  }
  let m_pts = p_sel.length()
  if m_pts < 2 {
    raise FitFailed(
      "bjh_pore_distribution requires at least 2 distinct points within [p_min, p_max]",
    )
  }
  // Reverse to descending p/p0 order (largest pores empty first)
  let v_desc : Array[Double] = Array(capacity=m_pts)
  let rk_desc : Array[Double] = Array(capacity=m_pts)
  let t_desc : Array[Double] = Array(capacity=m_pts)
  let rp_desc : Array[Double] = Array(capacity=m_pts)
  let kelvin_num = -2.0 * gamma * vl * 1000.0 / (GAS_CONSTANT * temp)
  let inv_ln10 = 1.0 / LN_10
  for i = 0; i < m_pts; i = i + 1 {
    let src = m_pts - 1 - i
    let p = p_sel[src]
    v_desc.push(v_sel[src])
    let ln_p = @math.ln(p)
    let rk = kelvin_num / ln_p
    let t = match model {
      HarkinsJura => {
        let denom = 0.034 - ln_p * inv_ln10
        if denom <= 0.0 {
          raise InvalidParameter(
            "Harkins-Jura thickness denominator is non-positive",
          )
        }
        0.1 * (13.99 / denom).sqrt()
      }
      Halsey => 0.354 * @math.pow(-5.0 / ln_p, 1.0 / 3.0)
    }
    rk_desc.push(rk)
    t_desc.push(t)
    rp_desc.push(rk + t)
  }
  let n_steps = m_pts - 1
  // Arrays accumulated in descending pore diameter order
  let diam_desc : Array[Double] = Array(capacity=n_steps)
  let vp_desc : Array[Double] = Array(capacity=n_steps)
  let dv_dd_desc : Array[Double] = Array(capacity=n_steps)
  let dv_dlogd_desc : Array[Double] = Array(capacity=n_steps)
  // Running O(1) accumulators for exact cylindrical film-thinning sum:
  // Since p_desc is strictly decreasing, every previously emptied pore satisfies
  // r_{p,j} > t_desc[i-1] > t_bar_i, so c_{j,i} = (r_{p,j} - t_bar_i) / r_{p,j} > 0
  // unconditionally and sum_{j < i} c_{j,i} * A_{p,j} = total_area - t_bar_i * sum_ap_over_rp.
  let mut total_vol = 0.0
  let mut total_area = 0.0
  let mut sum_ap_over_rp = 0.0
  for i = 1; i < m_pts; i = i + 1 {
    let dv = v_desc[i - 1] - v_desc[i]
    let dt = t_desc[i - 1] - t_desc[i]
    let t_bar = 0.5 * (t_desc[i - 1] + t_desc[i])
    let rk_bar = 0.5 * (rk_desc[i - 1] + rk_desc[i])
    let rp_bar = 0.5 * (rp_desc[i - 1] + rp_desc[i])
    let d_bar = 2.0 * rp_bar
    let dd = 2.0 * (rp_desc[i - 1] - rp_desc[i])
    let dlogd = @math.ln(rp_desc[i - 1] / rp_desc[i]) * inv_ln10
    // Exact cylindrical film-thinning desorption from previously emptied pores j < i in O(1)
    let sum_c_ap = total_area - t_bar * sum_ap_over_rp
    let v_thin = 1.0e-3 * dt * sum_c_ap
    let denom = rk_bar + 0.5 * dt
    let q_ratio = rp_bar / denom
    let q_i = q_ratio * q_ratio
    let raw_vp = q_i * (dv - v_thin)
    let vp_i = if raw_vp > 0.0 { raw_vp } else { 0.0 }
    let ap_i = if rp_bar > 0.0 { 2000.0 * vp_i / rp_bar } else { 0.0 }
    total_vol = total_vol + vp_i
    total_area = total_area + ap_i
    if rp_bar > 0.0 {
      sum_ap_over_rp = sum_ap_over_rp + ap_i / rp_bar
    }
    diam_desc.push(d_bar)
    vp_desc.push(vp_i)
    dv_dd_desc.push(if dd > 0.0 { vp_i / dd } else { 0.0 })
    dv_dlogd_desc.push(if dlogd > 0.0 { vp_i / dlogd } else { 0.0 })
  }
  // Reverse into ascending pore diameter order and compute cumulative pore volume
  let pore_diameter_nm : Array[Double] = Array(capacity=n_steps)
  let dv_dd_cm3_g_nm : Array[Double] = Array(capacity=n_steps)
  let dv_dlogd_cm3_g : Array[Double] = Array(capacity=n_steps)
  let cumulative_volume_cm3_g : Array[Double] = Array(capacity=n_steps)
  let mut cum = 0.0
  for k = 0; k < n_steps; k = k + 1 {
    let idx = n_steps - 1 - k
    pore_diameter_nm.push(diam_desc[idx])
    dv_dd_cm3_g_nm.push(dv_dd_desc[idx])
    dv_dlogd_cm3_g.push(dv_dlogd_desc[idx])
    cum = cum + vp_desc[idx]
    cumulative_volume_cm3_g.push(cum)
  }
  let mean_pore_diameter_nm = if total_area > 0.0 {
    4000.0 * total_vol / total_area
  } else {
    0.0
  }
  {
    pore_diameter_nm,
    dv_dd_cm3_g_nm,
    dv_dlogd_cm3_g,
    cumulative_volume_cm3_g,
    total_pore_volume_cm3_g: total_vol,
    mean_pore_diameter_nm,
    total_pore_area_m2_g: total_area,
  }
}

///|
/// Result of Dubinin-Radushkevich (DR) micropore analysis.
#derive(Debug)
pub(all) struct DrResult {
  micropore_volume_cm3_g : Double
  characteristic_energy_kj_mol : Double
  r_squared : Double
}

///|
/// Fits the Dubinin-Radushkevich (DR) micropore equation:
/// `ln(V_liq) = ln(V_0) - (R * T / (beta * E_0))^2 * ln^2(p_0 / p)`
/// over relative pressures `[p_min, p_max]`, returning `V_0 [cm^3/g]` and `E_0 [kJ/mol]`.
pub fn fit_dubinin_radushkevich(
  iso : Isotherm,
  p_min~ : Double = 1.0e-5,
  p_max~ : Double = 0.05,
  beta_affinity~ : Double = 0.33,
) -> DrResult raise SorptionError {
  let (_, vl, _, temp) = validate_adsorbate(iso.adsorbate)
  if !is_finite_positive(p_min) ||
    !is_finite_positive(p_max) ||
    p_min >= p_max ||
    p_max >= 1.0 {
    raise InvalidParameter(
      "fit_dubinin_radushkevich requires 0 < p_min < p_max < 1",
    )
  }
  if !is_finite_positive(beta_affinity) {
    raise InvalidParameter(
      "fit_dubinin_radushkevich requires beta_affinity > 0",
    )
  }
  let (xs, ns) = extract_strict_positive_points(iso)
  let vol_factor = 1.0e-3 * vl
  let ux : Array[Double] = []
  let ly : Array[Double] = []
  for i = 0; i < xs.length(); i = i + 1 {
    let x = xs[i]
    if x >= p_min - 1.0e-12 && x <= p_max + 1.0e-12 {
      let ln_inv_x = -@math.ln(x)
      ux.push(ln_inv_x * ln_inv_x)
      ly.push(@math.ln(ns[i] * vol_factor))
    }
  }
  if ux.length() < 2 {
    raise FitFailed(
      "fewer than 2 isotherm points within the DR pressure range [p_min, p_max]",
    )
  }
  let (intercept, slope, r_squared) = match linear_regression(ux, ly) {
    Some(res) => res
    None => raise FitFailed("degenerate Dubinin-Radushkevich linear regression")
  }
  if slope >= 0.0 {
    raise FitFailed(
      "Dubinin-Radushkevich fit produced non-negative slope (undefined E_0)",
    )
  }
  let v0 = @math.exp(intercept)
  let rt_kj = GAS_CONSTANT * temp * 1.0e-3
  let e0_kj = rt_kj / (beta_affinity * (-slope).sqrt())
  {
    micropore_volume_cm3_g: v0,
    characteristic_energy_kj_mol: e0_kj,
    r_squared,
  }
}

///|
/// Estimates total pore volume `[cm^3/g]` by the Gurvich rule at reference pressure `p_ref`
/// (typically `p/p0 = 0.99`) via linear interpolation of liquid adsorbate volume.
pub fn total_pore_volume_gurvich(
  iso : Isotherm,
  p_ref~ : Double = 0.99,
) -> Double raise SorptionError {
  let (_, vl, _, _) = validate_adsorbate(iso.adsorbate)
  if !is_finite_positive(p_ref) || p_ref >= 1.0 {
    raise InvalidParameter("total_pore_volume_gurvich requires 0 < p_ref < 1")
  }
  let n = iso.rel_pressure.length()
  if n < 2 {
    raise InvalidIsotherm(
      "total_pore_volume_gurvich requires at least 2 points",
    )
  }
  let vol_factor = 1.0e-3 * vl
  let p_first = iso.rel_pressure[0]
  let p_last = iso.rel_pressure[n - 1]
  if p_ref < p_first - 1.0e-12 || p_ref > p_last + 1.0e-12 {
    raise FitFailed(
      "reference pressure p_ref lies outside the isotherm pressure range",
    )
  }
  for i = 0; i < n - 1; i = i + 1 {
    let p0 = iso.rel_pressure[i]
    let p1 = iso.rel_pressure[i + 1]
    if p_ref >= p0 - 1.0e-12 && p_ref <= p1 + 1.0e-12 {
      let q0 = iso.quantity_mmol_g[i]
      let q1 = iso.quantity_mmol_g[i + 1]
      let dp = p1 - p0
      let q = if dp.abs() <= 1.0e-30 {
        0.5 * (q0 + q1)
      } else {
        q0 + (p_ref - p0) / dp * (q1 - q0)
      }
      return q * vol_factor
    }
  }
  raise FitFailed("failed to bracket p_ref in isotherm")
}

///|
fn split_isotherm_lines(text : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in text {
    if ch == '\n' {
      out.push(cur.to_string())
      cur.reset()
    } else if ch != '\r' {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
fn split_isotherm_fields(line : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in line {
    if ch == ' ' || ch == '\t' || ch == ',' || ch == ';' {
      if !cur.is_empty() {
        out.push(cur.to_string())
        cur.reset()
      }
    } else {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
fn try_parse_finite_double(s : String) -> Double? {
  let v = @string.parse_double(s) catch { _ => return None }
  if v.is_nan() || v.is_inf() {
    None
  } else {
    Some(v)
  }
}

///|
/// Parses a 2-column `(p/p0, quantity)` CSV, TSV, semicolon-delimited, or whitespace-delimited
/// single-branch physisorption isotherm table, skipping blank lines, comment lines
/// (`#`, `!`, `;`, `//`), and non-numeric header rows.
///
/// When `is_cm3_stp_g` is `true`, quantities are interpreted as `cm^3 (STP) / g` and converted
/// to `mmol / g`; otherwise quantities are interpreted directly as `mmol / g`.
/// Rejects non-monotonic mixed adsorption+desorption tables (see `Isotherm::new`).
pub fn parse_isotherm_xy(
  text : String,
  adsorbate~ : Adsorbate = Nitrogen77K,
  is_cm3_stp_g~ : Bool = false,
  branch? : IsothermBranch,
  monotonic_tol~ : Double = 1.0e-4,
) -> Isotherm raise SorptionError {
  let lines = split_isotherm_lines(text)
  let ps : Array[Double] = []
  let qs : Array[Double] = []
  for line in lines {
    let fields = split_isotherm_fields(line)
    if fields.length() < 2 {
      continue
    }
    let f0 = fields[0]
    if f0.has_prefix("#") ||
      f0.has_prefix("!") ||
      f0.has_prefix(";") ||
      f0.has_prefix("//") {
      continue
    }
    match
      (try_parse_finite_double(fields[0]), try_parse_finite_double(fields[1])) {
      (Some(p), Some(q)) => {
        ps.push(p)
        qs.push(q)
      }
      _ => continue
    }
  }
  if is_cm3_stp_g {
    Isotherm::from_cm3_stp_g(ps, qs, adsorbate~, branch?, monotonic_tol~)
  } else {
    Isotherm::new(ps, qs, adsorbate~, branch?, monotonic_tol~)
  }
}

///|
/// Result of empirical Freundlich adsorption isotherm fit: `n = K_F * (p / p0)^(1 / n_F)`.
#derive(Debug)
pub struct FreundlichResult {
  k_f : Double
  n_inv : Double
  r_squared : Double
}

///|
/// Fits the empirical Freundlich isotherm `n = K_F * (p / p0)^(1 / n_F)` via ordinary
/// least squares on the linearized log-log form `ln(n) = ln(K_F) + (1 / n_F) * ln(p / p0)`
/// over points with `p_min <= p/p0 <= p_max`.
pub fn fit_freundlich(
  iso : Isotherm,
  p_min~ : Double = 0.01,
  p_max~ : Double = 0.80,
) -> FreundlichResult raise SorptionError {
  ignore(validate_adsorbate(iso.adsorbate))
  if !is_finite_positive(p_min) ||
    !is_finite_positive(p_max) ||
    p_min >= p_max ||
    p_max >= 1.0 {
    raise InvalidParameter("fit_freundlich requires 0 < p_min < p_max < 1")
  }
  let (xs, ns) = extract_strict_positive_points(iso)
  let lx : Array[Double] = []
  let ly : Array[Double] = []
  for i = 0; i < xs.length(); i = i + 1 {
    let x = xs[i]
    if x >= p_min - 1.0e-12 && x <= p_max + 1.0e-12 {
      lx.push(@math.ln(x))
      ly.push(@math.ln(ns[i]))
    }
  }
  if lx.length() < 2 {
    raise FitFailed(
      "fewer than 2 isotherm points within the Freundlich pressure range [p_min, p_max]",
    )
  }
  let (intercept, slope, r_squared) = match linear_regression(lx, ly) {
    Some(res) => res
    None => raise FitFailed("degenerate Freundlich log-log linear regression")
  }
  let k_f = @math.exp(intercept)
  if !is_finite_positive(k_f) || slope.is_nan() || slope.is_inf() {
    raise FitFailed("Freundlich fit produced invalid parameters")
  }
  { k_f, n_inv: slope, r_squared, }
}

///|
/// Result of nonlinear Sips (Langmuir-Freundlich) isotherm fit:
/// `q(x) = q_max * (K_s * x)^n_s / (1 + (K_s * x)^n_s)`.
#derive(Debug)
pub struct SipsResult {
  q_max_mmol_g : Double
  k_s : Double
  n_s : Double
  r_squared : Double
  converged : Bool
}

///|
/// Fits the nonlinear Sips (Langmuir-Freundlich) isotherm
/// `q(x) = q_max * (K_s * x)^n_s / (1 + (K_s * x)^n_s)` over points with
/// `p_min <= p/p0 <= p_max` using bounded Levenberg-Marquardt nonlinear least squares
/// (`@fit.fit_array`).
pub fn fit_sips(
  iso : Isotherm,
  p_min~ : Double = 0.001,
  p_max~ : Double = 0.90,
) -> SipsResult raise SorptionError {
  ignore(validate_adsorbate(iso.adsorbate))
  if !is_finite_positive(p_min) ||
    !is_finite_positive(p_max) ||
    p_min >= p_max ||
    p_max >= 1.0 {
    raise InvalidParameter("fit_sips requires 0 < p_min < p_max < 1")
  }
  let (xs_all, ns_all) = extract_strict_positive_points(iso)
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  for i = 0; i < xs_all.length(); i = i + 1 {
    let x = xs_all[i]
    if x >= p_min - 1.0e-12 && x <= p_max + 1.0e-12 {
      xs.push(x)
      ys.push(ns_all[i])
    }
  }
  let m = xs.length()
  if m < 3 {
    raise FitFailed(
      "fit_sips requires at least 3 isotherm points within [p_min, p_max]",
    )
  }
  let mut q_max_obs = ys[0]
  let mut y_sum = 0.0
  for i = 0; i < m; i = i + 1 {
    if ys[i] > q_max_obs {
      q_max_obs = ys[i]
    }
    y_sum = y_sum + ys[i]
  }
  let y_mean = y_sum / m.to_double()
  let mut ss_tot = 0.0
  for i = 0; i < m; i = i + 1 {
    let dy = ys[i] - y_mean
    ss_tot = ss_tot + dy * dy
  }

  // Initial parameter estimates from Langmuir linearization when available, or half-uptake point
  let mut q_init = 1.25 * q_max_obs
  let mut k_init = 1.0 / xs[m / 2]
  let lang_opt : LangmuirResult? = Some(fit_langmuir(iso, p_min~, p_max~)) catch {
    _ => None
  }
  match lang_opt {
    Some(lr) =>
      if is_finite_positive(lr.monolayer_mmol_g) &&
        is_finite_positive(lr.b_constant) {
        q_init = if lr.monolayer_mmol_g > 1.05 * q_max_obs {
          lr.monolayer_mmol_g
        } else {
          1.15 * q_max_obs
        }
        k_init = lr.b_constant
      }
    None => {
      let half_q = 0.5 * q_max_obs
      for i = 0; i < m; i = i + 1 {
        if ys[i] >= half_q {
          k_init = 1.0 / xs[i]
          break
        }
      }
    }
  }
  if k_init < 1.0e-3 {
    k_init = 1.0e-3
  } else if k_init > 1.0e5 {
    k_init = 1.0e5
  }

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let qm = p[0]
    let ks = p[1]
    let ns = p[2]
    let res = Array::make(m, 0.0)
    for i = 0; i < m; i = i + 1 {
      let kx = ks * xs[i]
      let frac = if kx <= 0.0 {
        0.0
      } else {
        let t = @math.pow(kx, ns)
        if t.is_inf() {
          1.0
        } else {
          t / (1.0 + t)
        }
      }
      res[i] = qm * frac - ys[i]
    }
    res
  }

  let q_hi = 1.0e6 * q_max_obs
  let n_seeds : Array[Double] = [1.0, 0.6, 1.8]
  let mut best_fit : @fit.ArrayFitResult? = None
  let mut best_chi_sq = 1.0e300
  for si = 0; si < n_seeds.length(); si = si + 1 {
    let n0 = n_seeds[si]
    let params : Array[@fit.Parameter] = [
      @fit.Parameter::new("q_max", q_init, min=1.0e-9, max=q_hi),
      @fit.Parameter::new("k_s", k_init, min=1.0e-9, max=1.0e9),
      @fit.Parameter::new("n_s", n0, min=0.05, max=10.0),
    ]
    let fit_opt : @fit.ArrayFitResult? = Some(
      @fit.fit_array(
        params,
        residual_fn,
        max_iter=400,
        ftol=1.0e-12,
        xtol=1.0e-12,
        gtol=1.0e-12,
      ),
    ) catch {
      _ => None
    }
    match fit_opt {
      Some(r) =>
        if !r.chi_sq.is_nan() && !r.chi_sq.is_inf() && r.chi_sq < best_chi_sq {
          best_chi_sq = r.chi_sq
          best_fit = Some(r)
          if r.converged && (ss_tot <= 1.0e-30 || r.chi_sq <= 1.0e-12 * ss_tot) {
            break
          }
        }
      None => ()
    }
  }
  let fit = match best_fit {
    Some(r) => r
    None => raise FitFailed("nonlinear Sips fit failed to converge")
  }
  let q_max_mmol_g = fit.values[0]
  let k_s = fit.values[1]
  let n_s = fit.values[2]
  if !is_finite_positive(q_max_mmol_g) ||
    !is_finite_positive(k_s) ||
    !is_finite_positive(n_s) {
    raise FitFailed("Sips fit produced invalid non-positive parameters")
  }
  let r_squared = if ss_tot <= 1.0e-30 {
    1.0
  } else {
    let raw = 1.0 - fit.chi_sq / ss_tot
    if raw > 1.0 {
      1.0
    } else {
      raw
    }
  }
  { q_max_mmol_g, k_s, n_s, r_squared, converged: fit.converged, }
}
