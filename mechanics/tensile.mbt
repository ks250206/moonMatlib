///|
/// Uniaxial stress-strain dataset with dimensionless strain and stress in MPa.
#derive(Eq, Debug)
pub struct StressStrainCurve {
  strain : Array[Double]
  stress_mpa : Array[Double]
}

///|
/// Extracted uniaxial tensile properties from an engineering stress-strain curve.
#derive(Eq, Debug)
pub struct TensileProperties {
  young_modulus_gpa : Double
  yield_strength_02_mpa : Double
  yield_strain : Double
  uts_mpa : Double
  uniform_elongation : Double
  fracture_elongation : Double
  toughness_mj_m3 : Double
  resilience_mj_m3 : Double
  elastic_r_squared : Double
}

///|
/// Hollomon power-law work-hardening fit result: `sigma_t = K * eps_t^n`.
#derive(Eq, Debug)
pub struct HollomonResult {
  strength_coeff_k_mpa : Double
  hardening_exponent_n : Double
  r_squared : Double
}

///|
/// Constructs a validated `StressStrainCurve` from matching `strain` (m/m) and
/// `stress_mpa` (MPa) arrays with at least 2 finite data points.
pub fn StressStrainCurve::new(
  strain : Array[Double],
  stress_mpa : Array[Double],
) -> StressStrainCurve raise MechanicsError {
  if strain.length() != stress_mpa.length() {
    raise InvalidCurve(
      "strain length (\{strain.length()}) does not match stress_mpa length (\{stress_mpa.length()})",
    )
  }
  if strain.length() < 2 {
    raise InvalidCurve("stress-strain curve must contain at least 2 points")
  }
  let s_copy : Array[Double] = []
  let sig_copy : Array[Double] = []
  for i = 0; i < strain.length(); i = i + 1 {
    let e = strain[i]
    let sig = stress_mpa[i]
    if !is_finite(e) || !is_finite(sig) {
      raise InvalidCurve(
        "stress-strain curve contains non-finite value at \{i}",
      )
    }
    s_copy.push(e)
    sig_copy.push(sig)
  }
  { strain: s_copy, stress_mpa: sig_copy, }
}

///|
/// Converts an engineering stress-strain curve `(eps_e, sigma_e)` to true stress-strain:
/// `eps_t = ln(1 + eps_e)` and `sigma_t = sigma_e * (1 + eps_e)`.
pub fn engineering_to_true(
  curve : StressStrainCurve,
) -> StressStrainCurve raise MechanicsError {
  let n = curve.strain.length()
  if n != curve.stress_mpa.length() || n < 2 {
    raise InvalidCurve("invalid stress-strain curve dimensions")
  }
  let true_strain : Array[Double] = []
  let true_stress : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let eps_e = curve.strain[i]
    let sig_e = curve.stress_mpa[i]
    if !is_finite(eps_e) || !is_finite(sig_e) {
      raise InvalidCurve(
        "stress-strain curve contains non-finite value at \{i}",
      )
    }
    let stretch = 1.0 + eps_e
    if stretch <= 0.0 {
      raise InvalidCurve(
        "engineering strain must be > -1.0 for true strain conversion at index \{i}",
      )
    }
    true_strain.push(@math.ln(stretch))
    true_stress.push(sig_e * stretch)
  }
  { strain: true_strain, stress_mpa: true_stress, }
}

///|
/// Ordinary least-squares linear fit `y = slope * x + intercept`, returning
/// `(slope, intercept, r_squared)`.
fn ols_linear_fit(
  xs : Array[Double],
  ys : Array[Double],
) -> (Double, Double, Double) raise MechanicsError {
  let n = xs.length()
  if n < 2 || n != ys.length() {
    raise InvalidCurve("linear regression requires at least 2 points")
  }
  let nf = n.to_double()
  let mut sum_x = 0.0
  let mut sum_y = 0.0
  for i = 0; i < n; i = i + 1 {
    sum_x += xs[i]
    sum_y += ys[i]
  }
  let mean_x = sum_x / nf
  let mean_y = sum_y / nf
  let mut sxx = 0.0
  let mut sxy = 0.0
  let mut syy = 0.0
  for i = 0; i < n; i = i + 1 {
    let dx = xs[i] - mean_x
    let dy = ys[i] - mean_y
    sxx += dx * dx
    sxy += dx * dy
    syy += dy * dy
  }
  if sxx <= 1.0e-30 {
    raise InvalidCurve("zero variance in independent variable for linear fit")
  }
  let slope = sxy / sxx
  let intercept = mean_y - slope * mean_x
  let mut ss_res = 0.0
  for i = 0; i < n; i = i + 1 {
    let pred = slope * xs[i] + intercept
    let r = ys[i] - pred
    ss_res += r * r
  }
  let r_squared = if syy <= 1.0e-30 {
    if ss_res <= 1.0e-30 {
      1.0
    } else {
      0.0
    }
  } else {
    let r2 = 1.0 - ss_res / syy
    if r2 > 1.0 {
      1.0
    } else {
      r2
    }
  }
  (slope, intercept, r_squared)
}

///|
/// Evaluates OLS `(slope, intercept, r_squared)` from online Welford/Chan centered
/// moments `(mean_x, mean_y, m2_x, m2_y, c_xy)` in O(1) time with zero allocations.
fn ols_from_moments(
  mean_x : Double,
  mean_y : Double,
  m2_x : Double,
  m2_y : Double,
  c_xy : Double,
) -> (Double, Double, Double) raise MechanicsError {
  if m2_x <= 1.0e-30 {
    raise InvalidCurve("zero variance in independent variable for linear fit")
  }
  let slope = c_xy / m2_x
  let intercept = mean_y - slope * mean_x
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
  (slope, intercept, r_squared)
}

///|
/// Automatically identifies the initial linear elastic region in `[0..uts_idx]`
/// in O(n) time with zero heap allocations via online Welford/Chan OLS updates,
/// returning `(slope_mpa, intercept_mpa, r_squared)`.
fn auto_fit_elastic_region(
  strain : Array[Double],
  stress : Array[Double],
  uts_idx : Int32,
  uts_mpa : Double,
) -> (Double, Double, Double) raise MechanicsError {
  // Start at the first non-negative strain point if the curve begins at/above 0
  let start_idx : Int32 = 0
  if uts_idx <= start_idx {
    raise InvalidCurve(
      "UTS occurs at the first data point; cannot identify linear elastic region",
    )
  }
  // Find maximum index up to UTS whose stress does not exceed 70% of UTS
  let mut cap_idx : Int32 = start_idx + 1
  for i = start_idx + 1; i <= uts_idx; i = i + 1 {
    if stress[i] <= 0.7 * uts_mpa {
      cap_idx = i
    } else {
      break
    }
  }
  let min_end : Int32 = if start_idx + 2 <= uts_idx {
    start_idx + 2
  } else {
    uts_idx
  }
  if cap_idx < min_end {
    cap_idx = min_end
  }

  // Initial reference slope from the earliest valid linear segment
  let mut init_end = min_end
  while init_end < cap_idx &&
        (strain[init_end] - strain[start_idx]).abs() <= 1.0e-15 {
    init_end = init_end + 1
  }

  // Online Welford/Chan centered moments over [start_idx .. cur_end]
  let mut count : Int32 = 0
  let mut mean_x = 0.0
  let mut mean_y = 0.0
  let mut m2_x = 0.0
  let mut m2_y = 0.0
  let mut c_xy = 0.0
  for i = start_idx; i <= init_end; i = i + 1 {
    count = count + 1
    let x = strain[i]
    let y = stress[i]
    let dx = x - mean_x
    let dy = y - mean_y
    let inv_k = 1.0 / count.to_double()
    mean_x = mean_x + dx * inv_k
    mean_y = mean_y + dy * inv_k
    let dx2 = x - mean_x
    let dy2 = y - mean_y
    m2_x = m2_x + dx * dx2
    m2_y = m2_y + dy * dy2
    c_xy = c_xy + dx * dy2
  }
  let (init_slope, init_intercept, init_r2) = ols_from_moments(
    mean_x, mean_y, m2_x, m2_y, c_xy,
  )

  // Grow elastic window while strictly linear (R^2 >= 0.9995), local tangent slope stays
  // within 5% of initial slope, and cumulative OLS slope stays within 0.5% of initial slope.
  if init_slope > 0.0 && init_r2 >= 0.9995 {
    let mut best_slope = init_slope
    let mut best_intercept = init_intercept
    let mut best_r2 = init_r2
    let lo_local = 0.95 * init_slope
    let hi_local = 1.05 * init_slope
    let lo_cum = 0.995 * init_slope
    let hi_cum = 1.005 * init_slope
    for end_i = init_end + 1; end_i <= cap_idx; end_i = end_i + 1 {
      let x = strain[end_i]
      let y = stress[end_i]
      let de = x - strain[end_i - 1]
      if de > 1.0e-15 {
        let local_slope = (y - stress[end_i - 1]) / de
        if local_slope < lo_local || local_slope > hi_local {
          break
        }
      }
      count = count + 1
      let dx = x - mean_x
      let dy = y - mean_y
      let inv_k = 1.0 / count.to_double()
      mean_x = mean_x + dx * inv_k
      mean_y = mean_y + dy * inv_k
      let dx2 = x - mean_x
      let dy2 = y - mean_y
      m2_x = m2_x + dx * dx2
      m2_y = m2_y + dy * dy2
      c_xy = c_xy + dx * dy2
      let (m, b, r2) = ols_from_moments(mean_x, mean_y, m2_x, m2_y, c_xy)
      if r2 >= 0.9995 && m >= lo_cum && m <= hi_cum {
        best_slope = m
        best_intercept = b
        best_r2 = r2
      } else {
        break
      }
    }
    return (best_slope, best_intercept, best_r2)
  }

  // Fallback for noisy experimental curves: use points up to 40% of UTS (at least 3 points)
  let mut fallback_end : Int32 = min_end
  for i = start_idx + 1; i <= uts_idx; i = i + 1 {
    if stress[i] <= 0.4 * uts_mpa {
      if i > fallback_end {
        fallback_end = i
      }
    } else {
      break
    }
  }
  if fallback_end >= init_end {
    for i = init_end + 1; i <= fallback_end; i = i + 1 {
      count = count + 1
      let x = strain[i]
      let y = stress[i]
      let dx = x - mean_x
      let dy = y - mean_y
      let inv_k = 1.0 / count.to_double()
      mean_x = mean_x + dx * inv_k
      mean_y = mean_y + dy * inv_k
      let dx2 = x - mean_x
      let dy2 = y - mean_y
      m2_x = m2_x + dx * dx2
      m2_y = m2_y + dy * dy2
      c_xy = c_xy + dx * dy2
    }
    return ols_from_moments(mean_x, mean_y, m2_x, m2_y, c_xy)
  }
  let mut fb_count : Int32 = 0
  let mut fb_mx = 0.0
  let mut fb_my = 0.0
  let mut fb_m2x = 0.0
  let mut fb_m2y = 0.0
  let mut fb_cxy = 0.0
  for i = start_idx; i <= fallback_end; i = i + 1 {
    fb_count = fb_count + 1
    let x = strain[i]
    let y = stress[i]
    let dx = x - fb_mx
    let dy = y - fb_my
    let inv_k = 1.0 / fb_count.to_double()
    fb_mx = fb_mx + dx * inv_k
    fb_my = fb_my + dy * inv_k
    let dx2 = x - fb_mx
    let dy2 = y - fb_my
    fb_m2x = fb_m2x + dx * dx2
    fb_m2y = fb_m2y + dy * dy2
    fb_cxy = fb_cxy + dx * dy2
  }
  ols_from_moments(fb_mx, fb_my, fb_m2x, fb_m2y, fb_cxy)
}

///|
/// Trapezoidal integral of stress (MPa) over strain (m/m) up to `max_strain`,
/// returning energy density in MJ/m^3 (`1 MPa * 1 m/m = 1 MJ/m^3`).
fn trapz_up_to(
  strain : Array[Double],
  stress : Array[Double],
  max_strain : Double,
  end_stress : Double,
) -> Double {
  let n = strain.length()
  let mut area = 0.0
  for i = 0; i < n - 1; i = i + 1 {
    let x0 = strain[i]
    let x1 = strain[i + 1]
    if x0 >= max_strain {
      break
    }
    if x1 <= max_strain {
      area += 0.5 * (stress[i] + stress[i + 1]) * (x1 - x0)
    } else {
      area += 0.5 * (stress[i] + end_stress) * (max_strain - x0)
      break
    }
  }
  area
}

///|
/// Analyzes a uniaxial engineering stress-strain curve to extract Young's modulus (GPa),
/// offset yield strength (MPa) and yield strain (default 0.2% offset), ultimate tensile
/// strength (MPa), uniform elongation, fracture elongation, modulus of resilience (MJ/m^3,
/// trapezoidal integral up to `yield_strain`), toughness (MJ/m^3, full trapezoidal integral),
/// and elastic linear-fit `R^2`.
pub fn analyze_tensile(
  curve : StressStrainCurve,
  elastic_max_strain? : Double,
  offset_strain~ : Double = 0.002,
) -> TensileProperties raise MechanicsError {
  let n = curve.strain.length()
  if n != curve.stress_mpa.length() || n < 3 {
    raise InvalidCurve("tensile analysis requires at least 3 data points")
  }
  if !is_finite(offset_strain) || offset_strain <= 0.0 {
    raise InvalidParameter("offset_strain must be positive finite")
  }
  for i = 0; i < n; i = i + 1 {
    if !is_finite(curve.strain[i]) || !is_finite(curve.stress_mpa[i]) {
      raise InvalidCurve(
        "stress-strain curve contains non-finite value at \{i}",
      )
    }
    if i > 0 && curve.strain[i] < curve.strain[i - 1] - 1.0e-12 {
      raise InvalidCurve(
        "strain must be monotonically non-decreasing (decreased at index \{i})",
      )
    }
  }

  // Locate ultimate tensile strength (UTS) and uniform elongation
  let mut uts_idx : Int32 = 0
  let mut uts_mpa = curve.stress_mpa[0]
  for i = 1; i < n; i = i + 1 {
    if curve.stress_mpa[i] > uts_mpa {
      uts_mpa = curve.stress_mpa[i]
      uts_idx = i
    }
  }
  if uts_mpa <= 0.0 {
    raise InvalidCurve("ultimate tensile strength must be positive")
  }
  let uniform_elongation = curve.strain[uts_idx]
  let fracture_elongation = curve.strain[n - 1]

  // Fit initial linear elastic region
  let (slope_mpa, intercept_mpa, elastic_r_squared) = match elastic_max_strain {
    Some(emax) => {
      if !is_finite(emax) || emax <= 0.0 {
        raise InvalidParameter("elastic_max_strain must be positive finite")
      }
      let xs : Array[Double] = []
      let ys : Array[Double] = []
      for i = 0; i < n; i = i + 1 {
        if curve.strain[i] <= emax {
          xs.push(curve.strain[i])
          ys.push(curve.stress_mpa[i])
        }
      }
      if xs.length() < 2 {
        raise InvalidCurve(
          "fewer than 2 points found within elastic_max_strain=\{emax}",
        )
      }
      ols_linear_fit(xs, ys)
    }
    None =>
      auto_fit_elastic_region(curve.strain, curve.stress_mpa, uts_idx, uts_mpa)
  }
  if !is_finite(slope_mpa) || slope_mpa <= 0.0 {
    raise InvalidCurve("fitted Young's modulus must be positive")
  }
  let young_modulus_gpa = slope_mpa / 1000.0

  // Find exact intersection of stress-strain curve with offset line:
  // sigma_offset(eps) = E_mpa * (eps - offset_strain) + intercept_mpa
  let mut found_yield = false
  let mut yield_strain = 0.0
  let mut yield_strength_02_mpa = 0.0
  for i = 0; i < n - 1; i = i + 1 {
    let e0 = curve.strain[i]
    let e1 = curve.strain[i + 1]
    let s0 = curve.stress_mpa[i]
    let s1 = curve.stress_mpa[i + 1]
    let g0 = s0 - (slope_mpa * (e0 - offset_strain) + intercept_mpa)
    let g1 = s1 - (slope_mpa * (e1 - offset_strain) + intercept_mpa)
    if g0 >= 0.0 && g1 <= 0.0 {
      let denom = g0 - g1
      let t = if denom.abs() <= 1.0e-30 { 0.0 } else { g0 / denom }
      yield_strain = e0 + t * (e1 - e0)
      yield_strength_02_mpa = s0 + t * (s1 - s0)
      found_yield = true
      break
    }
  }
  if !found_yield {
    raise InvalidCurve(
      "stress-strain curve does not intersect the \{offset_strain} offset yield line",
    )
  }

  // Trapezoidal integration in MJ/m^3 (1 MPa * 1 m/m = 1 MJ/m^3)
  let toughness_mj_m3 = trapz_up_to(
    curve.strain,
    curve.stress_mpa,
    fracture_elongation,
    curve.stress_mpa[n - 1],
  )
  let resilience_mj_m3 = trapz_up_to(
    curve.strain,
    curve.stress_mpa,
    yield_strain,
    yield_strength_02_mpa,
  )
  {
    young_modulus_gpa,
    yield_strength_02_mpa,
    yield_strain,
    uts_mpa,
    uniform_elongation,
    fracture_elongation,
    toughness_mj_m3,
    resilience_mj_m3,
    elastic_r_squared,
  }
}

///|
/// Fits the Hollomon power-law work-hardening relation `sigma_t = K * eps_t^n`
/// over `[strain_min, strain_max]` via log-log ordinary least squares.
pub fn fit_hollomon(
  true_curve : StressStrainCurve,
  strain_min : Double,
  strain_max : Double,
) -> HollomonResult raise MechanicsError {
  if !is_finite(strain_min) ||
    !is_finite(strain_max) ||
    strain_min <= 0.0 ||
    strain_max <= strain_min {
    raise InvalidParameter(
      "fit_hollomon requires 0 < strain_min < strain_max (finite)",
    )
  }
  let n_pts = true_curve.strain.length()
  if n_pts != true_curve.stress_mpa.length() || n_pts < 2 {
    raise InvalidCurve("invalid true stress-strain curve")
  }
  let log_eps : Array[Double] = []
  let log_sig : Array[Double] = []
  for i = 0; i < n_pts; i = i + 1 {
    let e = true_curve.strain[i]
    let sig = true_curve.stress_mpa[i]
    if e >= strain_min && e <= strain_max {
      if !is_finite(e) || !is_finite(sig) || e <= 0.0 || sig <= 0.0 {
        raise InvalidCurve(
          "Hollomon fit requires strictly positive finite strain and stress in fit window",
        )
      }
      log_eps.push(@math.ln(e))
      log_sig.push(@math.ln(sig))
    }
  }
  if log_eps.length() < 2 {
    raise InvalidCurve(
      "fewer than 2 points in Hollomon window [\{strain_min}, \{strain_max}]",
    )
  }
  let (hardening_exponent_n, ln_k, r_squared) = ols_linear_fit(log_eps, log_sig)
  let strength_coeff_k_mpa = @math.exp(ln_k)
  { strength_coeff_k_mpa, hardening_exponent_n, r_squared, }
}
