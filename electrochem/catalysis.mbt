///|
/// Electrocatalysis analytics: ohmic iR drop compensation, RHE potential conversion,
/// Butler-Volmer Tafel analysis, overpotential at target current density (`eta_10`),
/// and double-layer capacitance (`C_dl`) / ECSA roughness factor estimation.

///|
/// Result of Tafel linear regression `eta = intercept_v + (tafel_slope_mv_dec / 1000) * log10(|j|)`.
///
/// Note: `transfer_coeff` is the **apparent charge-transfer coefficient** `alpha * n`
/// computed as `(R * T * ln(10)) / (F * |b|)`, because the Tafel slope
/// `b = 2.303 * R * T / (alpha * n * F)` depends only on the product `alpha * n` and
/// cannot separate the symmetry factor `alpha` from the electron-transfer number `n`
/// without independent knowledge of `n`.
#derive(Eq, Debug)
pub(all) struct TafelResult {
  tafel_slope_mv_dec : Double
  exchange_current_density : Double
  /// Apparent charge-transfer coefficient `alpha * n = (R * T * ln(10)) / (F * |b|)`.
  transfer_coeff : Double
  intercept_v : Double
  r_squared : Double
}

///|
/// Result of full nonlinear Butler-Volmer kinetic fitting:
/// `j(eta) = j0 * [exp(alpha_a * n * F * eta / (R * T)) - exp(-alpha_c * n * F * eta / (R * T))]`.
#derive(Debug)
pub(all) struct ButlerVolmerResult {
  j0_ma_cm2 : Double
  alpha_anodic : Double
  alpha_cathodic : Double
  r_squared : Double
  converged : Bool
  y_calc : Array[Double]
}

///|
/// Applies ohmic drop (`iR`) compensation to measured potentials:
/// `E_corr[k] = E_meas[k] - compensation_fraction * I[k] * R_u`.
/// Works for both anodic (`I > 0`) and cathodic (`I < 0`) polarization curves.
pub fn ir_compensate(
  potentials_v : Array[Double],
  currents_a : Array[Double],
  r_u_ohm : Double,
  compensation_fraction~ : Double = 1.0,
) -> Array[Double] raise ElectrochemError {
  let n = potentials_v.length()
  if n == 0 || n != currents_a.length() {
    raise InvalidData(
      "ir_compensate requires non-empty arrays with matching potentials_v and currents_a lengths",
    )
  }
  validate_finite_array(potentials_v, "potentials_v")
  validate_finite_array(currents_a, "currents_a")
  if !is_finite(r_u_ohm) || r_u_ohm < 0.0 {
    raise InvalidParameter("r_u_ohm must be non-negative and finite")
  }
  if !is_finite(compensation_fraction) ||
    compensation_fraction < 0.0 ||
    compensation_fraction > 1.0 {
    raise InvalidParameter(
      "compensation_fraction must be finite and within [0.0, 1.0]",
    )
  }
  let factor = compensation_fraction * r_u_ohm
  Array::makei(n, fn(i) { potentials_v[i] - factor * currents_a[i] })
}

///|
/// Converts a potential measured against a reference electrode (with standard potential
/// `ref_potential_vs_she_v` vs SHE, e.g. `+0.197 V` for Ag/AgCl sat. KCl) to the
/// Reversible Hydrogen Electrode (RHE) scale:
/// `E_RHE = E_meas + E_ref^0 + (R * T * ln(10) / F) * pH`.
pub fn to_rhe(
  potential_v : Double,
  ref_potential_vs_she_v : Double,
  ph : Double,
  temp_k~ : Double = 298.15,
) -> Double {
  let nernst_slope = GAS_CONST_J_MOL_K * temp_k * LN_10 / FARADAY_C_MOL
  potential_v + ref_potential_vs_she_v + nernst_slope * ph
}

///|
/// Fits the linear Tafel relation `eta = a + b * log10(|j|)` within `[log_j_min, log_j_max]`.
///
/// Computes:
/// - `tafel_slope_mv_dec = 1000 * b` (mV/dec)
/// - `exchange_current_density = 10^(-a / b)` (in the same units as `current_density_ma_cm2`)
/// - `transfer_coeff = (R * T * ln(10)) / (F * |b|)` — the apparent charge-transfer
///   coefficient `alpha * n` (since the Tafel slope `b = 2.303 * R * T / (alpha * n * F)`
///   cannot separate `alpha` and `n` without knowing `n`)
pub fn fit_tafel(
  overpotential_v : Array[Double],
  current_density_ma_cm2 : Array[Double],
  log_j_min~ : Double = -1.0e9,
  log_j_max~ : Double = 1.0e9,
  temp_k~ : Double = 298.15,
) -> TafelResult raise ElectrochemError {
  let n = overpotential_v.length()
  if n < 2 || n != current_density_ma_cm2.length() {
    raise InvalidData(
      "fit_tafel requires at least 2 matching (overpotential_v, current_density_ma_cm2) points",
    )
  }
  validate_finite_array(overpotential_v, "overpotential_v")
  validate_finite_array(current_density_ma_cm2, "current_density_ma_cm2")
  validate_positive_finite(temp_k, "temp_k")
  if !is_finite(log_j_min) || !is_finite(log_j_max) || log_j_min >= log_j_max {
    raise InvalidParameter(
      "log_j_min and log_j_max must be finite with log_j_min < log_j_max",
    )
  }
  let log_js : Array[Double] = []
  let etas : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    let abs_j = current_density_ma_cm2[i].abs()
    if abs_j > 0.0 {
      let lj = @math.ln(abs_j) / LN_10
      if lj >= log_j_min && lj <= log_j_max {
        log_js.push(lj)
        etas.push(overpotential_v[i])
      }
    }
  }
  if log_js.length() < 2 {
    raise InvalidData(
      "fewer than 2 valid non-zero current points inside [log_j_min, log_j_max]",
    )
  }
  let (b_v, intercept_v, r_squared) = ols_linear_fit(log_js, etas)
  if b_v.abs() <= 1.0e-15 {
    raise FitFailed("Tafel regression produced a zero slope")
  }
  let tafel_slope_mv_dec = b_v * 1000.0
  let exchange_current_density = @math.pow(10.0, -intercept_v / b_v)
  let transfer_coeff = GAS_CONST_J_MOL_K *
    temp_k *
    LN_10 /
    (FARADAY_C_MOL * b_v.abs())
  {
    tafel_slope_mv_dec,
    exchange_current_density,
    transfer_coeff,
    intercept_v,
    r_squared,
  }
}

///|
/// Searches adjacent `(overpotential_v, current_density_ma_cm2)` segments for a linear
/// crossing of `target`. When `branch_sign > 0`, restricts to anodic segments (`j0 >= 0 && j1 >= 0`);
/// when `branch_sign < 0`, restricts to cathodic segments (`j0 <= 0 && j1 <= 0`); when `0`,
/// accepts any signed crossing across adjacent points.
fn find_crossing_interp(
  overpotential_v : Array[Double],
  current_density_ma_cm2 : Array[Double],
  target : Double,
  branch_sign : Int32,
) -> Double? {
  let n = overpotential_v.length()
  for i = 0; i < n - 1; i = i + 1 {
    let j0 = current_density_ma_cm2[i]
    let j1 = current_density_ma_cm2[i + 1]
    if branch_sign > 0 && (j0 < 0.0 || j1 < 0.0) {
      continue
    }
    if branch_sign < 0 && (j0 > 0.0 || j1 > 0.0) {
      continue
    }
    if j0 == target {
      return Some(overpotential_v[i])
    }
    if j1 == target {
      return Some(overpotential_v[i + 1])
    }
    if (j0 < target && target < j1) || (j0 > target && target > j1) {
      let t = (target - j0) / (j1 - j0)
      return Some(
        overpotential_v[i] + t * (overpotential_v[i + 1] - overpotential_v[i]),
      )
    }
  }
  None
}

///|
/// Linearly interpolates the overpotential required to reach `target_j_ma_cm2`
/// (commonly `10.0 mA/cm^2` for `eta_10` in OER/HER electrocatalysis).
///
/// Supports pure anodic, pure cathodic, and mixed-sign polarization curves containing both
/// cathodic (`j < 0`) and anodic (`j > 0`) branches:
/// - When `target_j_ma_cm2 < 0`, searches crossings of `target_j_ma_cm2` on the cathodic
///   branch (`j <= 0`, falling back to any signed crossing across zero).
/// - When `target_j_ma_cm2 > 0`, searches crossings of `target_j_ma_cm2` on the anodic
///   branch (`j >= 0`, falling back to any signed crossing across zero). If no positive
///   crossing exists and the curve is cathodic-dominated (`max_j < 0.25 * target_j_ma_cm2`,
///   such as an HER sweep with small positive OCV/capacitive current), falls back to
///   `-target_j_ma_cm2` on the cathodic branch.
pub fn overpotential_at_current(
  overpotential_v : Array[Double],
  current_density_ma_cm2 : Array[Double],
  target_j_ma_cm2~ : Double = 10.0,
) -> Double raise ElectrochemError {
  let n = overpotential_v.length()
  if n < 2 || n != current_density_ma_cm2.length() {
    raise InvalidData(
      "overpotential_at_current requires at least 2 matching points",
    )
  }
  validate_finite_array(overpotential_v, "overpotential_v")
  validate_finite_array(current_density_ma_cm2, "current_density_ma_cm2")
  if !is_finite(target_j_ma_cm2) {
    raise InvalidParameter("target_j_ma_cm2 must be finite")
  }
  if target_j_ma_cm2 < 0.0 {
    match
      find_crossing_interp(
        overpotential_v, current_density_ma_cm2, target_j_ma_cm2, -1,
      ) {
      Some(eta) => return eta
      None => ()
    }
    match
      find_crossing_interp(
        overpotential_v, current_density_ma_cm2, target_j_ma_cm2, 0,
      ) {
      Some(eta) => return eta
      None => ()
    }
  } else if target_j_ma_cm2 > 0.0 {
    match
      find_crossing_interp(
        overpotential_v, current_density_ma_cm2, target_j_ma_cm2, 1,
      ) {
      Some(eta) => return eta
      None => ()
    }
    match
      find_crossing_interp(
        overpotential_v, current_density_ma_cm2, target_j_ma_cm2, 0,
      ) {
      Some(eta) => return eta
      None => ()
    }
    let mut max_j = current_density_ma_cm2[0]
    for j in current_density_ma_cm2 {
      if j > max_j {
        max_j = j
      }
    }
    if max_j < 0.25 * target_j_ma_cm2 {
      match
        find_crossing_interp(
          overpotential_v,
          current_density_ma_cm2,
          -target_j_ma_cm2,
          -1,
        ) {
        Some(eta) => return eta
        None => ()
      }
      match
        find_crossing_interp(
          overpotential_v,
          current_density_ma_cm2,
          -target_j_ma_cm2,
          0,
        ) {
        Some(eta) => return eta
        None => ()
      }
    }
  } else {
    match
      find_crossing_interp(overpotential_v, current_density_ma_cm2, 0.0, 0) {
      Some(eta) => return eta
      None => ()
    }
  }
  raise InvalidData(
    "current_density_ma_cm2 never reaches target_j_ma_cm2 = \{target_j_ma_cm2}",
  )
}

///|
/// Estimates the electrochemical double-layer capacitance `C_dl` (mF/cm^2) and ECSA roughness factor
/// `R_f = C_dl / C_s` from non-Faradaic CV current-density separation `Delta j = j_a - j_c` (mA/cm^2)
/// versus scan rate `nu` (V/s) via `Delta j / 2 = C_dl * nu`.
///
/// Default `specific_capacitance_mf_cm2 = 0.04` (`40 uF/cm^2`, McCrory benchmark).
/// Returns `(c_dl_mf_cm2, ecsa_roughness_factor, r_squared)`.
pub fn estimate_cdl_ecsa(
  scan_rates_v_s : Array[Double],
  delta_j_ma_cm2 : Array[Double],
  specific_capacitance_mf_cm2~ : Double = 0.04,
) -> (Double, Double, Double) raise ElectrochemError {
  let n = scan_rates_v_s.length()
  if n < 2 || n != delta_j_ma_cm2.length() {
    raise InvalidData(
      "estimate_cdl_ecsa requires at least 2 matching (scan_rate, delta_j) pairs",
    )
  }
  validate_finite_array(scan_rates_v_s, "scan_rates_v_s")
  validate_finite_array(delta_j_ma_cm2, "delta_j_ma_cm2")
  validate_positive_finite(
    specific_capacitance_mf_cm2, "specific_capacitance_mf_cm2",
  )
  let half_dj = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    if scan_rates_v_s[i] <= 0.0 {
      raise InvalidData("all scan_rates_v_s must be strictly positive")
    }
    half_dj[i] = 0.5 * delta_j_ma_cm2[i]
  }
  let (c_dl, _intercept, r_squared) = ols_linear_fit(scan_rates_v_s, half_dj)
  if c_dl < 0.0 {
    raise FitFailed(
      "estimate_cdl_ecsa produced negative double-layer capacitance slope",
    )
  }
  let ecsa_roughness_factor = c_dl / specific_capacitance_mf_cm2
  (c_dl, ecsa_roughness_factor, r_squared)
}

///|
fn bv_clamped_exp(x : Double) -> Double {
  let clamped = if x > 120.0 { 120.0 } else if x < -120.0 { -120.0 } else { x }
  @math.exp(clamped)
}

///|
fn bv_eval_point(
  j0 : Double,
  alpha_a : Double,
  alpha_c : Double,
  f_coeff : Double,
  eta : Double,
) -> Double {
  j0 *
  (
    bv_clamped_exp(alpha_a * f_coeff * eta) -
    bv_clamped_exp(-alpha_c * f_coeff * eta)
  )
}

///|
/// Fits the full nonlinear Butler-Volmer kinetic equation across both low and high
/// overpotential regimes via Levenberg-Marquardt nonlinear least squares (`@fit.fit_array`):
/// `j(eta) = j0 * [exp(alpha_a * n * F * eta / (R * T)) - exp(-alpha_c * n * F * eta / (R * T))]`.
///
/// When `constrain_sum_one` is `true` (default), enforces `alpha_a + alpha_c = 1`
/// (elementary single-step electron transfer). When `false`, `alpha_a` and `alpha_c`
/// are fitted independently.
pub fn fit_butler_volmer(
  overpotential_v : Array[Double],
  current_density_ma_cm2 : Array[Double],
  n_electrons~ : Double = 1.0,
  temp_k~ : Double = 298.15,
  constrain_sum_one~ : Bool = true,
) -> ButlerVolmerResult raise ElectrochemError {
  let n = overpotential_v.length()
  let min_pts = if constrain_sum_one { 2 } else { 3 }
  if n < min_pts || n != current_density_ma_cm2.length() {
    raise InvalidData(
      "fit_butler_volmer requires at least \{min_pts} matching (overpotential_v, current_density_ma_cm2) points",
    )
  }
  validate_finite_array(overpotential_v, "overpotential_v")
  validate_finite_array(current_density_ma_cm2, "current_density_ma_cm2")
  validate_positive_finite(n_electrons, "n_electrons")
  validate_positive_finite(temp_k, "temp_k")

  let f_coeff = n_electrons * FARADAY_C_MOL / (GAS_CONST_J_MOL_K * temp_k)

  // Coarse grid initialization exploiting exact linearity in j0 for fixed (alpha_a, alpha_c)
  let mut best_sse = 1.0e300
  let mut init_j0 = 1.0e-3
  let mut init_aa = 0.5
  let mut init_ac = 0.5
  let mut found_init = false

  let eval_grid_candidate = fn(aa : Double, ac : Double) {
    let mut num = 0.0
    let mut den = 0.0
    for i = 0; i < n; i = i + 1 {
      let g = bv_clamped_exp(aa * f_coeff * overpotential_v[i]) -
        bv_clamped_exp(-ac * f_coeff * overpotential_v[i])
      num += current_density_ma_cm2[i] * g
      den += g * g
    }
    if den > 1.0e-30 && num > 0.0 {
      let cand_j0 = num / den
      if is_finite(cand_j0) && cand_j0 > 1.0e-15 && cand_j0 < 1.0e10 {
        let mut sse = 0.0
        for i = 0; i < n; i = i + 1 {
          let pred = bv_eval_point(cand_j0, aa, ac, f_coeff, overpotential_v[i])
          let r = pred - current_density_ma_cm2[i]
          sse += r * r
        }
        if is_finite(sse) && sse < best_sse {
          best_sse = sse
          init_j0 = cand_j0
          init_aa = aa
          init_ac = ac
          found_init = true
        }
      }
    }
  }

  if constrain_sum_one {
    let grid = [0.15, 0.3, 0.45, 0.5, 0.55, 0.7, 0.85]
    for aa in grid {
      eval_grid_candidate(aa, 1.0 - aa)
    }
  } else {
    let grid = [0.2, 0.4, 0.6, 0.8]
    for aa in grid {
      for ac in grid {
        eval_grid_candidate(aa, ac)
      }
    }
  }
  if !found_init {
    // Fallback from maximum current magnitude
    let mut max_j = 0.0
    for j in current_density_ma_cm2 {
      if j.abs() > max_j {
        max_j = j.abs()
      }
    }
    if max_j > 0.0 {
      init_j0 = (max_j * 0.1).max(1.0e-9)
    }
  }

  let log_j0_min = -35.0
  let log_j0_max = 25.0
  let raw_log_j0 = @math.ln(init_j0)
  let log_j0_init = if raw_log_j0 < log_j0_min {
    log_j0_min + 0.1
  } else if raw_log_j0 > log_j0_max {
    log_j0_max - 0.1
  } else {
    raw_log_j0
  }

  let params : Array[@fit.Parameter] = if constrain_sum_one {
    [
      @fit.Parameter::new(
        "log_j0",
        log_j0_init,
        min=log_j0_min,
        max=log_j0_max,
        vary=true,
        scale=0.5,
      ),
      @fit.Parameter::new(
        "alpha_anodic",
        init_aa,
        min=1.0e-4,
        max=1.0 - 1.0e-4,
        vary=true,
        scale=0.1,
      ),
    ]
  } else {
    [
      @fit.Parameter::new(
        "log_j0",
        log_j0_init,
        min=log_j0_min,
        max=log_j0_max,
        vary=true,
        scale=0.5,
      ),
      @fit.Parameter::new(
        "alpha_anodic",
        init_aa,
        min=1.0e-4,
        max=5.0,
        vary=true,
        scale=0.1,
      ),
      @fit.Parameter::new(
        "alpha_cathodic",
        init_ac,
        min=1.0e-4,
        max=5.0,
        vary=true,
        scale=0.1,
      ),
    ]
  }

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let j0 = @math.exp(p[0])
    let aa = p[1]
    let ac = if constrain_sum_one { 1.0 - aa } else { p[2] }
    Array::makei(n, fn(i) {
      bv_eval_point(j0, aa, ac, f_coeff, overpotential_v[i]) -
      current_density_ma_cm2[i]
    })
  }

  let fit = @fit.fit_array(
    params,
    residual_fn,
    ftol=1.0e-12,
    xtol=1.0e-12,
    gtol=1.0e-12,
    max_iter=500,
  ) catch {
    e => raise FitFailed("Butler-Volmer nonlinear fit failed: \{e}")
  }

  let j0_ma_cm2 = @math.exp(fit.values[0])
  let alpha_anodic = fit.values[1]
  let alpha_cathodic = if constrain_sum_one {
    1.0 - alpha_anodic
  } else {
    fit.values[2]
  }
  let y_calc = Array::makei(n, fn(i) {
    bv_eval_point(
      j0_ma_cm2,
      alpha_anodic,
      alpha_cathodic,
      f_coeff,
      overpotential_v[i],
    )
  })

  let mut sum_y = 0.0
  for i = 0; i < n; i = i + 1 {
    sum_y += current_density_ma_cm2[i]
  }
  let mean_y = sum_y / n.to_double()
  let mut ss_res = 0.0
  let mut ss_tot = 0.0
  for i = 0; i < n; i = i + 1 {
    let dr = current_density_ma_cm2[i] - y_calc[i]
    let dt = current_density_ma_cm2[i] - mean_y
    ss_res += dr * dr
    ss_tot += dt * dt
  }
  let r_squared = if ss_tot <= 1.0e-30 {
    if ss_res <= 1.0e-30 {
      1.0
    } else {
      0.0
    }
  } else {
    let r2 = 1.0 - ss_res / ss_tot
    if r2 < 0.0 {
      0.0
    } else if r2 > 1.0 {
      1.0
    } else {
      r2
    }
  }

  {
    j0_ma_cm2,
    alpha_anodic,
    alpha_cathodic,
    r_squared,
    converged: fit.converged,
    y_calc,
  }
}
