///|
/// DSC / DTA Analysis:
/// - ASTM E1356 / ISO 11357-2 glass transition (`analyze_glass_transition`):
///   glassy & rubbery linear baselines, half-step midpoint T_g, extrapolated onset/endset, and Delta C_p.
/// - ASTM E793 / ISO 11357-3 melting/crystallization peak integration (`analyze_dsc_peak`):
///   linear or iterative tangential sigmoidal baseline, exact Simpson enthalpy in J/g, and tangent onset/endset.
/// - Semi-crystalline polymer degree of crystallinity (`crystallinity_percent`).

///|
/// Computes a smooth first derivative `dy/dx` on an arbitrary window `(xs, ys)`
/// using Savitzky-Golay differentiation when enough points exist, falling back to
/// second-order finite differences on very short windows.
fn smooth_derivative_xy(
  xs : Array[Double],
  ys : Array[Double],
) -> Array[Double] raise ThermalError {
  let n = xs.length()
  if n < 2 {
    raise AnalysisFailed("derivative requires at least 2 points")
  }
  if n >= 5 {
    // Choose a small odd window (5 or 7) scaled conservatively to avoid broadening narrow peaks
    let mut win = if n >= 25 { 7 } else { 5 }
    if win > n {
      win = if n % 2 == 1 { n } else { n - 1 }
    }
    if win >= 5 {
      return @signal.savgol_filter_xy(xs, ys, win, 3, deriv=1) catch {
        e => raise AnalysisFailed("Savitzky-Golay derivative failed: \{e}")
      }
    }
  }
  // Finite-difference fallback for 2..4 points
  let out = Array::make(n, 0.0)
  out[0] = (ys[1] - ys[0]) / (xs[1] - xs[0])
  out[n - 1] = (ys[n - 1] - ys[n - 2]) / (xs[n - 1] - xs[n - 2])
  for i = 1; i < n - 1; i = i + 1 {
    out[i] = (ys[i + 1] - ys[i - 1]) / (xs[i + 1] - xs[i - 1])
  }
  out
}

///|
/// Extracts slice indices `[i_start, i_end]` where `t_low <= temp_c[i] <= t_high`.
fn find_temp_window(
  temp_c : Array[Double],
  t_low : Double,
  t_high : Double,
) -> (Int32, Int32) raise ThermalError {
  if !is_finite(t_low) || !is_finite(t_high) || t_low >= t_high {
    raise InvalidParameter(
      "temperature window requires finite t_low_c < t_high_c",
    )
  }
  let n = temp_c.length()
  let mut i_start = -1
  let mut i_end = -1
  for i = 0; i < n; i = i + 1 {
    let t = temp_c[i]
    if t >= t_low && t <= t_high {
      if i_start < 0 {
        i_start = i
      }
      i_end = i
    }
  }
  if i_start < 0 || i_end <= i_start {
    raise InvalidParameter("temperature window contains fewer than 2 points")
  }
  (i_start, i_end)
}

///|
/// Cumulative trapezoidal integral on `(xs, ys)` starting at `0.0`.
fn cumulative_trapz(xs : Array[Double], ys : Array[Double]) -> Array[Double] {
  let n = xs.length()
  let cum = Array::make(n, 0.0)
  for i = 1; i < n; i = i + 1 {
    cum[i] = cum[i - 1] + 0.5 * (ys[i] + ys[i - 1]) * (xs[i] - xs[i - 1])
  }
  cum
}

///|
/// Analyzes a glass transition in `[t_low_c, t_high_c]` following ASTM E1356 / ISO 11357-2
/// on a DSC heating scan (strictly ascending `curve.temp_c`; cooling scans raise `InvalidCurve`):
/// - Fits linear baselines to the glassy (pre-transition) and rubbery (post-transition) regions.
/// - Finds the half-step midpoint `tg_midpoint_c` where the DSC curve intersects `0.5 * (q_glassy + q_rubbery)`.
/// - Computes extrapolated onset `tg_onset_c` and endset `tg_endset_c` by intersecting the inflection
///   tangent with the glassy and rubbery baselines.
/// - Computes the specific heat capacity step `delta_cp_j_g_k = Delta_q / (beta / 60)` in `J/(g*K)`.
pub fn analyze_glass_transition(
  curve : DscCurve,
  t_low_c : Double,
  t_high_c : Double,
) -> GlassTransitionResult raise ThermalError {
  validate_heating_curve(
    curve.temp_c,
    curve.heat_flow_mw_mg,
    curve.heating_rate_k_min,
    "analyze_glass_transition",
    "heat_flow_mw_mg",
  )
  let (i_start, i_end) = find_temp_window(curve.temp_c, t_low_c, t_high_c)
  let m = i_end - i_start + 1
  if m < 6 {
    raise InvalidCurve(
      "glass transition analysis requires at least 6 points inside [t_low_c, t_high_c]",
    )
  }

  // Normalize to endothermic-up convention so a heating glass transition steps upward
  let sign = if curve.endo_up { 1.0 } else { -1.0 }
  let ts = Array::makei(m, fn(k) { curve.temp_c[i_start + k] })
  let qs = Array::makei(m, fn(k) { sign * curve.heat_flow_mw_mg[i_start + k] })

  // Compute smooth derivative dq/dT and locate the transition inflection point
  let dq_dt = smooth_derivative_xy(ts, qs)

  // Determine transition step direction from outer endpoints (positive for standard heating Tg)
  let edge_n = if m / 6 >= 2 { m / 6 } else { 2 }
  let mut left_avg = 0.0
  let mut right_avg = 0.0
  for k = 0; k < edge_n; k = k + 1 {
    left_avg += qs[k]
    right_avg += qs[m - 1 - k]
  }
  left_avg /= edge_n.to_double()
  right_avg /= edge_n.to_double()
  let step_dir = if right_avg >= left_avg { 1.0 } else { -1.0 }

  // Search interior (excluding outermost 15% on each side) for steepest slope in step_dir
  let mut search_lo = m / 7
  let mut search_hi = m - 1 - m / 7
  if search_lo < 1 {
    search_lo = 1
  }
  if search_hi > m - 2 {
    search_hi = m - 2
  }
  let mut infl_idx = search_lo
  let mut best_slope_dir = step_dir * dq_dt[search_lo]
  for k = search_lo + 1; k <= search_hi; k = k + 1 {
    let val = step_dir * dq_dt[k]
    if val > best_slope_dir {
      best_slope_dir = val
      infl_idx = k
    }
  }
  let (t_infl, s_infl_raw) = parabolic_extremum(ts, dq_dt, infl_idx)
  let s_infl = if step_dir * s_infl_raw > 0.0 {
    s_infl_raw
  } else {
    dq_dt[infl_idx]
  }

  // Fit glassy baseline on the outer 30% of [ts[0], t_infl] (at least 3 points if available)
  let t_glass_max = ts[0] + 0.30 * (t_infl - ts[0])
  let glass_x : Array[Double] = []
  let glass_y : Array[Double] = []
  for k = 0; k < infl_idx; k = k + 1 {
    if ts[k] <= t_glass_max || glass_x.length() < 3 {
      glass_x.push(ts[k])
      glass_y.push(qs[k])
    } else {
      break
    }
  }
  if glass_x.length() < 2 {
    raise AnalysisFailed(
      "insufficient glassy baseline points before transition",
    )
  }
  let (a_g, b_g) = fit_line_ols(glass_x, glass_y)

  // Fit rubbery baseline on the outer 30% of [t_infl, ts[m-1]] (at least 3 points if available)
  let t_rub_min = ts[m - 1] - 0.30 * (ts[m - 1] - t_infl)
  let rub_x : Array[Double] = []
  let rub_y : Array[Double] = []
  for k = m - 1; k > infl_idx; k = k - 1 {
    if ts[k] >= t_rub_min || rub_x.length() < 3 {
      rub_x.push(ts[k])
      rub_y.push(qs[k])
    } else {
      break
    }
  }
  if rub_x.length() < 2 {
    raise AnalysisFailed(
      "insufficient rubbery baseline points after transition",
    )
  }
  let (a_r, b_r) = fit_line_ols(rub_x, rub_y)

  // Find half-step midpoint Tg: root of f(T) = q(T) - 0.5 * (q_g(T) + q_r(T)) closest to t_infl
  let diff = Array::makei(m, fn(k) {
    let t = ts[k]
    let q_mid = 0.5 * (a_g + b_g * t + (a_r + b_r * t))
    qs[k] - q_mid
  })
  let mut found_mid = false
  let mut tg_midpoint_c = t_infl
  let mut best_dist = 1.0e300
  for k = 0; k < m - 1; k = k + 1 {
    let d0 = diff[k]
    let d1 = diff[k + 1]
    if d0 == 0.0 {
      let dist = (ts[k] - t_infl).abs()
      if dist < best_dist {
        best_dist = dist
        tg_midpoint_c = ts[k]
        found_mid = true
      }
    } else if (d0 < 0.0 && d1 >= 0.0) || (d0 > 0.0 && d1 <= 0.0) {
      let frac = -d0 / (d1 - d0)
      let t_cross = ts[k] + frac * (ts[k + 1] - ts[k])
      let dist = (t_cross - t_infl).abs()
      if dist < best_dist {
        best_dist = dist
        tg_midpoint_c = t_cross
        found_mid = true
      }
    }
  }
  if !found_mid {
    raise AnalysisFailed(
      "could not locate half-step midpoint intersection for glass transition",
    )
  }

  // Heat capacity step Delta Cp = Delta_q(Tg) / (beta / 60) in J/(g*K)
  let q_g_at_tg = a_g + b_g * tg_midpoint_c
  let q_r_at_tg = a_r + b_r * tg_midpoint_c
  let delta_q = q_r_at_tg - q_g_at_tg
  if delta_q.abs() <= 1.0e-12 {
    raise AnalysisFailed(
      "no measurable heat-flow step detected across glass transition",
    )
  }
  let beta_k_s = curve.heating_rate_k_min / 60.0
  let delta_cp_j_g_k = delta_q / beta_k_s

  // Extrapolated onset and endset: intersection of inflection tangent with glassy and rubbery baselines
  let q_infl = interp_linear(ts, qs, t_infl)
  let denom_onset = s_infl - b_g
  let denom_endset = s_infl - b_r
  if denom_onset.abs() <= 1.0e-12 || denom_endset.abs() <= 1.0e-12 {
    raise AnalysisFailed(
      "inflection tangent is parallel to baseline; cannot extrapolate Tg onset/endset",
    )
  }
  let mut tg_onset_c = (a_g - q_infl + s_infl * t_infl) / denom_onset
  let mut tg_endset_c = (a_r - q_infl + s_infl * t_infl) / denom_endset

  if tg_onset_c < ts[0] {
    tg_onset_c = ts[0]
  }
  if tg_onset_c > tg_midpoint_c {
    tg_onset_c = tg_midpoint_c
  }
  if tg_endset_c > ts[m - 1] {
    tg_endset_c = ts[m - 1]
  }
  if tg_endset_c < tg_midpoint_c {
    tg_endset_c = tg_midpoint_c
  }

  { tg_midpoint_c, tg_onset_c, tg_endset_c, delta_cp_j_g_k, }
}

///|
/// Integrates a DSC melting or crystallization peak on `[t_start_c, t_end_c]` following
/// ASTM E793 / ISO 11357-3 on a DSC heating scan (strictly ascending `curve.temp_c`;
/// cooling scans raise `InvalidCurve`):
/// - Constructs either a linear baseline connecting the window endpoints (`sigmoidal_baseline=false`)
///   or an iterative tangential sigmoidal baseline (`sigmoidal_baseline=true`) accounting for Delta C_p.
/// - Computes exact enthalpy `Delta H = (60 / beta) * integral((q - q_bg) dT)` in `J/g`
///   via composite Simpson quadrature (`ks250206/moonScienceCore/integrate::simpson`).
/// - Determines extrapolated tangent onset (`onset_c`), apex (`peak_c`), and endset (`endset_c`).
pub fn analyze_dsc_peak(
  curve : DscCurve,
  t_start_c : Double,
  t_end_c : Double,
  sigmoidal_baseline~ : Bool = false,
) -> DscPeakResult raise ThermalError {
  validate_heating_curve(
    curve.temp_c,
    curve.heat_flow_mw_mg,
    curve.heating_rate_k_min,
    "analyze_dsc_peak",
    "heat_flow_mw_mg",
  )
  let (i_start, i_end) = find_temp_window(curve.temp_c, t_start_c, t_end_c)
  let m = i_end - i_start + 1
  if m < 5 {
    raise InvalidCurve(
      "DSC peak analysis requires at least 5 points inside [t_start_c, t_end_c]",
    )
  }

  // Work in endothermic-up sign convention internally
  let sign = if curve.endo_up { 1.0 } else { -1.0 }
  let ts = Array::makei(m, fn(k) { curve.temp_c[i_start + k] })
  let qs = Array::makei(m, fn(k) { sign * curve.heat_flow_mw_mg[i_start + k] })

  let t0 = ts[0]
  let t1 = ts[m - 1]
  let q0 = qs[0]
  let q1 = qs[m - 1]
  let span = t1 - t0
  let lin_slope = (q1 - q0) / span
  let b_endo = Array::makei(m, fn(k) { q0 + lin_slope * (ts[k] - t0) })

  if sigmoidal_baseline {
    // Fit tangential left and right baselines anchored at the integration endpoints
    let mut k_edge = m / 15
    if k_edge < 2 {
      k_edge = 2
    }
    if k_edge > 5 {
      k_edge = 5
    }
    if k_edge * 2 >= m {
      k_edge = 2
    }
    let lx = Array::makei(k_edge, fn(k) { ts[k] })
    let ly = Array::makei(k_edge, fn(k) { qs[k] })
    let rx = Array::makei(k_edge, fn(k) { ts[m - k_edge + k] })
    let ry = Array::makei(k_edge, fn(k) { qs[m - k_edge + k] })
    let (_, b_l) = fit_line_ols(lx, ly)
    let (_, b_r) = fit_line_ols(rx, ry)

    // Precompute left and right endpoint-anchored linear tangents
    let bl_vals = Array::makei(m, fn(k) { q0 + b_l * (ts[k] - t0) })
    let br_vals = Array::makei(m, fn(k) { q1 + b_r * (ts[k] - t1) })

    let mut q_scale = 1.0
    for k = 0; k < m; k = k + 1 {
      let av = qs[k].abs()
      if av > q_scale {
        q_scale = av
      }
    }
    let tol = 1.0e-9 * q_scale
    let diff_buf = Array::make(m, 0.0)
    for _iter = 0; _iter < 100; _iter = _iter + 1 {
      for k = 0; k < m; k = k + 1 {
        diff_buf[k] = qs[k] - b_endo[k]
      }
      let cum = cumulative_trapz(ts, diff_buf)
      let total = cum[m - 1]
      if total.abs() <= 1.0e-15 {
        break
      }
      let mut max_delta = 0.0
      for k = 0; k < m; k = k + 1 {
        let mut frac = cum[k] / total
        if frac < 0.0 {
          frac = 0.0
        } else if frac > 1.0 {
          frac = 1.0
        }
        let next_b = (1.0 - frac) * bl_vals[k] + frac * br_vals[k]
        let delta = (next_b - b_endo[k]).abs()
        if delta > max_delta {
          max_delta = delta
        }
        b_endo[k] = next_b
      }
      if max_delta <= tol {
        break
      }
    }
  }

  // Baseline-subtracted peak signal and exact Simpson enthalpy integration
  let excess = Array::makei(m, fn(k) { qs[k] - b_endo[k] })
  let area_mw_c_mg = @integrate.simpson(excess, ts) catch {
    e => raise AnalysisFailed("Simpson enthalpy integration failed: \{e}")
  }
  if area_mw_c_mg.abs() <= 1.0e-15 {
    raise AnalysisFailed(
      "no measurable DSC peak area inside [t_start_c, t_end_c]",
    )
  }

  let beta_k_s = curve.heating_rate_k_min / 60.0
  let enthalpy_j_g = area_mw_c_mg / beta_k_s
  let is_endothermic = enthalpy_j_g >= 0.0
  let peak_sign = if is_endothermic { 1.0 } else { -1.0 }

  // Positive-oriented peak profile for apex and leading/trailing tangent detection
  let mag = Array::makei(m, fn(k) { peak_sign * excess[k] })
  let mut p_idx = 0
  for k = 1; k < m; k = k + 1 {
    if mag[k] > mag[p_idx] {
      p_idx = k
    }
  }
  let (peak_c, _) = parabolic_extremum(ts, mag, p_idx)

  // Compute smooth derivative of peak magnitude for ASTM E794 extrapolated onset and endset
  let dmag_dt = smooth_derivative_xy(ts, mag)

  // Leading-edge inflection (maximum positive slope between 0 and p_idx)
  let mut onset_c = t0
  if p_idx >= 1 {
    let mut lead_idx = 0
    for k = 1; k <= p_idx; k = k + 1 {
      if dmag_dt[k] > dmag_dt[lead_idx] {
        lead_idx = k
      }
    }
    let (t_lead, g_lead_raw) = parabolic_extremum(ts, dmag_dt, lead_idx)
    let g_lead = if g_lead_raw > 0.0 { g_lead_raw } else { dmag_dt[lead_idx] }
    if g_lead > 1.0e-12 {
      let y_lead = interp_linear(ts, mag, t_lead)
      onset_c = t_lead - y_lead / g_lead
    }
  }
  if onset_c < t0 {
    onset_c = t0
  }
  if onset_c > peak_c {
    onset_c = peak_c
  }

  // Trailing-edge inflection (steepest negative slope between p_idx and m - 1)
  let mut endset_c = t1
  if p_idx < m - 1 {
    let mut trail_idx = p_idx
    for k = p_idx + 1; k < m; k = k + 1 {
      if dmag_dt[k] < dmag_dt[trail_idx] {
        trail_idx = k
      }
    }
    let (t_trail, g_trail_raw) = parabolic_extremum(ts, dmag_dt, trail_idx)
    let g_trail = if g_trail_raw < 0.0 {
      g_trail_raw
    } else {
      dmag_dt[trail_idx]
    }
    if g_trail < -1.0e-12 {
      let y_trail = interp_linear(ts, mag, t_trail)
      endset_c = t_trail - y_trail / g_trail
    }
  }
  if endset_c > t1 {
    endset_c = t1
  }
  if endset_c < peak_c {
    endset_c = peak_c
  }

  // Assemble full-length baseline in the curve's original endo_up sign convention
  let baseline = curve.heat_flow_mw_mg.copy()
  for k = 0; k < m; k = k + 1 {
    baseline[i_start + k] = sign * b_endo[k]
  }

  { onset_c, peak_c, endset_c, enthalpy_j_g, is_endothermic, baseline, }
}

///|
/// Computes the degree of crystallinity `X_c` (%) for a semi-crystalline polymer:
/// `X_c = 100 * (|Delta H_m| - |Delta H_c|) / Delta H_m^0`.
/// Taking absolute values makes the calculation invariant to the sign convention of
/// cold-crystallization enthalpy `delta_hc_j_g`.
pub fn crystallinity_percent(
  delta_hm_j_g : Double,
  delta_hm_100_j_g : Double,
  delta_hc_j_g~ : Double = 0.0,
) -> Double raise ThermalError {
  if !is_finite(delta_hm_j_g) ||
    !is_finite(delta_hm_100_j_g) ||
    !is_finite(delta_hc_j_g) {
    raise InvalidParameter("crystallinity enthalpies must be finite")
  }
  if delta_hm_100_j_g <= 0.0 {
    raise InvalidParameter(
      "delta_hm_100_j_g (100% crystalline reference enthalpy) must be positive",
    )
  }
  100.0 * (delta_hm_j_g.abs() - delta_hc_j_g.abs()) / delta_hm_100_j_g
}

///|
/// Computes sample specific heat capacity `C_p(T)` in `J / (g * K)` using the
/// ASTM E1269 three-run sapphire-standard ratio method:
/// `C_p,sample = C_p,sapphire * (m_sapphire / m_sample) * ((q_sample - q_blank) / (q_sapphire - q_blank))`.
///
/// The ratio automatically cancels DSC instrument calibration constants and
/// sign conventions (`endo_up` vs `exo_up`) provided all three runs share the
/// same temperature grid, heating rate, and baseline polarity.
pub fn compute_specific_heat_cp(
  sample_mw : Array[Double],
  blank_mw : Array[Double],
  sapphire_mw : Array[Double],
  sapphire_cp_j_g_k : Array[Double],
  sample_mass_mg : Double,
  sapphire_mass_mg : Double,
) -> Array[Double] raise ThermalError {
  let n = sample_mw.length()
  if n == 0 ||
    blank_mw.length() != n ||
    sapphire_mw.length() != n ||
    sapphire_cp_j_g_k.length() != n {
    raise InvalidCurve(
      "compute_specific_heat_cp requires non-empty sample_mw, blank_mw, sapphire_mw, and sapphire_cp_j_g_k arrays of equal length",
    )
  }
  if !is_finite(sample_mass_mg) || sample_mass_mg <= 0.0 {
    raise InvalidParameter("sample_mass_mg must be positive and finite")
  }
  if !is_finite(sapphire_mass_mg) || sapphire_mass_mg <= 0.0 {
    raise InvalidParameter("sapphire_mass_mg must be positive and finite")
  }
  let mass_ratio = sapphire_mass_mg / sample_mass_mg
  let out = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let qs = sample_mw[i]
    let qb = blank_mw[i]
    let qref = sapphire_mw[i]
    let cp_ref = sapphire_cp_j_g_k[i]
    if !is_finite(qs) ||
      !is_finite(qb) ||
      !is_finite(qref) ||
      !is_finite(cp_ref) {
      raise InvalidCurve("non-finite value in ASTM E1269 input at index \{i}")
    }
    if cp_ref <= 0.0 {
      raise InvalidParameter(
        "sapphire_cp_j_g_k must be strictly positive at index \{i}",
      )
    }
    let denom = qref - qb
    if denom.abs() <= 1.0e-15 {
      raise AnalysisFailed(
        "sapphire heat flow equals blank baseline at index \{i}; cannot compute ASTM E1269 Cp ratio",
      )
    }
    out[i] = cp_ref * mass_ratio * ((qs - qb) / denom)
  }
  out
}
