///|
/// TGA & DTG Analysis:
/// - Savitzky-Golay derivative thermogravimetry (`compute_dtg`) supporting uniform and non-uniform grids
/// - Multi-step decomposition detection (`analyze_tga`) with valley-aware peak splitting,
///   ISO 11358 / ASTM E2550 extrapolated onset and endset temperatures, step mass loss, and residual mass.

///|
/// Computes the Derivative Thermogravimetry (DTG) mass-loss rate `-dm/dT` in `%/°C`
/// using a Savitzky-Golay polynomial derivative filter via `ks250206/moonScienceCore/signal`.
/// Expects a heating scan with strictly ascending `curve.temp_c`; cooling or non-ascending
/// temperature axes raise `InvalidCurve`.
/// Positive DTG values indicate mass loss; negative values indicate mass gain (e.g. oxidation).
pub fn compute_dtg(
  curve : TgaCurve,
  smooth_window~ : Int32 = 9,
  poly_order~ : Int32 = 2,
) -> Array[Double] raise ThermalError {
  validate_heating_curve(
    curve.temp_c,
    curve.mass_pct,
    curve.heating_rate_k_min,
    "compute_dtg",
    "mass_pct",
  )
  let n = curve.temp_c.length()
  if smooth_window < 3 || smooth_window % 2 == 0 {
    raise InvalidParameter("smooth_window must be an odd integer >= 3")
  }
  if poly_order < 1 || poly_order >= smooth_window {
    raise InvalidParameter(
      "poly_order must satisfy 1 <= poly_order < smooth_window",
    )
  }
  if smooth_window > n {
    raise InvalidCurve(
      "TGA curve has \{n} points, fewer than smooth_window=\{smooth_window}",
    )
  }
  let dm_dt = @signal.savgol_filter_xy(
    curve.temp_c,
    curve.mass_pct,
    smooth_window,
    poly_order,
    deriv=1,
  ) catch {
    e => raise AnalysisFailed("Savitzky-Golay DTG differentiation failed: \{e}")
  }
  Array::makei(n, fn(i) { -dm_dt[i] })
}

///|
/// Performs full multi-step TGA/DTG decomposition analysis on a heating scan
/// (strictly ascending `curve.temp_c`; cooling scans raise `InvalidCurve`):
/// 1. Computes DTG (`-dm/dT`) via Savitzky-Golay differentiation.
/// 2. Segments active mass-loss regions (`dtg >= dtg_threshold_fraction * max_dtg`)
///    and splits partially overlapping steps at DTG valleys between prominent peaks.
/// 3. Extends each step to its plateau/valley boundaries for accurate step mass-loss integration.
/// 4. Computes ISO 11358 extrapolated onset and endset temperatures from the inflection-point tangent.
pub fn analyze_tga(
  curve : TgaCurve,
  smooth_window~ : Int32 = 9,
  min_step_loss_pct~ : Double = 1.0,
  dtg_threshold_fraction~ : Double = 0.05,
) -> TgaAnalysis raise ThermalError {
  if !is_finite(min_step_loss_pct) || min_step_loss_pct < 0.0 {
    raise InvalidParameter("min_step_loss_pct must be non-negative and finite")
  }
  if !is_finite(dtg_threshold_fraction) ||
    dtg_threshold_fraction <= 0.0 ||
    dtg_threshold_fraction >= 1.0 {
    raise InvalidParameter("dtg_threshold_fraction must lie strictly in (0, 1)")
  }
  let n = curve.temp_c.length()
  let sg_order = if smooth_window >= 5 { 3 } else { 2 }
  let dtg = compute_dtg(curve, smooth_window~, poly_order=sg_order)
  let total_mass_loss_pct = curve.mass_pct[0] - curve.mass_pct[n - 1]
  let residual_mass_pct = curve.mass_pct[n - 1]

  // Global peak mass-loss rate
  let mut global_max_dtg = 0.0
  for i = 0; i < n; i = i + 1 {
    if dtg[i] > global_max_dtg {
      global_max_dtg = dtg[i]
    }
  }
  if global_max_dtg <= 1.0e-12 {
    return {
      dtg_pct_per_c: dtg,
      steps: [],
      total_mass_loss_pct,
      residual_mass_pct,
    }
  }

  let thresh = dtg_threshold_fraction * global_max_dtg

  // Collect contiguous active intervals [reg_start, reg_end] where dtg[i] >= thresh
  let regions : Array[(Int32, Int32)] = []
  let mut i = 0
  while i < n {
    if dtg[i] >= thresh {
      let start = i
      while i + 1 < n && dtg[i + 1] >= thresh {
        i += 1
      }
      regions.push((start, i))
    }
    i += 1
  }

  // Within each active region, locate prominent peaks and split at valleys if multiple peaks exist
  let raw_segments : Array[(Int32, Int32, Int32)] = [] // (seg_start, peak_idx, seg_end)
  for r = 0; r < regions.length(); r = r + 1 {
    let (reg_start, reg_end) = regions[r]
    let reg_len = reg_end - reg_start + 1
    let slice = Array::makei(reg_len, fn(k) { dtg[reg_start + k] })
    let found = @signal.find_peaks(slice, height=thresh, prominence=thresh) catch {
      _ => []
    }
    if found.length() <= 1 {
      let mut p_idx = reg_start
      for k = reg_start + 1; k <= reg_end; k = k + 1 {
        if dtg[k] > dtg[p_idx] {
          p_idx = k
        }
      }
      raw_segments.push((reg_start, p_idx, reg_end))
    } else {
      let peaks : Array[Int32] = Array::makei(found.length(), fn(k) {
        reg_start + found[k].index
      })
      peaks.sort()
      let n_peaks = peaks.length()
      let valleys : Array[Int32] = Array::make(n_peaks - 1, 0)
      for p = 0; p < n_peaks - 1; p = p + 1 {
        let lo = peaks[p]
        let hi = peaks[p + 1]
        let mut v_idx = lo
        for k = lo + 1; k <= hi; k = k + 1 {
          if dtg[k] < dtg[v_idx] {
            v_idx = k
          }
        }
        valleys[p] = v_idx
      }
      for p = 0; p < n_peaks; p = p + 1 {
        let s_lo = if p == 0 { reg_start } else { valleys[p - 1] }
        let s_hi = if p == n_peaks - 1 { reg_end } else { valleys[p] }
        raw_segments.push((s_lo, peaks[p], s_hi))
      }
    }
  }

  // Expand each segment to its plateau / valley boundaries without crossing neighbor midpoints
  let n_seg = raw_segments.length()
  let steps : Array[TgaStep] = []
  for s = 0; s < n_seg; s = s + 1 {
    let (seg_start, peak_idx, seg_end) = raw_segments[s]
    let left_limit = if s == 0 {
      0
    } else {
      let (_, prev_peak, prev_end) = raw_segments[s - 1]
      // Find lowest DTG valley between previous peak and current peak
      let mut v = prev_end
      let mut v_val = dtg[v]
      for k = prev_peak; k <= peak_idx; k = k + 1 {
        if dtg[k] < v_val {
          v_val = dtg[k]
          v = k
        }
      }
      v
    }
    let right_limit = if s == n_seg - 1 {
      n - 1
    } else {
      let (next_start, next_peak, _) = raw_segments[s + 1]
      let mut v = next_start
      let mut v_val = dtg[v]
      for k = peak_idx; k <= next_peak; k = k + 1 {
        if dtg[k] < v_val {
          v_val = dtg[k]
          v = k
        }
      }
      v
    }

    let step_tail_tol = 0.005 * dtg[peak_idx]
    let mut b_start = seg_start
    while b_start > left_limit && dtg[b_start] > step_tail_tol {
      // Stop if DTG starts rising again (entering a neighboring feature)
      if dtg[b_start - 1] > dtg[b_start] + 1.0e-12 {
        break
      }
      b_start -= 1
    }
    let mut b_end = seg_end
    while b_end < right_limit && dtg[b_end] > step_tail_tol {
      if dtg[b_end + 1] > dtg[b_end] + 1.0e-12 {
        break
      }
      b_end += 1
    }

    let m_start = curve.mass_pct[b_start]
    let m_end = curve.mass_pct[b_end]
    let mass_loss_pct = m_start - m_end
    if mass_loss_pct < min_step_loss_pct {
      continue
    }

    // Sub-grid parabolic refinement of DTG peak temperature and peak rate
    let (peak_dtg_c, max_dtg_pct_per_c) = parabolic_extremum(
      curve.temp_c,
      dtg,
      peak_idx,
    )
    let m_peak = interp_linear(curve.temp_c, curve.mass_pct, peak_dtg_c)
    let slope_mag = if max_dtg_pct_per_c > 1.0e-15 {
      max_dtg_pct_per_c
    } else {
      dtg[peak_idx]
    }

    // ISO 11358 extrapolated onset and endset via inflection-point tangent intersections
    let mut onset_c = peak_dtg_c - (m_start - m_peak) / slope_mag
    let mut endset_c = peak_dtg_c + (m_peak - m_end) / slope_mag
    let t_b_start = curve.temp_c[b_start]
    let t_b_end = curve.temp_c[b_end]
    if onset_c < t_b_start {
      onset_c = t_b_start
    }
    if onset_c > peak_dtg_c {
      onset_c = peak_dtg_c
    }
    if endset_c > t_b_end {
      endset_c = t_b_end
    }
    if endset_c < peak_dtg_c {
      endset_c = peak_dtg_c
    }

    steps.push({
      onset_c,
      peak_dtg_c,
      endset_c,
      mass_loss_pct,
      max_dtg_pct_per_c: slope_mag,
    })
  }

  { dtg_pct_per_c: dtg, steps, total_mass_loss_pct, residual_mass_pct, }
}
