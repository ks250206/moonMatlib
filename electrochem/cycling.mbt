///|
/// Galvanostatic battery cycling analysis, energy/efficiency metrics, and `dQ/dV` / `dV/dQ` differentiation.

///|
/// Single charge or discharge half-cycle trace storing voltage (V) and specific capacity (mAh/g).
#derive(Debug)
pub(all) struct HalfCycle {
  voltage_v : Array[Double]
  capacity_mah_g : Array[Double]
}

///|
/// Constructs a validated `HalfCycle` from `(voltage_v, capacity_mah_g)` arrays.
pub fn HalfCycle::new(
  voltage_v : Array[Double],
  capacity_mah_g : Array[Double],
) -> HalfCycle raise ElectrochemError {
  let n = voltage_v.length()
  if n < 2 || n != capacity_mah_g.length() {
    raise InvalidData(
      "HalfCycle requires at least 2 points with matching voltage_v and capacity_mah_g lengths",
    )
  }
  validate_finite_array(voltage_v, "voltage_v")
  validate_finite_array(capacity_mah_g, "capacity_mah_g")
  { voltage_v: voltage_v.copy(), capacity_mah_g: capacity_mah_g.copy(), }
}

///|
/// Returns the number of data points in the half-cycle.
pub fn HalfCycle::length(self : HalfCycle) -> Int32 {
  self.voltage_v.length()
}

///|
/// One complete galvanostatic charge/discharge battery cycle.
#derive(Debug)
pub(all) struct CycleData {
  cycle_number : Int32
  charge : HalfCycle
  discharge : HalfCycle
}

///|
/// Constructs a `CycleData` record.
pub fn CycleData::new(
  cycle_number : Int32,
  charge : HalfCycle,
  discharge : HalfCycle,
) -> CycleData {
  { cycle_number, charge, discharge, }
}

///|
/// Electrochemical performance metrics for a single charge/discharge cycle.
#derive(Eq, Debug)
pub(all) struct CycleMetrics {
  cycle_number : Int32
  charge_capacity_mah_g : Double
  discharge_capacity_mah_g : Double
  coulombic_efficiency_pct : Double
  charge_energy_wh_kg : Double
  discharge_energy_wh_kg : Double
  energy_efficiency_pct : Double
  mean_charge_voltage_v : Double
  mean_discharge_voltage_v : Double
  voltage_hysteresis_v : Double
}

///|
/// Summary metrics across a multi-cycle galvanostatic battery cycling experiment.
#derive(Debug)
pub(all) struct CyclingSummary {
  cycles : Array[CycleMetrics]
  initial_discharge_mah_g : Double
  final_discharge_mah_g : Double
  capacity_retention_pct : Double
  avg_coulombic_efficiency_pct : Double
  fade_rate_pct_per_cycle : Double
}

///|
/// Differential capacity (`dQ/dV`) profile on a uniform voltage grid with detected redox plateau peaks.
#derive(Debug)
pub(all) struct DifferentialCapacity {
  voltage_v : Array[Double]
  dq_dv : Array[Double]
  peak_voltages_v : Array[Double]
  peak_values : Array[Double]
}

///|
fn validate_half_cycle(
  hc : HalfCycle,
  label : String,
) -> Unit raise ElectrochemError {
  let n = hc.voltage_v.length()
  if n < 2 || n != hc.capacity_mah_g.length() {
    raise InvalidData(
      "\{label} half-cycle requires at least 2 points with matching voltage_v and capacity_mah_g lengths",
    )
  }
  validate_finite_array(hc.voltage_v, "\{label}.voltage_v")
  validate_finite_array(hc.capacity_mah_g, "\{label}.capacity_mah_g")
}

///|
/// Computes `(capacity_mah_g, energy_wh_kg, mean_voltage_v)` for a half-cycle via exact trapezoidal integration
/// `E = integral V dQ` (since `1 V * 1 mAh/g == 1 Wh/kg` identically).
fn integrate_half_cycle(
  hc : HalfCycle,
  label : String,
) -> (Double, Double, Double) raise ElectrochemError {
  validate_half_cycle(hc, label)
  let n = hc.voltage_v.length()
  let v = hc.voltage_v
  let q = hc.capacity_mah_g
  let net_dq = q[n - 1] - q[0]
  let cap = net_dq.abs()
  if cap <= 1.0e-15 {
    raise InvalidData("\{label} half-cycle has zero net capacity span")
  }
  let mut signed_energy = 0.0
  for i = 0; i < n - 1; i = i + 1 {
    let dq = q[i + 1] - q[i]
    signed_energy += 0.5 * (v[i] + v[i + 1]) * dq
  }
  let sign = if net_dq >= 0.0 { 1.0 } else { -1.0 }
  let energy_wh_kg = sign * signed_energy
  let mean_v = energy_wh_kg / cap
  (cap, energy_wh_kg, mean_v)
}

///|
/// Analyzes a single galvanostatic battery cycle using exact trapezoidal integration
/// `E = integral V dQ` for specific energy (`Wh/kg`) and capacity-weighted mean voltage (`V`).
pub fn analyze_cycle(cycle : CycleData) -> CycleMetrics raise ElectrochemError {
  let (q_chg, e_chg, v_chg) = integrate_half_cycle(cycle.charge, "charge")
  let (q_dis, e_dis, v_dis) = integrate_half_cycle(cycle.discharge, "discharge")
  if e_chg.abs() <= 1.0e-15 {
    raise InvalidData(
      "charge specific energy is zero; cannot compute energy efficiency",
    )
  }
  let ce_pct = 100.0 * q_dis / q_chg
  let ee_pct = 100.0 * e_dis / e_chg
  let hysteresis_v = v_chg - v_dis
  {
    cycle_number: cycle.cycle_number,
    charge_capacity_mah_g: q_chg,
    discharge_capacity_mah_g: q_dis,
    coulombic_efficiency_pct: ce_pct,
    charge_energy_wh_kg: e_chg,
    discharge_energy_wh_kg: e_dis,
    energy_efficiency_pct: ee_pct,
    mean_charge_voltage_v: v_chg,
    mean_discharge_voltage_v: v_dis,
    voltage_hysteresis_v: hysteresis_v,
  }
}

///|
/// Analyzes an ordered sequence of galvanostatic charge/discharge cycles and computes
/// capacity retention, mean Coulombic efficiency, and average capacity fade rate (`%/cycle`).
pub fn analyze_cycling(
  cycles : Array[CycleData],
) -> CyclingSummary raise ElectrochemError {
  let n = cycles.length()
  if n == 0 {
    raise InvalidData("analyze_cycling requires at least 1 cycle")
  }
  let metrics : Array[CycleMetrics] = []
  let mut sum_ce = 0.0
  for i = 0; i < n; i = i + 1 {
    let m = analyze_cycle(cycles[i])
    sum_ce += m.coulombic_efficiency_pct
    metrics.push(m)
  }
  let initial_dis = metrics[0].discharge_capacity_mah_g
  let final_dis = metrics[n - 1].discharge_capacity_mah_g
  let retention_pct = 100.0 * final_dis / initial_dis
  let avg_ce_pct = sum_ce / n.to_double()
  let fade_rate = if n <= 1 {
    0.0
  } else {
    let cycle_span = metrics[n - 1].cycle_number - metrics[0].cycle_number
    let denom = if cycle_span > 0 {
      cycle_span.to_double()
    } else {
      (n - 1).to_double()
    }
    (100.0 - retention_pct) / denom
  }
  {
    cycles: metrics,
    initial_discharge_mah_g: initial_dis,
    final_discharge_mah_g: final_dis,
    capacity_retention_pct: retention_pct,
    avg_coulombic_efficiency_pct: avg_ce_pct,
    fade_rate_pct_per_cycle: fade_rate,
  }
}

///|
/// Maximum number of grid points allowed during uniform resampling (`compute_dqdv` / `compute_dvdq`).
const MAX_RESAMPLE_GRID_POINTS : Int32 = 100000

///|
/// Extracts the dominant contiguous monotonic voltage segment (either non-decreasing
/// charge or non-increasing discharge, allowing small measurement jitter up to
/// `monotonic_tol_v`, default `1 mV`) from `half_cycle`, preserving time order.
///
/// Selects the monotonic run with the largest voltage span `|V_end - V_start|` (breaking
/// ties by point count), allowing voltage relaxation tails, initial ohmic overshoots, or
/// mixed charge/discharge loops to be isolated cleanly before calling `compute_dqdv`.
pub fn extract_monotonic_voltage_segment(
  half_cycle : HalfCycle,
  monotonic_tol_v~ : Double = 0.001,
) -> HalfCycle raise ElectrochemError {
  validate_half_cycle(half_cycle, "half_cycle")
  if !is_finite(monotonic_tol_v) || monotonic_tol_v < 0.0 {
    raise InvalidParameter("monotonic_tol_v must be finite and non-negative")
  }
  let v = half_cycle.voltage_v
  let q = half_cycle.capacity_mah_g
  let n = v.length()
  let tie_tol = 1.0e-12
  let rev_tol = if monotonic_tol_v > tie_tol {
    monotonic_tol_v
  } else {
    tie_tol
  }
  let mut best_start = 0
  let mut best_span = -1.0
  let mut best_len = 0

  let consider = fn(s : Int32, e : Int32) {
    let len = e - s + 1
    if len < 2 {
      return
    }
    let span = (v[e] - v[s]).abs()
    if span > best_span + tie_tol ||
      ((span - best_span).abs() <= tie_tol && len > best_len) {
      best_start = s
      best_span = span
      best_len = len
    }
  }

  // Scan maximal non-decreasing runs (charge segments, allowing jitter <= rev_tol)
  let mut i = 0
  while i < n - 1 {
    let mut run_max = v[i]
    let mut j = i
    while j + 1 < n && v[j + 1] >= run_max - rev_tol {
      j += 1
      if v[j] > run_max {
        run_max = v[j]
      }
    }
    consider(i, j)
    i = if j > i { j } else { i + 1 }
  }

  // Scan maximal non-increasing runs (discharge segments, allowing jitter <= rev_tol)
  i = 0
  while i < n - 1 {
    let mut run_min = v[i]
    let mut j = i
    while j + 1 < n && v[j + 1] <= run_min + rev_tol {
      j += 1
      if v[j] < run_min {
        run_min = v[j]
      }
    }
    consider(i, j)
    i = if j > i { j } else { i + 1 }
  }

  if best_len < 2 || best_span <= tie_tol {
    raise InvalidData(
      "half_cycle contains no monotonic voltage segment with non-zero voltage span",
    )
  }
  let out_v = Array::makei(best_len, fn(k) { v[best_start + k] })
  let out_q = Array::makei(best_len, fn(k) { q[best_start + k] })
  { voltage_v: out_v, capacity_mah_g: out_q, }
}

///|
/// Validates that `(x, y)` is monotonic (non-decreasing or non-increasing in time
/// order, absorbing small measurement jitter up to `monotonic_tol` via a cumulative
/// maximum envelope and rejecting larger reversals with `InvalidData`), reverses
/// descending traces without sorting, collapses equal envelope `x` values by averaging
/// `y`, and resamples onto a uniform ascending grid with spacing `step` via piecewise
/// linear interpolation.
fn resample_uniform(
  x : Array[Double],
  y : Array[Double],
  step : Double,
  min_points : Int32,
  axis_name : String,
  monotonic_tol : Double,
) -> (Array[Double], Array[Double]) raise ElectrochemError {
  if !is_finite(monotonic_tol) || monotonic_tol < 0.0 {
    raise InvalidParameter("monotonic_tol must be finite and non-negative")
  }
  let n = x.length()
  let tie_tol = 1.0e-12
  let rev_tol = if monotonic_tol > tie_tol { monotonic_tol } else { tie_tol }
  let mut pos_var = 0.0
  let mut neg_var = 0.0
  for i = 1; i < n; i = i + 1 {
    let dx = x[i] - x[i - 1]
    if dx > 0.0 {
      pos_var += dx
    } else if dx < 0.0 {
      neg_var -= dx
    }
  }
  let ascending = pos_var >= neg_var
  // Preserve time order (reversing descending traces instead of sorting by x)
  let ox = if ascending { x } else { Array::makei(n, fn(i) { x[n - 1 - i] }) }
  let oy = if ascending { y } else { Array::makei(n, fn(i) { y[n - 1 - i] }) }
  let env_x = Array::make(n, 0.0)
  let mut run_max = ox[0]
  env_x[0] = run_max
  for i = 1; i < n; i = i + 1 {
    if ox[i] < run_max - rev_tol {
      let orig_idx = if ascending { i } else { n - 1 - i }
      raise InvalidData(
        "\{axis_name} axis must be monotonic (non-decreasing or non-increasing within tol=\{rev_tol}) in time order; reversal detected at index \{orig_idx}",
      )
    }
    if ox[i] > run_max {
      run_max = ox[i]
    }
    env_x[i] = run_max
  }
  let ux : Array[Double] = []
  let uy : Array[Double] = []
  let mut i = 0
  while i < n {
    let x0 = env_x[i]
    let mut sum_y = oy[i]
    let mut count = 1
    let mut j = i + 1
    while j < n && (env_x[j] - x0).abs() <= tie_tol {
      sum_y += oy[j]
      count += 1
      j += 1
    }
    ux.push(x0)
    uy.push(sum_y / count.to_double())
    i = j
  }
  let m = ux.length()
  if m < 2 {
    raise InvalidData(
      "\{axis_name} axis must span at least 2 distinct values for differentiation",
    )
  }
  let x_start = ux[0]
  let x_end = ux[m - 1]
  let span = x_end - x_start
  if span <= tie_tol {
    raise InvalidData("\{axis_name} span is too small for resampling")
  }
  let n_grid_f = (span / step + 1.0e-9).floor() + 1.0
  if !is_finite(n_grid_f) ||
    n_grid_f < 2.0 ||
    n_grid_f > MAX_RESAMPLE_GRID_POINTS.to_double() {
    raise InvalidParameter(
      "resampled \{axis_name} grid size must lie in [2, \{MAX_RESAMPLE_GRID_POINTS}]; adjust step size",
    )
  }
  let n_grid = n_grid_f.to_int()
  if n_grid < min_points {
    raise InvalidData(
      "resampled \{axis_name} grid has \{n_grid} points, fewer than smooth_window (\{min_points}); reduce step size or smooth_window",
    )
  }
  let x_grid = Array::make(n_grid, 0.0)
  let y_grid = Array::make(n_grid, 0.0)
  let mut seg = 0
  for k = 0; k < n_grid; k = k + 1 {
    let mut xk = x_start + k.to_double() * step
    if xk > x_end {
      xk = x_end
    }
    x_grid[k] = xk
    while seg + 1 < m - 1 && ux[seg + 1] < xk {
      seg += 1
    }
    let x_lo = ux[seg]
    let x_hi = ux[seg + 1]
    let y_lo = uy[seg]
    let y_hi = uy[seg + 1]
    let t = if x_hi > x_lo { (xk - x_lo) / (x_hi - x_lo) } else { 0.0 }
    y_grid[k] = y_lo + t * (y_hi - y_lo)
  }
  (x_grid, y_grid)
}

///|
/// Computes differential capacity `dQ/dV` by resampling `half_cycle` onto a uniform voltage grid
/// with step `voltage_step_v`, applying a Savitzky-Golay 1st-derivative filter via `moonScienceCore/signal`,
/// and detecting prominent positive (charge) or negative (discharge) redox plateau peaks.
///
/// Requires `half_cycle.voltage_v` to be monotonic (non-decreasing charge or non-increasing
/// discharge, absorbing measurement jitter up to `monotonic_tol_v`, default `1 mV`, via a
/// running envelope) in time order. For traces containing larger relaxation drops,
/// overshoots, or mixed charge/discharge segments, call `extract_monotonic_voltage_segment` first.
pub fn compute_dqdv(
  half_cycle : HalfCycle,
  voltage_step_v~ : Double = 0.005,
  smooth_window~ : Int32 = 9,
  poly_order~ : Int32 = 2,
  monotonic_tol_v~ : Double = 0.001,
) -> DifferentialCapacity raise ElectrochemError {
  validate_half_cycle(half_cycle, "half_cycle")
  validate_positive_finite(voltage_step_v, "voltage_step_v")
  if smooth_window < 3 || smooth_window % 2 == 0 {
    raise InvalidParameter("smooth_window must be an odd integer >= 3")
  }
  if poly_order < 1 || poly_order >= smooth_window {
    raise InvalidParameter(
      "poly_order must satisfy 1 <= poly_order < smooth_window",
    )
  }
  let (v_grid, q_grid) = resample_uniform(
    half_cycle.voltage_v,
    half_cycle.capacity_mah_g,
    voltage_step_v,
    smooth_window,
    "voltage",
    monotonic_tol_v,
  )
  let dq_dv = @signal.savgol_filter(
    q_grid,
    smooth_window,
    poly_order,
    deriv=1,
    delta=voltage_step_v,
  ) catch {
    e => raise FitFailed("Savitzky-Golay dQ/dV differentiation failed: \{e}")
  }
  let n = dq_dv.length()
  let mut max_abs = 0.0
  for v in dq_dv {
    let a = v.abs()
    if a > max_abs {
      max_abs = a
    }
  }
  let peak_indices : Array[Int32] = []
  if max_abs > 1.0e-12 {
    let prom = 0.05 * max_abs
    let height_min = 0.05 * max_abs
    let dist = if smooth_window / 2 > 1 { smooth_window / 2 } else { 1 }
    let pos_peaks = @signal.find_peaks(
      dq_dv,
      height=height_min,
      prominence=prom,
      distance=dist,
    ) catch {
      _ => []
    }
    for p in pos_peaks {
      peak_indices.push(p.index)
    }
    let neg_dq_dv = Array::makei(n, fn(i) { -dq_dv[i] })
    let neg_peaks = @signal.find_peaks(
      neg_dq_dv,
      height=height_min,
      prominence=prom,
      distance=dist,
    ) catch {
      _ => []
    }
    for p in neg_peaks {
      peak_indices.push(p.index)
    }
    peak_indices.sort()
  }
  let peak_voltages_v = Array::makei(peak_indices.length(), fn(i) {
    v_grid[peak_indices[i]]
  })
  let peak_values = Array::makei(peak_indices.length(), fn(i) {
    dq_dv[peak_indices[i]]
  })
  { voltage_v: v_grid, dq_dv, peak_voltages_v, peak_values, }
}

///|
/// Computes differential voltage `dV/dQ` by resampling `half_cycle` onto a uniform capacity grid
/// with step `capacity_step` and applying a Savitzky-Golay 1st-derivative filter.
/// Requires `half_cycle.capacity_mah_g` to be monotonic (non-decreasing or non-increasing,
/// absorbing jitter up to `monotonic_tol`) in time order.
/// Returns `(capacity_grid_mah_g, dv_dq)`.
pub fn compute_dvdq(
  half_cycle : HalfCycle,
  capacity_step~ : Double = 1.0,
  smooth_window~ : Int32 = 9,
  poly_order~ : Int32 = 2,
  monotonic_tol~ : Double = 1.0e-3,
) -> (Array[Double], Array[Double]) raise ElectrochemError {
  validate_half_cycle(half_cycle, "half_cycle")
  validate_positive_finite(capacity_step, "capacity_step")
  if smooth_window < 3 || smooth_window % 2 == 0 {
    raise InvalidParameter("smooth_window must be an odd integer >= 3")
  }
  if poly_order < 1 || poly_order >= smooth_window {
    raise InvalidParameter(
      "poly_order must satisfy 1 <= poly_order < smooth_window",
    )
  }
  let (q_grid, v_grid) = resample_uniform(
    half_cycle.capacity_mah_g,
    half_cycle.voltage_v,
    capacity_step,
    smooth_window,
    "capacity",
    monotonic_tol,
  )
  let dv_dq = @signal.savgol_filter(
    v_grid,
    smooth_window,
    poly_order,
    deriv=1,
    delta=capacity_step,
  ) catch {
    e => raise FitFailed("Savitzky-Golay dV/dQ differentiation failed: \{e}")
  }
  (q_grid, dv_dq)
}
