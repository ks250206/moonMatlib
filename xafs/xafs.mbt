///|
/// Athena-style X-ray Absorption Fine Structure (XAFS) preprocessing, normalization,
/// and XANES Linear Combination Fitting (LCF).

///|
#derive(Eq, Debug)
pub(all) suberror XafsError {
  InvalidSpectrum(String)
  InvalidRange(String)
  FitFailed(String)
}

///|
/// Electron wavevector conversion constant: `2 * m_e / hbar^2 = 0.2624682917 A^-2 / eV`.
pub const E_TO_K2_CONST : Double = 0.2624682917

///|
/// Raw X-ray absorption spectrum `(energy_ev, mu)`.
#derive(Debug)
pub struct XafsSpectrum {
  energy : Array[Double]
  mu : Array[Double]
}

///|
/// Creates a validated XAFS spectrum sorted by ascending photon energy (eV).
pub fn XafsSpectrum::new(
  energy : Array[Double],
  mu : Array[Double],
) -> XafsSpectrum raise XafsError {
  let n = energy.length()
  if n < 5 || mu.length() != n {
    raise InvalidSpectrum(
      "XAFS spectrum requires equal-length energy and mu arrays (length >= 5)",
    )
  }
  let pairs : Array[(Double, Double)] = Array::makei(n, fn(i) {
    (energy[i], mu[i])
  })
  pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  let es : Array[Double] = []
  let ms : Array[Double] = []
  for p in pairs {
    es.push(p.0)
    ms.push(p.1)
  }
  { energy: es, mu: ms, }
}

///|
/// Constructs a transmission XAFS spectrum `mu(E) = ln(I0 / It)`.
pub fn XafsSpectrum::from_transmission(
  energy : Array[Double],
  i0 : Array[Double],
  it : Array[Double],
) -> XafsSpectrum raise XafsError {
  let n = energy.length()
  if i0.length() != n || it.length() != n {
    raise InvalidSpectrum("energy, i0, and it must have equal length")
  }
  let mu : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    if i0[i] <= 0.0 || it[i] <= 0.0 {
      raise InvalidSpectrum(
        "transmission intensities must be strictly positive",
      )
    }
    mu[i] = @math.ln(i0[i] / it[i])
  }
  XafsSpectrum::new(energy, mu)
}

///|
/// Constructs a fluorescence XAFS spectrum `mu(E) = If / I0`.
pub fn XafsSpectrum::from_fluorescence(
  energy : Array[Double],
  i0 : Array[Double],
  i_fl : Array[Double],
) -> XafsSpectrum raise XafsError {
  let n = energy.length()
  if i0.length() != n || i_fl.length() != n {
    raise InvalidSpectrum("energy, i0, and i_fl must have equal length")
  }
  let mu : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    if i0[i] <= 0.0 {
      raise InvalidSpectrum("incident intensity i0 must be strictly positive")
    }
    mu[i] = i_fl[i] / i0[i]
  }
  XafsSpectrum::new(energy, mu)
}

///|
/// Linearly interpolates `ys` evaluated on sorted grid `xs` at query `x` (clamped at boundaries),
/// delegating interior queries to `@interpolate.interp1d_linear`.
pub fn interp_linear(
  xs : Array[Double],
  ys : Array[Double],
  x : Double,
) -> Double {
  let n = xs.length()
  if n == 0 || ys.length() < n {
    return 0.0
  }
  if x <= xs[0] {
    return ys[0]
  }
  if x >= xs[n - 1] {
    return ys[n - 1]
  }
  @interpolate.interp1d_linear(xs, ys, x) catch {
    _ => {
      let mut lo = 0
      let mut hi = n - 1
      while hi - lo > 1 {
        let mid = (lo + hi) / 2
        if xs[mid] <= x {
          lo = mid
        } else {
          hi = mid
        }
      }
      let dx = xs[hi] - xs[lo]
      if dx.abs() < 1.0e-15 {
        ys[lo]
      } else {
        let t = (x - xs[lo]) / dx
        ys[lo] + t * (ys[hi] - ys[lo])
      }
    }
  }
}

///|
/// Automatically locates the absorption edge energy `E0` (eV) at the maximum of the
/// 5-point Savitzky-Golay smoothed first derivative `dmu/dE` via `@signal.savgol_filter_xy`
/// (handling both uniform and non-uniform synchrotron energy grids).
pub fn find_e0(spec : XafsSpectrum) -> Double {
  let n = spec.energy.length()
  let mut best_e = spec.energy[n / 2]
  let mut best_d = -1.0e30
  if n >= 5 {
    let derivs = @signal.savgol_filter_xy(spec.energy, spec.mu, 5, 2, deriv=1) catch {
      _ => []
    }
    if derivs.length() == n {
      for i = 2; i < n - 2; i = i + 1 {
        let d1 = derivs[i]
        if !d1.is_nan() && !d1.is_inf() && d1 > best_d {
          best_d = d1
          best_e = spec.energy[i]
        }
      }
      if best_d > -1.0e29 {
        return best_e
      }
    }
  }
  for i = 1; i < n - 1; i = i + 1 {
    let de = spec.energy[i + 1] - spec.energy[i - 1]
    if de <= 1.0e-12 {
      continue
    }
    let d1 = (spec.mu[i + 1] - spec.mu[i - 1]) / de
    if d1 > best_d {
      best_d = d1
      best_e = spec.energy[i]
    }
  }
  best_e
}

///|
/// Fits a centered polynomial `sum_{p=0}^{deg} c_p * (x - x0)^p` via `@roots.poly_fit`.
fn fit_poly_centered(
  xs : Array[Double],
  ys : Array[Double],
  x0 : Double,
  degree : Int32,
) -> Array[Double] raise XafsError {
  let n = xs.length()
  let m = degree + 1
  if n < m {
    raise InvalidRange(
      "need at least \{m} points for degree-\{degree} polynomial fit, got \{n}",
    )
  }
  let shifted = Array::makei(n, fn(i) { xs[i] - x0 })
  @roots.poly_fit(shifted, ys, degree) catch {
    _ => raise FitFailed("polynomial least-squares fit failed")
  }
}

///|
fn eval_poly_centered(
  coeffs : Array[Double],
  x : Double,
  x0 : Double,
) -> Double {
  @roots.poly_eval(coeffs, x - x0)
}

///|
/// Result of Athena-style pre-edge/post-edge XAFS normalization.
#derive(Debug)
pub struct NormalizedXafs {
  energy : Array[Double]
  mu : Array[Double]
  e0 : Double
  edge_step : Double
  pre_edge : Array[Double]
  post_edge : Array[Double]
  /// Normalized absorption `(mu - pre_edge) / edge_step`.
  norm : Array[Double]
  /// Athena-flattened normalized absorption (post-edge slope removed above `E0`).
  flat : Array[Double]
}

///|
/// Performs Athena-style pre-edge subtraction, post-edge normalization, and flattening.
/// `pre_range` and `norm_range` are relative to `E0` in eV (e.g. `(-150.0, -30.0)` and `(50.0, 350.0)`).
pub fn normalize_xafs(
  spec : XafsSpectrum,
  e0~ : Double? = None,
  pre_range~ : (Double, Double) = (-150.0, -30.0),
  norm_range~ : (Double, Double) = (50.0, 300.0),
  norm_order~ : Int32 = 2,
) -> NormalizedXafs raise XafsError {
  let e0_val = match e0 {
    Some(v) => v
    None => find_e0(spec)
  }
  let pre_x : Array[Double] = []
  let pre_y : Array[Double] = []
  let post_x : Array[Double] = []
  let post_y : Array[Double] = []
  let n = spec.energy.length()
  for i = 0; i < n; i = i + 1 {
    let rel = spec.energy[i] - e0_val
    if rel >= pre_range.0 && rel <= pre_range.1 {
      pre_x.push(spec.energy[i])
      pre_y.push(spec.mu[i])
    }
    if rel >= norm_range.0 && rel <= norm_range.1 {
      post_x.push(spec.energy[i])
      post_y.push(spec.mu[i])
    }
  }
  // Fallbacks if spectrum spans a narrow XANES window
  if pre_x.length() < 2 {
    for i = 0; i < n; i = i + 1 {
      if spec.energy[i] < e0_val - 10.0 {
        pre_x.push(spec.energy[i])
        pre_y.push(spec.mu[i])
      }
    }
  }
  if post_x.length() < norm_order + 1 {
    for i = 0; i < n; i = i + 1 {
      if spec.energy[i] > e0_val + 20.0 {
        post_x.push(spec.energy[i])
        post_y.push(spec.mu[i])
      }
    }
  }
  let pre_deg = if pre_x.length() >= 2 { 1 } else { 0 }
  let pre_coeffs = if pre_x.is_empty() {
    [spec.mu[0]]
  } else {
    fit_poly_centered(pre_x, pre_y, e0_val, pre_deg)
  }
  let eff_order = {
    let max_d = post_x.length() - 1
    let d = if norm_order < 0 {
      0
    } else if norm_order > 3 {
      3
    } else {
      norm_order
    }
    if d > max_d {
      if max_d > 0 {
        max_d
      } else {
        0
      }
    } else {
      d
    }
  }
  let post_coeffs = if post_x.is_empty() {
    [spec.mu[n - 1]]
  } else {
    fit_poly_centered(post_x, post_y, e0_val, eff_order)
  }
  let pre_at_e0 = eval_poly_centered(pre_coeffs, e0_val, e0_val)
  let post_at_e0 = eval_poly_centered(post_coeffs, e0_val, e0_val)
  let edge_step = post_at_e0 - pre_at_e0
  if edge_step.abs() < 1.0e-12 {
    raise FitFailed("zero edge step during XAFS normalization")
  }
  let pre_arr : Array[Double] = Array::make(n, 0.0)
  let post_arr : Array[Double] = Array::make(n, 0.0)
  let norm_arr : Array[Double] = Array::make(n, 0.0)
  let flat_arr : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let e = spec.energy[i]
    let pr = eval_poly_centered(pre_coeffs, e, e0_val)
    let po = eval_poly_centered(post_coeffs, e, e0_val)
    let nm = (spec.mu[i] - pr) / edge_step
    let fl = if e >= e0_val {
      nm - (po - pr - edge_step) / edge_step
    } else {
      nm
    }
    pre_arr[i] = pr
    post_arr[i] = po
    norm_arr[i] = nm
    flat_arr[i] = fl
  }
  {
    energy: spec.energy,
    mu: spec.mu,
    e0: e0_val,
    edge_step,
    pre_edge: pre_arr,
    post_edge: post_arr,
    norm: norm_arr,
    flat: flat_arr,
  }
}

///|
/// Named normalized reference standard for XANES Linear Combination Fitting (LCF).
#derive(Debug)
pub struct XanesStandard {
  name : String
  energy : Array[Double]
  norm_mu : Array[Double]
}

///|
pub fn XanesStandard::new(
  name : String,
  energy : Array[Double],
  norm_mu : Array[Double],
) -> XanesStandard {
  { name, energy, norm_mu, }
}

///|
/// Result of Athena-style XANES Linear Combination Fitting (`sum w_j * S_j(E - dE)`).
#derive(Debug)
pub struct XanesLcfResult {
  converged : Bool
  standard_names : Array[String]
  /// Fitted phase weights (`w_j >= 0`, `sum w_j = 1` when `constrain_sum_one = true`).
  weights : Array[Double]
  weight_esds : Array[Double]
  energy_shift_ev : Double
  energy : Array[Double]
  y_obs : Array[Double]
  y_calc : Array[Double]
  residuals : Array[Double]
  /// Athena XANES R-factor: `sum (y_obs - y_calc)^2 / sum y_obs^2`.
  r_factor : Double
  reduced_chi_sq : Double
}

///|
/// Inverts a small `k x k` matrix via `@linalg.inv`.
fn invert_small_matrix(a : Array[Double], k : Int32) -> Array[Double]? {
  if k <= 0 {
    return Some([])
  }
  let mat = @matrix.Matrix::new(k, k, a) catch { _ => return None }
  let inv = @linalg.inv(mat) catch { _ => return None }
  Some(Array::makei(k * k, fn(idx) { inv.data[idx] }))
}

///|
/// Computes full-covariance Gauss-Newton weight ESDs in the physical weight parameterization,
/// properly including all off-diagonal covariance terms for `w_{m-1} = 1 - sum_{k<m-1} w_k`
/// when `constrain_sum_one` is true.
fn compute_lcf_weight_esds(
  fit_e : Array[Double],
  fit_y : Array[Double],
  standards : Array[XanesStandard],
  ws : Array[Double],
  de : Double,
  constrain_sum_one : Bool,
  fit_energy_shift : Bool,
) -> Array[Double] {
  let n = fit_e.length()
  let m = standards.length()
  if m == 0 || n == 0 {
    return Array::make(m, 0.0)
  }
  let n_free_w = if constrain_sum_one { m - 1 } else { m }
  let n_p = n_free_w + (if fit_energy_shift { 1 } else { 0 })
  if n_p == 0 {
    return Array::make(m, 0.0)
  }
  let s_mat : Array[Double] = Array::make(n * m, 0.0)
  let mut ss_res = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut yc = 0.0
    for j = 0; j < m; j = j + 1 {
      let sj = interp_linear(
        standards[j].energy,
        standards[j].norm_mu,
        fit_e[i] - de,
      )
      s_mat[i * m + j] = sj
      yc += ws[j] * sj
    }
    let r = fit_y[i] - yc
    ss_res += r * r
  }
  let dof = if n > n_p { n - n_p } else { 1 }
  let s2 = ss_res / dof.to_double()
  let h_step = 1.0e-3
  let jtj : Array[Double] = Array::make(n_p * n_p, 0.0)
  let row_j : Array[Double] = Array::make(n_p, 0.0)
  for i = 0; i < n; i = i + 1 {
    if constrain_sum_one {
      let s_last = s_mat[i * m + (m - 1)]
      for k = 0; k < m - 1; k = k + 1 {
        row_j[k] = s_mat[i * m + k] - s_last
      }
    } else {
      for k = 0; k < m; k = k + 1 {
        row_j[k] = s_mat[i * m + k]
      }
    }
    if fit_energy_shift {
      let mut yp = 0.0
      let mut ym = 0.0
      for j = 0; j < m; j = j + 1 {
        yp += ws[j] *
          interp_linear(
            standards[j].energy,
            standards[j].norm_mu,
            fit_e[i] - (de + h_step),
          )
        ym += ws[j] *
          interp_linear(
            standards[j].energy,
            standards[j].norm_mu,
            fit_e[i] - (de - h_step),
          )
      }
      row_j[n_free_w] = (yp - ym) / (2.0 * h_step)
    }
    for a = 0; a < n_p; a = a + 1 {
      for b = 0; b < n_p; b = b + 1 {
        jtj[a * n_p + b] = jtj[a * n_p + b] + row_j[a] * row_j[b]
      }
    }
  }
  match invert_small_matrix(jtj, n_p) {
    None => Array::make(m, 0.0)
    Some(inv) =>
      if constrain_sum_one {
        let out : Array[Double] = Array::make(m, 0.0)
        for k = 0; k < m - 1; k = k + 1 {
          let v = s2 * inv[k * n_p + k]
          out[k] = if v > 0.0 { v.sqrt() } else { 0.0 }
        }
        // Full covariance propagation for w_{m-1} = 1 - sum_{k=0}^{m-2} w_k:
        // Var(w_{m-1}) = 1^T Cov(w_free) 1
        let mut var_last = 0.0
        for a = 0; a < m - 1; a = a + 1 {
          for b = 0; b < m - 1; b = b + 1 {
            var_last += s2 * inv[a * n_p + b]
          }
        }
        out[m - 1] = if var_last > 0.0 { var_last.sqrt() } else { 0.0 }
        out
      } else {
        Array::makei(m, fn(k) {
          let v = s2 * inv[k * n_p + k]
          if v > 0.0 {
            v.sqrt()
          } else {
            0.0
          }
        })
      }
  }
}

///|
/// Fits a normalized XANES spectrum `(energy, norm_mu)` over `[e_min, e_max]` as a
/// non-negative linear combination of `standards`.
pub fn fit_xanes_lcf(
  energy : Array[Double],
  norm_mu : Array[Double],
  standards : Array[XanesStandard],
  e_min~ : Double = -1.0e9,
  e_max~ : Double = 1.0e9,
  constrain_sum_one~ : Bool = true,
  fit_energy_shift~ : Bool = false,
) -> XanesLcfResult raise XafsError {
  let m = standards.length()
  if m == 0 {
    raise InvalidRange("XANES LCF requires at least 1 reference standard")
  }
  let fit_e : Array[Double] = []
  let fit_y : Array[Double] = []
  for i = 0; i < energy.length(); i = i + 1 {
    if energy[i] >= e_min && energy[i] <= e_max {
      fit_e.push(energy[i])
      fit_y.push(norm_mu[i])
    }
  }
  let n = fit_e.length()
  if n < m + 2 {
    raise InvalidRange("too few XANES points in [e_min, e_max] for LCF")
  }
  let params : Array[@fit.Parameter] = []
  let use_softmax = constrain_sum_one && m > 1
  let n_free_w = if use_softmax {
    m - 1
  } else if constrain_sum_one && m == 1 {
    0
  } else {
    m
  }
  let std_names = unique_names(Array::makei(m, fn(j) { standards[j].name }))
  if use_softmax {
    // Smooth softmax simplex parameterization: z_{m-1} = 0 (gauge fixed),
    // w_j = exp(z_j) / sum_l exp(z_l) guarantees w_j >= 0 and sum(w_j) == 1 smoothly everywhere.
    for j = 0; j < m - 1; j = j + 1 {
      params.push(
        @fit.Parameter::new(
          "logit_\{std_names[j]}",
          0.0,
          min=-20.0,
          max=20.0,
          scale=1.0,
        ),
      )
    }
  } else if !constrain_sum_one {
    let init_w = 1.0 / m.to_double()
    for j = 0; j < m; j = j + 1 {
      params.push(
        @fit.Parameter::new(
          "w_\{std_names[j]}",
          init_w,
          min=0.0,
          max=2.0,
          scale=0.2,
        ),
      )
    }
  }
  let idx_de = params.length()
  params.push(
    @fit.Parameter::new(
      "delta_e",
      0.0,
      min=-5.0,
      max=5.0,
      vary=fit_energy_shift,
      scale=0.5,
    ),
  )

  let extract_weights = fn(p : Array[Double]) -> Array[Double] {
    if use_softmax {
      let mut z_max = 0.0
      for j = 0; j < m - 1; j = j + 1 {
        if p[j] > z_max {
          z_max = p[j]
        }
      }
      let exps : Array[Double] = Array::make(m, 0.0)
      let mut sum_e = 0.0
      for j = 0; j < m - 1; j = j + 1 {
        let e = @math.exp(p[j] - z_max)
        exps[j] = e
        sum_e += e
      }
      let e_last = @math.exp(-z_max)
      exps[m - 1] = e_last
      sum_e += e_last
      Array::makei(m, fn(j) { exps[j] / sum_e })
    } else if constrain_sum_one && m == 1 {
      [1.0]
    } else {
      Array::makei(m, fn(j) { p[j] })
    }
  }

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let ws = extract_weights(p)
    let de = p[idx_de]
    let res : Array[Double] = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let mut yc = 0.0
      for j = 0; j < m; j = j + 1 {
        yc += ws[j] *
          interp_linear(
            standards[j].energy,
            standards[j].norm_mu,
            fit_e[i] - de,
          )
      }
      res[i] = yc - fit_y[i]
    }
    res
  }

  let (ws, de, converged, esds) = if n_free_w == 0 && !fit_energy_shift {
    ([1.0], 0.0, true, [0.0])
  } else {
    let fit = @fit.fit_array(
      params,
      residual_fn,
      max_iter=400,
      ftol=1.0e-14,
      xtol=1.0e-12,
      gtol=1.0e-12,
    ) catch {
      e => raise FitFailed("XANES LCF fit failed: \{e}")
    }
    let w_fit = extract_weights(fit.values)
    let de_fit = fit.values[idx_de]
    let w_esds = compute_lcf_weight_esds(
      fit_e, fit_y, standards, w_fit, de_fit, constrain_sum_one, fit_energy_shift,
    )
    (w_fit, de_fit, fit.converged, w_esds)
  }
  let y_calc : Array[Double] = Array::make(n, 0.0)
  let resids : Array[Double] = Array::make(n, 0.0)
  let mut ss_res = 0.0
  let mut ss_obs = 0.0
  for i = 0; i < n; i = i + 1 {
    let mut yc = 0.0
    for j = 0; j < m; j = j + 1 {
      yc += ws[j] *
        interp_linear(standards[j].energy, standards[j].norm_mu, fit_e[i] - de)
    }
    y_calc[i] = yc
    let r = fit_y[i] - yc
    resids[i] = r
    ss_res += r * r
    ss_obs += fit_y[i] * fit_y[i]
  }
  let r_factor = if ss_obs > 1.0e-15 { ss_res / ss_obs } else { 0.0 }
  let n_active = n_free_w + (if fit_energy_shift { 1 } else { 0 })
  let dof = if n > n_active { n - n_active } else { 1 }
  {
    converged,
    standard_names: Array::makei(m, fn(j) { standards[j].name }),
    weights: ws,
    weight_esds: esds,
    energy_shift_ev: de,
    energy: fit_e,
    y_obs: fit_y,
    y_calc,
    residuals: resids,
    r_factor,
    reduced_chi_sq: ss_res / dof.to_double(),
  }
}
