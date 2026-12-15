///|
/// Redlich-Kister excess Gibbs free energy model for a binary A-B solution phase:
/// `G_ex(x, T) = x * (1 - x) * sum_k (L_k^(0) + T * L_k^(1)) * (2*x - 1)^k`
/// where `x` is the mole fraction of component B and parameters are in J/mol and J/(mol*K).
#derive(Eq, Debug)
pub struct RedlichKisterModel {
  l_params_j_mol : Array[Double]
  l_temp_j_mol_k : Array[Double]
}

///|
/// Creates a regular solution model (`L_0 = omega_j_mol`, temperature-independent).
pub fn RedlichKisterModel::regular(omega_j_mol : Double) -> RedlichKisterModel {
  { l_params_j_mol: [omega_j_mol], l_temp_j_mol_k: [0.0], }
}

///|
/// Creates a general Redlich-Kister model from `L_k^(0)` (`l_params_j_mol`)
/// and optional linear temperature coefficients `L_k^(1)` (`l_temp_j_mol_k`).
/// Shorter arrays are zero-padded to equal length.
pub fn RedlichKisterModel::new(
  l_params_j_mol : Array[Double],
  l_temp_j_mol_k~ : Array[Double] = [],
) -> RedlichKisterModel {
  let n = if l_params_j_mol.length() >= l_temp_j_mol_k.length() {
    l_params_j_mol.length()
  } else {
    l_temp_j_mol_k.length()
  }
  let l0 = Array::makei(n, fn(i) {
    if i < l_params_j_mol.length() {
      l_params_j_mol[i]
    } else {
      0.0
    }
  })
  let l1 = Array::makei(n, fn(i) {
    if i < l_temp_j_mol_k.length() {
      l_temp_j_mol_k[i]
    } else {
      0.0
    }
  })
  { l_params_j_mol: l0, l_temp_j_mol_k: l1, }
}

///|
fn validate_temp_k(temp_k : Double) -> Unit raise ThermoError {
  if temp_k.is_nan() || temp_k.is_inf() || temp_k <= 0.0 {
    raise InvalidParameter(
      "temperature must be finite and positive (K), got \{temp_k}",
    )
  }
}

///|
fn validate_rk_params(model : RedlichKisterModel) -> Unit raise ThermoError {
  for v in model.l_params_j_mol {
    if v.is_nan() || v.is_inf() {
      raise InvalidParameter("Redlich-Kister L0 parameter must be finite")
    }
  }
  for v in model.l_temp_j_mol_k {
    if v.is_nan() || v.is_inf() {
      raise InvalidParameter("Redlich-Kister L1 parameter must be finite")
    }
  }
}

///|
/// Computes the ideal Gibbs energy of mixing `R * T * (x ln x + (1 - x) ln(1 - x))` in J/mol.
pub fn ideal_mixing_gibbs_j_mol(
  x : Double,
  temp_k : Double,
) -> Double raise ThermoError {
  validate_temp_k(temp_k)
  if x.is_nan() || x.is_inf() || x < 0.0 || x > 1.0 {
    raise InvalidParameter("mole fraction x must be in [0, 1], got \{x}")
  }
  if x <= 0.0 || x >= 1.0 {
    return 0.0
  }
  GAS_CONST_J_MOL_K * temp_k * (x * @math.ln(x) + (1.0 - x) * @math.ln(1.0 - x))
}

///|
/// Evaluates `P(u), P'(x), P''(x), P'''(x)` for `P(x) = sum_k L_k(T) * (2x - 1)^k`.
fn rk_poly_and_derivs(
  model : RedlichKisterModel,
  x : Double,
  temp_k : Double,
) -> (Double, Double, Double, Double) {
  let n0 = model.l_params_j_mol.length()
  let n1 = model.l_temp_j_mol_k.length()
  let n = if n0 >= n1 { n0 } else { n1 }
  let u = 2.0 * x - 1.0
  let mut p = 0.0
  let mut dp = 0.0
  let mut d2p = 0.0
  let mut d3p = 0.0
  let mut u_pow = 1.0
  let mut u_pow_m1 = 0.0
  let mut u_pow_m2 = 0.0
  let mut u_pow_m3 = 0.0
  for k = 0; k < n; k = k + 1 {
    let l0 = if k < n0 { model.l_params_j_mol[k] } else { 0.0 }
    let l1 = if k < n1 { model.l_temp_j_mol_k[k] } else { 0.0 }
    let lk = l0 + temp_k * l1
    p = p + lk * u_pow
    if k >= 1 {
      let kd = k.to_double()
      dp = dp + 2.0 * kd * lk * u_pow_m1
    }
    if k >= 2 {
      let kd = k.to_double()
      d2p = d2p + 4.0 * kd * (kd - 1.0) * lk * u_pow_m2
    }
    if k >= 3 {
      let kd = k.to_double()
      d3p = d3p + 8.0 * kd * (kd - 1.0) * (kd - 2.0) * lk * u_pow_m3
    }
    u_pow_m3 = u_pow_m2
    u_pow_m2 = u_pow_m1
    u_pow_m1 = u_pow
    u_pow = u_pow * u
  }
  (p, dp, d2p, d3p)
}

///|
/// Computes the Redlich-Kister excess Gibbs energy `G_ex(x, T)` in J/mol.
pub fn RedlichKisterModel::excess_gibbs_j_mol(
  self : RedlichKisterModel,
  x : Double,
  temp_k : Double,
) -> Double {
  let (p, _, _, _) = rk_poly_and_derivs(self, x, temp_k)
  x * (1.0 - x) * p
}

///|
/// Computes total Gibbs energy of mixing `G_mix(x, T) = G_id(x, T) + G_ex(x, T)` in J/mol.
pub fn RedlichKisterModel::mixing_gibbs_j_mol(
  self : RedlichKisterModel,
  x : Double,
  temp_k : Double,
) -> Double raise ThermoError {
  validate_rk_params(self)
  let g_id = ideal_mixing_gibbs_j_mol(x, temp_k)
  let g_ex = self.excess_gibbs_j_mol(x, temp_k)
  g_id + g_ex
}

///|
/// Analytical first derivative `dG_mix / dx` in J/mol for `0 < x < 1`.
fn dg_dx_j_mol(
  model : RedlichKisterModel,
  x : Double,
  temp_k : Double,
) -> Double {
  let rt = GAS_CONST_J_MOL_K * temp_k
  let dg_id = rt * @math.ln(x / (1.0 - x))
  let (p, dp, _, _) = rk_poly_and_derivs(model, x, temp_k)
  let dg_ex = (1.0 - 2.0 * x) * p + x * (1.0 - x) * dp
  dg_id + dg_ex
}

///|
/// Analytical second derivative `d^2 G_mix / dx^2` in J/mol for `0 < x < 1`.
fn d2g_dx2_internal(
  model : RedlichKisterModel,
  x : Double,
  temp_k : Double,
) -> Double {
  let rt = GAS_CONST_J_MOL_K * temp_k
  let d2g_id = rt / (x * (1.0 - x))
  let (p, dp, d2p, _) = rk_poly_and_derivs(model, x, temp_k)
  let d2g_ex = -2.0 * p + 2.0 * (1.0 - 2.0 * x) * dp + x * (1.0 - x) * d2p
  d2g_id + d2g_ex
}

///|
/// Analytical third derivative `d^3 G_mix / dx^3` in J/mol for `0 < x < 1`.
fn d3g_dx3_internal(
  model : RedlichKisterModel,
  x : Double,
  temp_k : Double,
) -> Double {
  let rt = GAS_CONST_J_MOL_K * temp_k
  let denom = x * (1.0 - x)
  let d3g_id = rt * (2.0 * x - 1.0) / (denom * denom)
  let (_, dp, d2p, d3p) = rk_poly_and_derivs(model, x, temp_k)
  let d3g_ex = -6.0 * dp + 3.0 * (1.0 - 2.0 * x) * d2p + x * (1.0 - x) * d3p
  d3g_id + d3g_ex
}

///|
/// Computes the exact analytical second derivative `d^2 G_mix / dx^2` in J/mol
/// at interior composition `x in (0, 1)` and temperature `temp_k > 0`.
pub fn RedlichKisterModel::d2g_dx2_j_mol(
  self : RedlichKisterModel,
  x : Double,
  temp_k : Double,
) -> Double raise ThermoError {
  validate_temp_k(temp_k)
  validate_rk_params(self)
  if x.is_nan() || x.is_inf() || x <= 0.0 || x >= 1.0 {
    raise InvalidParameter(
      "mole fraction x must lie strictly inside (0, 1) for d2g_dx2, got \{x}",
    )
  }
  d2g_dx2_internal(self, x, temp_k)
}

///|
/// Miscibility gap boundaries (binodal common-tangent compositions and spinodal
/// inflection compositions) of a binary solution at temperature `temp_k`.
#derive(Eq, Debug)
pub struct MiscibilityGap {
  temp_k : Double
  has_gap : Bool
  binodal_x1 : Double
  binodal_x2 : Double
  spinodal_x1 : Double
  spinodal_x2 : Double
}

///|
/// Computes the upper consolute (critical) temperature `T_c = omega / (2 * R)` in K
/// for a binary regular solution with positive interaction parameter `omega_j_mol`.
pub fn regular_solution_critical_temp_k(
  omega_j_mol : Double,
) -> Double raise ThermoError {
  if omega_j_mol.is_nan() || omega_j_mol.is_inf() || omega_j_mol <= 0.0 {
    raise InvalidParameter(
      "regular solution omega_j_mol must be finite and positive, got \{omega_j_mol}",
    )
  }
  omega_j_mol / (2.0 * GAS_CONST_J_MOL_K)
}

///|
/// Safeguarded Newton-bisection solver for `d2g_dx2(x, temp_k) = 0` on `[lo, hi]`.
fn refine_spinodal_root(
  model : RedlichKisterModel,
  temp_k : Double,
  lo_init : Double,
  hi_init : Double,
) -> Double {
  let mut lo = lo_init
  let mut hi = hi_init
  let mut f_lo = d2g_dx2_internal(model, lo, temp_k)
  let mut x = 0.5 * (lo + hi)
  for _iter = 0; _iter < 100; _iter = _iter + 1 {
    let fx = d2g_dx2_internal(model, x, temp_k)
    if fx.abs() <= 1.0e-12 || hi - lo <= 1.0e-14 * (1.0 + x) {
      return x
    }
    if (f_lo > 0.0 && fx > 0.0) || (f_lo < 0.0 && fx < 0.0) {
      lo = x
      f_lo = fx
    } else {
      hi = x
    }
    let dfx = d3g_dx3_internal(model, x, temp_k)
    let x_new = if dfx.abs() > 1.0e-15 { x - fx / dfx } else { 0.5 * (lo + hi) }
    if x_new > lo && x_new < hi {
      x = x_new
    } else {
      x = 0.5 * (lo + hi)
    }
  }
  0.5 * (lo + hi)
}

///|
/// Builds a sorted sampling grid on `[0, 1]` with logarithmic clustering near endpoints.
fn build_solution_grid() -> Array[Double] {
  let xs : Array[Double] = [0.0]
  // Logarithmic points near 0: 10^-14 to 10^-3.25
  for k = 0; k < 44; k = k + 1 {
    let exp_val = -14.0 + 0.25 * k.to_double()
    let x = @math.pow(10.0, exp_val)
    if x < 0.00095 {
      xs.push(x)
    }
  }
  // Uniform grid on [0.001, 0.999]
  let n_unif = 1000
  for i = 0; i <= n_unif; i = i + 1 {
    let x = 0.001 + 0.998 * i.to_double() / n_unif.to_double()
    xs.push(x)
  }
  // Mirror logarithmic points near 1
  for k = 43; k >= 0; k = k - 1 {
    let exp_val = -14.0 + 0.25 * k.to_double()
    let d = @math.pow(10.0, exp_val)
    if d < 0.00095 {
      xs.push(1.0 - d)
    }
  }
  xs.push(1.0)
  xs
}

///|
/// Solves `G'(x) = slope` on strictly convex interval `[lo, hi]` where `G''(x) > 0`.
fn solve_slope_on_convex_branch(
  model : RedlichKisterModel,
  temp_k : Double,
  slope : Double,
  lo_bound : Double,
  hi_bound : Double,
) -> Double {
  let mut lo = lo_bound
  let mut hi = hi_bound
  for _iter = 0; _iter < 100; _iter = _iter + 1 {
    let mid = 0.5 * (lo + hi)
    if hi - lo <= 1.0e-14 * (1.0 + mid) {
      return mid
    }
    let g1 = dg_dx_j_mol(model, mid, temp_k)
    if g1 < slope {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}

///|
/// Finds common-tangent binodal roots via 1D strictly monotonic slope bisection
/// across the left `(left_bound, spin_x1)` and right `(spin_x2, right_bound)` convex branches.
fn solve_binodal_via_slope_bisection(
  model : RedlichKisterModel,
  temp_k : Double,
  spin_x1 : Double,
  spin_x2 : Double,
  left_bound~ : Double = 1.0e-15,
  right_bound~ : Double = 1.0 - 1.0e-15,
) -> (Double, Double) raise ThermoError {
  let mut m_lo = dg_dx_j_mol(model, spin_x2, temp_k)
  let mut m_hi = dg_dx_j_mol(model, spin_x1, temp_k)
  if m_lo > m_hi {
    let tmp = m_lo
    m_lo = m_hi
    m_hi = tmp
  }
  let mut x1 = 0.5 * (left_bound + spin_x1)
  let mut x2 = 0.5 * (spin_x2 + right_bound)
  for _iter = 0; _iter < 100; _iter = _iter + 1 {
    let m_mid = 0.5 * (m_lo + m_hi)
    x1 = solve_slope_on_convex_branch(model, temp_k, m_mid, left_bound, spin_x1)
    x2 = solve_slope_on_convex_branch(
      model, temp_k, m_mid, spin_x2, right_bound,
    )
    let g1 = model.mixing_gibbs_j_mol(x1, temp_k)
    let g2 = model.mixing_gibbs_j_mol(x2, temp_k)
    let mu_a1 = g1 - x1 * m_mid
    let mu_a2 = g2 - x2 * m_mid
    let phi = mu_a1 - mu_a2
    if phi.abs() <= 1.0e-11 * (1.0 + g1.abs() + g2.abs()) ||
      m_hi - m_lo <= 1.0e-13 * (1.0 + m_mid.abs()) {
      break
    }
    // dPhi/dm = x2 - x1 > 0 => Phi is strictly increasing in m.
    if phi < 0.0 {
      m_lo = m_mid
    } else {
      m_hi = m_mid
    }
  }
  (x1, x2)
}

///|
/// Refines binodal pair `(x1, x2)` using exact analytical 2D damped Newton on the
/// common-tangent equations `G'(x1) = G'(x2)` and `mu_A(x1) = mu_A(x2)`.
fn refine_binodal_newton(
  model : RedlichKisterModel,
  temp_k : Double,
  x1_init : Double,
  x2_init : Double,
  spin_x1 : Double,
  spin_x2 : Double,
  left_bound~ : Double = 1.0e-15,
  right_bound~ : Double = 1.0 - 1.0e-15,
) -> (Double, Double, Bool) raise ThermoError {
  let mut x1 = x1_init
  let mut x2 = x2_init
  let scale = 1.0 + GAS_CONST_J_MOL_K * temp_k
  for _iter = 0; _iter < 60; _iter = _iter + 1 {
    let g1 = model.mixing_gibbs_j_mol(x1, temp_k)
    let g2 = model.mixing_gibbs_j_mol(x2, temp_k)
    let gp1 = dg_dx_j_mol(model, x1, temp_k)
    let gp2 = dg_dx_j_mol(model, x2, temp_k)
    let gpp1 = d2g_dx2_internal(model, x1, temp_k)
    let gpp2 = d2g_dx2_internal(model, x2, temp_k)
    let f1 = gp1 - gp2
    let f2 = g1 - x1 * gp1 - (g2 - x2 * gp2)
    if f1.abs() <= 1.0e-11 * scale && f2.abs() <= 1.0e-11 * scale {
      return (x1, x2, true)
    }
    if gpp1 <= 1.0e-14 || gpp2 <= 1.0e-14 || x2 - x1 <= 1.0e-14 {
      return (x1, x2, false)
    }
    let dx1 = -(g1 - g2 + (x2 - x1) * gp1) / ((x2 - x1) * gpp1)
    let dx2 = -(g1 - g2 + (x2 - x1) * gp2) / ((x2 - x1) * gpp2)
    let merit0 = f1 * f1 + f2 * f2
    let mut alpha = 1.0
    let mut accepted = false
    for _bt = 0; _bt < 30; _bt = _bt + 1 {
      let nx1 = x1 + alpha * dx1
      let nx2 = x2 + alpha * dx2
      if nx1 > left_bound && nx1 < spin_x1 && nx2 > spin_x2 && nx2 < right_bound {
        let ng1 = model.mixing_gibbs_j_mol(nx1, temp_k)
        let ng2 = model.mixing_gibbs_j_mol(nx2, temp_k)
        let ngp1 = dg_dx_j_mol(model, nx1, temp_k)
        let ngp2 = dg_dx_j_mol(model, nx2, temp_k)
        let nf1 = ngp1 - ngp2
        let nf2 = ng1 - nx1 * ngp1 - (ng2 - nx2 * ngp2)
        if nf1 * nf1 + nf2 * nf2 < merit0 ||
          (nf1.abs() <= 1.0e-11 * scale && nf2.abs() <= 1.0e-11 * scale) {
          x1 = nx1
          x2 = nx2
          accepted = true
          break
        }
      }
      alpha = alpha * 0.5
    }
    if !accepted {
      return (x1, x2, false)
    }
    if dx1.abs() * alpha <= 1.0e-14 && dx2.abs() * alpha <= 1.0e-14 {
      let fg1 = model.mixing_gibbs_j_mol(x1, temp_k)
      let fg2 = model.mixing_gibbs_j_mol(x2, temp_k)
      let fgp1 = dg_dx_j_mol(model, x1, temp_k)
      let fgp2 = dg_dx_j_mol(model, x2, temp_k)
      let ok = (fgp1 - fgp2).abs() <= 1.0e-9 * scale &&
        (fg1 - x1 * fgp1 - (fg2 - x2 * fgp2)).abs() <= 1.0e-9 * scale
      return (x1, x2, ok)
    }
  }
  (x1, x2, false)
}

///|
/// Finds the exact spinodal (`d^2 G / dx^2 = 0`) and binodal common-tangent
/// (`mu_A(x1) = mu_A(x2)`, `mu_B(x1) = mu_B(x2)`) miscibility gap boundaries
/// of `self` at temperature `temp_k` (K).
///
/// This API reports a single `MiscibilityGap` (the primary / widest thermodynamic
/// two-phase common-tangent region). When a higher-order Redlich-Kister polynomial
/// produces multiple distinct negative-curvature intervals (`d^2 G / dx^2 < 0`),
/// all spinodal intervals are scanned and the widest convex-hull tie-line gap is
/// refined and returned.
pub fn RedlichKisterModel::find_miscibility_gap(
  self : RedlichKisterModel,
  temp_k : Double,
) -> MiscibilityGap raise ThermoError {
  validate_temp_k(temp_k)
  validate_rk_params(self)
  let xs = build_solution_grid()
  let n = xs.length()

  // Scan interior points for all distinct contiguous negative-curvature intervals.
  let neg_runs : Array[(Int32, Int32)] = []
  let mut run_start : Int32 = -1
  let mut min_g2 = 1.0e300
  let mut min_idx : Int32 = 1
  for i = 1; i < n - 1; i = i + 1 {
    let g2 = d2g_dx2_internal(self, xs[i], temp_k)
    if g2 < min_g2 {
      min_g2 = g2
      min_idx = i
    }
    if g2 < 0.0 {
      if run_start < 0 {
        run_start = i
      }
    } else if run_start >= 0 {
      neg_runs.push((run_start, i - 1))
      run_start = -1
    }
  }
  if run_start >= 0 {
    neg_runs.push((run_start, n - 2))
  }

  let spin_intervals : Array[(Double, Double)] = []
  if !neg_runs.is_empty() {
    for run in neg_runs {
      let lo_a = if xs[run.0 - 1] <= 0.0 { 1.0e-15 } else { xs[run.0 - 1] }
      let lo_b = xs[run.0]
      let hi_a = xs[run.1]
      let hi_b = if xs[run.1 + 1] >= 1.0 {
        1.0 - 1.0e-15
      } else {
        xs[run.1 + 1]
      }
      let s1 = refine_spinodal_root(self, temp_k, lo_a, lo_b)
      let s2 = refine_spinodal_root(self, temp_k, hi_a, hi_b)
      spin_intervals.push((s1, s2))
    }
  } else {
    // Golden-section local check around min_idx in case T is infinitesimally below T_c.
    let mut a = if min_idx > 1 { xs[min_idx - 1] } else { xs[1] }
    let mut b = if min_idx + 1 < n - 1 { xs[min_idx + 1] } else { xs[n - 2] }
    let phi_g = 0.6180339887498949
    for _iter = 0; _iter < 50; _iter = _iter + 1 {
      let c = b - phi_g * (b - a)
      let d = a + phi_g * (b - a)
      if d2g_dx2_internal(self, c, temp_k) < d2g_dx2_internal(self, d, temp_k) {
        b = d
      } else {
        a = c
      }
    }
    let x_min = 0.5 * (a + b)
    if d2g_dx2_internal(self, x_min, temp_k) < -1.0e-12 {
      let lo_a = if min_idx > 1 { xs[min_idx - 1] } else { 1.0e-15 }
      let hi_b = if min_idx + 1 < n - 1 {
        xs[min_idx + 1]
      } else {
        1.0 - 1.0e-15
      }
      let s1 = refine_spinodal_root(self, temp_k, lo_a, x_min)
      let s2 = refine_spinodal_root(self, temp_k, x_min, hi_b)
      spin_intervals.push((s1, s2))
    }
  }

  if spin_intervals.is_empty() {
    return {
      temp_k,
      has_gap: false,
      binodal_x1: 0.0,
      binodal_x2: 0.0,
      spinodal_x1: 0.0,
      spinodal_x2: 0.0,
    }
  }

  // Compute 1D lower convex hull on the sampled grid to obtain accurate global
  // common-tangent initial guess(es) across all unstable intervals.
  let hull : Array[(Double, Double)] = []
  for x in xs {
    let g = self.mixing_gibbs_j_mol(x, temp_k)
    while hull.length() >= 2 {
      let m = hull.length()
      let a = hull[m - 2]
      let b = hull[m - 1]
      let cross = (b.0 - a.0) * (g - a.1) - (b.1 - a.1) * (x - a.0)
      if cross <= 0.0 {
        let _ = hull.pop()
      } else {
        break
      }
    }
    hull.push((x, g))
  }

  // Pick the widest lower-hull common-tangent chord spanning at least one spinodal interval.
  let mut spinodal_x1 = spin_intervals[0].0
  let mut spinodal_x2 = spin_intervals[spin_intervals.length() - 1].1
  let mut left_bound = 1.0e-15
  let mut right_bound = 1.0 - 1.0e-15
  let mut x1_guess = 0.5 * (left_bound + spinodal_x1)
  let mut x2_guess = 0.5 * (spinodal_x2 + right_bound)
  let mut best_span = -1.0
  for i = 0; i + 1 < hull.length(); i = i + 1 {
    let xa = hull[i].0
    let xb = hull[i + 1].0
    let mut first_k : Int32 = -1
    let mut last_k : Int32 = -1
    for k = 0; k < spin_intervals.length(); k = k + 1 {
      let (s1, s2) = spin_intervals[k]
      if xa <= s1 && xb >= s2 {
        if first_k < 0 {
          first_k = k
        }
        last_k = k
      }
    }
    if first_k >= 0 && xb - xa > best_span {
      best_span = xb - xa
      spinodal_x1 = spin_intervals[first_k].0
      spinodal_x2 = spin_intervals[last_k].1
      left_bound = if first_k > 0 {
        spin_intervals[first_k - 1].1
      } else {
        1.0e-15
      }
      right_bound = if last_k + 1 < spin_intervals.length() {
        spin_intervals[last_k + 1].0
      } else {
        1.0 - 1.0e-15
      }
      x1_guess = if xa > left_bound && xa < spinodal_x1 {
        xa
      } else {
        0.5 * (left_bound + spinodal_x1)
      }
      x2_guess = if xb > spinodal_x2 && xb < right_bound {
        xb
      } else {
        0.5 * (spinodal_x2 + right_bound)
      }
    }
  }

  let (nx1, nx2, converged) = refine_binodal_newton(
    self,
    temp_k,
    x1_guess,
    x2_guess,
    spinodal_x1,
    spinodal_x2,
    left_bound~,
    right_bound~,
  )
  let (binodal_x1, binodal_x2) = if converged {
    (nx1, nx2)
  } else {
    // Guaranteed fallback: strictly monotonic 1D slope bisection + Newton polish.
    let (bx1, bx2) = solve_binodal_via_slope_bisection(
      self,
      temp_k,
      spinodal_x1,
      spinodal_x2,
      left_bound~,
      right_bound~,
    )
    let (px1, px2, p_ok) = refine_binodal_newton(
      self,
      temp_k,
      bx1,
      bx2,
      spinodal_x1,
      spinodal_x2,
      left_bound~,
      right_bound~,
    )
    if p_ok {
      (px1, px2)
    } else {
      (bx1, bx2)
    }
  }

  { temp_k, has_gap: true, binodal_x1, binodal_x2, spinodal_x1, spinodal_x2, }
}
