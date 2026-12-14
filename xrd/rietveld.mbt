///|
/// Space-group-constrained Rietveld refinement engine built on `yyyt0807/curvefit`.
/// Automatically enforces:
/// - crystal-system metric constraints on unit-cell parameters,
/// - Wyckoff site-symmetry constraints on fractional atomic coordinates.

///|
/// Flags controlling which parameter groups are refined vs. held fixed.
#derive(Eq, Debug)
pub struct RefinementFlags {
  refine_scale : Bool
  refine_zero_shift : Bool
  refine_background : Bool
  refine_lattice : Bool
  refine_profile_u : Bool
  refine_profile_v : Bool
  refine_profile_w : Bool
  refine_profile_eta : Bool
  refine_profile_asymmetry : Bool
  refine_positions : Bool
  refine_b_iso : Bool
  refine_aniso_u : Bool
  refine_occupancies : Bool
}

///|
pub fn RefinementFlags::basic(
  refine_scale~ : Bool = true,
  refine_zero_shift~ : Bool = true,
  refine_background~ : Bool = true,
  refine_lattice~ : Bool = true,
  refine_profile_u~ : Bool = false,
  refine_profile_v~ : Bool = false,
  refine_profile_w~ : Bool = true,
  refine_profile_eta~ : Bool = true,
  refine_profile_asymmetry~ : Bool = false,
  refine_positions~ : Bool = false,
  refine_b_iso~ : Bool = false,
  refine_aniso_u~ : Bool = false,
  refine_occupancies~ : Bool = false,
) -> RefinementFlags {
  {
    refine_scale,
    refine_zero_shift,
    refine_background,
    refine_lattice,
    refine_profile_u,
    refine_profile_v,
    refine_profile_w,
    refine_profile_eta,
    refine_profile_asymmetry,
    refine_positions,
    refine_b_iso,
    refine_aniso_u,
    refine_occupancies,
  }
}

///|
/// Solver options for Rietveld refinement.
#derive(Debug)
pub struct RietveldOptions {
  max_iterations : Int32
  max_evaluations : Int32
  gradient_tolerance : Double
  step_tolerance : Double
  cost_tolerance : Double
  difference_step : Double
  /// Optional per-point precision weights `w_i = 1 / sigma_i^2`. Defaults to `1 / max(y_obs_i, 1.0)`.
  weights : Array[Double]?
}

///|
pub fn RietveldOptions::default(
  max_iterations~ : Int32 = 60,
  max_evaluations~ : Int32 = 2000,
  gradient_tolerance~ : Double = 1.0e-7,
  step_tolerance~ : Double = 1.0e-7,
  cost_tolerance~ : Double = 1.0e-8,
  difference_step~ : Double = 1.0e-5,
  weights~ : Array[Double]? = None,
) -> RietveldOptions {
  {
    max_iterations,
    max_evaluations,
    gradient_tolerance,
    step_tolerance,
    cost_tolerance,
    difference_step,
    weights,
  }
}

///|
/// Standard Rietveld agreement indices (R-factors in percent, plus GOF and chi^2).
#derive(Debug)
pub struct RietveldMetrics {
  /// Profile R-factor `R_p` (%).
  r_p : Double
  /// Weighted profile R-factor `R_wp` (%).
  r_wp : Double
  /// Expected R-factor `R_exp` (%).
  r_exp : Double
  /// Goodness of fit `S = R_wp / R_exp`.
  gof : Double
  /// Reduced chi-squared `chi^2 = S^2`.
  chi_sq : Double
  /// Free parameter count `P`.
  free_parameters : Int32
  /// Observation point count `N`.
  observations : Int32
}

///|
/// Result of a Rietveld refinement run.
#derive(Debug)
pub struct RietveldResult {
  structure : @crystal.CrystalStructure
  profile : ProfileParams
  background : BackgroundParams
  scale : Double
  zero_shift : Double
  pattern : PowderPattern
  residuals : Array[Double]
  metrics : RietveldMetrics
  parameter_names : Array[String]
  parameter_values : Array[Double]
  parameter_esds : Array[Double]?
  iterations : Int32
  converged : Bool
}

///|
priv enum LatticeParamMode {
  CubicA
  TetragonalAC
  HexagonalAC
  RhombohedralAAlpha
  OrthorhombicABC
  MonoclinicBeta
  MonoclinicGamma
  MonoclinicAlpha
  TriclinicAll
}

///|
/// Determines the monoclinic unique axis (`a`, `b`, or `c`) directly from the space group's
/// symmetry operations (2-fold rotation axis or mirror-plane normal), falling back to lattice
/// angles only if no axis-aligned monoclinic operation is found.
fn detect_monoclinic_mode(
  lat : @crystal.Lattice,
  sg : @crystal.SpaceGroup,
) -> LatticeParamMode {
  for op in sg.operations {
    let det = op.det()
    let tr = op.trace()
    let r = op.rot
    // For a 2-fold rotation (det = +1, tr = -1), R * e_i = +e_i along the unique axis.
    // For a mirror/glide (det = -1, tr = +1), R * e_i = -e_i along the unique axis normal.
    if (det == 1 && tr == -1) || (det == -1 && tr == 1) {
      let sgn = det
      if r[0] == sgn && r[3] == 0 && r[6] == 0 && r[1] == 0 && r[2] == 0 {
        return MonoclinicAlpha
      }
      if r[4] == sgn && r[1] == 0 && r[7] == 0 && r[3] == 0 && r[5] == 0 {
        return MonoclinicBeta
      }
      if r[8] == sgn && r[2] == 0 && r[5] == 0 && r[6] == 0 && r[7] == 0 {
        return MonoclinicGamma
      }
    }
  }
  if (lat.alpha - 90.0).abs() < 1.0e-2 && (lat.gamma - 90.0).abs() < 1.0e-2 {
    MonoclinicBeta
  } else if (lat.alpha - 90.0).abs() < 1.0e-2 &&
    (lat.beta - 90.0).abs() < 1.0e-2 {
    MonoclinicGamma
  } else {
    MonoclinicAlpha
  }
}

///|
fn detect_lattice_mode(
  lat : @crystal.Lattice,
  sg : @crystal.SpaceGroup,
) -> LatticeParamMode {
  match sg.crystal_system {
    @crystal.Cubic => CubicA
    @crystal.Tetragonal => TetragonalAC
    @crystal.Hexagonal => HexagonalAC
    @crystal.Trigonal =>
      if (lat.gamma - 120.0).abs() < 1.0e-2 && (lat.alpha - 90.0).abs() < 1.0e-2 {
        HexagonalAC
      } else {
        RhombohedralAAlpha
      }
    @crystal.Orthorhombic => OrthorhombicABC
    @crystal.Monoclinic => detect_monoclinic_mode(lat, sg)
    @crystal.Triclinic => TriclinicAll
  }
}

///|
fn reconstruct_lattice(
  mode : LatticeParamMode,
  p : Array[Double],
  offset : Int32,
) -> @crystal.Lattice raise @crystal.CrystalError {
  match mode {
    CubicA => @crystal.Lattice::cubic(p[offset])
    TetragonalAC => @crystal.Lattice::tetragonal(p[offset], p[offset + 1])
    HexagonalAC => @crystal.Lattice::hexagonal(p[offset], p[offset + 1])
    RhombohedralAAlpha =>
      @crystal.Lattice::rhombohedral(p[offset], p[offset + 1])
    OrthorhombicABC =>
      @crystal.Lattice::orthorhombic(p[offset], p[offset + 1], p[offset + 2])
    MonoclinicBeta =>
      @crystal.Lattice::from_parameters(
        p[offset],
        p[offset + 1],
        p[offset + 2],
        90.0,
        p[offset + 3],
        90.0,
      )
    MonoclinicGamma =>
      @crystal.Lattice::from_parameters(
        p[offset],
        p[offset + 1],
        p[offset + 2],
        90.0,
        90.0,
        p[offset + 3],
      )
    MonoclinicAlpha =>
      @crystal.Lattice::from_parameters(
        p[offset],
        p[offset + 1],
        p[offset + 2],
        p[offset + 3],
        90.0,
        90.0,
      )
    TriclinicAll =>
      @crystal.Lattice::from_parameters(
        p[offset],
        p[offset + 1],
        p[offset + 2],
        p[offset + 3],
        p[offset + 4],
        p[offset + 5],
      )
  }
}

///|
fn triclinic_metric_det(
  alpha_deg : Double,
  beta_deg : Double,
  gamma_deg : Double,
) -> Double {
  let ca = @math.cos(alpha_deg * DEG_TO_RAD)
  let cb = @math.cos(beta_deg * DEG_TO_RAD)
  let cg = @math.cos(gamma_deg * DEG_TO_RAD)
  1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg
}

///|
/// Projects lattice parameters in `p` smoothly onto the physically valid metric cone
/// and returns the L2 projection violation distance for smooth barrier penalization.
fn project_lattice_params(
  mode : LatticeParamMode,
  p : Array[Double],
  offset : Int32,
) -> Double {
  let mut pen_sq = 0.0
  let clamp_len = fn(idx : Int32) {
    let v = p[idx]
    if v < 0.05 {
      let d = 0.05 - v
      pen_sq += d * d
      p[idx] = 0.05
    }
  }
  let clamp_ang = fn(idx : Int32, lo : Double, hi : Double) {
    let v = p[idx]
    if v < lo {
      let d = lo - v
      pen_sq += d * d
      p[idx] = lo
    } else if v > hi {
      let d = v - hi
      pen_sq += d * d
      p[idx] = hi
    }
  }
  match mode {
    CubicA => clamp_len(offset)
    TetragonalAC | HexagonalAC => {
      clamp_len(offset)
      clamp_len(offset + 1)
    }
    RhombohedralAAlpha => {
      clamp_len(offset)
      // Rhombohedral volume > 0 requires alpha < 120 deg
      clamp_ang(offset + 1, 10.0, 119.0)
    }
    OrthorhombicABC => {
      clamp_len(offset)
      clamp_len(offset + 1)
      clamp_len(offset + 2)
    }
    MonoclinicBeta | MonoclinicGamma | MonoclinicAlpha => {
      clamp_len(offset)
      clamp_len(offset + 1)
      clamp_len(offset + 2)
      clamp_ang(offset + 3, 10.0, 170.0)
    }
    TriclinicAll => {
      clamp_len(offset)
      clamp_len(offset + 1)
      clamp_len(offset + 2)
      clamp_ang(offset + 3, 10.0, 170.0)
      clamp_ang(offset + 4, 10.0, 170.0)
      clamp_ang(offset + 5, 10.0, 170.0)
      let a0 = p[offset + 3]
      let b0 = p[offset + 4]
      let g0 = p[offset + 5]
      if triclinic_metric_det(a0, b0, g0) <= 1.0e-4 {
        // Binary search blend toward orthogonal (90, 90, 90) along ray
        let mut lo = 0.0
        let mut hi = 1.0
        for _it = 0; _it < 24; _it = _it + 1 {
          let mid = 0.5 * (lo + hi)
          let am = a0 + mid * (90.0 - a0)
          let bm = b0 + mid * (90.0 - b0)
          let gm = g0 + mid * (90.0 - g0)
          if triclinic_metric_det(am, bm, gm) > 1.0e-4 {
            hi = mid
          } else {
            lo = mid
          }
        }
        let da = hi * (90.0 - a0)
        let db = hi * (90.0 - b0)
        let dg = hi * (90.0 - g0)
        pen_sq += da * da + db * db + dg * dg
        p[offset + 3] = a0 + da
        p[offset + 4] = b0 + db
        p[offset + 5] = g0 + dg
      }
    }
  }
  pen_sq.sqrt()
}

///|
/// Inverts a small dense square matrix via Gauss-Jordan elimination with partial pivoting.
fn invert_small_matrix(a : Array[Array[Double]]) -> Array[Array[Double]]? {
  let n = a.length()
  if n == 0 {
    return Some([])
  }
  let aug = Array::makei(n, fn(i) {
    Array::makei(2 * n, fn(j) {
      if j < n {
        a[i][j]
      } else if j - n == i {
        1.0
      } else {
        0.0
      }
    })
  })
  for col = 0; col < n; col = col + 1 {
    let mut pivot_row = col
    let mut pivot_val = aug[col][col].abs()
    for r = col + 1; r < n; r = r + 1 {
      let v = aug[r][col].abs()
      if v > pivot_val {
        pivot_val = v
        pivot_row = r
      }
    }
    if pivot_val < 1.0e-18 || pivot_val.is_nan() || pivot_val.is_inf() {
      return None
    }
    if pivot_row != col {
      let tmp = aug[col]
      aug[col] = aug[pivot_row]
      aug[pivot_row] = tmp
    }
    let diag = aug[col][col]
    for j = col; j < 2 * n; j = j + 1 {
      aug[col][j] /= diag
    }
    for r = 0; r < n; r = r + 1 {
      if r == col {
        continue
      }
      let factor = aug[r][col]
      if factor != 0.0 {
        for j = col; j < 2 * n; j = j + 1 {
          aug[r][j] -= factor * aug[col][j]
        }
      }
    }
  }
  Some(Array::makei(n, fn(i) { Array::makei(n, fn(j) { aug[i][n + j] }) }))
}

///|
/// Computes parameter ESDs on the reduced interior-free (non-fixed, non-clamped) Jacobian
/// submatrix using column-equilibrated QR (with Tikhonov-damped normal-equation fallback).
/// Fixed and bound-clamped parameters receive ESD = 0.0.
fn compute_reduced_esds(
  params : Array[@curvefit.Parameter],
  values : Array[Double],
  residual_fn : (Array[Double]) -> Array[Double],
  weights : Array[Double],
  diff_step : Double,
) -> Array[Double]? {
  let n_params = params.length()
  let interior : Array[Int32] = []
  for i = 0; i < n_params; i = i + 1 {
    let par = params[i]
    if par.fixed {
      continue
    }
    let v = values[i]
    let tol = 1.0e-9 * par.scale.abs().max(1.0)
    let at_lo = match par.lower {
      Some(lo) => v <= lo + tol
      None => false
    }
    let at_hi = match par.upper {
      Some(hi) => v >= hi - tol
      None => false
    }
    if !at_lo && !at_hi {
      interior.push(i)
    }
  }
  let k = interior.length()
  let esds = Array::make(n_params, 0.0)
  if k == 0 {
    return Some(esds)
  }
  let r0 = residual_fn(values)
  let n = r0.length()
  if n <= k {
    return None
  }
  let sqrt_w = Array::makei(n, fn(i) {
    let w = weights[i]
    if w > 0.0 {
      w.sqrt()
    } else {
      0.0
    }
  })
  let mut sum_w_r2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let wr = sqrt_w[i] * r0[i]
    sum_w_r2 += wr * wr
  }
  let chi2_red = sum_w_r2 / (n - k).to_double()
  let j_cols : Array[Array[Double]] = []
  let col_norms : Array[Double] = []
  for c = 0; c < k; c = c + 1 {
    let idx = interior[c]
    let par = params[idx]
    let v = values[idx]
    let mut h = diff_step * v.abs().max(par.scale.abs()).max(1.0e-6)
    match par.lower {
      Some(lo) => if v - h < lo { h = 0.5 * (v - lo) }
      None => ()
    }
    match par.upper {
      Some(hi) => if v + h > hi { h = 0.5 * (hi - v) }
      None => ()
    }
    let col = Array::make(n, 0.0)
    if h > 1.0e-15 {
      let p_plus = values.copy()
      let p_minus = values.copy()
      p_plus[idx] = v + h
      p_minus[idx] = v - h
      let r_plus = residual_fn(p_plus)
      let r_minus = residual_fn(p_minus)
      let inv_2h = 0.5 / h
      let mut norm2 = 0.0
      for i = 0; i < n; i = i + 1 {
        let val = sqrt_w[i] * (r_plus[i] - r_minus[i]) * inv_2h
        col[i] = val
        norm2 += val * val
      }
      col_norms.push(norm2.sqrt())
    } else {
      col_norms.push(0.0)
    }
    j_cols.push(col)
  }
  let active_cols : Array[Int32] = []
  for c = 0; c < k; c = c + 1 {
    if col_norms[c] > 1.0e-15 {
      active_cols.push(c)
    }
  }
  let m = active_cols.length()
  if m == 0 {
    return Some(esds)
  }
  let j_mat = Array::makei(n, fn(i) {
    Array::makei(m, fn(j) {
      let c = active_cols[j]
      j_cols[c][i] / col_norms[c]
    })
  })
  let rhs_zero = Array::make(n, 0.0)
  match @curvefit.qr_factor(j_mat, rhs_zero, tolerance=1.0e-10) {
    Ok(q) =>
      if q.rank == m {
        match q.inverse_gram() {
          Some(inv) => {
            for j = 0; j < m; j = j + 1 {
              let c = active_cols[j]
              let idx = interior[c]
              let d = col_norms[c]
              let var_j = (inv[j][j] * chi2_red).max(0.0) / (d * d)
              let se = var_j.sqrt()
              if !se.is_nan() && !se.is_inf() {
                esds[idx] = se
              }
            }
            return Some(esds)
          }
          None => ()
        }
      }
    Err(_) => ()
  }
  // Tikhonov-damped normal equations fallback for rank-deficient submatrices
  let h_mat = Array::makei(m, fn(r) {
    Array::makei(m, fn(c) {
      let mut s = 0.0
      for i = 0; i < n; i = i + 1 {
        s += j_mat[i][r] * j_mat[i][c]
      }
      if r == c {
        s + 1.0e-10
      } else {
        s
      }
    })
  })
  match invert_small_matrix(h_mat) {
    Some(inv) => {
      for j = 0; j < m; j = j + 1 {
        let c = active_cols[j]
        let idx = interior[c]
        let d = col_norms[c]
        let var_j = (inv[j][j] * chi2_red).max(0.0) / (d * d)
        let se = var_j.sqrt()
        if !se.is_nan() && !se.is_inf() {
          esds[idx] = se
        }
      }
      Some(esds)
    }
    None => None
  }
}

///|
/// Computes standard Rietveld R-factors (`R_p`, `R_wp`, `R_exp`, `GOF`, `chi^2`).
pub fn compute_rietveld_metrics(
  y_obs : Array[Double],
  y_calc : Array[Double],
  weights : Array[Double],
  free_parameters : Int32,
) -> RietveldMetrics {
  let n = y_obs.length()
  let mut sum_abs_diff = 0.0
  let mut sum_obs = 0.0
  let mut sum_w_diff2 = 0.0
  let mut sum_w_obs2 = 0.0
  for i = 0; i < n; i = i + 1 {
    let yo = y_obs[i]
    let diff = yo - y_calc[i]
    let w = weights[i]
    sum_abs_diff += diff.abs()
    sum_obs += yo.abs()
    sum_w_diff2 += w * diff * diff
    sum_w_obs2 += w * yo * yo
  }
  let r_p = if sum_obs > 0.0 { 100.0 * sum_abs_diff / sum_obs } else { 0.0 }
  let r_wp = if sum_w_obs2 > 0.0 {
    100.0 * (sum_w_diff2 / sum_w_obs2).sqrt()
  } else {
    0.0
  }
  let dof = if n > free_parameters { n - free_parameters } else { 1 }
  let r_exp = if sum_w_obs2 > 0.0 {
    100.0 * (dof.to_double() / sum_w_obs2).sqrt()
  } else {
    0.0
  }
  let gof = if r_exp > 0.0 { r_wp / r_exp } else { 0.0 }
  {
    r_p,
    r_wp,
    r_exp,
    gof,
    chi_sq: gof * gof,
    free_parameters,
    observations: n,
  }
}

///|
/// Runs space-group-constrained Rietveld refinement of `initial_structure`, `initial_profile`,
/// `initial_background`, `initial_scale`, and `initial_zero_shift` against observed powder XRD data
/// `(two_theta, y_obs)`.
pub fn refine_rietveld(
  initial_structure : @crystal.CrystalStructure,
  two_theta : Array[Double],
  y_obs : Array[Double],
  config : DiffractionConfig,
  initial_profile : ProfileParams,
  initial_background : BackgroundParams,
  initial_scale~ : Double = 1.0,
  initial_zero_shift~ : Double = 0.0,
  flags~ : RefinementFlags = RefinementFlags::basic(),
  options~ : RietveldOptions = RietveldOptions::default(),
) -> RietveldResult raise XrdError {
  let n = two_theta.length()
  if n == 0 || n != y_obs.length() {
    raise InvalidRange(
      "two_theta (\{n}) and y_obs (\{y_obs.length()}) must have equal non-zero length",
    )
  }
  let weights = match options.weights {
    Some(w) => {
      if w.length() != n {
        raise InvalidRange("weights length must match observation length")
      }
      w.copy()
    }
    None =>
      Array::makei(n, fn(i) {
        let v = y_obs[i]
        1.0 / (if v > 1.0 { v } else { 1.0 })
      })
  }
  let rad_components = config.radiation.components()
  // Precompute reflection indices once with generous margin for lattice variation (+/- 15%)
  let mut tt_max = two_theta[0]
  for x in two_theta {
    if x > tt_max {
      tt_max = x
    }
  }
  let gen_max = if tt_max + 8.0 < 179.0 { tt_max + 8.0 } else { 179.0 }
  let mut min_lambda = rad_components[0].0
  for comp in rad_components {
    if comp.0 < min_lambda {
      min_lambda = comp.0
    }
  }
  let d_min_padded = 0.85 *
    min_lambda /
    (2.0 * @math.sin(0.5 * gen_max * DEG_TO_RAD))
  let indices = generate_reflection_indices(
    initial_structure.lattice,
    initial_structure.space_group,
    d_min_padded,
  )

  // Build constrained parameter layout
  let params : Array[@curvefit.Parameter] = []
  let idx_scale = params.length()
  params.push(
    @curvefit.parameter(
      "scale",
      initial_scale,
      lower=1.0e-12,
      fixed=!flags.refine_scale,
      scale=if initial_scale.abs() > 1.0e-12 {
        initial_scale.abs()
      } else {
        1.0
      },
    ),
  )
  let idx_zero = params.length()
  params.push(
    @curvefit.parameter(
      "zero_shift",
      initial_zero_shift,
      lower=-2.0,
      upper=2.0,
      fixed=!flags.refine_zero_shift,
      scale=0.1,
    ),
  )
  // Background Chebyshev coefficients
  let idx_bg = params.length()
  let n_bg = initial_background.coeffs.length()
  for k = 0; k < n_bg; k = k + 1 {
    let c0 = initial_background.coeffs[k]
    params.push(
      @curvefit.parameter(
        "bg_\{k}",
        c0,
        fixed=!flags.refine_background,
        scale=if c0.abs() > 1.0 { c0.abs() } else { 10.0 },
      ),
    )
  }
  // Crystal-system-constrained lattice parameters
  let idx_lat = params.length()
  let lat = initial_structure.lattice
  let lat_mode = detect_lattice_mode(lat, initial_structure.space_group)
  let add_len = fn(name : String, val : Double) {
    params.push(
      @curvefit.parameter(
        name,
        val,
        lower=0.5 * val,
        upper=1.5 * val,
        fixed=!flags.refine_lattice,
        scale=val,
      ),
    )
  }
  let add_ang = fn(name : String, val : Double) {
    params.push(
      @curvefit.parameter(
        name,
        val,
        lower=30.0,
        upper=150.0,
        fixed=!flags.refine_lattice,
        scale=90.0,
      ),
    )
  }
  match lat_mode {
    CubicA => add_len("a", lat.a)
    TetragonalAC | HexagonalAC => {
      add_len("a", lat.a)
      add_len("c", lat.c)
    }
    RhombohedralAAlpha => {
      add_len("a", lat.a)
      add_ang("alpha", lat.alpha)
    }
    OrthorhombicABC => {
      add_len("a", lat.a)
      add_len("b", lat.b)
      add_len("c", lat.c)
    }
    MonoclinicBeta => {
      add_len("a", lat.a)
      add_len("b", lat.b)
      add_len("c", lat.c)
      add_ang("beta", lat.beta)
    }
    MonoclinicGamma => {
      add_len("a", lat.a)
      add_len("b", lat.b)
      add_len("c", lat.c)
      add_ang("gamma", lat.gamma)
    }
    MonoclinicAlpha => {
      add_len("a", lat.a)
      add_len("b", lat.b)
      add_len("c", lat.c)
      add_ang("alpha", lat.alpha)
    }
    TriclinicAll => {
      add_len("a", lat.a)
      add_len("b", lat.b)
      add_len("c", lat.c)
      add_ang("alpha", lat.alpha)
      add_ang("beta", lat.beta)
      add_ang("gamma", lat.gamma)
    }
  }
  // Profile parameters
  let idx_prof = params.length()
  params.push(
    @curvefit.parameter(
      "profile_u",
      initial_profile.u,
      lower=-1.0,
      upper=5.0,
      fixed=!flags.refine_profile_u,
      scale=0.05,
    ),
  )
  params.push(
    @curvefit.parameter(
      "profile_v",
      initial_profile.v,
      lower=-5.0,
      upper=5.0,
      fixed=!flags.refine_profile_v,
      scale=0.05,
    ),
  )
  params.push(
    @curvefit.parameter(
      "profile_w",
      initial_profile.w,
      lower=0.0,
      upper=5.0,
      fixed=!flags.refine_profile_w,
      scale=0.05,
    ),
  )
  let (eta0_lo, eta0_hi) = match initial_profile.model {
    PseudoVoigt => (0.0, 1.0)
    ThompsonCoxHastings => (0.0, 5.0)
  }
  params.push(
    @curvefit.parameter(
      "profile_eta0",
      initial_profile.eta0,
      lower=eta0_lo,
      upper=eta0_hi,
      fixed=!flags.refine_profile_eta,
      scale=0.2,
    ),
  )
  let (eta1_lo, eta1_hi, eta1_scale) = match initial_profile.model {
    PseudoVoigt => (-0.02, 0.02, 0.001)
    ThompsonCoxHastings => (0.0, 5.0, 0.05)
  }
  params.push(
    @curvefit.parameter(
      "profile_eta1",
      initial_profile.eta1,
      lower=eta1_lo,
      upper=eta1_hi,
      fixed=!flags.refine_profile_eta,
      scale=eta1_scale,
    ),
  )
  params.push(
    @curvefit.parameter(
      "profile_asym",
      initial_profile.asymmetry,
      lower=-2.0,
      upper=2.0,
      fixed=!flags.refine_profile_asymmetry,
      scale=0.1,
    ),
  )

  // Space-group Wyckoff position DOFs for each asymmetric site
  let n_sites = initial_structure.asymmetric_sites.length()
  let site_dirs : Array[Array[@crystal.Vec3]] = []
  let site_dof_offsets : Array[Int32] = []
  for s_idx = 0; s_idx < n_sites; s_idx = s_idx + 1 {
    let site = initial_structure.asymmetric_sites[s_idx]
    let c = initial_structure.space_group.site_position_constraint(site.frac) catch {
      _ =>
        raise RefinementFailed(
          "failed to derive Wyckoff constraints for site '\{site.label}'",
        )
    }
    site_dirs.push(c.free_directions)
    site_dof_offsets.push(params.length())
    for d_idx = 0; d_idx < c.free_directions.length(); d_idx = d_idx + 1 {
      params.push(
        @curvefit.parameter(
          "site_\{site.label}_dof\{d_idx}",
          0.0,
          lower=-0.25,
          upper=0.25,
          fixed=!flags.refine_positions,
          scale=0.02,
        ),
      )
    }
  }
  // Site isotropic B_iso, symmetry-constrained anisotropic ADP (beta_ij), and occupancy parameters
  let idx_biso = params.length()
  for s_idx = 0; s_idx < n_sites; s_idx = s_idx + 1 {
    let site = initial_structure.asymmetric_sites[s_idx]
    params.push(
      @curvefit.parameter(
        "site_\{site.label}_b_iso",
        site.b_iso,
        lower=0.0,
        upper=20.0,
        // B_iso has no effect on sites whose Debye-Waller factor comes from `aniso_u`.
        fixed=!flags.refine_b_iso ||
          flags.refine_aniso_u ||
          site.aniso_u is Some(_),
        scale=1.0,
      ),
    )
  }
  let adp_bases : Array[Array[FixedArray[Double]]] = []
  let adp_offsets : Array[Int32] = []
  for s_idx = 0; s_idx < n_sites; s_idx = s_idx + 1 {
    let site = initial_structure.asymmetric_sites[s_idx]
    adp_offsets.push(params.length())
    if flags.refine_aniso_u {
      let adp_c = initial_structure.space_group.site_adp_constraint(site.frac) catch {
        _ =>
          raise RefinementFailed(
            "failed to derive site ADP constraints for '\{site.label}'",
          )
      }
      adp_bases.push(adp_c.beta_basis)
      let init_u = match site.aniso_u {
        Some(u) =>
          initial_structure.space_group.symmetrize_adp(
            site.frac,
            u,
            initial_structure.lattice,
          )
        None =>
          @crystal.AnisoU::from_b_iso(site.b_iso, initial_structure.lattice)
      }
      let b0 = init_u.to_beta(initial_structure.lattice)
      for k = 0; k < adp_c.beta_basis.length(); k = k + 1 {
        let ek = adp_c.beta_basis[k]
        let mut coeff = 0.0
        for m = 0; m < 6; m = m + 1 {
          coeff += b0[m] * ek[m]
        }
        params.push(
          @curvefit.parameter(
            "site_\{site.label}_adp\{k}",
            coeff,
            lower=-0.5,
            upper=0.5,
            fixed=false,
            scale=0.005,
          ),
        )
      }
    } else {
      adp_bases.push([])
    }
  }
  let idx_occ = params.length()
  let site_total_occs : Array[Double] = []
  for s_idx = 0; s_idx < n_sites; s_idx = s_idx + 1 {
    let site = initial_structure.asymmetric_sites[s_idx]
    let tot = site.total_occupancy()
    site_total_occs.push(tot)
    let occ0 = if site.occupancies.is_empty() {
      1.0
    } else {
      site.occupancies[0].occupancy
    }
    let occ_upper = if site.occupancies.length() >= 2 {
      tot
    } else {
      occ0.max(2.0)
    }
    params.push(
      @curvefit.parameter(
        "site_\{site.label}_occ",
        occ0,
        lower=0.0,
        upper=occ_upper,
        fixed=!flags.refine_occupancies,
        scale=0.5,
      ),
    )
  }

  let unpack = fn(
    p : Array[Double],
  ) -> (
    @crystal.CrystalStructure,
    ProfileParams,
    BackgroundParams,
    Double,
    Double,
  ) raise XrdError {
    let sc = p[idx_scale]
    let zs = p[idx_zero]
    let bg_coeffs : Array[Double] = Array::makei(n_bg, fn(k) { p[idx_bg + k] })
    let bg = BackgroundParams::chebyshev(bg_coeffs)
    let new_lat = reconstruct_lattice(lat_mode, p, idx_lat) catch {
      _ =>
        raise RefinementFailed("invalid lattice parameters during refinement")
    }
    let prof : ProfileParams = {
      model: initial_profile.model,
      u: p[idx_prof],
      v: p[idx_prof + 1],
      w: p[idx_prof + 2],
      eta0: p[idx_prof + 3],
      eta1: p[idx_prof + 4],
      asymmetry: p[idx_prof + 5],
      cutoff_fwhm: initial_profile.cutoff_fwhm,
    }
    let new_sites : Array[@crystal.Site] = []
    for s_idx = 0; s_idx < n_sites; s_idx = s_idx + 1 {
      let base = initial_structure.asymmetric_sites[s_idx]
      let mut fx = base.frac.x
      let mut fy = base.frac.y
      let mut fz = base.frac.z
      let dirs = site_dirs[s_idx]
      let off = site_dof_offsets[s_idx]
      for d_idx = 0; d_idx < dirs.length(); d_idx = d_idx + 1 {
        let delta = p[off + d_idx]
        fx += delta * dirs[d_idx].x
        fy += delta * dirs[d_idx].y
        fz += delta * dirs[d_idx].z
      }
      let (new_b, new_aniso) = if flags.refine_aniso_u {
        let basis = adp_bases[s_idx]
        let a_off = adp_offsets[s_idx]
        let beta = FixedArray::make(6, 0.0)
        for k = 0; k < basis.length(); k = k + 1 {
          let ck = p[a_off + k]
          for m = 0; m < 6; m = m + 1 {
            beta[m] += ck * basis[k][m]
          }
        }
        let u_new = @crystal.AnisoU::from_beta(beta, new_lat)
        (u_new.b_eq(new_lat), Some(u_new))
      } else {
        (p[idx_biso + s_idx], base.aniso_u)
      }
      let new_occs : Array[@crystal.SiteOccupancy] = []
      let n_occ = base.occupancies.length()
      if n_occ == 1 {
        let o = base.occupancies[0]
        let occ_val = p[idx_occ + s_idx].max(0.0)
        let occ_item = @crystal.SiteOccupancy::new(o.species, occupancy=occ_val) catch {
          _ =>
            raise RefinementFailed("invalid site occupancy during refinement")
        }
        new_occs.push(occ_item)
      } else if n_occ >= 2 {
        // Mixed-species site: refine species-0 occupancy within [0, total_occ] while
        // preserving total site occupancy and the relative proportions of species 1..m-1.
        let tot = site_total_occs[s_idx]
        let occ0 = p[idx_occ + s_idx].max(0.0).min(tot)
        let rem_new = (tot - occ0).max(0.0)
        let rem_init = tot - base.occupancies[0].occupancy
        let inv_rest = 1.0 / (n_occ - 1).to_double()
        for o_idx = 0; o_idx < n_occ; o_idx = o_idx + 1 {
          let o = base.occupancies[o_idx]
          let occ_val = if o_idx == 0 {
            occ0
          } else if rem_init > 1.0e-12 {
            rem_new * (o.occupancy / rem_init)
          } else {
            rem_new * inv_rest
          }
          let occ_item = @crystal.SiteOccupancy::new(
            o.species,
            occupancy=occ_val.max(0.0),
          ) catch {
            _ =>
              raise RefinementFailed("invalid site occupancy during refinement")
          }
          new_occs.push(occ_item)
        }
      }
      let new_site = @crystal.Site::mixed(
        base.label,
        new_occs,
        @crystal.Vec3::new(fx, fy, fz),
        b_iso=new_b,
        aniso_u=new_aniso,
      ) catch {
        _ => raise RefinementFailed("invalid site during refinement")
      }
      new_sites.push(new_site)
    }
    let st = @crystal.CrystalStructure::new(
      initial_structure.name,
      new_lat,
      initial_structure.space_group,
      new_sites,
    )
    (st, prof, bg, sc, zs)
  }

  let mut y_obs_scale = 1.0
  for v in y_obs {
    if v.abs() > y_obs_scale {
      y_obs_scale = v.abs()
    }
  }
  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let p_proj = p.copy()
    let mut pen_dist = project_lattice_params(lat_mode, p_proj, idx_lat)
    for s_idx = 0; s_idx < n_sites; s_idx = s_idx + 1 {
      let oi = idx_occ + s_idx
      let v = p_proj[oi]
      if v < 0.0 {
        pen_dist += -v
        p_proj[oi] = 0.0
      } else if initial_structure.asymmetric_sites[s_idx].occupancies.length() >=
        2 {
        let tot = site_total_occs[s_idx]
        if v > tot {
          pen_dist += v - tot
          p_proj[oi] = tot
        }
      }
    }
    try {
      let (st, prof, bg, sc, zs) = unpack(p_proj)
      let pat = synthesize_from_indices(
        st, indices, two_theta, rad_components, config, prof, bg, sc, zs,
      )
      if pen_dist > 0.0 {
        // Smooth linear barrier proportional to projection distance avoids 1e12 Jacobian poisoning
        let barrier = y_obs_scale * 10.0 * pen_dist
        Array::makei(n, fn(i) {
          let r = pat.intensity[i] - y_obs[i]
          if r >= 0.0 {
            r + barrier
          } else {
            r - barrier
          }
        })
      } else {
        Array::makei(n, fn(i) { pat.intensity[i] - y_obs[i] })
      }
    } catch {
      _ => Array::makei(n, fn(i) { y_obs[i].abs().max(1.0) * 10.0 })
    }
  }

  let base_opts = @curvefit.default_options()
  let cf_opts : @curvefit.Options = {
    ..base_opts,
    max_iterations: options.max_iterations,
    max_evaluations: options.max_evaluations,
    gradient_tolerance: options.gradient_tolerance,
    step_tolerance: options.step_tolerance,
    cost_tolerance: options.cost_tolerance,
    difference_step: options.difference_step,
  }
  let fit = match solve_free_parameters(params, residual_fn, weights, cf_opts) {
    Ok(r) => r
    Err(e) => {
      let msg = match e {
        @curvefit.InvalidParameter(m) => "invalid parameter: \{m}"
        @curvefit.InvalidOptions(m) => "invalid options: \{m}"
        @curvefit.InvalidData(m) => "invalid data: \{m}"
        @curvefit.InvalidResidual(m) => "invalid residual: \{m}"
        @curvefit.InvalidJacobian(m) => "invalid jacobian: \{m}"
      }
      raise RefinementFailed("curvefit solver error: \{msg}")
    }
  }

  let (final_st, final_prof, final_bg, final_scale, final_zero) = unpack(
    fit.values,
  )
  let final_pat = synthesize_from_indices(
    final_st, indices, two_theta, rad_components, config, final_prof, final_bg, final_scale,
    final_zero,
  )
  let res = Array::makei(n, fn(i) { y_obs[i] - final_pat.intensity[i] })
  let mut free_count = 0
  for par in params {
    if !par.fixed {
      free_count += 1
    }
  }
  let metrics = compute_rietveld_metrics(
    y_obs,
    final_pat.intensity,
    weights,
    free_count,
  )
  let parameter_esds = match fit.standard_errors {
    Some(se) => Some(se)
    None =>
      if free_count > 0 {
        compute_reduced_esds(
          params,
          fit.values,
          residual_fn,
          weights,
          options.difference_step,
        )
      } else {
        None
      }
  }
  {
    structure: final_st,
    profile: final_prof,
    background: final_bg,
    scale: final_scale,
    zero_shift: final_zero,
    pattern: final_pat,
    residuals: res,
    metrics,
    parameter_names: fit.names,
    parameter_values: fit.values,
    parameter_esds,
    iterations: fit.iterations,
    converged: fit.termination.converged(),
  }
}
