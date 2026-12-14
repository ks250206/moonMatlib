///|
/// Le Bail (1988) structureless whole-pattern decomposition engine:
/// iteratively extracts Bragg reflection intensities directly from the powder pattern
/// (requiring only unit-cell parameters and space-group extinctions, no atomic coordinates),
/// interleaved with space-group-constrained lattice, zero-shift, profile, and background refinement.

///|
/// Reflection extracted by Le Bail whole-pattern decomposition.
#derive(Debug)
pub struct LeBailReflection {
  h : Int32
  k : Int32
  l : Int32
  d_spacing : Double
  two_theta : Double
  multiplicity : Int32
  lp_factor : Double
  /// Extracted integrated reflection intensity `I_hkl = m * LP * |F_hkl|^2`.
  extracted_intensity : Double
  /// Extracted structure factor squared `|F_hkl|^2 = I_hkl / (m * LP)`.
  extracted_f_sq : Double
}

///|
/// Result of Le Bail whole-pattern fitting.
#derive(Debug)
pub struct LeBailResult {
  converged : Bool
  lattice : @crystal.Lattice
  space_group : @crystal.SpaceGroup
  zero_shift : Double
  profile : ProfileParams
  background : BackgroundParams
  two_theta : Array[Double]
  y_obs : Array[Double]
  y_calc : Array[Double]
  y_bg : Array[Double]
  y_diff : Array[Double]
  reflections : Array[LeBailReflection]
  metrics : RietveldMetrics
  parameter_names : Array[String]
  parameter_values : Array[Double]
  parameter_esds : Array[Double]?
}

///|
fn eval_bg_grid(
  bg : BackgroundParams,
  two_theta : Array[Double],
) -> Array[Double] {
  let n = two_theta.length()
  if n == 0 {
    return []
  }
  let lo = {
    let mut m = two_theta[0]
    for x in two_theta {
      if x < m {
        m = x
      }
    }
    m
  }
  let hi = {
    let mut m = two_theta[0]
    for x in two_theta {
      if x > m {
        m = x
      }
    }
    m
  }
  Array::makei(n, fn(i) { bg.eval(two_theta[i], lo, hi) })
}

///|
fn push_lebail_lattice_params(
  params : Array[@fit.Parameter],
  mode : LatticeParamMode,
  lat : @crystal.Lattice,
  refine_lattice : Bool,
) -> Unit {
  let add_len = fn(name : String, val : Double) {
    params.push(
      xrd_param(
        name,
        val,
        lower=val * 0.75,
        upper=val * 1.25,
        fixed=!refine_lattice,
        scale=0.1,
      ),
    )
  }
  let add_ang = fn(name : String, val : Double) {
    params.push(
      xrd_param(
        name,
        val,
        lower=30.0,
        upper=150.0,
        fixed=!refine_lattice,
        scale=1.0,
      ),
    )
  }
  match mode {
    CubicA => add_len("lattice_a", lat.a)
    TetragonalAC | HexagonalAC => {
      add_len("lattice_a", lat.a)
      add_len("lattice_c", lat.c)
    }
    RhombohedralAAlpha => {
      add_len("lattice_a", lat.a)
      add_ang("lattice_alpha", lat.alpha)
    }
    OrthorhombicABC => {
      add_len("lattice_a", lat.a)
      add_len("lattice_b", lat.b)
      add_len("lattice_c", lat.c)
    }
    MonoclinicBeta => {
      add_len("lattice_a", lat.a)
      add_len("lattice_b", lat.b)
      add_len("lattice_c", lat.c)
      add_ang("lattice_beta", lat.beta)
    }
    MonoclinicGamma => {
      add_len("lattice_a", lat.a)
      add_len("lattice_b", lat.b)
      add_len("lattice_c", lat.c)
      add_ang("lattice_gamma", lat.gamma)
    }
    MonoclinicAlpha => {
      add_len("lattice_a", lat.a)
      add_len("lattice_b", lat.b)
      add_len("lattice_c", lat.c)
      add_ang("lattice_alpha", lat.alpha)
    }
    TriclinicAll => {
      add_len("lattice_a", lat.a)
      add_len("lattice_b", lat.b)
      add_len("lattice_c", lat.c)
      add_ang("lattice_alpha", lat.alpha)
      add_ang("lattice_beta", lat.beta)
      add_ang("lattice_gamma", lat.gamma)
    }
  }
}

///|
/// Evaluates unit-area peak basis vectors `P_k(2theta_i)` for each active reflection `k`,
/// combining wavelength doublet components (`Ka1` + `Ka2`).
fn build_lebail_basis(
  lattice : @crystal.Lattice,
  indices : Array[ReflectionIndex],
  two_theta : Array[Double],
  rad_components : Array[(Double, Double)],
  config : DiffractionConfig,
  profile : ProfileParams,
  zero_shift : Double,
) -> (Array[(Int32, Double, Double, Double)], Array[Array[Double]]) {
  let n_pts = two_theta.length()
  let active_meta : Array[(Int32, Double, Double, Double)] = []
  let basis : Array[Array[Double]] = []
  let primary_wl = rad_components[0].0
  for idx_pos = 0; idx_pos < indices.length(); idx_pos = idx_pos + 1 {
    let idx = indices[idx_pos]
    let g2 = lattice.reciprocal_length_sq(idx.h, idx.k, idx.l)
    if g2 <= 0.0 {
      continue
    }
    let d = 1.0 / g2.sqrt()
    let sin_t0 = primary_wl / (2.0 * d)
    if sin_t0 >= 1.0 || sin_t0 <= 0.0 {
      continue
    }
    let tt0 = 2.0 * @math.asin(sin_t0) * RAD_TO_DEG
    if tt0 < config.two_theta_min - 1.0 || tt0 > config.two_theta_max + 1.0 {
      continue
    }
    let col : Array[Double] = Array::make(n_pts, 0.0)
    let mut has_signal = false
    for comp in rad_components {
      let (wl, w_rel) = comp
      let st = wl / (2.0 * d)
      if st >= 1.0 || st <= 0.0 {
        continue
      }
      let tt_peak = 2.0 * @math.asin(st) * RAD_TO_DEG + zero_shift
      let (fwhm, _) = profile.fwhm_and_eta(tt_peak)
      let cutoff = profile.cutoff_fwhm * fwhm
      for i = 0; i < n_pts; i = i + 1 {
        let dx = two_theta[i] - tt_peak
        if dx.abs() <= cutoff {
          let v = w_rel * profile.eval_at(two_theta[i], tt_peak)
          if v > 0.0 {
            col[i] += v
            has_signal = true
          }
        }
      }
    }
    if has_signal {
      let lp = lorentz_polarization(
        tt0,
        monochromator_2theta=config.monochromator_2theta,
      )
      active_meta.push((idx_pos, d, tt0, lp))
      basis.push(col)
    }
  }
  (active_meta, basis)
}

///|
/// Runs `n_iters` multiplicative Le Bail (1988) intensity-extraction updates at fixed geometry.
fn lebail_extract_intensities(
  basis : Array[Array[Double]],
  y_obs : Array[Double],
  y_bg : Array[Double],
  init_intensities : Array[Double],
  n_iters : Int32,
) -> Array[Double] {
  let m = basis.length()
  let n = y_obs.length()
  let intens : Array[Double] = Array::makei(m, fn(k) {
    if k < init_intensities.length() && init_intensities[k] > 1.0e-8 {
      init_intensities[k]
    } else {
      100.0
    }
  })
  // Keep signed net intensity (y_obs - y_bg) so zero-mean noise does not cause
  // upward bias on weak/absent peaks; clamp only the final extracted I_k >= 0.
  let y_net : Array[Double] = Array::makei(n, fn(i) { y_obs[i] - y_bg[i] })
  let col_sums : Array[Double] = Array::makei(m, fn(k) {
    let mut s = 0.0
    for i = 0; i < n; i = i + 1 {
      s += basis[k][i]
    }
    s
  })
  for _it = 0; _it < n_iters; _it = _it + 1 {
    let y_calc_net : Array[Double] = Array::make(n, 0.0)
    for k = 0; k < m; k = k + 1 {
      let ik = intens[k]
      if ik <= 0.0 {
        continue
      }
      let bk = basis[k]
      for i = 0; i < n; i = i + 1 {
        y_calc_net[i] += ik * bk[i]
      }
    }
    for k = 0; k < m; k = k + 1 {
      let denom_sum = col_sums[k]
      if denom_sum <= 1.0e-15 || intens[k] <= 0.0 {
        intens[k] = 0.0
        continue
      }
      let bk = basis[k]
      let mut num = 0.0
      for i = 0; i < n; i = i + 1 {
        let pki = bk[i]
        if pki > 0.0 && y_calc_net[i] > 1.0e-12 {
          num += y_net[i] * pki / y_calc_net[i]
        }
      }
      let next_i = intens[k] * num / denom_sum
      intens[k] = if next_i > 0.0 { next_i } else { 0.0 }
    }
  }
  intens
}

///|
/// Performs structureless Le Bail whole-pattern fitting for `initial_lattice` and `space_group`
/// against observed powder pattern `(two_theta, y_obs)`.
pub fn refine_lebail(
  initial_lattice : @crystal.Lattice,
  space_group : @crystal.SpaceGroup,
  two_theta : Array[Double],
  y_obs : Array[Double],
  config : DiffractionConfig,
  initial_profile : ProfileParams,
  initial_bg : BackgroundParams,
  initial_zero_shift~ : Double = 0.0,
  refine_lattice~ : Bool = true,
  refine_zero_shift~ : Bool = true,
  refine_background~ : Bool = true,
  refine_profile_u~ : Bool = false,
  refine_profile_v~ : Bool = false,
  refine_profile_w~ : Bool = true,
  refine_profile_eta~ : Bool = true,
  refine_profile_asymmetry~ : Bool = false,
  outer_cycles~ : Int32 = 6,
  lebail_iters~ : Int32 = 15,
  options~ : RietveldOptions = RietveldOptions::default(),
) -> LeBailResult raise XrdError {
  let n = two_theta.length()
  if n == 0 || y_obs.length() != n {
    raise InvalidRange("two_theta and y_obs must have equal non-zero length")
  }
  let rad_components = config.radiation.components()
  let mut min_wl = rad_components[0].0
  for c in rad_components {
    if c.0 < min_wl {
      min_wl = c.0
    }
  }
  let sin_max = @math.sin(0.5 * (config.two_theta_max + 2.0) * DEG_TO_RAD)
  let d_min = if sin_max > 0.0 && sin_max < 1.0 {
    min_wl / (2.0 * sin_max) * 0.94
  } else {
    min_wl * 0.51
  }
  let indices = generate_reflection_indices(initial_lattice, space_group, d_min)
  let weights : Array[Double] = match options.weights {
    Some(w) => {
      if w.length() != n {
        raise RefinementFailed("weights length must match two_theta length")
      }
      for wi in w {
        if wi < 0.0 || wi.is_nan() || wi.is_inf() {
          raise RefinementFailed("weights must be finite and non-negative")
        }
      }
      w
    }
    None =>
      Array::makei(n, fn(i) {
        let yi = if y_obs[i] > 1.0 { y_obs[i] } else { 1.0 }
        1.0 / yi
      })
  }
  let mut cur_lat = initial_lattice
  let mut cur_zero = initial_zero_shift
  let mut cur_prof = initial_profile
  let mut cur_bg = initial_bg
  let mut cur_intens : Array[Double] = []
  let mut last_names : Array[String] = []
  let mut last_values : Array[Double] = []
  let mut last_esds : Array[Double]? = None
  let mut last_free = 0
  let mut converged = false
  let lat_mode = detect_lattice_mode(initial_lattice, space_group)

  for _cycle = 0; _cycle < outer_cycles; _cycle = _cycle + 1 {
    let y_bg_cur = eval_bg_grid(cur_bg, two_theta)
    let (active_meta, basis) = build_lebail_basis(
      cur_lat, indices, two_theta, rad_components, config, cur_prof, cur_zero,
    )
    if active_meta.is_empty() {
      raise RefinementFailed("no active Bragg reflections in 2theta range")
    }
    let init_i : Array[Double] = if cur_intens.length() == active_meta.length() {
      cur_intens
    } else {
      Array::make(active_meta.length(), 100.0)
    }
    cur_intens = lebail_extract_intensities(
      basis, y_obs, y_bg_cur, init_i, lebail_iters,
    )

    let active_indices : Array[ReflectionIndex] = []
    for meta in active_meta {
      active_indices.push(indices[meta.0])
    }
    let fixed_intens = cur_intens
    let params : Array[@fit.Parameter] = []
    let idx_zero = params.length()
    params.push(
      xrd_param(
        "zero_shift",
        cur_zero,
        lower=-2.0,
        upper=2.0,
        fixed=!refine_zero_shift,
        scale=0.05,
      ),
    )
    let idx_bg = params.length()
    let bg_init = if cur_bg.coeffs.is_empty() { [0.0] } else { cur_bg.coeffs }
    let n_bg = bg_init.length()
    for k = 0; k < n_bg; k = k + 1 {
      params.push(
        xrd_param(
          "bg_\{k}",
          bg_init[k],
          fixed=!refine_background,
          scale=10.0,
        ),
      )
    }
    let idx_lat = params.length()
    push_lebail_lattice_params(params, lat_mode, cur_lat, refine_lattice)
    let idx_prof = params.length()
    params.push(
      xrd_param(
        "profile_u",
        cur_prof.u,
        lower=-0.5,
        upper=5.0,
        fixed=!refine_profile_u,
        scale=0.05,
      ),
    )
    params.push(
      xrd_param(
        "profile_v",
        cur_prof.v,
        lower=-1.0,
        upper=2.0,
        fixed=!refine_profile_v,
        scale=0.05,
      ),
    )
    params.push(
      xrd_param(
        "profile_w",
        cur_prof.w,
        lower=0.0,
        upper=2.0,
        fixed=!refine_profile_w,
        scale=0.02,
      ),
    )
    // eta0/eta1 are the pseudo-Voigt mixing terms, or TCH Lorentzian X/Y (deg).
    let (eta0_lo, eta0_hi, eta1_lo, eta1_hi) = match cur_prof.model {
      PseudoVoigt => (0.0, 1.0, -0.05, 0.05)
      ThompsonCoxHastings => (0.0, 5.0, 0.0, 5.0)
    }
    params.push(
      xrd_param(
        "profile_eta0",
        cur_prof.eta0,
        lower=eta0_lo,
        upper=eta0_hi,
        fixed=!refine_profile_eta,
        scale=0.1,
      ),
    )
    params.push(
      xrd_param(
        "profile_eta1",
        cur_prof.eta1,
        lower=eta1_lo,
        upper=eta1_hi,
        fixed=true,
        scale=0.005,
      ),
    )
    params.push(
      xrd_param(
        "profile_asymmetry",
        cur_prof.asymmetry,
        lower=-0.5,
        upper=0.5,
        fixed=!refine_profile_asymmetry,
        scale=0.02,
      ),
    )

    let unpack = fn(
      p : Array[Double],
    ) -> (@crystal.Lattice, ProfileParams, BackgroundParams, Double) raise XrdError {
      let zs = p[idx_zero]
      let bg_cs = Array::makei(n_bg, fn(k) { p[idx_bg + k] })
      let bg = BackgroundParams::chebyshev(bg_cs)
      let lat = reconstruct_lattice(lat_mode, p, idx_lat) catch {
        _ => raise RefinementFailed("invalid lattice during Le Bail refinement")
      }
      let prof : ProfileParams = {
        model: cur_prof.model,
        u: p[idx_prof],
        v: p[idx_prof + 1],
        w: p[idx_prof + 2],
        eta0: p[idx_prof + 3],
        eta1: p[idx_prof + 4],
        asymmetry: p[idx_prof + 5],
        cutoff_fwhm: cur_prof.cutoff_fwhm,
      }
      (lat, prof, bg, zs)
    }

    let residual_fn = fn(p : Array[Double]) -> Array[Double] {
      try {
        let (lat, prof, bg, zs) = unpack(p)
        let y_b = eval_bg_grid(bg, two_theta)
        let y_tot = Array::makei(n, fn(i) { y_b[i] })
        for k = 0; k < active_indices.length(); k = k + 1 {
          let idx = active_indices[k]
          let ik = fixed_intens[k]
          if ik <= 1.0e-12 {
            continue
          }
          let g2 = lat.reciprocal_length_sq(idx.h, idx.k, idx.l)
          if g2 <= 0.0 {
            continue
          }
          let d = 1.0 / g2.sqrt()
          for comp in rad_components {
            let (wl, w_rel) = comp
            let st = wl / (2.0 * d)
            if st >= 1.0 || st <= 0.0 {
              continue
            }
            let tt_pk = 2.0 * @math.asin(st) * RAD_TO_DEG + zs
            let (fwhm, _) = prof.fwhm_and_eta(tt_pk)
            let cutoff = prof.cutoff_fwhm * fwhm
            for i = 0; i < n; i = i + 1 {
              let dx = two_theta[i] - tt_pk
              if dx.abs() <= cutoff {
                y_tot[i] += ik * w_rel * prof.eval_at(two_theta[i], tt_pk)
              }
            }
          }
        }
        Array::makei(n, fn(i) { y_tot[i] - y_obs[i] })
      } catch {
        _ => Array::make(n, 1.0e12)
      }
    }

    let cf_opts : XrdFitOptions = {
      max_iterations: 20,
      max_evaluations: options.max_evaluations,
      gradient_tolerance: options.gradient_tolerance,
      step_tolerance: options.step_tolerance,
      cost_tolerance: options.cost_tolerance,
    }
    let fit = solve_free_parameters(params, residual_fn, weights, cf_opts) catch {
      _ => raise RefinementFailed("Le Bail fit solver failed")
    }
    let (next_lat, next_prof, next_bg, next_zero) = unpack(fit.values)
    cur_lat = next_lat
    cur_prof = next_prof
    cur_bg = next_bg
    cur_zero = next_zero
    converged = fit.converged
    last_names = Array::makei(params.length(), fn(i) { params[i].name })
    last_values = fit.values
    last_esds = if fit.converged {
      match fit.covariance {
        Some(_) => Some(fit.std_errors)
        None => None
      }
    } else {
      None
    }
    last_free = 0
    for par in params {
      if par.vary {
        last_free += 1
      }
    }
  }

  let y_bg_final = eval_bg_grid(cur_bg, two_theta)
  let (final_meta, final_basis) = build_lebail_basis(
    cur_lat, indices, two_theta, rad_components, config, cur_prof, cur_zero,
  )
  let init_final : Array[Double] = if cur_intens.length() == final_meta.length() {
    cur_intens
  } else {
    Array::make(final_meta.length(), 100.0)
  }
  let final_intens = lebail_extract_intensities(
    final_basis,
    y_obs,
    y_bg_final,
    init_final,
    lebail_iters * 2,
  )
  let y_calc = Array::makei(n, fn(i) { y_bg_final[i] })
  let refs : Array[LeBailReflection] = []
  for k = 0; k < final_meta.length(); k = k + 1 {
    let (idx_pos, d, tt0, lp) = final_meta[k]
    let idx = indices[idx_pos]
    let ik = final_intens[k]
    let bk = final_basis[k]
    for i = 0; i < n; i = i + 1 {
      y_calc[i] += ik * bk[i]
    }
    let denom = idx.multiplicity.to_double() * lp
    let f_sq = if denom > 1.0e-12 { ik / denom } else { 0.0 }
    refs.push({
      h: idx.h,
      k: idx.k,
      l: idx.l,
      d_spacing: d,
      two_theta: tt0,
      multiplicity: idx.multiplicity,
      lp_factor: lp,
      extracted_intensity: ik,
      extracted_f_sq: f_sq,
    })
  }
  let y_diff = Array::makei(n, fn(i) { y_obs[i] - y_calc[i] })
  let metrics = compute_rietveld_metrics(y_obs, y_calc, weights, last_free)
  {
    converged,
    lattice: cur_lat,
    space_group,
    zero_shift: cur_zero,
    profile: cur_prof,
    background: cur_bg,
    two_theta,
    y_obs,
    y_calc,
    y_bg: y_bg_final,
    y_diff,
    reflections: refs,
    metrics,
    parameter_names: last_names,
    parameter_values: last_values,
    parameter_esds: last_esds,
  }
}
