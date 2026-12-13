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
    @crystal.Monoclinic =>
      if (lat.alpha - 90.0).abs() < 1.0e-2 && (lat.gamma - 90.0).abs() < 1.0e-2 {
        MonoclinicBeta
      } else if (lat.alpha - 90.0).abs() < 1.0e-2 &&
        (lat.beta - 90.0).abs() < 1.0e-2 {
        MonoclinicGamma
      } else {
        MonoclinicAlpha
      }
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
  let tt_max = two_theta[n - 1]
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
      lower=1.0e-5,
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
  let (eta1_lo, eta1_hi) = match initial_profile.model {
    PseudoVoigt => (-0.05, 0.05)
    ThompsonCoxHastings => (0.0, 5.0)
  }
  params.push(
    @curvefit.parameter(
      "profile_eta1",
      initial_profile.eta1,
      lower=eta1_lo,
      upper=eta1_hi,
      fixed=!(flags.refine_profile_eta &&
        initial_profile.model == ThompsonCoxHastings),
      scale=0.05,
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
        fixed=!flags.refine_b_iso || flags.refine_aniso_u,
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
  for s_idx = 0; s_idx < n_sites; s_idx = s_idx + 1 {
    let site = initial_structure.asymmetric_sites[s_idx]
    let occ0 = if site.occupancies.is_empty() {
      1.0
    } else {
      site.occupancies[0].occupancy
    }
    params.push(
      @curvefit.parameter(
        "site_\{site.label}_occ",
        occ0,
        lower=0.0,
        upper=2.0,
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
      for o_idx = 0; o_idx < base.occupancies.length(); o_idx = o_idx + 1 {
        let o = base.occupancies[o_idx]
        let occ_val = if o_idx == 0 { p[idx_occ + s_idx] } else { o.occupancy }
        let occ_item = @crystal.SiteOccupancy::new(o.species, occupancy=occ_val) catch {
          _ =>
            raise RefinementFailed("invalid site occupancy during refinement")
        }
        new_occs.push(occ_item)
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

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    try {
      let (st, prof, bg, sc, zs) = unpack(p)
      let pat = synthesize_from_indices(
        st, indices, two_theta, rad_components, config, prof, bg, sc, zs,
      )
      Array::makei(n, fn(i) { pat.intensity[i] - y_obs[i] })
    } catch {
      _ => Array::make(n, 1.0e12)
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
  let fit = match
    @curvefit.solve(params, residual_fn, weights~, options=cf_opts) {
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
    parameter_esds: fit.standard_errors,
    iterations: fit.iterations,
    converged: fit.termination.converged(),
  }
}
