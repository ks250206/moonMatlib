///|
/// Multi-phase Rietveld refinement and Hill-Howard (1987) quantitative phase analysis (wt.% / vol.%).
/// Reference: R. J. Hill & C. J. Howard, J. Appl. Cryst. 20 (1987), 467-474:
///   W_p = [S_p * (Z*M)_p * V_p] / sum_k [S_k * (Z*M)_k * V_k]
///   f_{V,p} = [S_p * V_p^2] / sum_k [S_k * V_k^2]

///|
/// Per-phase specification for multi-phase XRD simulation and Rietveld refinement.
#derive(Debug)
pub struct PhaseSpec {
  name : String
  structure : @crystal.CrystalStructure
  profile : ProfileParams
  initial_scale : Double
  refine_scale : Bool
  refine_lattice : Bool
  refine_profile_w : Bool
  refine_profile_eta : Bool
  refine_positions : Bool
  refine_b_iso : Bool
}

///|
pub fn PhaseSpec::new(
  name : String,
  structure : @crystal.CrystalStructure,
  profile : ProfileParams,
  initial_scale~ : Double = 1.0,
  refine_scale~ : Bool = true,
  refine_lattice~ : Bool = true,
  refine_profile_w~ : Bool = false,
  refine_profile_eta~ : Bool = false,
  refine_positions~ : Bool = false,
  refine_b_iso~ : Bool = false,
) -> PhaseSpec {
  {
    name,
    structure,
    profile,
    initial_scale,
    refine_scale,
    refine_lattice,
    refine_profile_w,
    refine_profile_eta,
    refine_positions,
    refine_b_iso,
  }
}

///|
/// Computes physically consistent Rietveld scale factors `S_p` corresponding to target
/// weight fractions `weight_fractions` (normalized internally) multiplied by an overall intensity factor.
pub fn scales_from_weight_fractions(
  structures : Array[@crystal.CrystalStructure],
  weight_fractions : Array[Double],
  total_intensity_scale~ : Double = 1.0,
) -> Array[Double] raise XrdError {
  let np = structures.length()
  if np == 0 || np != weight_fractions.length() {
    raise InvalidRange(
      "structures and weight_fractions must have equal non-zero length",
    )
  }
  let mut w_sum = 0.0
  for w in weight_fractions {
    if w < 0.0 {
      raise InvalidRange("weight fractions must be non-negative")
    }
    w_sum += w
  }
  if w_sum <= 0.0 {
    raise InvalidRange("sum of weight fractions must be positive")
  }
  // Since W_p proportional to S_p * M_cell_p * V_p, S_p = total_scale * (W_p / (M_cell_p * V_p))
  let raw = Array::makei(np, fn(i) {
    let zm = structures[i].unit_cell_molar_mass()
    let v = structures[i].lattice.volume
    weight_fractions[i] / w_sum / (zm * v)
  })
  // Normalize so the sum of raw scales equals total_intensity_scale (convenient magnitude)
  let mut s_sum = 0.0
  for r in raw {
    s_sum += r
  }
  Array::makei(np, fn(i) { total_intensity_scale * raw[i] / s_sum })
}

///|
/// Refined outcome for a single phase within a multi-phase Rietveld fit.
#derive(Debug)
pub struct RefinedPhase {
  name : String
  structure : @crystal.CrystalStructure
  profile : ProfileParams
  scale : Double
  /// Hill-Howard quantitative weight fraction (wt.%, sums to 100 across all phases).
  weight_percent : Double
  /// Quantitative volume fraction (vol.%, sums to 100 across all phases).
  volume_percent : Double
  /// Pure Bragg contribution of this phase (without background) on the observed 2theta grid.
  bragg_intensity : Array[Double]
  reflections : Array[Reflection]
}

///|
/// Result of multi-phase Rietveld refinement.
#derive(Debug)
pub struct MultiPhaseRietveldResult {
  phases : Array[RefinedPhase]
  background : BackgroundParams
  zero_shift : Double
  two_theta : Array[Double]
  y_calc : Array[Double]
  y_background : Array[Double]
  residuals : Array[Double]
  metrics : RietveldMetrics
  parameter_names : Array[String]
  parameter_values : Array[Double]
  parameter_esds : Array[Double]?
  iterations : Int32
  converged : Bool
}

///|
/// Computes Hill-Howard (1987) weight percent and volume percent for refined phases.
pub fn hill_howard_quantification(
  structures : Array[@crystal.CrystalStructure],
  scales : Array[Double],
) -> (Array[Double], Array[Double]) {
  let np = structures.length()
  let zms = Array::makei(np, fn(i) { structures[i].unit_cell_molar_mass() })
  let vols = Array::makei(np, fn(i) { structures[i].lattice.volume })
  let mut w_den = 0.0
  let mut v_den = 0.0
  for i = 0; i < np; i = i + 1 {
    let s = if scales[i] > 0.0 { scales[i] } else { 0.0 }
    w_den += s * zms[i] * vols[i]
    v_den += s * vols[i] * vols[i]
  }
  let wt = Array::makei(np, fn(i) {
    let s = if scales[i] > 0.0 { scales[i] } else { 0.0 }
    if w_den > 0.0 {
      100.0 * s * zms[i] * vols[i] / w_den
    } else {
      0.0
    }
  })
  let vol = Array::makei(np, fn(i) {
    let s = if scales[i] > 0.0 { scales[i] } else { 0.0 }
    if v_den > 0.0 {
      100.0 * s * vols[i] * vols[i] / v_den
    } else {
      0.0
    }
  })
  (wt, vol)
}

///|
/// Simulates a multi-phase powder XRD pattern over `two_theta`.
pub fn simulate_multiphase(
  phases : Array[PhaseSpec],
  two_theta : Array[Double],
  config : DiffractionConfig,
  background~ : BackgroundParams = BackgroundParams::constant(0.0),
  zero_shift~ : Double = 0.0,
) -> (Array[Double], Array[Array[Double]]) raise XrdError {
  if phases.is_empty() || two_theta.is_empty() {
    raise InvalidRange("phases and two_theta must be non-empty")
  }
  let n = two_theta.length()
  let mut tt_min = two_theta[0]
  let mut tt_max = two_theta[0]
  for x in two_theta {
    if x < tt_min {
      tt_min = x
    }
    if x > tt_max {
      tt_max = x
    }
  }
  let total = Array::makei(n, fn(i) {
    background.eval(two_theta[i], tt_min, tt_max)
  })
  let per_phase : Array[Array[Double]] = []
  let zero_bg = BackgroundParams::constant(0.0)
  for ph in phases {
    let pat = simulate_pattern(
      ph.structure,
      two_theta,
      config,
      ph.profile,
      background=zero_bg,
      scale=ph.initial_scale,
      zero_shift~,
    )
    per_phase.push(pat.intensity)
    for i = 0; i < n; i = i + 1 {
      total[i] += pat.intensity[i]
    }
  }
  (total, per_phase)
}

///|
/// Runs simultaneous multi-phase space-group-constrained Rietveld refinement
/// and computes Hill-Howard quantitative phase fractions (wt.% and vol.%).
pub fn refine_multiphase_rietveld(
  phases : Array[PhaseSpec],
  two_theta : Array[Double],
  y_obs : Array[Double],
  config : DiffractionConfig,
  initial_background : BackgroundParams,
  initial_zero_shift~ : Double = 0.0,
  refine_zero_shift~ : Bool = true,
  refine_background~ : Bool = true,
  options~ : RietveldOptions = RietveldOptions::default(),
) -> MultiPhaseRietveldResult raise XrdError {
  let np = phases.length()
  let n = two_theta.length()
  if np == 0 || n == 0 || n != y_obs.length() {
    raise InvalidRange(
      "phases, two_theta, and y_obs must be valid non-empty arrays",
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
  let mut tt_min = two_theta[0]
  let mut tt_max = two_theta[0]
  for x in two_theta {
    if x < tt_min {
      tt_min = x
    }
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

  // Precompute reflection indices and site Wyckoff constraints per phase
  let phase_indices : Array[Array[ReflectionIndex]] = []
  let phase_lat_modes : Array[LatticeParamMode] = []
  let phase_site_dirs : Array[Array[Array[@crystal.Vec3]]] = []
  for ph in phases {
    phase_indices.push(
      generate_reflection_indices(
        ph.structure.lattice,
        ph.structure.space_group,
        d_min_padded,
      ),
    )
    phase_lat_modes.push(
      detect_lattice_mode(ph.structure.lattice, ph.structure.space_group),
    )
    let sdirs : Array[Array[@crystal.Vec3]] = []
    for s in ph.structure.asymmetric_sites {
      let c = ph.structure.space_group.site_position_constraint(s.frac) catch {
        _ =>
          raise RefinementFailed(
            "Wyckoff constraint failed for phase '\{ph.name}'",
          )
      }
      sdirs.push(c.free_directions)
    }
    phase_site_dirs.push(sdirs)
  }

  // Build global parameter vector
  let params : Array[@curvefit.Parameter] = []
  let idx_zero = params.length()
  params.push(
    @curvefit.parameter(
      "zero_shift",
      initial_zero_shift,
      lower=-2.0,
      upper=2.0,
      fixed=!refine_zero_shift,
      scale=0.1,
    ),
  )
  let idx_bg = params.length()
  let n_bg = initial_background.coeffs.length()
  for k = 0; k < n_bg; k = k + 1 {
    let c0 = initial_background.coeffs[k]
    params.push(
      @curvefit.parameter(
        "bg_\{k}",
        c0,
        fixed=!refine_background,
        scale=if c0.abs() > 1.0 { c0.abs() } else { 10.0 },
      ),
    )
  }

  // Per-phase parameter offsets
  let ph_scale_off : Array[Int32] = []
  let ph_lat_off : Array[Int32] = []
  let ph_prof_off : Array[Int32] = []
  let ph_dof_offs : Array[Array[Int32]] = []
  let ph_biso_off : Array[Int32] = []
  for p_idx = 0; p_idx < np; p_idx = p_idx + 1 {
    let ph = phases[p_idx]
    let pfx = ph.name
    ph_scale_off.push(params.length())
    params.push(
      @curvefit.parameter(
        "\{pfx}_scale",
        ph.initial_scale,
        lower=1.0e-12,
        fixed=!ph.refine_scale,
        scale=if ph.initial_scale.abs() > 1.0e-12 {
          ph.initial_scale.abs()
        } else {
          1.0
        },
      ),
    )
    ph_lat_off.push(params.length())
    let lat = ph.structure.lattice
    let add_l = fn(nm : String, val : Double) {
      params.push(
        @curvefit.parameter(
          "\{pfx}_\{nm}",
          val,
          lower=0.5 * val,
          upper=1.5 * val,
          fixed=!ph.refine_lattice,
          scale=val,
        ),
      )
    }
    let add_a = fn(nm : String, val : Double) {
      params.push(
        @curvefit.parameter(
          "\{pfx}_\{nm}",
          val,
          lower=30.0,
          upper=150.0,
          fixed=!ph.refine_lattice,
          scale=90.0,
        ),
      )
    }
    match phase_lat_modes[p_idx] {
      CubicA => add_l("a", lat.a)
      TetragonalAC | HexagonalAC => {
        add_l("a", lat.a)
        add_l("c", lat.c)
      }
      RhombohedralAAlpha => {
        add_l("a", lat.a)
        add_a("alpha", lat.alpha)
      }
      OrthorhombicABC => {
        add_l("a", lat.a)
        add_l("b", lat.b)
        add_l("c", lat.c)
      }
      MonoclinicBeta => {
        add_l("a", lat.a)
        add_l("b", lat.b)
        add_l("c", lat.c)
        add_a("beta", lat.beta)
      }
      MonoclinicGamma => {
        add_l("a", lat.a)
        add_l("b", lat.b)
        add_l("c", lat.c)
        add_a("gamma", lat.gamma)
      }
      MonoclinicAlpha => {
        add_l("a", lat.a)
        add_l("b", lat.b)
        add_l("c", lat.c)
        add_a("alpha", lat.alpha)
      }
      TriclinicAll => {
        add_l("a", lat.a)
        add_l("b", lat.b)
        add_l("c", lat.c)
        add_a("alpha", lat.alpha)
        add_a("beta", lat.beta)
        add_a("gamma", lat.gamma)
      }
    }
    ph_prof_off.push(params.length())
    params.push(
      @curvefit.parameter(
        "\{pfx}_w",
        ph.profile.w,
        lower=0.0,
        upper=5.0,
        fixed=!ph.refine_profile_w,
        scale=0.05,
      ),
    )
    let eta_hi = match ph.profile.model {
      PseudoVoigt => 1.0
      ThompsonCoxHastings => 5.0
    }
    params.push(
      @curvefit.parameter(
        "\{pfx}_eta0",
        ph.profile.eta0,
        lower=0.0,
        upper=eta_hi,
        fixed=!ph.refine_profile_eta,
        scale=0.2,
      ),
    )
    let s_offs : Array[Int32] = []
    for s_idx = 0
        s_idx < ph.structure.asymmetric_sites.length()
        s_idx = s_idx + 1 {
      let s = ph.structure.asymmetric_sites[s_idx]
      s_offs.push(params.length())
      let dirs = phase_site_dirs[p_idx][s_idx]
      for d_idx = 0; d_idx < dirs.length(); d_idx = d_idx + 1 {
        params.push(
          @curvefit.parameter(
            "\{pfx}_\{s.label}_dof\{d_idx}",
            0.0,
            lower=-0.25,
            upper=0.25,
            fixed=!ph.refine_positions,
            scale=0.02,
          ),
        )
      }
    }
    ph_dof_offs.push(s_offs)
    ph_biso_off.push(params.length())
    for s_idx = 0
        s_idx < ph.structure.asymmetric_sites.length()
        s_idx = s_idx + 1 {
      let s = ph.structure.asymmetric_sites[s_idx]
      params.push(
        @curvefit.parameter(
          "\{pfx}_\{s.label}_b_iso",
          s.b_iso,
          lower=0.0,
          upper=20.0,
          // B_iso has no effect on sites whose Debye-Waller factor comes from `aniso_u`.
          fixed=!ph.refine_b_iso || s.aniso_u is Some(_),
          scale=1.0,
        ),
      )
    }
  }

  let unpack_all = fn(
    p : Array[Double],
  ) -> (
    Array[@crystal.CrystalStructure],
    Array[ProfileParams],
    Array[Double],
    BackgroundParams,
    Double,
  ) raise XrdError {
    let zs = p[idx_zero]
    let bg = BackgroundParams::chebyshev(
      Array::makei(n_bg, fn(k) { p[idx_bg + k] }),
    )
    let sts : Array[@crystal.CrystalStructure] = []
    let profs : Array[ProfileParams] = []
    let scs : Array[Double] = []
    for p_idx = 0; p_idx < np; p_idx = p_idx + 1 {
      let ph = phases[p_idx]
      scs.push(p[ph_scale_off[p_idx]])
      let new_lat = reconstruct_lattice(
        phase_lat_modes[p_idx],
        p,
        ph_lat_off[p_idx],
      ) catch {
        _ =>
          raise RefinementFailed(
            "invalid lattice during multi-phase refinement",
          )
      }
      let new_prof : ProfileParams = {
        ..ph.profile,
        w: p[ph_prof_off[p_idx]],
        eta0: p[ph_prof_off[p_idx] + 1],
      }
      profs.push(new_prof)
      let new_sites : Array[@crystal.Site] = []
      for s_idx = 0
          s_idx < ph.structure.asymmetric_sites.length()
          s_idx = s_idx + 1 {
        let base = ph.structure.asymmetric_sites[s_idx]
        let mut fx = base.frac.x
        let mut fy = base.frac.y
        let mut fz = base.frac.z
        let dirs = phase_site_dirs[p_idx][s_idx]
        let off = ph_dof_offs[p_idx][s_idx]
        for d_idx = 0; d_idx < dirs.length(); d_idx = d_idx + 1 {
          let delta = p[off + d_idx]
          fx += delta * dirs[d_idx].x
          fy += delta * dirs[d_idx].y
          fz += delta * dirs[d_idx].z
        }
        let new_b = p[ph_biso_off[p_idx] + s_idx]
        let ns = @crystal.Site::mixed(
          base.label,
          base.occupancies,
          @crystal.Vec3::new(fx, fy, fz),
          b_iso=new_b,
          aniso_u=base.aniso_u,
        ) catch {
          _ =>
            raise RefinementFailed("invalid site during multi-phase refinement")
        }
        new_sites.push(ns)
      }
      sts.push(
        @crystal.CrystalStructure::new(
          ph.structure.name,
          new_lat,
          ph.structure.space_group,
          new_sites,
        ),
      )
    }
    (sts, profs, scs, bg, zs)
  }

  let zero_bg = BackgroundParams::constant(0.0)
  let mut y_obs_scale = 1.0
  for v in y_obs {
    if v.abs() > y_obs_scale {
      y_obs_scale = v.abs()
    }
  }
  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let p_proj = p.copy()
    let mut pen_dist = 0.0
    for p_idx = 0; p_idx < np; p_idx = p_idx + 1 {
      pen_dist += project_lattice_params(
        phase_lat_modes[p_idx],
        p_proj,
        ph_lat_off[p_idx],
      )
    }
    try {
      let (sts, profs, scs, bg, zs) = unpack_all(p_proj)
      let y_calc = Array::makei(n, fn(i) {
        bg.eval(two_theta[i], tt_min, tt_max)
      })
      for p_idx = 0; p_idx < np; p_idx = p_idx + 1 {
        let pat = synthesize_from_indices(
          sts[p_idx],
          phase_indices[p_idx],
          two_theta,
          rad_components,
          config,
          profs[p_idx],
          zero_bg,
          scs[p_idx],
          zs,
        )
        for i = 0; i < n; i = i + 1 {
          y_calc[i] += pat.intensity[i]
        }
      }
      if pen_dist > 0.0 {
        let barrier = y_obs_scale * 10.0 * pen_dist
        Array::makei(n, fn(i) {
          let r = y_calc[i] - y_obs[i]
          if r >= 0.0 {
            r + barrier
          } else {
            r - barrier
          }
        })
      } else {
        Array::makei(n, fn(i) { y_calc[i] - y_obs[i] })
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
      raise RefinementFailed("multi-phase curvefit error: \{msg}")
    }
  }

  let (final_sts, final_profs, final_scs, final_bg, final_zs) = unpack_all(
    fit.values,
  )
  let (wts, vols) = hill_howard_quantification(final_sts, final_scs)
  let y_bg = Array::makei(n, fn(i) {
    final_bg.eval(two_theta[i], tt_min, tt_max)
  })
  let y_calc = y_bg.copy()
  let refined_phases : Array[RefinedPhase] = []
  for p_idx = 0; p_idx < np; p_idx = p_idx + 1 {
    let pat = synthesize_from_indices(
      final_sts[p_idx],
      phase_indices[p_idx],
      two_theta,
      rad_components,
      config,
      final_profs[p_idx],
      zero_bg,
      final_scs[p_idx],
      final_zs,
    )
    for i = 0; i < n; i = i + 1 {
      y_calc[i] += pat.intensity[i]
    }
    refined_phases.push({
      name: phases[p_idx].name,
      structure: final_sts[p_idx],
      profile: final_profs[p_idx],
      scale: final_scs[p_idx],
      weight_percent: wts[p_idx],
      volume_percent: vols[p_idx],
      bragg_intensity: pat.intensity,
      reflections: pat.reflections,
    })
  }
  let residuals = Array::makei(n, fn(i) { y_obs[i] - y_calc[i] })
  let mut free_count = 0
  for par in params {
    if !par.fixed {
      free_count += 1
    }
  }
  let metrics = compute_rietveld_metrics(y_obs, y_calc, weights, free_count)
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
    phases: refined_phases,
    background: final_bg,
    zero_shift: final_zs,
    two_theta: two_theta.copy(),
    y_calc,
    y_background: y_bg,
    residuals,
    metrics,
    parameter_names: fit.names,
    parameter_values: fit.values,
    parameter_esds,
    iterations: fit.iterations,
    converged: fit.termination.converged(),
  }
}
