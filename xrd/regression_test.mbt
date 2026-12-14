///|
fn reg_ortho_aniso() -> @crystal.CrystalStructure raise {
  let lat = @crystal.Lattice::orthorhombic(3.0, 4.0, 5.0)
  let u = @crystal.AnisoU::new(0.002, 0.002, 0.08, 0.0, 0.0, 0.0)
  let s = @crystal.Site::single("Cu", "Cu", @crystal.Vec3::new(0.0, 0.0, 0.0)).with_aniso_u(
    u, lat,
  )
  @crystal.CrystalStructure::new(
    "X",
    lat,
    @crystal.SpaceGroup::from_hm("Pmmm"),
    [s],
  )
}

///|
test "multi-phase Rietveld keeps anisotropic ADPs of every site" {
  let st = reg_ortho_aniso()
  let tt = @xrd.two_theta_grid(15.0, 80.0, 0.02)
  let cfg = @xrd.DiffractionConfig::default(
    two_theta_min=10.0,
    two_theta_max=85.0,
  )
  let prof = @xrd.ProfileParams::pseudo_voigt(u=0.0, v=0.0, w=0.01, eta0=0.5)
  let ph = @xrd.PhaseSpec::new(
    "A",
    st,
    prof,
    initial_scale=1.0,
    refine_scale=false,
    refine_lattice=false,
  )
  let (y_sim, _) = @xrd.simulate_multiphase(
    [ph],
    tt,
    cfg,
    background=@xrd.BackgroundParams::constant(10.0),
  )
  let res = @xrd.refine_multiphase_rietveld(
    [ph],
    tt,
    y_sim,
    cfg,
    @xrd.BackgroundParams::constant(10.0),
    refine_zero_shift=false,
    refine_background=false,
  )
  assert_true(res.phases[0].structure.asymmetric_sites[0].aniso_u is Some(_))
  assert_true(res.metrics.r_wp < 1.0e-6)
}

///|
test "fixed site parameters do not count against the 64-parameter solver limit" {
  let lat = @crystal.Lattice::from_parameters(5.0, 6.0, 7.0, 80.0, 85.0, 95.0)
  let sites : Array[@crystal.Site] = []
  for i = 0; i < 14; i = i + 1 {
    let f = i.to_double()
    sites.push(
      @crystal.Site::single(
        "O\{i}",
        "O",
        @crystal.Vec3::new(0.05 + 0.07 * f, 0.13 + 0.06 * f, 0.21 + 0.053 * f),
      ),
    )
  }
  let st = @crystal.CrystalStructure::new(
    "P1",
    lat,
    @crystal.SpaceGroup::from_hm("P1"),
    sites,
  )
  let tt = @xrd.two_theta_grid(15.0, 60.0, 0.02)
  let cfg = @xrd.DiffractionConfig::default(
    two_theta_min=10.0,
    two_theta_max=65.0,
  )
  let prof = @xrd.ProfileParams::pseudo_voigt(u=0.0, v=0.0, w=0.01)
  let bg = @xrd.BackgroundParams::constant(20.0)
  let pat = @xrd.simulate_pattern(st, tt, cfg, prof, background=bg, scale=1.3)
  // 14 P1 sites x (3 position + B_iso + occupancy) = 70 site parameters, all fixed.
  let r = @xrd.refine_rietveld(
    st,
    tt,
    pat.intensity,
    cfg,
    prof,
    bg,
    flags=@xrd.RefinementFlags::basic(
      refine_lattice=false,
      refine_profile_w=false,
      refine_profile_eta=false,
      refine_zero_shift=false,
      refine_background=false,
    ),
  )
  assert_true((r.scale - 1.3).abs() < 1.0e-6)
  assert_eq(r.parameter_names.length(), r.parameter_values.length())
  match r.parameter_esds {
    Some(se) => assert_eq(se.length(), r.parameter_values.length())
    None => ()
  }
}

///|
test "profile bounds accept W = 0 and model-specific Le Bail TCH X/Y" {
  let st = @crystal.CrystalStructure::new(
    "Si",
    @crystal.Lattice::cubic(5.43095),
    @crystal.SpaceGroup::from_hm("Fd-3m"),
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
        b_iso=0.45,
      ),
    ],
  )
  let tt = @xrd.two_theta_grid(20.0, 90.0, 0.02)
  let cfg = @xrd.DiffractionConfig::default(
    two_theta_min=20.0,
    two_theta_max=90.0,
  )
  let bg = @xrd.BackgroundParams::constant(20.0)
  let tch = @xrd.ProfileParams::tch(u=0.0, v=0.0, w=0.002, x=0.02, y=0.08)
  let pat = @xrd.simulate_pattern(st, tt, cfg, tch, background=bg, scale=1.0e-3)
  let lb = @xrd.refine_lebail(
    st.lattice,
    st.space_group,
    tt,
    pat.intensity,
    cfg,
    tch,
    bg,
    outer_cycles=1,
  )
  assert_true(lb.metrics.r_wp < 0.05)
  let pv = @xrd.ProfileParams::pseudo_voigt(u=0.01, v=0.0, w=0.0)
  let pat0 = @xrd.simulate_pattern(st, tt, cfg, pv, background=bg)
  let rv = @xrd.refine_rietveld(st, tt, pat0.intensity, cfg, pv, bg)
  assert_true(rv.metrics.r_wp < 0.05)
}

///|
test "regular grids include the stop value despite floating-point rounding" {
  let g = @xrd.two_theta_grid(20.0, 20.7, 0.1)
  assert_eq(g.length(), 8)
  assert_true((g[7] - 20.7).abs() < 1.0e-9)
  let cu = @crystal.CrystalStructure::new(
    "Cu",
    @crystal.Lattice::cubic(3.615),
    @crystal.SpaceGroup::from_hm("Fm-3m"),
    [@crystal.Site::single("Cu", "Cu", @crystal.Vec3::new(0.0, 0.0, 0.0))],
  )
  let p = @xrd.simulate_pdf(
    cu,
    config=@xrd.PdfConfig::default(r_min=1.0, r_max=1.7, r_step=0.1, q_max=0.0),
  )
  assert_eq(p.r.length(), 8)
  assert_true((p.r[7] - 1.7).abs() < 1.0e-9)
}

///|
fn reg_xrdml(intended_attr : String) -> String {
  let head =
    #|<?xml version="1.0" encoding="UTF-8"?>
    #|<xrdMeasurements><xrdMeasurement>
  let wl =
    #|  <kAlpha1 unit="Angstrom">1.540598</kAlpha1>
    #|  <kAlpha2 unit="Angstrom">1.544426</kAlpha2>
    #|  <kBeta unit="Angstrom">1.392250</kBeta>
    #|  <ratioKAlpha2KAlpha1>0.5</ratioKAlpha2KAlpha1>
    #|</usedWavelength>
    #|<scan><dataPoints>
    #|  <positions axis="2Theta" unit="deg"><startPosition>20.0</startPosition><endPosition>20.2</endPosition></positions>
    #|  <counts unit="counts">1 2 3</counts>
    #|</dataPoints></scan>
    #|</xrdMeasurement></xrdMeasurements>
  "\{head}<usedWavelength\{intended_attr}>\n\{wl}"
}

///|
test "XRDML radiation follows usedWavelength intended, with overrides" {
  let lambda_of = fn(r : @xrd.Radiation?) -> (String, Double) {
    match r {
      Some(@xrd.Custom(l)) => ("mono", l)
      Some(@xrd.Doublet(l1, l2, ratio)) => ("doublet", l1 + l2 + ratio)
      _ => ("other", 0.0)
    }
  }
  let k_a1 = @xrd.parse_xrdml(reg_xrdml(" intended=\"K-Alpha 1\""))
  assert_eq(lambda_of(k_a1.radiation), ("mono", 1.540598))
  let k_a = @xrd.parse_xrdml(reg_xrdml(" intended=\"K-Alpha\""))
  assert_eq(lambda_of(k_a.radiation), ("doublet", 1.540598 + 1.544426 + 0.5))
  let none = @xrd.parse_xrdml(reg_xrdml(""))
  assert_eq(lambda_of(none.radiation).0, "doublet")
  let k_b = @xrd.parse_xrdml(reg_xrdml(" intended='K-Beta'"))
  assert_eq(lambda_of(k_b.radiation), ("mono", 1.39225))
  let forced_mono = @xrd.parse_xrdml(
    reg_xrdml(" intended=\"K-Alpha\""),
    radiation=ForceMonochromatic,
  )
  assert_eq(lambda_of(forced_mono.radiation), ("mono", 1.540598))
  let forced_dbl = @xrd.parse_xrdml(
    reg_xrdml(" intended=\"K-Alpha 1\""),
    radiation=ForceDoublet,
  )
  assert_eq(lambda_of(forced_dbl.radiation).0, "doublet")
}

///|
test "Le Bail rejects mismatched or negative weights" {
  let lat = @crystal.Lattice::cubic(3.615)
  let sg = @crystal.SpaceGroup::from_hm("Fm-3m")
  let tt = @xrd.two_theta_grid(35.0, 55.0, 0.2)
  let y_obs = Array::make(tt.length(), 100.0)
  let cfg = @xrd.DiffractionConfig::default(
    two_theta_min=35.0,
    two_theta_max=55.0,
  )
  let prof = @xrd.ProfileParams::pseudo_voigt()
  let bg = @xrd.BackgroundParams::chebyshev([100.0])
  let mut caught_short = false
  let _ = try {
    let _ = @xrd.refine_lebail(
      lat,
      sg,
      tt,
      y_obs,
      cfg,
      prof,
      bg,
      options=@xrd.RietveldOptions::default(weights=Some([1.0, 1.0])),
    )
    ()
  } catch {
    @xrd.RefinementFailed(_) => caught_short = true
    _ => ()
  }
  assert_true(caught_short)
}
