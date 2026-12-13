///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "Waasmaier-Kirfel atomic scattering factors at s=0 and monotonic decay" {
  let si = @xrd.lookup_form_factor(@crystal.Species::parse("Si"))
  let o2m = @xrd.lookup_form_factor(@crystal.Species::parse("O2-"))
  let al3p = @xrd.lookup_form_factor(@crystal.Species::parse("Al3+"))
  let ti4p = @xrd.lookup_form_factor(@crystal.Species::parse("Ti4+"))
  assert_true(approx(si.eval(0.0), 14.0, 0.05))
  assert_true(approx(o2m.eval(0.0), 10.0, 0.05))
  assert_true(approx(al3p.eval(0.0), 10.0, 0.05))
  assert_true(approx(ti4p.eval(0.0), 18.0, 0.05))
  // Monotonic decay with sin(theta)/lambda
  assert_true(si.eval(0.0) > si.eval(0.25))
  assert_true(si.eval(0.25) > si.eval(0.5))
  assert_true(si.eval(0.5) > si.eval(1.0))
}

///|
test "Silicon Fd-3m powder XRD pattern matches NIST SRM 640 peak positions and diamond (222) absence" {
  let sg = @crystal.SpaceGroup::from_hm("Fd-3m")
  let si = @crystal.CrystalStructure::new(
    "Silicon",
    @crystal.Lattice::cubic(5.43095),
    sg,
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
        b_iso=0.45,
      ),
    ],
  )
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa1,
    two_theta_min=10.0,
    two_theta_max=90.0,
  )
  let refs = @xrd.generate_reflections(si, cfg)
  // Expect exactly 6 diamond reflections in 10..90 deg: (111), (220), (311), (400), (331), (422)
  // Note: (222) is systematically forbidden by the diamond basis (F_222 = 0)!
  assert_eq(refs.length(), 6)
  assert_true(approx(refs[0].two_theta, 28.443, 0.01)) // (111)
  assert_true(approx(refs[1].two_theta, 47.303, 0.01)) // (220)
  assert_true(approx(refs[2].two_theta, 56.122, 0.01)) // (311)
  assert_true(approx(refs[3].two_theta, 69.131, 0.01)) // (400)
  assert_true(approx(refs[4].two_theta, 76.377, 0.01)) // (331)
  assert_true(approx(refs[5].two_theta, 88.032, 0.01)) // (422)
  // (111) is the strongest peak; (220) is ~55-60% of (111)
  let rel_220 = refs[1].intensity / refs[0].intensity
  assert_true(rel_220 > 0.50 && rel_220 < 0.65)
  // Verify structure factor F_222 == 0 directly
  let (f222_re, f222_im) = @xrd.structure_factor(si, 2, 2, 2)
  assert_true(f222_re.abs() < 1.0e-10 && f222_im.abs() < 1.0e-10)
}

///|
test "Corundum alpha-Al2O3 (R-3c:H) powder XRD peak positions match NIST SRM 676" {
  let sg = @crystal.SpaceGroup::from_hm("R-3c:H")
  let corundum = @crystal.CrystalStructure::new(
    "Corundum",
    @crystal.Lattice::hexagonal(4.7589, 12.991),
    sg,
    [
      @crystal.Site::single(
        "Al1",
        "Al3+",
        @crystal.Vec3::new(0.0, 0.0, 0.35216),
        b_iso=0.25,
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.30624, 0.0, 0.25),
        b_iso=0.35,
      ),
    ],
  )
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa1,
    two_theta_min=20.0,
    two_theta_max=60.0,
  )
  let refs = @xrd.generate_reflections(corundum, cfg)
  // Find strongest reflection in 20..60 deg -> (113) at ~43.36 deg or (104) at ~35.15 deg
  let mut has_012 = false
  let mut has_104 = false
  let mut has_113 = false
  let mut has_116 = false
  for r in refs {
    if approx(r.two_theta, 25.58, 0.03) {
      has_012 = true
    }
    if approx(r.two_theta, 35.15, 0.03) {
      has_104 = true
    }
    if approx(r.two_theta, 43.36, 0.03) {
      has_113 = true
    }
    if approx(r.two_theta, 57.50, 0.03) {
      has_116 = true
    }
  }
  assert_true(has_012)
  assert_true(has_104)
  assert_true(has_113)
  assert_true(has_116)
}

///|
test "Profile normalization, Thompson-Cox-Hastings limits, and SNIP background" {
  // Numerical integral of Gaussian and Lorentzian profiles over [-20*H, 20*H]
  let fwhm = 0.2
  let step = 0.005
  let mut area_g = 0.0
  let mut area_pv = 0.0
  let n_half = 800
  for i = -n_half; i <= n_half; i = i + 1 {
    let dx = i.to_double() * step
    area_g += @xrd.gaussian_profile(dx, fwhm) * step
    area_pv += @xrd.pseudo_voigt_profile(dx, fwhm, 0.4) * step
  }
  assert_true(approx(area_g, 1.0, 1.0e-4))
  assert_true(approx(area_pv, 1.0, 1.0e-2))
  // TCH-pV limits
  let (h_pure_g, eta_g) = @xrd.tch_fwhm_eta(0.25, 0.0)
  assert_true(approx(h_pure_g, 0.25, 1.0e-6))
  assert_true(approx(eta_g, 0.0, 1.0e-6))
  let (h_pure_l, eta_l) = @xrd.tch_fwhm_eta(0.0, 0.30)
  assert_true(approx(h_pure_l, 0.30, 1.0e-6))
  assert_true(approx(eta_l, 1.0, 1.0e-3))

  // SNIP baseline separates background from Bragg peaks
  let grid = @xrd.two_theta_grid(20.0, 60.0, 0.1)
  let sg = @crystal.SpaceGroup::from_hm("Fd-3m")
  let si = @crystal.CrystalStructure::new(
    "Si",
    @crystal.Lattice::cubic(5.43095),
    sg,
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
      ),
    ],
  )
  let pat = @xrd.simulate_pattern(
    si,
    grid,
    @xrd.DiffractionConfig::default(radiation=@xrd.CuKa1),
    @xrd.ProfileParams::pseudo_voigt(u=0.0, v=0.0, w=0.04, eta0=0.4),
    background=@xrd.BackgroundParams::constant(50.0),
    scale=0.01,
  )
  let snip_bg = @xrd.estimate_background_snip(
    pat.two_theta,
    pat.intensity,
    half_window=16,
  )
  assert_eq(snip_bg.length(), grid.length())
  // Far from peaks (around 35 deg), SNIP baseline should be very close to 50.0
  assert_true(approx(snip_bg[150], 50.0, 2.0))
}

///|
test "Rietveld refinement recovers Silicon lattice a, zero shift, scale, profile, and Chebyshev background" {
  let sg = @crystal.SpaceGroup::from_hm("Fd-3m")
  let true_si = @crystal.CrystalStructure::new(
    "Silicon",
    @crystal.Lattice::cubic(5.43095),
    sg,
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
        b_iso=0.5,
      ),
    ],
  )
  let grid = @xrd.two_theta_grid(24.0, 80.0, 0.05)
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa1,
    two_theta_min=20.0,
    two_theta_max=85.0,
  )
  let true_prof = @xrd.ProfileParams::pseudo_voigt(
    u=0.0,
    v=0.0,
    w=0.04,
    eta0=0.45,
  )
  let true_bg = @xrd.BackgroundParams::chebyshev([120.0, -25.0, 10.0])
  let true_scale = 0.005
  let true_zero = 0.08
  let obs_pat = @xrd.simulate_pattern(
    true_si,
    grid,
    cfg,
    true_prof,
    background=true_bg,
    scale=true_scale,
    zero_shift=true_zero,
  )

  // Perturbed initial model
  let init_si = @crystal.CrystalStructure::new(
    "Silicon",
    @crystal.Lattice::cubic(5.415),
    sg,
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
        b_iso=0.5,
      ),
    ],
  )
  let init_prof = @xrd.ProfileParams::pseudo_voigt(
    u=0.0,
    v=0.0,
    w=0.06,
    eta0=0.25,
  )
  let init_bg = @xrd.BackgroundParams::chebyshev([90.0, 0.0, 0.0])
  let result = @xrd.refine_rietveld(
    init_si,
    obs_pat.two_theta,
    obs_pat.intensity,
    cfg,
    init_prof,
    init_bg,
    initial_scale=0.0035,
    initial_zero_shift=0.0,
    flags=@xrd.RefinementFlags::basic(
      refine_scale=true,
      refine_zero_shift=true,
      refine_background=true,
      refine_lattice=true,
      refine_profile_w=true,
      refine_profile_eta=true,
    ),
  )
  assert_true(result.converged)
  assert_true(approx(result.structure.lattice.a, 5.43095, 1.0e-4))
  assert_true(approx(result.zero_shift, true_zero, 1.0e-3))
  assert_true(approx(result.scale, true_scale, 1.0e-5))
  assert_true(approx(result.profile.w, 0.04, 1.0e-3))
  assert_true(approx(result.profile.eta0, 0.45, 5.0e-3))
  assert_true(approx(result.background.coeffs[0], 120.0, 0.5))
  assert_true(approx(result.background.coeffs[1], -25.0, 0.5))
  assert_true(approx(result.background.coeffs[2], 10.0, 0.5))
  assert_true(result.metrics.r_wp < 0.05)
}

///|
test "Space-group-constrained Rietveld refinement of Rutile TiO2 (lattice a,c + Wyckoff 4f O coordinate x)" {
  let sg = @crystal.SpaceGroup::from_hm("P 4_2/m n m")
  let true_rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    sg,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero(), b_iso=0.5),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
        b_iso=0.7,
      ),
    ],
  )
  let grid = @xrd.two_theta_grid(25.0, 75.0, 0.05)
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa,
    two_theta_min=20.0,
    two_theta_max=80.0, // Test Ka1 + Ka2 doublet!
  )
  let prof = @xrd.ProfileParams::pseudo_voigt(u=0.0, v=0.0, w=0.04, eta0=0.5)
  let bg = @xrd.BackgroundParams::chebyshev([80.0, -10.0])
  let obs_pat = @xrd.simulate_pattern(
    true_rutile,
    grid,
    cfg,
    prof,
    background=bg,
    scale=0.01,
  )

  // Perturb tetragonal lattice (a, c) AND the Wyckoff 4f internal coordinate x (0.3048 -> 0.288)
  let init_rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.580, 2.970),
    sg,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero(), b_iso=0.5),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.288, 0.288, 0.0),
        b_iso=0.7,
      ),
    ],
  )
  let res = @xrd.refine_rietveld(
    init_rutile,
    obs_pat.two_theta,
    obs_pat.intensity,
    cfg,
    prof,
    @xrd.BackgroundParams::chebyshev([60.0, 0.0]),
    initial_scale=0.008,
    flags=@xrd.RefinementFlags::basic(
      refine_scale=true,
      refine_zero_shift=false,
      refine_background=true,
      refine_lattice=true,
      refine_profile_w=false,
      refine_profile_eta=false,
      refine_positions=true,
    ),
  )
  assert_true(res.converged)
  // Tetragonal symmetry preserved: a == b, alpha == beta == gamma == 90
  assert_true(res.structure.lattice.matches_crystal_system(@crystal.Tetragonal))
  assert_true(approx(res.structure.lattice.a, 4.5937, 5.0e-4))
  assert_true(approx(res.structure.lattice.c, 2.9587, 5.0e-4))
  // Ti 2a stayed fixed at (0, 0, 0)
  let ti_f = res.structure.asymmetric_sites[0].frac
  assert_true(approx(ti_f.x, 0.0, 1.0e-9) && approx(ti_f.y, 0.0, 1.0e-9))
  // O 4f stayed strictly on (x, x, 0) and converged back to 0.3048!
  let o_f = res.structure.asymmetric_sites[1].frac
  assert_true(approx(o_f.x, o_f.y, 1.0e-8))
  assert_true(approx(o_f.z, 0.0, 1.0e-8))
  assert_true(approx(o_f.x, 0.3048, 1.0e-3))
  assert_true(res.metrics.r_wp < 0.05)
}

///|
test "XY/CSV/XYE and Malvern PANalytical XRDML experimental parsers" {
  let xy_text =
    #|# Experimental powder XRD scan
    #|2theta, intensity, sigma
    #|20.0, 105.2, 10.2
    #|20.1, 112.5, 10.6
    #|20.2, 148.0, 12.1
    #|
  let pat_xy = @xrd.parse_xrd_xy(xy_text)
  assert_eq(pat_xy.two_theta.length(), 3)
  assert_true(approx(pat_xy.two_theta[1], 20.1, 1.0e-9))
  assert_true(approx(pat_xy.intensity[2], 148.0, 1.0e-9))
  match pat_xy.sigma {
    Some(s) => assert_true(approx(s[0], 10.2, 1.0e-9))
    None => assert_true(false)
  }

  let xrdml_text =
    #|<?xml version="1.0" encoding="UTF-8"?>
    #|<xrdMeasurements>
    #|  <xrdMeasurement>
    #|    <usedWavelength intended="K-Alpha 1">
    #|      <kAlpha1 unit="Angstrom">1.540598</kAlpha1>
    #|      <kAlpha2 unit="Angstrom">1.544426</kAlpha2>
    #|      <ratioKAlpha2KAlpha1>0.5</ratioKAlpha2KAlpha1>
    #|    </usedWavelength>
    #|    <scan>
    #|      <dataPoints>
    #|        <positions axis="2Theta" unit="deg">
    #|          <startPosition>20.0</startPosition>
    #|          <endPosition>20.4</endPosition>
    #|        </positions>
    #|        <intensities unit="counts">100 120 350 130 105</intensities>
    #|      </dataPoints>
    #|    </scan>
    #|  </xrdMeasurement>
    #|</xrdMeasurements>
    #|
  let pat_xml = @xrd.parse_xrdml(xrdml_text)
  assert_eq(pat_xml.two_theta.length(), 5)
  assert_true(approx(pat_xml.two_theta[0], 20.0, 1.0e-9))
  assert_true(approx(pat_xml.two_theta[2], 20.2, 1.0e-9))
  assert_true(approx(pat_xml.two_theta[4], 20.4, 1.0e-9))
  assert_true(approx(pat_xml.intensity[2], 350.0, 1.0e-9))
  match pat_xml.radiation {
    Some(@xrd.Doublet(l1, _, r)) => {
      assert_true(approx(l1, 1.540598, 1.0e-6))
      assert_true(approx(r, 0.5, 1.0e-6))
    }
    _ => assert_true(false)
  }
}

///|
test "Multi-phase Rietveld refinement and Hill-Howard quantification of 70/30 Anatase-Rutile TiO2 (P25)" {
  // Anatase TiO2: I4_1/amd (No. 141 origin choice 2), a = 3.7845 A, c = 9.5143 A
  // Ti 4a (0, 3/4, 1/8), O 8e (0, 1/4, 0.1669)
  let sg_an = @crystal.SpaceGroup::from_number(141)
  let anatase = @crystal.CrystalStructure::new(
    "Anatase",
    @crystal.Lattice::tetragonal(3.7845, 9.5143),
    sg_an,
    [
      @crystal.Site::single(
        "Ti1",
        "Ti4+",
        @crystal.Vec3::new(0.0, 0.75, 0.125),
        b_iso=0.5,
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.0, 0.75, 0.3331),
        b_iso=0.7,
      ),
    ],
  )
  // Rutile TiO2: P4_2/mnm (No. 136), a = 4.5937 A, c = 2.9587 A
  let sg_ru = @crystal.SpaceGroup::from_hm("P 4_2/m n m")
  let rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    sg_ru,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero(), b_iso=0.5),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
        b_iso=0.7,
      ),
    ],
  )
  assert_eq(anatase.num_sites(), 12)
  assert_eq(rutile.num_sites(), 6)

  // Synthesize exact 70 wt.% Anatase + 30 wt.% Rutile mixture
  let true_scales = @xrd.scales_from_weight_fractions(
    [anatase, rutile],
    [70.0, 30.0],
    total_intensity_scale=0.02,
  )
  let prof_an = @xrd.ProfileParams::pseudo_voigt(
    u=0.0,
    v=0.0,
    w=0.05,
    eta0=0.45,
  )
  let prof_ru = @xrd.ProfileParams::pseudo_voigt(u=0.0, v=0.0, w=0.04, eta0=0.5)
  let grid = @xrd.two_theta_grid(20.0, 72.0, 0.08)
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa1,
    two_theta_min=18.0,
    two_theta_max=76.0,
  )
  let true_bg = @xrd.BackgroundParams::chebyshev([150.0, -30.0, 12.0])
  let (obs_y, _) = @xrd.simulate_multiphase(
    [
      @xrd.PhaseSpec::new(
        "Anatase",
        anatase,
        prof_an,
        initial_scale=true_scales[0],
      ),
      @xrd.PhaseSpec::new(
        "Rutile",
        rutile,
        prof_ru,
        initial_scale=true_scales[1],
      ),
    ],
    grid,
    cfg,
    background=true_bg,
    zero_shift=0.05,
  )

  // Perturbed starting model: 50/50 guess + perturbed lattice constants & background
  let init_an = @crystal.CrystalStructure::new(
    "Anatase",
    @crystal.Lattice::tetragonal(3.775, 9.530),
    sg_an,
    anatase.asymmetric_sites,
  )
  let init_ru = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.605, 2.950),
    sg_ru,
    rutile.asymmetric_sites,
  )
  let init_scales = @xrd.scales_from_weight_fractions(
    [init_an, init_ru],
    [50.0, 50.0],
    total_intensity_scale=0.015,
  )
  let mp = @xrd.refine_multiphase_rietveld(
    [
      @xrd.PhaseSpec::new(
        "Anatase",
        init_an,
        prof_an,
        initial_scale=init_scales[0],
        refine_scale=true,
        refine_lattice=true,
      ),
      @xrd.PhaseSpec::new(
        "Rutile",
        init_ru,
        prof_ru,
        initial_scale=init_scales[1],
        refine_scale=true,
        refine_lattice=true,
      ),
    ],
    grid,
    obs_y,
    cfg,
    @xrd.BackgroundParams::chebyshev([110.0, 0.0, 0.0]),
    initial_zero_shift=0.0,
    refine_zero_shift=true,
    refine_background=true,
  )
  assert_true(mp.converged)
  assert_true(approx(mp.phases[0].weight_percent, 70.0, 0.3))
  assert_true(approx(mp.phases[1].weight_percent, 30.0, 0.3))
  assert_true(approx(mp.phases[0].structure.lattice.a, 3.7845, 5.0e-4))
  assert_true(approx(mp.phases[1].structure.lattice.a, 4.5937, 5.0e-4))
  assert_true(approx(mp.zero_shift, 0.05, 2.0e-3))
  assert_true(mp.metrics.r_wp < 0.05)
}

///|
test "anisotropic Debye-Waller factor in XRD structure factor" {
  // 1. Metric-consistent isotropic AnisoU reproduces isotropic structure factor to 1e-10
  // on non-orthogonal trigonal Corundum (R-3c:H)
  let lat = @crystal.Lattice::hexagonal(4.758, 12.991)
  let sg = @crystal.SpaceGroup::from_hm("R-3c:H")
  let b_al = 0.45
  let b_o = 0.65
  let iso_struct = @crystal.CrystalStructure::new("CorundumIso", lat, sg, [
    @crystal.Site::single(
      "Al1",
      "Al3+",
      @crystal.Vec3::new(0.0, 0.0, 0.3522),
      b_iso=b_al,
    ),
    @crystal.Site::single(
      "O1",
      "O2-",
      @crystal.Vec3::new(0.3062, 0.0, 0.25),
      b_iso=b_o,
    ),
  ])
  let aniso_iso_struct = @crystal.CrystalStructure::new(
    "CorundumAnisoIso",
    lat,
    sg,
    [
      @crystal.Site::single("Al1", "Al3+", @crystal.Vec3::new(0.0, 0.0, 0.3522)).with_aniso_u(
        @crystal.AnisoU::from_b_iso(b_al, lat),
        lat,
      ),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3062, 0.0, 0.25)).with_aniso_u(
        @crystal.AnisoU::from_b_iso(b_o, lat),
        lat,
      ),
    ],
  )
  let hkls : Array[(Int32, Int32, Int32)] = [
    (1, 0, 4),
    (1, 1, 3),
    (0, 2, 4),
    (1, 1, 6),
  ]
  for hkl in hkls {
    let (h, k, l) = hkl
    let (re1, im1) = @xrd.structure_factor(iso_struct, h, k, l)
    let (re2, im2) = @xrd.structure_factor(aniso_iso_struct, h, k, l)
    assert_true(approx(re1, re2, 1.0e-10))
    assert_true(approx(im1, im2, 1.0e-10))
  }

  // 2. Strongly c-axis anisotropic ADP (U33 >> U11) damps (0 0 12) far more than (1 1 0)
  let u_c_large = @crystal.AnisoU::new(0.005, 0.005, 0.080, 0.0025, 0.0, 0.0)
  let c_aniso_struct = @crystal.CrystalStructure::new(
    "CorundumCAniso",
    lat,
    sg,
    [
      @crystal.Site::single("Al1", "Al3+", @crystal.Vec3::new(0.0, 0.0, 0.3522)).with_aniso_u(
        u_c_large, lat,
      ),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3062, 0.0, 0.25)).with_aniso_u(
        u_c_large, lat,
      ),
    ],
  )
  let (re_0012_iso, im_0012_iso) = @xrd.structure_factor(iso_struct, 0, 0, 12)
  let (re_0012_an, im_0012_an) = @xrd.structure_factor(c_aniso_struct, 0, 0, 12)
  let f2_0012_iso = re_0012_iso * re_0012_iso + im_0012_iso * im_0012_iso
  let f2_0012_an = re_0012_an * re_0012_an + im_0012_an * im_0012_an
  let (re_110_iso, im_110_iso) = @xrd.structure_factor(iso_struct, 1, 1, 0)
  let (re_110_an, im_110_an) = @xrd.structure_factor(c_aniso_struct, 1, 1, 0)
  let f2_110_iso = re_110_iso * re_110_iso + im_110_iso * im_110_iso
  let f2_110_an = re_110_an * re_110_an + im_110_an * im_110_an
  assert_true(f2_0012_an / f2_0012_iso < 0.2 * (f2_110_an / f2_110_iso))
}

///|
test "Le Bail structureless whole-pattern fitting recovers lattice and zero-shift" {
  let sg = @crystal.SpaceGroup::from_number(136) // P4_2/mnm
  let true_rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    sg,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero(), b_iso=0.5),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
        b_iso=0.7,
      ),
    ],
  )
  let grid = @xrd.two_theta_grid(24.0, 72.0, 0.06)
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa1,
    two_theta_min=20.0,
    two_theta_max=76.0,
  )
  let prof_true = @xrd.ProfileParams::pseudo_voigt(
    u=0.0,
    v=0.0,
    w=0.04,
    eta0=0.45,
  )
  let bg_true = @xrd.BackgroundParams::chebyshev([80.0, -10.0])
  let synth = @xrd.simulate_pattern(
    true_rutile,
    grid,
    cfg,
    prof_true,
    background=bg_true,
    scale=0.05,
    zero_shift=0.06,
  )
  // Run Le Bail WITHOUT atomic coordinates from perturbed lattice & zero_shift=0
  let init_lat = @crystal.Lattice::tetragonal(4.612, 2.946)
  let init_prof = @xrd.ProfileParams::pseudo_voigt(
    u=0.0,
    v=0.0,
    w=0.07,
    eta0=0.5,
  )
  let lb = @xrd.refine_lebail(
    init_lat,
    sg,
    grid,
    synth.intensity,
    cfg,
    init_prof,
    @xrd.BackgroundParams::chebyshev([60.0, 0.0]),
    initial_zero_shift=0.0,
    outer_cycles=5,
    lebail_iters=12,
  )
  assert_true(approx(lb.lattice.a, 4.5937, 2.0e-3))
  assert_true(approx(lb.lattice.c, 2.9587, 2.0e-3))
  assert_true(approx(lb.zero_shift, 0.06, 5.0e-3))
  assert_true(lb.metrics.r_wp < 2.0)
  assert_true(lb.reflections.length() >= 8)
}

///|
test "space-group-constrained anisotropic U_ij Rietveld refinement" {
  // Corundum (R-3c:H): Al on 12c has 2 symmetry-allowed ADP DOFs (U11=U22=2*U12 and U33)
  let lat = @crystal.Lattice::hexagonal(4.758, 12.991)
  let sg = @crystal.SpaceGroup::from_hm("R-3c:H")
  let true_u_al = @crystal.AnisoU::new(0.008, 0.008, 0.036, 0.004, 0.0, 0.0)
  let true_u_o = @crystal.AnisoU::from_iso(0.009, lat)
  let true_struct = @crystal.CrystalStructure::new("CorundumAniso", lat, sg, [
    @crystal.Site::single("Al1", "Al3+", @crystal.Vec3::new(0.0, 0.0, 0.3522)).with_aniso_u(
      true_u_al, lat,
    ),
    @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3062, 0.0, 0.25)).with_aniso_u(
      true_u_o, lat,
    ),
  ])
  let grid = @xrd.two_theta_grid(20.0, 95.0, 0.08)
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa1,
    two_theta_min=18.0,
    two_theta_max=98.0,
  )
  let prof = @xrd.ProfileParams::pseudo_voigt(u=0.0, v=0.0, w=0.04, eta0=0.4)
  let bg = @xrd.BackgroundParams::constant(40.0)
  let synth = @xrd.simulate_pattern(
    true_struct,
    grid,
    cfg,
    prof,
    background=bg,
    scale=0.02,
  )
  // Start from isotropic guess B_iso = 0.8 A^2 on both sites
  let init_struct = @crystal.CrystalStructure::new("CorundumInit", lat, sg, [
    @crystal.Site::single(
      "Al1",
      "Al3+",
      @crystal.Vec3::new(0.0, 0.0, 0.3522),
      b_iso=0.8,
    ),
    @crystal.Site::single(
      "O1",
      "O2-",
      @crystal.Vec3::new(0.3062, 0.0, 0.25),
      b_iso=0.8,
    ),
  ])
  let flags = @xrd.RefinementFlags::basic(
    refine_scale=true,
    refine_zero_shift=false,
    refine_background=false,
    refine_lattice=false,
    refine_profile_w=false,
    refine_profile_eta=false,
    refine_aniso_u=true,
  )
  let res = @xrd.refine_rietveld(
    init_struct,
    grid,
    synth.intensity,
    cfg,
    prof,
    bg,
    initial_scale=0.018,
    flags~,
  )
  let ref_u_al = res.structure.asymmetric_sites[0].aniso_u.unwrap()
  // Symmetry constraint preserved strictly: U11 == U22 == 2*U12 and U13 == U23 == 0
  assert_true(approx(ref_u_al.u11, ref_u_al.u22, 1.0e-9))
  assert_true(approx(ref_u_al.u12, 0.5 * ref_u_al.u11, 1.0e-9))
  assert_true(approx(ref_u_al.u13, 0.0, 1.0e-9))
  assert_true(approx(ref_u_al.u23, 0.0, 1.0e-9))
  // Anisotropic U33 vs U11 recovered cleanly
  assert_true(approx(ref_u_al.u11, 0.008, 1.5e-3))
  assert_true(approx(ref_u_al.u33, 0.036, 2.0e-3))
  assert_true(res.metrics.r_wp < 0.2)
}

///|
test "Scherrer size, Williamson-Hall strain analysis, and X-ray PDF G(r)" {
  let wl = @xrd.CuKa1.wavelength_angstrom()
  let d_true_nm = 25.0
  let eps_true = 0.0025 // 0.25% microstrain
  let inst_fwhm = 0.08
  let deg_to_rad = @math.PI / 180.0
  let tths : Array[(Double, String)] = [
    (28.44, "(111)"),
    (47.30, "(220)"),
    (56.12, "(311)"),
    (69.13, "(400)"),
    (76.38, "(331)"),
  ]
  let peaks : Array[@xrd.PeakWidthInput] = []
  for item in tths {
    let (tt, lbl) = item
    let th = 0.5 * tt * deg_to_rad
    let beta_sample_rad = (
        0.9 * wl / (d_true_nm * 10.0) + 4.0 * eps_true * @math.sin(th)
      ) /
      @math.cos(th)
    let beta_sample_deg = beta_sample_rad / deg_to_rad
    let fwhm_obs = (beta_sample_deg * beta_sample_deg + inst_fwhm * inst_fwhm).sqrt()
    peaks.push(
      @xrd.PeakWidthInput::new(
        tt,
        fwhm_obs,
        fwhm_inst_deg=inst_fwhm,
        hkl_label=lbl,
      ),
    )
  }
  let wh = @xrd.williamson_hall_analysis(peaks, wl)
  assert_true(approx(wh.crystallite_size_nm, d_true_nm, 0.05))
  assert_true(approx(wh.microstrain_pct, 0.25, 0.002))
  assert_true(wh.r_squared > 0.9999)

  // X-ray PDF G(r) of Silicon: 1st peak at 2.352 A, 2nd peak at 3.840 A
  let si = @crystal.CrystalStructure::new(
    "Si",
    @crystal.Lattice::cubic(5.431),
    @crystal.SpaceGroup::from_number(227),
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
      ),
    ],
  )
  let pdf = @xrd.simulate_pdf(
    si,
    config=@xrd.PdfConfig::default(
      r_min=1.5,
      r_max=6.0,
      r_step=0.02,
      q_max=28.0,
      q_damp=0.03,
    ),
  )
  // Find maximum G(r) in [2.0, 2.7] (1st shell) and [3.5, 4.2] (2nd shell)
  let mut best_r1 = 0.0
  let mut best_g1 = -1.0e9
  let mut best_r2 = 0.0
  let mut best_g2 = -1.0e9
  for i = 0; i < pdf.r.length(); i = i + 1 {
    let rv = pdf.r[i]
    let gv = pdf.g_of_r[i]
    if rv >= 2.0 && rv <= 2.7 && gv > best_g1 {
      best_g1 = gv
      best_r1 = rv
    }
    if rv >= 3.5 && rv <= 4.2 && gv > best_g2 {
      best_g2 = gv
      best_r2 = rv
    }
  }
  assert_true(approx(best_r1, 2.3517, 0.03))
  assert_true(approx(best_r2, 3.8403, 0.03))
}
