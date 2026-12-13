///|
fn rsm_approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "omega_2theta_to_q and q_to_omega_2theta exact round-trip for symmetric and asymmetric geometry" {
  let lambda = 1.540598
  let cases : Array[(Double, Double)] = [
    (14.22, 28.44), // symmetric Si (111)
    (20.16, 77.19), // grazing-incidence asymmetric SrTiO3 (103)
    (57.03, 77.19), // grazing-exit asymmetric SrTiO3 (103)
    (34.56, 69.12), // symmetric Si (400)
    (12.5, 48.0),
  ]
  for pair in cases {
    let (w, tt) = pair
    let (qx, qz) = @xrd.omega_2theta_to_q(w, tt, lambda)
    let (w_back, tt_back) = @xrd.q_to_omega_2theta(qx, qz, lambda)
    assert_true(rsm_approx(w_back, w, 1.0e-9))
    assert_true(rsm_approx(tt_back, tt, 1.0e-9))
  }
  // Symmetric reflection has qx == 0 and qz == 4*pi*sin(theta)/lambda
  let (qx_sym, qz_sym) = @xrd.omega_2theta_to_q(20.0, 40.0, lambda)
  assert_true(rsm_approx(qx_sym, 0.0, 1.0e-12))
  let expected_qz = 4.0 *
    3.141592653589793 *
    @math.sin(20.0 * 0.017453292519943295) /
    lambda
  assert_true(rsm_approx(qz_sym, expected_qz, 1.0e-10))
}

///|
test "Epitaxial BaTiO3 on SrTiO3 (103) RSM simulation (40% relaxed) recovers lattice constants, strain, and relaxation" {
  // SrTiO3 cubic substrate: a = c = 3.905 A
  let a_sub = 3.905
  let c_sub = 3.905
  // Bulk tetragonal BaTiO3: a_bulk = 3.992 A, c_bulk = 4.036 A
  let bulk_a = 3.992
  let bulk_c = 4.036

  // 40% relaxed epitaxial BaTiO3 film
  let target_relax = 40.0
  let a_film_true = a_sub + 0.01 * target_relax * (bulk_a - a_sub) // 3.9398 A
  let eps_xx_true = (a_film_true - bulk_a) / bulk_a // -0.013076
  // Biaxial Poisson expansion (nu = 0.30 -> -2*nu/(1-nu) = -6/7)
  let eps_zz_true = -(0.6 / 0.7) * eps_xx_true // +0.011208
  let c_film_true = bulk_c * (1.0 + eps_zz_true) // 4.081236 A

  let sto_peak = @xrd.EpitaxialPeakSpec::from_lattice(
    "SrTiO3 (103)",
    a_sub,
    c_sub,
    1,
    0,
    3,
    100000.0,
    fwhm_qx=0.008,
    fwhm_qz=0.008,
    mosaic_tilt_deg=0.0,
    eta=0.2,
  )
  let bto_peak = @xrd.EpitaxialPeakSpec::from_lattice(
    "BaTiO3 (103)",
    a_film_true,
    c_film_true,
    1,
    0,
    3,
    12000.0,
    fwhm_qx=0.016,
    fwhm_qz=0.022,
    mosaic_tilt_deg=0.15,
    eta=0.3,
  )

  let qx_grid = @xrd.rsm_q_grid(1.54, 1.66, 121)
  let qz_grid = @xrd.rsm_q_grid(4.54, 4.90, 181)
  let rsm = @xrd.simulate_epitaxial_rsm(
    qx_grid,
    qz_grid,
    [sto_peak, bto_peak],
    wavelength=1.540598,
    ctr_intensity=80.0,
    background=5.0,
  )
  assert_eq(rsm.nx(), 121)
  assert_eq(rsm.nz(), 181)

  // Analyze SrTiO3 substrate (103) peak (around qx = 1.609, qz = 4.827)
  let sub_res = @xrd.analyze_rsm_peak(rsm, 1.59, 1.63, 4.78, 4.88, 1, 0, 3)
  assert_true(rsm_approx(sub_res.a_inplane, a_sub, 1.0e-4))
  assert_true(rsm_approx(sub_res.c_outplane, c_sub, 1.0e-4))
  assert_true(rsm_approx(sub_res.fwhm_qx, 0.008, 0.0015))
  assert_true(rsm_approx(sub_res.fwhm_qz, 0.008, 0.0015))

  // Analyze BaTiO3 film (103) peak (around qx = 1.595, qz = 4.619)
  let film_res = @xrd.analyze_rsm_peak(rsm, 1.55, 1.63, 4.56, 4.68, 1, 0, 3)
  assert_true(rsm_approx(film_res.a_inplane, a_film_true, 2.0e-4))
  assert_true(rsm_approx(film_res.c_outplane, c_film_true, 2.0e-4))

  // Epitaxial strain & relaxation
  let strain = @xrd.epitaxial_relaxation(film_res, sub_res, bulk_a, bulk_c)
  assert_true(rsm_approx(strain.eps_xx, eps_xx_true, 1.0e-4))
  assert_true(rsm_approx(strain.eps_zz, eps_zz_true, 1.0e-4))
  assert_true(rsm_approx(strain.relaxation_pct, 40.0, 0.3))

  // Verify pseudomorphic reference line is strictly vertical at qx = qx_sub
  let ((px0, pz0), (px1, pz1)) = strain.pseudomorphic_line
  assert_true(rsm_approx(px0, sub_res.qx_centroid, 1.0e-12))
  assert_true(rsm_approx(px1, sub_res.qx_centroid, 1.0e-12))
  assert_true(pz1 < pz0)

  // Verify relaxed line connects substrate peak to bulk BaTiO3 (103) reciprocal point
  let ((rx0, rz0), (rx1, rz1)) = strain.relaxed_line
  assert_true(rsm_approx(rx0, sub_res.qx_centroid, 1.0e-12))
  assert_true(rsm_approx(rz0, sub_res.qz_centroid, 1.0e-12))
  assert_true(rsm_approx(rx1, 2.0 * 3.141592653589793 / bulk_a, 1.0e-5))
  assert_true(rsm_approx(rz1, 6.0 * 3.141592653589793 / bulk_c, 1.0e-5))
}

///|
test "rsm_from_scans regrids omega-2theta scan data and preserves peak position" {
  let lambda = 1.540598
  // Generate synthetic omega-2theta scan points around SrTiO3 (103)
  let qx_true = 2.0 * 3.141592653589793 / 3.905
  let qz_true = 6.0 * 3.141592653589793 / 3.905
  let (w0, tt0) = @xrd.q_to_omega_2theta(qx_true, qz_true, lambda)

  let omegas : Array[Double] = []
  let two_thetas : Array[Double] = []
  let intensities : Array[Double] = []
  for iw = -25; iw <= 25; iw = iw + 1 {
    let dw = iw.to_double() * 0.04
    for itt = -25; itt <= 25; itt = itt + 1 {
      let dtt = itt.to_double() * 0.06
      let w = w0 + dw
      let tt = tt0 + dtt
      let (qx, qz) = @xrd.omega_2theta_to_q(w, tt, lambda)
      let dx = (qx - qx_true) / 0.008
      let dz = (qz - qz_true) / 0.008
      let inten = 1000.0 * @math.exp(-0.6931471805599453 * (dx * dx + dz * dz))
      omegas.push(w)
      two_thetas.push(tt)
      intensities.push(inten)
    }
  }

  let rsm = @xrd.rsm_from_scans(
    omegas,
    two_thetas,
    intensities,
    lambda,
    qx_true - 0.04,
    qx_true + 0.04,
    41,
    qz_true - 0.04,
    qz_true + 0.04,
    41,
  )
  let peak = @xrd.analyze_rsm_peak(
    rsm,
    qx_true - 0.03,
    qx_true + 0.03,
    qz_true - 0.03,
    qz_true + 0.03,
    1,
    0,
    3,
  )
  assert_true(rsm_approx(peak.qx_centroid, qx_true, 1.0e-3))
  assert_true(rsm_approx(peak.qz_centroid, qz_true, 1.0e-3))
  assert_true(rsm_approx(peak.a_inplane, 3.905, 0.003))
  assert_true(rsm_approx(peak.c_outplane, 3.905, 0.003))
}
