///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "Single interface Fresnel law: total external reflection and q_z^-4 decay for Si XRR and NRR" {
  let air = @xrr.Layer::vacuum()
  // Silicon X-ray SLD = 20.1e-6 A^-2 (zero absorption ideal Fresnel)
  let si_xray = @xrr.Layer::substrate("Si_XRay", 20.1)
  let qc_x = @xrr.critical_qz(20.1)
  assert_true(approx(qc_x, 0.031786, 1.0e-4))
  // Below critical q_c: R == 1.0 (total external reflection)
  let r_below_x = @xrr.reflectivity_point(0.5 * qc_x, air, [], si_xray)
  assert_true(approx(r_below_x, 1.0, 1.0e-10))
  let r_edge_x = @xrr.reflectivity_point(0.95 * qc_x, air, [], si_xray)
  assert_true(approx(r_edge_x, 1.0, 1.0e-10))
  // High-q asymptotic decay: R(q) -> (q_c / (2 q))^4, so R(2q)/R(q) -> 1/16 = 0.0625
  let q1 = 0.30
  let q2 = 0.60
  let r1 = @xrr.reflectivity_point(q1, air, [], si_xray)
  let r2 = @xrr.reflectivity_point(q2, air, [], si_xray)
  let ratio_x = r2 / r1
  assert_true(approx(ratio_x, 0.0625, 0.002))
  // Compare against analytic Fresnel Born approximation (q_c / (2 q))^4 at q = 0.6 A^-1
  let r_born = {
    let x = qc_x / (2.0 * q2)
    x * x * x * x
  }
  assert_true(((r2 - r_born) / r_born).abs() < 0.01)

  // Silicon Neutron SLD = 2.07e-6 A^-2
  let si_n = @xrr.Layer::substrate("Si_Neutron", 2.07)
  let qc_n = @xrr.critical_qz(2.07)
  assert_true(approx(qc_n, 0.010200, 1.0e-4))
  let r_below_n = @xrr.reflectivity_point(0.6 * qc_n, air, [], si_n)
  assert_true(approx(r_below_n, 1.0, 1.0e-10))
  let rn1 = @xrr.reflectivity_point(0.15, air, [], si_n)
  let rn2 = @xrr.reflectivity_point(0.30, air, [], si_n)
  assert_true(approx(rn2 / rn1, 0.0625, 0.002))
}

///|
test "Crystal structure SLD calculation, optical constants conversion, and angle conversions" {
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
      ),
    ],
  )
  // Neutron SLD of Si: ~2.072e-6 A^-2
  let n_sld = @xrr.neutron_sld_from_structure(si)
  assert_true(approx(n_sld, 2.072, 0.02))
  // X-ray SLD of Si at Cu Ka1: ~20.06e-6 A^-2, imag ~0.46e-6 A^-2
  let (x_re, x_im) = @xrr.xray_sld_from_structure(si, @xrr.CU_KA1_ANGSTROM)
  assert_true(approx(x_re, 20.06, 0.15))
  assert_true(approx(x_im, 0.464, 0.05))

  // Layer::from_optical_constants for Si at Cu Ka1 (delta = 7.58e-6, beta = 1.75e-7)
  let si_opt = @xrr.Layer::from_optical_constants(
    "Si",
    0.0,
    7.58e-6,
    1.75e-7,
    @xrr.CU_KA1_ANGSTROM,
  )
  assert_true(approx(si_opt.sld_real, 20.06, 0.1))
  assert_true(approx(si_opt.sld_imag, 0.463, 0.02))

  // two_theta <-> q_z round-trip
  let q = @xrr.two_theta_to_qz(2.5, @xrr.CU_KA1_ANGSTROM)
  let tt_back = @xrr.qz_to_two_theta(q, @xrr.CU_KA1_ANGSTROM)
  assert_true(approx(tt_back, 2.5, 1.0e-10))
  // Critical angle of Si at Cu Ka1 is ~0.223 deg
  let theta_c = @xrr.critical_angle_deg(20.1, @xrr.CU_KA1_ANGSTROM)
  assert_true(approx(theta_c, 0.2233, 0.002))
}

///|
test "Kiessig fringe spacing Delta q_z = 2*pi/d for 100 A Au film on Si and SLD profile" {
  let air = @xrr.Layer::vacuum()
  // 100 A Au film (X-ray SLD ~124e-6 A^-2) on Si substrate (20.1e-6 A^-2)
  let au = @xrr.Layer::new(
    "Au",
    100.0,
    124.0,
    sld_imag=12.0,
    roughness_angstrom=3.0,
  )
  let si = @xrr.Layer::substrate(
    "Si",
    20.1,
    sld_imag=0.46,
    roughness_angstrom=2.5,
  )

  // Sample well above Au critical edge (q_c(Au) ~ 0.079 A^-1)
  let qz = @xrr.qz_grid(0.15, 0.55, 401)
  let refl = @xrr.simulate_reflectivity(qz, air, [au], si)

  // Find local minima of R(q_z)
  let minima_q : Array[Double] = []
  for i = 1; i < refl.length() - 1; i = i + 1 {
    if refl[i] < refl[i - 1] && refl[i] < refl[i + 1] {
      minima_q.push(qz[i])
    }
  }
  assert_true(minima_q.length() >= 5)
  // Average Kiessig fringe spacing should match 2*pi / 100 A = 0.06283 A^-1
  let mut sum_dq = 0.0
  for i = 1; i < minima_q.length(); i = i + 1 {
    sum_dq += minima_q[i] - minima_q[i - 1]
  }
  let mean_dq = sum_dq / (minima_q.length() - 1).to_double()
  let expected_dq = 2.0 * 3.141592653589793 / 100.0
  // Verify exact refraction-corrected Kiessig spacing Delta(sqrt(q_z^2 - q_c^2)) = 2*pi/d
  let qc_au = @xrr.critical_qz(124.0)
  let mut sum_dq_corr = 0.0
  for i = 1; i < minima_q.length(); i = i + 1 {
    let q_in_prev = (minima_q[i - 1] * minima_q[i - 1] - qc_au * qc_au).sqrt()
    let q_in_curr = (minima_q[i] * minima_q[i] - qc_au * qc_au).sqrt()
    sum_dq_corr += q_in_curr - q_in_prev
  }
  let mean_dq_corr = sum_dq_corr / (minima_q.length() - 1).to_double()
  assert_true(approx(mean_dq_corr, expected_dq, 0.0015))
  // And at high q_z (last two minima well above q_c), raw Delta q_z approaches 2*pi/d
  let high_q_dq = minima_q[minima_q.length() - 1] -
    minima_q[minima_q.length() - 2]
  assert_true(approx(high_q_dq, expected_dq, 0.002))
  assert_true(mean_dq < expected_dq) // refraction compresses low-q Delta q_z = (q_in / q_z) * (2*pi/d) below 2*pi/d

  // Check resolution smearing reduces peak-to-valley contrast of fringes
  let refl_smeared = @xrr.simulate_reflectivity(
    qz,
    air,
    [au],
    si,
    dq_over_q=0.04,
  )
  // Find first minimum index and verify smeared reflectivity is higher (filled-in minimum)
  let mut min_idx = 0
  for i = 1; i < refl.length() - 1; i = i + 1 {
    if refl[i] < refl[i - 1] && refl[i] < refl[i + 1] {
      min_idx = i
      break
    }
  }
  assert_true(refl_smeared[min_idx] > refl[min_idx])

  // Check smooth erf SLD depth profile
  let prof = @xrr.compute_sld_profile(air, [au], si, z_step=1.0)
  assert_eq(prof.z_angstrom.length(), prof.sld_real.length())
  // Deep in air (first point): SLD ~ 0
  assert_true(approx(prof.sld_real[0], 0.0, 0.05))
  // Middle of 100 A Au layer (z ~ 50 A): SLD ~ 124
  let mut mid_sld = 0.0
  for i = 0; i < prof.z_angstrom.length(); i = i + 1 {
    if approx(prof.z_angstrom[i], 50.0, 0.6) {
      mid_sld = prof.sld_real[i]
      break
    }
  }
  assert_true(approx(mid_sld, 124.0, 0.2))
  // Deep in Si substrate (last point): SLD ~ 20.1
  let last = prof.sld_real.length() - 1
  assert_true(approx(prof.sld_real[last], 20.1, 0.05))
}

///|
test "Multilayer XRR fitting recovers TiO2 film thickness, SLD, and roughness on Si" {
  let air = @xrr.Layer::vacuum()
  let true_tio2 = @xrr.Layer::new(
    "TiO2",
    120.0,
    34.0,
    sld_imag=1.2,
    roughness_angstrom=4.5,
  )
  let si = @xrr.Layer::substrate(
    "Si",
    20.1,
    sld_imag=0.46,
    roughness_angstrom=2.0,
  )

  let qz = @xrr.qz_grid(0.01, 0.35, 180)
  let r_obs = @xrr.simulate_reflectivity(
    qz,
    air,
    [true_tio2],
    si,
    background=1.0e-7,
  )

  // Perturbed initial guess
  let init_tio2 = @xrr.Layer::new(
    "TiO2",
    112.0,
    31.0,
    sld_imag=1.2,
    roughness_angstrom=2.0,
  )
  let fit = @xrr.fit_reflectivity(
    qz,
    r_obs,
    air,
    [init_tio2],
    si,
    background=1.0e-7,
    refine_thickness=true,
    refine_sld=true,
    refine_roughness=true,
    log_fit=true,
  )
  assert_true(fit.converged)
  assert_true(fit.rms_log_residual < 1.0e-3)
  assert_true(approx(fit.layers[0].thickness_angstrom, 120.0, 0.1))
  assert_true(approx(fit.layers[0].sld_real, 34.0, 0.1))
  assert_true(approx(fit.layers[0].roughness_angstrom, 4.5, 0.1))
}

///|
test "NRR fitting recovers deuterated polymer / SiO2 bilayer on Si substrate" {
  let air = @xrr.Layer::vacuum()
  // Typical neutron reflectometry bilayer:
  // Top: deuterated polystyrene (dPS), d = 220 A, SLD = 6.35e-6 A^-2, sigma = 6.0 A
  // Bottom: native SiO2, d = 18 A, SLD = 3.47e-6 A^-2, sigma = 3.5 A
  // Substrate: Si, SLD = 2.07e-6 A^-2, sigma = 2.5 A
  let true_dps = @xrr.Layer::new("dPS", 220.0, 6.35, roughness_angstrom=6.0)
  let true_sio2 = @xrr.Layer::new("SiO2", 18.0, 3.47, roughness_angstrom=3.5)
  let si = @xrr.Layer::substrate("Si", 2.07, roughness_angstrom=2.5)

  let qz = @xrr.qz_grid(0.005, 0.20, 160)
  let r_obs = @xrr.simulate_reflectivity(
    qz,
    air,
    [true_dps, true_sio2],
    si,
    background=5.0e-7,
    dq_over_q=0.02,
  )

  // Perturbed initial bilayer guess (within half a Kiessig fringe so LM converges cleanly)
  let init_dps = @xrr.Layer::new("dPS", 214.0, 6.0, roughness_angstrom=4.5)
  let init_sio2 = @xrr.Layer::new("SiO2", 16.0, 3.2, roughness_angstrom=2.5)

  let fit = @xrr.fit_reflectivity(
    qz,
    r_obs,
    air,
    [init_dps, init_sio2],
    si,
    background=5.0e-7,
    dq_over_q=0.02,
    refine_thickness=true,
    refine_sld=true,
    refine_roughness=true,
    log_fit=true,
    max_iterations=250,
    max_evaluations=10000,
  )
  assert_true(fit.converged)
  assert_true(fit.rms_log_residual < 1.0e-3)
  assert_true(approx(fit.layers[0].thickness_angstrom, 220.0, 0.5))
  assert_true(approx(fit.layers[0].sld_real, 6.35, 0.05))
  assert_true(approx(fit.layers[0].roughness_angstrom, 6.0, 0.2))
  assert_true(approx(fit.layers[1].thickness_angstrom, 18.0, 0.5))
  assert_true(approx(fit.layers[1].sld_real, 3.47, 0.08))
  assert_true(approx(fit.layers[1].roughness_angstrom, 3.5, 0.3))
}

///|
test "F-14: Expanded Cu/Mo Ka anomalous table, wavelength awareness, and exact Parratt/Névot-Croce" {
  // 1. Verify Cu Ka anomalous dispersion is populated for major thin-film & substrate elements
  let cuka_elems : Array[String] = [
    "B", "C", "N", "O", "F", "Na", "Mg", "Al", "Si", "P", "S", "Cl", "K", "Ca", "Ti",
    "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "Sr", "Y", "Zr", "Nb",
    "Mo", "Ru", "Pd", "Ag", "In", "Sn", "Sb", "Te", "Ba", "La", "Gd", "Hf", "Ta",
    "W", "Pt", "Au", "Pb", "Bi",
  ]
  for sym in cuka_elems {
    let (fp, fpp) = @xrr.lookup_xray_anomalous(sym, @xrr.CU_KA1_ANGSTROM)
    assert_true(fpp > 0.0)
    assert_true(fp.abs() > 0.0)
  }
  // Check heavy film elements W, Ta, Hf, Gd have strong realistic Cu Ka absorption
  let (fp_w, fpp_w) = @xrr.lookup_xray_anomalous("W", @xrr.CU_KA1_ANGSTROM)
  assert_true(fp_w < -4.0 && fpp_w > 5.0)
  let (fp_gd, fpp_gd) = @xrr.lookup_xray_anomalous("Gd", @xrr.CU_KA1_ANGSTROM)
  assert_true(fp_gd < -6.0 && fpp_gd > 10.0)

  // 2. Wavelength awareness: Mo Ka (0.7093 A) gives distinct dispersion from Cu Ka (1.5406 A)
  let (_, fpp_si_cu) = @xrr.lookup_xray_anomalous("Si", 1.540598)
  let (_, fpp_si_mo) = @xrr.lookup_xray_anomalous("Si", 0.709319)
  assert_true(fpp_si_mo > 0.0 && fpp_si_mo < 0.3 * fpp_si_cu)
  // Explicit anomalous override in xray_sld_from_structure
  let si_st = @crystal.CrystalStructure::new(
    "Si",
    @crystal.Lattice::cubic(5.43095),
    @crystal.SpaceGroup::from_hm("Fd-3m"),
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
      ),
    ],
  )
  let (re_ovr, im_ovr) = @xrr.xray_sld_from_structure(
    si_st,
    1.0,
    anomalous=Map([("Si", (-2.0, 4.0))]),
  )
  // Ratio im / re must equal 4.0 / (14.0 - 2.0) = 1/3 exactly
  assert_true(approx(im_ovr / re_ovr, 4.0 / 12.0, 1.0e-12))

  // 3. Exact analytical complex Airy/Parratt + Névot-Croce formula (no .min(0.0) clamp!)
  // Test a single rough absorbing Au film (40 A, sigma_top=3 A) on rough Si substrate (sigma_sub=4 A)
  // at q_z = 0.02 A^-1 (BELOW both critical edges where Re(k_{z,1} * k_{z,2}) < 0!) and above q_c.
  let pi = 3.14159265358979323846
  let four_pi_1e6 = 4.0 * pi * 1.0e-6
  let air = @xrr.Layer::vacuum()
  let d1 = 40.0
  let rho1 = 124.0
  let beta1 = 12.0
  let sig1 = 3.0
  let rho2 = 20.1
  let beta2 = 0.46
  let sig2 = 4.0
  let au = @xrr.Layer::new(
    "Au",
    d1,
    rho1,
    sld_imag=beta1,
    roughness_angstrom=sig1,
  )
  let si = @xrr.Layer::substrate(
    "Si",
    rho2,
    sld_imag=beta2,
    roughness_angstrom=sig2,
  )
  let c_mul = fn(
    a : (Double, Double),
    b : (Double, Double),
  ) -> (Double, Double) {
    (a.0 * b.0 - a.1 * b.1, a.0 * b.1 + a.1 * b.0)
  }
  let c_div = fn(
    a : (Double, Double),
    b : (Double, Double),
  ) -> (Double, Double) {
    let den = b.0 * b.0 + b.1 * b.1
    ((a.0 * b.0 + a.1 * b.1) / den, (a.1 * b.0 - a.0 * b.1) / den)
  }
  let c_exp = fn(z : (Double, Double)) -> (Double, Double) {
    let e = @math.exp(z.0)
    (e * @math.cos(z.1), e * @math.sin(z.1))
  }
  let c_sqrt = fn(z : (Double, Double)) -> (Double, Double) {
    let r = (z.0 * z.0 + z.1 * z.1).sqrt()
    let u = (0.5 * (r + z.0).max(0.0)).sqrt()
    let v = (0.5 * (r - z.0).max(0.0)).sqrt()
    if z.1 >= 0.0 {
      (u, v)
    } else {
      (-u, v)
    }
  }
  let test_qs : Array[Double] = [0.02, 0.05, 0.08, 0.15, 0.30]
  for qz in test_qs {
    let k0 = (0.5 * qz, 0.0)
    let k0_sq = k0.0 * k0.0
    let k1 = c_sqrt((k0_sq - four_pi_1e6 * rho1, four_pi_1e6 * beta1))
    let k2 = c_sqrt((k0_sq - four_pi_1e6 * rho2, four_pi_1e6 * beta2))
    let r01_f = c_div((k0.0 - k1.0, k0.1 - k1.1), (k0.0 + k1.0, k0.1 + k1.1))
    let r12_f = c_div((k1.0 - k2.0, k1.1 - k2.1), (k1.0 + k2.0, k1.1 + k2.1))
    let p01 = c_mul(k0, k1)
    let p12 = c_mul(k1, k2)
    // Exact Névot-Croce without any .min(0.0) clamp!
    let r01 = c_mul(
      r01_f,
      c_exp((-2.0 * sig1 * sig1 * p01.0, -2.0 * sig1 * sig1 * p01.1)),
    )
    let r12 = c_mul(
      r12_f,
      c_exp((-2.0 * sig2 * sig2 * p12.0, -2.0 * sig2 * sig2 * p12.1)),
    )
    let phase = c_exp((-2.0 * k1.1 * d1, 2.0 * k1.0 * d1))
    let r12p = c_mul(r12, phase)
    let num = (r01.0 + r12p.0, r01.1 + r12p.1)
    let prod = c_mul(r01, r12p)
    let den = (1.0 + prod.0, prod.1)
    let r_tot = c_div(num, den)
    let expected = r_tot.0 * r_tot.0 + r_tot.1 * r_tot.1
    let got = @xrr.reflectivity_point(qz, air, [au], si)
    assert_true(approx(got, expected, 1.0e-12))
  }
}
