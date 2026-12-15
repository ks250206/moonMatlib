///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "Silicon cubic elasticity: VRH, Born stability, directional Young's modulus, compressibility, and Debye temperature" {
  // Textbook Silicon (McSkimin 1953 / Simmons & Wang):
  // C11 = 165.7, C12 = 63.9, C44 = 79.6 GPa, rho = 2.329 g/cm^3, M = 28.085 g/mol
  let si = @mechanics.ElasticTensor::cubic(165.7, 63.9, 79.6)
  assert_true(approx(si.get(0, 0), 165.7, 1.0e-12))
  assert_true(approx(si.get(0, 1), 63.9, 1.0e-12))
  assert_true(approx(si.get(3, 3), 79.6, 1.0e-12))
  assert_true(approx(si.get(0, 3), 0.0, 1.0e-12))
  assert_true(approx(si.get(-1, 0), 0.0, 1.0e-12))

  // Exact cubic stiffness eigenvalues: C44 (x3), C11-C12 (x2), C11+2*C12 (x1)
  let eigs = si.eigenvalues()
  assert_eq(eigs.length(), 6)
  assert_true(approx(eigs[0], 79.6, 1.0e-9))
  assert_true(approx(eigs[1], 79.6, 1.0e-9))
  assert_true(approx(eigs[2], 79.6, 1.0e-9))
  assert_true(approx(eigs[3], 101.8, 1.0e-9))
  assert_true(approx(eigs[4], 101.8, 1.0e-9))
  assert_true(approx(eigs[5], 293.5, 1.0e-9))
  assert_true(si.is_born_stable())

  // Exact compliance S = C^-1 verification: C * S == I_6
  let s = si.compliance()
  for i = 0; i < 6; i = i + 1 {
    for j = 0; j < 6; j = j + 1 {
      let mut dot = 0.0
      for k = 0; k < 6; k = k + 1 {
        dot += si.get(i, k) * s[k * 6 + j]
      }
      let expected = if i == j { 1.0 } else { 0.0 }
      assert_true(approx(dot, expected, 1.0e-11))
    }
  }

  // Exact VRH polycrystalline moduli
  let m = si.polycrystalline_moduli()
  let expected_b = (165.7 + 2.0 * 63.9) / 3.0 // 97.833333... GPa
  let expected_gv = (165.7 - 63.9 + 3.0 * 79.6) / 5.0 // 68.12 GPa
  let expected_gr = 5.0 *
    (165.7 - 63.9) *
    79.6 /
    (4.0 * 79.6 + 3.0 * (165.7 - 63.9)) // 64.9509458... GPa
  let expected_gh = 0.5 * (expected_gv + expected_gr)
  assert_true(approx(m.bulk_voigt_gpa, expected_b, 1.0e-9))
  assert_true(approx(m.bulk_reuss_gpa, expected_b, 1.0e-9))
  assert_true(approx(m.bulk_hill_gpa, expected_b, 1.0e-9))
  assert_true(approx(m.shear_voigt_gpa, expected_gv, 1.0e-9))
  assert_true(approx(m.shear_reuss_gpa, expected_gr, 1.0e-9))
  assert_true(approx(m.shear_hill_gpa, expected_gh, 1.0e-9))
  assert_true(approx(m.zener_anisotropy, 2.0 * 79.6 / (165.7 - 63.9), 1.0e-9))
  assert_true(m.universal_anisotropy > 0.24 && m.universal_anisotropy < 0.25)
  assert_true(m.pugh_ratio < 1.75)
  assert_true(!m.is_ductile_pugh)
  assert_true(m.born_stable)

  // Textbook directional Young's moduli for Silicon
  let e100 = si.directional_young_gpa(@crystal.Vec3::new(1.0, 0.0, 0.0))
  let e110 = si.directional_young_gpa(@crystal.Vec3::new(1.0, 1.0, 0.0))
  let e111 = si.directional_young_gpa(@crystal.Vec3::new(1.0, 1.0, 1.0))
  assert_true(approx(e100, 130.132, 0.05))
  assert_true(approx(e110, 169.101, 0.05))
  assert_true(approx(e111, 187.853, 0.05))

  // Cubic linear compressibility is isotropic: beta = 1000 / (3 B) TPa^-1
  let expected_beta = 1000.0 / (3.0 * expected_b)
  assert_true(
    approx(
      si.directional_compressibility_tpa1(@crystal.Vec3::new(1.0, 0.0, 0.0)),
      expected_beta,
      1.0e-9,
    ),
  )
  assert_true(
    approx(
      si.directional_compressibility_tpa1(@crystal.Vec3::new(1.0, 2.0, 3.0)),
      expected_beta,
      1.0e-9,
    ),
  )

  // Anderson (1963) sound velocities and Debye temperature (~645-649 K for Si)
  let ac = si.acoustic_debye(2.329, 28.085)
  assert_true(ac.v_longitudinal_m_s > ac.v_mean_m_s)
  assert_true(ac.v_mean_m_s > ac.v_transverse_m_s)
  assert_true(approx(ac.debye_temp_k, 648.5, 5.0))

  // Verify acoustic_debye_from_structure with Fd-3m diamond Silicon crystal (origin choice 2: 8a at 1/8,1/8,1/8)
  let sg = @crystal.SpaceGroup::from_hm("Fd-3m")
  let si_struct = @crystal.CrystalStructure::new(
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
  assert_eq(si_struct.num_sites(), 8)
  let ac_struct = si.acoustic_debye_from_structure(si_struct)
  assert_true(approx(ac_struct.debye_temp_k, ac.debye_temp_k, 1.5))
  assert_true(approx(ac_struct.v_longitudinal_m_s, ac.v_longitudinal_m_s, 10.0))

  // 2D polar slice in (001) plane verifies 4-fold symmetry and exact [100]/[110] extrema
  let (angles, youngs) = si.young_polar_slice(
    @crystal.Vec3::new(1.0, 0.0, 0.0),
    @crystal.Vec3::new(0.0, 1.0, 0.0),
    n_angles=360,
  )
  assert_eq(angles.length(), 360)
  assert_eq(youngs.length(), 360)
  assert_true(approx(angles[0], 0.0, 1.0e-12))
  assert_true(approx(angles[45], 45.0, 1.0e-12))
  assert_true(approx(angles[90], 90.0, 1.0e-12))
  assert_true(approx(youngs[0], e100, 1.0e-9))
  assert_true(approx(youngs[45], e110, 1.0e-9))
  assert_true(approx(youngs[90], e100, 1.0e-9))
  assert_true(approx(youngs[135], e110, 1.0e-9))
  assert_true(approx(youngs[180], e100, 1.0e-9))
}

///|
test "Born mechanical stability detects unstable cubic and hexagonal crystals" {
  // Violates C11 - C12 > 0
  let unstable_cubic = @mechanics.ElasticTensor::cubic(50.0, 80.0, 40.0)
  assert_true(!unstable_cubic.is_born_stable())
  let mod_u = unstable_cubic.polycrystalline_moduli()
  assert_true(!mod_u.born_stable)
  let ac_res : Result[@mechanics.AcousticProperties, @mechanics.MechanicsError] = Ok(
    unstable_cubic.acoustic_debye(2.5, 28.0),
  ) catch {
    e => Err(e)
  }
  assert_true(ac_res is Err(@mechanics.MechanicallyUnstable(_)))

  // Singular cubic (C11 == C12)
  let singular_cubic = @mechanics.ElasticTensor::cubic(100.0, 100.0, 50.0)
  assert_true(!singular_cubic.is_born_stable())
  let comp_res : Result[FixedArray[Double], @mechanics.MechanicsError] = Ok(
    singular_cubic.compliance(),
  ) catch {
    e => Err(e)
  }
  assert_true(comp_res is Err(@mechanics.MechanicallyUnstable(_)))

  // Violates C44 > 0
  let neg_shear = @mechanics.ElasticTensor::cubic(150.0, 50.0, -5.0)
  assert_true(!neg_shear.is_born_stable())

  // Hexagonal violating C33 * (C11 + C12) > 2 * C13^2
  let unstable_hex = @mechanics.ElasticTensor::hexagonal(
    60.0, 20.0, 55.0, 60.0, 20.0,
  )
  assert_true(!unstable_hex.is_born_stable())
}

///|
test "Isotropic tensor has zero universal anisotropy, Zener = 1, and direction-independent Young's modulus" {
  let iso = @mechanics.ElasticTensor::isotropic(160.0, 80.0)
  assert_true(iso.is_born_stable())
  let m = iso.polycrystalline_moduli()
  assert_true(approx(m.bulk_voigt_gpa, 160.0, 1.0e-10))
  assert_true(approx(m.bulk_reuss_gpa, 160.0, 1.0e-10))
  assert_true(approx(m.bulk_hill_gpa, 160.0, 1.0e-10))
  assert_true(approx(m.shear_voigt_gpa, 80.0, 1.0e-10))
  assert_true(approx(m.shear_reuss_gpa, 80.0, 1.0e-10))
  assert_true(approx(m.shear_hill_gpa, 80.0, 1.0e-10))
  let expected_e = 9.0 * 160.0 * 80.0 / (3.0 * 160.0 + 80.0)
  let expected_nu = (3.0 * 160.0 - 2.0 * 80.0) / (2.0 * (3.0 * 160.0 + 80.0))
  assert_true(approx(m.young_hill_gpa, expected_e, 1.0e-10))
  assert_true(approx(m.poisson_hill, expected_nu, 1.0e-10))
  assert_true(approx(m.pugh_ratio, 2.0, 1.0e-10))
  assert_true(m.is_ductile_pugh)
  assert_true(approx(m.universal_anisotropy, 0.0, 1.0e-11))
  assert_true(approx(m.zener_anisotropy, 1.0, 1.0e-11))

  // Directional Young's modulus is identical in every direction
  let dirs = [
    @crystal.Vec3::new(1.0, 0.0, 0.0),
    @crystal.Vec3::new(1.0, 1.0, 0.0),
    @crystal.Vec3::new(1.0, 1.0, 1.0),
    @crystal.Vec3::new(2.0, -3.0, 5.0),
  ]
  for d in dirs {
    assert_true(approx(iso.directional_young_gpa(d), expected_e, 1.0e-9))
  }
}

///|
test "Hexagonal Mg and Zn: VRH bounds, universal anisotropy, basal isotropy, and compressibility trace identity" {
  // Mg (Slutsky & Garland 1957): C11=59.4, C12=25.6, C13=21.4, C33=61.6, C44=16.4 GPa
  let mg = @mechanics.ElasticTensor::hexagonal(59.4, 25.6, 21.4, 61.6, 16.4)
  assert_true(mg.is_born_stable())
  assert_true(approx(mg.get(5, 5), 0.5 * (59.4 - 25.6), 1.0e-12))
  let mg_m = mg.polycrystalline_moduli()
  assert_true(mg_m.bulk_voigt_gpa >= mg_m.bulk_reuss_gpa - 1.0e-12)
  assert_true(mg_m.shear_voigt_gpa >= mg_m.shear_reuss_gpa - 1.0e-12)
  assert_true(mg_m.universal_anisotropy > 0.0)
  // Basal plane (0001) of hexagonal crystal must be elastically isotropic
  let (_, basal_e) = mg.young_polar_slice(
    @crystal.Vec3::new(1.0, 0.0, 0.0),
    @crystal.Vec3::new(0.0, 1.0, 0.0),
    n_angles=36,
  )
  for e in basal_e {
    assert_true(approx(e, basal_e[0], 1.0e-9))
  }

  // Zn (Alers & Neighbours 1958): strongly anisotropic hexagonal crystal
  let zn = @mechanics.ElasticTensor::hexagonal(163.7, 36.4, 53.0, 63.5, 38.8)
  assert_true(zn.is_born_stable())
  let zn_m = zn.polycrystalline_moduli()
  assert_true(zn_m.universal_anisotropy > 1.0)
  // Trace of linear compressibility equals Reuss volume compressibility: 2*beta_a + beta_c == 1000 / B_R
  let beta_a = zn.directional_compressibility_tpa1(
    @crystal.Vec3::new(1.0, 0.0, 0.0),
  )
  let beta_b = zn.directional_compressibility_tpa1(
    @crystal.Vec3::new(0.0, 1.0, 0.0),
  )
  let beta_c = zn.directional_compressibility_tpa1(
    @crystal.Vec3::new(0.0, 0.0, 1.0),
  )
  assert_true(approx(beta_a, beta_b, 1.0e-10))
  assert_true(beta_c > 5.0 * beta_a) // c-axis of Zn is famously much softer than basal plane
  assert_true(
    approx(beta_a + beta_b + beta_c, 1000.0 / zn_m.bulk_reuss_gpa, 1.0e-9),
  )
}

///|
test "Tetragonal, orthorhombic, and general triclinic from_matrix tensors" {
  // Rutile TiO2 (tetragonal 4/mmm): C11=268, C12=175, C13=147, C33=484, C44=124, C66=190 GPa
  let tio2 = @mechanics.ElasticTensor::tetragonal_high(
    268.0, 175.0, 147.0, 484.0, 124.0, 190.0,
  )
  assert_true(tio2.is_born_stable())
  let tio2_m = tio2.polycrystalline_moduli()
  assert_true(tio2_m.bulk_hill_gpa > 200.0 && tio2_m.bulk_hill_gpa < 230.0)
  assert_true(tio2_m.universal_anisotropy > 0.5)

  // Forsterite Mg2SiO4 (orthorhombic): C11=329, C22=200, C33=236, C12=66, C13=68, C23=73, C44=67, C55=81, C66=81
  let fo = @mechanics.ElasticTensor::orthorhombic(
    329.0, 200.0, 236.0, 66.0, 68.0, 73.0, 67.0, 81.0, 81.0,
  )
  assert_true(fo.is_born_stable())
  let fo_m = fo.polycrystalline_moduli()
  assert_true(fo_m.bulk_hill_gpa > 120.0 && fo_m.bulk_hill_gpa < 135.0)
  assert_true(fo_m.shear_hill_gpa > 75.0 && fo_m.shear_hill_gpa < 86.0)

  // General symmetric triclinic tensor with non-zero shear-normal couplings (tests 1/2 and 1/4 Voigt factors)
  let mat : Array[Array[Double]] = [
    [220.0, 65.0, 60.0, 8.0, -5.0, 10.0],
    [65.0, 195.0, 58.0, -6.0, 4.0, 7.0],
    [60.0, 58.0, 240.0, 5.0, 9.0, -4.0],
    [8.0, -6.0, 5.0, 72.0, 3.0, -2.0],
    [-5.0, 4.0, 9.0, 3.0, 68.0, 4.0],
    [10.0, 7.0, -4.0, -2.0, 4.0, 75.0],
  ]
  let tri = @mechanics.ElasticTensor::from_matrix(mat)
  assert_true(tri.is_born_stable())
  let s = tri.compliance()
  // Cross-check directional Young's modulus against compact Voigt uniaxial stress vector v(n)^T S v(n)
  let dir = @crystal.Vec3::new(0.4, -0.7, 0.5916079783099616)
  let n = dir.scale(1.0 / dir.norm())
  let v : FixedArray[Double] = [
    n.x * n.x,
    n.y * n.y,
    n.z * n.z,
    n.y * n.z,
    n.x * n.z,
    n.x * n.y,
  ]
  let mut inv_e_ref = 0.0
  for i = 0; i < 6; i = i + 1 {
    for j = 0; j < 6; j = j + 1 {
      inv_e_ref += v[i] * s[i * 6 + j] * v[j]
    }
  }
  assert_true(approx(tri.directional_young_gpa(dir), 1.0 / inv_e_ref, 1.0e-10))

  // Validation errors for from_matrix and isotropic
  let bad_asym : Array[Array[Double]] = [
    [100.0, 50.0, 0.0, 0.0, 0.0, 0.0],
    [51.0, 100.0, 0.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 100.0, 0.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 50.0, 0.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 50.0, 0.0],
    [0.0, 0.0, 0.0, 0.0, 0.0, 50.0],
  ]
  let r_asym : Result[@mechanics.ElasticTensor, @mechanics.MechanicsError] = Ok(
    @mechanics.ElasticTensor::from_matrix(bad_asym),
  ) catch {
    e => Err(e)
  }
  assert_true(r_asym is Err(@mechanics.InvalidTensor(_)))
  let r_dim : Result[@mechanics.ElasticTensor, @mechanics.MechanicsError] = Ok(
    @mechanics.ElasticTensor::from_matrix([[1.0]]),
  ) catch {
    e => Err(e)
  }
  assert_true(r_dim is Err(@mechanics.InvalidTensor(_)))
  let r_iso : Result[@mechanics.ElasticTensor, @mechanics.MechanicsError] = Ok(
    @mechanics.ElasticTensor::isotropic(-10.0, 50.0),
  ) catch {
    e => Err(e)
  }
  assert_true(r_iso is Err(@mechanics.InvalidParameter(_)))
  let r_zero_dir : Result[Double, @mechanics.MechanicsError] = Ok(
    tri.directional_young_gpa(@crystal.Vec3::zero()),
  ) catch {
    e => Err(e)
  }
  assert_true(r_zero_dir is Err(@mechanics.InvalidParameter(_)))
  let r_collinear : Result[
    (Array[Double], Array[Double]),
    @mechanics.MechanicsError,
  ] = Ok(
    tri.young_polar_slice(
      @crystal.Vec3::new(1.0, 0.0, 0.0),
      @crystal.Vec3::new(2.0, 0.0, 0.0),
    ),
  ) catch {
    e => Err(e)
  }
  assert_true(r_collinear is Err(@mechanics.InvalidParameter(_)))
}

///|
test "Elastic-Hollomon tensile curve: exact E, offset yield, Considere UTS, toughness, and Hollomon (K, n)" {
  // Construct exact elastic-Hollomon material:
  // E = 210 GPa (210000 MPa), Hollomon K = 900 MPa, n = 0.22.
  // Intersection of elastic line (sigma = E * eps) and Hollomon (sigma = K * eps^n):
  // eps_p0 = (K / E)^(1 / (1 - n))
  let e_mpa = 210000.0
  let k_mpa = 900.0
  let n_exp = 0.22
  let eps_join = @math.pow(k_mpa / e_mpa, 1.0 / (1.0 - n_exp)) // ~0.0009098

  let eng_strain : Array[Double] = []
  let eng_stress : Array[Double] = []

  // Elastic points up to eps_join (25 points)
  for i = 0; i <= 24; i = i + 1 {
    let eps = eps_join * i.to_double() / 24.0
    eng_strain.push(eps)
    eng_stress.push(e_mpa * eps)
  }

  // Uniform plastic region following exact true Hollomon sigma_t = K * eps_t^n
  // Considere instability occurs at true strain eps_t = n = 0.22 -> eps_e = exp(0.22) - 1 = 0.2460767
  let eps_e_uts = @math.exp(n_exp) - 1.0
  for i = 1; i <= 100; i = i + 1 {
    let eps_e = eps_join + (eps_e_uts - eps_join) * i.to_double() / 100.0
    let eps_t = @math.ln(1.0 + eps_e)
    let sig_t = k_mpa * @math.pow(eps_t, n_exp)
    let sig_e = sig_t / (1.0 + eps_e)
    eng_strain.push(eps_e)
    eng_stress.push(sig_e)
  }

  // Post-necking softening to fracture at strain 0.32
  let uts_expected = k_mpa * @math.pow(n_exp, n_exp) / @math.exp(n_exp)
  for i = 1; i <= 20; i = i + 1 {
    let frac = i.to_double() / 20.0
    let eps_e = eps_e_uts + (0.32 - eps_e_uts) * frac
    let sig_e = uts_expected * (1.0 - 0.15 * frac * frac)
    eng_strain.push(eps_e)
    eng_stress.push(sig_e)
  }

  let curve = @mechanics.StressStrainCurve::new(eng_strain, eng_stress)
  let props = @mechanics.analyze_tensile(curve)

  assert_true(approx(props.young_modulus_gpa, 210.0, 1.0e-6))
  assert_true(approx(props.elastic_r_squared, 1.0, 1.0e-9))
  // Verify exact 0.2% offset line relation: sigma_y == E * (eps_y - 0.002)
  assert_true(
    approx(
      props.yield_strength_02_mpa,
      e_mpa * (props.yield_strain - 0.002),
      1.0e-6,
    ),
  )
  assert_true(approx(props.uts_mpa, uts_expected, 0.2))
  assert_true(approx(props.uniform_elongation, eps_e_uts, 0.005))
  assert_true(approx(props.fracture_elongation, 0.32, 1.0e-12))
  assert_true(props.resilience_mj_m3 > 0.0)
  assert_true(props.toughness_mj_m3 > props.resilience_mj_m3)
  assert_true(props.toughness_mj_m3 > 120.0 && props.toughness_mj_m3 < 170.0)

  // Convert to true stress-strain and fit Hollomon in uniform plastic region
  let true_curve = @mechanics.engineering_to_true(curve)
  let holl = @mechanics.fit_hollomon(true_curve, 0.02, 0.20)
  assert_true(approx(holl.strength_coeff_k_mpa, k_mpa, 1.0e-6))
  assert_true(approx(holl.hardening_exponent_n, n_exp, 1.0e-8))
  assert_true(approx(holl.r_squared, 1.0, 1.0e-10))
}

///|
test "Ramberg-Osgood smooth elastic-plastic steel curve recovers exact E and sigma_0.2" {
  // Ramberg-Osgood: eps(sigma) = sigma / E + 0.002 * (sigma / sigma_02)^m
  // Exact 0.2% offset yield strength is sigma_02 = 400 MPa at eps_y = 400/200000 + 0.002 = 0.004!
  let e_mpa = 200000.0
  let sigma_02 = 400.0
  let m_exp = 12.0
  let strain : Array[Double] = []
  let stress : Array[Double] = []
  for i = 0; i <= 120; i = i + 1 {
    let sig = 520.0 * i.to_double() / 120.0
    let eps = sig / e_mpa + 0.002 * @math.pow(sig / sigma_02, m_exp)
    strain.push(eps)
    stress.push(sig)
  }
  let curve = @mechanics.StressStrainCurve::new(strain, stress)
  let props_auto = @mechanics.analyze_tensile(curve)
  assert_true(approx(props_auto.young_modulus_gpa, 200.0, 0.5))
  assert_true(props_auto.elastic_r_squared > 0.999)
  assert_true(approx(props_auto.yield_strength_02_mpa, 400.0, 0.5))
  assert_true(approx(props_auto.yield_strain, 0.004, 0.0001))
  assert_true(approx(props_auto.uts_mpa, 520.0, 1.0e-9))

  // Explicit elastic_max_strain yields even tighter E and sigma_0.2
  let props_exp = @mechanics.analyze_tensile(curve, elastic_max_strain=0.001)
  assert_true(approx(props_exp.young_modulus_gpa, 200.0, 0.05))
  assert_true(approx(props_exp.yield_strength_02_mpa, 400.0, 0.1))
}

///|
test "Tensile error handling on invalid curves and parameters" {
  let r_mismatch : Result[
    @mechanics.StressStrainCurve,
    @mechanics.MechanicsError,
  ] = Ok(@mechanics.StressStrainCurve::new([0.0, 0.1], [0.0])) catch {
    e => Err(e)
  }
  assert_true(r_mismatch is Err(@mechanics.InvalidCurve(_)))
  let r_short : Result[@mechanics.StressStrainCurve, @mechanics.MechanicsError] = Ok(
    @mechanics.StressStrainCurve::new([0.0], [0.0]),
  ) catch {
    e => Err(e)
  }
  assert_true(r_short is Err(@mechanics.InvalidCurve(_)))

  // Strain <= -1 cannot convert to true strain
  let neg_curve = @mechanics.StressStrainCurve::new([-1.0, 0.0], [-100.0, 0.0])
  let r_true : Result[@mechanics.StressStrainCurve, @mechanics.MechanicsError] = Ok(
    @mechanics.engineering_to_true(neg_curve),
  ) catch {
    e => Err(e)
  }
  assert_true(r_true is Err(@mechanics.InvalidCurve(_)))

  // Purely elastic short curve never crosses 0.2% offset line
  let brittle = @mechanics.StressStrainCurve::new([0.0, 0.0005, 0.001], [
    0.0, 100.0, 200.0,
  ])
  let r_brittle : Result[
    @mechanics.TensileProperties,
    @mechanics.MechanicsError,
  ] = Ok(@mechanics.analyze_tensile(brittle)) catch { e => Err(e) }
  assert_true(r_brittle is Err(@mechanics.InvalidCurve(_)))

  // Decreasing strain rejected
  let non_mono = @mechanics.StressStrainCurve::new([0.0, 0.01, 0.005, 0.02], [
    0.0, 200.0, 150.0, 250.0,
  ])
  let r_mono : Result[@mechanics.TensileProperties, @mechanics.MechanicsError] = Ok(
    @mechanics.analyze_tensile(non_mono),
  ) catch {
    e => Err(e)
  }
  assert_true(r_mono is Err(@mechanics.InvalidCurve(_)))

  // Invalid Hollomon bounds
  let valid_t = @mechanics.StressStrainCurve::new([0.01, 0.05, 0.10], [
    300.0, 450.0, 540.0,
  ])
  let r_h1 : Result[@mechanics.HollomonResult, @mechanics.MechanicsError] = Ok(
    @mechanics.fit_hollomon(valid_t, 0.10, 0.05),
  ) catch {
    e => Err(e)
  }
  assert_true(r_h1 is Err(@mechanics.InvalidParameter(_)))
  let r_h2 : Result[@mechanics.HollomonResult, @mechanics.MechanicsError] = Ok(
    @mechanics.fit_hollomon(valid_t, -0.01, 0.05),
  ) catch {
    e => Err(e)
  }
  assert_true(r_h2 is Err(@mechanics.InvalidParameter(_)))
}

///|
test "Directional shear modulus, Young's modulus extrema, monoclinic tensor, and Vickers hardness" {
  // 1. Cubic Silicon exact directional shear moduli & Young's modulus extrema
  let si = @mechanics.ElasticTensor::cubic(165.7, 63.9, 79.6)
  let g_100_010 = si.directional_shear_gpa(
    @crystal.Vec3::new(1.0, 0.0, 0.0),
    @crystal.Vec3::new(0.0, 1.0, 0.0),
  )
  let g_110_1m10 = si.directional_shear_gpa(
    @crystal.Vec3::new(1.0, 1.0, 0.0),
    @crystal.Vec3::new(1.0, -1.0, 0.0),
  )
  assert_true(approx(g_100_010, 79.6, 1.0e-9))
  assert_true(approx(g_110_1m10, 50.9, 1.0e-9))
  // Symmetry G(n, m) == G(m, n)
  let g_swap = si.directional_shear_gpa(
    @crystal.Vec3::new(1.0, -1.0, 0.0),
    @crystal.Vec3::new(1.0, 1.0, 0.0),
  )
  assert_true(approx(g_swap, 50.9, 1.0e-9))

  // Non-orthogonal and collinear directions raise InvalidParameter
  let r_non_orth : Result[Double, @mechanics.MechanicsError] = Ok(
    si.directional_shear_gpa(
      @crystal.Vec3::new(1.0, 0.0, 0.0),
      @crystal.Vec3::new(1.0, 1.0, 0.0),
    ),
  ) catch {
    e => Err(e)
  }
  assert_true(r_non_orth is Err(@mechanics.InvalidParameter(_)))
  let r_collinear_g : Result[Double, @mechanics.MechanicsError] = Ok(
    si.directional_shear_gpa(
      @crystal.Vec3::new(1.0, 1.0, 0.0),
      @crystal.Vec3::new(2.0, 2.0, 0.0),
    ),
  ) catch {
    e => Err(e)
  }
  assert_true(r_collinear_g is Err(@mechanics.InvalidParameter(_)))

  // Isotropic tensor has direction-independent G(n, m) == G
  let iso = @mechanics.ElasticTensor::isotropic(160.0, 80.0)
  assert_true(
    approx(
      iso.directional_shear_gpa(
        @crystal.Vec3::new(1.0, 0.0, 0.0),
        @crystal.Vec3::new(0.0, 1.0, 0.0),
      ),
      80.0,
      1.0e-9,
    ),
  )
  assert_true(
    approx(
      iso.directional_shear_gpa(
        @crystal.Vec3::new(1.0, 2.0, -1.0),
        @crystal.Vec3::new(1.0, -1.0, -1.0),
      ),
      80.0,
      1.0e-9,
    ),
  )

  // Young's modulus extrema for Silicon: min along <100> (~130.132 GPa), max along <111> (~187.853 GPa)
  let ext_si = si.young_extrema_gpa(n_samples=1000)
  assert_true(approx(ext_si.e_min_gpa, 130.132, 0.01))
  assert_true(approx(ext_si.e_max_gpa, 187.853, 0.01))
  assert_true(approx(ext_si.dir_min.norm(), 1.0, 1.0e-12))
  assert_true(approx(ext_si.dir_max.norm(), 1.0, 1.0e-12))
  // dir_min is a <100> axis (one component has |c| == 1)
  let ax = ext_si.dir_min.x.abs()
  let ay = ext_si.dir_min.y.abs()
  let az = ext_si.dir_min.z.abs()
  let max_xy = if ax > ay { ax } else { ay }
  let max_comp_min = if max_xy > az { max_xy } else { az }
  assert_true(approx(max_comp_min, 1.0, 1.0e-9))
  // dir_max is a <111> axis (|x| == |y| == |z| == 1/sqrt(3))
  let inv_s3 = 1.0 / 3.0.sqrt()
  assert_true(approx(ext_si.dir_max.x.abs(), inv_s3, 1.0e-9))
  assert_true(approx(ext_si.dir_max.y.abs(), inv_s3, 1.0e-9))
  assert_true(approx(ext_si.dir_max.z.abs(), inv_s3, 1.0e-9))
  assert_true(
    approx(
      ext_si.anisotropy_ratio,
      ext_si.e_max_gpa / ext_si.e_min_gpa,
      1.0e-12,
    ),
  )

  // Isotropic extrema have anisotropy_ratio == 1.0
  let ext_iso = iso.young_extrema_gpa(n_samples=200)
  assert_true(approx(ext_iso.anisotropy_ratio, 1.0, 1.0e-10))
  let r_bad_samples : Result[@mechanics.YoungExtrema, @mechanics.MechanicsError] = Ok(
    si.young_extrema_gpa(n_samples=0),
  ) catch {
    e => Err(e)
  }
  assert_true(r_bad_samples is Err(@mechanics.InvalidParameter(_)))

  // 2. Monoclinic b-unique tensor: Diopside CaMgSi2O6 (Levien et al. 1979, GPa)
  // 13 independent constants: C11=223, C22=171, C33=235, C12=77, C13=81, C23=57,
  // C44=74, C55=67, C66=66, C15=17, C25=7, C35=43, C46=7.3
  let diopside = @mechanics.ElasticTensor::monoclinic(
    223.0, 171.0, 235.0, 77.0, 81.0, 57.0, 74.0, 67.0, 66.0, 17.0, 7.0, 43.0, 7.3,
  )
  assert_true(approx(diopside.get(0, 4), 17.0, 1.0e-12))
  assert_true(approx(diopside.get(4, 0), 17.0, 1.0e-12))
  assert_true(approx(diopside.get(1, 4), 7.0, 1.0e-12))
  assert_true(approx(diopside.get(4, 1), 7.0, 1.0e-12))
  assert_true(approx(diopside.get(2, 4), 43.0, 1.0e-12))
  assert_true(approx(diopside.get(4, 2), 43.0, 1.0e-12))
  assert_true(approx(diopside.get(3, 5), 7.3, 1.0e-12))
  assert_true(approx(diopside.get(5, 3), 7.3, 1.0e-12))
  assert_true(approx(diopside.get(0, 3), 0.0, 1.0e-12))
  assert_true(approx(diopside.get(0, 5), 0.0, 1.0e-12))
  assert_true(diopside.is_born_stable())
  let m_diop = diopside.polycrystalline_moduli()
  assert_true(m_diop.bulk_voigt_gpa >= m_diop.bulk_reuss_gpa - 1.0e-12)
  assert_true(m_diop.shear_voigt_gpa >= m_diop.shear_reuss_gpa - 1.0e-12)
  assert_true(m_diop.bulk_hill_gpa > 105.0 && m_diop.bulk_hill_gpa < 120.0)
  assert_true(m_diop.shear_hill_gpa > 60.0 && m_diop.shear_hill_gpa < 75.0)
  // Monoclinic C15/C35 coupling breaks [101] vs [10-1] Young's modulus equivalence!
  let e_101 = diopside.directional_young_gpa(@crystal.Vec3::new(1.0, 0.0, 1.0))
  let e_10m1 = diopside.directional_young_gpa(
    @crystal.Vec3::new(1.0, 0.0, -1.0),
  )
  assert_true((e_101 - e_10m1).abs() > 10.0)
  let ext_diop = diopside.young_extrema_gpa(n_samples=600)
  assert_true(ext_diop.e_max_gpa >= e_101 - 1.0e-9)
  assert_true(ext_diop.e_min_gpa <= e_10m1 + 1.0e-9)
  assert_true(ext_diop.anisotropy_ratio > 1.3)

  // 3. Vickers hardness (Chen 2011 & Tian 2012) for Diamond, Silicon, and soft ductile Au
  // Diamond (McSkimin & Andreatch 1972): C11=1079, C12=124, C44=578 GPa -> H_V ~ 95-98 GPa
  let diamond = @mechanics.ElasticTensor::cubic(1079.0, 124.0, 578.0)
  let hv_dia = diamond.polycrystalline_moduli().vickers_hardness_gpa()
  assert_true(hv_dia.pugh_k > 1.15 && hv_dia.pugh_k < 1.25)
  assert_true(hv_dia.chen_gpa > 92.0 && hv_dia.chen_gpa < 100.0)
  assert_true(hv_dia.tian_gpa > 94.0 && hv_dia.tian_gpa < 102.0)

  // Silicon: experimental H_V ~ 10-12 GPa
  let m_si = si.polycrystalline_moduli()
  let hv_si = m_si.vickers_hardness_gpa()
  assert_true(
    approx(hv_si.pugh_k, m_si.shear_hill_gpa / m_si.bulk_hill_gpa, 1.0e-12),
  )
  assert_true(hv_si.chen_gpa > 10.5 && hv_si.chen_gpa < 13.0)
  assert_true(hv_si.tian_gpa > 10.5 && hv_si.tian_gpa < 13.0)

  // Soft ductile metal (Au: B ~ 170 GPa, G ~ 27 GPa): Chen clamps at 0, Tian stays positive
  let au = @mechanics.ElasticTensor::isotropic(170.0, 27.0)
  let hv_au = au.polycrystalline_moduli().vickers_hardness_gpa()
  assert_true(approx(hv_au.chen_gpa, 0.0, 1.0e-12))
  assert_true(hv_au.tian_gpa > 0.5 && hv_au.tian_gpa < 2.5)
}

///|
test "Young's modulus extrema local refinement matches exact analytical cubic (Cu, Fe) and oblique hexagonal (Zn, Mg) extrema" {
  // 1. Cubic Cu (Overton & Gaffney 1955): C11=168.4, C12=121.4, C44=75.4 GPa
  //    Exact Voigt compliance closed-form extrema: E_min = E_<100> = 1/S11,
  //    E_max = E_<111> = 1 / (S11 - 2/3 * (S11 - S12 - S44/2)).
  let cu_c11 = 168.4
  let cu_c12 = 121.4
  let cu_c44 = 75.4
  let cu_s11 = (cu_c11 + cu_c12) / ((cu_c11 - cu_c12) * (cu_c11 + 2.0 * cu_c12))
  let cu_s12 = -cu_c12 / ((cu_c11 - cu_c12) * (cu_c11 + 2.0 * cu_c12))
  let cu_s44 = 1.0 / cu_c44
  let cu_emin_exact = 1.0 / cu_s11
  let cu_emax_exact = 1.0 /
    (cu_s11 - 2.0 / 3.0 * (cu_s11 - cu_s12 - 0.5 * cu_s44))
  let cu = @mechanics.ElasticTensor::cubic(cu_c11, cu_c12, cu_c44)
  let ext_cu = cu.young_extrema_gpa(n_samples=64)
  assert_true(approx(ext_cu.e_min_gpa, cu_emin_exact, 1.0e-4))
  assert_true(approx(ext_cu.e_max_gpa, cu_emax_exact, 1.0e-4))
  assert_true(approx(ext_cu.dir_min.norm(), 1.0, 1.0e-12))
  assert_true(approx(ext_cu.dir_max.norm(), 1.0, 1.0e-12))

  // 2. Cubic Fe (Rayne & Chandrasekhar 1961): C11=231.4, C12=134.7, C44=116.4 GPa
  let fe_c11 = 231.4
  let fe_c12 = 134.7
  let fe_c44 = 116.4
  let fe_s11 = (fe_c11 + fe_c12) / ((fe_c11 - fe_c12) * (fe_c11 + 2.0 * fe_c12))
  let fe_s12 = -fe_c12 / ((fe_c11 - fe_c12) * (fe_c11 + 2.0 * fe_c12))
  let fe_s44 = 1.0 / fe_c44
  let fe_emin_exact = 1.0 / fe_s11
  let fe_emax_exact = 1.0 /
    (fe_s11 - 2.0 / 3.0 * (fe_s11 - fe_s12 - 0.5 * fe_s44))
  let fe = @mechanics.ElasticTensor::cubic(fe_c11, fe_c12, fe_c44)
  let ext_fe = fe.young_extrema_gpa(n_samples=64)
  assert_true(approx(ext_fe.e_min_gpa, fe_emin_exact, 1.0e-4))
  assert_true(approx(ext_fe.e_max_gpa, fe_emax_exact, 1.0e-4))

  // 3. Oblique off-axis extrema in hexagonal Zn & Mg (tests 2D tangent-plane local refinement!)
  //    For hexagonal crystals: 1/E(u) = A*u^2 + B*u + S11 with u = cos^2(theta),
  //    exact interior extremum at u* = -B / (2*A) when 0 < u* < 1.
  //    Zn has off-axis E_max at theta* = 70.078 deg; Mg has off-axis E_min at theta* = 51.862 deg.
  let zn = @mechanics.ElasticTensor::hexagonal(163.7, 36.4, 53.0, 63.5, 38.8)
  let s_zn = zn.compliance()
  let a_zn = s_zn[0] + s_zn[14] - 2.0 * s_zn[2] - s_zn[21]
  let b_zn = 2.0 * s_zn[2] + s_zn[21] - 2.0 * s_zn[0]
  let u_zn = -b_zn / (2.0 * a_zn)
  let zn_emax_exact = 1.0 / (a_zn * u_zn * u_zn + b_zn * u_zn + s_zn[0])
  let zn_emin_exact = 1.0 / s_zn[14]
  let ext_zn = zn.young_extrema_gpa(n_samples=64)
  assert_true(approx(ext_zn.e_min_gpa, zn_emin_exact, 1.0e-7))
  assert_true(approx(ext_zn.e_max_gpa, zn_emax_exact, 1.0e-7))
  assert_true(approx(ext_zn.dir_max.z * ext_zn.dir_max.z, u_zn, 1.0e-7))

  let mg = @mechanics.ElasticTensor::hexagonal(59.4, 25.6, 21.4, 61.6, 16.4)
  let s_mg = mg.compliance()
  let a_mg = s_mg[0] + s_mg[14] - 2.0 * s_mg[2] - s_mg[21]
  let b_mg = 2.0 * s_mg[2] + s_mg[21] - 2.0 * s_mg[0]
  let u_mg = -b_mg / (2.0 * a_mg)
  let mg_emin_exact = 1.0 / (a_mg * u_mg * u_mg + b_mg * u_mg + s_mg[0])
  let mg_emax_exact = 1.0 / s_mg[14]
  let ext_mg = mg.young_extrema_gpa(n_samples=64)
  assert_true(approx(ext_mg.e_min_gpa, mg_emin_exact, 1.0e-7))
  assert_true(approx(ext_mg.e_max_gpa, mg_emax_exact, 1.0e-7))
  assert_true(approx(ext_mg.dir_min.z * ext_mg.dir_min.z, u_mg, 1.0e-7))
}

///|
test "auto_fit_elastic_region O(n) on 2000-point synthetic elasto-plastic curve recovers exact E and elastic limit" {
  let e_gpa = 210.0
  let e_mpa = e_gpa * 1000.0
  let k_mpa = 900.0
  let n_exp = 0.22
  let eps_join = @math.pow(k_mpa / e_mpa, 1.0 / (1.0 - n_exp))
  let eps_e_uts = @math.exp(n_exp) - 1.0
  let uts_expected = k_mpa * @math.pow(n_exp, n_exp) / @math.exp(n_exp)

  let n_elastic = 800
  let n_plastic = 1000
  let n_neck = 200
  let strain : Array[Double] = Array(capacity=2000)
  let stress : Array[Double] = Array(capacity=2000)

  for i = 0; i < n_elastic; i = i + 1 {
    let eps = eps_join * i.to_double() / (n_elastic - 1).to_double()
    strain.push(eps)
    stress.push(e_mpa * eps)
  }
  for i = 1; i <= n_plastic; i = i + 1 {
    let eps_e = eps_join +
      (eps_e_uts - eps_join) * i.to_double() / n_plastic.to_double()
    let eps_t = @math.ln(1.0 + eps_e)
    let sig_t = k_mpa * @math.pow(eps_t, n_exp)
    strain.push(eps_e)
    stress.push(sig_t / (1.0 + eps_e))
  }
  for i = 1; i <= n_neck; i = i + 1 {
    let frac = i.to_double() / n_neck.to_double()
    let eps_e = eps_e_uts + (0.32 - eps_e_uts) * frac
    let sig_e = uts_expected * (1.0 - 0.15 * frac * frac)
    strain.push(eps_e)
    stress.push(sig_e)
  }
  assert_eq(strain.length(), 2000)

  let curve = @mechanics.StressStrainCurve::new(strain, stress)
  let props = @mechanics.analyze_tensile(curve)
  // Relative error on Young's modulus < 1e-6 (exact to ~1e-12)
  assert_true((props.young_modulus_gpa - e_gpa).abs() / e_gpa < 1.0e-6)
  assert_true(approx(props.elastic_r_squared, 1.0, 1.0e-12))
  // Exact 0.2% offset yield line relation and elastic limit bounds
  assert_true(props.yield_strain > eps_join)
  assert_true(
    approx(
      props.yield_strength_02_mpa,
      e_mpa * (props.yield_strain - 0.002),
      1.0e-6,
    ),
  )
  assert_true(approx(props.uts_mpa, uts_expected, 0.05))
  assert_true(approx(props.fracture_elongation, 0.32, 1.0e-12))
}
