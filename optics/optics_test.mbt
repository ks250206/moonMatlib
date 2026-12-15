///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "Unit conversions, Beer-Lambert absorbance, and Kubelka-Munk" {
  // Exact SI 2019 hc / e = 1239.8419843320026 eV*nm
  let e500 = @optics.wavelength_nm_to_ev(500.0)
  assert_true(approx(e500, @optics.HC_EV_NM / 500.0, 1.0e-12))
  let wl_back = @optics.ev_to_wavelength_nm(e500)
  assert_true(approx(wl_back, 500.0, 1.0e-12))

  // Transmittance -> absorbance: T = 1.0 -> A = 0, T = 0.1 -> A = 1, T = 0.01 -> A = 2
  assert_true(approx(@optics.transmittance_to_absorbance(1.0), 0.0, 1.0e-14))
  assert_true(approx(@optics.transmittance_to_absorbance(0.1), 1.0, 1.0e-14))
  assert_true(approx(@optics.transmittance_to_absorbance(0.01), 2.0, 1.0e-14))

  // Beer-Lambert: alpha = ln(10) * A / d
  // For T = exp(-1) = 0.36787944117144233 and d = 1 cm, alpha must equal 1.0 cm^-1
  let a_e = @optics.transmittance_to_absorbance(@math.exp(-1.0))
  let alpha = @optics.absorption_coeff_cm1(a_e, 1.0)
  assert_true(approx(alpha, 1.0, 1.0e-13))

  // Kubelka-Munk: F(R) = (1 - R)^2 / (2 R)
  let km = @optics.kubelka_munk([1.0, 0.5, 0.25, 0.1])
  assert_true(approx(km[0], 0.0, 1.0e-15))
  assert_true(approx(km[1], 0.25, 1.0e-15))
  assert_true(approx(km[2], 1.125, 1.0e-15))
  assert_true(approx(km[3], 4.05, 1.0e-15))

  // Invalid inputs raise OpticsError
  let mut caught = false
  try {
    let _ = @optics.wavelength_nm_to_ev(0.0)
  } catch {
    @optics.InvalidParameter(_) => caught = true
    _ => ()
  }
  assert_true(caught)

  caught = false
  try {
    let _ = @optics.kubelka_munk([0.5, 1.2])
  } catch {
    @optics.InvalidSpectrum(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "Tauc direct (Eg = 3.20 eV) and indirect (Eg = 1.12 eV) bandgap recovery" {
  // 1. Direct allowed semiconductor (e.g. ZnO/TiO2): Eg = 3.20 eV
  //    (alpha * E)^2 = B^2 * (E - Eg) => alpha(E) = B * sqrt(E - Eg) / E for E > Eg
  let n = 160
  let eg_direct = 3.20
  let b_direct = 150.0
  let es_dir = Array::make(n, 0.0)
  let alphas_dir = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let e = 2.0 + 2.5 * i.to_double() / (n - 1).to_double()
    es_dir[i] = e
    if e > eg_direct {
      alphas_dir[i] = b_direct * (e - eg_direct).sqrt() / e
    } else {
      alphas_dir[i] = 0.0
    }
  }
  // Auto-window detection
  let res_dir_auto = @optics.fit_tauc_bandgap(
    es_dir,
    alphas_dir,
    transition=DirectAllowed,
  )
  assert_true(approx(res_dir_auto.bandgap_ev, eg_direct, 1.0e-9))
  assert_true(res_dir_auto.r_squared > 0.999999999)
  assert_true(res_dir_auto.bandgap_esd_ev < 1.0e-9)

  // Explicit window with small deterministic perturbation to test delta-method ESD > 0
  let alphas_noisy = alphas_dir.copy()
  for i = 0; i < n; i = i + 1 {
    if es_dir[i] > eg_direct + 0.05 {
      let jitter = if i % 2 == 0 { 0.3 } else { -0.3 }
      alphas_noisy[i] += jitter
    }
  }
  let res_dir_noisy = @optics.fit_tauc_bandgap(
    es_dir,
    alphas_noisy,
    transition=DirectAllowed,
    e_min_ev=3.35,
    e_max_ev=4.30,
  )
  assert_true(approx(res_dir_noisy.bandgap_ev, eg_direct, 0.01))
  assert_true(res_dir_noisy.bandgap_esd_ev > 0.0)
  assert_true(res_dir_noisy.bandgap_esd_ev < 0.02)

  // 2. Indirect allowed semiconductor (e.g. crystalline Si): Eg = 1.12 eV
  //    (alpha * E)^(1/2) = B * (E - Eg) => alpha(E) = B^2 * (E - Eg)^2 / E for E > Eg
  let eg_indirect = 1.12
  let b_indirect = 80.0
  let es_ind = Array::make(n, 0.0)
  let alphas_ind = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let e = 0.6 + 1.8 * i.to_double() / (n - 1).to_double()
    es_ind[i] = e
    if e > eg_indirect {
      let d = e - eg_indirect
      alphas_ind[i] = b_indirect * b_indirect * d * d / e
    } else {
      alphas_ind[i] = 0.0
    }
  }
  let res_ind = @optics.fit_tauc_bandgap(
    es_ind,
    alphas_ind,
    transition=IndirectAllowed,
  )
  assert_true(approx(res_ind.bandgap_ev, eg_indirect, 1.0e-9))
  assert_true(res_ind.r_squared > 0.999999999)

  // 3. Direct spectrum with Urbach exponential tail below Eg + high-energy saturation
  //    Verify auto-window isolates the true linear edge and recovers Eg ~ 3.20 eV
  let alphas_real = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let e = es_dir[i]
    if e <= 3.24 {
      // Smooth Urbach tail below the linear edge
      let y_edge = b_direct * b_direct * 0.04
      let alpha_join = y_edge.sqrt() / 3.24
      alphas_real[i] = alpha_join * @math.exp((e - 3.24) / 0.06)
    } else if e <= 4.00 {
      // Pure direct Tauc linear region
      alphas_real[i] = b_direct * (e - eg_direct).sqrt() / e
    } else {
      // High-energy saturation roll-off
      let y_sat = b_direct * b_direct * (0.80 + 0.15 * (e - 4.00))
      alphas_real[i] = y_sat.sqrt() / e
    }
  }
  let res_real = @optics.fit_tauc_bandgap(
    es_dir,
    alphas_real,
    transition=DirectAllowed,
  )
  assert_true(approx(res_real.bandgap_ev, eg_direct, 0.02))
  assert_true(res_real.r_squared > 0.999)

  // 4. DirectForbidden (gamma = 1.5) & IndirectForbidden (gamma = 3.0)
  let es_forb = Array::make(80, 0.0)
  let alphas_df = Array::make(80, 0.0)
  let alphas_if = Array::make(80, 0.0)
  for i = 0; i < 80; i = i + 1 {
    let e = 1.5 + 2.0 * i.to_double() / 79.0
    es_forb[i] = e
    if e > 2.40 {
      let d = e - 2.40
      alphas_df[i] = 50.0 * @math.pow(d, 1.5) / e
      alphas_if[i] = 20.0 * d * d * d / e
    }
  }
  let res_df = @optics.fit_tauc_bandgap(
    es_forb,
    alphas_df,
    transition=DirectForbidden,
  )
  let res_if = @optics.fit_tauc_bandgap(
    es_forb,
    alphas_if,
    transition=IndirectForbidden,
  )
  assert_true(approx(res_df.bandgap_ev, 2.40, 1.0e-8))
  assert_true(approx(res_if.bandgap_ev, 2.40, 1.0e-8))
}

///|
test "Urbach tail energy and ESD recovery" {
  let eu_true_mev = 65.0
  let eu_true_ev = eu_true_mev * 1.0e-3
  let alpha0_true = 1.25e-8
  let n = 100
  let es = Array::make(n, 0.0)
  let alphas = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let e = 1.5 + 1.0 * i.to_double() / (n - 1).to_double()
    es[i] = e
    alphas[i] = alpha0_true * @math.exp(e / eu_true_ev)
  }
  let urb = @optics.fit_urbach_tail(es, alphas, 1.7, 2.2)
  assert_true(approx(urb.urbach_energy_mev, eu_true_mev, 1.0e-9))
  assert_true(approx(urb.alpha0, alpha0_true, 1.0e-16))
  assert_true(urb.r_squared > 0.9999999999)
  assert_true(urb.urbach_esd_mev < 1.0e-9)

  // Perturbed exponential tail verifies non-zero delta-method ESD
  let alphas_p = Array::makei(n, fn(i) {
    let factor = if i % 2 == 0 { 1.01 } else { 0.99 }
    alphas[i] * factor
  })
  let urb_p = @optics.fit_urbach_tail(es, alphas_p, 1.7, 2.2)
  assert_true(approx(urb_p.urbach_energy_mev, eu_true_mev, 0.2))
  assert_true(urb_p.urbach_esd_mev > 0.0)
  assert_true(urb_p.urbach_esd_mev < 0.5)
}

///|
test "Complex optical constants (n, k) <-> (eps1, eps2) and dispersion models" {
  // Round-trip tests: dielectric, metal (eps1 < 0), tiny k, pure imaginary
  let cases : Array[(Double, Double)] = [
    (1.5, 0.0),
    (2.35, 0.42),
    (0.18, 3.45),
    (1.5, 1.0e-12),
    (0.0, 2.5),
  ]
  for idx = 0; idx < cases.length(); idx = idx + 1 {
    let (n, k) = cases[idx]
    let (e1, e2) = @optics.nk_to_epsilon(n, k)
    let (n_rec, k_rec) = @optics.epsilon_to_nk(e1, e2)
    assert_true(approx(n_rec, n, 1.0e-13))
    assert_true(approx(k_rec, k, 1.0e-13))
  }

  // Cauchy dispersion (typical SiO2)
  let n_cauchy = @optics.cauchy_n(500.0, 1.458, 0.00354, c_um4=0.0001)
  // lambda = 0.5 um -> 1/lam^2 = 4, 1/lam^4 = 16
  assert_true(approx(n_cauchy, 1.458 + 0.00354 * 4.0 + 0.0001 * 16.0, 1.0e-14))

  // Sellmeier dispersion: standard Schott N-BK7 glass at d-line (587.5618 nm) -> n_d ~ 1.51680
  let bk7_b = [1.03961212, 0.231792344, 1.01046945]
  let bk7_c = [0.00600069867, 0.0200179144, 103.560653]
  let n_bk7 = @optics.sellmeier_n(587.5618, bk7_b, bk7_c)
  assert_true(approx(n_bk7, 1.51680, 1.0e-4))

  // Drude model: eps1 crosses 0 at E_p / sqrt(eps_inf) when Gamma -> 0
  let (d1, d2) = @optics.drude_epsilon(4.5, 4.0, 9.0, 0.0)
  assert_true(approx(d1, 0.0, 1.0e-14))
  assert_true(approx(d2, 0.0, 1.0e-14))
  let (d1_loss, d2_loss) = @optics.drude_epsilon(2.0, 1.0, 9.0, 0.1)
  assert_true(d1_loss < 0.0)
  assert_true(d2_loss > 0.0)

  // Lorentz oscillator: at E = E0, eps1 = eps_inf and eps2 = A / (Gamma * E0)
  let (l1, l2) = @optics.lorentz_oscillator_epsilon(3.0, 2.25, 6.0, 3.0, 0.4)
  assert_true(approx(l1, 2.25, 1.0e-14))
  assert_true(approx(l2, 6.0 / (0.4 * 3.0), 1.0e-14))

  // Jellison-Modine Tauc-Lorentz eps2
  assert_true(@optics.tauc_lorentz_eps2(2.0, 120.0, 4.0, 1.2, 2.5) == 0.0)
  assert_true(@optics.tauc_lorentz_eps2(2.5, 120.0, 4.0, 1.2, 2.5) == 0.0)
  // At E = E0 = 4.0 eV: denom = C^2 * E0^3 -> eps2(E0) = A * (E0 - Eg)^2 / (C * E0^2)
  let tl_at_e0 = @optics.tauc_lorentz_eps2(4.0, 120.0, 4.0, 1.2, 2.5)
  let tl_expected = 120.0 * 1.5 * 1.5 / (1.2 * 16.0)
  assert_true(approx(tl_at_e0, tl_expected, 1.0e-13))
}

///|
test "Kramers-Kronig exact verification against analytic Lorentz oscillator" {
  // Single Lorentz oscillator: eps_inf = 2.0, A = 5.0 eV^2, E0 = 3.0 eV, Gamma = 0.4 eV
  // Because eps(z) - eps_inf is analytic in the upper half-plane and decays as O(1/z^2),
  // both (eps2 -> eps1) and (k -> n) satisfy exact Kramers-Kronig relations!
  let eps_inf = 2.0
  let amp = 5.0
  let e0 = 3.0
  let gamma = 0.4

  // Build a dense non-uniform grid extending well into the asymptotic tail (0 .. 60 eV)
  // Fine spacing (0.01 eV) across the peak [0, 8 eV], coarser spacing up to 60 eV
  let es : Array[Double] = []
  let mut e = 0.0
  while e <= 8.0 + 1.0e-9 {
    es.push(e)
    e += 0.02
  }
  e = 8.1
  while e <= 25.0 + 1.0e-9 {
    es.push(e)
    e += 0.1
  }
  e = 25.5
  while e <= 60.0 + 1.0e-9 {
    es.push(e)
    e += 0.5
  }

  let n_pts = es.length()
  let eps1_exact = Array::make(n_pts, 0.0)
  let eps2_exact = Array::make(n_pts, 0.0)
  let n_exact = Array::make(n_pts, 0.0)
  let k_exact = Array::make(n_pts, 0.0)
  for i = 0; i < n_pts; i = i + 1 {
    let (e1, e2) = @optics.lorentz_oscillator_epsilon(
      es[i],
      eps_inf,
      amp,
      e0,
      gamma,
    )
    eps1_exact[i] = e1
    eps2_exact[i] = e2
    let (ni, ki) = @optics.epsilon_to_nk(e1, e2)
    n_exact[i] = ni
    k_exact[i] = ki
  }

  let eps1_kk = @optics.kramers_kronig_eps2_to_eps1(es, eps2_exact, eps_inf~)
  let n_kk = @optics.kramers_kronig_k_to_n(es, k_exact, n_inf=eps_inf.sqrt())

  // Check accuracy across the entire active resonance band [0.2 eV, 7.0 eV]
  let mut max_eps1_err = 0.0
  let mut max_n_err = 0.0
  for i = 0; i < n_pts; i = i + 1 {
    if es[i] >= 0.2 && es[i] <= 7.0 {
      let err1 = (eps1_kk[i] - eps1_exact[i]).abs()
      if err1 > max_eps1_err {
        max_eps1_err = err1
      }
      let err_n = (n_kk[i] - n_exact[i]).abs()
      if err_n > max_n_err {
        max_n_err = err_n
      }
    }
  }
  assert_true(max_eps1_err < 5.0e-4)
  assert_true(max_n_err < 2.0e-4)

  // Verify descending-order input gives identical aligned output
  let es_desc = Array::makei(n_pts, fn(i) { es[n_pts - 1 - i] })
  let eps2_desc = Array::makei(n_pts, fn(i) { eps2_exact[n_pts - 1 - i] })
  let eps1_desc = @optics.kramers_kronig_eps2_to_eps1(
    es_desc,
    eps2_desc,
    eps_inf~,
  )
  for i = 0; i < n_pts; i = i + 1 {
    assert_true(approx(eps1_desc[i], eps1_kk[n_pts - 1 - i], 1.0e-12))
  }
}

///|
test "TMM exact Fresnel normal incidence, Brewster angle, quarter-wave AR, and energy conservation" {
  // 1. Bare interface at normal incidence: air (n=1.0) -> glass (n=1.5)
  let n0 = 1.0
  let ns = 1.5
  let r_fresnel = (n0 - ns) / (n0 + ns) * ((n0 - ns) / (n0 + ns))
  let bare = @optics.simulate_tmm_single(550.0, 0.0, n0, [], ns)
  assert_true(approx(bare.r_s, r_fresnel, 1.0e-14))
  assert_true(approx(bare.r_p, r_fresnel, 1.0e-14))
  assert_true(approx(bare.r_unpol, r_fresnel, 1.0e-14))
  assert_true(approx(bare.r_s + bare.t_s, 1.0, 1.0e-14))
  assert_true(approx(bare.r_p + bare.t_p, 1.0, 1.0e-14))
  assert_true(approx(bare.a_unpol, 0.0, 1.0e-14))
  assert_true(approx(bare.psi_deg, 45.0, 1.0e-12))
  assert_true(approx(bare.delta_deg, 180.0, 1.0e-12))

  // 2. Brewster angle: theta_B = atan(n_s / n_0) -> R_p = 0 to < 1e-12!
  let theta_b_deg = @math.atan(ns / n0) * 180.0 / 3.14159265358979323846
  let brew = @optics.simulate_tmm_single(550.0, theta_b_deg, n0, [], ns)
  assert_true(brew.r_p < 1.0e-12)
  assert_true(approx(brew.t_p, 1.0, 1.0e-12))
  assert_true(approx(brew.r_s + brew.t_s, 1.0, 1.0e-14))
  assert_true(brew.psi_deg < 1.0e-12)
  // Verify Delta phase jump across Brewster angle: 180 deg below, 0 deg above
  let below_b = @optics.simulate_tmm_single(
    550.0,
    theta_b_deg - 10.0,
    n0,
    [],
    ns,
  )
  let above_b = @optics.simulate_tmm_single(
    550.0,
    theta_b_deg + 10.0,
    n0,
    [],
    ns,
  )
  assert_true(approx(below_b.delta_deg, 180.0, 1.0e-12))
  assert_true(approx(above_b.delta_deg, 0.0, 1.0e-12))

  // 3. Quarter-wave anti-reflection (AR) coating: n1 = sqrt(n0 * ns), d = lambda / (4 * n1) -> R = 0 to < 1e-12!
  let wl_ar = 550.0
  let n_ar = (n0 * ns).sqrt()
  let d_ar = wl_ar / (4.0 * n_ar)
  let ar_layer = @optics.OpticalLayer::new("AR", d_ar, n_ar)
  let ar_res = @optics.simulate_tmm_single(wl_ar, 0.0, n0, [ar_layer], ns)
  assert_true(ar_res.r_s < 1.0e-12)
  assert_true(ar_res.r_p < 1.0e-12)
  assert_true(ar_res.r_unpol < 1.0e-12)
  assert_true(approx(ar_res.t_unpol, 1.0, 1.0e-12))
  assert_true(approx(ar_res.a_unpol, 0.0, 1.0e-12))

  // 4. Half-wave absentee layer: d = lambda / (2 * n1) -> identical to bare substrate
  let hw_layer = @optics.OpticalLayer::new("HW", wl_ar / (2.0 * 2.1), 2.1)
  let hw_res = @optics.simulate_tmm_single(wl_ar, 0.0, n0, [hw_layer], ns)
  assert_true(approx(hw_res.r_unpol, bare.r_unpol, 1.0e-14))

  // 5. Multilayer lossless Bragg stack (8 layers) at oblique incidence (45 deg):
  //    exact energy conservation R + T = 1 to < 1e-12 for both polarizations
  let dbr : Array[@optics.OpticalLayer] = []
  for pair = 0; pair < 4; pair = pair + 1 {
    dbr.push(@optics.OpticalLayer::new("TiO2_\{pair}", 60.0, 2.35))
    dbr.push(@optics.OpticalLayer::new("SiO2_\{pair}", 94.0, 1.46))
  }
  let dbr_res = @optics.simulate_tmm_single(550.0, 45.0, 1.0, dbr, 1.52)
  assert_true(approx(dbr_res.r_s + dbr_res.t_s, 1.0, 1.0e-12))
  assert_true(approx(dbr_res.r_p + dbr_res.t_p, 1.0, 1.0e-12))
  assert_true(approx(dbr_res.r_unpol + dbr_res.t_unpol, 1.0, 1.0e-12))
  assert_true(approx(dbr_res.a_unpol, 0.0, 1.0e-12))
  assert_true(dbr_res.r_s > 0.7) // High Bragg stopband reflectance

  // 6. Total Internal Reflection (glass n=1.5 -> air n=1.0 at 50 deg > 41.81 deg)
  let tir = @optics.simulate_tmm_single(632.8, 50.0, 1.5, [], 1.0)
  assert_true(approx(tir.r_s, 1.0, 1.0e-13))
  assert_true(approx(tir.r_p, 1.0, 1.0e-13))
  assert_true(approx(tir.t_s, 0.0, 1.0e-14))
  assert_true(approx(tir.t_p, 0.0, 1.0e-14))

  // 7. Thick strongly absorbing metal (1000 nm Au, N = 0.2 + 3.5i): overflow-free & matches bulk Fresnel
  let au = @optics.OpticalLayer::new("Au_thick", 1000.0, 0.2, k=3.5)
  let au_res = @optics.simulate_tmm_single(632.8, 0.0, 1.0, [au], 1.5)
  let r_bulk_au = ((0.2 - 1.0) * (0.2 - 1.0) + 3.5 * 3.5) /
    ((0.2 + 1.0) * (0.2 + 1.0) + 3.5 * 3.5)
  assert_true(approx(au_res.r_unpol, r_bulk_au, 1.0e-12))
  assert_true(au_res.t_unpol < 1.0e-12)
  assert_true(
    approx(au_res.r_unpol + au_res.t_unpol + au_res.a_unpol, 1.0, 1.0e-12),
  )

  // 8. Spectrum simulation + ellipsometric tan(Psi) == sqrt(R_p / R_s) identity
  let sio2 = @optics.OpticalLayer::new("SiO2", 120.0, 1.46)
  let wls = [400.0, 500.0, 632.8, 800.0]
  let spec = @optics.simulate_tmm_spectrum(
    wls,
    70.0,
    1.0,
    [sio2],
    3.88,
    substrate_k=0.02,
  )
  assert_eq(spec.length(), 4)
  for i = 0; i < spec.length(); i = i + 1 {
    let pt = spec[i]
    assert_true(approx(pt.wavelength_nm, wls[i], 1.0e-14))
    let tan_psi = @math.tan(pt.psi_deg * 3.14159265358979323846 / 180.0)
    let ratio = (pt.r_p / pt.r_s).sqrt()
    assert_true(approx(tan_psi, ratio, 1.0e-12))
  }
}

///|
test "Error validation across dispersion, Tauc/Urbach, Kramers-Kronig, and TMM" {
  // Sellmeier resonance pole raises InvalidParameter
  let mut caught_pole = false
  try {
    let _ = @optics.sellmeier_n(1000.0, [1.0], [1.0])
  } catch {
    @optics.InvalidParameter(_) => caught_pole = true
    _ => ()
  }
  assert_true(caught_pole)

  // TMM invalid incidence angle (>= 90 deg) raises InvalidParameter
  let mut caught_angle = false
  try {
    let _ = @optics.simulate_tmm_single(550.0, 90.0, 1.0, [], 1.5)
  } catch {
    @optics.InvalidParameter(_) => caught_angle = true
    _ => ()
  }
  assert_true(caught_angle)

  // OpticalLayer negative thickness raises InvalidParameter
  let mut caught_layer = false
  try {
    let _ = @optics.OpticalLayer::new("bad", -5.0, 1.5)
  } catch {
    @optics.InvalidParameter(_) => caught_layer = true
    _ => ()
  }
  assert_true(caught_layer)

  // Tauc fit with zero signal raises FitFailed
  let mut caught_tauc = false
  try {
    let _ = @optics.fit_tauc_bandgap([1.0, 2.0, 3.0, 4.0], [0.0, 0.0, 0.0, 0.0])
  } catch {
    @optics.FitFailed(_) => caught_tauc = true
    _ => ()
  }
  assert_true(caught_tauc)

  // Kramers-Kronig non-monotonic grid raises InvalidSpectrum
  let mut caught_kk = false
  try {
    let _ = @optics.kramers_kronig_eps2_to_eps1([1.0, 3.0, 2.0], [0.0, 1.0, 0.0])
  } catch {
    @optics.InvalidSpectrum(_) => caught_kk = true
    _ => ()
  }
  assert_true(caught_kk)
}

///|
test "UV-Vis XY/CSV/TSV parser skips headers/comments and sorts ascending" {
  let raw =
    #|# UV-Vis reflectance spectrum (descending wavelength export)
    #|// exported from spectrophotometer
    #|Wavelength_nm, Reflectance
    #|700.0, 0.35
    #|500.0	0.18
    #|600.0  0.24
    #|400.0, 0.42
    #|
  let (xs, ys) = @optics.parse_uvvis_xy(raw)
  assert_eq(xs.length(), 4)
  assert_eq(ys.length(), 4)
  assert_true(approx(xs[0], 400.0, 1.0e-12))
  assert_true(approx(ys[0], 0.42, 1.0e-12))
  assert_true(approx(xs[1], 500.0, 1.0e-12))
  assert_true(approx(ys[1], 0.18, 1.0e-12))
  assert_true(approx(xs[2], 600.0, 1.0e-12))
  assert_true(approx(ys[2], 0.24, 1.0e-12))
  assert_true(approx(xs[3], 700.0, 1.0e-12))
  assert_true(approx(ys[3], 0.35, 1.0e-12))

  let mut caught = false
  try {
    let _ = @optics.parse_uvvis_xy("# empty\nwl, R\n500.0, 0.2\n")
  } catch {
    @optics.InvalidSpectrum(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "TMM inverse thickness fit recovers exact 120.0 nm SiO2/Si film from 105.0 nm initial guess" {
  // Exact 120.0 nm SiO2 (n=1.46) on Si (n=3.88, k=0.02) at normal incidence
  let true_layer = @optics.OpticalLayer::new("SiO2", 120.0, 1.46)
  let wavelengths = Array::makei(41, fn(i) { 400.0 + 10.0 * i.to_double() })
  let sim = @optics.simulate_tmm_spectrum(
    wavelengths,
    0.0,
    1.0,
    [true_layer],
    3.88,
    substrate_k=0.02,
  )
  let r_obs = Array::makei(sim.length(), fn(i) { sim[i].r_unpol })

  let guess_layer = @optics.OpticalLayer::new("SiO2", 105.0, 1.46)
  let fit = @optics.fit_tmm_thickness(
    wavelengths,
    r_obs,
    0.0,
    1.0,
    [guess_layer],
    3.88,
    substrate_k=0.02,
  )
  assert_true(fit.converged)
  assert_eq(fit.layers.length(), 1)
  assert_eq(fit.thickness_esds_nm.length(), 1)
  assert_eq(fit.r_calc.length(), wavelengths.length())
  assert_true(approx(fit.layers[0].thickness_nm, 120.0, 1.0e-2))
  assert_true(fit.rmse < 1.0e-6)
  assert_true(fit.r_squared > 0.99999999)

  // Multi-layer stack with refine_mask holding one layer fixed
  let l1_true = @optics.OpticalLayer::new("MgF2", 90.0, 1.38)
  let l2_true = @optics.OpticalLayer::new("TiO2", 65.0, 2.35)
  let sim2 = @optics.simulate_tmm_spectrum(
    wavelengths,
    15.0,
    1.0,
    [l1_true, l2_true],
    1.52,
  )
  let r_obs2 = Array::makei(sim2.length(), fn(i) { sim2[i].r_unpol })
  let l1_guess = @optics.OpticalLayer::new("MgF2", 90.0, 1.38)
  let l2_guess = @optics.OpticalLayer::new("TiO2", 58.0, 2.35)
  let fit2 = @optics.fit_tmm_thickness(
    wavelengths,
    r_obs2,
    15.0,
    1.0,
    [l1_guess, l2_guess],
    1.52,
    refine_mask=[false, true],
  )
  assert_true(fit2.converged)
  assert_true(approx(fit2.layers[0].thickness_nm, 90.0, 1.0e-12))
  assert_true(approx(fit2.thickness_esds_nm[0], 0.0, 1.0e-12))
  assert_true(approx(fit2.layers[1].thickness_nm, 65.0, 1.0e-2))
  assert_true(fit2.rmse < 1.0e-6)
}

///|
test "Ellipsometry (Psi, Delta) Nebraska / Azzam-Bashara sign convention on absorbing substrates" {
  // All tests at He-Ne lambda = 632.8 nm, incidence angle = 70.0 deg, air ambient (n = 1.0)
  // 1. Bare Au (n = 0.18, k = 3.0): Psi ~ 43.47 deg, Delta ~ +101.30 deg (strictly positive!)
  let au = @optics.simulate_tmm_single(
    632.8,
    70.0,
    1.0,
    [],
    0.18,
    substrate_k=3.0,
  )
  assert_true(approx(au.psi_deg, 43.4661, 0.01))
  assert_true(au.delta_deg > 0.0)
  assert_true(approx(au.delta_deg, 101.3030, 0.01))

  // 2. Bare Si (n = 3.882, k = 0.019): Psi ~ 10.57 deg, Delta ~ +179.23 deg (strictly positive!)
  let si = @optics.simulate_tmm_single(
    632.8,
    70.0,
    1.0,
    [],
    3.882,
    substrate_k=0.019,
  )
  assert_true(approx(si.psi_deg, 10.5727, 0.01))
  assert_true(si.delta_deg > 0.0)
  assert_true(approx(si.delta_deg, 179.2298, 0.01))

  // 3. 100 nm SiO2 (n = 1.457, k = 0) on Si (n = 3.882, k = 0.019):
  //    Psi ~ 41.06 deg, Delta ~ +79.79 deg (strictly positive!)
  let sio2 = @optics.OpticalLayer::new("SiO2", 100.0, 1.457)
  let sio2_si = @optics.simulate_tmm_single(
    632.8,
    70.0,
    1.0,
    [sio2],
    3.882,
    substrate_k=0.019,
  )
  assert_true(approx(sio2_si.psi_deg, 41.0550, 0.01))
  assert_true(sio2_si.delta_deg > 0.0)
  assert_true(approx(sio2_si.delta_deg, 79.7873, 0.01))
}

///|
test "TMM inverse thickness fit escapes wrong fringe local minima via coarse multi-start search" {
  // True 250.0 nm SiO2 (n=1.46) on Si (n=3.88, k=0.02) at normal incidence,
  // starting far away at 60.0 nm (> 2 quarter-wave fringes away at 400 nm).
  let wavelengths = Array::makei(41, fn(i) { 400.0 + 10.0 * i.to_double() })
  let true_250 = @optics.OpticalLayer::new("SiO2", 250.0, 1.46)
  let sim_250 = @optics.simulate_tmm_spectrum(
    wavelengths,
    0.0,
    1.0,
    [true_250],
    3.88,
    substrate_k=0.02,
  )
  let r_obs_250 = Array::makei(sim_250.length(), fn(i) { sim_250[i].r_unpol })

  let far_guess = @optics.OpticalLayer::new("SiO2", 60.0, 1.46)
  let fit_250 = @optics.fit_tmm_thickness(
    wavelengths,
    r_obs_250,
    0.0,
    1.0,
    [far_guess],
    3.88,
    substrate_k=0.02,
  )
  assert_true(fit_250.converged)
  assert_true(approx(fit_250.layers[0].thickness_nm, 250.0, 1.0e-3))
  assert_true(fit_250.rmse < 1.0e-6)
  assert_true(fit_250.r_squared > 0.99999999)

  // Also test an off-grid thickness (367.5 nm) starting from 60.0 nm
  let true_367 = @optics.OpticalLayer::new("SiO2", 367.5, 1.46)
  let sim_367 = @optics.simulate_tmm_spectrum(
    wavelengths,
    0.0,
    1.0,
    [true_367],
    3.88,
    substrate_k=0.02,
  )
  let r_obs_367 = Array::makei(sim_367.length(), fn(i) { sim_367[i].r_unpol })
  let fit_367 = @optics.fit_tmm_thickness(
    wavelengths,
    r_obs_367,
    0.0,
    1.0,
    [far_guess],
    3.88,
    substrate_k=0.02,
  )
  assert_true(fit_367.converged)
  assert_true(approx(fit_367.layers[0].thickness_nm, 367.5, 1.0e-3))
  assert_true(fit_367.rmse < 1.0e-6)
}
