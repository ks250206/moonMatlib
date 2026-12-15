///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
fn rel_approx(a : Double, b : Double, rel_tol : Double) -> Bool {
  let scale = if b.abs() > 1.0e-15 { b.abs() } else { 1.0 }
  (a - b).abs() / scale <= rel_tol
}

///|
test "RamanSpectrum wavelength conversion, Whitaker-Hayes cosmic-ray despiking, and Savitzky-Golay smoothing" {
  // Wavelength -> Raman shift conversion: 532 nm laser, Si peak at ~547.152 nm -> ~520.5 cm^-1
  let laser = 532.0
  let si_shift = 520.5
  let si_wl = 1.0 / (1.0 / laser - si_shift * 1.0e-7)
  let spec_wl = @raman.RamanSpectrum::from_wavelength_nm(
    [540.0, si_wl, 560.0],
    [10.0, 1000.0, 10.0],
    laser,
  )
  assert_true(approx(spec_wl.shift_cm1[1], si_shift, 1.0e-6))

  // Build synthetic spectrum with a real Raman peak (height 1000, FWHM 24 cm^-1) and inject a sharp 50x spike
  let shifts = @raman.shift_grid(400.0, 700.0, 1.0)
  let true_peak = @raman.RamanPeakSpec::lorentzian("Si", 520.5, 1000.0, 24.0)
  let clean = @raman.simulate_raman(shifts, [true_peak], laser_nm=532.0)

  let spiked_y = clean.intensity.copy()
  let spike_idx = 200 // shift = 600 cm^-1 (away from peak)
  let spike_on_shoulder = 140 // shift = 540 cm^-1 (on peak shoulder)
  spiked_y[spike_idx] += 50000.0
  spiked_y[spike_on_shoulder] += 50000.0
  let spiked = @raman.RamanSpectrum::new(shifts, spiked_y, laser_nm=532.0)

  let despiked = @raman.despike_whitaker_hayes(
    spiked,
    z_threshold=6.0,
    half_window=3,
  )
  // Both 50x cosmic-ray spikes are eliminated
  assert_true(
    (despiked.intensity[spike_idx] - clean.intensity[spike_idx]).abs() < 5.0,
  )
  assert_true(
    (despiked.intensity[spike_on_shoulder] - clean.intensity[spike_on_shoulder]).abs() <
    15.0,
  )
  // Real Raman peak apex at 520.5 cm^-1 (indices 120, 121) is completely preserved
  let apex_idx = 120
  assert_true(
    (despiked.intensity[apex_idx] - clean.intensity[apex_idx]).abs() < 1.0e-9,
  )
  assert_true(
    (despiked.intensity[apex_idx + 1] - clean.intensity[apex_idx + 1]).abs() <
    1.0e-9,
  )

  // Savitzky-Golay smoothing reduces high-frequency deterministic ripple while keeping peak center/height
  let noisy_y = Array::makei(clean.length(), fn(i) {
    let ripple = if i % 2 == 0 { 12.0 } else { -12.0 }
    clean.intensity[i] + ripple
  })
  let noisy = @raman.RamanSpectrum::new(shifts, noisy_y)
  let smoothed = @raman.smooth_savgol(noisy, window_length=9, poly_order=3)
  let mut err_before = 0.0
  let mut err_after = 0.0
  for i = 10; i < clean.length() - 10; i = i + 1 {
    err_before += (noisy.intensity[i] - clean.intensity[i]).abs()
    err_after += (smoothed.intensity[i] - clean.intensity[i]).abs()
  }
  assert_true(err_after < 0.25 * err_before)
}

///|
test "AsLS baseline subtraction and multi-peak Graphene D/G/2D fit with Cançado L_a" {
  let shifts = @raman.shift_grid(1000.0, 3000.0, 4.0)
  // True Graphene peaks: D (1350 cm^-1), G (1582 cm^-1), 2D (2680 cm^-1)
  let d_true = @raman.RamanPeakSpec::lorentzian("D", 1350.0, 400.0, 36.0)
  let g_true = @raman.RamanPeakSpec::lorentzian("G", 1582.0, 1000.0, 24.0)
  let g2d_true = @raman.RamanPeakSpec::lorentzian("2D", 2680.0, 1600.0, 32.0)
  let pure = @raman.simulate_raman(
    shifts,
    [d_true, g_true, g2d_true],
    laser_nm=532.0,
  )

  // Add smooth broad fluorescence background (quadratic + gentle exponential slope)
  let with_bg_y = Array::makei(shifts.length(), fn(i) {
    let u = (shifts[i] - 1000.0) / 2000.0
    let bg = 250.0 + 300.0 * u - 140.0 * u * u
    pure.intensity[i] + bg
  })
  let raw = @raman.RamanSpectrum::new(shifts, with_bg_y, laser_nm=532.0)

  // AsLS baseline subtraction (also test SNIP baseline estimator runs cleanly)
  let corrected = @raman.subtract_baseline_asls(raw, lam=1.0e6, p=0.002)
  let snip_corr = @raman.subtract_baseline_snip(raw, half_window=30)
  assert_eq(snip_corr.length(), raw.length())

  // Multi-peak fit with perturbed initial guesses
  let initial = [
    @raman.RamanPeakSpec::lorentzian("D", 1344.0, 320.0, 45.0),
    @raman.RamanPeakSpec::lorentzian("G", 1588.0, 850.0, 30.0),
    @raman.RamanPeakSpec::lorentzian("2D", 2673.0, 1300.0, 40.0),
  ]
  let fit = @raman.fit_raman(corrected, initial, subtract_baseline=false)
  assert_true(fit.converged)
  assert_true(fit.r_squared > 0.999)
  assert_eq(fit.peaks.length(), 3)
  assert_eq(fit.components.length(), 3)
  assert_eq(fit.peak_esds.length(), 3)

  // Verify recovered centers and FWHMs closely match ground truth
  assert_true(approx(fit.peaks[0].center, 1350.0, 0.5))
  assert_true(approx(fit.peaks[1].center, 1582.0, 0.5))
  assert_true(approx(fit.peaks[2].center, 2680.0, 0.5))
  assert_true(approx(fit.peaks[0].fwhm, 36.0, 1.5))
  assert_true(approx(fit.peaks[1].fwhm, 24.0, 1.5))
  assert_true(approx(fit.peaks[2].fwhm, 32.0, 1.5))

  // Verify I_D / I_G integrated area ratio and Cançado (2006) crystallite size L_a
  let true_id_ig = d_true.analytic_area() / g_true.analytic_area() // (400*36)/(1000*24) = 0.6
  assert_true(approx(true_id_ig, 0.6, 1.0e-12))
  let metrics = @raman.graphene_defect_analysis(
    fit.peak_areas[0],
    fit.peak_areas[1],
    laser_nm=532.0,
  )
  assert_true(rel_approx(metrics.id_ig_ratio, true_id_ig, 0.04))
  let expected_la = 2.4e-10 * @math.pow(532.0, 4.0) / true_id_ig
  assert_true(rel_approx(metrics.crystallite_size_la_nm, expected_la, 0.04))
  let expected_ld = (1.8e-9 * @math.pow(532.0, 4.0) / true_id_ig).sqrt()
  assert_true(rel_approx(metrics.l_d_nm, expected_ld, 0.03))
}

///|
test "BWF / Fano asymmetric peak fitting recovers exact asymmetry 1/q" {
  let shifts = @raman.shift_grid(1400.0, 1750.0, 1.0)
  // Metallic SWCNT / heavily doped graphene G-band with BWF asymmetry 1/q = -0.22
  let truth = @raman.RamanPeakSpec::bwf_fano(
    "G_BWF",
    1580.0,
    1200.0,
    28.0,
    inv_q=-0.22,
  )
  let spec = @raman.simulate_raman(shifts, [truth], laser_nm=532.0)

  // Verify asymmetry: negative 1/q produces higher intensity on low-wavenumber side (w < w0)
  let lo_val = @raman.eval_raman_peak(truth, 1550.0)
  let hi_val = @raman.eval_raman_peak(truth, 1610.0)
  assert_true(lo_val > hi_val * 1.5)

  // Fit starting from a symmetric guess (inv_q = 0.0) and perturbed center/amplitude/fwhm
  let initial = @raman.RamanPeakSpec::bwf_fano(
    "G_BWF",
    1574.0,
    950.0,
    36.0,
    inv_q=0.0,
    refine_inv_q=true,
  )
  let fit = @raman.fit_raman(spec, [initial])
  assert_true(fit.converged)
  assert_true(fit.r_squared > 0.999999)
  assert_true(approx(fit.peaks[0].center, 1580.0, 1.0e-4))
  assert_true(approx(fit.peaks[0].amplitude, 1200.0, 1.0e-2))
  assert_true(approx(fit.peaks[0].fwhm, 28.0, 1.0e-4))
  assert_true(approx(fit.peaks[0].inv_q, -0.22, 1.0e-5))
}

///|
test "Stokes/anti-Stokes thermometry (CCD omega^3 & power omega^4) and Silicon biaxial/uniaxial stress" {
  // Independent SI 2019 fundamental constants (not copying internal constant)
  let h_planck = 6.62607015e-34 // J*s
  let c_cm_s = 2.99792458e10 // cm/s
  let k_boltz = 1.380649e-23 // J/K
  let shift = 520.7 // Si optical phonon (cm^-1)
  let t_true = 450.0 // K
  let laser_nm = 532.0
  let nu0 = 1.0e7 / laser_nm
  let boltz = @math.exp(h_planck * c_cm_s * shift / (k_boltz * t_true))

  // 1. Default photon-counting CCD detector uses ((nu0 - dnu)/(nu0 + dnu))^3
  let ratio_ccd = @math.pow((nu0 - shift) / (nu0 + shift), 3.0) * boltz
  let t_ccd = @raman.stokes_antistokes_temperature_k(
    shift,
    ratio_ccd * 100.0,
    100.0,
    laser_nm~,
  )
  assert_true(approx(t_ccd, t_true, 1.0e-7))

  // 2. Radiometric power/energy detector (photon_counting = false) uses omega^4
  let ratio_pow = @math.pow((nu0 - shift) / (nu0 + shift), 4.0) * boltz
  let t_pow = @raman.stokes_antistokes_temperature_k(
    shift,
    ratio_pow * 100.0,
    100.0,
    laser_nm~,
    photon_counting=false,
  )
  assert_true(approx(t_pow, t_true, 1.0e-7))

  // For the same measured I_S/I_AS ratio, omega^4 adds an extra positive ln((nu0+dnu)/(nu0-dnu))
  // to the denominator, yielding a lower apparent temperature than photon-counting CCD omega^3
  let t_ccd_from_pow = @raman.stokes_antistokes_temperature_k(
    shift,
    ratio_pow * 100.0,
    100.0,
    laser_nm~,
    photon_counting=true,
  )
  assert_true(t_ccd_from_pow > t_pow + 10.0)

  // Higher temperature -> lower Stokes/anti-Stokes ratio
  let t_hot = @raman.stokes_antistokes_temperature_k(
    shift,
    300.0,
    100.0,
    laser_nm~,
  )
  assert_true(t_hot > t_true)

  // 3. De Wolf (1996) Silicon stress gauges (unstressed ref 520.7 cm^-1):
  // Biaxial (001) Si: -250 MPa / cm^-1 (a -4.0 cm^-1 shift corresponds to +1.0 GPa biaxial tension)
  assert_true(approx(@raman.silicon_biaxial_stress_mpa(520.7), 0.0, 1.0e-12))
  assert_true(approx(@raman.silicon_biaxial_stress_mpa(516.7), 1000.0, 1.0e-12))
  assert_true(approx(@raman.silicon_biaxial_stress_mpa(522.7), -500.0, 1.0e-12))

  // Uniaxial [100] Si: -434 MPa / cm^-1 (ratio uniaxial/biaxial = 434/250 = 1.736)
  assert_true(approx(@raman.silicon_uniaxial_stress_mpa(520.7), 0.0, 1.0e-12))
  assert_true(approx(@raman.silicon_uniaxial_stress_mpa(519.7), 434.0, 1.0e-12))
  assert_true(
    approx(@raman.silicon_uniaxial_stress_mpa(522.2), -651.0, 1.0e-12),
  )
  let s_bi = @raman.silicon_biaxial_stress_mpa(519.7)
  let s_uni = @raman.silicon_uniaxial_stress_mpa(519.7)
  assert_true(approx(s_uni / s_bi, 434.0 / 250.0, 1.0e-12))
}

///|
test "PseudoVoigt and Gaussian deconvolution with built-in subtract_baseline" {
  let shifts = @raman.shift_grid(800.0, 1200.0, 2.0)
  let p1 = @raman.RamanPeakSpec::gaussian("G1", 950.0, 600.0, 22.0)
  let p2 = @raman.RamanPeakSpec::pseudo_voigt(
    "PV2",
    1050.0,
    900.0,
    26.0,
    eta=0.65,
    refine_eta=true,
  )
  let pure = @raman.simulate_raman(shifts, [p1, p2])
  let with_bg = Array::makei(shifts.length(), fn(i) {
    pure.intensity[i] + 100.0 + 0.1 * (shifts[i] - 800.0)
  })
  let spec = @raman.RamanSpectrum::new(shifts, with_bg)

  let initial = [
    @raman.RamanPeakSpec::gaussian("G1", 946.0, 500.0, 28.0),
    @raman.RamanPeakSpec::pseudo_voigt(
      "PV2",
      1055.0,
      780.0,
      32.0,
      eta=0.4,
      refine_eta=true,
    ),
  ]
  let fit = @raman.fit_raman(spec, initial, subtract_baseline=true)
  assert_true(fit.converged)
  assert_true(fit.r_squared > 0.995)
  assert_true(approx(fit.peaks[0].center, 950.0, 0.5))
  assert_true(approx(fit.peaks[0].fwhm, 22.0, 1.5))
  assert_true(approx(fit.peaks[1].center, 1050.0, 0.5))
  assert_true(approx(fit.peaks[1].fwhm, 26.0, 2.5))

  // On baseline-free spectrum, PseudoVoigt mixing parameter eta is recovered to high precision
  let fit_pure = @raman.fit_raman(pure, initial, subtract_baseline=false)
  assert_true(fit_pure.converged)
  assert_true(fit_pure.r_squared > 0.999999)
  assert_true(approx(fit_pure.peaks[0].center, 950.0, 1.0e-4))
  assert_true(approx(fit_pure.peaks[0].fwhm, 22.0, 1.0e-4))
  assert_true(approx(fit_pure.peaks[1].center, 1050.0, 1.0e-4))
  assert_true(approx(fit_pure.peaks[1].fwhm, 26.0, 1.0e-4))
  assert_true(approx(fit_pure.peaks[1].eta, 0.65, 1.0e-4))
}

///|
test "Regression: fit_raman exact D/G parameter recovery (Lorentzian & PseudoVoigt, clean and polynomial+AsLS)" {
  let shifts = @raman.shift_grid(1000.0, 2000.0, 2.0)

  // --- Case 1: 2-peak Lorentzian D (1350 cm^-1) + G (1580 cm^-1) ---
  let d_lor = @raman.RamanPeakSpec::lorentzian("D", 1350.0, 500.0, 26.0)
  let g_lor = @raman.RamanPeakSpec::lorentzian("G", 1580.0, 1100.0, 18.0)
  let clean_lor = @raman.simulate_raman(shifts, [d_lor, g_lor], laser_nm=532.0)

  let init_lor = [
    @raman.RamanPeakSpec::lorentzian("D", 1344.0, 410.0, 32.0),
    @raman.RamanPeakSpec::lorentzian("G", 1586.0, 920.0, 24.0),
  ]

  // 1a. Clean Lorentzian spectrum: center < 0.1 cm^-1, amp & FWHM < 1%, R^2 > 0.999
  let fit_lor_clean = @raman.fit_raman(
    clean_lor,
    init_lor,
    subtract_baseline=false,
  )
  assert_true(fit_lor_clean.converged)
  assert_true(fit_lor_clean.r_squared > 0.999)
  assert_true(approx(fit_lor_clean.peaks[0].center, 1350.0, 0.1))
  assert_true(approx(fit_lor_clean.peaks[1].center, 1580.0, 0.1))
  assert_true(rel_approx(fit_lor_clean.peaks[0].amplitude, 500.0, 0.01))
  assert_true(rel_approx(fit_lor_clean.peaks[1].amplitude, 1100.0, 0.01))
  assert_true(rel_approx(fit_lor_clean.peaks[0].fwhm, 26.0, 0.01))
  assert_true(rel_approx(fit_lor_clean.peaks[1].fwhm, 18.0, 0.01))

  // 1b. Smooth polynomial fluorescence baseline + AsLS subtraction:
  // center < 0.5 cm^-1, amp & FWHM < 5%, converged == true
  let lor_bg_y = Array::makei(shifts.length(), fn(i) {
    let u = (shifts[i] - 1000.0) / 1000.0
    let bg = 160.0 + 180.0 * u + 45.0 * u * u
    clean_lor.intensity[i] + bg
  })
  let spec_lor_bg = @raman.RamanSpectrum::new(shifts, lor_bg_y, laser_nm=532.0)
  let corr_lor_bg = @raman.subtract_baseline_asls(
    spec_lor_bg,
    lam=1.0e7,
    p=0.001,
  )
  let fit_lor_bg = @raman.fit_raman(
    corr_lor_bg,
    init_lor,
    subtract_baseline=false,
  )
  assert_true(fit_lor_bg.converged)
  assert_true(fit_lor_bg.r_squared > 0.995)
  assert_true(approx(fit_lor_bg.peaks[0].center, 1350.0, 0.5))
  assert_true(approx(fit_lor_bg.peaks[1].center, 1580.0, 0.5))
  assert_true(rel_approx(fit_lor_bg.peaks[0].amplitude, 500.0, 0.05))
  assert_true(rel_approx(fit_lor_bg.peaks[1].amplitude, 1100.0, 0.05))
  assert_true(rel_approx(fit_lor_bg.peaks[0].fwhm, 26.0, 0.05))
  assert_true(rel_approx(fit_lor_bg.peaks[1].fwhm, 18.0, 0.05))

  // --- Case 2: 2-peak PseudoVoigt D (1350 cm^-1) + G (1580 cm^-1) ---
  let d_pv = @raman.RamanPeakSpec::pseudo_voigt(
    "D",
    1350.0,
    520.0,
    28.0,
    eta=0.55,
    refine_eta=true,
  )
  let g_pv = @raman.RamanPeakSpec::pseudo_voigt(
    "G",
    1580.0,
    980.0,
    20.0,
    eta=0.40,
    refine_eta=true,
  )
  let clean_pv = @raman.simulate_raman(shifts, [d_pv, g_pv], laser_nm=532.0)

  let init_pv = [
    @raman.RamanPeakSpec::pseudo_voigt(
      "D",
      1345.0,
      430.0,
      34.0,
      eta=0.5,
      refine_eta=true,
    ),
    @raman.RamanPeakSpec::pseudo_voigt(
      "G",
      1585.0,
      850.0,
      25.0,
      eta=0.5,
      refine_eta=true,
    ),
  ]

  // 2a. Clean PseudoVoigt spectrum: center < 0.1 cm^-1, amp & FWHM < 1%, R^2 > 0.999
  let fit_pv_clean = @raman.fit_raman(
    clean_pv,
    init_pv,
    subtract_baseline=false,
  )
  assert_true(fit_pv_clean.converged)
  assert_true(fit_pv_clean.r_squared > 0.999)
  assert_true(approx(fit_pv_clean.peaks[0].center, 1350.0, 0.1))
  assert_true(approx(fit_pv_clean.peaks[1].center, 1580.0, 0.1))
  assert_true(rel_approx(fit_pv_clean.peaks[0].amplitude, 520.0, 0.01))
  assert_true(rel_approx(fit_pv_clean.peaks[1].amplitude, 980.0, 0.01))
  assert_true(rel_approx(fit_pv_clean.peaks[0].fwhm, 28.0, 0.01))
  assert_true(rel_approx(fit_pv_clean.peaks[1].fwhm, 20.0, 0.01))
  assert_true(approx(fit_pv_clean.peaks[0].eta, 0.55, 0.01))
  assert_true(approx(fit_pv_clean.peaks[1].eta, 0.40, 0.01))

  // 2b. Smooth polynomial baseline + built-in AsLS subtraction (`subtract_baseline=true`):
  // center < 0.5 cm^-1, amp & FWHM < 5%
  let pv_bg_y = Array::makei(shifts.length(), fn(i) {
    let u = (shifts[i] - 1000.0) / 1000.0
    let bg = 150.0 + 190.0 * u - 50.0 * u * u
    clean_pv.intensity[i] + bg
  })
  let spec_pv_bg = @raman.RamanSpectrum::new(shifts, pv_bg_y, laser_nm=532.0)
  let fit_pv_bg = @raman.fit_raman(spec_pv_bg, init_pv, subtract_baseline=true)
  assert_true(fit_pv_bg.converged)
  assert_true(fit_pv_bg.r_squared > 0.995)
  assert_true(approx(fit_pv_bg.peaks[0].center, 1350.0, 0.5))
  assert_true(approx(fit_pv_bg.peaks[1].center, 1580.0, 0.5))
  assert_true(rel_approx(fit_pv_bg.peaks[0].amplitude, 520.0, 0.05))
  assert_true(rel_approx(fit_pv_bg.peaks[1].amplitude, 980.0, 0.05))
  assert_true(rel_approx(fit_pv_bg.peaks[0].fwhm, 28.0, 0.05))
  assert_true(rel_approx(fit_pv_bg.peaks[1].fwhm, 20.0, 0.05))
}
