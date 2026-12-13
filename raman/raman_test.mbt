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
test "Stokes/anti-Stokes thermometry and Silicon biaxial stress physics helpers" {
  // Forward-compute exact I_S / I_AS for Si 520.5 cm^-1 at T = 450 K with 532 nm laser
  let shift = 520.5
  let t_true = 450.0
  let laser_nm = 532.0
  let nu0 = 1.0e7 / laser_nm
  let c2 = 1.4387768775039338
  let ratio = @math.pow((nu0 - shift) / (nu0 + shift), 4.0) *
    @math.exp(c2 * shift / t_true)
  let t_calc = @raman.stokes_antistokes_temperature_k(
    shift,
    ratio * 100.0,
    100.0,
    laser_nm~,
  )
  assert_true(approx(t_calc, t_true, 1.0e-9))

  // Higher temperature -> lower Stokes/anti-Stokes ratio
  let t_hot = @raman.stokes_antistokes_temperature_k(
    shift,
    300.0,
    100.0,
    laser_nm~,
  )
  assert_true(t_hot > t_true)

  // Silicon biaxial stress gauge: sigma_MPa = -434 * (w - 520.5)
  assert_true(approx(@raman.silicon_biaxial_stress_mpa(520.5), 0.0, 1.0e-12))
  // Downshift -> tensile stress (> 0 MPa)
  assert_true(approx(@raman.silicon_biaxial_stress_mpa(519.5), 434.0, 1.0e-12))
  // Upshift -> compressive stress (< 0 MPa)
  assert_true(approx(@raman.silicon_biaxial_stress_mpa(522.0), -651.0, 1.0e-12))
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
