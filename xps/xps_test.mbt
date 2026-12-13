///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "Faddeeva, erfcx/erfc/erf, exact Voigt, GL(m) normalization, and Doniach-Sunjic asymmetry" {
  let (w0r, w0i) = @xps.faddeeva(0.0, 0.0)
  assert_true(approx(w0r, 1.0, 1.0e-12))
  assert_true(approx(w0i, 0.0, 1.0e-12))
  assert_true(approx(@xps.erfcx(1.0), 0.427583576155807, 1.0e-12))
  assert_true(approx(@xps.erfc(1.0), 0.157299207050285, 1.0e-12))
  assert_true(approx(@xps.erf(0.0), 0.0, 1.0e-12))
  assert_true(approx(@xps.erf(1.0) + @xps.erf(-1.0), 0.0, 1.0e-12))

  // Numerical area normalization for Voigt, GL(30), SGL(30)
  let step = 0.02
  let mut area_v = 0.0
  let mut area_gl = 0.0
  let mut area_sgl = 0.0
  for i = -1500; i <= 1500; i = i + 1 {
    let dx = i.to_double() * step
    area_v += @xps.voigt_profile(dx, 0.8, 0.4) * step
    area_gl += @xps.gl_profile(dx, 1.0, 0.3) * step
    area_sgl += @xps.sgl_profile(dx, 1.0, 0.3) * step
  }
  assert_true(approx(area_v, 1.0, 5.0e-3))
  assert_true(approx(area_gl, 1.0, 2.0e-3))
  assert_true(approx(area_sgl, 1.0, 5.0e-3))

  // Doniach-Sunjic recovers exact Voigt when alpha == 0
  assert_true(
    approx(
      @xps.doniach_sunjic_voigt(0.3, 0.7, 0.4, 0.0),
      @xps.voigt_profile(0.3, 0.7, 0.4),
      1.0e-12,
    ),
  )
  // Metallic asymmetry: higher intensity on high-BE side (dx > 0) than low-BE side (dx < 0)
  let hi_be = @xps.doniach_sunjic_voigt(1.2, 0.6, 0.4, 0.15)
  let lo_be = @xps.doniach_sunjic_voigt(-1.2, 0.6, 0.4, 0.15)
  assert_true(hi_be > lo_be * 1.5)
}

///|
test "XpsSpectrum descending-BE normalization, C 1s charge calibration, and Savitzky-Golay smoothing" {
  // Conventional descending BE input
  let be_desc = [290.0, 288.0, 286.0, 284.0, 282.0]
  let y_desc = [100.0, 200.0, 500.0, 200.0, 100.0]
  let sp = @xps.XpsSpectrum::new(be_desc, y_desc, source=@xps.AlKa)
  assert_true(approx(sp.binding_energy[0], 282.0, 1.0e-12))
  assert_true(approx(sp.binding_energy[4], 290.0, 1.0e-12))
  // Charge calibration: measured C 1s at 286.0 -> shift by -1.2 eV to 284.8 eV
  let cal = sp.calibrate_c1s(286.0)
  assert_true(approx(cal.binding_energy[2], 284.8, 1.0e-12))
  let ke = cal.kinetic_energy(work_function=4.5)
  assert_true(approx(ke[2], 1486.68 - 284.8 - 4.5, 1.0e-9))

  // Savitzky-Golay smoothing on a wider grid
  let grid = @xps.binding_energy_grid(280.0, 290.0, 0.1)
  let pk = [@xps.PeakSpec::singlet("C1s", 284.8, 1000.0, 1.2)]
  let spec = @xps.simulate_xps(grid, pk)
  let sm = spec.smooth_savgol(window=7, degree=3)
  assert_eq(sm.length(), spec.length())
  assert_true(approx(sm.intensity[48], spec.intensity[48], 5.0))
}

///|
test "Shirley and Tougaard background models on symmetric peak with inelastic step" {
  let be = @xps.binding_energy_grid(525.0, 537.0, 0.05)
  let n = be.length()
  // Build true peak + exact Shirley step from 100 (low BE) to 300 (high BE)
  let peak_y = Array::makei(n, fn(i) {
    1200.0 * @xps.gl_profile(be[i] - 531.0, 1.2, 0.3)
  })
  // Cumulative integral of peak for exact Shirley baseline
  let cum = Array::make(n, 0.0)
  for i = 1; i < n; i = i + 1 {
    cum[i] = cum[i - 1] +
      0.5 * (peak_y[i - 1] + peak_y[i]) * (be[i] - be[i - 1])
  }
  let tot = cum[n - 1]
  let true_bg = Array::makei(n, fn(i) { 100.0 + 200.0 * (cum[i] / tot) })
  let obs_y = Array::makei(n, fn(i) { true_bg[i] + peak_y[i] })
  let spec = @xps.XpsSpectrum::new(be, obs_y)

  let sh = @xps.shirley_background(spec)
  assert_true(sh.converged)
  // At peak center (531.0 eV, index 120), Shirley baseline should be at midpoint 200.0
  assert_true(approx(sh.baseline[0], 100.0, 1.0e-2))
  assert_true(approx(sh.baseline[120], 200.0, 0.5))
  assert_true(approx(sh.baseline[n - 1], 300.0, 1.0e-2))

  let tg = @xps.tougaard_background(spec)
  assert_true(tg.converged)
  assert_true(approx(tg.baseline[0], 100.0, 1.0e-2))
  assert_true(approx(tg.baseline[n - 1], 300.0, 1.0e-2))
  assert_true(tg.baseline[120] > 100.0 && tg.baseline[120] < 300.0)
}

///|
test "C 1s 4-component deconvolution with Shirley background" {
  let be = @xps.binding_energy_grid(280.0, 294.0, 0.05)
  let n = be.length()
  let true_peaks = [
    @xps.PeakSpec::singlet("C-C", 284.8, 4000.0, 1.1, shape=@xps.GL, mixing=0.3),
    @xps.PeakSpec::singlet("C-O", 286.3, 1800.0, 1.2, shape=@xps.GL, mixing=0.3),
    @xps.PeakSpec::singlet("C=O", 287.8, 900.0, 1.25, shape=@xps.GL, mixing=0.3),
    @xps.PeakSpec::singlet(
      "O-C=O",
      289.1,
      1100.0,
      1.3,
      shape=@xps.GL,
      mixing=0.3,
    ),
  ]
  let pure_sig = @xps.simulate_xps(be, true_peaks)
  // Add exact Shirley inelastic step (200 -> 450)
  let cum = Array::make(n, 0.0)
  for i = 1; i < n; i = i + 1 {
    cum[i] = cum[i - 1] +
      0.5 *
      (pure_sig.intensity[i - 1] + pure_sig.intensity[i]) *
      (be[i] - be[i - 1])
  }
  let tot = cum[n - 1]
  let obs_y = Array::makei(n, fn(i) {
    200.0 + 250.0 * (cum[i] / tot) + pure_sig.intensity[i]
  })
  let spec = @xps.XpsSpectrum::new(be, obs_y)

  // Perturbed initial guesses
  let init_peaks = [
    @xps.PeakSpec::singlet("C-C", 284.6, 3000.0, 1.4, shape=@xps.GL, mixing=0.3),
    @xps.PeakSpec::singlet("C-O", 286.5, 1400.0, 1.4, shape=@xps.GL, mixing=0.3),
    @xps.PeakSpec::singlet("C=O", 287.6, 700.0, 1.4, shape=@xps.GL, mixing=0.3),
    @xps.PeakSpec::singlet(
      "O-C=O",
      289.3,
      800.0,
      1.4,
      shape=@xps.GL,
      mixing=0.3,
    ),
  ]
  let res = @xps.fit_xps(
    spec,
    init_peaks,
    options=@xps.XpsFitOptions::default(background=@xps.Shirley),
  )
  assert_true(res.converged)
  assert_true(res.r_squared > 0.9999)
  assert_true(approx(res.peaks[0].center_be, 284.8, 0.01))
  assert_true(approx(res.peaks[1].center_be, 286.3, 0.01))
  assert_true(approx(res.peaks[2].center_be, 287.8, 0.02))
  assert_true(approx(res.peaks[3].center_be, 289.1, 0.01))
  assert_true(approx(res.peaks[0].area, 4000.0, 20.0))
  assert_true(approx(res.peaks[1].area, 1800.0, 20.0))
  assert_true(approx(res.peaks[2].area, 900.0, 20.0))
  assert_true(approx(res.peaks[3].area, 1100.0, 20.0))
}

///|
test "Spin-orbit doublet fitting: Ti 2p (Coster-Kronig broadening) and metallic Au 4f (Doniach-Sunjic)" {
  // 1. Ti 2p doublet in TiO2: 2p3/2 at 458.6 eV, 2p1/2 at 458.6 + 5.72 eV, area ratio 0.5, fwhm ratio 1.35
  let be_ti = @xps.binding_energy_grid(453.0, 470.0, 0.05)
  let true_ti : Array[@xps.PeakSpec] = []
  @xps.add_spin_orbit_doublet(
    true_ti,
    "Ti 2p3/2",
    "Ti 2p1/2",
    458.6,
    5000.0,
    1.05,
    5.72,
    @xps.DOUBLET_RATIO_P,
    shape=@xps.Voigt,
    mixing=0.35,
    fwhm_ratio=1.35,
  )
  let sim_ti = @xps.simulate_xps(be_ti, true_ti)
  let init_ti : Array[@xps.PeakSpec] = []
  @xps.add_spin_orbit_doublet(
    init_ti,
    "Ti 2p3/2",
    "Ti 2p1/2",
    458.3,
    3500.0,
    1.4,
    5.72,
    @xps.DOUBLET_RATIO_P,
    shape=@xps.Voigt,
    mixing=0.35,
    fwhm_ratio=1.35,
  )
  let fit_ti = @xps.fit_xps(
    sim_ti,
    init_ti,
    options=@xps.XpsFitOptions::default(background=@xps.None),
  )
  assert_true(fit_ti.converged)
  assert_true(fit_ti.r_squared > 0.99999)
  assert_true(approx(fit_ti.peaks[0].center_be, 458.6, 0.005))
  assert_true(
    approx(fit_ti.peaks[1].center_be - fit_ti.peaks[0].center_be, 5.72, 1.0e-12),
  )
  assert_true(approx(fit_ti.peaks[1].area / fit_ti.peaks[0].area, 0.5, 1.0e-12))
  assert_true(
    approx(fit_ti.peaks[1].fwhm / fit_ti.peaks[0].fwhm, 1.35, 1.0e-12),
  )
  assert_true(approx(fit_ti.peaks[0].area, 5000.0, 10.0))

  // 2. Metallic Au 4f doublet with Doniach-Sunjic asymmetry (alpha = 0.08)
  let be_au = @xps.binding_energy_grid(80.0, 93.0, 0.05)
  let true_au : Array[@xps.PeakSpec] = []
  @xps.add_spin_orbit_doublet(
    true_au,
    "Au 4f7/2",
    "Au 4f5/2",
    84.0,
    8000.0,
    0.75,
    3.67,
    @xps.DOUBLET_RATIO_F,
    shape=@xps.DoniachSunjic,
    mixing=0.4,
    asymmetry=0.08,
  )
  let sim_au = @xps.simulate_xps(be_au, true_au)
  let init_au : Array[@xps.PeakSpec] = []
  @xps.add_spin_orbit_doublet(
    init_au,
    "Au 4f7/2",
    "Au 4f5/2",
    83.85,
    6000.0,
    0.95,
    3.67,
    @xps.DOUBLET_RATIO_F,
    shape=@xps.DoniachSunjic,
    mixing=0.4,
    asymmetry=0.02,
    refine_asymmetry=true,
  )
  let fit_au = @xps.fit_xps(
    sim_au,
    init_au,
    options=@xps.XpsFitOptions::default(background=@xps.None),
  )
  assert_true(fit_au.converged)
  assert_true(fit_au.r_squared > 0.9999)
  assert_true(approx(fit_au.peaks[0].center_be, 84.0, 0.01))
  assert_true(approx(fit_au.peaks[0].asymmetry, 0.08, 0.005))
  assert_true(
    approx(fit_au.peaks[1].asymmetry, fit_au.peaks[0].asymmetry, 1.0e-12),
  )
  assert_true(
    approx(fit_au.peaks[1].area / fit_au.peaks[0].area, 0.75, 1.0e-12),
  )
}

///|
test "Scofield RSF lookup and stoichiometric TiO2 atomic-percent quantification" {
  let ti_ref = @xps.lookup_orbital("Ti 2p")
  let o_ref = @xps.lookup_orbital("O 1s")
  assert_true(approx(ti_ref.rsf_scofield, 7.810, 1.0e-6))
  assert_true(approx(o_ref.rsf_scofield, 2.930, 1.0e-6))

  // Stoichiometric TiO2: Area_Ti / RSF_Ti : Area_O / RSF_O = 1 : 2
  let quant = @xps.quantify_atomic_percent([
    @xps.QuantificationInput::new("TiO2_Ti", "Ti 2p", 1.0 * 7.810 * 1000.0),
    @xps.QuantificationInput::new("TiO2_O", "O 1s", 2.0 * 2.930 * 1000.0),
  ])
  assert_eq(quant.length(), 2)
  assert_true(approx(quant[0].atomic_percent, 33.333333, 1.0e-3))
  assert_true(approx(quant[1].atomic_percent, 66.666667, 1.0e-3))
}

///|
test "XPS XY/CSV and VAMAS ISO 14976 (.vms) parsers including KE-to-BE conversion" {
  let csv =
    #|# C 1s high-resolution scan (descending BE)
    #|Binding Energy (eV), Counts/s
    #|286.0, 320.0
    #|285.0, 980.0
    #|284.0, 410.0
    #|
  let sp_csv = @xps.parse_xps_xy(csv)
  assert_eq(sp_csv.length(), 3)
  assert_true(approx(sp_csv.binding_energy[0], 284.0, 1.0e-9))
  assert_true(approx(sp_csv.intensity[1], 980.0, 1.0e-9))

  // Minimal valid ISO 14976 VAMAS block using Kinetic Energy axis (Al Ka = 1486.68 eV)
  let vms =
    #|VAMAS Surface Chemical Analysis Standard Data Transfer Format 1988 May 4
    #|MoonMatlib Lab
    #|XPS-Spectrometer
    #|Researcher
    #|TiO2_Sample
    #|0
    #|NORM
    #|REGULAR
    #|1
    #|0
    #|0
    #|0
    #|0
    #|0
    #|1
    #|C 1s
    #|TiO2_Sample
    #|2026
    #|12
    #|13
    #|10
    #|0
    #|0
    #|9
    #|0
    #|XPS
    #|Al Ka
    #|1486.68
    #|150.0
    #|0.5
    #|0.5
    #|54.7
    #|0.0
    #|FAT
    #|20.0
    #|1.0
    #|4.5
    #|0.0
    #|0.5
    #|0.5
    #|0.0
    #|0.0
    #|C
    #|1s
    #|-1
    #|Kinetic Energy
    #|eV
    #|1200.68
    #|0.5
    #|1
    #|Intensity
    #|c/s
    #|pulse counting
    #|0.1
    #|5
    #|0.0
    #|0.0
    #|0.0
    #|0.0
    #|0
    #|4
    #|100.0
    #|950.0
    #|120.0
    #|450.0
    #|950.0
    #|100.0
    #|
  let blocks = @xps.parse_vamas(vms)
  assert_eq(blocks.length(), 1)
  assert_eq(blocks[0].block_id, "C 1s")
  assert_eq(blocks[0].species, "C")
  assert_eq(blocks[0].transition, "1s")
  // KE = [1200.68, 1201.18, 1201.68, 1202.18] -> BE = [286.0, 285.5, 285.0, 284.5] -> ascending [284.5..286.0]
  assert_eq(blocks[0].spectrum.length(), 4)
  assert_true(approx(blocks[0].spectrum.binding_energy[0], 284.5, 1.0e-6))
  assert_true(approx(blocks[0].spectrum.binding_energy[3], 286.0, 1.0e-6))
  assert_true(approx(blocks[0].spectrum.intensity[1], 950.0, 1.0e-6))
}
