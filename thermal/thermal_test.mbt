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
/// Solves the exact first-order Arrhenius peak temperature condition
/// `E_a * beta / (R * T_p^2) = A * exp(-E_a / (R * T_p))` for `T_p` in Kelvin via Newton-Raphson.
fn exact_arrhenius_peak_k(
  ea_j_mol : Double,
  pre_exp_min1 : Double,
  beta_k_min : Double,
) -> Double {
  let rhs_const = @math.ln(
    pre_exp_min1 * @thermal.GAS_CONST_J_MOL_K / (ea_j_mol * beta_k_min),
  )
  let mut t = 500.0
  for _iter = 0; _iter < 50; _iter = _iter + 1 {
    // f(T) = E_a / (R * T) - 2 * ln(T) - rhs_const = 0
    let f = ea_j_mol / (@thermal.GAS_CONST_J_MOL_K * t) -
      2.0 * @math.ln(t) -
      rhs_const
    let df = -ea_j_mol / (@thermal.GAS_CONST_J_MOL_K * t * t) - 2.0 / t
    let dt = f / df
    t -= dt
    if dt.abs() < 1.0e-12 {
      break
    }
  }
  t
}

///|
/// Simulates an exact first-order non-isothermal TGA curve:
/// `d(alpha)/dT = (A / beta) * exp(-E_a / (R * T)) * (1 - alpha)`
/// by integrating `exp(-E_a / (R * T))` over each temperature step with 4-subinterval Simpson quadrature.
fn simulate_arrhenius_tga(
  ea_kj_mol : Double,
  pre_exp_min1 : Double,
  beta_k_min : Double,
  t_start_c : Double,
  t_end_c : Double,
  step_c : Double,
  residual_pct : Double,
) -> @thermal.TgaCurve raise @thermal.ThermalError {
  let ea_j = ea_kj_mol * 1000.0
  let n = ((t_end_c - t_start_c) / step_c + 1.0e-9).floor().to_int() + 1
  let temps = Array::make(n, 0.0)
  let masses = Array::make(n, 0.0)
  let sub = 4
  let mut integral = 0.0
  let loss_span = 100.0 - residual_pct
  for i = 0; i < n; i = i + 1 {
    let tc = t_start_c + i.to_double() * step_c
    temps[i] = tc
    if i > 0 {
      let t0 = temps[i - 1] + 273.15
      let t1 = tc + 273.15
      let h = (t1 - t0) / sub.to_double()
      // Composite Simpson over 4 subintervals
      let mut seg = 0.0
      for k = 0; k <= sub; k = k + 1 {
        let tk = t0 + k.to_double() * h
        let w = if k == 0 || k == sub {
          1.0
        } else if k % 2 == 1 {
          4.0
        } else {
          2.0
        }
        seg += w * @math.exp(-ea_j / (@thermal.GAS_CONST_J_MOL_K * tk))
      }
      integral += seg * h / 3.0
    }
    let alpha = 1.0 - @math.exp(-(pre_exp_min1 / beta_k_min) * integral)
    masses[i] = 100.0 - loss_span * alpha
  }
  @thermal.TgaCurve::new(temps, masses, heating_rate_k_min=beta_k_min)
}

///|
test "TGA 2-step CaC2O4.H2O dehydration and CO release recovery" {
  // Synthetic CaC2O4.H2O (M = 146.11 g/mol):
  // Step 1 (-H2O, 12.33%): Tp = 180 C, w1 = 10 C -> onset = 170 C, endset = 190 C
  // Step 2 (-CO,  19.17%): Tp = 480 C, w2 = 15 C -> onset = 465 C, endset = 495 C
  // Residual (CaCO3 at 620 C): 68.50%
  let dm1 = 12.33
  let tp1 = 180.0
  let w1 = 10.0
  let dm2 = 19.17
  let tp2 = 480.0
  let w2 = 15.0
  let m0_mg = 12.5

  let n = 601 // 20 C to 620 C at 1.0 C step
  let temps = Array::makei(n, fn(i) { 20.0 + i.to_double() })
  let mass_mg = Array::makei(n, fn(i) {
    let t = temps[i]
    let pct = 100.0 -
      0.5 * dm1 * (1.0 + @math.tanh((t - tp1) / w1)) -
      0.5 * dm2 * (1.0 + @math.tanh((t - tp2) / w2))
    m0_mg * pct / 100.0
  })

  let curve = @thermal.TgaCurve::from_mass_mg(
    temps,
    mass_mg,
    heating_rate_k_min=10.0,
    initial_mass_mg=m0_mg,
  )
  assert_eq(curve.length(), n)

  let res = @thermal.analyze_tga(
    curve,
    smooth_window=9,
    min_step_loss_pct=1.0,
    dtg_threshold_fraction=0.05,
  )
  assert_eq(res.dtg_pct_per_c.length(), n)
  assert_eq(res.steps.length(), 2)

  // Step 1 verification: dehydration (-H2O)
  let s1 = res.steps[0]
  assert_true(approx(s1.peak_dtg_c, tp1, 0.2))
  assert_true(approx(s1.onset_c, tp1 - w1, 0.5))
  assert_true(approx(s1.endset_c, tp1 + w1, 0.5))
  assert_true(approx(s1.mass_loss_pct, dm1, 0.15))
  assert_true(rel_approx(s1.max_dtg_pct_per_c, dm1 / (2.0 * w1), 0.02))

  // Step 2 verification: CO release
  let s2 = res.steps[1]
  assert_true(approx(s2.peak_dtg_c, tp2, 0.2))
  assert_true(approx(s2.onset_c, tp2 - w2, 0.5))
  assert_true(approx(s2.endset_c, tp2 + w2, 0.5))
  assert_true(approx(s2.mass_loss_pct, dm2, 0.15))
  assert_true(rel_approx(s2.max_dtg_pct_per_c, dm2 / (2.0 * w2), 0.02))

  // Total mass loss & residual mass
  assert_true(approx(res.total_mass_loss_pct, dm1 + dm2, 0.05))
  assert_true(approx(res.residual_mass_pct, 100.0 - dm1 - dm2, 0.05))
}

///|
test "TGA non-uniform grid DTG and partially overlapping steps" {
  // Irregularly spaced temperature grid with two partially overlapping steps
  let temps : Array[Double] = []
  let mut t = 100.0
  while t <= 400.0 {
    temps.push(t)
    t += if t >= 190.0 && t <= 310.0 { 0.8 } else { 1.5 }
  }
  let n = temps.length()
  let masses = Array::makei(n, fn(i) {
    let x = temps[i]
    100.0 -
    0.5 * 20.0 * (1.0 + @math.tanh((x - 220.0) / 10.0)) -
    0.5 * 30.0 * (1.0 + @math.tanh((x - 270.0) / 12.0))
  })
  let curve = @thermal.TgaCurve::new(temps, masses, heating_rate_k_min=15.0)
  let dtg = @thermal.compute_dtg(curve, smooth_window=9, poly_order=2)
  assert_eq(dtg.length(), n)

  let res = @thermal.analyze_tga(
    curve,
    smooth_window=9,
    min_step_loss_pct=2.0,
    dtg_threshold_fraction=0.05,
  )
  assert_eq(res.steps.length(), 2)
  assert_true(approx(res.steps[0].peak_dtg_c, 220.0, 1.0))
  assert_true(approx(res.steps[1].peak_dtg_c, 270.0, 1.0))
  assert_true(
    approx(res.steps[0].mass_loss_pct + res.steps[1].mass_loss_pct, 50.0, 1.0),
  )
}

///|
test "DSC analytic tanh glass transition recovers exact Tg, onset, endset, and Delta Cp" {
  // Polystyrene-like glass transition:
  // Tg = 105.0 C, half-width w = 4.0 C -> onset = 101.0 C, endset = 109.0 C
  // Delta Cp = 0.35 J/(g*K), beta = 10.0 K/min -> Delta q = 0.35 * (10 / 60) mW/mg
  let tg_true = 105.0
  let w = 4.0
  let beta = 10.0
  let dcp_true = 0.35
  let dq_true = dcp_true * (beta / 60.0)

  let n = 321 // 40 C to 200 C at 0.5 C step
  let temps = Array::makei(n, fn(i) { 40.0 + 0.5 * i.to_double() })
  let q_endo_up = Array::makei(n, fn(i) {
    let t = temps[i]
    // Realistic sloped glassy/rubbery heat capacity baseline + tanh step
    let base = 0.12 + 0.0004 * (t - 40.0)
    base + 0.5 * dq_true * (1.0 + @math.tanh((t - tg_true) / w))
  })
  let q_exo_up = Array::makei(n, fn(i) { -q_endo_up[i] })

  let curve_endo = @thermal.DscCurve::new(
    temps,
    q_endo_up,
    heating_rate_k_min=beta,
    endo_up=true,
  )
  let res_endo = @thermal.analyze_glass_transition(curve_endo, 60.0, 150.0)
  assert_true(approx(res_endo.tg_midpoint_c, tg_true, 0.05))
  assert_true(approx(res_endo.tg_onset_c, tg_true - w, 0.25))
  assert_true(approx(res_endo.tg_endset_c, tg_true + w, 0.25))
  assert_true(rel_approx(res_endo.delta_cp_j_g_k, dcp_true, 0.005))

  // Verify identical results for exo-up convention (TA Instruments style)
  let curve_exo = @thermal.DscCurve::new(
    temps,
    q_exo_up,
    heating_rate_k_min=beta,
    endo_up=false,
  )
  let res_exo = @thermal.analyze_glass_transition(curve_exo, 60.0, 150.0)
  assert_true(approx(res_exo.tg_midpoint_c, res_endo.tg_midpoint_c, 1.0e-9))
  assert_true(approx(res_exo.tg_onset_c, res_endo.tg_onset_c, 1.0e-9))
  assert_true(approx(res_exo.tg_endset_c, res_endo.tg_endset_c, 1.0e-9))
  assert_true(approx(res_exo.delta_cp_j_g_k, res_endo.delta_cp_j_g_k, 1.0e-9))
}

///|
test "DSC Gaussian melting peak recovers exact Delta H (< 0.1%), onset, peak, endset, and crystallinity" {
  // Analytic Gaussian melting peak:
  // Delta H_m = 140.0 J/g, beta = 10.0 K/min = 1/6 K/s
  // Integral(q_peak dT) = Delta H_m * (beta / 60) = A * sigma * sqrt(2*pi)
  let dh_true = 140.0
  let beta = 10.0
  let tp_true = 165.0
  let sigma = 4.0
  let area_true = dh_true * (beta / 60.0)
  let amp = area_true / (sigma * (2.0 * @math.PI).sqrt())

  let n = 401 // 80 C to 280 C at 0.5 C step
  let temps = Array::makei(n, fn(i) { 80.0 + 0.5 * i.to_double() })
  let q_melt = Array::makei(n, fn(i) {
    let t = temps[i]
    let bg = 0.08 + 0.0005 * (t - 80.0)
    let z = (t - tp_true) / sigma
    bg + amp * @math.exp(-0.5 * z * z)
  })
  let curve = @thermal.DscCurve::new(
    temps,
    q_melt,
    heating_rate_k_min=beta,
    endo_up=true,
  )
  // Window [135, 195] spans +/- 7.5 sigma so Gaussian tails are < 1e-12
  let peak = @thermal.analyze_dsc_peak(
    curve,
    135.0,
    195.0,
    sigmoidal_baseline=false,
  )
  assert_true(peak.is_endothermic)
  assert_eq(peak.baseline.length(), n)
  assert_true(rel_approx(peak.enthalpy_j_g, dh_true, 0.001)) // < 0.1%
  assert_true(approx(peak.peak_c, tp_true, 0.05))
  // Exact tangent intersections for Gaussian: Tp - 2*sigma and Tp + 2*sigma
  assert_true(approx(peak.onset_c, tp_true - 2.0 * sigma, 0.25))
  assert_true(approx(peak.endset_c, tp_true + 2.0 * sigma, 0.25))

  // Exothermic cold-crystallization peak (Delta H_c = -35.0 J/g) with endo_up=false
  let dh_c_true = -35.0
  let tc_true = 115.0
  let sigma_c = 3.5
  let amp_c = dh_c_true.abs() *
    (beta / 60.0) /
    (sigma_c * (2.0 * @math.PI).sqrt())
  let q_cryst_exo_up = Array::makei(n, fn(i) {
    let t = temps[i]
    let z = (t - tc_true) / sigma_c
    // In exo-up convention, an exothermic peak points UP (+amp_c)
    0.05 + amp_c * @math.exp(-0.5 * z * z)
  })
  let cryst_curve = @thermal.DscCurve::new(
    temps,
    q_cryst_exo_up,
    heating_rate_k_min=beta,
    endo_up=false,
  )
  let cryst_peak = @thermal.analyze_dsc_peak(cryst_curve, 90.0, 140.0)
  assert_true(!cryst_peak.is_endothermic)
  assert_true(rel_approx(cryst_peak.enthalpy_j_g, dh_c_true, 0.001))
  assert_true(approx(cryst_peak.peak_c, tc_true, 0.05))

  // Degree of crystallinity: e.g. PE-like Delta H_m^0 = 293.0 J/g
  let xc = @thermal.crystallinity_percent(
    peak.enthalpy_j_g,
    293.0,
    delta_hc_j_g=cryst_peak.enthalpy_j_g,
  )
  let expected_xc = 100.0 * (dh_true - dh_c_true.abs()) / 293.0
  assert_true(rel_approx(xc, expected_xc, 0.002))
}

///|
test "DSC sigmoidal baseline recovers exact enthalpy across a Delta Cp step" {
  // Melting peak superimposed on a heat-capacity step:
  // q(T) = q_L + (q_R - q_L) * alpha(T) + peak(T)
  // where alpha(T) = 0.5 * (1 + tanh((T - Tp) / w)) and peak(T) = A * sech^2((T - Tp) / w) / (2*w)
  // Notice integral(peak(T) dT) = A exactly, and cumulative fraction of peak(T) is EXACTLY alpha(T)!
  let dh_true = 120.0
  let beta = 10.0
  let tp = 180.0
  let w = 4.0
  let area_true = dh_true * (beta / 60.0)
  let q_left = 0.10
  let q_right = 0.40

  let n = 301 // 120 C to 240 C at 0.4 C step
  let temps = Array::makei(n, fn(i) { 120.0 + 0.4 * i.to_double() })
  let q_sig = Array::makei(n, fn(i) {
    let t = temps[i]
    let u = (t - tp) / w
    let th = @math.tanh(u)
    let alpha = 0.5 * (1.0 + th)
    let sech2 = 1.0 - th * th
    let baseline_true = (1.0 - alpha) * q_left + alpha * q_right
    let peak_val = area_true * sech2 / (2.0 * w)
    baseline_true + peak_val
  })
  let curve = @thermal.DscCurve::new(
    temps,
    q_sig,
    heating_rate_k_min=beta,
    endo_up=true,
  )
  let res_sig = @thermal.analyze_dsc_peak(
    curve,
    130.0,
    230.0,
    sigmoidal_baseline=true,
  )
  assert_true(res_sig.is_endothermic)
  assert_true(rel_approx(res_sig.enthalpy_j_g, dh_true, 0.002))
  assert_true(approx(res_sig.peak_c, tp, 0.1))
}

///|
test "Exact Arrhenius kinetics across 4 heating rates: Kissinger, OFW, and KAS recover Ea = 150 kJ/mol" {
  let ea_true = 150.0 // kJ/mol
  let pre_exp_true = 1.0e15 // min^-1 (typical Eyring frequency factor)
  let betas = [5.0, 10.0, 20.0, 40.0]

  // Simulate exact first-order Arrhenius TGA curves at all 4 heating rates
  let curves : Array[@thermal.TgaCurve] = []
  let peak_temps_from_dtg : Array[Double] = []
  let peak_temps_exact : Array[Double] = []
  for i = 0; i < betas.length(); i = i + 1 {
    let beta = betas[i]
    let tp_exact_c = exact_arrhenius_peak_k(
        ea_true * 1000.0,
        pre_exp_true,
        beta,
      ) -
      273.15
    peak_temps_exact.push(tp_exact_c)
    let c = simulate_arrhenius_tga(
      ea_true, pre_exp_true, beta, 120.0, 360.0, 0.5, 20.0,
    )
    curves.push(c)
    let tga = @thermal.analyze_tga(c, smooth_window=9)
    assert_eq(tga.steps.length(), 1)
    assert_true(approx(tga.steps[0].peak_dtg_c, tp_exact_c, 0.3))
    peak_temps_from_dtg.push(tga.steps[0].peak_dtg_c)
  }

  // 1. Kissinger on exact analytical peaks: machine-precision Ea & A recovery
  let kiss_exact = @thermal.kissinger_analysis(betas, peak_temps_exact)
  assert_true(rel_approx(kiss_exact.activation_energy_kj_mol, ea_true, 1.0e-6))
  assert_true(rel_approx(kiss_exact.pre_exponential_min1, pre_exp_true, 1.0e-4))
  assert_true(kiss_exact.r_squared > 0.999999)
  assert_true(kiss_exact.ea_esd_kj_mol < 1.0e-4)

  // 2. Kissinger on DTG-detected peaks from simulated TGA curves: < 1% Ea error
  let kiss_dtg = @thermal.kissinger_analysis(betas, peak_temps_from_dtg)
  assert_true(rel_approx(kiss_dtg.activation_energy_kj_mol, ea_true, 0.01))
  assert_true(kiss_dtg.r_squared > 0.999)

  // 3. Model-free isoconversional OFW and KAS across alpha = 0.1 .. 0.9: both < 1% error!
  let iso = @thermal.isoconversional_analysis(curves)
  assert_eq(iso.alpha.length(), 9)
  for j = 0; j < iso.alpha.length(); j = j + 1 {
    assert_true(rel_approx(iso.ea_ofw_kj_mol[j], ea_true, 0.01))
    assert_true(rel_approx(iso.ea_kas_kj_mol[j], ea_true, 0.01))
    assert_true(iso.r2_ofw[j] > 0.9999)
    assert_true(iso.r2_kas[j] > 0.9999)
  }
}

///|
test "Error validation for invalid curves, ranges, and kinetic inputs" {
  // Non-monotonic temperature axis
  let mut caught = false
  let _ = @thermal.TgaCurve::new([100.0, 95.0, 110.0], [100.0, 99.0, 98.0]) catch {
    @thermal.InvalidCurve(_) => {
      caught = true
      @thermal.TgaCurve::new([100.0, 110.0], [100.0, 99.0])
    }
    _ => @thermal.TgaCurve::new([100.0, 110.0], [100.0, 99.0])
  }
  assert_true(caught)

  // Even Savitzky-Golay window rejected
  let valid_tga = @thermal.TgaCurve::new([100.0, 110.0, 120.0, 130.0, 140.0], [
    100.0, 98.0, 95.0, 92.0, 90.0,
  ])
  let mut caught_win = false
  let _ = @thermal.compute_dtg(valid_tga, smooth_window=4) catch {
    @thermal.InvalidParameter(_) => {
      caught_win = true
      []
    }
    _ => []
  }
  assert_true(caught_win)

  // Kissinger requires at least 3 heating rates
  let mut caught_kiss = false
  let _ = @thermal.kissinger_analysis([5.0, 10.0], [200.0, 215.0]) catch {
    @thermal.InvalidParameter(_) => {
      caught_kiss = true
      {
        activation_energy_kj_mol: 0.0,
        ea_esd_kj_mol: 0.0,
        pre_exponential_min1: 0.0,
        slope: 0.0,
        intercept: 0.0,
        r_squared: 0.0,
      }
    }
    _ =>
      {
        activation_energy_kj_mol: 0.0,
        ea_esd_kj_mol: 0.0,
        pre_exponential_min1: 0.0,
        slope: 0.0,
        intercept: 0.0,
        r_squared: 0.0,
      }
  }
  assert_true(caught_kiss)

  // Crystallinity rejects non-positive reference enthalpy
  let mut caught_xc = false
  let _ = @thermal.crystallinity_percent(50.0, 0.0) catch {
    @thermal.InvalidParameter(_) => {
      caught_xc = true
      0.0
    }
    _ => 0.0
  }
  assert_true(caught_xc)
}

///|
test "Thermal XY/CSV/TSV parsers: parse_tga_xy and parse_dsc_xy" {
  // TGA in mass % (CSV with comments & headers)
  let tga_pct_csv =
    #|# TGA thermogram at 10 K/min
    #|Temp_C, Mass_pct
    #|50.0, 100.0
    #|150.0, 95.5
    #|300.0, 62.0
    #|500.0, 24.5
    #|
  let tga1 = @thermal.parse_tga_xy(tga_pct_csv, 10.0)
  assert_eq(tga1.length(), 4)
  assert_true(approx(tga1.heating_rate_k_min, 10.0, 1.0e-12))
  assert_true(approx(tga1.temp_c[0], 50.0, 1.0e-12))
  assert_true(approx(tga1.mass_pct[3], 24.5, 1.0e-12))

  // TGA in raw mass mg (TSV heating scan normalized to 100% at initial mass)
  let tga_mg_tsv =
    #|# Raw mass in mg
    #|T(C)	m(mg)
    #|100.0	8.0
    #|250.0	6.0
    #|400.0	4.0
    #|
  let tga2 = @thermal.parse_tga_xy(tga_mg_tsv, 20.0, is_mass_mg=true)
  assert_eq(tga2.length(), 3)
  assert_true(approx(tga2.temp_c[0], 100.0, 1.0e-12))
  assert_true(approx(tga2.mass_pct[0], 100.0, 1.0e-12))
  assert_true(approx(tga2.mass_pct[1], 75.0, 1.0e-12))
  assert_true(approx(tga2.mass_pct[2], 50.0, 1.0e-12))

  // DSC whitespace/CSV with endo_up = false
  let dsc_txt =
    #|// DSC cooling/heating trace
    #|Temp_C   HeatFlow_mW_mg
    #|30.0     -0.12
    #|80.0     -0.15
    #|130.0    -0.42
    #|
  let dsc = @thermal.parse_dsc_xy(dsc_txt, 5.0, endo_up=false)
  assert_eq(dsc.length(), 3)
  assert_eq(dsc.endo_up, false)
  assert_true(approx(dsc.heating_rate_k_min, 5.0, 1.0e-12))
  assert_true(approx(dsc.temp_c[2], 130.0, 1.0e-12))
  assert_true(approx(dsc.heat_flow_mw_mg[2], -0.42, 1.0e-12))
}

///|
test "ASTM E1269 sapphire-standard specific heat capacity Cp(T) exact recovery" {
  // Synthetic DSC runs with instrument sensitivity S(T), heating rate beta = 10/60 K/s,
  // and non-zero blank pan baseline drift q_blank(T).
  let beta_k_s = 10.0 / 60.0
  let m_sample = 12.4
  let m_sapphire = 25.8
  let sapphire_cp = [0.775, 0.855, 0.922, 0.978, 1.024]
  let true_sample_cp = [1.18, 1.32, 1.49, 1.65, 1.74]
  let blank_mw = [0.15, 0.22, 0.28, 0.31, 0.37]
  let sensitivity = [0.94, 0.96, 0.97, 0.95, 0.93]
  let n = sapphire_cp.length()
  let sapphire_mw = Array::makei(n, fn(i) {
    blank_mw[i] + sensitivity[i] * m_sapphire * sapphire_cp[i] * beta_k_s
  })
  let sample_mw = Array::makei(n, fn(i) {
    blank_mw[i] + sensitivity[i] * m_sample * true_sample_cp[i] * beta_k_s
  })

  let cp_calc = @thermal.compute_specific_heat_cp(
    sample_mw, blank_mw, sapphire_mw, sapphire_cp, m_sample, m_sapphire,
  )
  assert_eq(cp_calc.length(), n)
  for i = 0; i < n; i = i + 1 {
    assert_true(approx(cp_calc[i], true_sample_cp[i], 1.0e-12))
  }

  // Exo-up (negated heat flow) must yield identical Cp(T)
  let neg_sample = Array::makei(n, fn(i) { -sample_mw[i] })
  let neg_blank = Array::makei(n, fn(i) { -blank_mw[i] })
  let neg_sapphire = Array::makei(n, fn(i) { -sapphire_mw[i] })
  let cp_exo = @thermal.compute_specific_heat_cp(
    neg_sample, neg_blank, neg_sapphire, sapphire_cp, m_sample, m_sapphire,
  )
  for i = 0; i < n; i = i + 1 {
    assert_true(approx(cp_exo[i], true_sample_cp[i], 1.0e-12))
  }

  // Zero (sapphire - blank) denominator raises AnalysisFailed
  let mut caught_denom = false
  let _ = @thermal.compute_specific_heat_cp(
    [1.0],
    [0.5],
    [0.5],
    [0.8],
    10.0,
    20.0,
  ) catch {
    @thermal.AnalysisFailed(_) => {
      caught_denom = true
      []
    }
    _ => []
  }
  assert_true(caught_denom)
}

///|
test "Cooling scans (descending temperature) are rejected with clear heating-scan errors in TGA and DSC" {
  // 1. TgaCurve::new rejects cooling scan with message stating heating scan / strictly ascending temp_c
  let mut tga_new_msg = ""
  try {
    let _ = @thermal.TgaCurve::new([300.0, 250.0, 200.0, 150.0, 100.0], [
      80.0, 82.0, 85.0, 90.0, 100.0,
    ])
  } catch {
    @thermal.InvalidCurve(msg) => tga_new_msg = msg
    _ => ()
  }
  assert_true(tga_new_msg.contains("heating scan"))
  assert_true(tga_new_msg.contains("non-decreasing"))

  // 2. DscCurve::new rejects cooling scan with message stating heating scan / non-decreasing temp_c
  let mut dsc_new_msg = ""
  try {
    let _ = @thermal.DscCurve::new([200.0, 180.0, 160.0, 140.0, 120.0, 100.0], [
      0.10, 0.12, 0.25, 0.18, 0.12, 0.10,
    ])
  } catch {
    @thermal.InvalidCurve(msg) => dsc_new_msg = msg
    _ => ()
  }
  assert_true(dsc_new_msg.contains("heating scan"))
  assert_true(dsc_new_msg.contains("non-decreasing"))

  // 3. Direct struct literal cooling scans passed to compute_dtg, analyze_tga,
  //    analyze_glass_transition, and analyze_dsc_peak are also rejected with InvalidCurve
  let cooling_tga : @thermal.TgaCurve = {
    temp_c: [300.0, 250.0, 200.0, 150.0, 100.0],
    mass_pct: [80.0, 82.0, 85.0, 90.0, 100.0],
    heating_rate_k_min: 10.0,
  }
  let mut dtg_msg = ""
  try {
    let _ = @thermal.compute_dtg(cooling_tga, smooth_window=3)
  } catch {
    @thermal.InvalidCurve(msg) => dtg_msg = msg
    _ => ()
  }
  assert_true(dtg_msg.contains("heating scan"))

  let mut analyze_tga_msg = ""
  try {
    let _ = @thermal.analyze_tga(cooling_tga, smooth_window=3)
  } catch {
    @thermal.InvalidCurve(msg) => analyze_tga_msg = msg
    _ => ()
  }
  assert_true(analyze_tga_msg.contains("heating scan"))

  let cooling_dsc : @thermal.DscCurve = {
    temp_c: [200.0, 180.0, 160.0, 140.0, 120.0, 100.0],
    heat_flow_mw_mg: [0.10, 0.12, 0.25, 0.18, 0.12, 0.10],
    heating_rate_k_min: 10.0,
    endo_up: true,
  }
  let mut tg_msg = ""
  try {
    let _ = @thermal.analyze_glass_transition(cooling_dsc, 100.0, 200.0)
  } catch {
    @thermal.InvalidCurve(msg) => tg_msg = msg
    _ => ()
  }
  assert_true(tg_msg.contains("heating scan"))

  let mut peak_msg = ""
  try {
    let _ = @thermal.analyze_dsc_peak(cooling_dsc, 100.0, 200.0)
  } catch {
    @thermal.InvalidCurve(msg) => peak_msg = msg
    _ => ()
  }
  assert_true(peak_msg.contains("heating scan"))
}

///|
test "P1-A & P2-4: parse_dsc_xy/parse_tga_xy reject cooling & heat-cool-heat; duplicate T merges cleanly" {
  // P1-A: Cooling DSC scan must NOT be silently sorted into a heating scan
  let cooling_csv = "300,1.0\n290,1.1\n280,1.5\n270,2.5\n260,1.4\n250,1.1\n240,1.0\n"
  let mut dsc_cool_err = false
  try {
    let _ = @thermal.parse_dsc_xy(cooling_csv, 10.0)
  } catch {
    @thermal.InvalidCurve(_) => dsc_cool_err = true
    _ => ()
  }
  assert_true(dsc_cool_err)

  let mut tga_cool_err = false
  try {
    let _ = @thermal.parse_tga_xy(
      "300,80.0\n250,85.0\n200,90.0\n150,95.0\n100,100.0\n", 10.0,
    )
  } catch {
    @thermal.InvalidCurve(_) => tga_cool_err = true
    _ => ()
  }
  assert_true(tga_cool_err)

  // P1-A: Heat -> cool -> heat 3-segment scan must also be rejected
  let hch_csv = "50,1.0\n100,1.2\n150,1.5\n120,1.3\n80,1.1\n120,1.4\n180,1.6\n"
  let mut hch_err = false
  try {
    let _ = @thermal.parse_dsc_xy(hch_csv, 10.0)
  } catch {
    @thermal.InvalidCurve(_) => hch_err = true
    _ => ()
  }
  assert_true(hch_err)

  // P2-4: Consecutive duplicate temperatures (e.g. 0.01 C logger resolution) merge by averaging
  let dup_tga = @thermal.parse_tga_xy(
    "50.0,100.0\n50.0,99.6\n60.0,98.0\n70.0,95.0\n70.0,94.0\n70.0,93.0\n80.0,90.0\n",
    1.0,
  )
  assert_eq(dup_tga.temp_c.length(), 4)
  assert_true((dup_tga.temp_c[0] - 50.0).abs() < 1.0e-12)
  assert_true((dup_tga.mass_pct[0] - 99.8).abs() < 1.0e-12)
  assert_true((dup_tga.temp_c[2] - 70.0).abs() < 1.0e-12)
  assert_true((dup_tga.mass_pct[2] - 94.0).abs() < 1.0e-12)

  let dup_dsc = @thermal.DscCurve::new([100.0, 100.0, 110.0, 120.0, 120.0], [
    0.2, 0.4, 0.5, 0.8, 1.0,
  ])
  assert_eq(dup_dsc.temp_c.length(), 3)
  assert_true((dup_dsc.heat_flow_mw_mg[0] - 0.3).abs() < 1.0e-12)
  assert_true((dup_dsc.heat_flow_mw_mg[2] - 0.9).abs() < 1.0e-12)
}

///|
test "isoconversional_analysis validates raw TgaCurve struct literals (empty, mismatched, cooling, non-positive beta)" {
  let valid1 = @thermal.TgaCurve::new(
    [100.0, 200.0, 300.0, 400.0],
    [100.0, 80.0, 40.0, 10.0],
    heating_rate_k_min=5.0,
  )
  let valid2 = @thermal.TgaCurve::new(
    [100.0, 210.0, 315.0, 420.0],
    [100.0, 80.0, 40.0, 10.0],
    heating_rate_k_min=10.0,
  )

  // Empty TgaCurve struct literal -> InvalidCurve (must not panic)
  let empty_curve : @thermal.TgaCurve = {
    temp_c: [],
    mass_pct: [],
    heating_rate_k_min: 20.0,
  }
  let mut caught_empty = false
  try {
    let _ = @thermal.isoconversional_analysis([valid1, valid2, empty_curve], alphas=[
      0.5,
    ])
  } catch {
    @thermal.InvalidCurve(_) => caught_empty = true
    _ => ()
  }
  assert_true(caught_empty)

  // Mismatched lengths -> InvalidCurve
  let mismatch_curve : @thermal.TgaCurve = {
    temp_c: [100.0, 200.0, 300.0],
    mass_pct: [100.0, 50.0],
    heating_rate_k_min: 20.0,
  }
  let mut caught_mismatch = false
  try {
    let _ = @thermal.isoconversional_analysis(
      [valid1, valid2, mismatch_curve],
      alphas=[0.5],
    )
  } catch {
    @thermal.InvalidCurve(_) => caught_mismatch = true
    _ => ()
  }
  assert_true(caught_mismatch)

  // Cooling curve -> InvalidCurve
  let cooling_curve : @thermal.TgaCurve = {
    temp_c: [400.0, 300.0, 200.0, 100.0],
    mass_pct: [100.0, 80.0, 40.0, 10.0],
    heating_rate_k_min: 20.0,
  }
  let mut caught_cooling = false
  try {
    let _ = @thermal.isoconversional_analysis([valid1, valid2, cooling_curve], alphas=[
      0.5,
    ])
  } catch {
    @thermal.InvalidCurve(_) => caught_cooling = true
    _ => ()
  }
  assert_true(caught_cooling)

  // Non-positive heating rate -> InvalidParameter
  let bad_beta : @thermal.TgaCurve = {
    temp_c: [100.0, 200.0, 300.0, 400.0],
    mass_pct: [100.0, 80.0, 40.0, 10.0],
    heating_rate_k_min: -5.0,
  }
  let mut caught_beta = false
  try {
    let _ = @thermal.isoconversional_analysis([valid1, valid2, bad_beta], alphas=[
      0.5,
    ])
  } catch {
    @thermal.InvalidParameter(_) => caught_beta = true
    _ => ()
  }
  assert_true(caught_beta)
}
