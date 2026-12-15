///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
fn rel_approx(a : Double, b : Double, rel_tol : Double) -> Bool {
  let scale = if b.abs() > 1.0e-30 { b.abs() } else { 1.0 }
  (a - b).abs() / scale <= rel_tol
}

///|
test "Galvanostatic cycling: exact trapezoidal specific energy, CE, EE, mean voltage, and fade rate" {
  // Analytic charge curve: V_chg(Q) = 3.4 + 0.004 * Q for Q in [0, 200] mAh/g
  // Exact integral: int_0^200 (3.4 + 0.004 Q) dQ = 3.4*200 + 0.002*200^2 = 680 + 80 = 760 Wh/kg
  // Exact mean charge voltage: 760 / 200 = 3.80 V
  let q_chg = Array::makei(101, fn(i) { i.to_double() * 2.0 })
  let v_chg = Array::makei(101, fn(i) { 3.4 + 0.004 * q_chg[i] })

  // Analytic discharge curve: V_dis(Q) = 4.0 - 0.004 * Q for Q in [0, 190] mAh/g
  // Exact integral: int_0^190 (4.0 - 0.004 Q) dQ = 4.0*190 - 0.002*190^2 = 760 - 72.2 = 687.8 Wh/kg
  // Exact mean discharge voltage: 687.8 / 190 = 3.62 V
  let q_dis = Array::makei(96, fn(i) { i.to_double() * 2.0 })
  let v_dis = Array::makei(96, fn(i) { 4.0 - 0.004 * q_dis[i] })

  let chg = @electrochem.HalfCycle::new(v_chg, q_chg)
  let dis = @electrochem.HalfCycle::new(v_dis, q_dis)
  let c1 = @electrochem.CycleData::new(1, chg, dis)
  let m1 = @electrochem.analyze_cycle(c1)

  assert_eq(m1.cycle_number, 1)
  assert_true(approx(m1.charge_capacity_mah_g, 200.0, 1.0e-12))
  assert_true(approx(m1.discharge_capacity_mah_g, 190.0, 1.0e-12))
  assert_true(approx(m1.coulombic_efficiency_pct, 95.0, 1.0e-12))
  assert_true(approx(m1.charge_energy_wh_kg, 760.0, 1.0e-10))
  assert_true(approx(m1.discharge_energy_wh_kg, 687.8, 1.0e-10))
  assert_true(approx(m1.energy_efficiency_pct, 100.0 * 687.8 / 760.0, 1.0e-10))
  assert_true(approx(m1.mean_charge_voltage_v, 3.80, 1.0e-12))
  assert_true(approx(m1.mean_discharge_voltage_v, 3.62, 1.0e-12))
  assert_true(approx(m1.voltage_hysteresis_v, 0.18, 1.0e-12))

  // Also verify decreasing-capacity SOC representation produces identical discharge energy/mean voltage
  let q_dis_rev = Array::makei(96, fn(i) { 190.0 - i.to_double() * 2.0 })
  let v_dis_rev = Array::makei(96, fn(i) {
    4.0 - 0.004 * (190.0 - q_dis_rev[i])
  })
  let dis_rev = @electrochem.HalfCycle::new(v_dis_rev, q_dis_rev)
  let m1_rev = @electrochem.analyze_cycle(
    @electrochem.CycleData::new(1, chg, dis_rev),
  )
  assert_true(approx(m1_rev.discharge_capacity_mah_g, 190.0, 1.0e-12))
  assert_true(approx(m1_rev.discharge_energy_wh_kg, 687.8, 1.0e-10))
  assert_true(approx(m1_rev.mean_discharge_voltage_v, 3.62, 1.0e-12))

  // Multi-cycle summary: exact 2%/cycle linear fade over 6 cycles (100% -> 90%)
  let cycles : Array[@electrochem.CycleData] = []
  for k = 0; k < 6; k = k + 1 {
    let q_d = 200.0 * (1.0 - 0.02 * k.to_double())
    let q_c = q_d / 0.995
    let hc_c = @electrochem.HalfCycle::new([3.5, 4.1], [0.0, q_c])
    let hc_d = @electrochem.HalfCycle::new([4.0, 3.4], [0.0, q_d])
    cycles.push(@electrochem.CycleData::new(k + 1, hc_c, hc_d))
  }
  let summary = @electrochem.analyze_cycling(cycles)
  assert_eq(summary.cycles.length(), 6)
  assert_true(approx(summary.initial_discharge_mah_g, 200.0, 1.0e-12))
  assert_true(approx(summary.final_discharge_mah_g, 180.0, 1.0e-12))
  assert_true(approx(summary.capacity_retention_pct, 90.0, 1.0e-12))
  assert_true(approx(summary.avg_coulombic_efficiency_pct, 99.5, 1.0e-10))
  assert_true(approx(summary.fade_rate_pct_per_cycle, 2.0, 1.0e-12))
}

///|
test "Differential capacity dQ/dV plateau peak recovery and dV/dQ analytical derivative" {
  // Two-plateau analytic charge curve whose exact dQ/dV is a sum of two Lorentzians
  // centered at V1 = 3.55 V (HWHM g1 = 0.05 V, capacity A1 = 80 mAh/g)
  // and V2 = 3.95 V (HWHM g2 = 0.06 V, capacity A2 = 100 mAh/g), plus linear slope c = 15 mAh/(g*V).
  let v1 = 3.55
  let g1 = 0.05
  let a1 = 80.0
  let v2 = 3.95
  let g2 = 0.06
  let a2 = 100.0
  let c_lin = 15.0
  let n_pts = 501
  let vs = Array::makei(n_pts, fn(i) { 3.2 + 1.1 * i.to_double() / 500.0 })
  let q_of_v = fn(v : Double) {
    a1 * (@math.atan((v - v1) / g1) / @math.PI + 0.5) +
    a2 * (@math.atan((v - v2) / g2) / @math.PI + 0.5) +
    c_lin * (v - 3.2)
  }
  let exact_dqdv = fn(v : Double) {
    let d1 = (v - v1) / g1
    let d2 = (v - v2) / g2
    a1 / (@math.PI * g1 * (1.0 + d1 * d1)) +
    a2 / (@math.PI * g2 * (1.0 + d2 * d2)) +
    c_lin
  }
  let qs = Array::makei(n_pts, fn(i) { q_of_v(vs[i]) })
  let charge_hc = @electrochem.HalfCycle::new(vs, qs)
  let dqdv_res = @electrochem.compute_dqdv(
    charge_hc,
    voltage_step_v=0.005,
    smooth_window=9,
    poly_order=2,
  )
  assert_eq(dqdv_res.peak_voltages_v.length(), 2)
  assert_true(approx(dqdv_res.peak_voltages_v[0], v1, 0.006))
  assert_true(approx(dqdv_res.peak_voltages_v[1], v2, 0.006))
  assert_true(rel_approx(dqdv_res.peak_values[0], exact_dqdv(v1), 0.04))
  assert_true(rel_approx(dqdv_res.peak_values[1], exact_dqdv(v2), 0.04))

  // Cubic Savitzky-Golay (poly_order=3) eliminates 3rd-order derivative bias for <0.5% peak accuracy
  let dqdv_cubic = @electrochem.compute_dqdv(
    charge_hc,
    voltage_step_v=0.005,
    smooth_window=9,
    poly_order=3,
  )
  assert_eq(dqdv_cubic.peak_voltages_v.length(), 2)
  assert_true(rel_approx(dqdv_cubic.peak_values[0], exact_dqdv(v1), 0.005))
  assert_true(rel_approx(dqdv_cubic.peak_values[1], exact_dqdv(v2), 0.005))

  // Discharge curve (voltage descends 4.3 -> 3.2 while cumulative discharge capacity ascends 0 -> Q_max)
  // gives negative dQ/dV peaks at the exact same plateau voltages!
  let q_max = q_of_v(4.3)
  let vs_dis = Array::makei(n_pts, fn(i) { vs[n_pts - 1 - i] })
  let qs_dis = Array::makei(n_pts, fn(i) { q_max - q_of_v(vs_dis[i]) })
  let dis_hc = @electrochem.HalfCycle::new(vs_dis, qs_dis)
  let dqdv_dis = @electrochem.compute_dqdv(
    dis_hc,
    voltage_step_v=0.005,
    smooth_window=9,
    poly_order=2,
  )
  assert_eq(dqdv_dis.peak_voltages_v.length(), 2)
  assert_true(approx(dqdv_dis.peak_voltages_v[0], v1, 0.006))
  assert_true(approx(dqdv_dis.peak_voltages_v[1], v2, 0.006))
  assert_true(dqdv_dis.peak_values[0] < 0.0)
  assert_true(dqdv_dis.peak_values[1] < 0.0)
  assert_true(rel_approx(dqdv_dis.peak_values[0], -exact_dqdv(v1), 0.04))

  // dV/dQ exact recovery for quadratic V(Q) = 3.0 + 0.004*Q + 2e-5*Q^2
  // Savitzky-Golay poly_order=2 differentiates quadratics exactly!
  let q_poly = Array::makei(101, fn(i) { i.to_double() * 2.0 })
  let v_poly = Array::makei(101, fn(i) {
    let q = q_poly[i]
    3.0 + 0.004 * q + 2.0e-5 * q * q
  })
  let poly_hc = @electrochem.HalfCycle::new(v_poly, q_poly)
  let (q_grid, dv_dq) = @electrochem.compute_dvdq(
    poly_hc,
    capacity_step=2.0,
    smooth_window=9,
    poly_order=2,
  )
  assert_eq(q_grid.length(), dv_dq.length())
  for i = 5; i < q_grid.length() - 5; i = i + 1 {
    let expected = 0.004 + 4.0e-5 * q_grid[i]
    assert_true(approx(dv_dq[i], expected, 1.0e-9))
  }
}

///|
test "Cyclic voltammetry: peaks, Randles-Sevcik 2.686e5 constant, Dunn k1/k2, and power-law b-value" {
  // 1. Reversible 1e- CV peaks: E_1/2 = 0.250 V, Delta E_p = 0.059 V, |i_pa / i_pc| = 1.0
  let e_pa_true = 0.2795
  let e_pc_true = 0.2205
  let potentials : Array[Double] = []
  let currents : Array[Double] = []
  // Forward anodic sweep 0.0 -> 0.5 V
  for k = 0; k <= 100; k = k + 1 {
    let e = 0.0 + 0.5 * k.to_double() / 100.0
    let dx = (e - e_pa_true) / 0.03
    potentials.push(e)
    currents.push(2.5e-4 * @math.exp(-dx * dx))
  }
  // Reverse cathodic sweep 0.5 -> 0.0 V
  for k = 1; k <= 100; k = k + 1 {
    let e = 0.5 - 0.5 * k.to_double() / 100.0
    let dx = (e - e_pc_true) / 0.03
    potentials.push(e)
    currents.push(-2.5e-4 * @math.exp(-dx * dx))
  }
  let scan = @electrochem.CvScan::new(potentials, currents, 0.1)
  let pk = @electrochem.analyze_cv_peaks(scan)
  assert_true(approx(pk.e_pa_v, e_pa_true, 0.0055))
  assert_true(approx(pk.e_pc_v, e_pc_true, 0.0055))
  assert_true(approx(pk.delta_ep_v, 0.059, 0.01))
  assert_true(approx(pk.e_half_v, 0.250, 0.003))
  assert_true(approx(pk.peak_current_ratio, 1.0, 1.0e-3))

  // 2. Verify exact Randles-Sevcik constant 2.686e5 C mol^-1 V^(-1/2) at 298.15 K
  // Formula: I_p = (2.686484e5) * n^(3/2) * A * C * sqrt(D) * sqrt(nu)
  let rs_const_298 = 0.4463 *
    @electrochem.FARADAY_C_MOL *
    (@electrochem.FARADAY_C_MOL / (@electrochem.GAS_CONST_J_MOL_K * 298.15)).sqrt()
  assert_true(rel_approx(rs_const_298, 2.686e5, 3.0e-4))

  // Ferrocyanide benchmark: n=1, A=0.0707 cm^2 (3 mm GC), C=5e-6 mol/cm^3 (5 mM), D=7.6e-6 cm^2/s
  let d_true = 7.6e-6
  let n_e = 1.0
  let area = 0.0707
  let conc = 5.0e-6
  let scan_rates = [0.01, 0.025, 0.05, 0.1, 0.2, 0.5]
  let i_peaks = Array::makei(scan_rates.length(), fn(i) {
    rs_const_298 *
    @math.pow(n_e, 1.5) *
    area *
    conc *
    (d_true * scan_rates[i]).sqrt()
  })
  let rs = @electrochem.fit_randles_sevcik(
    scan_rates,
    i_peaks,
    n_e,
    area,
    conc,
    temp_k=298.15,
  )
  assert_true(rel_approx(rs.diffusion_cm2_s, d_true, 1.0e-10))
  assert_true(approx(rs.intercept_a, 0.0, 1.0e-12))
  assert_true(approx(rs.r_squared, 1.0, 1.0e-12))

  // Cathodic (negative) peak currents at elevated temperature (333.15 K)
  let temp_hot = 333.15
  let i_peaks_hot = Array::makei(scan_rates.length(), fn(i) {
    -0.4463 *
    n_e *
    @electrochem.FARADAY_C_MOL *
    area *
    conc *
    (n_e *
    @electrochem.FARADAY_C_MOL *
    scan_rates[i] *
    d_true /
    (@electrochem.GAS_CONST_J_MOL_K * temp_hot)).sqrt()
  })
  let rs_hot = @electrochem.fit_randles_sevcik(
    scan_rates,
    i_peaks_hot,
    n_e,
    area,
    conc,
    temp_k=temp_hot,
  )
  assert_true(rs_hot.slope_a_sqrt_s_v < 0.0)
  assert_true(rel_approx(rs_hot.diffusion_cm2_s, d_true, 1.0e-10))
  assert_true(approx(rs_hot.r_squared, 1.0, 1.0e-12))

  // 3. Dunn capacitive/diffusive exact recovery: i(V) = k1 * nu + k2 * sqrt(nu)
  let k1_true = 4.2e-3
  let k2_true = 1.5e-3
  let dunn_rates = [0.005, 0.01, 0.02, 0.05, 0.1]
  let dunn_currents = Array::makei(dunn_rates.length(), fn(i) {
    k1_true * dunn_rates[i] + k2_true * dunn_rates[i].sqrt()
  })
  let dunn = @electrochem.dunn_capacitive_analysis(
    dunn_rates, dunn_currents, 0.4,
  )
  assert_true(approx(dunn.potential_v, 0.4, 1.0e-12))
  assert_true(rel_approx(dunn.k1_capacitive, k1_true, 1.0e-10))
  assert_true(rel_approx(dunn.k2_diffusive, k2_true, 1.0e-10))
  assert_true(approx(dunn.r_squared, 1.0, 1.0e-12))
  assert_eq(dunn.capacitive_fractions.length(), dunn_rates.length())
  for i = 0; i < dunn_rates.length(); i = i + 1 {
    let expected_f = k1_true *
      dunn_rates[i] /
      (k1_true * dunn_rates[i] + k2_true * dunn_rates[i].sqrt())
    assert_true(approx(dunn.capacitive_fractions[i], expected_f, 1.0e-10))
  }
  // Capacitive fraction increases monotonically with scan rate
  assert_true(dunn.capacitive_fractions[4] > dunn.capacitive_fractions[0])

  // 4. Power-law b-value: exact recovery for diffusive (b=0.5), capacitive (b=1.0), and mixed (b=0.78)
  let i_diff = Array::makei(dunn_rates.length(), fn(i) {
    3.0e-3 * @math.pow(dunn_rates[i], 0.5)
  })
  let (b_diff, r2_diff) = @electrochem.power_law_b_value(dunn_rates, i_diff)
  assert_true(approx(b_diff, 0.5, 1.0e-12))
  assert_true(approx(r2_diff, 1.0, 1.0e-12))

  let i_cap = Array::makei(dunn_rates.length(), fn(i) {
    -8.0e-3 * @math.pow(dunn_rates[i], 1.0)
  })
  let (b_cap, r2_cap) = @electrochem.power_law_b_value(dunn_rates, i_cap)
  assert_true(approx(b_cap, 1.0, 1.0e-12))
  assert_true(approx(r2_cap, 1.0, 1.0e-12))

  let i_mix = Array::makei(dunn_rates.length(), fn(i) {
    5.0e-3 * @math.pow(dunn_rates[i], 0.78)
  })
  let (b_mix, r2_mix) = @electrochem.power_law_b_value(dunn_rates, i_mix)
  assert_true(approx(b_mix, 0.78, 1.0e-12))
  assert_true(approx(r2_mix, 1.0, 1.0e-12))
}

///|
test "Electrocatalysis: iR compensation, RHE conversion, Butler-Volmer Tafel, eta_10, and Cdl/ECSA" {
  // 1. iR compensation (100% and 85%, anodic and cathodic)
  let e_corr_100 = @electrochem.ir_compensate(
    [1.40, 1.50, 1.60],
    [0.01, 0.05, 0.10],
    2.0,
  )
  assert_true(approx(e_corr_100[0], 1.38, 1.0e-12))
  assert_true(approx(e_corr_100[1], 1.40, 1.0e-12))
  assert_true(approx(e_corr_100[2], 1.40, 1.0e-12))

  let e_corr_85 = @electrochem.ir_compensate(
    [-0.20, -0.30],
    [-0.02, -0.05],
    4.0,
    compensation_fraction=0.85,
  )
  assert_true(approx(e_corr_85[0], -0.20 + 0.85 * 0.08, 1.0e-12))
  assert_true(approx(e_corr_85[1], -0.30 + 0.85 * 0.20, 1.0e-12))

  // 2. RHE conversion: Ag/AgCl (0.197 V vs SHE) at pH 14, 298.15 K
  let nernst_298 = @electrochem.GAS_CONST_J_MOL_K *
    298.15 *
    @math.ln(10.0) /
    @electrochem.FARADAY_C_MOL
  assert_true(approx(nernst_298 * 1000.0, 59.15935, 1.0e-4))
  let e_rhe_14 = @electrochem.to_rhe(0.50, 0.197, 14.0, temp_k=298.15)
  assert_true(approx(e_rhe_14, 0.50 + 0.197 + 14.0 * nernst_298, 1.0e-12))

  // 3. Exact Butler-Volmer Tafel analysis at 298.15 K:
  // Case A: alpha = 1.0 -> b = 59.15935 mV/dec, j0 = 1.0e-3 mA/cm^2
  let j0_a = 1.0e-3
  let b_a_v = nernst_298 / 1.0
  let log_j_grid = [-2.0, -1.5, -1.0, -0.5, 0.0, 0.5, 1.0, 1.5]
  let js_a = Array::makei(log_j_grid.length(), fn(i) {
    @math.pow(10.0, log_j_grid[i])
  })
  let etas_a = Array::makei(log_j_grid.length(), fn(i) {
    b_a_v * (log_j_grid[i] - @math.ln(j0_a) / @math.ln(10.0))
  })
  let taf_a = @electrochem.fit_tafel(etas_a, js_a, temp_k=298.15)
  assert_true(approx(taf_a.tafel_slope_mv_dec, 59.15935, 1.0e-4))
  assert_true(approx(taf_a.transfer_coeff, 1.0, 1.0e-10))
  assert_true(rel_approx(taf_a.exchange_current_density, j0_a, 1.0e-10))
  assert_true(approx(taf_a.r_squared, 1.0, 1.0e-12))

  // Case B: alpha = 0.5 -> b = 118.3187 mV/dec, j0 = 0.05 mA/cm^2 with nonlinear endpoints excluded by window
  let j0_b = 0.05
  let b_b_v = nernst_298 / 0.5
  let js_b : Array[Double] = []
  let etas_b : Array[Double] = []
  // Add distorted low-current point (outside log_j_min = -0.5)
  js_b.push(0.01)
  etas_b.push(0.005)
  // Exact Tafel window log10(j) in [-0.5, 1.5]
  let win_lj = [-0.5, 0.0, 0.5, 1.0, 1.5]
  for lj in win_lj {
    js_b.push(@math.pow(10.0, lj))
    etas_b.push(b_b_v * (lj - @math.ln(j0_b) / @math.ln(10.0)))
  }
  // Add mass-transport-limited high-current point (outside log_j_max = 1.5)
  js_b.push(100.0)
  etas_b.push(1.20)
  let taf_b = @electrochem.fit_tafel(
    etas_b,
    js_b,
    log_j_min=-0.5,
    log_j_max=1.5,
    temp_k=298.15,
  )
  assert_true(approx(taf_b.tafel_slope_mv_dec, 118.3187, 1.0e-3))
  assert_true(approx(taf_b.transfer_coeff, 0.5, 1.0e-10))
  assert_true(rel_approx(taf_b.exchange_current_density, j0_b, 1.0e-10))
  assert_true(approx(taf_b.r_squared, 1.0, 1.0e-12))

  // 4. Overpotential at target current density (eta_10) for anodic OER and cathodic HER
  let eta_oer = [0.20, 0.25, 0.30, 0.35]
  let j_oer = [1.0, 6.0, 14.0, 30.0]
  // Linear interp between (0.25, 6.0) and (0.30, 14.0): t = 4/8 = 0.5 -> eta_10 = 0.275 V
  let eta10 = @electrochem.overpotential_at_current(eta_oer, j_oer)
  assert_true(approx(eta10, 0.275, 1.0e-12))

  let eta_her = [0.0, -0.04, -0.08, -0.12]
  let j_her = [0.0, -4.0, -16.0, -40.0]
  // Linear interp between (-0.04, -4) and (-0.08, -16): t = (-10 - (-4))/(-16 - (-4)) = 0.5 -> -0.06 V
  let eta10_her_signed = @electrochem.overpotential_at_current(
    eta_her,
    j_her,
    target_j_ma_cm2=-10.0,
  )
  let eta10_her_default = @electrochem.overpotential_at_current(eta_her, j_her)
  assert_true(approx(eta10_her_signed, -0.06, 1.0e-12))
  assert_true(approx(eta10_her_default, -0.06, 1.0e-12))

  // Mixed-sign polarization curve containing both cathodic (j < 0) and anodic (j > 0) branches
  let eta_mixed = [-0.15, -0.08, -0.04, 0.0, 0.04, 0.08, 0.15]
  let j_mixed = [-28.0, -14.0, -6.0, 0.0, 6.0, 14.0, 28.0]
  let eta10_anodic = @electrochem.overpotential_at_current(
    eta_mixed,
    j_mixed,
    target_j_ma_cm2=10.0,
  )
  let eta10_cathodic = @electrochem.overpotential_at_current(
    eta_mixed,
    j_mixed,
    target_j_ma_cm2=-10.0,
  )
  assert_true(approx(eta10_anodic, 0.06, 1.0e-12))
  assert_true(approx(eta10_cathodic, -0.06, 1.0e-12))

  // Cathodic HER sweep with small positive OCV/capacitive drift at start still resolves eta_10
  let eta_her_ocv = [0.03, 0.0, -0.04, -0.08, -0.12]
  let j_her_ocv = [0.4, 0.0, -4.0, -16.0, -40.0]
  let eta10_her_ocv_default = @electrochem.overpotential_at_current(
    eta_her_ocv, j_her_ocv,
  )
  let eta10_her_ocv_neg = @electrochem.overpotential_at_current(
    eta_her_ocv,
    j_her_ocv,
    target_j_ma_cm2=-10.0,
  )
  assert_true(approx(eta10_her_ocv_default, -0.06, 1.0e-12))
  assert_true(approx(eta10_her_ocv_neg, -0.06, 1.0e-12))

  // Mixed curve whose anodic branch reaches +6 mA/cm^2 (< +10) must NOT silently return cathodic -10
  let mut caught_mixed_unreached = false
  try {
    let _ = @electrochem.overpotential_at_current(
      [-0.12, -0.06, 0.0, 0.04, 0.08],
      [-20.0, -10.0, 0.0, 3.0, 6.0],
      target_j_ma_cm2=10.0,
    )
  } catch {
    @electrochem.InvalidData(_) => caught_mixed_unreached = true
    _ => ()
  }
  assert_true(caught_mixed_unreached)

  // 5. C_dl and ECSA roughness factor: Delta j / 2 = C_dl * nu
  let cdl_true = 2.4 // mF/cm^2 -> R_f = 2.4 / 0.04 = 60.0
  let nu_cdl = [0.01, 0.02, 0.04, 0.06, 0.08, 0.10]
  let dj_cdl = Array::makei(nu_cdl.length(), fn(i) {
    2.0 * cdl_true * nu_cdl[i]
  })
  let (cdl, rf, r2_cdl) = @electrochem.estimate_cdl_ecsa(
    nu_cdl,
    dj_cdl,
    specific_capacitance_mf_cm2=0.04,
  )
  assert_true(approx(cdl, cdl_true, 1.0e-12))
  assert_true(approx(rf, 60.0, 1.0e-12))
  assert_true(approx(r2_cdl, 1.0, 1.0e-12))
}

///|
test "GITT Weppner-Huggins exact diffusion coefficient and E vs sqrt(t) linearity" {
  // Realistic Li-ion cathode GITT pulse (e.g. NMC / LCO)
  // tau = 600 s, V_M = 20.5 cm^3/mol, m_B = 0.012 g, M_B = 96.5 g/mol, S = 1.54 cm^2
  // Delta E_s = 0.015 V, Delta E_t = 0.045 V
  let tau = 600.0
  let vm = 20.5
  let mb = 0.012
  let molar_m = 96.5
  let area = 1.54
  let des = 0.015
  let det = 0.045
  let l_cm = mb * vm / (molar_m * area)
  let d_expected = 4.0 /
    (@math.PI * tau) *
    (l_cm * l_cm) *
    (des / det) *
    (des / det)

  // Perfect Fickian transient: E(t) = 3.720 + m_sqrt * sqrt(t)
  let m_sqrt_true = det / tau.sqrt()
  let ts = [1.0, 4.0, 16.0, 64.0, 144.0, 324.0, 600.0]
  let vs = Array::makei(ts.length(), fn(i) {
    3.720 + m_sqrt_true * ts[i].sqrt()
  })
  let pulse = @electrochem.GittPulse::new(
    tau,
    des,
    det,
    time_s=ts,
    voltage_v=vs,
  )
  let res = @electrochem.analyze_gitt_pulse(pulse, vm, mb, molar_m, area)
  assert_true(rel_approx(res.diffusion_cm2_s, d_expected, 1.0e-12))
  assert_true(rel_approx(res.sqrt_t_slope_v_s_half, m_sqrt_true, 1.0e-12))
  assert_true(approx(res.sqrt_t_r_squared, 1.0, 1.0e-12))

  // Also verify pulse without optional time-series trace
  let pulse_minimal = @electrochem.GittPulse::new(tau, des, det)
  let res_min = @electrochem.analyze_gitt_pulse(
    pulse_minimal, vm, mb, molar_m, area,
  )
  assert_true(rel_approx(res_min.diffusion_cm2_s, d_expected, 1.0e-12))
  assert_true(approx(res_min.sqrt_t_slope_v_s_half, 0.0, 1.0e-12))
  assert_true(approx(res_min.sqrt_t_r_squared, 0.0, 1.0e-12))
}

///|
test "Error handling for invalid data and parameters" {
  // HalfCycle mismatched lengths -> InvalidData
  let mut caught_hc = false
  try {
    let _ = @electrochem.HalfCycle::new([3.0, 3.5], [0.0])
  } catch {
    @electrochem.InvalidData(_) => caught_hc = true
    _ => ()
  }
  assert_true(caught_hc)

  // compute_dqdv with even smooth_window -> InvalidParameter
  let hc = @electrochem.HalfCycle::new([3.0, 3.5, 4.0], [0.0, 50.0, 100.0])
  let mut caught_win = false
  try {
    let _ = @electrochem.compute_dqdv(hc, smooth_window=8)
  } catch {
    @electrochem.InvalidParameter(_) => caught_win = true
    _ => ()
  }
  assert_true(caught_win)

  // fit_randles_sevcik with non-positive temperature -> InvalidParameter
  let mut caught_temp = false
  try {
    let _ = @electrochem.fit_randles_sevcik(
      [0.01, 0.05],
      [1.0e-4, 2.2e-4],
      1.0,
      0.1,
      1.0e-6,
      temp_k=0.0,
    )
  } catch {
    @electrochem.InvalidParameter(_) => caught_temp = true
    _ => ()
  }
  assert_true(caught_temp)

  // power_law_b_value with zero current -> InvalidData
  let mut caught_b = false
  try {
    let _ = @electrochem.power_law_b_value([0.01, 0.1], [0.0, 1.0e-3])
  } catch {
    @electrochem.InvalidData(_) => caught_b = true
    _ => ()
  }
  assert_true(caught_b)

  // ir_compensate with compensation_fraction > 1 -> InvalidParameter
  let mut caught_ir = false
  try {
    let _ = @electrochem.ir_compensate(
      [1.5],
      [0.01],
      5.0,
      compensation_fraction=1.2,
    )
  } catch {
    @electrochem.InvalidParameter(_) => caught_ir = true
    _ => ()
  }
  assert_true(caught_ir)

  // GITT with zero delta_e_t_v -> InvalidData
  let mut caught_gitt = false
  try {
    let _ = @electrochem.GittPulse::new(600.0, 0.01, 0.0)
  } catch {
    @electrochem.InvalidData(_) => caught_gitt = true
    _ => ()
  }
  assert_true(caught_gitt)
}

///|
test "Butler-Volmer nonlinear fit recovers exact (j0, alpha_a, alpha_c) across low and high overpotential" {
  let temp_k = 298.15
  let n_e = 1.0
  let f_coeff = n_e *
    @electrochem.FARADAY_C_MOL /
    (@electrochem.GAS_CONST_J_MOL_K * temp_k)

  // Case 1: Constrained single-step Butler-Volmer (alpha_a + alpha_c = 1.0)
  let j0_true = 0.25
  let aa_true = 0.62
  let ac_true = 1.0 - aa_true
  let n_pts = 41
  let etas = Array::makei(n_pts, fn(i) { -0.18 + 0.36 * i.to_double() / 40.0 })
  let js = Array::makei(n_pts, fn(i) {
    let eta = etas[i]
    j0_true *
    (@math.exp(aa_true * f_coeff * eta) - @math.exp(-ac_true * f_coeff * eta))
  })
  let res1 = @electrochem.fit_butler_volmer(
    etas,
    js,
    n_electrons=n_e,
    temp_k~,
    constrain_sum_one=true,
  )
  assert_true(res1.converged)
  assert_true(approx(res1.j0_ma_cm2, j0_true, 1.0e-4))
  assert_true(approx(res1.alpha_anodic, aa_true, 1.0e-4))
  assert_true(approx(res1.alpha_cathodic, ac_true, 1.0e-4))
  assert_true(res1.r_squared > 0.99999999)
  assert_eq(res1.y_calc.length(), n_pts)
  for i = 0; i < n_pts; i = i + 1 {
    assert_true(approx(res1.y_calc[i], js[i], 1.0e-4))
  }

  // Case 2: Unconstrained Butler-Volmer (alpha_a + alpha_c != 1.0) at elevated T and n=2
  let temp_k2 = 333.15
  let n_e2 = 2.0
  let f_coeff2 = n_e2 *
    @electrochem.FARADAY_C_MOL /
    (@electrochem.GAS_CONST_J_MOL_K * temp_k2)
  let j0_true2 = 1.85e-2
  let aa_true2 = 0.55
  let ac_true2 = 0.35
  let etas2 = Array::makei(45, fn(i) { -0.14 + 0.28 * i.to_double() / 44.0 })
  let js2 = Array::makei(45, fn(i) {
    let eta = etas2[i]
    j0_true2 *
    (
      @math.exp(aa_true2 * f_coeff2 * eta) -
      @math.exp(-ac_true2 * f_coeff2 * eta)
    )
  })
  let res2 = @electrochem.fit_butler_volmer(
    etas2,
    js2,
    n_electrons=n_e2,
    temp_k=temp_k2,
    constrain_sum_one=false,
  )
  assert_true(res2.converged)
  assert_true(approx(res2.j0_ma_cm2, j0_true2, 1.0e-4))
  assert_true(approx(res2.alpha_anodic, aa_true2, 1.0e-4))
  assert_true(approx(res2.alpha_cathodic, ac_true2, 1.0e-4))
  assert_true(res2.r_squared > 0.99999999)
}

///|
test "Electrochem XY/CSV/TSV parsers: parse_half_cycle_xy and parse_cv_xy" {
  let hc_csv =
    #|# Galvanostatic charge half-cycle
    #|voltage_v, capacity_mah_g
    #|3.40, 0.0
    #|3.60, 50.0
    #|3.80, 120.5
    #|4.10, 195.0
    #|
  let hc = @electrochem.parse_half_cycle_xy(hc_csv)
  assert_eq(hc.length(), 4)
  assert_true(approx(hc.voltage_v[0], 3.40, 1.0e-12))
  assert_true(approx(hc.voltage_v[3], 4.10, 1.0e-12))
  assert_true(approx(hc.capacity_mah_g[2], 120.5, 1.0e-12))

  // TSV + whitespace + comment variants for CV
  let cv_tsv =
    #|# CV scan at 50 mV/s
    #|! instrument: potentiostat
    #|Potential(V)	Current(A)
    #|-0.20	-1.5e-4
    #| 0.00	 0.2e-4
    #| 0.25	 3.8e-4
    #| 0.50	 1.1e-4
    #|
  let scan = @electrochem.parse_cv_xy(cv_tsv, 0.05)
  assert_eq(scan.potential_v.length(), 4)
  assert_true(approx(scan.scan_rate_v_s, 0.05, 1.0e-12))
  assert_true(approx(scan.potential_v[0], -0.20, 1.0e-12))
  assert_true(approx(scan.current_a[2], 3.8e-4, 1.0e-12))
  let peaks = @electrochem.analyze_cv_peaks(scan)
  assert_true(approx(peaks.e_pa_v, 0.25, 1.0e-12))
  assert_true(approx(peaks.e_pc_v, -0.20, 1.0e-12))

  // Too few numeric rows raises InvalidData
  let mut caught = false
  try {
    let _ = @electrochem.parse_half_cycle_xy(
      "# only comment\nheader, cols\n3.5, 10.0\n",
    )
  } catch {
    @electrochem.InvalidData(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}

///|
test "Differential capacity rejects non-monotonic relaxation curves, caps n_grid, and extracts monotonic segments" {
  // Build clean charge ramp (3.2 -> 4.2 V) with a single Lorentzian plateau at 3.70 V
  let v0 = 3.70
  let gamma = 0.05
  let amp = 100.0
  let n_chg = 201
  let vs_relax : Array[Double] = []
  let qs_relax : Array[Double] = []
  for i = 0; i < n_chg; i = i + 1 {
    let v = 3.2 + 1.0 * i.to_double() / 200.0
    let q = amp * (@math.atan((v - v0) / gamma) / @math.PI + 0.5) +
      10.0 * (v - 3.2)
    vs_relax.push(v)
    qs_relax.push(q)
  }
  let q_end = qs_relax[n_chg - 1]
  // Append voltage relaxation drop (4.20 -> 4.00 V at constant capacity)
  for k = 1; k <= 40; k = k + 1 {
    vs_relax.push(4.2 - 0.005 * k.to_double())
    qs_relax.push(q_end)
  }
  let relax_hc = @electrochem.HalfCycle::new(vs_relax, qs_relax)

  // Non-monotonic charge + relaxation trace must raise InvalidData (never silently sort/corrupt dQ/dV)
  let mut caught_relax = false
  try {
    let _ = @electrochem.compute_dqdv(
      relax_hc,
      voltage_step_v=0.005,
      smooth_window=9,
      poly_order=2,
    )
  } catch {
    @electrochem.InvalidData(_) => caught_relax = true
    _ => ()
  }
  assert_true(caught_relax)

  // Mixed charge + discharge loop must also raise InvalidData
  let loop_hc = @electrochem.HalfCycle::new(
    [3.2, 3.5, 3.8, 4.1, 3.8, 3.5, 3.2],
    [0.0, 30.0, 80.0, 120.0, 150.0, 190.0, 230.0],
  )
  let mut caught_loop = false
  try {
    let _ = @electrochem.compute_dqdv(
      loop_hc,
      voltage_step_v=0.05,
      smooth_window=5,
    )
  } catch {
    @electrochem.InvalidData(_) => caught_loop = true
    _ => ()
  }
  assert_true(caught_loop)

  // Extracting the dominant monotonic segment isolates the exact charge ramp and recovers the 3.70 V peak
  let mono_hc = @electrochem.extract_monotonic_voltage_segment(relax_hc)
  assert_eq(mono_hc.length(), n_chg)
  assert_true(approx(mono_hc.voltage_v[0], 3.2, 1.0e-12))
  assert_true(approx(mono_hc.voltage_v[mono_hc.length() - 1], 4.2, 1.0e-12))
  let dqdv = @electrochem.compute_dqdv(
    mono_hc,
    voltage_step_v=0.005,
    smooth_window=9,
    poly_order=3,
  )
  assert_eq(dqdv.peak_voltages_v.length(), 1)
  assert_true(approx(dqdv.peak_voltages_v[0], v0, 0.006))
  let expected_peak = amp / (@math.PI * gamma) + 10.0
  assert_true(rel_approx(dqdv.peak_values[0], expected_peak, 0.005))

  // n_grid cap: excessive grid size (> 100000) and too-coarse step (< 2 points) both raise InvalidParameter
  let mut caught_huge_grid = false
  try {
    let _ = @electrochem.compute_dqdv(
      mono_hc,
      voltage_step_v=1.0e-7,
      smooth_window=5,
    )
  } catch {
    @electrochem.InvalidParameter(_) => caught_huge_grid = true
    _ => ()
  }
  assert_true(caught_huge_grid)

  let mut caught_tiny_grid = false
  try {
    let _ = @electrochem.compute_dqdv(
      mono_hc,
      voltage_step_v=5.0,
      smooth_window=5,
    )
  } catch {
    @electrochem.InvalidParameter(_) => caught_tiny_grid = true
    _ => ()
  }
  assert_true(caught_tiny_grid)
}

///|
test "P1-B: noisy LFP-like 2000-pt charge curve succeeds in compute_dqdv and preserves points in extract_monotonic_voltage_segment" {
  let n = 2000
  let vs = Array::make(n, 0.0)
  let qs = Array::make(n, 0.0)
  let mut state = 123456789U
  for i = 0; i < n; i = i + 1 {
    // Deterministic LCG uniform noise in [-0.05 mV, +0.05 mV]
    state = state * 1664525U + 1013904223U
    let u = state.to_double() / 4294967296.0
    let noise_v = (u - 0.5) * 1.0e-4
    let frac = i.to_double() / (n - 1).to_double()
    // LFP-like S-curve plateau around 3.43 V
    let q = 170.0 * frac
    let v_clean = 3.43 +
      0.015 * (frac - 0.5) +
      0.08 * @math.pow(2.0 * frac - 1.0, 5.0)
    vs[i] = v_clean + noise_v
    qs[i] = q
  }
  let hc = @electrochem.HalfCycle::new(vs, qs)

  // Default 1 mV tolerance absorbs +/-0.05 mV jitter cleanly without dropping data
  let seg = @electrochem.extract_monotonic_voltage_segment(hc)
  assert_eq(seg.voltage_v.length(), n)

  let dqdv = @electrochem.compute_dqdv(hc, voltage_step_v=0.005)
  assert_true(dqdv.voltage_v.length() > 20)
  assert_true(dqdv.peak_voltages_v.length() >= 1)
  // Peak should lie near the 3.43 V plateau
  let mut found_plateau = false
  for pv in dqdv.peak_voltages_v {
    if (pv - 3.43).abs() < 0.03 {
      found_plateau = true
    }
  }
  assert_true(found_plateau)

  // Genuine 50 mV relaxation reversal MUST still be rejected
  let vs_bad = vs.copy()
  vs_bad[1000] = vs_bad[999] - 0.05
  let hc_bad = @electrochem.HalfCycle::new(vs_bad, qs)
  let mut caught = false
  try {
    let _ = @electrochem.compute_dqdv(hc_bad, voltage_step_v=0.005)
  } catch {
    @electrochem.InvalidData(_) => caught = true
    _ => ()
  }
  assert_true(caught)
}
