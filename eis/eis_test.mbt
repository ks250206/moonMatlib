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
test "Complex arithmetic and composable CircuitElement AST limits" {
  let z1 = @eis.Complex::new(3.0, 4.0)
  let z2 = @eis.Complex::new(1.0, -2.0)
  assert_true(approx(z1.norm(), 5.0, 1.0e-12))
  assert_true(approx(z1.conj().im, -4.0, 1.0e-12))
  let sum = z1 + z2
  assert_true(approx(sum.re, 4.0, 1.0e-12))
  assert_true(approx(sum.im, 2.0, 1.0e-12))
  let diff = z1 - z2
  assert_true(approx(diff.re, 2.0, 1.0e-12))
  assert_true(approx(diff.im, 6.0, 1.0e-12))
  let prod = z1 * z2
  assert_true(approx(prod.re, 11.0, 1.0e-12))
  assert_true(approx(prod.im, -2.0, 1.0e-12))
  let quot = prod / z2
  assert_true(approx(quot.re, z1.re, 1.0e-12))
  assert_true(approx(quot.im, z1.im, 1.0e-12))
  let inv = z1.inv() * z1
  assert_true(approx(inv.re, 1.0, 1.0e-12))
  assert_true(approx(inv.im, 0.0, 1.0e-12))
  let i_unit = @eis.Complex::new(0.0, 1.0)
  assert_true(approx(@eis.complex_phase_deg(i_unit), 90.0, 1.0e-12))
  let sqrt_i = i_unit.pow_real(0.5)
  assert_true(approx(sqrt_i.re, 0.5.sqrt(), 1.0e-12))
  assert_true(approx(sqrt_i.im, 0.5.sqrt(), 1.0e-12))

  // Ideal R + (R||C) + L impedance checks
  let r_val = 25.0
  let c_val = 1.0e-5
  let l_val = 1.0e-4
  let f = 100.0
  let w = 2.0 * @math.PI * f
  let z_c = @eis.eval_impedance(@eis.Capacitor(c_val), f)
  assert_true(approx(z_c.re, 0.0, 1.0e-12))
  assert_true(approx(z_c.im, -1.0 / (w * c_val), 1.0e-12))
  // CPE with alpha = 1.0 matches ideal capacitor identically
  let z_cpe = @eis.eval_impedance(@eis.Cpe(c_val, 1.0), f)
  assert_true(approx(z_cpe.re, 0.0, 1.0e-9))
  assert_true(approx(z_cpe.im, z_c.im, 1.0e-9))
  let z_l = @eis.eval_impedance(@eis.Inductor(l_val), f)
  assert_true(approx(z_l.re, 0.0, 1.0e-12))
  assert_true(approx(z_l.im, w * l_val, 1.0e-12))
  // WarburgFiniteShort: low-frequency limit -> R_W; high-frequency limit -> R_W / sqrt(i*w*tau)
  let z_ws_lo = @eis.eval_impedance(@eis.WarburgFiniteShort(40.0, 0.5), 1.0e-5)
  assert_true(approx(z_ws_lo.re, 40.0, 1.0e-3))
  assert_true(z_ws_lo.im.abs() < 1.0e-2)
  let z_ws_hi = @eis.eval_impedance(@eis.WarburgFiniteShort(40.0, 0.5), 1.0e3)
  let z_w_semi = @eis.eval_impedance(
    @eis.WarburgSemiInf(40.0 / 0.5.sqrt()),
    1.0e3,
  )
  assert_true(rel_approx(z_ws_hi.re, z_w_semi.re, 1.0e-6))
  assert_true(rel_approx(z_ws_hi.im, z_w_semi.im, 1.0e-6))
  // WarburgFiniteOpen: high-frequency limit matches semi-infinite Warburg, low-frequency is capacitive (Re -> R_W/3)
  let z_wo_lo = @eis.eval_impedance(@eis.WarburgFiniteOpen(60.0, 0.5), 1.0e-4)
  assert_true(approx(z_wo_lo.re, 20.0, 1.0e-2))
  assert_true(z_wo_lo.im < -1000.0)
  let z_wo_hi = @eis.eval_impedance(@eis.WarburgFiniteOpen(40.0, 0.5), 1.0e3)
  assert_true(rel_approx(z_wo_hi.re, z_w_semi.re, 1.0e-6))
  assert_true(rel_approx(z_wo_hi.im, z_w_semi.im, 1.0e-6))
  // Series + Parallel sanity check: R || R = R / 2
  let z_par = @eis.eval_impedance(
    @eis.Parallel([@eis.Resistor(r_val), @eis.Resistor(r_val)]),
    f,
  )
  assert_true(approx(z_par.re, 0.5 * r_val, 1.0e-12))
  assert_true(approx(z_par.im, 0.0, 1.0e-12))
}

///|
test "Randles circuit R_s + (CPE || (R_ct + W)) simulation and CNLS parameter recovery" {
  let freqs = @eis.log_freq_grid(0.01, 1.0e5, 60)
  let truth : @eis.RandlesParams = {
    r_s: 12.5,
    r_ct: 145.0,
    q_dl: 3.5e-5,
    alpha_dl: 0.86,
    sigma_w: 22.0,
  }
  let spec = @eis.simulate_circuit(truth.to_circuit(), freqs)
  assert_eq(spec.length(), 60)
  // Capacitive convention: Z_im < 0 everywhere for Randles
  for zi in spec.z_im {
    assert_true(zi < 0.0)
  }
  let mags = spec.z_mag()
  let phases = spec.phase_deg()
  assert_true(mags[0] > mags[59])
  assert_true(phases[0] < 0.0 && phases[0] > -90.0)

  // Perturbed initial guess (~25-40% off)
  let initial : @eis.RandlesParams = {
    r_s: 18.0,
    r_ct: 100.0,
    q_dl: 1.5e-5,
    alpha_dl: 0.95,
    sigma_w: 14.0,
  }
  let res = @eis.fit_randles(
    spec,
    initial,
    refine_warburg=true,
    modulus_weight=true,
  )
  assert_true(res.converged)
  assert_true(rel_approx(res.params.r_s, truth.r_s, 1.0e-5))
  assert_true(rel_approx(res.params.r_ct, truth.r_ct, 1.0e-5))
  assert_true(rel_approx(res.params.q_dl, truth.q_dl, 1.0e-4))
  assert_true(rel_approx(res.params.alpha_dl, truth.alpha_dl, 1.0e-5))
  assert_true(rel_approx(res.params.sigma_w, truth.sigma_w, 1.0e-5))
  assert_true(res.r_factor < 1.0e-6)
  assert_eq(res.esds.length(), 5)
}

///|
test "Li-ion Dual-RC CNLS recovery and DRT two-peak resolution" {
  // Ideal dual-RC (SEI + charge transfer) with well-separated time constants:
  // tau_1 = R1 * C1 = 30 * 5e-6 = 1.5e-4 s  (f1 ~ 1061 Hz)
  // tau_2 = R2 * C2 = 80 * 2e-3 = 0.16 s    (f2 ~ 0.995 Hz)
  let freqs = @eis.log_freq_grid(0.05, 1.0e5, 70)
  let truth : @eis.DualRcParams = {
    r_s: 5.2,
    r1: 30.0,
    q1: 5.0e-6,
    a1: 1.0,
    r2: 80.0,
    q2: 2.0e-3,
    a2: 1.0,
    sigma_w: 0.0,
  }
  let spec = @eis.simulate_circuit(truth.to_circuit(), freqs)

  // 1) CNLS parameter recovery from perturbed guess (with slightly depressed CPE initial guess)
  let initial : @eis.DualRcParams = {
    r_s: 7.0,
    r1: 22.0,
    q1: 8.0e-6,
    a1: 0.92,
    r2: 65.0,
    q2: 1.2e-3,
    a2: 0.92,
    sigma_w: 0.0,
  }
  let fit = @eis.fit_dual_rc(
    spec,
    initial,
    refine_warburg=false,
    modulus_weight=true,
  )
  assert_true(fit.converged)
  assert_true(rel_approx(fit.params.r_s, truth.r_s, 1.0e-4))
  assert_true(rel_approx(fit.params.r1, truth.r1, 1.0e-4))
  assert_true(rel_approx(fit.params.q1, truth.q1, 1.0e-3))
  assert_true(rel_approx(fit.params.a1, truth.a1, 1.0e-4))
  assert_true(rel_approx(fit.params.r2, truth.r2, 1.0e-4))
  assert_true(rel_approx(fit.params.q2, truth.q2, 1.0e-3))
  assert_true(rel_approx(fit.params.a2, truth.a2, 1.0e-4))
  assert_true(fit.r_factor < 1.0e-5)

  // 2) Non-negative DRT resolves TWO distinct relaxation peaks at tau_1 = R1 * C1 and tau_2 = R2 * C2
  let drt = @eis.compute_drt(spec, lambda_reg=1.0e-2, num_tau=80)
  assert_eq(drt.tau_s.length(), 80)
  assert_eq(drt.freq_hz.length(), 80)
  assert_eq(drt.gamma.length(), 80)
  // F-28: Strict non-negativity gamma(tau) >= 0 everywhere (no unphysical negative Gibbs lobes!)
  for g in drt.gamma {
    assert_true(g >= 0.0)
  }
  // High-frequency intercept R_inf should recover R_s accurately
  assert_true(approx(drt.r_inf, truth.r_s, 0.5))

  // Find prominent local maxima in gamma(ln tau)
  let mut max_g = 0.0
  for g in drt.gamma {
    if g > max_g {
      max_g = g
    }
  }
  let peak_taus : Array[Double] = []
  for j = 1; j + 1 < drt.gamma.length(); j = j + 1 {
    let g = drt.gamma[j]
    if g > drt.gamma[j - 1] && g > drt.gamma[j + 1] && g > 0.2 * max_g {
      peak_taus.push(drt.tau_s[j])
    }
  }
  assert_eq(peak_taus.length(), 2)
  let tau1_true = truth.r1 * truth.q1 // 1.5e-4 s
  let tau2_true = truth.r2 * truth.q2 // 0.16 s
  // Check log-tau accuracy (within 15% of true relaxation time on discrete 80-point grid)
  assert_true(rel_approx(peak_taus[0], tau1_true, 0.15))
  assert_true(rel_approx(peak_taus[1], tau2_true, 0.15))
}

///|
test "Lin-KK Kramers-Kronig check passes causal Randles data and flags non-causal corruption" {
  let freqs = @eis.log_freq_grid(0.05, 1.0e5, 60)
  let randles : @eis.RandlesParams = {
    r_s: 10.0,
    r_ct: 120.0,
    q_dl: 4.0e-5,
    alpha_dl: 0.88,
    sigma_w: 15.0,
  }
  let causal_spec = @eis.simulate_circuit(randles.to_circuit(), freqs)
  let kk_ok = @eis.kramers_kronig_check(causal_spec, num_rc=15)
  assert_true(kk_ok.is_valid)
  assert_true(kk_ok.mean_abs_residual_pct < 0.5)
  assert_eq(kk_ok.rel_residual_re.length(), 60)
  assert_eq(kk_ok.rel_residual_im.length(), 60)

  // Corrupt the spectrum non-causally: invert sign / add large offset to Z_im without changing Z_re
  let bad_im = causal_spec.z_im.copy()
  for i = 0; i < bad_im.length(); i = i + 1 {
    if i >= 15 && i <= 40 {
      bad_im[i] = bad_im[i] - 35.0
    }
  }
  let non_causal_spec = @eis.EisSpectrum::new(
    causal_spec.freq_hz,
    causal_spec.z_re,
    bad_im,
  )
  let kk_bad = @eis.kramers_kronig_check(non_causal_spec, num_rc=15)
  assert_false(kk_bad.is_valid)
  assert_true(kk_bad.mean_abs_residual_pct > 2.0)

  // F-28: Automatic Schönleber mu-criterion (num_rc = 0 default) passes causal Randles
  let kk_auto = @eis.kramers_kronig_check(causal_spec)
  assert_true(kk_auto.is_valid)
  assert_true(kk_auto.mean_abs_residual_pct < 0.5)
  assert_true(
    kk_auto.r_elements.length() >= 2 && kk_auto.r_elements.length() <= 40,
  )

  // F-28: Causal inductive battery/cable EIS circuit (R_s + L + (R_ct || CPE))
  let l_true = 2.5e-5 // 25 uH high-frequency inductance
  let ind_circuit = @eis.Series([
    @eis.Resistor(8.0),
    @eis.Inductor(l_true),
    @eis.Parallel([@eis.Resistor(60.0), @eis.Cpe(5.0e-5, 0.90)]),
  ])
  let ind_spec = @eis.simulate_circuit(ind_circuit, freqs)
  // Without inductance term, high-frequency inductive tail fails Lin-KK
  let kk_no_l = @eis.kramers_kronig_check(
    ind_spec,
    num_rc=15,
    include_inductance=false,
  )
  assert_false(kk_no_l.is_valid)
  // With series inductance j*w*L + automatic mu-criterion, Lin-KK passes and recovers L
  let kk_with_l = @eis.kramers_kronig_check(ind_spec)
  assert_true(kk_with_l.is_valid)
  assert_true(kk_with_l.mean_abs_residual_pct < 0.2)
  assert_true(rel_approx(kk_with_l.l_series, l_true, 0.02))

  // F-28: Noisy causal data triggers Schönleber's mu <= 0.85 stopping criterion before max_rc
  let noisy_re = causal_spec.z_re.copy()
  let noisy_im = causal_spec.z_im.copy()
  let mags = causal_spec.z_mag()
  for i = 0; i < noisy_re.length(); i = i + 1 {
    let sign = if i % 2 == 0 { 1.0 } else { -1.0 }
    noisy_re[i] += sign * 0.004 * mags[i]
    noisy_im[i] -= sign * 0.004 * mags[i]
  }
  let noisy_spec = @eis.EisSpectrum::new(
    causal_spec.freq_hz,
    noisy_re,
    noisy_im,
  )
  let kk_noisy = @eis.kramers_kronig_check(
    noisy_spec,
    mu_threshold=0.85,
    max_rc=35,
  )
  assert_true(kk_noisy.is_valid)
  assert_true(kk_noisy.mu <= 0.85)
  assert_true(kk_noisy.r_elements.length() < 35)
}
