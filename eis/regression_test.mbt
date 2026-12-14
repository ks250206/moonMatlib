///|
test "Randles sigma_w is the standard Warburg coefficient" {
  // Z_W = sigma * (1 - j) / sqrt(w)
  let p : @eis.RandlesParams = {
    r_s: 0.0,
    r_ct: 0.0,
    q_dl: 1.0e-30,
    alpha_dl: 1.0,
    sigma_w: 100.0,
  }
  let f = 1.0
  let w = 2.0 * @math.PI * f
  let z = @eis.eval_impedance(p.to_circuit(), f)
  let expected = 100.0 / w.sqrt()
  assert_true((z.re - expected).abs() < 1.0e-6 * expected)
  assert_true((z.im + expected).abs() < 1.0e-6 * expected)
  // The fast CNLS evaluator and the circuit AST must agree: round-trip fit.
  let truth : @eis.RandlesParams = {
    r_s: 10.0,
    r_ct: 100.0,
    q_dl: 1.0e-5,
    alpha_dl: 0.9,
    sigma_w: 50.0,
  }
  let fr = @eis.log_freq_grid(0.01, 1.0e5, 60)
  let spec = @eis.simulate_circuit(truth.to_circuit(), fr)
  let init : @eis.RandlesParams = {
    r_s: 8.0,
    r_ct: 80.0,
    q_dl: 2.0e-5,
    alpha_dl: 0.85,
    sigma_w: 30.0,
  }
  let res = @eis.fit_randles(spec, init)
  assert_true((res.params.sigma_w - 50.0).abs() < 1.0e-3)
}

///|
test "CPE exponents below 0.05 are accepted as initial values" {
  let p : @eis.DualRcParams = {
    r_s: 5.0,
    r1: 20.0,
    q1: 1.0e-6,
    a1: 0.9,
    r2: 50.0,
    q2: 1.0e-3,
    a2: 0.85,
    sigma_w: 0.0,
  }
  let spec = @eis.simulate_circuit(
    p.to_circuit(),
    @eis.log_freq_grid(0.01, 1.0e5, 60),
  )
  let init : @eis.RandlesParams = {
    r_s: 8.0,
    r_ct: 80.0,
    q_dl: 2.0e-5,
    alpha_dl: 0.03,
    sigma_w: 0.0,
  }
  let _ = @eis.fit_randles(spec, init)
  let init2 : @eis.DualRcParams = { ..p, a1: 0.03, a2: 0.02, }
  let _ = @eis.fit_dual_rc(spec, init2)
}
