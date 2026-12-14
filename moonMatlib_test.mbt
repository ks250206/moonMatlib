///|
test "foundation packages smoke test" {
  // 1. moonScienceCore/linalg: dense linear system solver
  let a = @matrix.Matrix::from_rows([[3.0, 1.0], [1.0, 2.0]])
  let x = @linalg.solve(a, [5.0, 5.0])
  assert_true((x[0] - 1.0).abs() < 1.0e-12)
  assert_true((x[1] - 2.0).abs() < 1.0e-12)

  // 2. moonScienceCore/signal: AsLS baseline estimation
  let y = [2.0, 2.1, 2.2, 3.3, 8.4, 3.5, 2.6, 2.7, 2.8]
  let baseline = @signal.baseline_als(y, lam=100.0)
  assert_eq(baseline.corrected.length(), 9)

  // 3. moonScienceCore/spatial: periodic nearest-neighbor query (unit cube)
  let tree = @spatial.KdTree::from_flat(
    [0.05, 0.05, 0.05, 0.95, 0.05, 0.05, 0.5, 0.5, 0.5],
    3,
    boxsize=@spatial.BoxSize::Uniform(1.0),
  )
  let nn = tree.knn([0.05, 0.05, 0.05], 2)
  assert_eq(nn.length(), 2)
  assert_eq(nn[1].index, 1)
  assert_true((nn[1].distance - 0.1).abs() < 1.0e-12)

  // 4. moonScienceCore/fit: bounded nonlinear curve fit
  let x_obs = [0.0, 1.0, 2.0, 3.0]
  let y_obs = [1.0, 3.0, 5.0, 7.0]
  let params = [
    @fit.Parameter::new("intercept", 0.0),
    @fit.Parameter::new("slope", 0.5),
  ]
  let fit = @fit.fit_array(params, fn(p) {
    Array::makei(x_obs.length(), fn(i) { p[0] + p[1] * x_obs[i] - y_obs[i] })
  })
  assert_true((fit.values[0] - 1.0).abs() < 1.0e-6)
  assert_true((fit.values[1] - 2.0).abs() < 1.0e-6)

  // 5. moonScienceCore/optimize: Levenberg-Marquardt least squares
  let sol = @optimize.levenberg_marquardt(
    fn(p) { [p[0] + p[1] - 3.0, p[0] - p[1] - 1.0] },
    [0.0, 0.0],
  )
  assert_true((sol.x[0] - 2.0).abs() < 1.0e-8)
  assert_true((sol.x[1] - 1.0).abs() < 1.0e-8)

  // 6. moonbitlang/x/rational: exact rational arithmetic for symmetry translations
  let half = @rational.new(1L, 2L).unwrap()
  let quarter = @rational.new(1L, 4L).unwrap()
  let three_quarters = @rational.new(3L, 4L).unwrap()
  assert_eq(half + quarter, three_quarters)
}
