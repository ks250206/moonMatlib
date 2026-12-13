///|
test "foundation packages smoke test" {
  // 1. CXREN/CBAKD: dense linear system solver
  let a = @linalg.Matrix::new(2, 2, [3.0, 1.0, 1.0, 2.0])
  let b = @linalg.Vector::new([5.0, 5.0])
  let x = @linalg.solve(a, b)
  assert_true((x.get(0) - 1.0).abs() < 1.0e-12)
  assert_true((x.get(1) - 2.0).abs() < 1.0e-12)

  // 2. Qjoy127/moonspectralprep: SNIP / AsLS baseline estimation
  let axis = @spectral.regular_axis(0.0, 8.0, 9)
  let spec = @spectral.spectrum(axis, [
    2.0, 2.1, 2.2, 3.3, 8.4, 3.5, 2.6, 2.7, 2.8,
  ])
  let baseline = @spectral.asls(
    spec,
    options=@spectral.iteration_options(lambda=100.0),
  )
  assert_true(baseline.converged)
  assert_eq(baseline.corrected.length(), 9)

  // 3. Quietcatalpa/kdtree: periodic nearest-neighbor query (unit cube)
  let pts = @kdtree.Points::from_rows([
    [0.05, 0.05, 0.05],
    [0.95, 0.05, 0.05],
    [0.5, 0.5, 0.5],
  ])
  let tree = @kdtree.KdTree::new(pts, boxsize=@kdtree.BoxSize::Uniform(1.0))
  let nn = tree.knn([0.05, 0.05, 0.05], 2)
  assert_eq(nn.length(), 2)
  assert_eq(nn[1].index, 1)
  assert_true((nn[1].distance - 0.1).abs() < 1.0e-12)

  // 4. yyyt0807/curvefit: bounded nonlinear curve fit
  let obs = [
    @curvefit.observation(0.0, 1.0),
    @curvefit.observation(1.0, 3.0),
    @curvefit.observation(2.0, 5.0),
    @curvefit.observation(3.0, 7.0),
  ]
  let params = [
    @curvefit.parameter("intercept", 0.0),
    @curvefit.parameter("slope", 0.5),
  ]
  let fit = @curvefit.fit_curve(@curvefit.linear_model(), obs, params).unwrap()
  assert_true((fit.fit.values[0] - 1.0).abs() < 1.0e-6)
  assert_true((fit.fit.values[1] - 2.0).abs() < 1.0e-6)

  // 5. qchen-fdii-cardc/nlopt4m: Levenberg-Marquardt least squares
  let sol = @nlopt_ls.levenberg_marquardt(
    fn(p) {
      let r0 = p[0] + p[1] - 3.0
      let r1 = p[0] - p[1] - 1.0
      ([r0, r1], [[1.0, 1.0], [1.0, -1.0]])
    },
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
