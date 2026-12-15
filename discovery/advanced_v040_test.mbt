///|
test "v0.4.0: SparseSurrogate scales and predicts accurately" {
  let n = 120
  let xs = Array::makei(n, fn(i) { [i.to_double() * 0.05] })
  let ys = xs.map(fn(p) { 10.0 * @math.sin(p[0]) + 2.0 })
  let surr = @discovery.fit_sparse_gp_surrogate(xs, ys, 20, noise_var=1.0e-3)
  assert_eq(surr.n_train, 120)
  assert_eq(surr.n_inducing, 20)
  let (mu, sd) = surr.predict_one([1.5])
  let exact = 10.0 * @math.sin(1.5) + 2.0
  assert_true((mu - exact).abs() < 0.35)
  assert_true(sd >= 0.0)
  let (means, stds) = surr.predict([[0.5], [2.5]])
  assert_eq(means.length(), 2)
  assert_eq(stds.length(), 2)
}

///|
test "v0.4.0: optimize_composition_constrained and suggest_batch_compositions" {
  let bto = @composition.Composition::parse("BaTiO3")
  let sto = @composition.Composition::parse("SrTiO3")
  let cto = @composition.Composition::parse("CaTiO3")
  let endmembers = [bto, sto, cto]

  // Maximize Ba fraction subject to Ba fraction <= 0.45 (i.e. frac(Ba) - 0.45 <= 0)
  let c_res = @discovery.optimize_composition_constrained(
    endmembers,
    fn(comp) { comp.atomic_fraction("Ba") },
    [fn(comp) { comp.atomic_fraction("Ba") - 0.1 }], // 1/5 * 0.5 = 0.1 -> BaTiO3 has 0.2 atomic frac Ba
    n_init=6,
    n_iter=12,
    maximize=true,
    seed=42UL,
  )
  assert_true(c_res.best_feasible)
  assert_true(c_res.best_composition.atomic_fraction("Ba") <= 0.1 + 1.0e-6)

  // Parallel batch synthesis recommendation (batch_size = 3)
  let obs_w = [
    [0.8, 0.1, 0.1],
    [0.1, 0.8, 0.1],
    [0.1, 0.1, 0.8],
    [0.34, 0.33, 0.33],
  ]
  let obs_y = [1.2, 2.5, 0.9, 1.8]
  let batch = @discovery.suggest_batch_compositions(
    endmembers,
    obs_w,
    obs_y,
    3,
    maximize=true,
    seed=7UL,
  )
  assert_eq(batch.length(), 3)
  for pair in batch {
    let (w, _c) = pair
    assert_eq(w.length(), 3)
    let sum_w = w[0] + w[1] + w[2]
    assert_true((sum_w - 1.0).abs() < 1.0e-9)
  }
}
