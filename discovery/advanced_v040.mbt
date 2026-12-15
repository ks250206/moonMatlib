///|
/// Scalable Sparse GP Surrogate, Constrained Composition Optimization, and Parallel Batch
/// Synthesis Recommendation powered by `moonScienceCore/bayes` v0.6.0.

///|
/// Standardized inducing-point Sparse Gaussian Process surrogate for large materials datasets
/// (`O(N M^2 + M^3)` training and `O(M^2)` prediction).
#derive(Debug)
pub struct SparseSurrogate {
  scaler : StandardScaler
  n_train : Int
  n_inducing : Int
  priv gp : @bayes.SparseGaussianProcess
  priv y_mean : Double
  priv y_std : Double
}

///|
/// Fits an inducing-point `SparseSurrogate` (`@bayes.SparseGaussianProcess::fit_kmeans`)
/// on standardized feature vectors `x` and property targets `y`.
pub fn fit_sparse_gp_surrogate(
  x : Array[Array[Double]],
  y : Array[Double],
  n_inducing : Int,
  noise_var? : Double = 1.0e-3,
  seed? : UInt64 = 42UL,
) -> SparseSurrogate raise DiscoveryError {
  let (n, _d) = validate_feature_matrix(x, "fit_sparse_gp_surrogate(x)")
  if y.length() != n {
    raise InvalidData(
      "fit_sparse_gp_surrogate: y length \{y.length()} does not match x rows \{n}",
    )
  }
  if n_inducing < 1 {
    raise InvalidParameter(
      "fit_sparse_gp_surrogate: n_inducing must be >= 1, got \{n_inducing}",
    )
  }
  if !is_finite(noise_var) || noise_var <= 0.0 {
    raise InvalidParameter(
      "fit_sparse_gp_surrogate: noise_var must be positive finite",
    )
  }
  for i = 0; i < n; i = i + 1 {
    if !is_finite(y[i]) {
      raise InvalidData("fit_sparse_gp_surrogate: non-finite y at index \{i}")
    }
  }
  let scaler = StandardScaler::fit(x)
  let x_std = scaler.transform(x)
  let mut y_sum = 0.0
  for v in y {
    y_sum += v
  }
  let y_mean = y_sum / n.to_double()
  let mut y_var = 0.0
  for v in y {
    let d = v - y_mean
    y_var += d * d
  }
  let raw_std = (y_var / n.to_double()).sqrt()
  let y_std = if raw_std > 1.0e-12 { raw_std } else { 1.0 }
  let y_norm = Array::makei(n, fn(i) { (y[i] - y_mean) / y_std })
  let m = if n_inducing < n { n_inducing } else { n }
  let gp = @bayes.SparseGaussianProcess::fit_kmeans(
    x_std,
    y_norm,
    m,
    kernel=@bayes.Kernel::Matern52(1.5, 1.0),
    noise=noise_var,
    seed~,
  ) catch {
    _ => raise ModelFailed("fit_sparse_gp_surrogate: Sparse GP fitting failed")
  }
  { scaler, n_train: n, n_inducing: m, gp, y_mean, y_std }
}

///|
/// Predicts `(mean, std)` in original target units for a single feature vector `x_star`.
pub fn SparseSurrogate::predict_one(
  self : SparseSurrogate,
  x_star : Array[Double],
) -> (Double, Double) raise DiscoveryError {
  let x_s = self.scaler.transform_one(x_star)
  let (mu_n, sd_n) = self.gp.predict_one(x_s) catch {
    _ => raise InvalidData("SparseSurrogate::predict_one: dimension mismatch")
  }
  (self.y_mean + self.y_std * mu_n, self.y_std * sd_n)
}

///|
/// Predicts `(means, stds)` in original target units for an array of feature vectors `x_test`.
pub fn SparseSurrogate::predict(
  self : SparseSurrogate,
  x_test : Array[Array[Double]],
) -> (Array[Double], Array[Double]) raise DiscoveryError {
  let n = x_test.length()
  let means = Array::make(n, 0.0)
  let stds = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let (mu, sd) = self.predict_one(x_test[i])
    means[i] = mu
    stds[i] = sd
  }
  (means, stds)
}

///|
/// Result of constrained Bayesian optimization over a composition simplex.
#derive(Debug)
pub struct ConstrainedCompositionResult {
  best_weights : Array[Double]
  best_composition : @composition.Composition
  best_y : Double
  best_feasible : Bool
  history_weights : Array[Array[Double]]
  history_y : Array[Double]
  history_constraints : Array[Array[Double]]
}

///|
/// Optimizes a materials property `objective(comp)` over the composition simplex spanned
/// by `endmembers` subject to inequality constraints `constraints[j](comp) <= 0.0` using
/// Expected Feasible Improvement (`@bayes.constrained_bo`).
pub fn optimize_composition_constrained(
  endmembers : Array[@composition.Composition],
  objective : (@composition.Composition) -> Double,
  constraints : Array[(@composition.Composition) -> Double],
  n_init? : Int = 8,
  n_iter? : Int = 20,
  maximize? : Bool = true,
  seed? : UInt64 = 42UL,
) -> ConstrainedCompositionResult raise DiscoveryError {
  let k = endmembers.length()
  if k < 2 {
    raise InvalidParameter(
      "optimize_composition_constrained: requires at least 2 endmembers, got \{k}",
    )
  }
  if constraints.is_empty() {
    raise InvalidParameter(
      "optimize_composition_constrained: requires at least 1 constraint",
    )
  }
  if n_init < 1 || n_iter < 0 {
    raise InvalidParameter(
      "optimize_composition_constrained: invalid n_init/n_iter",
    )
  }
  let uniform_w = Array::make(k, 1.0 / k.to_double())
  let _ = blend_endmembers(endmembers, uniform_w)
  let bounds = Array::make(k - 1, (0.0, 1.0))
  let mut eval_err : DiscoveryError? = None
  let obj_fn = fn(u : Array[Double]) -> Double {
    if eval_err is Some(_) {
      return 0.0
    }
    let w = stick_break_to_simplex(u, k)
    let comp = blend_endmembers(endmembers, w) catch {
      e => {
        eval_err = Some(e)
        return 0.0
      }
    }
    let y = objective(comp)
    if !is_finite(y) {
      eval_err = Some(
        InvalidData(
          "optimize_composition_constrained: objective returned non-finite value \{y}",
        ),
      )
      return 0.0
    }
    y
  }
  let c_fns : Array[(Array[Double]) -> Double] = constraints.map(fn(cf) {
    fn(u : Array[Double]) -> Double {
      if eval_err is Some(_) {
        return 0.0
      }
      let w = stick_break_to_simplex(u, k)
      let comp = blend_endmembers(endmembers, w) catch {
        e => {
          eval_err = Some(e)
          return 0.0
        }
      }
      let cv = cf(comp)
      if !is_finite(cv) {
        eval_err = Some(
          InvalidData(
            "optimize_composition_constrained: constraint returned non-finite value \{cv}",
          ),
        )
        return 0.0
      }
      cv
    }
  })
  let res = @bayes.constrained_bo(
    obj_fn,
    c_fns,
    bounds,
    n_init~,
    n_iter~,
    minimize=!maximize,
    seed~,
  ) catch {
    _ =>
      match eval_err {
        Some(e) => raise e
        None =>
          raise ModelFailed(
            "optimize_composition_constrained: constrained BO failed",
          )
      }
  }
  match eval_err {
    Some(e) => raise e
    None => ()
  }
  let best_weights = stick_break_to_simplex(res.best_x, k)
  let best_composition = blend_endmembers(endmembers, best_weights)
  let history_weights = res.xs.map(fn(u) { stick_break_to_simplex(u, k) })
  {
    best_weights,
    best_composition,
    best_y: res.best_y,
    best_feasible: res.best_feasible,
    history_weights,
    history_y: res.ys,
    history_constraints: res.constraints,
  }
}

///|
/// Inverse of `stick_break_to_simplex`: maps a simplex weight vector `w` (`sum w_k = 1`)
/// back to stick-breaking coordinates `u in [0, 1]^{k-1}`.
fn simplex_to_stick_break(w : Array[Double]) -> Array[Double] {
  let k = w.length()
  let u = Array::make(k - 1, 0.5)
  let mut rem = 1.0
  for j = 0; j < k - 1; j = j + 1 {
    if rem <= 1.0e-15 {
      u[j] = 0.0
    } else {
      let s = w[j] / rem
      let s_clamped = if s < 0.0 { 0.0 } else if s > 1.0 { 1.0 } else { s }
      let exp_p = (k - 1 - j).to_double()
      u[j] = 1.0 - @math.pow(1.0 - s_clamped, exp_p)
      rem = rem - w[j]
      if rem < 0.0 {
        rem = 0.0
      }
    }
  }
  u
}

///|
/// Recommends a parallel batch of `batch_size` diverse candidate compositions over the
/// simplex spanned by `endmembers` using Kriging Believer (`@bayes.suggest_batch_kriging_believer`),
/// enabling multi-sample combinatorial synthesis campaigns.
pub fn suggest_batch_compositions(
  endmembers : Array[@composition.Composition],
  observed_weights : Array[Array[Double]],
  observed_y : Array[Double],
  batch_size : Int,
  maximize? : Bool = true,
  xi? : Double = 0.01,
  seed? : UInt64 = 42UL,
) -> Array[(Array[Double], @composition.Composition)] raise DiscoveryError {
  let k = endmembers.length()
  if k < 2 {
    raise InvalidParameter(
      "suggest_batch_compositions: requires at least 2 endmembers, got \{k}",
    )
  }
  if batch_size < 1 {
    raise InvalidParameter(
      "suggest_batch_compositions: batch_size must be >= 1, got \{batch_size}",
    )
  }
  if !is_finite(xi) || xi < 0.0 {
    raise InvalidParameter(
      "suggest_batch_compositions: xi must be finite and >= 0",
    )
  }
  let n = observed_weights.length()
  if n < 2 || n != observed_y.length() {
    raise InvalidData(
      "suggest_batch_compositions: need >= 2 observed compositions matching observed_y",
    )
  }
  let uniform_w = Array::make(k, 1.0 / k.to_double())
  let _ = blend_endmembers(endmembers, uniform_w)
  let xs : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let w = observed_weights[i]
    if w.length() != k {
      raise InvalidData(
        "suggest_batch_compositions: observed_weights[\{i}] length != \{k}",
      )
    }
    let mut w_sum = 0.0
    for j = 0; j < k; j = j + 1 {
      if !is_finite(w[j]) || w[j] < 0.0 {
        raise InvalidData(
          "suggest_batch_compositions: observed_weights[\{i}][\{j}] must be finite and >= 0",
        )
      }
      w_sum += w[j]
    }
    if w_sum <= 0.0 {
      raise InvalidData(
        "suggest_batch_compositions: observed_weights[\{i}] sum must be > 0",
      )
    }
    let w_norm = Array::makei(k, fn(j) { w[j] / w_sum })
    if !is_finite(observed_y[i]) {
      raise InvalidData(
        "suggest_batch_compositions: non-finite observed_y at index \{i}",
      )
    }
    xs.push(simplex_to_stick_break(w_norm))
  }
  let bounds = Array::make(k - 1, (0.0, 1.0))
  let suggested_u = @bayes.suggest_batch_kriging_believer(
    xs,
    observed_y,
    bounds,
    batch_size,
    minimize=!maximize,
    xi~,
    seed~,
  ) catch {
    _ => raise ModelFailed("suggest_batch_compositions: Kriging Believer failed")
  }
  let out : Array[(Array[Double], @composition.Composition)] = []
  for u in suggested_u {
    let w = stick_break_to_simplex(u, k)
    let comp = blend_endmembers(endmembers, w)
    out.push((w, comp))
  }
  out
}
