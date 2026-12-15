///|
/// Acquisition function strategy for pool-based Bayesian materials discovery.
#derive(Eq, Debug)
pub(all) enum AcquisitionKind {
  /// Expected Improvement with exploration margin `xi`.
  ExpectedImprovement(Double)
  /// Upper (or Lower when minimizing) Confidence Bound with exploration factor `kappa >= 0`.
  UpperConfidenceBound(Double)
  /// Probability of Improvement with exploration margin `xi`.
  ProbabilityOfImprovement(Double)
}

///|
/// Surrogate posterior prediction and acquisition score for one candidate material.
#derive(Debug)
pub struct SurrogatePrediction {
  label : String
  mean : Double
  std : Double
  acquisition_score : Double
}

///|
/// Ranked pool-based Bayesian optimization recommendation across candidate materials.
/// `predictions[i]` aligns with input candidate `i`, and `predictions[best_index]` is the
/// highest-scoring candidate (`best_label`).
#derive(Debug)
pub struct PoolSuggestion {
  best_index : Int32
  best_label : String
  predictions : Array[SurrogatePrediction]
}

///|
/// Returns candidate indices sorted by descending `acquisition_score` (deterministic tie-break
/// by ascending index).
pub fn PoolSuggestion::ranked_indices(self : PoolSuggestion) -> Array[Int32] {
  let n = self.predictions.length()
  let order = Array::makei(n, fn(i) { i })
  order.sort_by(fn(a, b) {
    let sa = self.predictions[a].acquisition_score
    let sb = self.predictions[b].acquisition_score
    if sa > sb {
      -1
    } else if sa < sb {
      1
    } else {
      a.compare(b)
    }
  })
  order
}

///|
fn eval_acquisition(
  mean : Double,
  std : Double,
  best_y : Double,
  maximize : Bool,
  acquisition : AcquisitionKind,
) -> Double raise DiscoveryError {
  match acquisition {
    ExpectedImprovement(xi) => {
      let imp = if maximize { mean - best_y - xi } else { best_y - mean - xi }
      if std <= 1.0e-12 {
        if imp > 0.0 {
          imp
        } else {
          0.0
        }
      } else {
        let z = imp / std
        let cdf = @stats.normal_cdf(z) catch {
          _ => raise ModelFailed("eval_acquisition: normal_cdf failed")
        }
        let pdf = @stats.normal_pdf(z) catch {
          _ => raise ModelFailed("eval_acquisition: normal_pdf failed")
        }
        let ei = imp * cdf + std * pdf
        if ei < 0.0 {
          0.0
        } else {
          ei
        }
      }
    }
    UpperConfidenceBound(kappa) =>
      if maximize {
        mean + kappa * std
      } else {
        kappa * std - mean
      }
    ProbabilityOfImprovement(xi) => {
      let imp = if maximize { mean - best_y - xi } else { best_y - mean - xi }
      if std <= 1.0e-12 {
        if imp > 0.0 {
          1.0
        } else {
          0.0
        }
      } else {
        let z = imp / std
        @stats.normal_cdf(z) catch {
          _ => raise ModelFailed("eval_acquisition: normal_cdf failed")
        }
      }
    }
  }
}

///|
/// Fits an automatic Matérn-5/2 Gaussian Process (with fixed-hyperparameter fallback)
/// on already-standardized `(x_obs_s, y_norm)` and returns unscaled `(means, stds)` on `x_test_s`.
fn fit_predict_gp_standardized_arrays(
  x_obs_s : Array[Array[Double]],
  y_norm : Array[Double],
  x_test_s : Array[Array[Double]],
  y_mean : Double,
  y_std : Double,
  eff_noise : Double,
  fallback_l : Double,
  ctx : String,
) -> (Array[Double], Array[Double]) raise DiscoveryError {
  let n_obs = x_obs_s.length()
  let gp = if n_obs >= 3 {
    @bayes.GaussianProcess::fit_auto(
      x_obs_s,
      y_norm,
      family=@bayes.KernelFamily::Matern52Family,
      optimize_noise=false,
      fixed_noise_var=eff_noise,
    ) catch {
      _ =>
        @bayes.GaussianProcess::fit(
          x_obs_s,
          y_norm,
          kernel=@bayes.Kernel::Matern52(fallback_l, 1.0),
          noise_var=eff_noise,
        ) catch {
          _ => raise ModelFailed("\{ctx}: Gaussian Process fit failed")
        }
    }
  } else {
    @bayes.GaussianProcess::fit(
      x_obs_s,
      y_norm,
      kernel=@bayes.Kernel::Matern52(fallback_l, 1.0),
      noise_var=eff_noise,
    ) catch {
      _ => raise ModelFailed("\{ctx}: Gaussian Process fit failed")
    }
  }

  let (pred_means_norm, pred_stds_norm) = gp.predict(x_test_s)
  let n_test = x_test_s.length()
  let means = Array::makei(n_test, fn(i) {
    y_mean + y_std * pred_means_norm.unsafe_get(i)
  })
  let stds = Array::makei(n_test, fn(i) { y_std * pred_stds_norm.unsafe_get(i) })
  (means, stds)
}

///|
/// Fits feature and target standardization strictly on already-validated `(train_x, train_y)`,
/// fits an automatic Matérn-5/2 Gaussian Process (with fixed-hyperparameter fallback),
/// and returns unscaled `(means, stds)` predictions on already-validated `test_x`.
fn fit_predict_standardized_gp(
  train_x : Array[Array[Double]],
  train_y : Array[Double],
  test_x : Array[Array[Double]],
  noise_var : Double,
  ctx : String,
) -> (Array[Double], Array[Double]) raise DiscoveryError {
  let n_obs = train_x.length()
  let n_test = test_x.length()
  let d = train_x.unsafe_get(0).length()
  let nf = n_obs.to_double()

  // Row-major mean/std computation without redundant validation passes.
  let means = FixedArray::make(d, 0.0)
  for i = 0; i < n_obs; i = i + 1 {
    let row = train_x.unsafe_get(i)
    for j = 0; j < d; j = j + 1 {
      means.unsafe_set(j, means.unsafe_get(j) + row.unsafe_get(j))
    }
  }
  for j = 0; j < d; j = j + 1 {
    means.unsafe_set(j, means.unsafe_get(j) / nf)
  }
  let vars = FixedArray::make(d, 0.0)
  for i = 0; i < n_obs; i = i + 1 {
    let row = train_x.unsafe_get(i)
    for j = 0; j < d; j = j + 1 {
      let diff = row.unsafe_get(j) - means.unsafe_get(j)
      vars.unsafe_set(j, vars.unsafe_get(j) + diff * diff)
    }
  }
  let inv_stds = FixedArray::make(d, 1.0)
  let mut active_dims = 0
  for j = 0; j < d; j = j + 1 {
    let sd = (vars.unsafe_get(j) / nf).sqrt()
    if sd > 1.0e-12 {
      inv_stds.unsafe_set(j, 1.0 / sd)
      active_dims = active_dims + 1
    }
  }
  let x_obs_s : Array[Array[Double]] = Array::make(n_obs, [])
  for i = 0; i < n_obs; i = i + 1 {
    let row = train_x.unsafe_get(i)
    let out_row = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      out_row.unsafe_set(
        j,
        (row.unsafe_get(j) - means.unsafe_get(j)) * inv_stds.unsafe_get(j),
      )
    }
    x_obs_s.unsafe_set(i, out_row)
  }
  let x_test_s : Array[Array[Double]] = Array::make(n_test, [])
  for i = 0; i < n_test; i = i + 1 {
    let row = test_x.unsafe_get(i)
    let out_row = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      out_row.unsafe_set(
        j,
        (row.unsafe_get(j) - means.unsafe_get(j)) * inv_stds.unsafe_get(j),
      )
    }
    x_test_s.unsafe_set(i, out_row)
  }

  let mut y_sum = 0.0
  for i = 0; i < n_obs; i = i + 1 {
    y_sum = y_sum + train_y.unsafe_get(i)
  }
  let y_mean = y_sum / nf
  let mut y_var_sum = 0.0
  for i = 0; i < n_obs; i = i + 1 {
    let diff = train_y.unsafe_get(i) - y_mean
    y_var_sum = y_var_sum + diff * diff
  }
  let raw_y_std = (y_var_sum / nf).sqrt()
  let y_std = if raw_y_std > 1.0e-6 { raw_y_std } else { 1.0 }
  let inv_y_std = 1.0 / y_std
  let y_norm = Array::makei(n_obs, fn(i) {
    (train_y.unsafe_get(i) - y_mean) * inv_y_std
  })
  let scaled_noise = noise_var / (y_std * y_std)
  let eff_noise = if scaled_noise > 1.0e-8 { scaled_noise } else { 1.0e-8 }
  let fallback_l = if active_dims > 0 {
    active_dims.to_double().sqrt()
  } else {
    d.to_double().sqrt()
  }

  fit_predict_gp_standardized_arrays(
    x_obs_s, y_norm, x_test_s, y_mean, y_std, eff_noise, fallback_l, ctx,
  )
}

///|
/// Pool-based Gaussian Process Bayesian Optimization:
/// standardizes feature vectors (`StandardScaler`), fits an automatic Matérn-5/2 GP surrogate
/// via `@bayes.GaussianProcess::fit_auto` (falling back to fixed-hyperparameter Matérn-5/2 GP
/// when needed), predicts `(mean, std)` for every candidate in the pool, and evaluates exact
/// analytical EI / UCB / PI acquisition scores to recommend the next material to synthesize.
pub fn suggest_next_candidate(
  observed_x : Array[Array[Double]],
  observed_y : Array[Double],
  candidate_x : Array[Array[Double]],
  candidate_labels : Array[String],
  maximize~ : Bool = true,
  acquisition~ : AcquisitionKind = ExpectedImprovement(0.01),
  noise_var~ : Double = 1.0e-4,
) -> PoolSuggestion raise DiscoveryError {
  let (n_obs, d) = validate_feature_matrix(
    observed_x, "suggest_next_candidate(observed_x)",
  )
  if observed_y.length() != n_obs {
    raise InvalidData(
      "suggest_next_candidate: observed_y length \{observed_y.length()} does not match observed_x length \{n_obs}",
    )
  }
  for i = 0; i < n_obs; i = i + 1 {
    if !is_finite(observed_y[i]) {
      raise InvalidData(
        "suggest_next_candidate: non-finite observed_y at index \{i}",
      )
    }
  }
  let (n_cand, d_cand) = validate_feature_matrix(
    candidate_x, "suggest_next_candidate(candidate_x)",
  )
  if d_cand != d {
    raise InvalidData(
      "suggest_next_candidate: candidate feature dimension \{d_cand} does not match observed dimension \{d}",
    )
  }
  if candidate_labels.length() != n_cand {
    raise InvalidData(
      "suggest_next_candidate: candidate_labels length \{candidate_labels.length()} does not match candidate_x length \{n_cand}",
    )
  }
  if !is_finite(noise_var) || noise_var < 0.0 {
    raise InvalidParameter(
      "suggest_next_candidate: noise_var must be finite and >= 0, got \{noise_var}",
    )
  }
  match acquisition {
    ExpectedImprovement(xi) | ProbabilityOfImprovement(xi) =>
      if !is_finite(xi) {
        raise InvalidParameter(
          "suggest_next_candidate: exploration margin xi must be finite",
        )
      }
    UpperConfidenceBound(kappa) =>
      if !is_finite(kappa) || kappa < 0.0 {
        raise InvalidParameter(
          "suggest_next_candidate: UCB kappa must be finite and >= 0, got \{kappa}",
        )
      }
  }

  let mut best_y = observed_y[0]
  for i = 1; i < n_obs; i = i + 1 {
    let yi = observed_y[i]
    if maximize {
      if yi > best_y {
        best_y = yi
      }
    } else if yi < best_y {
      best_y = yi
    }
  }

  let (pred_means, pred_stds) = fit_predict_standardized_gp(
    observed_x, observed_y, candidate_x, noise_var, "suggest_next_candidate",
  )
  let predictions : Array[SurrogatePrediction] = Array::make(n_cand, {
    label: "",
    mean: 0.0,
    std: 0.0,
    acquisition_score: 0.0,
  })
  let mut best_index : Int32 = 0
  let mut best_score = -1.0e300
  for i = 0; i < n_cand; i = i + 1 {
    let mean = pred_means[i]
    let std = pred_stds[i]
    let score = eval_acquisition(mean, std, best_y, maximize, acquisition)
    predictions[i] = {
      label: candidate_labels[i],
      mean,
      std,
      acquisition_score: score,
    }
    if i == 0 || score > best_score {
      best_score = score
      best_index = i
    }
  }
  { best_index, best_label: candidate_labels[best_index], predictions, }
}

///|
/// Out-of-fold cross-validation metrics and predictions for a Gaussian Process surrogate model.
#derive(Debug)
pub struct CvValidationResult {
  n_folds : Int32
  rmse : Double
  mae : Double
  r_squared : Double
  y_true : Array[Double]
  y_pred : Array[Double]
  y_std : Array[Double]
}

///|
/// Performs deterministic target-stratified cyclic `k`-fold cross-validation (or exact
/// Leave-One-Out cross-validation when `n_folds >= n` or `n_folds <= 0`) of the Matérn-5/2
/// Gaussian Process surrogate model.
///
/// Both `StandardScaler` feature standardization and target normalization are fitted strictly
/// inside each training fold (zero data leakage), returning aligned out-of-fold predictions,
/// posterior standard deviations, RMSE, MAE, and `R^2`.
pub fn cross_validate_gp(
  x : Array[Array[Double]],
  y : Array[Double],
  n_folds~ : Int32 = 5,
  noise_var~ : Double = 1.0e-4,
) -> CvValidationResult raise DiscoveryError {
  let (n, d) = validate_feature_matrix(x, "cross_validate_gp(x)")
  if n < 2 {
    raise InvalidData(
      "cross_validate_gp: requires at least 2 samples, got \{n}",
    )
  }
  if y.length() != n {
    raise InvalidData(
      "cross_validate_gp: y length \{y.length()} does not match x length \{n}",
    )
  }
  for i = 0; i < n; i = i + 1 {
    if !is_finite(y.unsafe_get(i)) {
      raise InvalidData("cross_validate_gp: non-finite y at index \{i}")
    }
  }
  if !is_finite(noise_var) || noise_var < 0.0 {
    raise InvalidParameter(
      "cross_validate_gp: noise_var must be finite and >= 0, got \{noise_var}",
    )
  }
  if n_folds == 1 {
    raise InvalidParameter(
      "cross_validate_gp: n_folds must be >= 2 (or <= 0 for Leave-One-Out CV), got 1",
    )
  }
  let k_folds = if n_folds <= 0 || n_folds >= n { n } else { n_folds }

  // Deterministic target-stratified cyclic fold assignment:
  // sort sample indices by ascending y (tie-break by ascending index), assign rank % k_folds.
  let order = Array::makei(n, fn(i) { i })
  order.sort_by(fn(a, b) {
    let ya = y.unsafe_get(a)
    let yb = y.unsafe_get(b)
    if ya < yb {
      -1
    } else if ya > yb {
      1
    } else {
      a.compare(b)
    }
  })
  let fold_of = FixedArray::make(n, 0)
  for rank = 0; rank < n; rank = rank + 1 {
    fold_of.unsafe_set(order.unsafe_get(rank), rank % k_folds)
  }
  // Pre-group test indices per fold in ascending sample order.
  let fold_buckets : Array[Array[Int32]] = Array::makei(k_folds, fn(_) { [] })
  for i = 0; i < n; i = i + 1 {
    fold_buckets.unsafe_get(fold_of.unsafe_get(i)).push(i)
  }

  // Exclude globally constant columns (which standardize to identically 0.0 in both
  // train and test for every fold and contribute 0.0 to every isotropic kernel distance).
  let active_cols : Array[Int32] = []
  let row0 = x.unsafe_get(0)
  for j = 0; j < d; j = j + 1 {
    let v0 = row0.unsafe_get(j)
    let mut varies = false
    for i = 1; i < n; i = i + 1 {
      if x.unsafe_get(i).unsafe_get(j) != v0 {
        varies = true
        break
      }
    }
    if varies {
      active_cols.push(j)
    }
  }
  if active_cols.is_empty() {
    active_cols.push(0)
  }
  let d_eff = active_cols.length()
  // Pack active features once into a contiguous flat row-major buffer (`n * d_eff`).
  let x_compact = FixedArray::make(n * d_eff, 0.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    let ri = i * d_eff
    for c = 0; c < d_eff; c = c + 1 {
      x_compact.unsafe_set(ri + c, row.unsafe_get(active_cols.unsafe_get(c)))
    }
  }

  // Reusable per-fold workspaces.
  let col_means = FixedArray::make(d_eff, 0.0)
  let col_vars = FixedArray::make(d_eff, 0.0)
  let col_inv_stds = FixedArray::make(d_eff, 1.0)
  let train_idx = FixedArray::make(n, 0)
  let y_pred = Array::make(n, 0.0)
  let y_std = Array::make(n, 0.0)

  for f = 0; f < k_folds; f = f + 1 {
    let test_idx = fold_buckets.unsafe_get(f)
    let n_test = test_idx.length()
    let mut n_train = 0
    for i = 0; i < n; i = i + 1 {
      if fold_of.unsafe_get(i) != f {
        train_idx.unsafe_set(n_train, i)
        n_train = n_train + 1
      }
    }
    let nf_train = n_train.to_double()

    // Fit column means and standard deviations strictly on training fold `train_idx`.
    for c = 0; c < d_eff; c = c + 1 {
      col_means.unsafe_set(c, 0.0)
      col_vars.unsafe_set(c, 0.0)
    }
    let mut y_sum = 0.0
    for ti = 0; ti < n_train; ti = ti + 1 {
      let orig = train_idx.unsafe_get(ti)
      y_sum = y_sum + y.unsafe_get(orig)
      let ri = orig * d_eff
      for c = 0; c < d_eff; c = c + 1 {
        col_means.unsafe_set(
          c,
          col_means.unsafe_get(c) + x_compact.unsafe_get(ri + c),
        )
      }
    }
    for c = 0; c < d_eff; c = c + 1 {
      col_means.unsafe_set(c, col_means.unsafe_get(c) / nf_train)
    }
    let y_mean = y_sum / nf_train
    let mut y_var_sum = 0.0
    for ti = 0; ti < n_train; ti = ti + 1 {
      let orig = train_idx.unsafe_get(ti)
      let dy = y.unsafe_get(orig) - y_mean
      y_var_sum = y_var_sum + dy * dy
      let ri = orig * d_eff
      for c = 0; c < d_eff; c = c + 1 {
        let diff = x_compact.unsafe_get(ri + c) - col_means.unsafe_get(c)
        col_vars.unsafe_set(c, col_vars.unsafe_get(c) + diff * diff)
      }
    }
    let mut active_dims = 0
    for c = 0; c < d_eff; c = c + 1 {
      let sd = (col_vars.unsafe_get(c) / nf_train).sqrt()
      if sd > 1.0e-12 {
        col_inv_stds.unsafe_set(c, 1.0 / sd)
        active_dims = active_dims + 1
      } else {
        col_inv_stds.unsafe_set(c, 1.0)
      }
    }

    let raw_y_std = (y_var_sum / nf_train).sqrt()
    let y_std_fold = if raw_y_std > 1.0e-6 { raw_y_std } else { 1.0 }
    let inv_y_std = 1.0 / y_std_fold
    let scaled_noise = noise_var / (y_std_fold * y_std_fold)
    let eff_noise = if scaled_noise > 1.0e-8 { scaled_noise } else { 1.0e-8 }
    let fallback_l = if active_dims > 0 {
      active_dims.to_double().sqrt()
    } else {
      d.to_double().sqrt()
    }

    let x_train_s : Array[Array[Double]] = Array::make(n_train, [])
    let y_norm = Array::make(n_train, 0.0)
    for ti = 0; ti < n_train; ti = ti + 1 {
      let orig = train_idx.unsafe_get(ti)
      y_norm.unsafe_set(ti, (y.unsafe_get(orig) - y_mean) * inv_y_std)
      let ri = orig * d_eff
      let row = Array::make(d_eff, 0.0)
      for c = 0; c < d_eff; c = c + 1 {
        row.unsafe_set(
          c,
          (x_compact.unsafe_get(ri + c) - col_means.unsafe_get(c)) *
          col_inv_stds.unsafe_get(c),
        )
      }
      x_train_s.unsafe_set(ti, row)
    }
    let x_test_s : Array[Array[Double]] = Array::make(n_test, [])
    for te = 0; te < n_test; te = te + 1 {
      let orig = test_idx.unsafe_get(te)
      let ri = orig * d_eff
      let row = Array::make(d_eff, 0.0)
      for c = 0; c < d_eff; c = c + 1 {
        row.unsafe_set(
          c,
          (x_compact.unsafe_get(ri + c) - col_means.unsafe_get(c)) *
          col_inv_stds.unsafe_get(c),
        )
      }
      x_test_s.unsafe_set(te, row)
    }

    let (fold_means, fold_stds) = fit_predict_gp_standardized_arrays(
      x_train_s, y_norm, x_test_s, y_mean, y_std_fold, eff_noise, fallback_l, "cross_validate_gp",
    )
    for j = 0; j < n_test; j = j + 1 {
      let orig = test_idx.unsafe_get(j)
      y_pred.unsafe_set(orig, fold_means.unsafe_get(j))
      y_std.unsafe_set(orig, fold_stds.unsafe_get(j))
    }
  }

  let y_true = y.copy()
  let mut sum_y = 0.0
  let mut ss_res = 0.0
  let mut sum_abs = 0.0
  for i = 0; i < n; i = i + 1 {
    sum_y = sum_y + y_true[i]
    let err = y_pred[i] - y_true[i]
    ss_res = ss_res + err * err
    sum_abs = sum_abs + err.abs()
  }
  let nf = n.to_double()
  let mean_y = sum_y / nf
  let mut ss_tot = 0.0
  for i = 0; i < n; i = i + 1 {
    let dy = y_true[i] - mean_y
    ss_tot = ss_tot + dy * dy
  }
  let rmse = (ss_res / nf).sqrt()
  let mae = sum_abs / nf
  let r_squared = if ss_tot <= 1.0e-30 {
    if ss_res <= 1.0e-30 {
      1.0
    } else {
      0.0
    }
  } else {
    1.0 - ss_res / ss_tot
  }
  { n_folds: k_folds, rmse, mae, r_squared, y_true, y_pred, y_std, }
}

///|
/// High-level pool-based Bayesian discovery over chemical compositions:
/// featurizes all observed and candidate `Composition`s with Magpie descriptors and calls
/// `suggest_next_candidate`.
pub fn suggest_next_composition(
  observed : Array[(@composition.Composition, Double)],
  candidates : Array[@composition.Composition],
  maximize~ : Bool = true,
  acquisition~ : AcquisitionKind = ExpectedImprovement(0.01),
  noise_var~ : Double = 1.0e-4,
) -> PoolSuggestion raise DiscoveryError {
  if observed.is_empty() {
    raise InvalidData("suggest_next_composition: observed list cannot be empty")
  }
  if candidates.is_empty() {
    raise InvalidData(
      "suggest_next_composition: candidates list cannot be empty",
    )
  }
  let observed_x : Array[Array[Double]] = []
  let observed_y : Array[Double] = []
  for pair in observed {
    let (comp, y) = pair
    // Pass sentinel label to avoid redundant `reduced_formula()` formatting on observed entries.
    let fv = featurize_composition(comp, label="_")
    observed_x.push(fv.values)
    observed_y.push(y)
  }
  let candidate_x : Array[Array[Double]] = []
  let candidate_labels : Array[String] = []
  for comp in candidates {
    let fv = featurize_composition(comp)
    candidate_x.push(fv.values)
    candidate_labels.push(fv.label)
  }
  suggest_next_candidate(
    observed_x,
    observed_y,
    candidate_x,
    candidate_labels,
    maximize~,
    acquisition~,
    noise_var~,
  )
}

///|
/// Result of continuous Bayesian optimization over a composition simplex.
/// `best_x` and each row of `history_x` store the endmember **formula-unit mole fractions**
/// `w` (`w_k >= 0`, `sum_k w_k == 1.0`), corresponding to `sum_k w_k * endmembers[k]`.
#derive(Debug)
pub struct ContinuousOptResult {
  best_x : Array[Double]
  best_y : Double
  history_x : Array[Array[Double]]
  history_y : Array[Double]
}

///|
/// Maps box coordinates `u in [0, 1]^{k-1}` surjectively and with uniform simplex measure
/// onto the `(k-1)`-simplex `w in Delta^{k-1}` via Beta stick-breaking:
/// `s_j = 1 - (1 - u_j)^(1 / (k - 1 - j))`.
fn stick_break_to_simplex(u : Array[Double], k : Int32) -> Array[Double] {
  let w = Array::make(k, 0.0)
  let mut rem = 1.0
  for j = 0; j < k - 1; j = j + 1 {
    let uj = if u[j] < 0.0 { 0.0 } else if u[j] > 1.0 { 1.0 } else { u[j] }
    let power = 1.0 / (k - 1 - j).to_double()
    let s = 1.0 - @math.pow(1.0 - uj, power)
    let wj = rem * s
    w[j] = wj
    rem = rem - wj
    if rem < 0.0 {
      rem = 0.0
    }
  }
  w[k - 1] = rem
  // Renormalize to guarantee exact unit sum up to machine precision.
  let mut total = 0.0
  for j = 0; j < k; j = j + 1 {
    total = total + w[j]
  }
  if total > 0.0 {
    for j = 0; j < k; j = j + 1 {
      w[j] = w[j] / total
    }
  } else {
    w[0] = 1.0
  }
  w
}

///|
/// Blends `endmembers` by non-negative **formula-unit mole fractions** `weights`
/// (`sum_k weights[k] * endmembers[k]`, `weights[k] >= 0`, `sum(weights) == 1`).
///
/// Convention note: unlike `@composition.Composition::blend` (which first normalizes each
/// endmember to 1 atom and therefore blends by **atomic fractions**), `blend_endmembers`
/// preserves each endmember's written formula unit so `w_k` represents moles of formula
/// unit `k` (e.g., `0.5 * Fe2O3 + 0.5 * MgO -> FeMg0.5O2`, whereas for equal-sized
/// formula units such as `BaTiO3`/`SrTiO3`/`CaTiO3`, formula-unit mole fractions and
/// atomic fractions coincide).
fn blend_endmembers(
  endmembers : Array[@composition.Composition],
  weights : Array[Double],
) -> @composition.Composition raise DiscoveryError {
  if endmembers.is_empty() {
    raise InvalidParameter("blend_endmembers: endmembers cannot be empty")
  }
  if weights.length() != endmembers.length() {
    raise InvalidParameter(
      "blend_endmembers: weights length \{weights.length()} does not match endmembers length \{endmembers.length()}",
    )
  }
  let mut w_sum = 0.0
  for i = 0; i < weights.length(); i = i + 1 {
    let wi = weights[i]
    if !is_finite(wi) || wi < 0.0 {
      raise InvalidParameter(
        "blend_endmembers: weight at index \{i} must be finite and >= 0, got \{wi}",
      )
    }
    w_sum = w_sum + wi
  }
  if w_sum <= 0.0 {
    raise InvalidParameter("blend_endmembers: sum of weights must be positive")
  }
  let counts : Map[String, Double] = Map([])
  for i = 0; i < endmembers.length(); i = i + 1 {
    let wi = weights[i]
    if wi <= 0.0 {
      continue
    }
    for entry in endmembers[i].entries() {
      let (sym, amt) = entry
      let prev = counts.get(sym).unwrap_or(0.0)
      counts.set(sym, prev + wi * amt)
    }
  }
  let entries : Array[(String, Double)] = []
  counts.each(fn(sym, amt) { if amt > 0.0 { entries.push((sym, amt)) } })
  @composition.Composition::from_amounts(entries) catch {
    _ =>
      raise InvalidData("blend_endmembers: failed to build blended composition")
  }
}

///|
/// Runs continuous Bayesian optimization (`@bayes.bayesian_optimize`) over the composition
/// simplex spanned by `endmembers` using **formula-unit mole fractions**
/// (`sum_k w_k * endmembers[k]`, `w_k >= 0`, `sum w_k = 1`).
///
/// Note: weights `w_k` are formula-unit mole fractions (not atomic fractions as in
/// `@composition.Composition::blend`; the two coincide whenever all endmembers have the
/// same `total_atoms()`).
///
/// Returns `(ContinuousOptResult, optimal_composition)` where `best_x` and `history_x` are
/// the endmember formula-unit mole fraction vectors `w`. Raises `DiscoveryError` if
/// blending fails or `objective` returns a non-finite value.
pub fn optimize_composition_simplex(
  endmembers : Array[@composition.Composition],
  objective : (@composition.Composition) -> Double,
  n_init~ : Int32 = 8,
  n_iter~ : Int32 = 20,
  maximize~ : Bool = true,
  seed~ : UInt64 = 42UL,
) -> (ContinuousOptResult, @composition.Composition) raise DiscoveryError {
  let k = endmembers.length()
  if k < 2 {
    raise InvalidParameter(
      "optimize_composition_simplex: requires at least 2 endmembers, got \{k}",
    )
  }
  if n_init < 1 {
    raise InvalidParameter(
      "optimize_composition_simplex: n_init must be >= 1, got \{n_init}",
    )
  }
  if n_iter < 0 {
    raise InvalidParameter(
      "optimize_composition_simplex: n_iter must be >= 0, got \{n_iter}",
    )
  }
  // Upfront validation that endmember blending succeeds on the simplex interior.
  let uniform_w = Array::make(k, 1.0 / k.to_double())
  let _ = blend_endmembers(endmembers, uniform_w)
  let dim = k - 1
  let lower = Array::make(dim, 0.0)
  let upper = Array::make(dim, 1.0)
  let mut eval_err : DiscoveryError? = None
  let eval_min = fn(u : Array[Double]) -> Double {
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
          "optimize_composition_simplex: objective returned non-finite value \{y}",
        ),
      )
      return 0.0
    }
    if maximize {
      -y
    } else {
      y
    }
  }
  let bo = @bayes.bayesian_optimize(
    eval_min,
    lower,
    upper,
    n_init~,
    n_iter~,
    kernel=@bayes.Kernel::Matern52(0.4, 1.0),
    acquisition=@bayes.Acquisition::ExpectedImprovement(0.01),
    n_candidates=256,
    seed~,
  ) catch {
    _ =>
      match eval_err {
        Some(e) => raise e
        None =>
          raise ModelFailed(
            "optimize_composition_simplex: Bayesian optimization failed",
          )
      }
  }
  match eval_err {
    Some(e) => raise e
    None => ()
  }
  let best_w = stick_break_to_simplex(bo.best_x, k)
  let best_y = if maximize { -bo.best_y } else { bo.best_y }
  let history_x = bo.x_history.map(fn(u) { stick_break_to_simplex(u, k) })
  let history_y = bo.y_history.map(fn(y) { if maximize { -y } else { y } })
  let best_comp = blend_endmembers(endmembers, best_w)
  ({ best_x: best_w, best_y, history_x, history_y, }, best_comp)
}

///|
/// Result of multi-objective Bayesian optimization over a composition simplex.
/// `pareto_weights` and `history_weights` store endmember **formula-unit mole fractions**
/// `w` (`w_k >= 0`, `sum_k w_k == 1.0`).
#derive(Debug)
pub struct MultiObjectiveOptResult {
  pareto_weights : Array[Array[Double]]
  pareto_compositions : Array[@composition.Composition]
  pareto_objectives : Array[Array[Double]]
  history_weights : Array[Array[Double]]
  history_objectives : Array[Array[Double]]
  hypervolume : Double
}

///|
/// Runs multi-objective Bayesian optimization (`@bayes.multi_objective_bo`) over the
/// composition simplex spanned by `endmembers` using **formula-unit mole fractions**
/// (`sum_k w_k * endmembers[k]`, `w_k >= 0`, `sum w_k = 1`) to discover the Pareto front
/// trading off `n_objectives >= 2` competing material properties.
///
/// Note: weights `w_k` are formula-unit mole fractions (not atomic fractions as in
/// `@composition.Composition::blend`). Raises `DiscoveryError` if blending fails or if
/// `objectives(comp)` does not return exactly `n_objectives` finite values.
pub fn optimize_composition_pareto(
  endmembers : Array[@composition.Composition],
  objectives : (@composition.Composition) -> Array[Double],
  n_objectives : Int32,
  maximize~ : Array[Bool] = [],
  n_init~ : Int32 = 8,
  n_iter~ : Int32 = 16,
  ref_point? : Array[Double],
  seed~ : UInt64 = 42UL,
) -> MultiObjectiveOptResult raise DiscoveryError {
  let k = endmembers.length()
  if k < 2 {
    raise InvalidParameter(
      "optimize_composition_pareto: requires at least 2 endmembers, got \{k}",
    )
  }
  if n_objectives < 2 {
    raise InvalidParameter(
      "optimize_composition_pareto: n_objectives must be >= 2, got \{n_objectives}",
    )
  }
  if n_init < 1 {
    raise InvalidParameter(
      "optimize_composition_pareto: n_init must be >= 1, got \{n_init}",
    )
  }
  if n_iter < 0 {
    raise InvalidParameter(
      "optimize_composition_pareto: n_iter must be >= 0, got \{n_iter}",
    )
  }
  let max_flags = if maximize.is_empty() {
    Array::make(n_objectives, false)
  } else if maximize.length() == n_objectives {
    maximize
  } else {
    raise InvalidParameter(
      "optimize_composition_pareto: maximize length \{maximize.length()} must match n_objectives \{n_objectives}",
    )
  }
  let rp_min : Array[Double]? = match ref_point {
    Some(rp) => {
      if rp.length() != n_objectives {
        raise InvalidParameter(
          "optimize_composition_pareto: ref_point length \{rp.length()} must match n_objectives \{n_objectives}",
        )
      }
      for j = 0; j < n_objectives; j = j + 1 {
        if !is_finite(rp[j]) {
          raise InvalidParameter(
            "optimize_composition_pareto: non-finite ref_point at index \{j}",
          )
        }
      }
      Some(
        Array::makei(n_objectives, fn(j) {
          if max_flags[j] {
            -rp[j]
          } else {
            rp[j]
          }
        }),
      )
    }
    None => None
  }
  // Upfront validation that endmember blending succeeds on the simplex interior.
  let uniform_w = Array::make(k, 1.0 / k.to_double())
  let _ = blend_endmembers(endmembers, uniform_w)
  let dim = k - 1
  let lower = Array::make(dim, 0.0)
  let upper = Array::make(dim, 1.0)
  let mut eval_err : DiscoveryError? = None
  let eval_min = fn(u : Array[Double]) -> Array[Double] {
    if eval_err is Some(_) {
      return Array::make(n_objectives, 0.0)
    }
    let w = stick_break_to_simplex(u, k)
    let comp = blend_endmembers(endmembers, w) catch {
      e => {
        eval_err = Some(e)
        return Array::make(n_objectives, 0.0)
      }
    }
    let raw = objectives(comp)
    if raw.length() != n_objectives {
      eval_err = Some(
        InvalidData(
          "optimize_composition_pareto: objectives returned length \{raw.length()}, expected \{n_objectives}",
        ),
      )
      return Array::make(n_objectives, 0.0)
    }
    for j = 0; j < n_objectives; j = j + 1 {
      if !is_finite(raw[j]) {
        eval_err = Some(
          InvalidData(
            "optimize_composition_pareto: non-finite objective value at index \{j}",
          ),
        )
        return Array::make(n_objectives, 0.0)
      }
    }
    Array::makei(n_objectives, fn(j) {
      if max_flags[j] {
        -raw[j]
      } else {
        raw[j]
      }
    })
  }
  let mobo = match rp_min {
    Some(rp) =>
      @bayes.multi_objective_bo(
        eval_min,
        lower,
        upper,
        n_objectives,
        n_init~,
        n_iter~,
        ref_point=rp,
        seed~,
      ) catch {
        _ =>
          match eval_err {
            Some(e) => raise e
            None =>
              raise ModelFailed(
                "optimize_composition_pareto: multi-objective BO failed",
              )
          }
      }
    None =>
      @bayes.multi_objective_bo(
        eval_min,
        lower,
        upper,
        n_objectives,
        n_init~,
        n_iter~,
        seed~,
      ) catch {
        _ =>
          match eval_err {
            Some(e) => raise e
            None =>
              raise ModelFailed(
                "optimize_composition_pareto: multi-objective BO failed",
              )
          }
      }
  }
  match eval_err {
    Some(e) => raise e
    None => ()
  }
  let restore_obj = fn(y_min : Array[Double]) -> Array[Double] {
    Array::makei(n_objectives, fn(j) {
      if max_flags[j] {
        -y_min[j]
      } else {
        y_min[j]
      }
    })
  }
  let pareto_weights = mobo.pareto_x.map(fn(u) { stick_break_to_simplex(u, k) })
  let pareto_compositions : Array[@composition.Composition] = []
  for w in pareto_weights {
    pareto_compositions.push(blend_endmembers(endmembers, w))
  }
  let pareto_objectives = mobo.pareto_y.map(restore_obj)
  let history_weights = mobo.x_history.map(fn(u) {
    stick_break_to_simplex(u, k)
  })
  let history_objectives = mobo.y_history.map(restore_obj)
  {
    pareto_weights,
    pareto_compositions,
    pareto_objectives,
    history_weights,
    history_objectives,
    hypervolume: mobo.hypervolume,
  }
}

///|
/// Non-dominated Pareto front extracted from a multi-objective materials dataset.
#derive(Debug)
pub struct ParetoResult {
  front_indices : Array[Int32]
  front_labels : Array[String]
  front_objectives : Array[Array[Double]]
  hypervolume : Double?
}

///|
/// Extracts the non-dominated Pareto front from `objectives` (`n_points x n_objectives`)
/// using `@bayes.pareto_front`.
///
/// - `maximize`: per-objective direction (`true` = maximize, `false` = minimize). When empty,
///   all objectives are minimized.
/// - `ref_point`: optional reference point in original objective coordinates; when provided
///   for 2-objective problems, computes the exact dominated 2D hypervolume via `@bayes.hypervolume_2d`.
pub fn extract_pareto_front(
  objectives : Array[Array[Double]],
  labels : Array[String],
  maximize~ : Array[Bool] = [],
  ref_point? : Array[Double],
) -> ParetoResult raise DiscoveryError {
  let (n, m) = validate_feature_matrix(
    objectives, "extract_pareto_front(objectives)",
  )
  if labels.length() != n {
    raise InvalidData(
      "extract_pareto_front: labels length \{labels.length()} does not match objectives length \{n}",
    )
  }
  let max_flags = if maximize.is_empty() {
    Array::make(m, false)
  } else if maximize.length() == m {
    maximize
  } else {
    raise InvalidParameter(
      "extract_pareto_front: maximize length \{maximize.length()} must match objective count \{m}",
    )
  }
  match ref_point {
    Some(rp) => {
      if rp.length() != m {
        raise InvalidParameter(
          "extract_pareto_front: ref_point length \{rp.length()} must match objective count \{m}",
        )
      }
      for j = 0; j < m; j = j + 1 {
        if !is_finite(rp[j]) {
          raise InvalidParameter(
            "extract_pareto_front: non-finite ref_point at index \{j}",
          )
        }
      }
    }
    None => ()
  }
  let xs : Array[Array[Double]] = Array::makei(n, fn(i) { [i.to_double()] })
  let ys_min : Array[Array[Double]] = Array::makei(n, fn(i) {
    Array::makei(m, fn(j) {
      if max_flags[j] {
        -objectives[i][j]
      } else {
        objectives[i][j]
      }
    })
  })
  let (px, py_min) = @bayes.pareto_front(xs, ys_min)
  let front_indices : Array[Int32] = []
  let front_labels : Array[String] = []
  let front_objectives : Array[Array[Double]] = []
  for k = 0; k < px.length(); k = k + 1 {
    let idx = px[k][0].round().to_int()
    front_indices.push(idx)
    front_labels.push(labels[idx])
    front_objectives.push(objectives[idx].copy())
  }
  let hypervolume : Double? = match ref_point {
    Some(rp) =>
      if m == 2 {
        let rp_min = [
          if max_flags[0] {
            -rp[0]
          } else {
            rp[0]
          },
          if max_flags[1] {
            -rp[1]
          } else {
            rp[1]
          },
        ]
        let hv = @bayes.hypervolume_2d(py_min, rp_min) catch {
          _ => raise ModelFailed("extract_pareto_front: hypervolume_2d failed")
        }
        Some(hv)
      } else {
        None
      }
    None => None
  }
  { front_indices, front_labels, front_objectives, hypervolume, }
}
