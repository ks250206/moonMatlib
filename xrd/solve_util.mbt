///|
fn xrd_param(
  name : String,
  initial : Double,
  lower? : Double,
  upper? : Double,
  fixed~ : Bool = false,
  scale? : Double,
) -> @fit.Parameter {
  @fit.Parameter::new(
    name,
    initial,
    min?=lower,
    max?=upper,
    scale?,
    vary=!fixed,
  )
}

///|
/// Internal solver options for XRD nonlinear least squares (Le Bail, Rietveld, Multiphase).
priv struct XrdFitOptions {
  max_iterations : Int32
  max_evaluations : Int32
  gradient_tolerance : Double
  step_tolerance : Double
  cost_tolerance : Double
}

///|
/// Solves bounded nonlinear least squares for XRD refinement via `ks250206/moonScienceCore/fit::fit_array`
/// (no parameter-count limit; fixed parameters are eliminated internally and expanded with 0 ESD).
/// `weights` are precision weights (`1 / sigma_i^2`), converted to amplitude weights (`sqrt(w_i)`).
fn solve_free_parameters(
  params : Array[@fit.Parameter],
  residual_fn : (Array[Double]) -> Array[Double],
  weights : Array[Double],
  options : XrdFitOptions,
) -> @fit.ArrayFitResult raise XrdError {
  let amp_weights = Array::makei(weights.length(), fn(i) {
    let w = weights[i]
    if w.is_nan() || w.is_inf() || w < 0.0 {
      -1.0
    } else {
      w.sqrt()
    }
  })
  for aw in amp_weights {
    if aw < 0.0 {
      raise RefinementFailed("weights must be finite and non-negative")
    }
  }
  let mut n_free = 0
  for p in params {
    if p.vary {
      n_free += 1
    }
  }
  let eff_max_iter = if n_free > 0 && options.max_evaluations > 0 {
    let q = options.max_evaluations / (2 * n_free + 1)
    let budget = if q < 1 { 1 } else { q }
    if budget < options.max_iterations {
      budget
    } else {
      options.max_iterations
    }
  } else {
    options.max_iterations
  }
  @fit.fit_array(
    params,
    residual_fn,
    weights=amp_weights,
    max_iter=eff_max_iter,
    ftol=options.cost_tolerance,
    xtol=options.step_tolerance,
    gtol=options.gradient_tolerance,
  ) catch {
    e => raise RefinementFailed("XRD fit solver error: \{e}")
  }
}
