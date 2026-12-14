///|
/// Maximum number of parameters accepted by a single `@curvefit.solve` call.
const CURVEFIT_MAX_PARAMS : Int32 = 64

///|
/// Wraps `@curvefit.solve` so that fixed parameters do not count against curvefit's
/// 64-parameter limit. When the full parameter vector fits, curvefit is called directly.
/// Otherwise only the free parameters are passed to the solver (fixed ones are held at
/// their initial values inside the residual), and `values`, `names`, `standard_errors`
/// and `covariance` are expanded back to the full parameter layout (fixed entries get 0
/// ESD / covariance, matching curvefit's own convention).
fn solve_free_parameters(
  params : Array[@curvefit.Parameter],
  residual_fn : (Array[Double]) -> Array[Double],
  weights : Array[Double],
  options : @curvefit.Options,
) -> Result[@curvefit.FitResult, @curvefit.FitError] {
  let n = params.length()
  if n <= CURVEFIT_MAX_PARAMS {
    return @curvefit.solve(params, residual_fn, weights~, options~)
  }
  let sub_idx : Array[Int32] = []
  for i = 0; i < n; i = i + 1 {
    if !params[i].fixed {
      sub_idx.push(i)
    }
  }
  if sub_idx.is_empty() {
    // All parameters fixed: keep one (fixed) entry so curvefit reports `AllFixed`.
    sub_idx.push(0)
  }
  let base = Array::makei(n, fn(i) { params[i].initial })
  let expand = fn(sub : Array[Double]) -> Array[Double] {
    let full = base.copy()
    for j = 0; j < sub_idx.length(); j = j + 1 {
      full[sub_idx[j]] = sub[j]
    }
    full
  }
  let sub_params = Array::makei(sub_idx.length(), fn(j) { params[sub_idx[j]] })
  let sub_residual = fn(sub : Array[Double]) -> Array[Double] {
    residual_fn(expand(sub))
  }
  match @curvefit.solve(sub_params, sub_residual, weights~, options~) {
    Err(e) => Err(e)
    Ok(fit) => {
      let standard_errors = match fit.standard_errors {
        Some(se) => {
          let full = Array::make(n, 0.0)
          for j = 0; j < sub_idx.length(); j = j + 1 {
            full[sub_idx[j]] = se[j]
          }
          Some(full)
        }
        None => None
      }
      let covariance = match fit.covariance {
        Some(cov) => {
          let full = Array::makei(n, fn(_) { Array::make(n, 0.0) })
          for j = 0; j < sub_idx.length(); j = j + 1 {
            for k = 0; k < sub_idx.length(); k = k + 1 {
              full[sub_idx[j]][sub_idx[k]] = cov[j][k]
            }
          }
          Some(full)
        }
        None => None
      }
      Ok({
        ..fit,
        names: Array::makei(n, fn(i) { params[i].name }),
        values: expand(fit.values),
        standard_errors,
        covariance,
      })
    }
  }
}
