///|
/// Multi-peak XPS spectral deconvolution with spin-orbit doublet constraints,
/// background subtraction (Linear / Shirley / Tougaard), and uncertainty estimation
/// via `yyyt0807/curvefit`.

///|
/// Theoretical spin-orbit doublet area ratios (`I_{j-1/2} / I_{j+1/2}`).
pub const DOUBLET_RATIO_P : Double = 0.5 // p1/2 : p3/2 = 1 : 2

///|
pub const DOUBLET_RATIO_D : Double = 0.6666666666666666 // d3/2 : d5/2 = 2 : 3

///|
pub const DOUBLET_RATIO_F : Double = 0.75 // f5/2 : f7/2 = 3 : 4

///|
/// Specification for a single fit parameter (initial value, optional bounds, fixed flag).
#derive(Eq, Debug)
pub struct ParamBound {
  initial : Double
  lower : Double?
  upper : Double?
  fixed : Bool
}

///|
pub fn ParamBound::free(initial : Double) -> ParamBound {
  { initial, lower: None, upper: None, fixed: false, }
}

///|
pub fn ParamBound::fixed(value : Double) -> ParamBound {
  { initial: value, lower: None, upper: None, fixed: true, }
}

///|
pub fn ParamBound::bounded(
  initial : Double,
  lower : Double,
  upper : Double,
  fixed~ : Bool = false,
) -> ParamBound {
  { initial, lower: Some(lower), upper: Some(upper), fixed, }
}

///|
/// Physical constraint linking a spin-orbit doublet partner peak to its parent peak.
#derive(Eq, Debug)
pub struct DoubletLink {
  parent_index : Int32
  /// Binding energy separation `BE_partner - BE_parent` (eV, typically > 0).
  delta_be : Double
  /// Area ratio `Area_partner / Area_parent` (e.g. 0.5 for p, 2/3 for d, 3/4 for f).
  area_ratio : Double
  /// FWHM ratio `FWHM_partner / FWHM_parent` (1.0 normally, >1.0 for Coster-Kronig broadening).
  fwhm_ratio : Double
  share_mixing : Bool
  share_asymmetry : Bool
}

///|
/// Peak component definition for XPS fitting or simulation.
#derive(Eq, Debug)
pub struct PeakSpec {
  name : String
  shape : Lineshape
  center : ParamBound
  area : ParamBound
  fwhm : ParamBound
  mixing : ParamBound
  asymmetry : ParamBound
  link : DoubletLink?
}

///|
/// Creates a free/bounded singlet peak specification.
pub fn PeakSpec::singlet(
  name : String,
  center : Double,
  area : Double,
  fwhm : Double,
  shape~ : Lineshape = GL,
  mixing~ : Double = 0.3,
  asymmetry~ : Double = 0.0,
  center_window~ : Double = 2.0,
  fwhm_min~ : Double = 0.2,
  fwhm_max~ : Double = 6.0,
  refine_mixing~ : Bool = false,
  refine_asymmetry~ : Bool = false,
) -> PeakSpec {
  {
    name,
    shape,
    center: ParamBound::bounded(
      center,
      center - center_window,
      center + center_window,
    ),
    area: { initial: area, lower: Some(0.0), upper: None, fixed: false, },
    fwhm: ParamBound::bounded(fwhm, fwhm_min, fwhm_max),
    mixing: ParamBound::bounded(mixing, 0.0, 1.0, fixed=!refine_mixing),
    asymmetry: ParamBound::bounded(
      asymmetry,
      0.0,
      0.45,
      fixed=!refine_asymmetry,
    ),
    link: None,
  }
}

///|
/// Appends a physically constrained spin-orbit doublet pair (`parent` at lower BE + `partner` at `parent + delta_be`)
/// to `peaks`, linking the partner's position, area ratio, FWHM ratio, mixing, and asymmetry to the parent.
pub fn add_spin_orbit_doublet(
  peaks : Array[PeakSpec],
  name_parent : String,
  name_partner : String,
  center_parent : Double,
  area_parent : Double,
  fwhm_parent : Double,
  delta_be : Double,
  area_ratio : Double,
  shape~ : Lineshape = GL,
  mixing~ : Double = 0.3,
  asymmetry~ : Double = 0.0,
  fwhm_ratio~ : Double = 1.0,
  center_window~ : Double = 2.0,
  fwhm_min~ : Double = 0.2,
  fwhm_max~ : Double = 6.0,
  refine_mixing~ : Bool = false,
  refine_asymmetry~ : Bool = false,
) -> Unit {
  let parent_idx = peaks.length()
  let parent = PeakSpec::singlet(
    name_parent,
    center_parent,
    area_parent,
    fwhm_parent,
    shape~,
    mixing~,
    asymmetry~,
    center_window~,
    fwhm_min~,
    fwhm_max~,
    refine_mixing~,
    refine_asymmetry~,
  )
  let partner : PeakSpec = {
    name: name_partner,
    shape,
    center: ParamBound::fixed(center_parent + delta_be),
    area: ParamBound::fixed(area_parent * area_ratio),
    fwhm: ParamBound::fixed(fwhm_parent * fwhm_ratio),
    mixing: ParamBound::fixed(mixing),
    asymmetry: ParamBound::fixed(asymmetry),
    link: Some({
      parent_index: parent_idx,
      delta_be,
      area_ratio,
      fwhm_ratio,
      share_mixing: true,
      share_asymmetry: true,
    }),
  }
  peaks.push(parent)
  peaks.push(partner)
}

///|
/// Fitted parameters for a single resolved XPS peak component.
#derive(Debug)
pub struct FittedPeak {
  name : String
  shape : Lineshape
  center_be : Double
  area : Double
  fwhm : Double
  mixing : Double
  asymmetry : Double
  /// Numerically integrated peak area over the spectrum's energy window (equals `area` for full-window normalized peaks).
  integrated_area : Double
  curve : Array[Double]
}

///|
/// Options for XPS multi-peak fitting.
#derive(Debug)
pub struct XpsFitOptions {
  background : BackgroundKind
  tougaard_params : TougaardParams
  endpoint_avg : Int32
  smart_shirley : Bool
  max_iterations : Int32
  max_evaluations : Int32
  gradient_tolerance : Double
  step_tolerance : Double
  cost_tolerance : Double
  difference_step : Double
  /// Optional precision weights `w_i = 1 / sigma_i^2`. Defaults to `1 / max(y_i, 1.0)`.
  weights : Array[Double]?
}

///|
pub fn XpsFitOptions::default(
  background~ : BackgroundKind = Shirley,
  tougaard_params~ : TougaardParams = TougaardParams::universal(),
  endpoint_avg~ : Int32 = 1,
  smart_shirley~ : Bool = false,
  max_iterations~ : Int32 = 120,
  max_evaluations~ : Int32 = 4000,
  gradient_tolerance~ : Double = 1.0e-7,
  step_tolerance~ : Double = 1.0e-7,
  cost_tolerance~ : Double = 1.0e-8,
  difference_step~ : Double = 1.0e-5,
  weights~ : Array[Double]? = None,
) -> XpsFitOptions {
  {
    background,
    tougaard_params,
    endpoint_avg,
    smart_shirley,
    max_iterations,
    max_evaluations,
    gradient_tolerance,
    step_tolerance,
    cost_tolerance,
    difference_step,
    weights,
  }
}

///|
/// Result of multi-peak XPS fitting.
#derive(Debug)
pub struct XpsFitResult {
  peaks : Array[FittedPeak]
  background : BackgroundResult
  /// Total reconstructed spectrum (`background.baseline + sum(peak.curve)`).
  y_calc : Array[Double]
  /// Background-subtracted envelope (`sum(peak.curve)`).
  y_envelope : Array[Double]
  /// Fit residuals (`y_obs - y_calc`).
  residuals : Array[Double]
  rmse : Double
  r_squared : Double
  reduced_chi_sq : Double
  parameter_names : Array[String]
  parameter_values : Array[Double]
  parameter_esds : Array[Double]?
  iterations : Int32
  converged : Bool
}

///|
fn to_curvefit_param(
  name : String,
  b : ParamBound,
  default_scale : Double,
) -> @curvefit.Parameter {
  let sc = if b.initial.abs() > 1.0e-6 {
    b.initial.abs()
  } else {
    default_scale
  }
  match (b.lower, b.upper) {
    (Some(lo), Some(hi)) =>
      @curvefit.parameter(
        name,
        b.initial,
        lower=lo,
        upper=hi,
        fixed=b.fixed,
        scale=sc,
      )
    (Some(lo), None) =>
      @curvefit.parameter(name, b.initial, lower=lo, fixed=b.fixed, scale=sc)
    (None, Some(hi)) =>
      @curvefit.parameter(name, b.initial, upper=hi, fixed=b.fixed, scale=sc)
    (None, None) =>
      @curvefit.parameter(name, b.initial, fixed=b.fixed, scale=sc)
  }
}

///|
fn trapz_area(x : Array[Double], y : Array[Double]) -> Double {
  let mut acc = 0.0
  for i = 1; i < x.length(); i = i + 1 {
    acc += 0.5 * (y[i - 1] + y[i]) * (x[i] - x[i - 1])
  }
  acc
}

///|
/// Evaluates a synthetic XPS spectrum from peak specifications plus an optional baseline.
pub fn simulate_xps(
  binding_energy : Array[Double],
  peaks : Array[PeakSpec],
  baseline~ : Array[Double]? = None,
  source~ : XpsSource = AlKa,
) -> XpsSpectrum raise XpsError {
  let n = binding_energy.length()
  if n < 2 {
    raise InvalidSpectrum("binding_energy grid must have at least 2 points")
  }
  let y = match baseline {
    Some(b) => {
      if b.length() != n {
        raise InvalidSpectrum(
          "baseline length must match binding_energy length",
        )
      }
      b.copy()
    }
    None => Array::make(n, 0.0)
  }
  // Resolve linked peak parameters
  let n_p = peaks.length()
  let centers = Array::make(n_p, 0.0)
  let areas = Array::make(n_p, 0.0)
  let fwhms = Array::make(n_p, 0.0)
  let mixings = Array::make(n_p, 0.0)
  let asyms = Array::make(n_p, 0.0)
  for k = 0; k < n_p; k = k + 1 {
    let pk = peaks[k]
    match pk.link {
      Some(lk) => {
        if lk.parent_index < 0 || lk.parent_index >= k {
          raise InvalidPeak(
            "doublet parent_index \{lk.parent_index} must precede partner peak \{k}",
          )
        }
        centers[k] = centers[lk.parent_index] + lk.delta_be
        areas[k] = areas[lk.parent_index] * lk.area_ratio
        fwhms[k] = fwhms[lk.parent_index] * lk.fwhm_ratio
        mixings[k] = if lk.share_mixing {
          mixings[lk.parent_index]
        } else {
          pk.mixing.initial
        }
        asyms[k] = if lk.share_asymmetry {
          asyms[lk.parent_index]
        } else {
          pk.asymmetry.initial
        }
      }
      None => {
        centers[k] = pk.center.initial
        areas[k] = pk.area.initial
        fwhms[k] = pk.fwhm.initial
        mixings[k] = pk.mixing.initial
        asyms[k] = pk.asymmetry.initial
      }
    }
    for i = 0; i < n; i = i + 1 {
      y[i] += eval_lineshape(
        pk.shape,
        binding_energy[i],
        centers[k],
        areas[k],
        fwhms[k],
        mixings[k],
        asyms[k],
      )
    }
  }
  XpsSpectrum::new(binding_energy, y, source~)
}

///|
/// Performs background subtraction and constrained multi-peak XPS deconvolution.
pub fn fit_xps(
  spectrum : XpsSpectrum,
  peaks : Array[PeakSpec],
  options~ : XpsFitOptions = XpsFitOptions::default(),
) -> XpsFitResult raise XpsError {
  if peaks.is_empty() {
    raise InvalidPeak("at least one peak component is required for XPS fitting")
  }
  let be = spectrum.binding_energy
  let y_obs = spectrum.intensity
  let n = be.length()
  // Step 1: background calculation
  let bg = match options.background {
    None =>
      {
        kind: None,
        baseline: Array::make(n, 0.0),
        corrected: y_obs.copy(),
        iterations: 0,
        converged: true,
      }
    Linear => linear_background(spectrum, endpoint_avg=options.endpoint_avg)
    Shirley =>
      shirley_background(
        spectrum,
        endpoint_avg=options.endpoint_avg,
        smart=options.smart_shirley,
      )
    Tougaard =>
      tougaard_background(
        spectrum,
        params=options.tougaard_params,
        endpoint_avg=options.endpoint_avg,
      )
  }
  let y_target = bg.corrected
  let weights = match options.weights {
    Some(w) => {
      if w.length() != n {
        raise InvalidSpectrum("weights length must match spectrum length")
      }
      w.copy()
    }
    None =>
      Array::makei(n, fn(i) {
        let v = y_obs[i]
        1.0 / (if v > 1.0 { v } else { 1.0 })
      })
  }

  // Step 2: build parameter array for unlinked peaks (linked peaks inherit from parent)
  let n_p = peaks.length()
  let params : Array[@curvefit.Parameter] = []
  let peak_offsets : Array[Int32] = Array::make(n_p, -1)
  for k = 0; k < n_p; k = k + 1 {
    let pk = peaks[k]
    match pk.link {
      Some(lk) =>
        if lk.parent_index < 0 || lk.parent_index >= k {
          raise InvalidPeak(
            "doublet parent_index \{lk.parent_index} must refer to an earlier peak",
          )
        }
      None => {
        peak_offsets[k] = params.length()
        params.push(to_curvefit_param("\{pk.name}_center", pk.center, 1.0))
        params.push(to_curvefit_param("\{pk.name}_area", pk.area, 100.0))
        params.push(to_curvefit_param("\{pk.name}_fwhm", pk.fwhm, 1.0))
        params.push(to_curvefit_param("\{pk.name}_mixing", pk.mixing, 0.3))
        params.push(to_curvefit_param("\{pk.name}_asym", pk.asymmetry, 0.1))
      }
    }
  }

  let unpack_peaks = fn(
    p : Array[Double],
  ) -> (
    Array[Double],
    Array[Double],
    Array[Double],
    Array[Double],
    Array[Double],
  ) {
    let centers = Array::make(n_p, 0.0)
    let areas = Array::make(n_p, 0.0)
    let fwhms = Array::make(n_p, 0.0)
    let mixings = Array::make(n_p, 0.0)
    let asyms = Array::make(n_p, 0.0)
    for k = 0; k < n_p; k = k + 1 {
      let pk = peaks[k]
      match pk.link {
        Some(lk) => {
          let pid = lk.parent_index
          centers[k] = centers[pid] + lk.delta_be
          areas[k] = areas[pid] * lk.area_ratio
          fwhms[k] = fwhms[pid] * lk.fwhm_ratio
          mixings[k] = if lk.share_mixing {
            mixings[pid]
          } else {
            pk.mixing.initial
          }
          asyms[k] = if lk.share_asymmetry {
            asyms[pid]
          } else {
            pk.asymmetry.initial
          }
        }
        None => {
          let off = peak_offsets[k]
          centers[k] = p[off]
          areas[k] = p[off + 1]
          fwhms[k] = p[off + 2]
          mixings[k] = p[off + 3]
          asyms[k] = p[off + 4]
        }
      }
    }
    (centers, areas, fwhms, mixings, asyms)
  }

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let (centers, areas, fwhms, mixings, asyms) = unpack_peaks(p)
    let res = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let e = be[i]
      let mut model = 0.0
      for k = 0; k < n_p; k = k + 1 {
        model += eval_lineshape(
          peaks[k].shape,
          e,
          centers[k],
          areas[k],
          fwhms[k],
          mixings[k],
          asyms[k],
        )
      }
      res[i] = model - y_target[i]
    }
    res
  }

  let base_opts = @curvefit.default_options()
  let cf_opts : @curvefit.Options = {
    ..base_opts,
    max_iterations: options.max_iterations,
    max_evaluations: options.max_evaluations,
    gradient_tolerance: options.gradient_tolerance,
    step_tolerance: options.step_tolerance,
    cost_tolerance: options.cost_tolerance,
    difference_step: options.difference_step,
  }
  let fit = match
    @curvefit.solve(params, residual_fn, weights~, options=cf_opts) {
    Ok(r) => r
    Err(e) => {
      let msg = match e {
        @curvefit.InvalidParameter(m) => "invalid parameter: \{m}"
        @curvefit.InvalidOptions(m) => "invalid options: \{m}"
        @curvefit.InvalidData(m) => "invalid data: \{m}"
        @curvefit.InvalidResidual(m) => "invalid residual: \{m}"
        @curvefit.InvalidJacobian(m) => "invalid jacobian: \{m}"
      }
      raise FitFailed("curvefit error: \{msg}")
    }
  }

  // Reconstruct fitted curves and statistics
  let (centers, areas, fwhms, mixings, asyms) = unpack_peaks(fit.values)
  let fitted_peaks : Array[FittedPeak] = []
  let y_env = Array::make(n, 0.0)
  for k = 0; k < n_p; k = k + 1 {
    let curve = Array::makei(n, fn(i) {
      eval_lineshape(
        peaks[k].shape,
        be[i],
        centers[k],
        areas[k],
        fwhms[k],
        mixings[k],
        asyms[k],
      )
    })
    for i = 0; i < n; i = i + 1 {
      y_env[i] += curve[i]
    }
    fitted_peaks.push({
      name: peaks[k].name,
      shape: peaks[k].shape,
      center_be: centers[k],
      area: areas[k],
      fwhm: fwhms[k],
      mixing: mixings[k],
      asymmetry: asyms[k],
      integrated_area: trapz_area(be, curve),
      curve,
    })
  }
  let y_calc = Array::makei(n, fn(i) { bg.baseline[i] + y_env[i] })
  let residuals = Array::makei(n, fn(i) { y_obs[i] - y_calc[i] })
  let mut sse = 0.0
  let mut sum_y = 0.0
  let mut w_sse = 0.0
  for i = 0; i < n; i = i + 1 {
    let r = residuals[i]
    sse += r * r
    w_sse += weights[i] * r * r
    sum_y += y_obs[i]
  }
  let mean_y = sum_y / n.to_double()
  let mut sst = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = y_obs[i] - mean_y
    sst += d * d
  }
  let rmse = (sse / n.to_double()).sqrt()
  let r_squared = if sst > 1.0e-18 { 1.0 - sse / sst } else { 1.0 }
  let mut free_p = 0
  for par in params {
    if !par.fixed {
      free_p += 1
    }
  }
  let dof = if n > free_p { n - free_p } else { 1 }
  let reduced_chi_sq = w_sse / dof.to_double()
  {
    peaks: fitted_peaks,
    background: bg,
    y_calc,
    y_envelope: y_env,
    residuals,
    rmse,
    r_squared,
    reduced_chi_sq,
    parameter_names: fit.names,
    parameter_values: fit.values,
    parameter_esds: fit.standard_errors,
    iterations: fit.iterations,
    converged: fit.termination.converged(),
  }
}
