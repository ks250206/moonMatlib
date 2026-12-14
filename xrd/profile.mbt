///|
/// Powder XRD peak profile functions (Gaussian, Lorentzian, pseudo-Voigt,
/// Thompson-Cox-Hastings TCH-pV, Rietveld asymmetry), Chebyshev & SNIP backgrounds,
/// and continuous powder pattern synthesis.

///|
const LN2 : Double = 0.6931471805599453

///|
const FOUR_LN2 : Double = 2.772588722239781

///|
/// Area-normalized Gaussian profile with full width at half maximum `fwhm`.
pub fn gaussian_profile(dx : Double, fwhm : Double) -> Double {
  let c0 = 2.0 * (LN2 / @math.PI).sqrt() / fwhm
  let u = dx / fwhm
  c0 * @math.exp(-FOUR_LN2 * u * u)
}

///|
/// Area-normalized Lorentzian profile with full width at half maximum `fwhm`.
pub fn lorentzian_profile(dx : Double, fwhm : Double) -> Double {
  let u = 2.0 * dx / fwhm
  2.0 / (@math.PI * fwhm * (1.0 + u * u))
}

///|
/// Area-normalized pseudo-Voigt profile: `eta * L(dx, fwhm) + (1 - eta) * G(dx, fwhm)`.
pub fn pseudo_voigt_profile(dx : Double, fwhm : Double, eta : Double) -> Double {
  let e = if eta < 0.0 { 0.0 } else if eta > 1.0 { 1.0 } else { eta }
  e * lorentzian_profile(dx, fwhm) + (1.0 - e) * gaussian_profile(dx, fwhm)
}

///|
/// Thompson-Cox-Hastings (1987) approximation converting Gaussian and Lorentzian FWHMs
/// `(hg, hl)` into combined pseudo-Voigt `(fwhm, eta)`.
pub fn tch_fwhm_eta(hg : Double, hl : Double) -> (Double, Double) {
  let g = if hg < 0.0 { 0.0 } else { hg }
  let l = if hl < 0.0 { 0.0 } else { hl }
  if g <= 0.0 && l <= 0.0 {
    return (1.0e-6, 0.5)
  }
  let g2 = g * g
  let g3 = g2 * g
  let g4 = g2 * g2
  let g5 = g4 * g
  let l2 = l * l
  let l3 = l2 * l
  let l4 = l2 * l2
  let l5 = l4 * l
  let h5 = g5 +
    2.69269 * g4 * l +
    2.42843 * g3 * l2 +
    4.47163 * g2 * l3 +
    0.07842 * g * l4 +
    l5
  let h = @math.pow(h5, 0.2)
  let r = l / h
  let mut eta = 1.36603 * r - 0.47719 * r * r + 0.11116 * r * r * r
  if eta < 0.0 {
    eta = 0.0
  } else if eta > 1.0 {
    eta = 1.0
  }
  (h, eta)
}

///|
/// Peak profile parameterization for powder XRD and Rietveld refinement.
/// - `PseudoVoigt`: Caglioti `H^2 = U tan^2(theta) + V tan(theta) + W` with `eta = eta0 + eta1 * 2theta`.
/// - `ThompsonCoxHastings`: `H_G^2 = U tan^2(theta) + V tan(theta) + W`, `H_L = X tan(theta) + Y / cos(theta)`.
#derive(Eq, Debug)
pub(all) enum ProfileModel {
  PseudoVoigt
  ThompsonCoxHastings
}

///|
#derive(Debug)
pub struct ProfileParams {
  model : ProfileModel
  /// Caglioti U (deg^2)
  u : Double
  /// Caglioti V (deg^2)
  v : Double
  /// Caglioti W (deg^2)
  w : Double
  /// Pseudo-Voigt mixing intercept eta0 (or TCH Lorentzian strain X)
  eta0 : Double
  /// Pseudo-Voigt mixing slope eta1 (deg^-1) (or TCH Lorentzian size Y)
  eta1 : Double
  /// Optional Rietveld low-angle asymmetry coefficient (0 = symmetric)
  asymmetry : Double
  /// Profile evaluation half-window in units of FWHM (e.g. 12.0)
  cutoff_fwhm : Double
}

///|
pub fn ProfileParams::pseudo_voigt(
  u~ : Double = 0.02,
  v~ : Double = -0.01,
  w~ : Double = 0.01,
  eta0~ : Double = 0.5,
  eta1~ : Double = 0.0,
  asymmetry~ : Double = 0.0,
  cutoff_fwhm~ : Double = 12.0,
) -> ProfileParams {
  { model: PseudoVoigt, u, v, w, eta0, eta1, asymmetry, cutoff_fwhm, }
}

///|
pub fn ProfileParams::tch(
  u~ : Double = 0.02,
  v~ : Double = -0.01,
  w~ : Double = 0.01,
  x~ : Double = 0.05,
  y~ : Double = 0.02,
  asymmetry~ : Double = 0.0,
  cutoff_fwhm~ : Double = 12.0,
) -> ProfileParams {
  {
    model: ThompsonCoxHastings,
    u,
    v,
    w,
    eta0: x,
    eta1: y,
    asymmetry,
    cutoff_fwhm,
  }
}

///|
/// Computes `(fwhm, eta)` at diffraction angle `two_theta_deg`.
pub fn ProfileParams::fwhm_and_eta(
  self : ProfileParams,
  two_theta_deg : Double,
) -> (Double, Double) {
  let theta = 0.5 * two_theta_deg * DEG_TO_RAD
  let t = @math.tan(theta)
  let h2 = self.u * t * t + self.v * t + self.w
  let h_base = if h2 > 1.0e-8 { h2.sqrt() } else { 1.0e-4 }
  match self.model {
    PseudoVoigt => {
      let mut eta = self.eta0 + self.eta1 * two_theta_deg
      if eta < 0.0 {
        eta = 0.0
      } else if eta > 1.0 {
        eta = 1.0
      }
      (h_base, eta)
    }
    ThompsonCoxHastings => {
      let c = @math.cos(theta)
      let hl = self.eta0 * t +
        (if c.abs() > 1.0e-6 { self.eta1 / c } else { 0.0 })
      tch_fwhm_eta(h_base, hl)
    }
  }
}

///|
fn safe_tanh(x : Double) -> Double {
  if x > 20.0 {
    1.0
  } else if x < -20.0 {
    -1.0
  } else if x.abs() < 1.0e-5 {
    x - x * x * x / 3.0
  } else {
    let e2 = @math.exp(2.0 * x)
    (e2 - 1.0) / (e2 + 1.0)
  }
}

///|
/// Evaluates the normalized peak profile value at `two_theta_deg` for a peak centered at `peak_2theta`.
/// When `asymmetry != 0`, applies a smooth, bounded, area-preserving Rietveld (1969) asymmetry factor
/// using `tan(theta_k) = tan(peak_2theta / 2)`:
/// `Phi_asym(dx) = Phi_0(dx) * (1 + tanh(-P * dx * |dx| / tan(theta_k)))`.
pub fn ProfileParams::eval_at(
  self : ProfileParams,
  two_theta_deg : Double,
  peak_2theta : Double,
) -> Double {
  let (fwhm, eta) = self.fwhm_and_eta(peak_2theta)
  let dx = two_theta_deg - peak_2theta
  let base = pseudo_voigt_profile(dx, fwhm, eta)
  if self.asymmetry.abs() < 1.0e-12 {
    base
  } else {
    let theta_rad = 0.5 * peak_2theta * DEG_TO_RAD
    if theta_rad <= 0.0 || theta_rad >= 0.5 * @math.PI - 1.0e-6 {
      base
    } else {
      let t = @math.tan(theta_rad).max(1.0e-3)
      let u = -self.asymmetry * dx * dx.abs() / t
      base * (1.0 + safe_tanh(u))
    }
  }
}

///|
/// Chebyshev polynomial background `B(x) = sum_k c_k T_k(u)` on normalized domain `u ∈ [-1, 1]`.
#derive(Debug)
pub struct BackgroundParams {
  coeffs : Array[Double]
}

///|
pub fn BackgroundParams::chebyshev(coeffs : Array[Double]) -> BackgroundParams {
  { coeffs: coeffs.copy(), }
}

///|
pub fn BackgroundParams::constant(level : Double) -> BackgroundParams {
  { coeffs: [level], }
}

///|
/// Evaluates the Chebyshev background at `two_theta` over `[two_theta_min, two_theta_max]`.
pub fn BackgroundParams::eval(
  self : BackgroundParams,
  two_theta : Double,
  two_theta_min : Double,
  two_theta_max : Double,
) -> Double {
  if self.coeffs.is_empty() {
    return 0.0
  }
  let span = two_theta_max - two_theta_min
  let u = if span.abs() > 1.0e-12 {
    2.0 * (two_theta - two_theta_min) / span - 1.0
  } else {
    0.0
  }
  let mut sum = self.coeffs[0]
  if self.coeffs.length() == 1 {
    return sum
  }
  let mut t_prev = 1.0
  let mut t_curr = u
  sum += self.coeffs[1] * t_curr
  for k = 2; k < self.coeffs.length(); k = k + 1 {
    let t_next = 2.0 * u * t_curr - t_prev
    sum += self.coeffs[k] * t_next
    t_prev = t_curr
    t_curr = t_next
  }
  sum
}

///|
/// Estimates an XRD background curve from observed intensities using the SNIP algorithm
/// from `ks250206/moonScienceCore/signal::baseline_snip`.
pub fn estimate_background_snip(
  two_theta : Array[Double],
  intensity : Array[Double],
  half_window~ : Int32 = 24,
  decreasing~ : Bool = true,
  count_transform~ : Bool = true,
) -> Array[Double] raise XrdError {
  if two_theta.length() != intensity.length() || intensity.length() < 3 {
    raise InvalidRange("two_theta and intensity must have equal length >= 3")
  }
  if half_window < 1 || 2 * half_window >= intensity.length() {
    raise InvalidProfile("SNIP half_window out of range")
  }
  if count_transform {
    for v in intensity {
      if v < 0.0 {
        raise InvalidProfile("SNIP count_transform requires nonnegative intensities")
      }
    }
  }
  let res = @signal.baseline_snip(
    intensity,
    max_half_window=half_window,
    lls=count_transform,
    decreasing~,
  ) catch {
    _ => raise InvalidProfile("SNIP background estimation failed")
  }
  res.baseline
}

///|
/// Uniformly spaced `2*theta` grid from `start` to `stop` (inclusive) with step `step` (degrees).
pub fn two_theta_grid(
  start : Double,
  stop : Double,
  step : Double,
) -> Array[Double] raise XrdError {
  if step <= 0.0 || stop <= start {
    raise InvalidRange(
      "invalid 2theta grid: start=\{start}, stop=\{stop}, step=\{step}",
    )
  }
  let n = ((stop - start) / step + 1.0e-9).floor().to_int() + 1
  let grid : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    grid[i] = start + i.to_double() * step
  }
  grid
}

///|
/// Simulated continuous powder XRD pattern.
#derive(Debug)
pub struct PowderPattern {
  two_theta : Array[Double]
  intensity : Array[Double]
  background : Array[Double]
  reflections : Array[Reflection]
}

///|
/// Synthesizes a continuous powder XRD pattern over `two_theta` for `structure`,
/// supporting monochromatic or Ka1/Ka2 doublet radiation, scale factor, zero-point shift,
/// profile broadening, and Chebyshev background.
pub fn simulate_pattern(
  structure : @crystal.CrystalStructure,
  two_theta : Array[Double],
  config : DiffractionConfig,
  profile : ProfileParams,
  background~ : BackgroundParams = BackgroundParams::constant(0.0),
  scale~ : Double = 1.0,
  zero_shift~ : Double = 0.0,
) -> PowderPattern raise XrdError {
  if two_theta.is_empty() {
    raise InvalidRange("two_theta grid must not be empty")
  }
  let mut tt_max = two_theta[0]
  for x in two_theta {
    if x > tt_max {
      tt_max = x
    }
  }
  // Pad reflection generation range slightly so tails near boundaries are included
  let gen_max = if tt_max + 5.0 < 179.0 { tt_max + 5.0 } else { 179.0 }
  let rad_components = config.radiation.components()
  // Use shortest wavelength to bound d_min once
  let mut min_lambda = rad_components[0].0
  for comp in rad_components {
    if comp.0 < min_lambda {
      min_lambda = comp.0
    }
  }
  let sin_max = @math.sin(0.5 * gen_max * DEG_TO_RAD)
  let d_min = min_lambda / (2.0 * sin_max)
  let indices = generate_reflection_indices(
    structure.lattice,
    structure.space_group,
    d_min,
  )
  synthesize_from_indices(
    structure, indices, two_theta, rad_components, config, profile, background, scale,
    zero_shift,
  )
}

///|
fn synthesize_from_indices(
  structure : @crystal.CrystalStructure,
  indices : Array[ReflectionIndex],
  two_theta : Array[Double],
  rad_components : Array[(Double, Double)],
  config : DiffractionConfig,
  profile : ProfileParams,
  background : BackgroundParams,
  scale : Double,
  zero_shift : Double,
) -> PowderPattern raise XrdError {
  let n = two_theta.length()
  let mut is_asc = true
  for i = 1; i < n; i = i + 1 {
    if two_theta[i] < two_theta[i - 1] {
      is_asc = false
      break
    }
  }
  let (sorted_tt, order) : (Array[Double], Array[Int32]) = if is_asc {
    (two_theta, [])
  } else {
    let ord = Array::makei(n, fn(i) { i })
    ord.sort_by(fn(a, b) {
      if two_theta[a] < two_theta[b] {
        -1
      } else if two_theta[a] > two_theta[b] {
        1
      } else {
        0
      }
    })
    let stt = Array::makei(n, fn(i) { two_theta[ord[i]] })
    (stt, ord)
  }
  let tt_min = sorted_tt[0]
  let tt_max = sorted_tt[n - 1]
  let gen_min = if tt_min - 5.0 > 0.5 { tt_min - 5.0 } else { 0.5 }
  let gen_max = if tt_max + 5.0 < 179.0 { tt_max + 5.0 } else { 179.0 }
  let bg : Array[Double] = Array::make(n, 0.0)
  let y : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let b = background.eval(two_theta[i], tt_min, tt_max)
    bg[i] = b
    y[i] = b
  }
  let mut primary_refs : Array[Reflection] = []
  for c_idx = 0; c_idx < rad_components.length(); c_idx = c_idx + 1 {
    let (lambda, weight) = rad_components[c_idx]
    let refs = evaluate_reflections(
      structure,
      indices,
      lambda,
      gen_min,
      gen_max,
      monochromator_2theta=config.monochromator_2theta,
      preferred_orientation=config.preferred_orientation,
      anomalous=config.anomalous,
      min_f_sq=config.min_f_sq,
    )
    if c_idx == 0 {
      primary_refs = refs
    }
    let eff_scale = scale * weight
    for r in refs {
      let center = r.two_theta + zero_shift
      let (fwhm, _) = profile.fwhm_and_eta(center)
      let half_win = profile.cutoff_fwhm * fwhm
      let lo_tt = center - half_win
      let hi_tt = center + half_win
      // Binary search for starting index in ascending sorted_tt array
      let mut lo = 0
      let mut hi = n
      while lo < hi {
        let mid = (lo + hi) / 2
        if sorted_tt[mid] < lo_tt {
          lo = mid + 1
        } else {
          hi = mid
        }
      }
      let amp = eff_scale * r.intensity
      if is_asc {
        for i = lo; i < n; i = i + 1 {
          let x = sorted_tt[i]
          if x > hi_tt {
            break
          }
          y[i] += amp * profile.eval_at(x, center)
        }
      } else {
        for i = lo; i < n; i = i + 1 {
          let x = sorted_tt[i]
          if x > hi_tt {
            break
          }
          y[order[i]] += amp * profile.eval_at(x, center)
        }
      }
    }
  }
  {
    two_theta: two_theta.copy(),
    intensity: y,
    background: bg,
    reflections: primary_refs,
  }
}
