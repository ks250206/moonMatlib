///|
/// Pure MoonBit Optical Spectroscopy, Dispersion, Kramers-Kronig & Multilayer
/// Thin-Film Optics (Transfer-Matrix Method / Ellipsometry) package:
/// - Exact SI 2019 photon energy <-> wavelength conversions, UV-Vis absorbance,
///   Beer-Lambert absorption coefficient, and Kubelka-Munk diffuse reflectance
/// - Tauc bandgap analysis (direct/indirect, allowed/forbidden) with automatic
///   linear absorption-edge window detection and full delta-method ESD
/// - Urbach exponential band-tail energy analysis with delta-method ESD
/// - Complex optical constants (n, k) <-> (eps1, eps2), Cauchy, Sellmeier,
///   Drude, Lorentz oscillator, Jellison-Modine Tauc-Lorentz, and exact
///   piecewise-linear Cauchy principal-value Kramers-Kronig transforms
/// - Exact complex multilayer Transfer-Matrix / Scattering-Matrix optics
///   (s/p/unpolarized R, T, A) and spectroscopic ellipsometry (Psi, Delta)

///|
/// Exact SI 2019 `h * c / e` in `eV * nm`.
pub const HC_EV_NM : Double = 1239.8419843320026

///|
const PI : Double = @numeric.PI

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// Errors raised by optical conversions, spectroscopy fitting, dispersion
/// evaluation, Kramers-Kronig transforms, and thin-film TMM simulations.
#derive(Eq, Debug)
pub(all) suberror OpticsError {
  InvalidSpectrum(String)
  InvalidParameter(String)
  FitFailed(String)
}

///|
/// Converts photon wavelength `lambda_nm` (in nm) to photon energy (in eV):
/// `E = HC_EV_NM / lambda_nm`.
pub fn wavelength_nm_to_ev(lambda_nm : Double) -> Double raise OpticsError {
  if !is_finite(lambda_nm) || lambda_nm <= 0.0 {
    raise InvalidParameter("wavelength_nm must be finite and positive")
  }
  // E = hc / lambda_nm and lambda_nm = hc / E share the exact self-inverse formula.
  @units.ev_to_wavelength_nm(lambda_nm) catch {
    err => raise InvalidParameter("wavelength_nm_to_ev failed: \{err}")
  }
}

///|
/// Converts photon energy `energy_ev` (in eV) to photon wavelength (in nm):
/// `lambda_nm = HC_EV_NM / energy_ev`.
pub fn ev_to_wavelength_nm(energy_ev : Double) -> Double raise OpticsError {
  if !is_finite(energy_ev) || energy_ev <= 0.0 {
    raise InvalidParameter("energy_ev must be finite and positive")
  }
  @units.ev_to_wavelength_nm(energy_ev) catch {
    err => raise InvalidParameter("ev_to_wavelength_nm failed: \{err}")
  }
}

///|
/// Converts linear transmittance `t` (fractional, `t > 0`) to decadic
/// absorbance `A = -log10(t)`.
pub fn transmittance_to_absorbance(t : Double) -> Double raise OpticsError {
  if !is_finite(t) || t <= 0.0 {
    raise InvalidParameter("transmittance must be finite and strictly positive")
  }
  let a = -@math.log10(t)
  if a == 0.0 {
    0.0
  } else {
    a
  }
}

///|
/// Converts decadic UV-Vis absorbance `A` and optical path thickness `d` (cm)
/// into the Naperian absorption coefficient `alpha = (ln 10 / d) * A` (in `cm^-1`).
pub fn absorption_coeff_cm1(
  absorbance : Double,
  thickness_cm : Double,
) -> Double raise OpticsError {
  if !is_finite(absorbance) {
    raise InvalidParameter("absorbance must be finite")
  }
  if !is_finite(thickness_cm) || thickness_cm <= 0.0 {
    raise InvalidParameter("thickness_cm must be finite and strictly positive")
  }
  @numeric.LN_10 * absorbance / thickness_cm
}

///|
/// Computes the Kubelka-Munk remission function `F(R) = (1 - R)^2 / (2 R)`
/// for diffuse reflectance spectra (`0 < R <= 1`).
pub fn kubelka_munk(
  reflectance : Array[Double],
) -> Array[Double] raise OpticsError {
  let n = reflectance.length()
  if n == 0 {
    raise InvalidSpectrum("reflectance spectrum must not be empty")
  }
  let out = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let r = reflectance[i]
    if !is_finite(r) || r <= 0.0 || r > 1.0 {
      raise InvalidSpectrum(
        "reflectance must be finite and in (0, 1] at index \{i}",
      )
    }
    let diff = 1.0 - r
    out[i] = diff * diff / (2.0 * r)
  }
  out
}

///|
/// Electronic optical transition type for Tauc bandgap analysis:
/// `(alpha * E)^(1 / gamma) = B * (E - E_g)`.
/// - `DirectAllowed`: `gamma = 0.5` (`1 / gamma = 2`)
/// - `IndirectAllowed`: `gamma = 2.0` (`1 / gamma = 0.5`)
/// - `DirectForbidden`: `gamma = 1.5` (`1 / gamma = 2 / 3`)
/// - `IndirectForbidden`: `gamma = 3.0` (`1 / gamma = 1 / 3`)
#derive(Eq, Debug)
pub(all) enum TaucTransition {
  DirectAllowed
  IndirectAllowed
  DirectForbidden
  IndirectForbidden
}

///|
/// Result of a Tauc optical bandgap regression.
#derive(Debug)
pub(all) struct TaucResult {
  transition : TaucTransition
  energy_ev : Array[Double]
  tauc_y : Array[Double]
  bandgap_ev : Double
  bandgap_esd_ev : Double
  slope : Double
  intercept : Double
  fit_e_min_ev : Double
  fit_e_max_ev : Double
  r_squared : Double
}

///|
/// Result of an Urbach exponential absorption tail fit `ln(alpha) = ln(alpha0) + E / E_u`.
#derive(Debug)
pub(all) struct UrbachResult {
  urbach_energy_mev : Double
  urbach_esd_mev : Double
  alpha0 : Double
  r_squared : Double
}

///|
priv struct OlsFit {
  slope : Double
  intercept : Double
  r_squared : Double
  sxx : Double
  x_mean : Double
  s2 : Double
  n_pts : Int32
}

///|
fn fit_ols_slice(
  xs : Array[Double],
  ys : Array[Double],
  start : Int32,
  end_incl : Int32,
) -> OlsFit? {
  let k = end_incl - start + 1
  if k < 2 {
    return None
  }
  if k == 2 {
    let x0 = xs[start]
    let x1 = xs[end_incl]
    let dx = x1 - x0
    let sxx = 0.5 * dx * dx
    if sxx <= 1.0e-30 {
      return None
    }
    let slope = (ys[end_incl] - ys[start]) / dx
    let intercept = ys[start] - slope * x0
    return Some({
      slope,
      intercept,
      r_squared: 1.0,
      sxx,
      x_mean: 0.5 * (x0 + x1),
      s2: 0.0,
      n_pts: 2,
    })
  }
  let sub_x = Array::makei(k, fn(i) { xs[start + i] })
  let sub_y = Array::makei(k, fn(i) { ys[start + i] })
  let reg = @stats.linregress(sub_x, sub_y) catch { _ => return None }
  let x_mean = @stats.mean(sub_x) catch { _ => return None }
  let mut sxx = 0.0
  for i = 0; i < k; i = i + 1 {
    let dx = sub_x[i] - x_mean
    sxx += dx * dx
  }
  if sxx <= 1.0e-30 {
    return None
  }
  let s2 = reg.std_err * reg.std_err * sxx
  let r_squared = if reg.r_value == 0.0 && reg.slope.abs() <= 1.0e-15 {
    if s2 <= 1.0e-30 {
      1.0
    } else {
      0.0
    }
  } else {
    @numeric.clamp(reg.r_value * reg.r_value, 0.0, 1.0)
  }
  Some({
    slope: reg.slope,
    intercept: reg.intercept,
    r_squared,
    sxx,
    x_mean,
    s2,
    n_pts: k,
  })
}

///|
fn normalize_spectrum_ascending(
  energy_ev : Array[Double],
  values : Array[Double],
  min_points : Int32,
  require_positive_energy : Bool,
) -> (Array[Double], Array[Double], Bool) raise OpticsError {
  let n = energy_ev.length()
  if n < min_points || n != values.length() {
    raise InvalidSpectrum(
      "spectrum requires at least \{min_points} points with matching x and y lengths",
    )
  }
  let descending = energy_ev[0] > energy_ev[n - 1]
  let xs = Array::make(n, 0.0)
  let ys = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let src = if descending { n - 1 - i } else { i }
    let x = energy_ev[src]
    let y = values[src]
    if !is_finite(x) || !is_finite(y) {
      raise InvalidSpectrum("non-finite energy or signal value at index \{src}")
    }
    if require_positive_energy {
      if x <= 0.0 {
        raise InvalidSpectrum(
          "energy_ev must be strictly positive at index \{src}",
        )
      }
    } else if x < 0.0 {
      raise InvalidSpectrum("energy_ev must be non-negative at index \{src}")
    }
    xs[i] = x
    ys[i] = y
    if i > 0 && xs[i] <= xs[i - 1] {
      raise InvalidSpectrum(
        "energy_ev axis must be strictly monotonic (duplicate or unsorted value at index \{i})",
      )
    }
  }
  (xs, ys, descending)
}

///|
fn tauc_transform_point(ae : Double, transition : TaucTransition) -> Double {
  if ae <= 0.0 {
    return 0.0
  }
  match transition {
    DirectAllowed => ae * ae
    IndirectAllowed => ae.sqrt()
    DirectForbidden => @math.pow(ae, 2.0 / 3.0)
    IndirectForbidden => @math.pow(ae, 1.0 / 3.0)
  }
}

///|
fn find_best_tauc_window(
  xs : Array[Double],
  ys : Array[Double],
) -> (Int32, Int32) raise OpticsError {
  let n = xs.length()
  let mut y_max = 0.0
  for i = 0; i < n; i = i + 1 {
    if ys[i] > y_max {
      y_max = ys[i]
    }
  }
  if y_max <= 0.0 {
    raise FitFailed(
      "Tauc transformed spectrum has no positive absorption signal",
    )
  }

  // Locate active absorption region above the flat baseline
  let baseline_thresh = 0.05 * y_max
  let mut active_start = -1
  let mut active_end = -1
  for i = 0; i < n; i = i + 1 {
    if ys[i] >= baseline_thresh {
      if active_start < 0 {
        active_start = i
      }
      active_end = i
    }
  }
  if active_start < 0 || active_end - active_start + 1 < 3 {
    // Relax threshold for very sharp/sparse edges
    active_start = -1
    active_end = -1
    for i = 0; i < n; i = i + 1 {
      if ys[i] > 0.0 {
        if active_start < 0 {
          active_start = i
        }
        active_end = i
      }
    }
  }
  if active_start < 0 || active_end - active_start + 1 < 2 {
    raise FitFailed("insufficient positive Tauc points to locate linear edge")
  }

  let m = active_end - active_start + 1
  if m <= 4 {
    return (active_start, active_end)
  }

  // Build shifted prefix sums on [0, n) for O(1) window OLS evaluation
  let x0 = xs[active_start]
  let px = Array::make(n + 1, 0.0)
  let px2 = Array::make(n + 1, 0.0)
  let py = Array::make(n + 1, 0.0)
  let py2 = Array::make(n + 1, 0.0)
  let pxy = Array::make(n + 1, 0.0)
  for i = 0; i < n; i = i + 1 {
    let u = xs[i] - x0
    let v = ys[i] / y_max
    px[i + 1] = px[i] + u
    px2[i + 1] = px2[i] + u * u
    py[i + 1] = py[i] + v
    py2[i + 1] = py2[i] + v * v
    pxy[i + 1] = pxy[i] + u * v
  }

  // Build candidate indices (subsampled if active region is very dense)
  let stride = if m > 90 { m / 80 } else { 1 }
  let cands : Array[Int32] = []
  let mut idx = active_start
  while idx < active_end {
    cands.push(idx)
    idx += stride
  }
  cands.push(active_end)

  let min_pts = {
    let target = m / 6
    if target < 5 {
      if m < 5 {
        3
      } else {
        5
      }
    } else if target > 12 {
      12
    } else {
      target
    }
  }
  let e_span_total = xs[n - 1] - xs[0]
  let mut best_score = -1.0
  let mut best_l = -1
  let mut best_r = -1

  // Pass 1: prefer substantial windows (dy >= 0.15 * y_max) with high linearity & steep slope
  for pass = 0; pass < 2; pass = pass + 1 {
    let min_dy_frac = if pass == 0 { 0.15 } else { 0.02 }
    let min_k = if pass == 0 { min_pts } else { 3 }
    for ci = 0; ci < cands.length(); ci = ci + 1 {
      let l = cands[ci]
      for cj = ci + 1; cj < cands.length(); cj = cj + 1 {
        let r = cands[cj]
        let k = r - l + 1
        if k < min_k {
          continue
        }
        let dy_frac = (ys[r] - ys[l]) / y_max
        if dy_frac < min_dy_frac {
          continue
        }
        let kf = k.to_double()
        let sx = px[r + 1] - px[l]
        let sx2 = px2[r + 1] - px2[l]
        let sy = py[r + 1] - py[l]
        let sy2 = py2[r + 1] - py2[l]
        let sxy_raw = pxy[r + 1] - pxy[l]
        let sxx = sx2 - sx * sx / kf
        let syy = sy2 - sy * sy / kf
        let sxy = sxy_raw - sx * sy / kf
        if sxx <= 1.0e-24 || syy <= 1.0e-24 || sxy <= 0.0 {
          continue
        }
        let slope_norm = sxy / sxx
        let u_mean = sx / kf
        let v_mean = sy / kf
        let intercept_norm = v_mean - slope_norm * u_mean
        let eg = x0 - intercept_norm / slope_norm
        if eg <= 0.0 || eg >= xs[l] || eg < xs[0] - 0.5 * e_span_total {
          continue
        }
        let r2_raw = sxy * sxy / (sxx * syy)
        let r2 = if r2_raw > 1.0 {
          1.0
        } else if r2_raw < 0.0 {
          0.0
        } else {
          r2_raw
        }
        let one_minus_r2 = 1.0 - r2
        let span_weight = @math.pow(dy_frac, 0.25)
        let score = slope_norm * span_weight / (1.0 + 500.0 * one_minus_r2)
        if score > best_score {
          best_score = score
          best_l = l
          best_r = r
        }
      }
    }
    if best_l >= 0 {
      break
    }
  }

  if best_l < 0 {
    raise FitFailed(
      "unable to locate a valid rising linear absorption edge for Tauc fit",
    )
  }
  (best_l, best_r)
}

///|
/// Performs Tauc optical bandgap analysis by computing `y(E) = (alpha(E) * E)^(1 / gamma)`,
/// fitting `y = m * E + b` over the specified `[e_min_ev, e_max_ev]` window (or automatically
/// locating the steepest high-R^2 linear absorption edge when bounds are omitted), and
/// computing `E_g = -b / m` with its full delta-method estimated standard deviation (`bandgap_esd_ev`).
pub fn fit_tauc_bandgap(
  energy_ev : Array[Double],
  alpha : Array[Double],
  transition~ : TaucTransition = DirectAllowed,
  e_min_ev? : Double,
  e_max_ev? : Double,
) -> TaucResult raise OpticsError {
  let (xs, alphas, _) = normalize_spectrum_ascending(energy_ev, alpha, 3, true)
  let n = xs.length()
  let ys = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    ys[i] = tauc_transform_point(alphas[i] * xs[i], transition)
  }

  let (fit_l, fit_r) = match (e_min_ev, e_max_ev) {
    (None, None) => find_best_tauc_window(xs, ys)
    (lo_opt, hi_opt) => {
      let lo = match lo_opt {
        Some(v) => {
          if !is_finite(v) {
            raise InvalidParameter("e_min_ev must be finite")
          }
          v
        }
        None => xs[0]
      }
      let hi = match hi_opt {
        Some(v) => {
          if !is_finite(v) {
            raise InvalidParameter("e_max_ev must be finite")
          }
          v
        }
        None => xs[n - 1]
      }
      if lo >= hi {
        raise InvalidParameter("e_min_ev must be strictly less than e_max_ev")
      }
      let mut l = -1
      let mut r = -1
      for i = 0; i < n; i = i + 1 {
        if xs[i] >= lo && xs[i] <= hi {
          if l < 0 {
            l = i
          }
          r = i
        }
      }
      if l < 0 || r - l + 1 < 2 {
        raise FitFailed(
          "at least 2 spectrum points are required inside [e_min_ev, e_max_ev]",
        )
      }
      (l, r)
    }
  }

  let ols = match fit_ols_slice(xs, ys, fit_l, fit_r) {
    Some(f) => f
    None => raise FitFailed("degenerate energy grid in Tauc fit window")
  }
  if ols.slope <= 0.0 || !is_finite(ols.slope) || !is_finite(ols.intercept) {
    raise FitFailed(
      "Tauc linear fit must have a positive absorption-edge slope",
    )
  }
  let eg = -ols.intercept / ols.slope
  let dx_eg = ols.x_mean - eg
  let var_eg = ols.s2 *
    (1.0 / ols.n_pts.to_double() + dx_eg * dx_eg / ols.sxx) /
    (ols.slope * ols.slope)
  let esd_eg = if var_eg > 0.0 { var_eg.sqrt() } else { 0.0 }
  {
    transition,
    energy_ev: xs,
    tauc_y: ys,
    bandgap_ev: eg,
    bandgap_esd_ev: esd_eg,
    slope: ols.slope,
    intercept: ols.intercept,
    fit_e_min_ev: xs[fit_l],
    fit_e_max_ev: xs[fit_r],
    r_squared: ols.r_squared,
  }
}

///|
/// Fits the exponential Urbach absorption edge `alpha(E) = alpha0 * exp(E / E_u)`
/// via linear regression of `ln(alpha) = ln(alpha0) + E / E_u` inside
/// `[e_min_ev, e_max_ev]`, returning `E_u` and its delta-method ESD in meV.
pub fn fit_urbach_tail(
  energy_ev : Array[Double],
  alpha : Array[Double],
  e_min_ev : Double,
  e_max_ev : Double,
) -> UrbachResult raise OpticsError {
  if !is_finite(e_min_ev) || !is_finite(e_max_ev) || e_min_ev >= e_max_ev {
    raise InvalidParameter(
      "fit_urbach_tail requires finite e_min_ev < e_max_ev",
    )
  }
  let (xs, alphas, _) = normalize_spectrum_ascending(energy_ev, alpha, 2, true)
  let n = xs.length()
  let fit_x : Array[Double] = []
  let fit_z : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if xs[i] >= e_min_ev && xs[i] <= e_max_ev && alphas[i] > 0.0 {
      fit_x.push(xs[i])
      fit_z.push(@math.ln(alphas[i]))
    }
  }
  if fit_x.length() < 2 {
    raise FitFailed(
      "Urbach fit requires at least 2 points with alpha > 0 in [e_min_ev, e_max_ev]",
    )
  }
  let ols = match fit_ols_slice(fit_x, fit_z, 0, fit_x.length() - 1) {
    Some(f) => f
    None => raise FitFailed("degenerate energy grid in Urbach tail fit window")
  }
  if ols.slope <= 0.0 || !is_finite(ols.slope) {
    raise FitFailed(
      "Urbach tail fit requires a positive slope of ln(alpha) vs energy",
    )
  }
  let eu_ev = 1.0 / ols.slope
  let slope_esd = if ols.s2 > 0.0 { (ols.s2 / ols.sxx).sqrt() } else { 0.0 }
  let eu_esd_ev = slope_esd / (ols.slope * ols.slope)
  {
    urbach_energy_mev: 1000.0 * eu_ev,
    urbach_esd_mev: 1000.0 * eu_esd_ev,
    alpha0: @math.exp(ols.intercept),
    r_squared: ols.r_squared,
  }
}
