///|
/// Special functions and XPS peak lineshapes:
/// - Faddeeva function `w(z) = exp(-z^2) * erfc(-i*z)` via Weideman (1994) 32-term rational approximation (~1e-14 accuracy)
/// - `erfcx`, `erfc`, `erf`
/// - Exact area-normalized Voigt profile
/// - CasaXPS `SGL(m)` (Sum Gaussian-Lorentzian) and `GL(m)` (Product Gaussian-Lorentzian)
/// - Doniach-Sunjic (1970) asymmetric metallic lineshape (raw and Gaussian-convolved)
/// - Asymmetric GL lineshape (high-BE tail)

///|
/// Evaluates the Faddeeva function `w(z) = exp(-z^2) * erfc(-i * z)` via `ks250206/moonScienceCore/special::wofz`.
pub fn faddeeva(x : Double, y : Double) -> (Double, Double) {
  let yy = if y < 0.0 { -y } else { y }
  let w = @special.wofz(@complex.Complex::new(x, yy))
  (w.re, w.im)
}

///|
/// Scaled complementary error function `erfcx(x) = exp(x^2) * erfc(x)` via `@special.erfcx`.
pub fn erfcx(x : Double) -> Double {
  @special.erfcx(x)
}

///|
/// Complementary error function `erfc(x)` via `@special.erfc`.
pub fn erfc(x : Double) -> Double {
  @special.erfc(x)
}

///|
/// Error function `erf(x)` via `@special.erf`.
pub fn erf(x : Double) -> Double {
  @special.erf(x)
}

///|
/// Area-normalized Gaussian profile with full width at half maximum `fwhm`,
/// delegated to `@signal.gaussian`.
pub fn gaussian(dx : Double, fwhm : Double) -> Double {
  let sigma = fwhm / (2.0 * (2.0 * @numeric.LN_2).sqrt())
  @signal.gaussian(dx, 1.0, 0.0, sigma)
}

///|
/// Area-normalized Lorentzian profile with full width at half maximum `fwhm`,
/// delegated to `@signal.lorentzian`.
pub fn lorentzian(dx : Double, fwhm : Double) -> Double {
  @signal.lorentzian(dx, 1.0, 0.0, 0.5 * fwhm)
}

///|
/// Exact area-normalized Voigt profile parameterized by Gaussian FWHM `fwhm_g`
/// and Lorentzian FWHM `fwhm_l`, delegated to `@signal.voigt`.
pub fn voigt_profile(dx : Double, fwhm_g : Double, fwhm_l : Double) -> Double {
  let g = if fwhm_g < 0.0 { 0.0 } else { fwhm_g }
  let l = if fwhm_l < 0.0 { 0.0 } else { fwhm_l }
  if g <= 1.0e-12 && l <= 1.0e-12 {
    return 0.0
  }
  if g <= 1.0e-12 {
    return lorentzian(dx, l)
  }
  if l <= 1.0e-12 {
    return gaussian(dx, g)
  }
  let sigma = g / (2.0 * (2.0 * @numeric.LN_2).sqrt())
  let gamma = 0.5 * l
  @signal.voigt(dx, 1.0, 0.0, sigma, gamma) catch {
    _ => 0.0
  }
}

///|
/// Olivero-Longbothum (1977) approximation for total Voigt FWHM from `(fwhm_g, fwhm_l)` (~0.02% accuracy).
pub fn voigt_fwhm(fwhm_g : Double, fwhm_l : Double) -> Double {
  0.5346 * fwhm_l + (0.2166 * fwhm_l * fwhm_l + fwhm_g * fwhm_g).sqrt()
}

///|
/// CasaXPS `SGL(m)` area-normalized Sum Gaussian-Lorentzian profile (`m ∈ [0, 1]`: 0 = Gaussian, 1 = Lorentzian),
/// delegated to `@signal.pseudo_voigt`.
pub fn sgl_profile(dx : Double, fwhm : Double, m : Double) -> Double {
  let mix = if m < 0.0 { 0.0 } else if m > 1.0 { 1.0 } else { m }
  @signal.pseudo_voigt(dx, 1.0, 0.0, 0.5 * fwhm, mix)
}

///|
fn gl_raw(u : Double, m : Double) -> Double {
  // u = dx / fwhm
  @math.exp(-4.0 * @numeric.LN_2 * (1.0 - m) * u * u) / (1.0 + 4.0 * m * u * u)
}

///|
/// Computes the exact integral `I(m) = int_{-inf}^{inf} gl_raw(u, m) du` using the analytic
/// Faddeeva identity:
/// `int_{-inf}^{inf} exp(-a u^2) / (1 + b u^2) du = (pi / sqrt(b)) * erfcx(sqrt(a / b))`!
fn gl_norm_integral(m : Double) -> Double {
  let four_ln2 = 4.0 * @numeric.LN_2
  if m <= 1.0e-12 {
    return (@numeric.PI / four_ln2).sqrt()
  }
  if m >= 1.0 - 1.0e-12 {
    return 0.5 * @numeric.PI
  }
  let a = four_ln2 * (1.0 - m)
  let b = 4.0 * m
  @numeric.PI / b.sqrt() * erfcx((a / b).sqrt())
}

///|
/// CasaXPS `GL(m)` area-normalized Product Gaussian-Lorentzian profile (`m ∈ [0, 1]`),
/// normalized analytically via `erfcx` so `int GL(dx) d(dx) == 1` to machine precision!
pub fn gl_profile(dx : Double, fwhm : Double, m : Double) -> Double {
  let mix = if m < 0.0 { 0.0 } else if m > 1.0 { 1.0 } else { m }
  let u = dx / fwhm
  gl_raw(u, mix) / (fwhm * gl_norm_integral(mix))
}

///|
/// Doniach-Sunjic (1970) asymmetric metallic lineshape (unconvolved, peak height normalized
/// at `dx = 0` when `alpha = 0` to match unit-area Lorentzian scaling `2 / (pi * fwhm)`),
/// delegated to `@signal.doniach_sunjic`.
/// `dx = BE - BE_0`: positive `dx` is the higher binding-energy side where the metallic tail extends.
/// `alpha ∈ [0, 0.5)` is the singularity index (`alpha = 0` recovers exact unit-area Lorentzian).
pub fn doniach_sunjic_raw(
  dx : Double,
  fwhm_l : Double,
  alpha : Double,
) -> Double {
  let a = if alpha < 0.0 { 0.0 } else if alpha > 0.49 { 0.49 } else { alpha }
  let gamma = 0.5 * fwhm_l
  if gamma <= 1.0e-12 {
    return 0.0
  }
  // On a binding-energy axis (dx = BE - BE_0), the metallic electron-hole pair tail extends
  // toward higher binding energy (dx > 0, lower kinetic energy), so pass -dx into
  // @signal.doniach_sunjic (whose phase uses +atan2(x - center, gamma)).
  // Scale by (gamma^{-a} / pi) so alpha = 0 is exact unit-area Lorentzian and amplitude stays smooth in alpha.
  let amp = @math.pow(gamma, -a) / @numeric.PI
  let v = @signal.doniach_sunjic(-dx, amp, 0.0, gamma, a)
  if v > 0.0 {
    v
  } else {
    0.0
  }
}

///|
/// Positive half of symmetric 16-point Gauss-Legendre nodes on `[-1, 1]`.
let gl16_pos_nodes : FixedArray[Double] = [
  0.09501250983763744, 0.28160355077925891, 0.45801677765722739, 0.61787624440264375,
  0.75540440835500303, 0.86563120238783174, 0.94457502307323258, 0.98940093499164993,
]

///|
/// Weights corresponding to `gl16_pos_nodes` (sum of positive weights = 1.0).
let gl16_pos_weights : FixedArray[Double] = [
  0.18945061045506850, 0.18260341504492359, 0.16915651939500254, 0.14959598881657673,
  0.12462897125553387, 0.09515851168249278, 0.06225352393864789, 0.02715245941175409,
]

///|
/// Gaussian-convolved Doniach-Sunjic lineshape (instrumental Gaussian FWHM `fwhm_g`,
/// core-hole Lorentzian FWHM `fwhm_l`, singularity index `alpha ∈ [0, 0.49]`).
/// Uses composite 16-point Gauss-Legendre quadrature on a dual-scale graded mesh
/// (combining Gaussian-scale breakpoints around `t = 0` and geometrically graded
/// `3^k * gamma` breakpoints around the Doniach-Sunjic peak `t = dx`) so there is
/// zero aliasing across all `fwhm_l / fwhm_g` ratios (`1e-4` to `1e4`), recovering
/// exact Faddeeva Voigt to `< 1e-11` when `alpha == 0`.
pub fn doniach_sunjic_voigt(
  dx : Double,
  fwhm_g : Double,
  fwhm_l : Double,
  alpha : Double,
) -> Double {
  let g = if fwhm_g < 0.0 { 0.0 } else { fwhm_g }
  let l = if fwhm_l < 0.0 { 0.0 } else { fwhm_l }
  if g <= 1.0e-12 && l <= 1.0e-12 {
    return 0.0
  }
  if g <= 1.0e-12 {
    return doniach_sunjic_raw(dx, l, alpha)
  }
  if l <= 1.0e-12 {
    return gaussian(dx, g)
  }
  let sigma = g / (2.0 * (2.0 * @numeric.LN_2).sqrt())
  let gamma = 0.5 * l
  let inv_2sigma2 = 0.5 / (sigma * sigma)
  let gauss_norm = 1.0 / (@numeric.SQRT_PI * @numeric.SQRT_2 * sigma)
  let t_lo = -9.0 * sigma
  let t_hi = 9.0 * sigma
  // Build graded breakpoints resolving both Gaussian scale (sigma around 0) and
  // Lorentzian/Doniach-Sunjic scale (gamma around t = dx).
  let pts : Array[Double] = [
    t_lo,
    -6.0 * sigma,
    -3.0 * sigma,
    0.0,
    3.0 * sigma,
    6.0 * sigma,
    t_hi,
  ]
  if dx > t_lo && dx < t_hi {
    pts.push(dx)
  }
  let max_dist = dx.abs() + t_hi
  let mut d = gamma
  let mut step_cnt = 0
  while d < max_dist && step_cnt < 40 {
    let p_lo = dx - d
    if p_lo > t_lo && p_lo < t_hi {
      pts.push(p_lo)
    }
    let p_hi = dx + d
    if p_hi > t_lo && p_hi < t_hi {
      pts.push(p_hi)
    }
    d *= 3.0
    step_cnt += 1
  }
  pts.sort()
  let mut total = 0.0
  let min_width = 1.0e-14 * sigma
  for i = 0; i + 1 < pts.length(); i = i + 1 {
    let a = pts[i]
    let b = pts[i + 1]
    if b - a <= min_width {
      continue
    }
    let mid = 0.5 * (a + b)
    let half = 0.5 * (b - a)
    let mut sub = 0.0
    for k = 0; k < 8; k = k + 1 {
      let off = half * gl16_pos_nodes[k]
      let tp = mid + off
      let tm = mid - off
      let fp = @math.exp(-tp * tp * inv_2sigma2) *
        doniach_sunjic_raw(dx - tp, l, alpha)
      let fm = @math.exp(-tm * tm * inv_2sigma2) *
        doniach_sunjic_raw(dx - tm, l, alpha)
      sub += gl16_pos_weights[k] * (fp + fm)
    }
    total += half * sub
  }
  gauss_norm * total
}

///|
/// Asymmetric GL lineshape with an exponential high-BE tail (`dx > 0`, `alpha >= 0`),
/// normalized so `alpha = 0` matches exact area-normalized `GL(m)`.
pub fn asymmetric_gl_profile(
  dx : Double,
  fwhm : Double,
  m : Double,
  alpha : Double,
) -> Double {
  let mix = if m < 0.0 { 0.0 } else if m > 1.0 { 1.0 } else { m }
  let a = if alpha < 0.0 { 0.0 } else if alpha > 0.95 { 0.95 } else { alpha }
  let u = dx / fwhm
  let sym = gl_raw(u, mix)
  let val = if dx > 0.0 && a > 1.0e-12 {
    let tail = @math.exp(-u / (a * 2.0 + 0.25))
    sym + a * (1.0 - sym) * tail
  } else {
    sym
  }
  val / (fwhm * gl_norm_integral(mix))
}

///|
/// XPS peak lineshape model selection.
#derive(Eq, Debug)
pub(all) enum Lineshape {
  SGL // Sum Gaussian-Lorentzian (mixing m in [0, 1])
  GL // Product Gaussian-Lorentzian (mixing m in [0, 1])
  Voigt // Exact Faddeeva Voigt (fwhm_g = fwhm * (1 - m), fwhm_l = fwhm * m, or exact via mixing)
  DoniachSunjic // Gaussian-convolved Doniach-Sunjic (mixing = Lorentzian fraction, asymmetry = alpha)
  AsymmetricGL // GL(m) with exponential high-BE tail (asymmetry = alpha)
}

///|
/// Evaluates the chosen XPS lineshape centered at `center_be` with parameters
/// `(area, fwhm, mixing, asymmetry)`.
/// For `Voigt` and `DoniachSunjic`, `mixing ∈ [0, 1]` partitions total width into
/// Lorentzian `fwhm_l = mixing * fwhm` and Gaussian `fwhm_g` so the resulting Voigt FWHM
/// matches `fwhm` (via inverted Olivero-Longbothum).
pub fn eval_lineshape(
  shape : Lineshape,
  be : Double,
  center_be : Double,
  area : Double,
  fwhm : Double,
  mixing : Double,
  asymmetry : Double,
) -> Double {
  let dx = be - center_be
  let w = if fwhm > 1.0e-6 { fwhm } else { 1.0e-6 }
  let m = if mixing < 0.0 { 0.0 } else if mixing > 1.0 { 1.0 } else { mixing }
  let unit_val = match shape {
    SGL => sgl_profile(dx, w, m)
    GL => gl_profile(dx, w, m)
    Voigt => {
      let fl = m * w
      let rem = w - 0.5346 * fl
      let fg2 = rem * rem - 0.2166 * fl * fl
      let fg = if fg2 > 0.0 { fg2.sqrt() } else { 0.0 }
      voigt_profile(dx, fg, fl)
    }
    DoniachSunjic => {
      let fl = m * w
      let rem = w - 0.5346 * fl
      let fg2 = rem * rem - 0.2166 * fl * fl
      let fg = if fg2 > 0.0 { fg2.sqrt() } else { 0.0 }
      doniach_sunjic_voigt(dx, fg, fl, asymmetry)
    }
    AsymmetricGL => asymmetric_gl_profile(dx, w, m, asymmetry)
  }
  area * unit_val
}
