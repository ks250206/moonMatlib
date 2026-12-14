///|
/// Pure MoonBit Electrochemical Impedance Spectroscopy (EIS) package:
/// - Complex arithmetic & composable equivalent-circuit AST
/// - Complex Nonlinear Least Squares (CNLS) fitting (Randles & Dual-RC Li-ion models)
/// - Lin-KK Kramers-Kronig linearity/causality/stability validation
/// - Tikhonov-regularized Distribution of Relaxation Times (DRT)

///|
const TWO_PI : Double = 6.283185307179586

///|
const SQRT_2 : Double = 1.4142135623730951

///|
const HALF_PI : Double = 1.5707963267948966

///|
const RAD_TO_DEG : Double = 57.29577951308232

///|
/// Errors raised by EIS spectrum construction, circuit evaluation, fitting, Lin-KK, and DRT.
#derive(Eq, Debug)
pub(all) suberror EisError {
  InvalidSpectrum(String)
  InvalidCircuit(String)
  FitFailed(String)
}

///|
/// Complex number `re + i * im` for AC impedance calculations.
#derive(Eq, Debug)
pub(all) struct Complex {
  re : Double
  im : Double
}

///|
pub fn Complex::new(re : Double, im : Double) -> Complex {
  { re, im, }
}

///|
pub fn Complex::zero() -> Complex {
  { re: 0.0, im: 0.0, }
}

///|
pub fn Complex::one() -> Complex {
  { re: 1.0, im: 0.0, }
}

///|
pub fn Complex::from_real(re : Double) -> Complex {
  { re, im: 0.0, }
}

///|
pub fn Complex::from_imag(im : Double) -> Complex {
  { re: 0.0, im, }
}

///|
pub fn Complex::add(self : Complex, other : Complex) -> Complex {
  { re: self.re + other.re, im: self.im + other.im, }
}

///|
pub fn Complex::sub(self : Complex, other : Complex) -> Complex {
  { re: self.re - other.re, im: self.im - other.im, }
}

///|
pub fn Complex::mul(self : Complex, other : Complex) -> Complex {
  {
    re: self.re * other.re - self.im * other.im,
    im: self.re * other.im + self.im * other.re,
  }
}

///|
/// Overflow-safe complex division `self / other` (Smith's formula).
pub fn Complex::div(self : Complex, other : Complex) -> Complex {
  let ar = other.re.abs()
  let ai = other.im.abs()
  if ar == 0.0 && ai == 0.0 {
    let nan = 0.0 / 0.0
    return { re: nan, im: nan, }
  }
  if ar >= ai {
    let r = other.im / other.re
    let denom = other.re + other.im * r
    {
      re: (self.re + self.im * r) / denom,
      im: (self.im - self.re * r) / denom,
    }
  } else {
    let r = other.re / other.im
    let denom = other.im + other.re * r
    {
      re: (self.re * r + self.im) / denom,
      im: (self.im * r - self.re) / denom,
    }
  }
}

///|
/// Multiplicative inverse `1 / self`.
pub fn Complex::inv(self : Complex) -> Complex {
  Complex::one().div(self)
}

///|
/// Complex modulus `|z| = sqrt(re^2 + im^2)` with overflow-safe scaling.
pub fn Complex::abs(self : Complex) -> Double {
  let a = self.re.abs()
  let b = self.im.abs()
  let hi = if a > b { a } else { b }
  let lo = if a > b { b } else { a }
  if hi == 0.0 {
    0.0
  } else {
    let r = lo / hi
    hi * (1.0 + r * r).sqrt()
  }
}

///|
/// Phase angle `arg(z)` in degrees in `(-180, 180]`.
pub fn Complex::phase_deg(self : Complex) -> Double {
  @math.atan2(self.im, self.re) * RAD_TO_DEG
}

///|
/// Complex conjugate `re - i * im`.
pub fn Complex::conj(self : Complex) -> Complex {
  { re: self.re, im: -self.im, }
}

///|
/// Principal complex real power `z^p = |z|^p * exp(i * p * arg(z))`.
pub fn Complex::pow_real(self : Complex, p : Double) -> Complex {
  if p == 0.0 {
    return Complex::one()
  }
  let r = self.abs()
  if r == 0.0 {
    return Complex::zero()
  }
  let rp = @math.pow(r, p)
  let theta = @math.atan2(self.im, self.re) * p
  { re: rp * @math.cos(theta), im: rp * @math.sin(theta), }
}

///|
/// Overflow-safe complex hyperbolic tangent `tanh(a + i*b)`.
fn complex_tanh(z : Complex) -> Complex {
  if z.re < 0.0 {
    let t = complex_tanh({ re: -z.re, im: -z.im, })
    return { re: -t.re, im: -t.im, }
  }
  // tanh(a + i*b) = (1 - exp(-2a) * exp(-2i*b)) / (1 + exp(-2a) * exp(-2i*b))
  let e = @math.exp(-2.0 * z.re)
  let c = @math.cos(2.0 * z.im)
  let s = @math.sin(2.0 * z.im)
  let e_cos = e * c
  let e_sin = e * s
  let num = Complex::new(1.0 - e_cos, e_sin)
  let den = Complex::new(1.0 + e_cos, -e_sin)
  num.div(den)
}

///|
/// Electrochemical Impedance Spectroscopy (EIS) spectrum.
/// Standard convention: capacitive arcs have `z_im < 0`, so Nyquist plots `-z_im` vs `z_re`.
#derive(Debug)
pub(all) struct EisSpectrum {
  freq_hz : Array[Double]
  z_re : Array[Double]
  z_im : Array[Double]
}

///|
/// Constructs and validates an `EisSpectrum`.
pub fn EisSpectrum::new(
  freq_hz : Array[Double],
  z_re : Array[Double],
  z_im : Array[Double],
) -> EisSpectrum raise EisError {
  let n = freq_hz.length()
  if n < 2 || n != z_re.length() || n != z_im.length() {
    raise InvalidSpectrum(
      "EIS spectrum requires at least 2 points with matching freq_hz, z_re, and z_im lengths",
    )
  }
  for i = 0; i < n; i = i + 1 {
    let f = freq_hz[i]
    let zr = z_re[i]
    let zi = z_im[i]
    if f.is_nan() ||
      f.is_inf() ||
      f <= 0.0 ||
      zr.is_nan() ||
      zr.is_inf() ||
      zi.is_nan() ||
      zi.is_inf() {
      raise InvalidSpectrum(
        "non-finite impedance or non-positive frequency at index \{i}",
      )
    }
  }
  { freq_hz: freq_hz.copy(), z_re: z_re.copy(), z_im: z_im.copy(), }
}

///|
pub fn EisSpectrum::length(self : EisSpectrum) -> Int32 {
  self.freq_hz.length()
}

///|
/// Impedance magnitude `|Z(f)| = sqrt(Z_re^2 + Z_im^2)` at each frequency.
pub fn EisSpectrum::z_mag(self : EisSpectrum) -> Array[Double] {
  Array::makei(self.freq_hz.length(), fn(i) {
    Complex::new(self.z_re[i], self.z_im[i]).abs()
  })
}

///|
/// Impedance phase angle `atan2(Z_im, Z_re)` in degrees at each frequency.
pub fn EisSpectrum::phase_deg(self : EisSpectrum) -> Array[Double] {
  Array::makei(self.freq_hz.length(), fn(i) {
    Complex::new(self.z_re[i], self.z_im[i]).phase_deg()
  })
}

///|
/// Negated imaginary impedance `-Z_im` (positive for capacitive arcs, for Nyquist plots).
pub fn EisSpectrum::neg_z_im(self : EisSpectrum) -> Array[Double] {
  Array::makei(self.z_im.length(), fn(i) { -self.z_im[i] })
}

///|
/// Generates `count` logarithmically spaced frequencies from `f_min_hz` to `f_max_hz`.
pub fn log_freq_grid(
  f_min_hz : Double,
  f_max_hz : Double,
  count : Int32,
) -> Array[Double] raise EisError {
  if count < 2 ||
    f_min_hz <= 0.0 ||
    f_max_hz <= f_min_hz ||
    f_min_hz.is_nan() ||
    f_max_hz.is_nan() ||
    f_max_hz.is_inf() {
    raise InvalidSpectrum(
      "log_freq_grid requires count >= 2 and 0 < f_min_hz < f_max_hz",
    )
  }
  let ln_min = @math.ln(f_min_hz)
  let ln_max = @math.ln(f_max_hz)
  let step = (ln_max - ln_min) / (count - 1).to_double()
  Array::makei(count, fn(i) { @math.exp(ln_min + i.to_double() * step) })
}

///|
/// Composable Equivalent-Circuit AST for EIS modeling.
#derive(Eq, Debug)
pub(all) enum CircuitElement {
  /// Ideal resistor `Z = R` (Ohm).
  Resistor(Double)
  /// Ideal capacitor `Z = 1 / (i * w * C)` (C in Farads).
  Capacitor(Double)
  /// Ideal inductor `Z = i * w * L` (L in Henries).
  Inductor(Double)
  /// Constant Phase Element `Z = 1 / (Q * (i * w)^alpha)` with `Q > 0`, `alpha in [0, 1]`.
  Cpe(Double, Double)
  /// Semi-infinite Warburg diffusion `Z = A_W / sqrt(i * w) = A_W * (1 - i) / sqrt(2 * w)`.
  WarburgSemiInf(Double)
  /// Finite-length short (transmissive) Warburg `Z = R_W * tanh(sqrt(i * w * tau_W)) / sqrt(i * w * tau_W)`.
  WarburgFiniteShort(Double, Double)
  /// Finite-length open (blocking/reflective) Warburg `Z = R_W * coth(sqrt(i * w * tau_W)) / sqrt(i * w * tau_W)`.
  WarburgFiniteOpen(Double, Double)
  /// Series combination `Z = sum_k Z_k`.
  Series(Array[CircuitElement])
  /// Parallel combination `Z = 1 / sum_k (1 / Z_k)`.
  Parallel(Array[CircuitElement])
}

///|
/// Evaluates the complex impedance `Z(f)` of a `CircuitElement` at frequency `freq_hz > 0`.
pub fn eval_impedance(
  circuit : CircuitElement,
  freq_hz : Double,
) -> Complex raise EisError {
  if freq_hz <= 0.0 || freq_hz.is_nan() || freq_hz.is_inf() {
    raise InvalidSpectrum("frequency must be positive and finite")
  }
  let w = TWO_PI * freq_hz
  eval_impedance_omega(circuit, w)
}

///|
fn eval_impedance_omega(
  circuit : CircuitElement,
  w : Double,
) -> Complex raise EisError {
  match circuit {
    Resistor(r) => {
      if r < 0.0 || r.is_nan() || r.is_inf() {
        raise InvalidCircuit("resistor value must be finite and >= 0")
      }
      Complex::from_real(r)
    }
    Capacitor(c) => {
      if c <= 0.0 || c.is_nan() || c.is_inf() {
        raise InvalidCircuit("capacitor value must be finite and > 0")
      }
      Complex::from_imag(-1.0 / (w * c))
    }
    Inductor(l) => {
      if l < 0.0 || l.is_nan() || l.is_inf() {
        raise InvalidCircuit("inductor value must be finite and >= 0")
      }
      Complex::from_imag(w * l)
    }
    Cpe(q, alpha) => {
      if q <= 0.0 ||
        q.is_nan() ||
        q.is_inf() ||
        alpha < 0.0 ||
        alpha > 1.0 ||
        alpha.is_nan() {
        raise InvalidCircuit("CPE requires Q > 0 and alpha in [0, 1]")
      }
      let mag = 1.0 / (q * @math.pow(w, alpha))
      let angle = alpha * HALF_PI
      Complex::new(mag * @math.cos(angle), -mag * @math.sin(angle))
    }
    WarburgSemiInf(aw) => {
      if aw < 0.0 || aw.is_nan() || aw.is_inf() {
        raise InvalidCircuit("Warburg coefficient A_W must be finite and >= 0")
      }
      if aw == 0.0 {
        return Complex::zero()
      }
      let s = aw / (2.0 * w).sqrt()
      Complex::new(s, -s)
    }
    WarburgFiniteShort(rw, tau_w) => {
      if rw < 0.0 ||
        rw.is_nan() ||
        rw.is_inf() ||
        tau_w <= 0.0 ||
        tau_w.is_nan() ||
        tau_w.is_inf() {
        raise InvalidCircuit(
          "WarburgFiniteShort requires R_W >= 0 and tau_W > 0",
        )
      }
      if rw == 0.0 {
        return Complex::zero()
      }
      let wt = w * tau_w
      if wt < 1.0e-14 {
        // tanh(s)/s = 1 - s^2/3 + ... where s^2 = i * wt
        return Complex::new(rw, -rw * wt / 3.0)
      }
      let r = (0.5 * wt).sqrt()
      let s = Complex::new(r, r)
      let ratio = complex_tanh(s).div(s)
      Complex::new(rw * ratio.re, rw * ratio.im)
    }
    WarburgFiniteOpen(rw, tau_w) => {
      if rw < 0.0 ||
        rw.is_nan() ||
        rw.is_inf() ||
        tau_w <= 0.0 ||
        tau_w.is_nan() ||
        tau_w.is_inf() {
        raise InvalidCircuit(
          "WarburgFiniteOpen requires R_W >= 0 and tau_W > 0",
        )
      }
      if rw == 0.0 {
        return Complex::zero()
      }
      let wt = w * tau_w
      if wt < 1.0e-14 {
        // coth(s)/s = 1/s^2 + 1/3 = 1/3 - i/wt
        return Complex::new(rw / 3.0, -rw / wt)
      }
      let r = (0.5 * wt).sqrt()
      let s = Complex::new(r, r)
      let denom = s.mul(complex_tanh(s))
      let ratio = Complex::one().div(denom)
      Complex::new(rw * ratio.re, rw * ratio.im)
    }
    Series(elems) => {
      if elems.is_empty() {
        raise InvalidCircuit("Series element cannot be empty")
      }
      let mut total = Complex::zero()
      for elem in elems {
        total = total.add(eval_impedance_omega(elem, w))
      }
      total
    }
    Parallel(elems) => {
      if elems.is_empty() {
        raise InvalidCircuit("Parallel element cannot be empty")
      }
      let mut y_total = Complex::zero()
      for elem in elems {
        let z = eval_impedance_omega(elem, w)
        if z.abs() == 0.0 {
          return Complex::zero()
        }
        y_total = y_total.add(z.inv())
      }
      if y_total.abs() == 0.0 {
        raise InvalidCircuit("Parallel branch admittance is zero")
      }
      y_total.inv()
    }
  }
}

///|
/// Simulates an EIS spectrum for `circuit` evaluated across `freq_hz`.
pub fn simulate_circuit(
  circuit : CircuitElement,
  freq_hz : Array[Double],
) -> EisSpectrum raise EisError {
  let n = freq_hz.length()
  if n < 2 {
    raise InvalidSpectrum("simulate_circuit requires at least 2 frequencies")
  }
  let z_re = Array::make(n, 0.0)
  let z_im = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let z = eval_impedance(circuit, freq_hz[i])
    z_re[i] = z.re
    z_im[i] = z.im
  }
  EisSpectrum::new(freq_hz, z_re, z_im)
}

///|
/// Parameters for the classic Randles equivalent circuit:
/// `R_s + (CPE_dl || (R_ct + W))`.
#derive(Eq, Debug)
pub(all) struct RandlesParams {
  r_s : Double
  r_ct : Double
  q_dl : Double
  alpha_dl : Double
  /// Warburg coefficient `sigma` (Ohm s^-1/2): `Z_W = sigma * (1 - i) / sqrt(w)`.
  sigma_w : Double
}

///|
/// Builds the composable `CircuitElement` AST for `RandlesParams`.
pub fn RandlesParams::to_circuit(self : RandlesParams) -> CircuitElement {
  let faradaic = if self.sigma_w > 0.0 {
    // A_W = sqrt(2) * sigma, since A_W / sqrt(i w) = sigma * (1 - i) / sqrt(w).
    Series([Resistor(self.r_ct), WarburgSemiInf(self.sigma_w * SQRT_2)])
  } else {
    Resistor(self.r_ct)
  }
  Series([
    Resistor(self.r_s),
    Parallel([Cpe(self.q_dl, self.alpha_dl), faradaic]),
  ])
}

///|
/// Parameters for the classic Li-ion battery Dual-RC equivalent circuit:
/// `R_s + (R1 || CPE1) + (R2 || CPE2) + W` (SEI + charge transfer + diffusion).
#derive(Eq, Debug)
pub(all) struct DualRcParams {
  r_s : Double
  r1 : Double
  q1 : Double
  a1 : Double
  r2 : Double
  q2 : Double
  a2 : Double
  /// Warburg coefficient `sigma` (Ohm s^-1/2): `Z_W = sigma * (1 - i) / sqrt(w)`.
  sigma_w : Double
}

///|
/// Builds the composable `CircuitElement` AST for `DualRcParams`.
pub fn DualRcParams::to_circuit(self : DualRcParams) -> CircuitElement {
  let elems : Array[CircuitElement] = [
    Resistor(self.r_s),
    Parallel([Resistor(self.r1), Cpe(self.q1, self.a1)]),
    Parallel([Resistor(self.r2), Cpe(self.q2, self.a2)]),
  ]
  if self.sigma_w > 0.0 {
    elems.push(WarburgSemiInf(self.sigma_w * SQRT_2))
  }
  Series(elems)
}

///|
/// Result of Complex Nonlinear Least Squares (CNLS) circuit fitting.
#derive(Debug)
pub(all) struct EisFitResult[P] {
  converged : Bool
  params : P
  esds : Array[Double]
  z_calc : EisSpectrum
  chi_sq : Double
  r_factor : Double
  residuals_re : Array[Double]
  residuals_im : Array[Double]
}

///|
fn eval_randles_fast(
  r_s : Double,
  r_ct : Double,
  q_dl : Double,
  alpha_dl : Double,
  sigma_w : Double,
  w : Double,
) -> Complex {
  // Z_faradaic = R_ct + sigma_w * (1 - i) / sqrt(w)
  let s_w = if sigma_w > 0.0 { sigma_w / w.sqrt() } else { 0.0 }
  let z_f = Complex::new(r_ct + s_w, -s_w)
  // Y_cpe = Q * w^alpha * (cos(alpha*pi/2) + i*sin(alpha*pi/2))
  let y_mag = q_dl * @math.pow(w, alpha_dl)
  let angle = alpha_dl * HALF_PI
  let y_cpe = Complex::new(y_mag * @math.cos(angle), y_mag * @math.sin(angle))
  let z_par = if z_f.abs() == 0.0 {
    Complex::zero()
  } else {
    y_cpe.add(z_f.inv()).inv()
  }
  Complex::new(r_s + z_par.re, z_par.im)
}

///|
fn eval_dual_rc_fast(
  r_s : Double,
  r1 : Double,
  q1 : Double,
  a1 : Double,
  r2 : Double,
  q2 : Double,
  a2 : Double,
  sigma_w : Double,
  w : Double,
) -> Complex {
  // Branch 1: R1 || CPE1 => 1 / (1/R1 + Q1*(i*w)^a1)
  let y1_mag = q1 * @math.pow(w, a1)
  let ang1 = a1 * HALF_PI
  let z1 = if r1 <= 0.0 {
    Complex::zero()
  } else {
    Complex::new(1.0 / r1 + y1_mag * @math.cos(ang1), y1_mag * @math.sin(ang1)).inv()
  }
  // Branch 2: R2 || CPE2
  let y2_mag = q2 * @math.pow(w, a2)
  let ang2 = a2 * HALF_PI
  let z2 = if r2 <= 0.0 {
    Complex::zero()
  } else {
    Complex::new(1.0 / r2 + y2_mag * @math.cos(ang2), y2_mag * @math.sin(ang2)).inv()
  }
  let s_w = if sigma_w > 0.0 { sigma_w / w.sqrt() } else { 0.0 }
  Complex::new(r_s + z1.re + z2.re + s_w, z1.im + z2.im - s_w)
}

///|
fn build_cnls_weights(
  spec : EisSpectrum,
  modulus_weight : Bool,
) -> Array[Double] {
  let n = spec.length()
  let weights = Array::make(2 * n, 1.0)
  if modulus_weight {
    for i = 0; i < n; i = i + 1 {
      let mag2 = spec.z_re[i] * spec.z_re[i] + spec.z_im[i] * spec.z_im[i]
      let w = 1.0 / (if mag2 > 1.0e-24 { mag2 } else { 1.0e-24 })
      weights[2 * i] = w
      weights[2 * i + 1] = w
    }
  }
  weights
}

///|
fn map_curvefit_err(e : @curvefit.FitError) -> String {
  match e {
    @curvefit.InvalidParameter(m) => "invalid parameter: \{m}"
    @curvefit.InvalidOptions(m) => "invalid options: \{m}"
    @curvefit.InvalidData(m) => "invalid data: \{m}"
    @curvefit.InvalidResidual(m) => "invalid residual: \{m}"
    @curvefit.InvalidJacobian(m) => "invalid jacobian: \{m}"
  }
}

///|
fn compute_eis_fit_stats(
  spec : EisSpectrum,
  z_calc : EisSpectrum,
  weights : Array[Double],
) -> (Double, Double, Array[Double], Array[Double]) {
  let n = spec.length()
  let res_re = Array::make(n, 0.0)
  let res_im = Array::make(n, 0.0)
  let mut chi_sq = 0.0
  let mut diff_sq = 0.0
  let mut obs_sq = 0.0
  for i = 0; i < n; i = i + 1 {
    let dr = spec.z_re[i] - z_calc.z_re[i]
    let di = spec.z_im[i] - z_calc.z_im[i]
    res_re[i] = dr
    res_im[i] = di
    chi_sq += weights[2 * i] * dr * dr + weights[2 * i + 1] * di * di
    diff_sq += dr * dr + di * di
    obs_sq += spec.z_re[i] * spec.z_re[i] + spec.z_im[i] * spec.z_im[i]
  }
  let r_factor = if obs_sq > 0.0 { (diff_sq / obs_sq).sqrt() } else { 0.0 }
  (chi_sq, r_factor, res_re, res_im)
}

///|
/// Fits a Randles circuit `R_s + (CPE_dl || (R_ct + W))` to `spec` using Complex Nonlinear Least Squares (CNLS).
/// `esds` is ordered `[r_s, r_ct, q_dl, alpha_dl, sigma_w]`.
pub fn fit_randles(
  spec : EisSpectrum,
  initial : RandlesParams,
  refine_warburg~ : Bool = true,
  modulus_weight~ : Bool = true,
) -> EisFitResult[RandlesParams] raise EisError {
  if initial.r_s < 0.0 ||
    initial.r_ct < 0.0 ||
    initial.q_dl <= 0.0 ||
    initial.alpha_dl <= 0.0 ||
    initial.alpha_dl > 1.0 ||
    initial.sigma_w < 0.0 {
    raise InvalidCircuit("invalid initial Randles parameters")
  }
  let n = spec.length()
  let omegas = Array::makei(n, fn(i) { TWO_PI * spec.freq_hz[i] })
  let weights = build_cnls_weights(spec, modulus_weight)
  // Optimize ln(q_dl) internally for smooth multi-decade scaling and strict positivity.
  let ln_q0 = @math.ln(initial.q_dl)
  let params : Array[@curvefit.Parameter] = [
    @curvefit.parameter(
      "r_s",
      initial.r_s,
      lower=0.0,
      scale=if initial.r_s > 1.0e-3 { initial.r_s } else { 1.0 },
    ),
    @curvefit.parameter(
      "r_ct",
      initial.r_ct,
      lower=0.0,
      scale=if initial.r_ct > 1.0e-3 { initial.r_ct } else { 1.0 },
    ),
    @curvefit.parameter("ln_q_dl", ln_q0, lower=-40.0, upper=5.0, scale=1.0),
    @curvefit.parameter(
      "alpha_dl",
      initial.alpha_dl,
      lower=if initial.alpha_dl < 0.05 { initial.alpha_dl } else { 0.05 },
      upper=1.0,
      scale=0.1,
    ),
    @curvefit.parameter(
      "sigma_w",
      initial.sigma_w,
      lower=0.0,
      fixed=!refine_warburg,
      scale=if initial.sigma_w > 1.0e-3 { initial.sigma_w } else { 1.0 },
    ),
  ]
  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let r_s = p[0]
    let r_ct = p[1]
    let q_dl = @math.exp(p[2])
    let alpha_dl = p[3]
    let sigma_w = p[4]
    let res = Array::make(2 * n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let z = eval_randles_fast(r_s, r_ct, q_dl, alpha_dl, sigma_w, omegas[i])
      res[2 * i] = z.re - spec.z_re[i]
      res[2 * i + 1] = z.im - spec.z_im[i]
    }
    res
  }
  let base_opts = @curvefit.default_options()
  let opts : @curvefit.Options = {
    ..base_opts,
    max_iterations: 400,
    max_evaluations: 12000,
    gradient_tolerance: 1.0e-12,
    step_tolerance: 1.0e-12,
    cost_tolerance: 1.0e-14,
  }
  let fit = match @curvefit.solve(params, residual_fn, weights~, options=opts) {
    Ok(r) => r
    Err(e) => raise FitFailed("Randles CNLS failed: \{map_curvefit_err(e)}")
  }
  let fitted : RandlesParams = {
    r_s: fit.values[0],
    r_ct: fit.values[1],
    q_dl: @math.exp(fit.values[2]),
    alpha_dl: fit.values[3],
    sigma_w: fit.values[4],
  }
  let esds = match fit.standard_errors {
    Some(se) =>
      // Delta method: esd(q) = q * esd(ln q)
      [se[0], se[1], fitted.q_dl * se[2], se[3], se[4]]
    None => [0.0, 0.0, 0.0, 0.0, 0.0]
  }
  let z_calc = simulate_circuit(fitted.to_circuit(), spec.freq_hz)
  let (chi_sq, r_factor, residuals_re, residuals_im) = compute_eis_fit_stats(
    spec, z_calc, weights,
  )
  {
    converged: fit.termination.converged(),
    params: fitted,
    esds,
    z_calc,
    chi_sq,
    r_factor,
    residuals_re,
    residuals_im,
  }
}

///|
/// Fits a Dual-RC Li-ion battery circuit `R_s + (R1||CPE1) + (R2||CPE2) + W` to `spec` via CNLS.
/// `esds` is ordered `[r_s, r1, q1, a1, r2, q2, a2, sigma_w]`.
pub fn fit_dual_rc(
  spec : EisSpectrum,
  initial : DualRcParams,
  refine_warburg~ : Bool = false,
  modulus_weight~ : Bool = true,
) -> EisFitResult[DualRcParams] raise EisError {
  if initial.r_s < 0.0 ||
    initial.r1 < 0.0 ||
    initial.q1 <= 0.0 ||
    initial.a1 <= 0.0 ||
    initial.a1 > 1.0 ||
    initial.r2 < 0.0 ||
    initial.q2 <= 0.0 ||
    initial.a2 <= 0.0 ||
    initial.a2 > 1.0 ||
    initial.sigma_w < 0.0 {
    raise InvalidCircuit("invalid initial Dual-RC parameters")
  }
  let n = spec.length()
  let omegas = Array::makei(n, fn(i) { TWO_PI * spec.freq_hz[i] })
  let weights = build_cnls_weights(spec, modulus_weight)
  let params : Array[@curvefit.Parameter] = [
    @curvefit.parameter(
      "r_s",
      initial.r_s,
      lower=0.0,
      scale=if initial.r_s > 1.0e-3 { initial.r_s } else { 1.0 },
    ),
    @curvefit.parameter(
      "r1",
      initial.r1,
      lower=0.0,
      scale=if initial.r1 > 1.0e-3 { initial.r1 } else { 1.0 },
    ),
    @curvefit.parameter(
      "ln_q1",
      @math.ln(initial.q1),
      lower=-40.0,
      upper=5.0,
      scale=1.0,
    ),
    @curvefit.parameter(
      "a1",
      initial.a1,
      lower=if initial.a1 < 0.05 { initial.a1 } else { 0.05 },
      upper=1.0,
      scale=0.1,
    ),
    @curvefit.parameter(
      "r2",
      initial.r2,
      lower=0.0,
      scale=if initial.r2 > 1.0e-3 { initial.r2 } else { 1.0 },
    ),
    @curvefit.parameter(
      "ln_q2",
      @math.ln(initial.q2),
      lower=-40.0,
      upper=5.0,
      scale=1.0,
    ),
    @curvefit.parameter(
      "a2",
      initial.a2,
      lower=if initial.a2 < 0.05 { initial.a2 } else { 0.05 },
      upper=1.0,
      scale=0.1,
    ),
    @curvefit.parameter(
      "sigma_w",
      initial.sigma_w,
      lower=0.0,
      fixed=!refine_warburg,
      scale=if initial.sigma_w > 1.0e-3 { initial.sigma_w } else { 1.0 },
    ),
  ]
  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let r_s = p[0]
    let r1 = p[1]
    let q1 = @math.exp(p[2])
    let a1 = p[3]
    let r2 = p[4]
    let q2 = @math.exp(p[5])
    let a2 = p[6]
    let sigma_w = p[7]
    let res = Array::make(2 * n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let z = eval_dual_rc_fast(r_s, r1, q1, a1, r2, q2, a2, sigma_w, omegas[i])
      res[2 * i] = z.re - spec.z_re[i]
      res[2 * i + 1] = z.im - spec.z_im[i]
    }
    res
  }
  let base_opts = @curvefit.default_options()
  let opts : @curvefit.Options = {
    ..base_opts,
    max_iterations: 500,
    max_evaluations: 18000,
    gradient_tolerance: 1.0e-12,
    step_tolerance: 1.0e-12,
    cost_tolerance: 1.0e-14,
  }
  let fit = match @curvefit.solve(params, residual_fn, weights~, options=opts) {
    Ok(r) => r
    Err(e) => raise FitFailed("Dual-RC CNLS failed: \{map_curvefit_err(e)}")
  }
  let fitted : DualRcParams = {
    r_s: fit.values[0],
    r1: fit.values[1],
    q1: @math.exp(fit.values[2]),
    a1: fit.values[3],
    r2: fit.values[4],
    q2: @math.exp(fit.values[5]),
    a2: fit.values[6],
    sigma_w: fit.values[7],
  }
  let esds = match fit.standard_errors {
    Some(se) =>
      [
        se[0],
        se[1],
        fitted.q1 * se[2],
        se[3],
        se[4],
        fitted.q2 * se[5],
        se[6],
        se[7],
      ]
    None => [0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0]
  }
  let z_calc = simulate_circuit(fitted.to_circuit(), spec.freq_hz)
  let (chi_sq, r_factor, residuals_re, residuals_im) = compute_eis_fit_stats(
    spec, z_calc, weights,
  )
  {
    converged: fit.termination.converged(),
    params: fitted,
    esds,
    z_calc,
    chi_sq,
    r_factor,
    residuals_re,
    residuals_im,
  }
}

///|
/// Result of a Lin-KK Kramers-Kronig linearity/stability/causality validation check
/// (Boukamp 1995 / Schönleber et al. 2014).
#derive(Debug)
pub(all) struct KramersKronigResult {
  tau_s : Array[Double]
  r_inf : Double
  r_elements : Array[Double]
  /// Fitted causal series inductance `L` (H) when `include_inductance = true`, else `0.0`.
  l_series : Double
  /// Fitted causal series capacitance `C` (F) when `include_capacitance = true`, else `0.0`.
  c_series : Double
  /// Schönleber (2014) overfitting metric `mu = 1 - sum_{R_k < 0} |R_k| / sum_{R_k >= 0} |R_k|`.
  mu : Double
  z_calc : EisSpectrum
  rel_residual_re : Array[Double]
  rel_residual_im : Array[Double]
  mean_abs_residual_pct : Double
  max_abs_residual_pct : Double
  is_valid : Bool
}

///|
fn freq_extrema(freq_hz : Array[Double]) -> (Double, Double) {
  let mut f_min = freq_hz[0]
  let mut f_max = freq_hz[0]
  for i = 1; i < freq_hz.length(); i = i + 1 {
    let f = freq_hz[i]
    if f < f_min {
      f_min = f
    }
    if f > f_max {
      f_max = f
    }
  }
  (f_min, f_max)
}

///|
fn compute_schoenleber_mu(r_elements : Array[Double]) -> Double {
  let mut sum_pos = 0.0
  let mut sum_neg = 0.0
  for rk in r_elements {
    if rk >= 0.0 {
      sum_pos += rk
    } else {
      sum_neg += -rk
    }
  }
  if sum_pos > 1.0e-18 {
    1.0 - sum_neg / sum_pos
  } else if sum_neg > 1.0e-18 {
    0.0
  } else {
    1.0
  }
}

///|
fn fit_lin_kk_fixed(
  spec : EisSpectrum,
  mags : Array[Double],
  w_min : Double,
  w_max : Double,
  num_rc : Int32,
  validity_threshold_pct : Double,
  include_inductance : Bool,
  include_capacitance : Bool,
) -> KramersKronigResult raise EisError {
  let n = spec.length()
  let tau_min = 1.0 / w_max
  let tau_max = 1.0 / w_min
  let tau_s = if num_rc == 1 {
    [(tau_min * tau_max).sqrt()]
  } else {
    let ln_lo = @math.ln(tau_min)
    let ln_hi = @math.ln(tau_max)
    let step = (ln_hi - ln_lo) / (num_rc - 1).to_double()
    Array::makei(num_rc, fn(k) { @math.exp(ln_lo + k.to_double() * step) })
  }
  // Unknowns: [R_0, R_1..R_M, (optional X_c = 1/(w_min*C_s)), (optional X_l = w_max*L_s)]
  let idx_cap = if include_capacitance { num_rc + 1 } else { -1 }
  let idx_ind = if include_inductance {
    num_rc + 1 + (if include_capacitance { 1 } else { 0 })
  } else {
    -1
  }
  let cols = num_rc +
    1 +
    (if include_capacitance { 1 } else { 0 }) +
    (if include_inductance { 1 } else { 0 })
  let rows = 2 * n + cols
  let a = @linalg.Matrix::zeros(rows, cols)
  let b = @linalg.Vector::zeros(rows)
  for i = 0; i < n; i = i + 1 {
    let w = TWO_PI * spec.freq_hz[i]
    let inv_mag = 1.0 / (if mags[i] > 1.0e-12 { mags[i] } else { 1.0e-12 })
    // Real part row
    a.set(i, 0, inv_mag)
    b.set(i, spec.z_re[i] * inv_mag)
    // Imaginary part row
    a.set(n + i, 0, 0.0)
    b.set(n + i, spec.z_im[i] * inv_mag)
    for k = 0; k < num_rc; k = k + 1 {
      let wt = w * tau_s[k]
      let denom = 1.0 + wt * wt
      a.set(i, k + 1, inv_mag / denom)
      a.set(n + i, k + 1, -inv_mag * wt / denom)
    }
    if include_capacitance {
      // Causal series capacitance: Re = 0, Im = -(w_min / w)
      a.set(i, idx_cap, 0.0)
      a.set(n + i, idx_cap, -inv_mag * (w_min / w))
    }
    if include_inductance {
      // Causal series inductance: Re = 0, Im = +(w / w_max)
      a.set(i, idx_ind, 0.0)
      a.set(n + i, idx_ind, inv_mag * (w / w_max))
    }
  }
  let ridge = 1.0e-9
  for j = 0; j < cols; j = j + 1 {
    a.set(2 * n + j, j, ridge)
    b.set(2 * n + j, 0.0)
  }
  let x = @linalg.lstsq(a, b) catch {
    _ => raise FitFailed("Lin-KK linear least-squares solve failed")
  }
  let r_inf = x.get(0)
  let r_elements = Array::makei(num_rc, fn(k) { x.get(k + 1) })
  let x_cap = if include_capacitance { x.get(idx_cap) } else { 0.0 }
  let x_ind = if include_inductance { x.get(idx_ind) } else { 0.0 }
  let l_series = if include_inductance { x_ind / w_max } else { 0.0 }
  let c_series = if include_capacitance && x_cap.abs() > 1.0e-18 {
    1.0 / (w_min * x_cap)
  } else {
    0.0
  }
  let mu = compute_schoenleber_mu(r_elements)
  let z_calc_re = Array::make(n, 0.0)
  let z_calc_im = Array::make(n, 0.0)
  let rel_residual_re = Array::make(n, 0.0)
  let rel_residual_im = Array::make(n, 0.0)
  let mut sum_abs = 0.0
  let mut max_abs = 0.0
  for i = 0; i < n; i = i + 1 {
    let w = TWO_PI * spec.freq_hz[i]
    let mut zr = r_inf
    let mut zi = -x_cap * (w_min / w) + x_ind * (w / w_max)
    for k = 0; k < num_rc; k = k + 1 {
      let wt = w * tau_s[k]
      let denom = 1.0 + wt * wt
      let rk = r_elements[k]
      zr += rk / denom
      zi -= rk * wt / denom
    }
    z_calc_re[i] = zr
    z_calc_im[i] = zi
    let mag = if mags[i] > 1.0e-12 { mags[i] } else { 1.0e-12 }
    let rre = (spec.z_re[i] - zr) / mag
    let rim = (spec.z_im[i] - zi) / mag
    rel_residual_re[i] = rre
    rel_residual_im[i] = rim
    let are = rre.abs()
    let aim = rim.abs()
    sum_abs += are + aim
    if are > max_abs {
      max_abs = are
    }
    if aim > max_abs {
      max_abs = aim
    }
  }
  let mean_abs_residual_pct = 100.0 * sum_abs / (2 * n).to_double()
  let max_abs_residual_pct = 100.0 * max_abs
  let z_calc = EisSpectrum::new(spec.freq_hz, z_calc_re, z_calc_im)
  {
    tau_s,
    r_inf,
    r_elements,
    l_series,
    c_series,
    mu,
    z_calc,
    rel_residual_re,
    rel_residual_im,
    mean_abs_residual_pct,
    max_abs_residual_pct,
    is_valid: mean_abs_residual_pct <= validity_threshold_pct,
  }
}

///|
/// Lin-KK Kramers-Kronig validity check (Boukamp 1995 / Schönleber et al. 2014).
/// Fits a logarithmically-spaced Voigt chain
/// `Z_KK(w) = R_0 + i*w*L + 1/(i*w*C) + sum_{k=1}^{M} R_k / (1 + i*w*tau_k)`
/// linearly via `@linalg.lstsq` with `1 / |Z|` weighting to verify linearity, stability,
/// and causality of an EIS spectrum.
///
/// When `num_rc == 0` (default), automatically selects the optimal number of Voigt elements
/// `M` in `2 .. min(max_rc, n - 3)` using Schönleber's `mu`-criterion
/// (`mu = 1 - sum_{R_k < 0} |R_k| / sum_{R_k >= 0} |R_k| <= mu_threshold`, default `0.85`).
/// Pass an explicit `num_rc > 0` to evaluate with a fixed Voigt chain length.
pub fn kramers_kronig_check(
  spec : EisSpectrum,
  num_rc~ : Int32 = 0,
  validity_threshold_pct~ : Double = 1.5,
  include_inductance~ : Bool = true,
  include_capacitance~ : Bool = true,
  mu_threshold~ : Double = 0.85,
  max_rc~ : Int32 = 40,
) -> KramersKronigResult raise EisError {
  if num_rc < 0 {
    raise InvalidCircuit(
      "num_rc must be >= 0 (0 selects automatic mu-criterion)",
    )
  }
  if validity_threshold_pct <= 0.0 || validity_threshold_pct.is_nan() {
    raise InvalidCircuit("validity_threshold_pct must be positive")
  }
  if mu_threshold <= 0.0 || mu_threshold > 1.0 || mu_threshold.is_nan() {
    raise InvalidCircuit("mu_threshold must be in (0, 1]")
  }
  if max_rc < 2 {
    raise InvalidCircuit("max_rc must be >= 2")
  }
  let n = spec.length()
  let (f_min, f_max) = freq_extrema(spec.freq_hz)
  let w_min = TWO_PI * f_min
  let w_max = TWO_PI * f_max
  let mags = spec.z_mag()
  if num_rc > 0 {
    return fit_lin_kk_fixed(
      spec, mags, w_min, w_max, num_rc, validity_threshold_pct, include_inductance,
      include_capacitance,
    )
  }
  // Automatic Schönleber (2014) mu-criterion selection of Voigt count M:
  // Sweep M up to m_cap, requiring at least ~2 Voigt elements per frequency decade
  // (Boukamp 1995 / Schönleber 2014 minimum grid density to avoid coarse-grid discretization
  // artifacts on Debye/CPE arcs) before triggering the mu <= mu_threshold (0.85) stopping rule.
  let m_cap_data = if n - 3 > 2 { n - 3 } else { 2 }
  let m_cap = if max_rc < m_cap_data { max_rc } else { m_cap_data }
  let decades = @math.ln(f_max / f_min) / @math.ln(10.0)
  let m_two_per_dec = (2.0 * decades).ceil().to_int()
  let m_start = if m_two_per_dec < 3 {
    3
  } else if m_two_per_dec > m_cap {
    m_cap
  } else {
    m_two_per_dec
  }
  let mut best = fit_lin_kk_fixed(
    spec, mags, w_min, w_max, m_start, validity_threshold_pct, include_inductance,
    include_capacitance,
  )
  if best.mu <= mu_threshold || best.mean_abs_residual_pct < 1.0e-3 {
    return best
  }
  for m = m_start + 1; m <= m_cap; m = m + 1 {
    let cand = fit_lin_kk_fixed(
      spec, mags, w_min, w_max, m, validity_threshold_pct, include_inductance, include_capacitance,
    )
    best = cand
    if cand.mu <= mu_threshold || cand.mean_abs_residual_pct < 1.0e-3 {
      break
    }
  }
  best
}

///|
/// Solves symmetric positive-definite `h * x = rhs` (`n x n` row-major) via Cholesky `L * L^T = H`.
fn solve_spd_cholesky(
  h : Array[Double],
  rhs : Array[Double],
  n : Int32,
) -> Array[Double]? {
  let l = Array::make(n * n, 0.0)
  for i = 0; i < n; i = i + 1 {
    for j = 0; j <= i; j = j + 1 {
      let mut s = h[i * n + j]
      for k = 0; k < j; k = k + 1 {
        s -= l[i * n + k] * l[j * n + k]
      }
      if i == j {
        if s <= 1.0e-24 {
          // Tiny Tikhonov jitter for near-singular subproblem
          let diag = h[i * n + i].abs()
          let jitter = if diag > 1.0 { 1.0e-14 * diag } else { 1.0e-14 }
          let s2 = s + jitter
          if s2 <= 0.0 {
            return None
          }
          l[i * n + i] = s2.sqrt()
        } else {
          l[i * n + i] = s.sqrt()
        }
      } else {
        l[i * n + j] = s / l[j * n + j]
      }
    }
  }
  // Forward substitution L * y = rhs
  let y = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let mut s = rhs[i]
    for k = 0; k < i; k = k + 1 {
      s -= l[i * n + k] * y[k]
    }
    y[i] = s / l[i * n + i]
  }
  // Back substitution L^T * x = y
  let x = Array::make(n, 0.0)
  for i = n - 1; i >= 0; i = i - 1 {
    let mut s = y[i]
    for k = i + 1; k < n; k = k + 1 {
      s -= l[k * n + i] * x[k]
    }
    x[i] = s / l[i * n + i]
  }
  Some(x)
}

///|
/// Lawson-Hanson active-set NNLS solver for `min_{x_0 in R, x_{1..p-1} >= 0} 0.5 * ||A x - b||_2^2`.
/// Keeps `x_0` (`R_inf`) unconstrained in the passive set while enforcing strict non-negativity
/// `gamma_j = x_{j+1} >= 0` for all relaxation-time bins.
fn nnls_free_first(
  a : @linalg.Matrix,
  b : @linalg.Vector,
) -> Array[Double] raise EisError {
  let rows = a.rows()
  let cols = a.cols()
  // Precompute normal equations H = A^T A and g0 = A^T b
  let h = Array::make(cols * cols, 0.0)
  let g0 = Array::make(cols, 0.0)
  for r = 0; r < rows; r = r + 1 {
    let br = b.get(r)
    for j = 0; j < cols; j = j + 1 {
      let arj = a.get(r, j)
      if arj == 0.0 {
        continue
      }
      g0[j] += arj * br
      for k = j; k < cols; k = k + 1 {
        let ark = a.get(r, k)
        if ark != 0.0 {
          h[j * cols + k] += arj * ark
        }
      }
    }
  }
  for j = 0; j < cols; j = j + 1 {
    for k = 0; k < j; k = k + 1 {
      h[j * cols + k] = h[k * cols + j]
    }
  }
  let mut g_scale = 1.0
  for j = 0; j < cols; j = j + 1 {
    let ag = g0[j].abs()
    if ag > g_scale {
      g_scale = ag
    }
  }
  let tol = 1.0e-10 * g_scale
  let passive = Array::make(cols, false)
  passive[0] = true
  let x = Array::make(cols, 0.0)
  if h[0] > 1.0e-18 {
    x[0] = g0[0] / h[0]
  }
  let max_outer = 6 * cols
  for _outer = 0; _outer < max_outer; _outer = _outer + 1 {
    // Negative gradient w = g0 - H * x for active-set variables j >= 1
    let mut best_j = -1
    let mut best_w = tol
    for j = 1; j < cols; j = j + 1 {
      if passive[j] {
        continue
      }
      let mut hx = 0.0
      for k = 0; k < cols; k = k + 1 {
        if passive[k] {
          hx += h[j * cols + k] * x[k]
        }
      }
      let wj = g0[j] - hx
      if wj > best_w {
        best_w = wj
        best_j = j
      }
    }
    if best_j < 0 {
      break
    }
    passive[best_j] = true
    let max_inner = 6 * cols
    for _inner = 0; _inner < max_inner; _inner = _inner + 1 {
      let p_idx : Array[Int32] = []
      for j = 0; j < cols; j = j + 1 {
        if passive[j] {
          p_idx.push(j)
        }
      }
      let np = p_idx.length()
      let h_sub = Array::make(np * np, 0.0)
      let g_sub = Array::make(np, 0.0)
      for ii = 0; ii < np; ii = ii + 1 {
        let ji = p_idx[ii]
        g_sub[ii] = g0[ji]
        for jj = 0; jj < np; jj = jj + 1 {
          h_sub[ii * np + jj] = h[ji * cols + p_idx[jj]]
        }
      }
      let s_sub = match solve_spd_cholesky(h_sub, g_sub, np) {
        Some(sol) => sol
        None => raise FitFailed("DRT NNLS Cholesky subproblem failed")
      }
      let s = Array::make(cols, 0.0)
      for ii = 0; ii < np; ii = ii + 1 {
        s[p_idx[ii]] = s_sub[ii]
      }
      let mut all_pos = true
      for ii = 0; ii < np; ii = ii + 1 {
        let j = p_idx[ii]
        if j > 0 && s[j] <= 0.0 {
          all_pos = false
          break
        }
      }
      if all_pos {
        for j = 0; j < cols; j = j + 1 {
          x[j] = s[j]
        }
        break
      }
      // Compute maximum feasible step alpha in [0, 1] along x -> s
      let mut alpha = 1.0
      for ii = 0; ii < np; ii = ii + 1 {
        let j = p_idx[ii]
        if j > 0 && s[j] <= 0.0 {
          let denom = x[j] - s[j]
          if denom > 1.0e-18 {
            let ratio = x[j] / denom
            if ratio < alpha {
              alpha = ratio
            }
          } else {
            alpha = 0.0
          }
        }
      }
      for j = 0; j < cols; j = j + 1 {
        x[j] = x[j] + alpha * (s[j] - x[j])
      }
      let mut dropped = false
      for ii = 0; ii < np; ii = ii + 1 {
        let j = p_idx[ii]
        if j > 0 && x[j] <= 1.0e-14 {
          x[j] = 0.0
          passive[j] = false
          dropped = true
        }
      }
      if !dropped {
        // Numerical guard against zero-progress cycling
        for ii = 0; ii < np; ii = ii + 1 {
          let j = p_idx[ii]
          if j > 0 && s[j] <= 0.0 {
            x[j] = 0.0
            passive[j] = false
          }
        }
        break
      }
    }
  }
  for j = 1; j < cols; j = j + 1 {
    if x[j] < 0.0 {
      x[j] = 0.0
    }
  }
  x
}

///|
/// Result of Distribution of Relaxation Times (DRT) inversion.
#derive(Debug)
pub(all) struct DrtResult {
  tau_s : Array[Double]
  freq_hz : Array[Double]
  gamma : Array[Double]
  r_inf : Double
  z_calc : EisSpectrum
}

///|
/// Computes the non-negative Distribution of Relaxation Times (DRT) by solving the
/// Tikhonov-regularized Fredholm integral equation:
/// `Z(w) = R_inf + integral gamma(ln tau) / (1 + i * w * tau) d(ln tau)`
/// subject to `gamma(ln tau) >= 0` (via Lawson-Hanson active-set NNLS) with a
/// 2nd-order finite-difference smoothness penalty.
pub fn compute_drt(
  spec : EisSpectrum,
  lambda_reg~ : Double = 1.0e-2,
  num_tau~ : Int32 = 60,
) -> DrtResult raise EisError {
  if num_tau < 4 {
    raise InvalidCircuit("num_tau must be >= 4")
  }
  if lambda_reg <= 0.0 || lambda_reg.is_nan() || lambda_reg.is_inf() {
    raise InvalidCircuit("lambda_reg must be positive and finite")
  }
  let n = spec.length()
  let (f_min, f_max) = freq_extrema(spec.freq_hz)
  let w_min = TWO_PI * f_min
  let w_max = TWO_PI * f_max
  let tau_min = 1.0 / w_max
  let tau_max = 1.0 / w_min
  let ln_lo = @math.ln(tau_min)
  let ln_hi = @math.ln(tau_max)
  let d_ln_tau = (ln_hi - ln_lo) / (num_tau - 1).to_double()
  let tau_s = Array::makei(num_tau, fn(j) {
    @math.exp(ln_lo + j.to_double() * d_ln_tau)
  })
  let drt_freq_hz = Array::makei(num_tau, fn(j) { 1.0 / (TWO_PI * tau_s[j]) })
  let quad_w = Array::makei(num_tau, fn(j) {
    if j == 0 || j == num_tau - 1 {
      0.5 * d_ln_tau
    } else {
      d_ln_tau
    }
  })
  let cols = num_tau + 1
  // 2*n data rows + (num_tau - 2) 2nd-order smoothness rows + 2 boundary damping rows
  let n_smooth = num_tau - 2
  let rows = 2 * n + n_smooth + 2
  let a = @linalg.Matrix::zeros(rows, cols)
  let b = @linalg.Vector::zeros(rows)
  for i = 0; i < n; i = i + 1 {
    let w = TWO_PI * spec.freq_hz[i]
    a.set(i, 0, 1.0)
    b.set(i, spec.z_re[i])
    a.set(n + i, 0, 0.0)
    b.set(n + i, spec.z_im[i])
    for j = 0; j < num_tau; j = j + 1 {
      let wt = w * tau_s[j]
      let denom = 1.0 + wt * wt
      let qj = quad_w[j]
      a.set(i, j + 1, qj / denom)
      a.set(n + i, j + 1, -qj * wt / denom)
    }
  }
  let sqrt_lam = lambda_reg.sqrt()
  for j = 0; j < n_smooth; j = j + 1 {
    let row = 2 * n + j
    a.set(row, j + 1, sqrt_lam)
    a.set(row, j + 2, -2.0 * sqrt_lam)
    a.set(row, j + 3, sqrt_lam)
    b.set(row, 0.0)
  }
  // Gentle boundary damping at tau_min and tau_max suppresses edge oscillation and guarantees full rank.
  let edge_w = 0.1 * sqrt_lam
  a.set(2 * n + n_smooth, 1, edge_w)
  a.set(2 * n + n_smooth + 1, num_tau, edge_w)
  let x = nnls_free_first(a, b)
  let r_inf = x[0]
  let gamma = Array::makei(num_tau, fn(j) { x[j + 1] })
  let z_calc_re = Array::make(n, 0.0)
  let z_calc_im = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let w = TWO_PI * spec.freq_hz[i]
    let mut zr = r_inf
    let mut zi = 0.0
    for j = 0; j < num_tau; j = j + 1 {
      let wt = w * tau_s[j]
      let denom = 1.0 + wt * wt
      let qg = quad_w[j] * gamma[j]
      zr += qg / denom
      zi -= qg * wt / denom
    }
    z_calc_re[i] = zr
    z_calc_im[i] = zi
  }
  let z_calc = EisSpectrum::new(spec.freq_hz, z_calc_re, z_calc_im)
  { tau_s, freq_hz: drt_freq_hz, gamma, r_inf, z_calc, }
}
