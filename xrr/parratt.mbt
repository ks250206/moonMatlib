///|
/// Parratt (1954) Recursive X-ray & Neutron Reflectometry (XRR / NRR) engine
/// with Névot-Croce (1980) interfacial roughness, SLD depth profiling,
/// crystal-structure SLD calculation, and Levenberg-Marquardt multilayer fitting.

///|
const PI : Double = 3.14159265358979323846

///|
const DEG_TO_RAD : Double = 0.017453292519943295

///|
const RAD_TO_DEG : Double = 57.29577951308232

///|
/// Classical electron radius r_e in Angstrom (2.8179403262e-5 A).
const CLASSICAL_ELECTRON_RADIUS_A : Double = 2.8179403262e-5

///|
/// Cu Ka1 wavelength in Angstrom.
pub const CU_KA1_ANGSTROM : Double = 1.540598

///|
/// Errors raised by reflectometry simulation and fitting.
#derive(Eq, Debug)
pub(all) suberror XrrError {
  InvalidLayer(String)
  InvalidRange(String)
  FitFailed(String)
}

///|
/// Probe radiation type for reflectometry.
#derive(Eq, Debug)
pub(all) enum ReflectivityProbe {
  /// Monochromatic X-rays with wavelength in Angstrom (e.g. `XRay(1.540598)` for Cu Ka1).
  XRay(Double)
  /// Thermal / cold neutrons.
  Neutron
}

///|
/// Convenience constructor for Cu Ka1 (1.540598 A) X-ray reflectometry.
pub fn ReflectivityProbe::cu_ka1() -> ReflectivityProbe {
  XRay(CU_KA1_ANGSTROM)
}

///|
/// Returns wavelength in Angstrom for X-ray probes, or `None` for neutrons.
pub fn ReflectivityProbe::wavelength_angstrom(
  self : ReflectivityProbe,
) -> Double? {
  match self {
    XRay(lambda) => Some(lambda)
    Neutron => None
  }
}

///|
/// A single layer (or semi-infinite ambient / substrate medium) in a stratified optical stack.
///
/// SLD values are expressed in standard reflectometry units of `10^-6 A^-2`.
/// `roughness_angstrom` is the Névot-Croce Gaussian rms roughness `sigma` (in Angstrom)
/// at the **top** interface of this layer (the interface between the layer above and this layer).
#derive(Eq, Debug)
pub struct Layer {
  name : String
  thickness_angstrom : Double
  sld_real : Double
  sld_imag : Double
  roughness_angstrom : Double
}

///|
/// Creates a validated optical layer.
pub fn Layer::new(
  name : String,
  thickness_angstrom : Double,
  sld_real : Double,
  sld_imag~ : Double = 0.0,
  roughness_angstrom~ : Double = 0.0,
) -> Layer raise XrrError {
  if thickness_angstrom < 0.0 ||
    thickness_angstrom.is_nan() ||
    thickness_angstrom.is_inf() {
    raise InvalidLayer(
      "layer '\{name}': thickness must be finite and non-negative",
    )
  }
  if sld_real.is_nan() || sld_real.is_inf() {
    raise InvalidLayer("layer '\{name}': sld_real must be finite")
  }
  if sld_imag < 0.0 || sld_imag.is_nan() || sld_imag.is_inf() {
    raise InvalidLayer(
      "layer '\{name}': sld_imag must be finite and non-negative",
    )
  }
  if roughness_angstrom < 0.0 ||
    roughness_angstrom.is_nan() ||
    roughness_angstrom.is_inf() {
    raise InvalidLayer(
      "layer '\{name}': roughness must be finite and non-negative",
    )
  }
  { name, thickness_angstrom, sld_real, sld_imag, roughness_angstrom, }
}

///|
/// Creates a semi-infinite air / vacuum ambient medium (`sld = 0`).
pub fn Layer::vacuum(name~ : String = "Air") -> Layer {
  {
    name,
    thickness_angstrom: 0.0,
    sld_real: 0.0,
    sld_imag: 0.0,
    roughness_angstrom: 0.0,
  }
}

///|
/// Creates a semi-infinite substrate medium (`thickness_angstrom = 0`).
pub fn Layer::substrate(
  name : String,
  sld_real : Double,
  sld_imag~ : Double = 0.0,
  roughness_angstrom~ : Double = 0.0,
) -> Layer raise XrrError {
  Layer::new(name, 0.0, sld_real, sld_imag~, roughness_angstrom~)
}

///|
/// Constructs a `Layer` from X-ray optical constants `(delta, beta)` where `n = 1 - delta + i*beta`,
/// using `sld_real = 2*pi*delta / lambda^2 * 1e6` and `sld_imag = 2*pi*beta / lambda^2 * 1e6` (in `10^-6 A^-2`).
pub fn Layer::from_optical_constants(
  name : String,
  thickness_angstrom : Double,
  delta : Double,
  beta : Double,
  wavelength_angstrom : Double,
  roughness_angstrom~ : Double = 0.0,
) -> Layer raise XrrError {
  if wavelength_angstrom <= 0.0 ||
    wavelength_angstrom.is_nan() ||
    wavelength_angstrom.is_inf() {
    raise InvalidRange("wavelength must be positive and finite")
  }
  if delta.is_nan() || delta.is_inf() || beta.is_nan() || beta.is_inf() {
    raise InvalidLayer("optical constants delta and beta must be finite")
  }
  if beta < 0.0 {
    raise InvalidLayer("optical absorption constant beta must be non-negative")
  }
  let factor = 2.0 * PI / (wavelength_angstrom * wavelength_angstrom) * 1.0e6
  Layer::new(
    name,
    thickness_angstrom,
    delta * factor,
    sld_imag=beta * factor,
    roughness_angstrom~,
  )
}

///|
/// Constructs a `Layer` directly from a `@crystal.CrystalStructure` for the given probe.
pub fn Layer::from_structure(
  name : String,
  thickness_angstrom : Double,
  structure : @crystal.CrystalStructure,
  probe : ReflectivityProbe,
  roughness_angstrom~ : Double = 0.0,
) -> Layer raise XrrError {
  match probe {
    Neutron => {
      let sld_re = neutron_sld_from_structure(structure)
      Layer::new(name, thickness_angstrom, sld_re, roughness_angstrom~)
    }
    XRay(wavelength) => {
      let (sld_re, sld_im) = xray_sld_from_structure(structure, wavelength)
      Layer::new(
        name,
        thickness_angstrom,
        sld_re,
        sld_imag=sld_im,
        roughness_angstrom~,
      )
    }
  }
}

///|
/// Looks up the NIST coherent neutron scattering length `b_c` (in fm = 10^-15 m)
/// for common elements (Sears 1992, Neutron News 3, 26-37).
pub fn lookup_neutron_scattering_length_fm(symbol : String) -> Double? {
  match symbol {
    "H" => Some(-3.7390)
    "D" | "2H" => Some(6.671)
    "B" => Some(5.30)
    "C" => Some(6.6460)
    "N" => Some(9.36)
    "O" => Some(5.803)
    "F" => Some(5.654)
    "Na" => Some(3.63)
    "Mg" => Some(5.375)
    "Al" => Some(3.449)
    "Si" => Some(4.1491)
    "P" => Some(5.13)
    "S" => Some(2.847)
    "Cl" => Some(9.5770)
    "K" => Some(3.67)
    "Ca" => Some(4.70)
    "Ti" => Some(-3.438)
    "V" => Some(-0.3824)
    "Cr" => Some(3.635)
    "Mn" => Some(-3.73)
    "Fe" => Some(9.45)
    "Co" => Some(2.49)
    "Ni" => Some(10.3)
    "Cu" => Some(7.718)
    "Zn" => Some(5.680)
    "Ga" => Some(7.288)
    "Ge" => Some(8.185)
    "Sr" => Some(7.02)
    "Y" => Some(7.75)
    "Zr" => Some(7.16)
    "Nb" => Some(7.054)
    "Mo" => Some(6.715)
    "Pd" => Some(5.91)
    "Ag" => Some(5.922)
    "In" => Some(4.065)
    "Sn" => Some(6.225)
    "Ba" => Some(5.07)
    "La" => Some(8.24)
    "Hf" => Some(7.77)
    "Ta" => Some(6.91)
    "W" => Some(4.86)
    "Pt" => Some(9.60)
    "Au" => Some(7.63)
    "Pb" => Some(9.405)
    "Bi" => Some(8.532)
    _ => None
  }
}

///|
/// Computes the coherent neutron scattering length density (in `10^-6 A^-2`) of a crystal structure:
/// `SLD = (10 / V_cell) * sum_i (n_i * b_{c,i}[fm])`.
pub fn neutron_sld_from_structure(
  structure : @crystal.CrystalStructure,
) -> Double raise XrrError {
  let vol = structure.lattice.volume
  if vol <= 0.0 || vol.is_nan() || vol.is_inf() {
    raise InvalidLayer("crystal structure has invalid unit-cell volume")
  }
  let comp = structure.unit_cell_composition()
  let mut sum_bc = 0.0
  for sym, count in comp {
    match lookup_neutron_scattering_length_fm(sym) {
      Some(bc) => sum_bc += count * bc
      None =>
        raise InvalidLayer(
          "no built-in neutron coherent scattering length for element '\{sym}'",
        )
    }
  }
  // b_c [fm] = b_c * 1e-5 [A]; dividing by V [A^3] gives 1e-5 A^-2 = 10 * 1e-6 A^-2
  10.0 * sum_bc / vol
}

///|
/// Tabulated anomalous X-ray scattering corrections `(f', f'')` at Cu Ka1 (1.540598 A)
/// (Sasaki / Henke / NIST tables) for common thin-film elements.
fn lookup_cuka_anomalous(symbol : String) -> (Double, Double) {
  match symbol {
    "H" | "D" => (0.0, 0.0)
    "C" => (0.018, 0.009)
    "N" => (0.031, 0.018)
    "O" => (0.049, 0.032)
    "F" => (0.073, 0.053)
    "Al" => (0.213, 0.246)
    "Si" => (0.254, 0.330)
    "Ti" => (0.219, 1.807)
    "Cr" => (-0.164, 2.444)
    "Mn" => (-0.530, 2.805)
    "Fe" => (-1.134, 3.197)
    "Co" => (-2.365, 3.614)
    "Ni" => (-3.003, 0.509)
    "Cu" => (-1.965, 0.589)
    "Zn" => (-1.549, 0.678)
    "Sr" => (-0.542, 1.662)
    "Zr" => (-0.341, 2.025)
    "Ag" => (-0.066, 4.282)
    "Sn" => (-0.619, 5.512)
    "Ba" => (-0.606, 8.524)
    "La" => (-0.517, 9.152)
    "Pt" => (-4.557, 6.926)
    "Au" => (-4.640, 7.288)
    "Pb" => (-4.287, 8.516)
    _ => (0.0, 0.0)
  }
}

///|
/// Computes the X-ray scattering length density `(sld_real, sld_imag)` (in `10^-6 A^-2`)
/// of a crystal structure at `wavelength_angstrom`.
///
/// Uses `SLD_real = r_e * sum_i n_i*(Z_i + f'_i) / V * 1e6` and
/// `SLD_imag = r_e * sum_i n_i*f''_i / V * 1e6`.
/// For Cu Ka wavelengths (`1.50 .. 1.58 A`), built-in anomalous dispersion corrections `(f', f'')`
/// are applied; for other wavelengths, Thomson scattering `(f' = 0, f'' = 0)` is used.
pub fn xray_sld_from_structure(
  structure : @crystal.CrystalStructure,
  wavelength_angstrom : Double,
) -> (Double, Double) raise XrrError {
  if wavelength_angstrom <= 0.0 ||
    wavelength_angstrom.is_nan() ||
    wavelength_angstrom.is_inf() {
    raise InvalidRange("wavelength must be positive and finite")
  }
  let vol = structure.lattice.volume
  if vol <= 0.0 || vol.is_nan() || vol.is_inf() {
    raise InvalidLayer("crystal structure has invalid unit-cell volume")
  }
  let use_cuka = (wavelength_angstrom - CU_KA1_ANGSTROM).abs() <= 0.04
  let sites = structure.expanded_sites()
  let mut sum_re = 0.0
  let mut sum_im = 0.0
  for s in sites {
    for o in s.occupancies {
      let z = o.species.element.z.to_double()
      let (fp, fpp) = if use_cuka {
        lookup_cuka_anomalous(o.species.element.symbol)
      } else {
        (0.0, 0.0)
      }
      sum_re += o.occupancy * (z + fp)
      sum_im += o.occupancy * fpp
    }
  }
  let scale = CLASSICAL_ELECTRON_RADIUS_A * 1.0e6 / vol
  (sum_re * scale, sum_im * scale)
}

///|
/// Converts scattering angle `2*theta` (degrees) to momentum transfer `q_z = 4*pi*sin(theta)/lambda` (A^-1).
pub fn two_theta_to_qz(
  two_theta_deg : Double,
  wavelength_angstrom : Double,
) -> Double raise XrrError {
  if wavelength_angstrom <= 0.0 ||
    wavelength_angstrom.is_nan() ||
    wavelength_angstrom.is_inf() {
    raise InvalidRange("wavelength must be positive and finite")
  }
  if two_theta_deg.is_nan() || two_theta_deg.is_inf() {
    raise InvalidRange("two_theta_deg must be finite")
  }
  let theta_rad = 0.5 * two_theta_deg * DEG_TO_RAD
  4.0 * PI * @math.sin(theta_rad) / wavelength_angstrom
}

///|
/// Converts momentum transfer `q_z` (A^-1) to scattering angle `2*theta` (degrees).
pub fn qz_to_two_theta(
  qz : Double,
  wavelength_angstrom : Double,
) -> Double raise XrrError {
  if wavelength_angstrom <= 0.0 ||
    wavelength_angstrom.is_nan() ||
    wavelength_angstrom.is_inf() {
    raise InvalidRange("wavelength must be positive and finite")
  }
  if qz.is_nan() || qz.is_inf() {
    raise InvalidRange("qz must be finite")
  }
  let sin_theta = qz * wavelength_angstrom / (4.0 * PI)
  if sin_theta < -1.0 || sin_theta > 1.0 {
    raise InvalidRange(
      "qz = \{qz} exceeds maximum accessible 4*pi/lambda for wavelength \{wavelength_angstrom}",
    )
  }
  2.0 * @math.asin(sin_theta) * RAD_TO_DEG
}

///|
/// Critical momentum transfer `q_c = sqrt(16 * pi * max(sld_real - ambient_sld_real, 0) * 1e-6)` (A^-1).
pub fn critical_qz(
  sld_real : Double,
  ambient_sld_real~ : Double = 0.0,
) -> Double {
  let delta_sld = sld_real - ambient_sld_real
  if delta_sld <= 0.0 {
    0.0
  } else {
    (16.0 * PI * delta_sld * 1.0e-6).sqrt()
  }
}

///|
/// Critical incidence angle `theta_c` (degrees) for a given SLD (in `10^-6 A^-2`) and wavelength (A).
pub fn critical_angle_deg(
  sld_real : Double,
  wavelength_angstrom : Double,
  ambient_sld_real~ : Double = 0.0,
) -> Double raise XrrError {
  let qc = critical_qz(sld_real, ambient_sld_real~)
  0.5 * qz_to_two_theta(qc, wavelength_angstrom)
}

///|
/// Generates a uniform `q_z` grid of `n_points` points from `qz_min` to `qz_max` (inclusive).
pub fn qz_grid(
  qz_min : Double,
  qz_max : Double,
  n_points : Int32,
) -> Array[Double] raise XrrError {
  if n_points < 2 {
    raise InvalidRange("n_points must be at least 2")
  }
  if qz_min < 0.0 ||
    qz_max <= qz_min ||
    qz_min.is_nan() ||
    qz_max.is_nan() ||
    qz_max.is_inf() {
    raise InvalidRange("require 0 <= qz_min < qz_max")
  }
  let step = (qz_max - qz_min) / (n_points - 1).to_double()
  Array::makei(n_points, fn(i) { qz_min + i.to_double() * step })
}

// ---------------------------------------------------------------------------
// Internal exact complex arithmetic for Parratt recursion
// ---------------------------------------------------------------------------

///|
priv struct Complex {
  re : Double
  im : Double
}

///|
fn c_add(a : Complex, b : Complex) -> Complex {
  { re: a.re + b.re, im: a.im + b.im, }
}

///|
fn c_sub(a : Complex, b : Complex) -> Complex {
  { re: a.re - b.re, im: a.im - b.im, }
}

///|
fn c_mul(a : Complex, b : Complex) -> Complex {
  { re: a.re * b.re - a.im * b.im, im: a.re * b.im + a.im * b.re, }
}

///|
fn c_div(a : Complex, b : Complex) -> Complex {
  let denom = b.re * b.re + b.im * b.im
  if denom < 1.0e-300 {
    { re: 0.0, im: 0.0, }
  } else {
    {
      re: (a.re * b.re + a.im * b.im) / denom,
      im: (a.im * b.re - a.re * b.im) / denom,
    }
  }
}

///|
fn c_abs_sq(a : Complex) -> Double {
  a.re * a.re + a.im * a.im
}

///|
fn c_exp(z : Complex) -> Complex {
  // Clamp extreme real part to avoid overflow
  let clamped_re = if z.re > 700.0 {
    700.0
  } else if z.re < -700.0 {
    -700.0
  } else {
    z.re
  }
  let e = @math.exp(clamped_re)
  { re: e * @math.cos(z.im), im: e * @math.sin(z.im), }
}

///|
/// Principal complex square root chosen with `Im(sqrt(z)) >= 0` (and `Re >= 0` when `Im == 0`).
/// Guarantees physical evanescent/absorbing decay into the depth of the sample.
fn c_sqrt_upper(z : Complex) -> Complex {
  let r = (z.re * z.re + z.im * z.im).sqrt()
  if r == 0.0 {
    return { re: 0.0, im: 0.0, }
  }
  let u = (0.5 * (r + z.re).max(0.0)).sqrt()
  let v = (0.5 * (r - z.re).max(0.0)).sqrt()
  if z.im >= 0.0 {
    { re: u, im: v, }
  } else {
    // Flip sign so that Im(sqrt(z)) >= 0
    { re: -u, im: v, }
  }
}

///|
/// Core Parratt (1954) recursion with Névot-Croce (1980) roughness for a single `q_z` value.
/// `media` contains `[ambient, layer_0, ..., layer_{N-1}, substrate]`.
fn parratt_single_qz(qz : Double, media : Array[Layer]) -> Double {
  let m = media.length()
  if m < 2 {
    return 0.0
  }
  let kz0 = 0.5 * qz.max(0.0)
  let kz0_sq = kz0 * kz0
  let rho0 = media[0].sld_real
  let beta0 = media[0].sld_imag
  let four_pi_1e6 = 4.0 * PI * 1.0e-6

  // Compute complex wavevectors k_{z,j} with Im(k_{z,j}) >= 0
  let kz = Array::makei(m, fn(j) {
    if j == 0 {
      { re: kz0, im: 0.0, }
    } else {
      let re_sq = kz0_sq - four_pi_1e6 * (media[j].sld_real - rho0)
      let im_sq = four_pi_1e6 * (media[j].sld_imag - beta0)
      c_sqrt_upper({ re: re_sq, im: im_sq, })
    }
  })

  // Parratt bottom-up recursion starting from substrate (X_{m-1} = 0)
  let mut x_next : Complex = { re: 0.0, im: 0.0, }
  for step = 0; step < m - 1; step = step + 1 {
    let j = m - 2 - step
    let kj = kz[j]
    let kj1 = kz[j + 1]
    let denom = c_add(kj, kj1)
    let r_fresnel = if c_abs_sq(denom) < 1.0e-30 {
      { re: 0.0, im: 0.0, }
    } else {
      c_div(c_sub(kj, kj1), denom)
    }
    // Névot-Croce roughness factor at interface (j, j+1):
    // exp(-2 * k_{z,j} * k_{z,j+1} * sigma_{j+1}^2)
    let sigma = media[j + 1].roughness_angstrom
    let r_j = if sigma > 0.0 {
      let prod = c_mul(kj, kj1)
      let s2 = -2.0 * sigma * sigma
      // Guard unphysical growth if both layers are deeply evanescent
      let exp_re = (s2 * prod.re).min(0.0)
      let exp_im = s2 * prod.im
      c_mul(r_fresnel, c_exp({ re: exp_re, im: exp_im, }))
    } else {
      r_fresnel
    }
    let num = c_add(r_j, x_next)
    let den = c_add({ re: 1.0, im: 0.0, }, c_mul(r_j, x_next))
    let x_bot = c_div(num, den)
    if j == 0 {
      x_next = x_bot
    } else {
      // Phase propagation across layer j thickness d_j:
      // exp(+2 * i * k_{z,j} * d_j) decays as exp(-2 * Im(k_{z,j}) * d_j) <= 1
      let d = media[j].thickness_angstrom
      let phase = c_exp({ re: -2.0 * kj.im * d, im: 2.0 * kj.re * d, })
      x_next = c_mul(phase, x_bot)
    }
  }
  c_abs_sq(x_next)
}

///|
/// Builds the full medium stack `[ambient, ...layers, substrate]` and validates all layers.
fn build_media_stack(
  ambient : Layer,
  layers : Array[Layer],
  substrate : Layer,
) -> Array[Layer] raise XrrError {
  let validate = fn(l : Layer) -> Unit raise XrrError {
    if l.thickness_angstrom < 0.0 ||
      l.thickness_angstrom.is_nan() ||
      l.thickness_angstrom.is_inf() {
      raise InvalidLayer("layer '\{l.name}': invalid thickness")
    }
    if l.sld_real.is_nan() || l.sld_real.is_inf() {
      raise InvalidLayer("layer '\{l.name}': invalid sld_real")
    }
    if l.sld_imag < 0.0 || l.sld_imag.is_nan() || l.sld_imag.is_inf() {
      raise InvalidLayer("layer '\{l.name}': invalid sld_imag")
    }
    if l.roughness_angstrom < 0.0 ||
      l.roughness_angstrom.is_nan() ||
      l.roughness_angstrom.is_inf() {
      raise InvalidLayer("layer '\{l.name}': invalid roughness")
    }
  }
  validate(ambient)
  let stack : Array[Layer] = [ambient]
  for l in layers {
    validate(l)
    stack.push(l)
  }
  validate(substrate)
  stack.push(substrate)
  stack
}

///|
/// Evaluates reflectivity at a single `q_z` with optional Gaussian resolution smearing
/// (`dq_over_q = sigma_q / q_z`).
fn eval_reflectivity_with_resolution(
  qz : Double,
  media : Array[Layer],
  scale : Double,
  background : Double,
  dq_over_q : Double,
) -> Double {
  let r_raw = if dq_over_q <= 0.0 || qz <= 0.0 {
    parratt_single_qz(qz, media)
  } else {
    let sigma_q = dq_over_q * qz
    let half_n = 8
    let span = 3.5
    let mut sum_w = 0.0
    let mut sum_r = 0.0
    for k = -half_n; k <= half_n; k = k + 1 {
      let u = span * k.to_double() / half_n.to_double()
      let q_eval = qz + u * sigma_q
      if q_eval >= 0.0 {
        let w = @math.exp(-0.5 * u * u)
        sum_w += w
        sum_r += w * parratt_single_qz(q_eval, media)
      }
    }
    if sum_w > 0.0 {
      sum_r / sum_w
    } else {
      parratt_single_qz(qz, media)
    }
  }
  scale * r_raw + background
}

///|
/// Computes specular reflectivity `R(q_z) = scale * |R_0(q_z)|^2 + background`
/// at a single `q_z` (in A^-1) using Parratt (1954) recursion with Névot-Croce roughness.
pub fn reflectivity_point(
  qz : Double,
  ambient : Layer,
  layers : Array[Layer],
  substrate : Layer,
  scale~ : Double = 1.0,
  background~ : Double = 0.0,
  dq_over_q~ : Double = 0.0,
) -> Double raise XrrError {
  if qz < 0.0 || qz.is_nan() || qz.is_inf() {
    raise InvalidRange("qz must be finite and non-negative")
  }
  if dq_over_q < 0.0 || dq_over_q.is_nan() || dq_over_q.is_inf() {
    raise InvalidRange("dq_over_q must be finite and non-negative")
  }
  let media = build_media_stack(ambient, layers, substrate)
  eval_reflectivity_with_resolution(qz, media, scale, background, dq_over_q)
}

///|
/// Simulates a specular XRR or NRR curve `R(q_z)` over an array of momentum transfers `qz` (A^-1).
pub fn simulate_reflectivity(
  qz : Array[Double],
  ambient : Layer,
  layers : Array[Layer],
  substrate : Layer,
  scale~ : Double = 1.0,
  background~ : Double = 0.0,
  dq_over_q~ : Double = 0.0,
) -> Array[Double] raise XrrError {
  if qz.is_empty() {
    raise InvalidRange("qz array must not be empty")
  }
  if dq_over_q < 0.0 || dq_over_q.is_nan() || dq_over_q.is_inf() {
    raise InvalidRange("dq_over_q must be finite and non-negative")
  }
  let media = build_media_stack(ambient, layers, substrate)
  let out = Array::make(qz.length(), 0.0)
  for i = 0; i < qz.length(); i = i + 1 {
    let q = qz[i]
    if q < 0.0 || q.is_nan() || q.is_inf() {
      raise InvalidRange("qz[\{i}] must be finite and non-negative")
    }
    out[i] = eval_reflectivity_with_resolution(
      q, media, scale, background, dq_over_q,
    )
  }
  out
}

// ---------------------------------------------------------------------------
// SLD depth profile with smooth erf interfacial transitions
// ---------------------------------------------------------------------------

///|
/// Error function `erf(x)` using Abramowitz & Stegun formula 7.1.26 (max error < 1.5e-7).
fn erf_approx(x : Double) -> Double {
  let sign = if x < 0.0 { -1.0 } else { 1.0 }
  let ax = x.abs()
  let t = 1.0 / (1.0 + 0.3275911 * ax)
  let poly = t *
    (
      0.254829592 +
      t *
      (-0.284496736 + t * (1.421413741 + t * (-1.453152027 + t * 1.061405429)))
    )
  sign * (1.0 - poly * @math.exp(-ax * ax))
}

///|
/// Depth-resolved scattering length density profile across a stratified stack.
/// `z = 0` corresponds to the top interface between ambient and the first layer (or substrate).
#derive(Debug)
pub struct SldProfile {
  z_angstrom : Array[Double]
  sld_real : Array[Double]
  sld_imag : Array[Double]
}

///|
/// Computes the continuous SLD depth profile `rho(z)` using smooth `erf` transitions
/// across rough Névot-Croce interfaces.
pub fn compute_sld_profile(
  ambient : Layer,
  layers : Array[Layer],
  substrate : Layer,
  z_step~ : Double = 1.0,
  z_padding~ : Double = 30.0,
) -> SldProfile raise XrrError {
  if z_step <= 0.0 || z_step.is_nan() || z_step.is_inf() {
    raise InvalidRange("z_step must be positive and finite")
  }
  if z_padding < 0.0 || z_padding.is_nan() || z_padding.is_inf() {
    raise InvalidRange("z_padding must be non-negative and finite")
  }
  let media = build_media_stack(ambient, layers, substrate)
  let n_interfaces = media.length() - 1
  // Interface positions: z_0 = 0 (ambient / media[1]), z_k = sum_{j=1..k} d_j
  let z_if = Array::make(n_interfaces, 0.0)
  let mut acc_z = 0.0
  for k = 0; k < n_interfaces; k = k + 1 {
    z_if[k] = acc_z
    if k + 1 < media.length() - 1 {
      acc_z += media[k + 1].thickness_angstrom
    }
  }
  let first_sigma = media[1].roughness_angstrom
  let last_sigma = media[media.length() - 1].roughness_angstrom
  let z_min = -z_padding.max(4.0 * first_sigma)
  let z_max = acc_z + z_padding.max(4.0 * last_sigma)
  let n_pts = ((z_max - z_min) / z_step).to_int() + 1
  let sqrt2 = 2.0.sqrt()

  let z_arr = Array::make(n_pts, 0.0)
  let re_arr = Array::make(n_pts, 0.0)
  let im_arr = Array::make(n_pts, 0.0)

  for i = 0; i < n_pts; i = i + 1 {
    let z = z_min + i.to_double() * z_step
    z_arr[i] = z
    let mut rho_re = media[0].sld_real
    let mut rho_im = media[0].sld_imag
    for k = 0; k < n_interfaces; k = k + 1 {
      let sigma = media[k + 1].roughness_angstrom
      let step_frac = if sigma <= 1.0e-12 {
        if z < z_if[k] {
          0.0
        } else if z > z_if[k] {
          1.0
        } else {
          0.5
        }
      } else {
        0.5 * (1.0 + erf_approx((z - z_if[k]) / (sqrt2 * sigma)))
      }
      rho_re += (media[k + 1].sld_real - media[k].sld_real) * step_frac
      rho_im += (media[k + 1].sld_imag - media[k].sld_imag) * step_frac
    }
    re_arr[i] = rho_re
    im_arr[i] = rho_im
  }
  { z_angstrom: z_arr, sld_real: re_arr, sld_imag: im_arr, }
}

// ---------------------------------------------------------------------------
// Nonlinear least-squares multilayer reflectometry fitting via curvefit
// ---------------------------------------------------------------------------

///|
/// Result of a Parratt multilayer XRR / NRR fit.
#derive(Debug)
pub struct ReflectivityFitResult {
  layers : Array[Layer]
  substrate : Layer
  scale : Double
  background : Double
  qz : Array[Double]
  r_obs : Array[Double]
  r_calc : Array[Double]
  residuals : Array[Double]
  /// Root-mean-square residual in `log10(R)` decades.
  rms_log_residual : Double
  /// Sum of squared residuals in the fitted space (`log10` or linear).
  cost : Double
  parameter_names : Array[String]
  parameter_values : Array[Double]
  parameter_esds : Array[Double]?
  iterations : Int32
  converged : Bool
}

///|
/// Fits a Parratt multilayer reflectivity model to observed `(qz, r_obs)` data
/// using Levenberg-Marquardt nonlinear least squares (`@curvefit.solve`).
pub fn fit_reflectivity(
  qz : Array[Double],
  r_obs : Array[Double],
  ambient : Layer,
  initial_layers : Array[Layer],
  substrate : Layer,
  scale~ : Double = 1.0,
  background~ : Double = 0.0,
  dq_over_q~ : Double = 0.0,
  refine_thickness~ : Bool = true,
  refine_sld~ : Bool = true,
  refine_roughness~ : Bool = true,
  refine_substrate_roughness~ : Bool = false,
  refine_scale~ : Bool = false,
  refine_background~ : Bool = false,
  log_fit~ : Bool = true,
  max_iterations~ : Int32 = 150,
  max_evaluations~ : Int32 = 5000,
) -> ReflectivityFitResult raise XrrError {
  let n = qz.length()
  if n == 0 || n != r_obs.length() {
    raise InvalidRange("qz and r_obs must be non-empty and have equal length")
  }
  if dq_over_q < 0.0 || dq_over_q.is_nan() || dq_over_q.is_inf() {
    raise InvalidRange("dq_over_q must be finite and non-negative")
  }
  if scale <= 0.0 || scale.is_nan() || scale.is_inf() {
    raise InvalidRange("scale must be positive and finite")
  }
  if background < 0.0 || background.is_nan() || background.is_inf() {
    raise InvalidRange("background must be non-negative and finite")
  }
  let _ = build_media_stack(ambient, initial_layers, substrate)

  let n_layers = initial_layers.length()
  let params : Array[@curvefit.Parameter] = []
  let init_vals : Array[Double] = []
  let init_names : Array[String] = []
  let add_param = fn(
    name : String,
    val : Double,
    lower : Double,
    upper : Double,
    fixed : Bool,
    step_scale : Double,
  ) {
    params.push(
      @curvefit.parameter(name, val, lower~, upper~, fixed~, scale=step_scale),
    )
    init_vals.push(val)
    init_names.push(name)
  }

  // Parameter layout:
  // 0: scale
  // 1: background
  // 2 + 3*i + 0: layer_i thickness
  // 2 + 3*i + 1: layer_i sld_real
  // 2 + 3*i + 2: layer_i roughness
  // 2 + 3*n_layers: substrate roughness
  add_param("scale", scale, 1.0e-4, 10.0, !refine_scale, 0.1)
  add_param(
    "background",
    background,
    0.0,
    0.1,
    !refine_background,
    background.max(1.0e-7),
  )
  for i = 0; i < n_layers; i = i + 1 {
    let l = initial_layers[i]
    let max_d = (l.thickness_angstrom * 10.0).max(20000.0)
    let max_r = (l.roughness_angstrom * 10.0 + 50.0).max(200.0)
    add_param(
      "layer_\{i}_thickness",
      l.thickness_angstrom,
      0.1,
      max_d,
      !refine_thickness,
      (l.thickness_angstrom * 0.1).max(1.0),
    )
    add_param(
      "layer_\{i}_sld_real",
      l.sld_real,
      -50.0,
      300.0,
      !refine_sld,
      (l.sld_real.abs() * 0.1).max(0.5),
    )
    add_param(
      "layer_\{i}_roughness",
      l.roughness_angstrom,
      0.0,
      max_r,
      !refine_roughness,
      (l.roughness_angstrom * 0.2).max(0.5),
    )
  }
  let sub_max_r = (substrate.roughness_angstrom * 10.0 + 50.0).max(200.0)
  add_param(
    "substrate_roughness",
    substrate.roughness_angstrom,
    0.0,
    sub_max_r,
    !refine_substrate_roughness,
    (substrate.roughness_angstrom * 0.2).max(0.5),
  )

  let unpack = fn(p : Array[Double]) -> (Double, Double, Array[Layer], Layer) {
    let sc = p[0]
    let bg = p[1]
    let layers_out = Array::makei(n_layers, fn(i) {
      let base = initial_layers[i]
      let off = 2 + 3 * i
      {
        name: base.name,
        thickness_angstrom: p[off],
        sld_real: p[off + 1],
        sld_imag: base.sld_imag,
        roughness_angstrom: p[off + 2],
      }
    })
    let sub_out : Layer = {
      name: substrate.name,
      thickness_angstrom: 0.0,
      sld_real: substrate.sld_real,
      sld_imag: substrate.sld_imag,
      roughness_angstrom: p[2 + 3 * n_layers],
    }
    (sc, bg, layers_out, sub_out)
  }

  let log_floor = 1.0e-12
  let log10_obs = Array::makei(n, fn(i) { @math.log10(r_obs[i].max(log_floor)) })

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let (sc, bg, lays, sub) = unpack(p)
    let media : Array[Layer] = [ambient]
    for l in lays {
      media.push(l)
    }
    media.push(sub)
    Array::makei(n, fn(i) {
      let rc = eval_reflectivity_with_resolution(
        qz[i],
        media,
        sc,
        bg,
        dq_over_q,
      )
      if log_fit {
        @math.log10(rc.max(log_floor)) - log10_obs[i]
      } else {
        rc - r_obs[i]
      }
    })
  }

  // Check if at least one parameter is free
  let mut has_free = false
  for par in params {
    if !par.fixed {
      has_free = true
      break
    }
  }

  let (final_vals, param_names, param_esds, iterations, converged) = if !has_free {
    (init_vals, init_names, None, 0, true)
  } else {
    let base_opts = @curvefit.default_options()
    let cf_opts : @curvefit.Options = {
      ..base_opts,
      max_iterations,
      max_evaluations,
      gradient_tolerance: 1.0e-8,
      step_tolerance: 1.0e-8,
      cost_tolerance: 1.0e-10,
      difference_step: 1.0e-5,
    }
    match @curvefit.solve(params, residual_fn, options=cf_opts) {
      Ok(r) =>
        (
          r.values,
          r.names,
          r.standard_errors,
          r.iterations,
          r.termination.converged(),
        )
      Err(e) => {
        let msg = match e {
          @curvefit.InvalidParameter(m) => "invalid parameter: \{m}"
          @curvefit.InvalidOptions(m) => "invalid options: \{m}"
          @curvefit.InvalidData(m) => "invalid data: \{m}"
          @curvefit.InvalidResidual(m) => "invalid residual: \{m}"
          @curvefit.InvalidJacobian(m) => "invalid jacobian: \{m}"
        }
        raise FitFailed("curvefit solver error: \{msg}")
      }
    }
  }

  let (final_scale, final_bg, final_layers, final_sub) = unpack(final_vals)
  let final_media : Array[Layer] = [ambient]
  for l in final_layers {
    final_media.push(l)
  }
  final_media.push(final_sub)
  let r_calc = Array::makei(n, fn(i) {
    eval_reflectivity_with_resolution(
      qz[i],
      final_media,
      final_scale,
      final_bg,
      dq_over_q,
    )
  })
  let mut sum_log_sq = 0.0
  let mut cost = 0.0
  let residuals = Array::makei(n, fn(i) {
    let dlog = @math.log10(r_calc[i].max(log_floor)) - log10_obs[i]
    sum_log_sq += dlog * dlog
    let res = if log_fit { dlog } else { r_calc[i] - r_obs[i] }
    cost += res * res
    res
  })
  let rms_log_residual = (sum_log_sq / n.to_double()).sqrt()
  {
    layers: final_layers,
    substrate: final_sub,
    scale: final_scale,
    background: final_bg,
    qz,
    r_obs,
    r_calc,
    residuals,
    rms_log_residual,
    cost,
    parameter_names: param_names,
    parameter_values: final_vals,
    parameter_esds: param_esds,
    iterations,
    converged,
  }
}
