///|
/// Powder XRD microstructure analysis:
/// - Scherrer crystallite size estimation (with Gaussian/Lorentzian/Halder-Wagner instrumental correction)
/// - Williamson-Hall (UDM) crystallite size and microstrain separation (`beta * cos(theta) = K*lambda/D + 4*eps*sin(theta)`)
/// - Thompson-Cox-Hastings (TCH-pV) physical crystallite size and microstrain extraction.

///|
/// Method used to subtract instrumental broadening `beta_inst` from observed FWHM `beta_obs`.
#derive(Eq, Debug)
pub(all) enum BroadeningSubtraction {
  /// Gaussian quadrature: `beta_sample = sqrt(max(beta_obs^2 - beta_inst^2, 0))`
  Gaussian
  /// Lorentzian linear: `beta_sample = max(beta_obs - beta_inst, 0)`
  Lorentzian
  /// Halder-Wagner / Voigt approximation: `beta_sample = beta_obs - beta_inst^2 / beta_obs`
  VoigtApprox
}

///|
/// Observed peak width entry for Scherrer or Williamson-Hall analysis.
#derive(Debug)
pub struct PeakWidthInput {
  two_theta_deg : Double
  fwhm_obs_deg : Double
  fwhm_inst_deg : Double
  hkl_label : String
}

///|
pub fn PeakWidthInput::new(
  two_theta_deg : Double,
  fwhm_obs_deg : Double,
  fwhm_inst_deg~ : Double = 0.0,
  hkl_label~ : String = "",
) -> PeakWidthInput {
  { two_theta_deg, fwhm_obs_deg, fwhm_inst_deg, hkl_label, }
}

///|
/// Single data point on a Williamson-Hall plot `(x = 4 sin theta, y = beta_sample cos theta)`.
#derive(Debug)
pub struct WilliamsonHallPoint {
  x_4sin_theta : Double
  y_beta_cos_theta : Double
  two_theta_deg : Double
  beta_sample_deg : Double
  hkl_label : String
}

///|
/// Result of a Williamson-Hall (Uniform Deformation Model) linear analysis.
#derive(Debug)
pub struct WilliamsonHallResult {
  /// Volume-weighted crystallite size `D` in nanometers (nm).
  /// When `intercept <= 0` (no measurable size broadening or unphysical negative intercept),
  /// `size_valid` is `false` and `crystallite_size_nm` is `0.0` (finite sentinel for downstream formatters).
  crystallite_size_nm : Double
  /// `true` when the linear regression intercept is strictly positive and `crystallite_size_nm` is physically valid.
  size_valid : Bool
  /// Dimensionless microstrain `epsilon` (e.g. `0.002` = 0.2%).
  microstrain : Double
  /// Microstrain in percent (`microstrain * 100`).
  microstrain_pct : Double
  /// Linear regression intercept `K * lambda / D` (radians).
  intercept : Double
  /// Linear regression slope `epsilon`.
  slope : Double
  /// Coefficient of determination `R^2`.
  r_squared : Double
  points : Array[WilliamsonHallPoint]
  /// Fitted regression line y-values corresponding to `points`.
  fit_y : Array[Double]
}

///|
/// Instrumental-broadening corrected sample FWHM (in degrees).
pub fn correct_instrumental_fwhm(
  fwhm_obs_deg : Double,
  fwhm_inst_deg : Double,
  mode~ : BroadeningSubtraction = Gaussian,
) -> Double {
  if fwhm_obs_deg <= 0.0 {
    return 0.0
  }
  if fwhm_inst_deg <= 0.0 {
    return fwhm_obs_deg
  }
  match mode {
    Gaussian => {
      let diff = fwhm_obs_deg * fwhm_obs_deg - fwhm_inst_deg * fwhm_inst_deg
      if diff > 0.0 {
        diff.sqrt()
      } else {
        0.0
      }
    }
    Lorentzian => {
      let diff = fwhm_obs_deg - fwhm_inst_deg
      if diff > 0.0 {
        diff
      } else {
        0.0
      }
    }
    VoigtApprox => {
      let val = fwhm_obs_deg - fwhm_inst_deg * fwhm_inst_deg / fwhm_obs_deg
      if val > 0.0 {
        val
      } else {
        0.0
      }
    }
  }
}

///|
/// Computes the Scherrer crystallite size `D` in nanometers (nm):
/// `D_angstrom = K * lambda / (beta_rad * cos(theta))`, `D_nm = D_angstrom / 10`.
/// Default shape factor `k_shape = 0.9`.
pub fn scherrer_size_nm(
  two_theta_deg : Double,
  fwhm_obs_deg : Double,
  wavelength_angstrom : Double,
  fwhm_inst_deg~ : Double = 0.0,
  k_shape~ : Double = 0.9,
  subtraction~ : BroadeningSubtraction = Gaussian,
) -> Double raise XrdError {
  if wavelength_angstrom <= 0.0 {
    raise InvalidRadiation("wavelength must be positive")
  }
  let beta_deg = correct_instrumental_fwhm(
    fwhm_obs_deg,
    fwhm_inst_deg,
    mode=subtraction,
  )
  if beta_deg <= 1.0e-9 {
    raise InvalidProfile("corrected sample FWHM must be strictly positive")
  }
  let theta_rad = @units.deg_to_rad(0.5 * two_theta_deg)
  let cos_t = @math.cos(theta_rad)
  if cos_t <= 1.0e-6 {
    raise InvalidRange("two_theta too close to 180 degrees")
  }
  let beta_rad = @units.deg_to_rad(beta_deg)
  let d_ang = k_shape * wavelength_angstrom / (beta_rad * cos_t)
  d_ang * 0.1
}

///|
/// Performs Williamson-Hall Uniform Deformation Model (UDM) analysis across multiple peaks:
/// `beta_sample(rad) * cos(theta) = K * lambda / D + 4 * epsilon * sin(theta)`.
pub fn williamson_hall_analysis(
  peaks : Array[PeakWidthInput],
  wavelength_angstrom : Double,
  k_shape~ : Double = 0.9,
  subtraction~ : BroadeningSubtraction = Gaussian,
) -> WilliamsonHallResult raise XrdError {
  if peaks.length() < 2 {
    raise InvalidRange("Williamson-Hall analysis requires at least 2 peaks")
  }
  if wavelength_angstrom <= 0.0 {
    raise InvalidRadiation("wavelength must be positive")
  }
  let pts : Array[WilliamsonHallPoint] = []
  for pk in peaks {
    let beta_deg = correct_instrumental_fwhm(
      pk.fwhm_obs_deg,
      pk.fwhm_inst_deg,
      mode=subtraction,
    )
    let theta_rad = @units.deg_to_rad(0.5 * pk.two_theta_deg)
    let x = 4.0 * @math.sin(theta_rad)
    let y = @units.deg_to_rad(beta_deg) * @math.cos(theta_rad)
    pts.push({
      x_4sin_theta: x,
      y_beta_cos_theta: y,
      two_theta_deg: pk.two_theta_deg,
      beta_sample_deg: beta_deg,
      hkl_label: pk.hkl_label,
    })
  }
  let n = pts.length().to_double()
  let mut sx = 0.0
  let mut sy = 0.0
  for p in pts {
    sx += p.x_4sin_theta
    sy += p.y_beta_cos_theta
  }
  let mx = sx / n
  let my = sy / n
  let mut sxx = 0.0
  let mut sxy = 0.0
  let mut syy = 0.0
  for p in pts {
    let dx = p.x_4sin_theta - mx
    let dy = p.y_beta_cos_theta - my
    sxx += dx * dx
    sxy += dx * dy
    syy += dy * dy
  }
  if sxx <= 1.0e-18 {
    raise InvalidRange("Williamson-Hall peaks have identical 2theta values")
  }
  let slope = sxy / sxx
  let intercept = my - slope * mx
  let fit_y : Array[Double] = []
  let mut ss_res = 0.0
  for p in pts {
    let fy = intercept + slope * p.x_4sin_theta
    fit_y.push(fy)
    let r = p.y_beta_cos_theta - fy
    ss_res += r * r
  }
  let r_squared = if syy > 1.0e-18 { 1.0 - ss_res / syy } else { 1.0 }
  let size_valid = intercept > 1.0e-12
  let size_nm = if size_valid {
    k_shape * wavelength_angstrom / intercept * 0.1
  } else {
    0.0
  }
  {
    crystallite_size_nm: size_nm,
    size_valid,
    microstrain: slope,
    microstrain_pct: slope * 100.0,
    intercept,
    slope,
    r_squared,
    points: pts,
    fit_y,
  }
}

///|
/// Microstructure parameters extracted from a Thompson-Cox-Hastings (TCH-pV) or Caglioti profile.
#derive(Debug)
pub struct ProfileMicrostructure {
  /// Gaussian RMS microstrain `epsilon_G = (pi / 180) * sqrt(max(U - U_inst, 0)) / (4 * sqrt(2 ln 2))` (%).
  gaussian_strain_pct : Double
  /// Effective crystallite size estimated from size-only broadening (`W - W_inst` and TCH Lorentzian `Y / cos(theta)`) at `ref_2theta` (nm).
  apparent_size_nm : Double
}

///|
/// Estimates Gaussian RMS microstrain (%) and apparent crystallite size (nm) from refined
/// Caglioti/TCH profile parameters `(U, W, Y)` relative to instrumental `(u_inst, w_inst)`,
/// separating size broadening from strain broadening (`U`, `X`).
pub fn microstructure_from_profile(
  profile : ProfileParams,
  wavelength_angstrom : Double,
  u_inst~ : Double = 0.0,
  w_inst~ : Double = 0.0,
  ref_two_theta_deg~ : Double = 30.0,
  k_shape~ : Double = 0.9,
) -> ProfileMicrostructure raise XrdError {
  let du = if profile.u > u_inst { profile.u - u_inst } else { 0.0 }
  // H_G,strain(rad) = sqrt(U - U_inst) * (pi/180) * tan(theta) = 4 * sqrt(2 ln 2) * eps_G * tan(theta)
  let eps_g = @units.deg_to_rad(du.sqrt()) /
    (4.0 * (2.0 * @numeric.LN_2).sqrt())
  let dw = if profile.w > w_inst { profile.w - w_inst } else { 0.0 }
  let hg_size = dw.sqrt()
  let beta_size_deg = match profile.model {
    ThompsonCoxHastings => {
      let cos_t = @math.cos(@units.deg_to_rad(0.5 * ref_two_theta_deg))
      let hl_size = if profile.eta1 > 0.0 && cos_t > 1.0e-6 {
        profile.eta1 / cos_t
      } else {
        0.0
      }
      if hg_size > 0.0 || hl_size > 0.0 {
        tch_fwhm_eta(hg_size, hl_size).0
      } else {
        0.0
      }
    }
    PseudoVoigt => hg_size
  }
  let size_nm = scherrer_size_nm(
    ref_two_theta_deg,
    beta_size_deg,
    wavelength_angstrom,
    fwhm_inst_deg=0.0,
    k_shape~,
  )
  { gaussian_strain_pct: eps_g * 100.0, apparent_size_nm: size_nm, }
}
