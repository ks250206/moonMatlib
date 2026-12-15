///|
/// High-resolution XRD Reciprocal Space Mapping (RSM) for epitaxial thin films:
/// - `(omega, 2theta) <-> (qx, qz)` reciprocal-space coordinate transforms
/// - 2D regridding from scattered omega-2theta scans (`rsm_from_scans`)
/// - Realistic asymmetric epitaxial RSM simulation with mosaic tilt broadening & crystal truncation rod
/// - 2D peak centroid, FWHM, in-plane `a` / out-of-plane `c` lattice parameter extraction
/// - Epitaxial strain (`eps_xx`, `eps_zz`), relaxation percentage, and pseudomorphic / relaxed reference lines.

///|
/// 2D Reciprocal Space Map stored on a regular `(qx, qz)` grid (in A^-1).
/// `intensity` is row-major with length `qz.length() * qx.length()`, indexed as `iz * nx + ix`.
#derive(Debug)
pub struct RsmMap {
  qx : Array[Double]
  qz : Array[Double]
  intensity : Array[Double]
  wavelength : Double
}

///|
/// Number of grid points along `qx`.
pub fn RsmMap::nx(self : RsmMap) -> Int32 {
  self.qx.length()
}

///|
/// Number of grid points along `qz`.
pub fn RsmMap::nz(self : RsmMap) -> Int32 {
  self.qz.length()
}

///|
/// Returns intensity at grid index `(ix, iz)` (row-major `iz * nx + ix`).
pub fn RsmMap::at(self : RsmMap, ix : Int32, iz : Int32) -> Double {
  self.intensity[iz * self.qx.length() + ix]
}

///|
/// Generates a uniformly spaced reciprocal-space coordinate array of `n` points from `q_min` to `q_max`.
pub fn rsm_q_grid(
  q_min : Double,
  q_max : Double,
  n : Int32,
) -> Array[Double] raise XrdError {
  if n < 2 {
    raise InvalidRange("RSM grid requires at least 2 points")
  }
  if q_min.is_nan() ||
    q_max.is_nan() ||
    q_min.is_inf() ||
    q_max.is_inf() ||
    q_max <= q_min {
    raise InvalidRange("RSM grid requires finite q_min < q_max")
  }
  let step = (q_max - q_min) / (n - 1).to_double()
  Array::makei(n, fn(i) { q_min + i.to_double() * step })
}

///|
/// Converts goniometer angles `(omega_deg, two_theta_deg)` to reciprocal-space coordinates
/// `(qx, qz)` in A^-1 using:
/// - `qx = (2*pi / lambda) * (cos(omega) - cos(2*theta - omega))`
/// - `qz = (2*pi / lambda) * (sin(omega) + sin(2*theta - omega))`
pub fn omega_2theta_to_q(
  omega_deg : Double,
  two_theta_deg : Double,
  wavelength : Double,
) -> (Double, Double) raise XrdError {
  if wavelength <= 0.0 || wavelength.is_nan() || wavelength.is_inf() {
    raise InvalidRadiation("wavelength must be positive and finite")
  }
  if omega_deg.is_nan() ||
    omega_deg.is_inf() ||
    two_theta_deg.is_nan() ||
    two_theta_deg.is_inf() {
    raise InvalidRange("angles must be finite")
  }
  let w = @units.deg_to_rad(omega_deg)
  let exit_angle = @units.deg_to_rad(two_theta_deg - omega_deg)
  let k = 2.0 * @numeric.PI / wavelength
  let qx = k * (@math.cos(w) - @math.cos(exit_angle))
  let qz = k * (@math.sin(w) + @math.sin(exit_angle))
  (qx, qz)
}

///|
/// Exact inverse of `omega_2theta_to_q`: converts reciprocal-space coordinates `(qx, qz)` (A^-1)
/// to goniometer angles `(omega_deg, two_theta_deg)` in degrees.
pub fn q_to_omega_2theta(
  qx : Double,
  qz : Double,
  wavelength : Double,
) -> (Double, Double) raise XrdError {
  if wavelength <= 0.0 || wavelength.is_nan() || wavelength.is_inf() {
    raise InvalidRadiation("wavelength must be positive and finite")
  }
  if qx.is_nan() || qx.is_inf() || qz.is_nan() || qz.is_inf() {
    raise InvalidRange("reciprocal coordinates must be finite")
  }
  let q = (qx * qx + qz * qz).sqrt()
  if q == 0.0 {
    return (0.0, 0.0)
  }
  let sin_theta = q * wavelength / (4.0 * @numeric.PI)
  if sin_theta > 1.0 + 1.0e-12 {
    raise InvalidRange(
      "Q = \{q} A^-1 exceeds Ewald sphere limit 4*pi/lambda for wavelength \{wavelength} A",
    )
  }
  let sin_clamped = if sin_theta > 1.0 { 1.0 } else { sin_theta }
  let theta_rad = @math.asin(sin_clamped)
  // From sum-to-product: qx = Q * sin(theta - omega), qz = Q * cos(theta - omega)
  let delta_rad = @math.atan2(qx, qz)
  let omega_rad = theta_rad - delta_rad
  (@units.rad_to_deg(omega_rad), @units.rad_to_deg(2.0 * theta_rad))
}

///|
/// Regrids scattered `(omega_deg, two_theta_deg, intensity)` measurements into a regular
/// 2D `RsmMap` on `[qx_min, qx_max] x [qz_min, qz_max]` using bilinear cloud-in-cell splatting.
pub fn rsm_from_scans(
  omega_deg : Array[Double],
  two_theta_deg : Array[Double],
  intensity : Array[Double],
  wavelength : Double,
  qx_min : Double,
  qx_max : Double,
  nx : Int32,
  qz_min : Double,
  qz_max : Double,
  nz : Int32,
) -> RsmMap raise XrdError {
  let n = omega_deg.length()
  if n == 0 || n != two_theta_deg.length() || n != intensity.length() {
    raise InvalidRange(
      "omega_deg, two_theta_deg, and intensity must be non-empty and have equal length",
    )
  }
  if wavelength <= 0.0 || wavelength.is_nan() || wavelength.is_inf() {
    raise InvalidRadiation("wavelength must be positive and finite")
  }
  let qx_grid = rsm_q_grid(qx_min, qx_max, nx)
  let qz_grid = rsm_q_grid(qz_min, qz_max, nz)
  let dqx = (qx_max - qx_min) / (nx - 1).to_double()
  let dqz = (qz_max - qz_min) / (nz - 1).to_double()

  let total = nx * nz
  let acc_i = Array::make(total, 0.0)
  let acc_w = Array::make(total, 0.0)

  for idx = 0; idx < n; idx = idx + 1 {
    let (qx, qz) = omega_2theta_to_q(
      omega_deg[idx],
      two_theta_deg[idx],
      wavelength,
    )
    if qx < qx_min || qx > qx_max || qz < qz_min || qz > qz_max {
      continue
    }
    let fx = (qx - qx_min) / dqx
    let fz = (qz - qz_min) / dqz
    let ix0 = fx.floor().to_int().min(nx - 2).max(0)
    let iz0 = fz.floor().to_int().min(nz - 2).max(0)
    let tx = (fx - ix0.to_double()).max(0.0).min(1.0)
    let tz = (fz - iz0.to_double()).max(0.0).min(1.0)

    let val = intensity[idx]
    let w00 = (1.0 - tx) * (1.0 - tz)
    let w10 = tx * (1.0 - tz)
    let w01 = (1.0 - tx) * tz
    let w11 = tx * tz

    let i00 = iz0 * nx + ix0
    let i10 = iz0 * nx + (ix0 + 1)
    let i01 = (iz0 + 1) * nx + ix0
    let i11 = (iz0 + 1) * nx + (ix0 + 1)

    acc_i[i00] += w00 * val
    acc_w[i00] += w00
    acc_i[i10] += w10 * val
    acc_w[i10] += w10
    acc_i[i01] += w01 * val
    acc_w[i01] += w01
    acc_i[i11] += w11 * val
    acc_w[i11] += w11
  }

  let out_i = Array::makei(total, fn(k) {
    if acc_w[k] > 0.0 {
      acc_i[k] / acc_w[k]
    } else {
      0.0
    }
  })
  { qx: qx_grid, qz: qz_grid, intensity: out_i, wavelength, }
}

///|
/// Specification of a 2D Bragg peak (substrate or epitaxial film) for RSM simulation.
#derive(Debug)
pub struct EpitaxialPeakSpec {
  name : String
  /// Peak center in-plane reciprocal coordinate `qx` (A^-1).
  qx_center : Double
  /// Peak center out-of-plane reciprocal coordinate `qz` (A^-1).
  qz_center : Double
  /// Peak maximum intensity.
  intensity : Double
  /// Lateral broadening FWHM along `qx` (A^-1) from finite lateral coherence length.
  fwhm_qx : Double
  /// Vertical broadening FWHM along `qz` (A^-1) from finite film thickness or strain gradient.
  fwhm_qz : Double
  /// Mosaic tilt broadening FWHM in degrees (elongates the peak perpendicular to Q).
  mosaic_tilt_deg : Double
  /// Pseudo-Voigt Lorentzian mixing fraction `eta` in `[0, 1]`.
  eta : Double
}

///|
/// Creates an `EpitaxialPeakSpec` directly in `(qx, qz)` coordinates.
pub fn EpitaxialPeakSpec::new(
  name : String,
  qx_center : Double,
  qz_center : Double,
  intensity : Double,
  fwhm_qx~ : Double = 0.01,
  fwhm_qz~ : Double = 0.01,
  mosaic_tilt_deg~ : Double = 0.0,
  eta~ : Double = 0.3,
) -> EpitaxialPeakSpec raise XrdError {
  if fwhm_qx <= 0.0 || fwhm_qz <= 0.0 {
    raise InvalidProfile("fwhm_qx and fwhm_qz must be positive")
  }
  if mosaic_tilt_deg < 0.0 || eta < 0.0 || eta > 1.0 {
    raise InvalidProfile(
      "mosaic_tilt_deg must be non-negative and eta must be in [0, 1]",
    )
  }
  if intensity < 0.0 {
    raise InvalidProfile("peak intensity must be non-negative")
  }
  {
    name,
    qx_center,
    qz_center,
    intensity,
    fwhm_qx,
    fwhm_qz,
    mosaic_tilt_deg,
    eta,
  }
}

///|
/// Computes exact in-plane `qx >= 0` and out-of-plane `qz` reciprocal-space coordinates (in A^-1,
/// using the `2*pi` convention `|Q| = 2*pi / d_hkl`) for reflection `(h, k, l)` of an arbitrary
/// `@crystal.Lattice` (cubic, tetragonal, orthorhombic, hexagonal, trigonal, monoclinic, triclinic)
/// relative to epitaxial surface normal `surface_normal_hkl` (default `(0, 0, 1)`).
pub fn rsm_q_from_lattice(
  lattice : @crystal.Lattice,
  h : Int32,
  k : Int32,
  l : Int32,
  surface_normal_hkl~ : (Int32, Int32, Int32) = (0, 0, 1),
) -> (Double, Double) raise XrdError {
  let (nh, nk, nl) = surface_normal_hkl
  if nh == 0 && nk == 0 && nl == 0 {
    raise InvalidRange("surface_normal_hkl must be non-zero")
  }
  let gs = lattice.reciprocal_metric
  let hd = h.to_double()
  let kd = k.to_double()
  let ld = l.to_double()
  let nhd = nh.to_double()
  let nkd = nk.to_double()
  let nld = nl.to_double()
  let g_sq = hd * (gs[0] * hd + gs[1] * kd + gs[2] * ld) +
    kd * (gs[3] * hd + gs[4] * kd + gs[5] * ld) +
    ld * (gs[6] * hd + gs[7] * kd + gs[8] * ld)
  let n_sq = nhd * (gs[0] * nhd + gs[1] * nkd + gs[2] * nld) +
    nkd * (gs[3] * nhd + gs[4] * nkd + gs[5] * nld) +
    nld * (gs[6] * nhd + gs[7] * nkd + gs[8] * nld)
  if n_sq <= 1.0e-18 {
    raise InvalidRange("degenerate surface normal vector for lattice")
  }
  let dot_hn = hd * (gs[0] * nhd + gs[1] * nkd + gs[2] * nld) +
    kd * (gs[3] * nhd + gs[4] * nkd + gs[5] * nld) +
    ld * (gs[6] * nhd + gs[7] * nkd + gs[8] * nld)
  let g_z = dot_hn / n_sq.sqrt()
  let g_x_sq = (g_sq - g_z * g_z).max(0.0)
  (2.0 * @numeric.PI * g_x_sq.sqrt(), 2.0 * @numeric.PI * g_z)
}

///|
/// Creates an `EpitaxialPeakSpec` directly from a `@crystal.Lattice` and Miller indices `(h, k, l)`
/// using the exact reciprocal metric tensor (supports cubic, tetragonal, hexagonal, monoclinic,
/// and triclinic crystals for any epitaxial surface normal).
pub fn EpitaxialPeakSpec::from_crystal_lattice(
  name : String,
  lattice : @crystal.Lattice,
  h : Int32,
  k : Int32,
  l : Int32,
  intensity : Double,
  surface_normal_hkl~ : (Int32, Int32, Int32) = (0, 0, 1),
  fwhm_qx~ : Double = 0.01,
  fwhm_qz~ : Double = 0.01,
  mosaic_tilt_deg~ : Double = 0.0,
  eta~ : Double = 0.3,
) -> EpitaxialPeakSpec raise XrdError {
  let (qx, qz) = rsm_q_from_lattice(lattice, h, k, l, surface_normal_hkl~)
  EpitaxialPeakSpec::new(
    name,
    qx,
    qz,
    intensity,
    fwhm_qx~,
    fwhm_qz~,
    mosaic_tilt_deg~,
    eta~,
  )
}

///|
/// Creates an `EpitaxialPeakSpec` from in-plane (`a_inplane`), out-of-plane (`c_outplane`),
/// and optional in-plane interaxial angle `gamma_deg` (default `90.0` for cubic/tetragonal,
/// `120.0` for hexagonal) or an explicit `@crystal.Lattice` via `lattice~`.
pub fn EpitaxialPeakSpec::from_lattice(
  name : String,
  a_inplane : Double,
  c_outplane : Double,
  h : Int32,
  k : Int32,
  l : Int32,
  intensity : Double,
  gamma_deg~ : Double = 90.0,
  lattice~ : @crystal.Lattice? = None,
  surface_normal_hkl~ : (Int32, Int32, Int32) = (0, 0, 1),
  fwhm_qx~ : Double = 0.01,
  fwhm_qz~ : Double = 0.01,
  mosaic_tilt_deg~ : Double = 0.0,
  eta~ : Double = 0.3,
) -> EpitaxialPeakSpec raise XrdError {
  let lat = match lattice {
    Some(l0) => l0
    None => {
      if a_inplane <= 0.0 || c_outplane <= 0.0 {
        raise InvalidRange(
          "lattice parameters a_inplane and c_outplane must be positive",
        )
      }
      @crystal.Lattice::from_parameters(
        a_inplane, a_inplane, c_outplane, 90.0, 90.0, gamma_deg,
      ) catch {
        _ =>
          raise InvalidRange(
            "invalid lattice parameters (a=\{a_inplane}, c=\{c_outplane}, gamma=\{gamma_deg})",
          )
      }
    }
  }
  EpitaxialPeakSpec::from_crystal_lattice(
    name,
    lat,
    h,
    k,
    l,
    intensity,
    surface_normal_hkl~,
    fwhm_qx~,
    fwhm_qz~,
    mosaic_tilt_deg~,
    eta~,
  )
}

///|
/// Simulates a 2D asymmetric epitaxial Reciprocal Space Map (RSM) containing substrate
/// and strained/relaxed film peaks with lateral/vertical broadening, mosaic tilt broadening,
/// optional crystal truncation rod (CTR) along the first peak's `qx`, and constant background.
pub fn simulate_epitaxial_rsm(
  qx_grid : Array[Double],
  qz_grid : Array[Double],
  peaks : Array[EpitaxialPeakSpec],
  wavelength~ : Double = 1.540598,
  ctr_intensity~ : Double = 0.0,
  background~ : Double = 0.0,
) -> RsmMap raise XrdError {
  let nx = qx_grid.length()
  let nz = qz_grid.length()
  if nx < 2 || nz < 2 {
    raise InvalidRange("qx_grid and qz_grid must each have at least 2 points")
  }
  if wavelength <= 0.0 || wavelength.is_nan() || wavelength.is_inf() {
    raise InvalidRadiation("wavelength must be positive and finite")
  }
  if ctr_intensity < 0.0 || background < 0.0 {
    raise InvalidProfile("ctr_intensity and background must be non-negative")
  }

  // Precompute inverse half-width covariance matrices for each peak
  // C = diag(hx^2, hz^2) + h_mos^2 * t * t^T, where t = (-qz0/Q0, qx0/Q0)
  let n_peaks = peaks.length()
  let inv_xx = Array::make(n_peaks, 0.0)
  let inv_xz = Array::make(n_peaks, 0.0)
  let inv_zz = Array::make(n_peaks, 0.0)
  for p = 0; p < n_peaks; p = p + 1 {
    let pk = peaks[p]
    if pk.fwhm_qx <= 0.0 || pk.fwhm_qz <= 0.0 {
      raise InvalidProfile("peak '\{pk.name}' must have positive FWHMs")
    }
    let hx = 0.5 * pk.fwhm_qx
    let hz = 0.5 * pk.fwhm_qz
    let mut c_xx = hx * hx
    let mut c_xz = 0.0
    let mut c_zz = hz * hz
    if pk.mosaic_tilt_deg > 0.0 {
      let q0 = (pk.qx_center * pk.qx_center + pk.qz_center * pk.qz_center).sqrt()
      if q0 > 1.0e-12 {
        let tx = -pk.qz_center / q0
        let tz = pk.qx_center / q0
        let h_mos = 0.5 * q0 * @units.deg_to_rad(pk.mosaic_tilt_deg)
        let h_mos_sq = h_mos * h_mos
        c_xx += h_mos_sq * tx * tx
        c_xz += h_mos_sq * tx * tz
        c_zz += h_mos_sq * tz * tz
      }
    }
    let det = c_xx * c_zz - c_xz * c_xz
    if det <= 1.0e-30 {
      raise InvalidProfile("degenerate peak broadening tensor for '\{pk.name}'")
    }
    inv_xx[p] = c_zz / det
    inv_xz[p] = -c_xz / det
    inv_zz[p] = c_xx / det
  }

  let has_ctr = ctr_intensity > 0.0 && n_peaks > 0
  let ctr_qx = if has_ctr { peaks[0].qx_center } else { 0.0 }
  let ctr_qz = if has_ctr { peaks[0].qz_center } else { 0.0 }
  let ctr_hx = if has_ctr { 0.5 * peaks[0].fwhm_qx } else { 1.0 }
  let ctr_hz = if has_ctr { 2.0 * peaks[0].fwhm_qz } else { 1.0 }

  let intensity = Array::make(nx * nz, background)
  for iz = 0; iz < nz; iz = iz + 1 {
    let qz = qz_grid[iz]
    let row_off = iz * nx
    for ix = 0; ix < nx; ix = ix + 1 {
      let qx = qx_grid[ix]
      let mut val = background
      for p = 0; p < n_peaks; p = p + 1 {
        let pk = peaks[p]
        let dx = qx - pk.qx_center
        let dz = qz - pk.qz_center
        let r2 = inv_xx[p] * dx * dx +
          2.0 * inv_xz[p] * dx * dz +
          inv_zz[p] * dz * dz
        let g = @math.exp(-@numeric.LN_2 * r2)
        let l = 1.0 / (1.0 + r2)
        val += pk.intensity * ((1.0 - pk.eta) * g + pk.eta * l)
      }
      if has_ctr {
        let dx_c = (qx - ctr_qx) / ctr_hx
        let dz_c = (qz - ctr_qz) / ctr_hz
        val += ctr_intensity *
          @math.exp(-@numeric.LN_2 * dx_c * dx_c) /
          (1.0 + dz_c * dz_c)
      }
      intensity[row_off + ix] = val
    }
  }
  { qx: qx_grid, qz: qz_grid, intensity, wavelength, }
}

///|
/// Extracted 2D peak parameters and epitaxial lattice constants from an RSM region of interest.
#derive(Debug)
pub struct RsmPeakAnalysis {
  qx_centroid : Double
  qz_centroid : Double
  peak_intensity : Double
  fwhm_qx : Double
  fwhm_qz : Double
  h : Int32
  k : Int32
  l : Int32
  /// In-plane lattice parameter `a = 2*pi*sqrt(h^2 + k^2) / |qx|` (A), or `0.0` if `h = k = 0`.
  a_inplane : Double
  /// Out-of-plane lattice parameter `c = 2*pi*|l| / |qz|` (A), or `0.0` if `l = 0`.
  c_outplane : Double
}

///|
/// Computes 1D FWHM of a sampled profile `(coords, vals)` around index `peak_idx`
/// relative to `bg` and `half_level = bg + 0.5 * (vals[peak_idx] - bg)`.
fn compute_1d_fwhm(
  coords : Array[Double],
  vals : Array[Double],
  peak_idx : Int32,
  bg : Double,
) -> Double {
  let n = vals.length()
  let peak_net = vals[peak_idx] - bg
  if peak_net <= 0.0 || n < 2 {
    return 0.0
  }
  let half = bg + 0.5 * peak_net

  // Search left from peak_idx for half-max crossing
  let mut left_coord = coords[0]
  let mut found_left = false
  for j = peak_idx; j > 0; j = j - 1 {
    let v_hi = vals[j]
    let v_lo = vals[j - 1]
    if v_lo <= half && v_hi >= half {
      let dv = v_hi - v_lo
      let frac = if dv.abs() > 1.0e-30 { (half - v_lo) / dv } else { 0.5 }
      left_coord = coords[j - 1] + frac * (coords[j] - coords[j - 1])
      found_left = true
      break
    }
  }

  // Search right from peak_idx for half-max crossing
  let mut right_coord = coords[n - 1]
  let mut found_right = false
  for j = peak_idx; j < n - 1; j = j + 1 {
    let v_hi = vals[j]
    let v_lo = vals[j + 1]
    if v_lo <= half && v_hi >= half {
      let dv = v_hi - v_lo
      let frac = if dv.abs() > 1.0e-30 { (v_hi - half) / dv } else { 0.5 }
      right_coord = coords[j] + frac * (coords[j + 1] - coords[j])
      found_right = true
      break
    }
  }

  if found_left && found_right {
    (right_coord - left_coord).abs()
  } else if found_left {
    2.0 * (coords[peak_idx] - left_coord).abs()
  } else if found_right {
    2.0 * (right_coord - coords[peak_idx]).abs()
  } else {
    // Fallback: second-moment Gaussian-equivalent FWHM
    let mut sum_w = 0.0
    let mut mean = 0.0
    for j = 0; j < n; j = j + 1 {
      let w = (vals[j] - bg).max(0.0)
      sum_w += w
      mean += w * coords[j]
    }
    if sum_w <= 0.0 {
      return 0.0
    }
    mean /= sum_w
    let mut var_acc = 0.0
    for j = 0; j < n; j = j + 1 {
      let w = (vals[j] - bg).max(0.0)
      let d = coords[j] - mean
      var_acc += w * d * d
    }
    2.3548200450309493 * (var_acc / sum_w).sqrt()
  }
}

///|
/// In-plane reciprocal factor `sqrt(h^2 + k^2 - 2*h*k*cos(gamma)) / sin(gamma)`
/// relating `|qx| = 2*pi * factor / a_inplane` for `a = b, alpha = beta = 90 deg`
/// (reduces to `sqrt(h^2 + k^2)` at `gamma = 90 deg` and `2/sqrt(3) * sqrt(h^2 + h*k + k^2)` at `120 deg`).
fn inplane_hk_factor(h : Int32, k : Int32, gamma_deg : Double) -> Double {
  let g_rad = @units.deg_to_rad(gamma_deg)
  let sin_g = @math.sin(g_rad)
  if sin_g.abs() <= 1.0e-12 {
    return 0.0
  }
  let hd = h.to_double()
  let kd = k.to_double()
  let num = (hd * hd + kd * kd - 2.0 * hd * kd * @math.cos(g_rad)).max(0.0)
  num.sqrt() / sin_g.abs()
}

///|
/// Analyzes a Bragg peak within `[qx_min, qx_max] x [qz_min, qz_max]` of an `RsmMap`,
/// extracting sub-pixel peak centroid `(qx_centroid, qz_centroid)`, 2D FWHMs `(fwhm_qx, fwhm_qz)`,
/// and epitaxial lattice parameters `a_inplane` and `c_outplane` for Miller indices `(h, k, l)`.
/// Pass `gamma_deg=120.0` for hexagonal c-plane reflections (e.g. GaN `(10-15)` -> `h=1, k=0, l=5`).
pub fn analyze_rsm_peak(
  rsm : RsmMap,
  qx_min : Double,
  qx_max : Double,
  qz_min : Double,
  qz_max : Double,
  h : Int32,
  k : Int32,
  l : Int32,
  gamma_deg~ : Double = 90.0,
) -> RsmPeakAnalysis raise XrdError {
  let nx = rsm.qx.length()
  let nz = rsm.qz.length()
  if nx < 2 || nz < 2 || rsm.intensity.length() != nx * nz {
    raise InvalidRange("malformed RsmMap dimensions")
  }
  if qx_max <= qx_min || qz_max <= qz_min {
    raise InvalidRange("ROI requires qx_min < qx_max and qz_min < qz_max")
  }

  // Locate index range inside ROI
  let mut ix_lo = nx
  let mut ix_hi = -1
  for ix = 0; ix < nx; ix = ix + 1 {
    if rsm.qx[ix] >= qx_min && rsm.qx[ix] <= qx_max {
      if ix < ix_lo {
        ix_lo = ix
      }
      if ix > ix_hi {
        ix_hi = ix
      }
    }
  }
  let mut iz_lo = nz
  let mut iz_hi = -1
  for iz = 0; iz < nz; iz = iz + 1 {
    if rsm.qz[iz] >= qz_min && rsm.qz[iz] <= qz_max {
      if iz < iz_lo {
        iz_lo = iz
      }
      if iz > iz_hi {
        iz_hi = iz
      }
    }
  }
  if ix_lo > ix_hi || iz_lo > iz_hi {
    raise InvalidRange("no RSM grid points inside requested ROI")
  }

  // Find peak maximum and minimum (background estimate) in ROI
  let mut ix_max = ix_lo
  let mut iz_max = iz_lo
  let mut peak_val = rsm.at(ix_lo, iz_lo)
  let mut min_val = peak_val
  for iz = iz_lo; iz <= iz_hi; iz = iz + 1 {
    for ix = ix_lo; ix <= ix_hi; ix = ix + 1 {
      let v = rsm.at(ix, iz)
      if v > peak_val {
        peak_val = v
        ix_max = ix
        iz_max = iz
      }
      if v < min_val {
        min_val = v
      }
    }
  }
  let bg = min_val
  let peak_net = peak_val - bg
  if peak_net <= 0.0 {
    raise InvalidRange("flat zero-contrast signal in RSM ROI")
  }

  // Sub-pixel centroid via 2D log-quadratic 3x3 fit around (ix_max, iz_max),
  // falling back to >= 50% intensity-weighted centroid if on ROI edge or non-concave.
  let mut qx_c = rsm.qx[ix_max]
  let mut qz_c = rsm.qz[iz_max]
  let mut refined = false
  if ix_max > ix_lo && ix_max < ix_hi && iz_max > iz_lo && iz_max < iz_hi {
    let f = Array::make(9, 0.0)
    let mut all_pos = true
    for dv = -1; dv <= 1; dv = dv + 1 {
      for du = -1; du <= 1; du = du + 1 {
        let net = rsm.at(ix_max + du, iz_max + dv) - bg
        if net <= 0.0 {
          all_pos = false
        } else {
          f[(dv + 1) * 3 + (du + 1)] = @math.ln(net)
        }
      }
    }
    if all_pos {
      // Closed-form least-squares 2D quadratic f(u,v) = c0 + c1*u + c2*v + c3*u^2 + c4*u*v + c5*v^2
      let f_mm = f[0]
      let f_0m = f[1]
      let f_pm = f[2]
      let f_m0 = f[3]
      let f_00 = f[4]
      let f_p0 = f[5]
      let f_mp = f[6]
      let f_0p = f[7]
      let f_pp = f[8]
      let c1 = (f_pm - f_mm + (f_p0 - f_m0) + (f_pp - f_mp)) / 6.0
      let c2 = (f_mp - f_mm + (f_0p - f_0m) + (f_pp - f_pm)) / 6.0
      let c4 = (f_pp - f_pm - f_mp + f_mm) / 4.0
      let c3 = (
          f_pm -
          2.0 * f_0m +
          f_mm +
          (f_p0 - 2.0 * f_00 + f_m0) +
          (f_pp - 2.0 * f_0p + f_mp)
        ) /
        6.0
      let c5 = (
          f_mp -
          2.0 * f_m0 +
          f_mm +
          (f_0p - 2.0 * f_00 + f_0m) +
          (f_pp - 2.0 * f_p0 + f_pm)
        ) /
        6.0
      let det = 4.0 * c3 * c5 - c4 * c4
      if c3 < 0.0 && c5 < 0.0 && det > 1.0e-18 {
        let u_star = (-2.0 * c5 * c1 + c4 * c2) / det
        let v_star = (-2.0 * c3 * c2 + c4 * c1) / det
        if u_star.abs() <= 0.75 && v_star.abs() <= 0.75 {
          let step_x = 0.5 * (rsm.qx[ix_max + 1] - rsm.qx[ix_max - 1])
          let step_z = 0.5 * (rsm.qz[iz_max + 1] - rsm.qz[iz_max - 1])
          qx_c = rsm.qx[ix_max] + u_star * step_x
          qz_c = rsm.qz[iz_max] + v_star * step_z
          refined = true
        }
      }
    }
  }
  if !refined {
    let thresh = 0.5 * peak_net
    let mut sum_w = 0.0
    let mut sum_qx = 0.0
    let mut sum_qz = 0.0
    for iz = iz_lo; iz <= iz_hi; iz = iz + 1 {
      for ix = ix_lo; ix <= ix_hi; ix = ix + 1 {
        let net = rsm.at(ix, iz) - bg
        if net >= thresh {
          sum_w += net
          sum_qx += net * rsm.qx[ix]
          sum_qz += net * rsm.qz[iz]
        }
      }
    }
    if sum_w > 0.0 {
      qx_c = sum_qx / sum_w
      qz_c = sum_qz / sum_w
    }
  }

  // Extract 1D cuts through the peak to measure 2D FWHMs
  let roi_nx = ix_hi - ix_lo + 1
  let roi_nz = iz_hi - iz_lo + 1
  let cut_qx_coords = Array::makei(roi_nx, fn(j) { rsm.qx[ix_lo + j] })
  let cut_qx_vals = Array::makei(roi_nx, fn(j) { rsm.at(ix_lo + j, iz_max) })
  let fwhm_qx = compute_1d_fwhm(cut_qx_coords, cut_qx_vals, ix_max - ix_lo, bg)

  let cut_qz_coords = Array::makei(roi_nz, fn(j) { rsm.qz[iz_lo + j] })
  let cut_qz_vals = Array::makei(roi_nz, fn(j) { rsm.at(ix_max, iz_lo + j) })
  let fwhm_qz = compute_1d_fwhm(cut_qz_coords, cut_qz_vals, iz_max - iz_lo, bg)

  let hk_norm = inplane_hk_factor(h, k, gamma_deg)
  let a_inplane = if hk_norm > 0.0 && qx_c.abs() > 1.0e-12 {
    2.0 * @numeric.PI * hk_norm / qx_c.abs()
  } else {
    0.0
  }
  let c_outplane = if l != 0 && qz_c.abs() > 1.0e-12 {
    2.0 * @numeric.PI * l.abs().to_double() / qz_c.abs()
  } else {
    0.0
  }

  {
    qx_centroid: qx_c,
    qz_centroid: qz_c,
    peak_intensity: peak_val,
    fwhm_qx,
    fwhm_qz,
    h,
    k,
    l,
    a_inplane,
    c_outplane,
  }
}

///|
/// Epitaxial strain and relaxation analysis comparing an epitaxial film peak against
/// a substrate reference peak and unstrained bulk film lattice constants `(bulk_a, bulk_c)`.
#derive(Debug)
pub struct EpitaxialStrainResult {
  /// Measured film in-plane lattice constant `a_film` (A).
  a_film : Double
  /// Measured film out-of-plane lattice constant `c_film` (A).
  c_film : Double
  /// Measured substrate in-plane lattice constant `a_sub` (A).
  a_sub : Double
  /// Measured substrate out-of-plane lattice constant `c_sub` (A).
  c_sub : Double
  /// In-plane biaxial strain `eps_xx = (a_film - bulk_a) / bulk_a`.
  eps_xx : Double
  /// Out-of-plane strain `eps_zz = (c_film - bulk_c) / bulk_c`.
  eps_zz : Double
  /// Strain relaxation percentage `R_relax = 100 * (a_film - a_sub) / (bulk_a - a_sub)`.
  relaxation_pct : Double
  /// Nominal lattice mismatch `f = (bulk_a - a_sub) / a_sub`.
  mismatch : Double
  /// Pseudomorphic (fully strained, constant `qx = qx_sub`) reference line endpoints `((qx0, qz0), (qx1, qz1))`.
  pseudomorphic_line : ((Double, Double), (Double, Double))
  /// Fully-relaxed reference line endpoints `((qx_sub, qz_sub), (qx_bulk, qz_bulk))`.
  relaxed_line : ((Double, Double), (Double, Double))
}

///|
/// Computes epitaxial in-plane strain `eps_xx`, out-of-plane strain `eps_zz`,
/// relaxation percentage `R_relax = 100 * (a_film - a_sub) / (bulk_a - a_sub)`,
/// and the pseudomorphic / fully-relaxed RSM reference line endpoints.
pub fn epitaxial_relaxation(
  film_peak : RsmPeakAnalysis,
  sub_peak : RsmPeakAnalysis,
  bulk_a : Double,
  bulk_c : Double,
  gamma_deg~ : Double = 90.0,
) -> EpitaxialStrainResult raise XrdError {
  if bulk_a <= 0.0 || bulk_c <= 0.0 || bulk_a.is_nan() || bulk_c.is_nan() {
    raise InvalidRange("bulk_a and bulk_c must be positive and finite")
  }
  if film_peak.a_inplane <= 0.0 ||
    film_peak.c_outplane <= 0.0 ||
    sub_peak.a_inplane <= 0.0 ||
    sub_peak.c_outplane <= 0.0 {
    raise InvalidRange(
      "both film and substrate peaks must be asymmetric reflections with valid a_inplane and c_outplane",
    )
  }

  let a_film = film_peak.a_inplane
  let c_film = film_peak.c_outplane
  let a_sub = sub_peak.a_inplane
  let c_sub = sub_peak.c_outplane

  let eps_xx = (a_film - bulk_a) / bulk_a
  let eps_zz = (c_film - bulk_c) / bulk_c
  let denom = bulk_a - a_sub
  let relaxation_pct = if denom.abs() > 1.0e-12 {
    100.0 * (a_film - a_sub) / denom
  } else {
    0.0
  }
  let mismatch = (bulk_a - a_sub) / a_sub

  // Reference line endpoints in (qx, qz) space
  let sign_qx = if sub_peak.qx_centroid < 0.0 { -1.0 } else { 1.0 }
  let sign_qz = if sub_peak.qz_centroid < 0.0 { -1.0 } else { 1.0 }
  let hk_norm = inplane_hk_factor(sub_peak.h, sub_peak.k, gamma_deg)
  let qx_bulk = sign_qx * 2.0 * @numeric.PI * hk_norm / bulk_a
  let qz_bulk = sign_qz *
    2.0 *
    @numeric.PI *
    sub_peak.l.abs().to_double() /
    bulk_c

  // Pseudomorphic line: constant qx = qx_sub extending from substrate peak to the furthest of qz_film / qz_bulk
  let qz_pseudo_end = if (film_peak.qz_centroid - sub_peak.qz_centroid).abs() >=
    (qz_bulk - sub_peak.qz_centroid).abs() {
    film_peak.qz_centroid
  } else {
    qz_bulk
  }
  let pseudomorphic_line = (
    (sub_peak.qx_centroid, sub_peak.qz_centroid),
    (sub_peak.qx_centroid, qz_pseudo_end),
  )
  // Fully-relaxed line: connects substrate peak to bulk unstrained film peak
  let relaxed_line = (
    (sub_peak.qx_centroid, sub_peak.qz_centroid),
    (qx_bulk, qz_bulk),
  )

  {
    a_film,
    c_film,
    a_sub,
    c_sub,
    eps_xx,
    eps_zz,
    relaxation_pct,
    mismatch,
    pseudomorphic_line,
    relaxed_line,
  }
}
