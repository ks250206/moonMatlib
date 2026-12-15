///|
/// Transmission Electron Microscopy (TEM) Selected-Area Electron Diffraction (SAED)
/// simulator using relativistic electron wavelengths, Mott-Bethe electron atomic scattering
/// factors derived from Waasmaier-Kirfel X-ray tables, Ewald-sphere excitation errors,
/// and thin-foil kinematical relrod intensities.

///|
#derive(Eq, Debug)
pub(all) suberror TemError {
  InvalidZoneAxis(String)
  InvalidVoltage(String)
  InvalidParameter(String)
  ScatteringFailure(String)
}

///|
/// Relativistic de Broglie electron wavelength in Angstrom for accelerating voltage `voltage_kv` (kV).
/// Example: 200 kV -> 0.025079 A, 300 kV -> 0.019687 A, 120 kV -> 0.033492 A.
pub fn electron_wavelength_angstrom(
  voltage_kv : Double,
) -> Double raise TemError {
  if voltage_kv <= 0.0 || voltage_kv.is_nan() || voltage_kv.is_inf() {
    raise InvalidVoltage("accelerating voltage must be positive finite (kV)")
  }
  let v_volts = voltage_kv * 1000.0
  let rest_energy_ev = 510998.95
  let relativistic = 1.0 + v_volts / (2.0 * rest_energy_ev)
  12.2642598 / (v_volts * relativistic).sqrt()
}

///|
/// Mott-Bethe neutral-atom electron atomic scattering factor `f_e(s)` in Angstrom,
/// where `s = sin(theta) / lambda = |g| / 2` (A^-1):
/// `f_e(s) = 0.023933754 * (Z - f_X(s)) / s^2`, smoothly taking the analytic `s -> 0` limit.
pub fn electron_form_factor(
  element : @crystal.Element,
  s : Double,
) -> Double raise TemError {
  let sp = @crystal.Species::parse(element.symbol) catch {
    _ => raise ScatteringFailure("invalid element symbol '\{element.symbol}'")
  }
  let coeffs = @xrd.lookup_form_factor(sp) catch {
    _ =>
      raise ScatteringFailure(
        "missing form factor for element '\{element.symbol}'",
      )
  }
  let mb_const = 0.023933754
  if s.abs() < 1.0e-5 {
    // Analytic limit as s -> 0: (Z - (c + sum a_i exp(-b_i s^2))) / s^2 -> sum a_i b_i
    let mut sum_ab = 0.0
    for i = 0; i < 5; i = i + 1 {
      sum_ab += coeffs.a[i] * coeffs.b[i]
    }
    return mb_const * sum_ab
  }
  // Use the fitted f_X(0) = c + sum a_i (neutral atom: ~Z) instead of the integer Z so the
  // numerator vanishes exactly at s = 0; otherwise a tiny fit mismatch (e.g. 0.03 e for Au)
  // diverges as 1/s^2 and disagrees with the analytic s -> 0 branch above.
  let z = coeffs.eval(0.0)
  let fx = coeffs.eval(s)
  let diff = z - fx
  if diff <= 0.0 {
    0.0
  } else {
    mb_const * diff / (s * s)
  }
}

///|
/// Converts reciprocal Miller indices `(h, k, l)` to Cartesian reciprocal vector `g` (A^-1,
/// crystallographer's convention without 2*pi, `a_i . a*_j = delta_ij`).
pub fn reciprocal_vector_cart(
  lattice : @crystal.Lattice,
  h : Int32,
  k : Int32,
  l : Int32,
) -> @crystal.Vec3 {
  let inv = lattice.inv_matrix
  let hd = h.to_double()
  let kd = k.to_double()
  let ld = l.to_double()
  // Row-vector convention: columns of inv_matrix are a*, b*, c*
  @crystal.Vec3::new(
    inv[0] * hd + inv[1] * kd + inv[2] * ld,
    inv[3] * hd + inv[4] * kd + inv[5] * ld,
    inv[6] * hd + inv[7] * kd + inv[8] * ld,
  )
}

///|
/// Configuration for Selected-Area Electron Diffraction (SAED) pattern simulation.
#derive(Debug)
pub struct SaedConfig {
  /// Accelerating voltage in kV (default 200 kV).
  voltage_kv : Double
  /// Maximum reciprocal radius `|g|_max` in A^-1 (default 1.2 A^-1 = 12 nm^-1).
  g_max : Double
  /// Maximum excitation error `|s_g|` in A^-1 for spots intersecting the Ewald sphere (default 0.025 A^-1).
  max_excitation_error : Double
  /// Foil thickness in Angstrom for kinematical `sinc^2(pi * t * s_g)` relrod modulation (0 = ignore relrod).
  foil_thickness_angstrom : Double
  /// Maximum Laue zone index `|h*u + k*v + l*w|` (0 = ZOLZ only, 1 = include FOLZ).
  max_laue_zone : Int32
  /// Optional reference reflection `(h, k, l)` aligned along the detector +x axis.
  x_ref_hkl : (Int32, Int32, Int32)?
  /// Minimum relative intensity (% of strongest diffracted spot) to keep.
  min_rel_intensity : Double
}

///|
pub fn SaedConfig::default(
  voltage_kv~ : Double = 200.0,
  g_max~ : Double = 1.2,
  max_excitation_error~ : Double = 0.025,
  foil_thickness_angstrom~ : Double = 120.0,
  max_laue_zone~ : Int32 = 0,
  x_ref_hkl~ : (Int32, Int32, Int32)? = None,
  min_rel_intensity~ : Double = 0.2,
) -> SaedConfig {
  {
    voltage_kv,
    g_max,
    max_excitation_error,
    foil_thickness_angstrom,
    max_laue_zone,
    x_ref_hkl,
    min_rel_intensity,
  }
}

///|
/// A single Bragg diffraction spot in a simulated SAED pattern.
#derive(Debug)
pub struct SaedSpot {
  h : Int32
  k : Int32
  l : Int32
  /// Laue zone index `N = h*u + k*v + l*w` (0 = ZOLZ).
  laue_zone : Int32
  /// Detector horizontal coordinate `g_x` in A^-1.
  gx : Double
  /// Detector vertical coordinate `g_y` in A^-1.
  gy : Double
  /// Reciprocal length `|g| = 1 / d_hkl` in A^-1.
  g_norm : Double
  /// Interplanar spacing `d_hkl` in Angstrom.
  d_spacing : Double
  /// Ewald sphere excitation error `s_g` in A^-1.
  excitation_error : Double
  /// Kinematical structure factor squared `|F_e(hkl)|^2` (A^2).
  f_sq : Double
  /// Relative intensity normalized to 100.0 for the strongest non-zero spot (transmitted `(000)` = 100.0).
  rel_intensity : Double
}

///|
/// Complete simulated Selected-Area Electron Diffraction (SAED) pattern.
#derive(Debug)
pub struct SaedPattern {
  zone_axis : (Int32, Int32, Int32)
  voltage_kv : Double
  wavelength_angstrom : Double
  g_max : Double
  /// Orthonormal detector x-axis unit vector in Cartesian coordinates.
  detector_x : @crystal.Vec3
  /// Orthonormal detector y-axis unit vector in Cartesian coordinates.
  detector_y : @crystal.Vec3
  /// Electron beam unit vector along `[u v w]`.
  beam_dir : @crystal.Vec3
  spots : Array[SaedSpot]
}

///|
fn vec3_normalize(v : @crystal.Vec3) -> @crystal.Vec3? {
  if v.norm() < 1.0e-12 {
    None
  } else {
    Some(v.normalize()) catch {
      _ => None
    }
  }
}

///|
/// Simulates a kinematical TEM Selected-Area Electron Diffraction (SAED) pattern along
/// direct-lattice zone axis `zone_axis = (u, v, w)`.
pub fn simulate_saed(
  structure : @crystal.CrystalStructure,
  zone_axis : (Int32, Int32, Int32),
  config~ : SaedConfig = SaedConfig::default(),
) -> SaedPattern raise TemError {
  let (u, v, w) = zone_axis
  if u == 0 && v == 0 && w == 0 {
    raise InvalidZoneAxis("zone axis [u v w] cannot be [0 0 0]")
  }
  if config.g_max <= 0.0 {
    raise InvalidParameter("g_max must be positive")
  }
  let wl = electron_wavelength_angstrom(config.voltage_kv)
  let lat = structure.lattice
  let beam_cart = lat.frac_to_cart(
    @crystal.Vec3::new(u.to_double(), v.to_double(), w.to_double()),
  )
  let beam_hat = match vec3_normalize(beam_cart) {
    Some(bh) => bh
    None => raise InvalidZoneAxis("degenerate zone axis vector")
  }
  // Pre-expand unit cell sites with Debye-Waller tensors
  let sites = structure.expanded_sites()
  let site_betas : Array[FixedArray[Double]?] = []
  for s in sites {
    match s.aniso_u {
      Some(au) => site_betas.push(Some(au.to_beta(lat)))
      None => site_betas.push(None)
    }
  }
  let h_max = (config.g_max * lat.a).floor().to_int() + 1
  let k_max = (config.g_max * lat.b).floor().to_int() + 1
  let l_max = (config.g_max * lat.c).floor().to_int() + 1
  let g_max_sq = config.g_max * config.g_max + 1.0e-12

  // Collect raw allowed reflections intersecting the Ewald sphere
  let raw_spots : Array[
    (Int32, Int32, Int32, Int32, @crystal.Vec3, Double, Double, Double, Double),
  ] = []
  let mut max_raw_i = 0.0
  let mut best_ref_g : @crystal.Vec3? = None
  let mut best_ref_norm = 1.0e9
  let two_pi = 2.0 * @math.PI
  for h = -h_max; h <= h_max; h = h + 1 {
    for k = -k_max; k <= k_max; k = k + 1 {
      for l = -l_max; l <= l_max; l = l + 1 {
        if h == 0 && k == 0 && l == 0 {
          continue
        }
        let lz = h * u + k * v + l * w
        let lz_abs = if lz < 0 { -lz } else { lz }
        if lz_abs > config.max_laue_zone {
          continue
        }
        let g_vec = reciprocal_vector_cart(lat, h, k, l)
        let g2 = g_vec.norm_sq()
        if g2 > g_max_sq || g2 < 1.0e-12 {
          continue
        }
        if structure.space_group.is_systematically_absent(h, k, l) {
          continue
        }
        let sg_err = -g_vec.dot(beam_hat) - 0.5 * wl * g2
        if sg_err.abs() > config.max_excitation_error {
          continue
        }
        let g_norm = g2.sqrt()
        let s = 0.5 * g_norm
        let s2 = s * s
        let hd = h.to_double()
        let kd = k.to_double()
        let ld = l.to_double()
        // Evaluate complex electron structure factor F_e(h, k, l)
        let mut f_re = 0.0
        let mut f_im = 0.0
        for si = 0; si < sites.length(); si = si + 1 {
          let site = sites[si]
          let dw = match site_betas[si] {
            Some(b) => {
              let ex = b[0] * hd * hd +
                b[1] * kd * kd +
                b[2] * ld * ld +
                2.0 * (b[3] * hd * kd + b[4] * hd * ld + b[5] * kd * ld)
              @math.exp(-ex)
            }
            None => @math.exp(-site.b_iso * s2)
          }
          let mut f_atom = 0.0
          for occ in site.occupancies {
            f_atom += occ.occupancy *
              electron_form_factor(occ.species.element, s)
          }
          let amp = f_atom * dw
          let phase = two_pi *
            (hd * site.frac.x + kd * site.frac.y + ld * site.frac.z)
          f_re += amp * @math.cos(phase)
          f_im += amp * @math.sin(phase)
        }
        let f_sq = f_re * f_re + f_im * f_im
        if f_sq < 1.0e-10 {
          continue
        }
        // Kinematical thin-foil relrod attenuation sinc^2(pi * t * s_g)
        let relrod = if config.foil_thickness_angstrom > 0.0 {
          let arg = @math.PI * config.foil_thickness_angstrom * sg_err
          if arg.abs() < 1.0e-8 {
            1.0
          } else {
            let sr = @math.sin(arg) / arg
            sr * sr
          }
        } else {
          1.0
        }
        let raw_i = f_sq * relrod
        if raw_i > max_raw_i {
          max_raw_i = raw_i
        }
        if lz == 0 && g_norm < best_ref_norm {
          // Prefer lexicographically positive reflection for deterministic +x orientation
          if h > 0 || (h == 0 && k > 0) || (h == 0 && k == 0 && l > 0) {
            best_ref_norm = g_norm
            best_ref_g = Some(g_vec)
          }
        }
        raw_spots.push((h, k, l, lz, g_vec, g_norm, sg_err, f_sq, raw_i))
      }
    }
  }

  // Construct right-handed orthonormal detector frame (ex, ey, beam_hat)
  let x_seed = match config.x_ref_hkl {
    Some((rh, rk, rl)) => reciprocal_vector_cart(lat, rh, rk, rl)
    None =>
      match best_ref_g {
        Some(gv) => gv
        None =>
          if beam_hat.x.abs() < 0.9 {
            @crystal.Vec3::new(1.0, 0.0, 0.0)
          } else {
            @crystal.Vec3::new(0.0, 1.0, 0.0)
          }
      }
  }
  let x_proj = x_seed - beam_hat.scale(x_seed.dot(beam_hat))
  let det_x = match vec3_normalize(x_proj) {
    Some(v) => v
    None => {
      let alt = if beam_hat.x.abs() < 0.9 {
        @crystal.Vec3::new(1.0, 0.0, 0.0)
      } else {
        @crystal.Vec3::new(0.0, 1.0, 0.0)
      }
      vec3_normalize(alt - beam_hat.scale(alt.dot(beam_hat))).unwrap()
    }
  }
  let det_y = vec3_normalize(beam_hat.cross(det_x)).unwrap()

  let spots : Array[SaedSpot] = [
    {
      h: 0,
      k: 0,
      l: 0,
      laue_zone: 0,
      gx: 0.0,
      gy: 0.0,
      g_norm: 0.0,
      d_spacing: 0.0,
      excitation_error: 0.0,
      f_sq: 0.0,
      rel_intensity: 100.0,
    },
  ]
  for item in raw_spots {
    let (h, k, l, lz, g_vec, g_norm, sg_err, f_sq, raw_i) = item
    let rel = if max_raw_i > 0.0 { 100.0 * raw_i / max_raw_i } else { 0.0 }
    if rel < config.min_rel_intensity {
      continue
    }
    let gx = g_vec.dot(det_x)
    let gy = g_vec.dot(det_y)
    spots.push({
      h,
      k,
      l,
      laue_zone: lz,
      gx,
      gy,
      g_norm,
      d_spacing: 1.0 / g_norm,
      excitation_error: sg_err,
      f_sq,
      rel_intensity: rel,
    })
  }
  {
    zone_axis,
    voltage_kv: config.voltage_kv,
    wavelength_angstrom: wl,
    g_max: config.g_max,
    detector_x: det_x,
    detector_y: det_y,
    beam_dir: beam_hat,
    spots,
  }
}
