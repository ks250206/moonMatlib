///|
/// Kinematical powder X-ray diffraction engine:
/// Laue-unique reflection generation, systematic-absence filtering,
/// complex structure factors with Debye-Waller & anomalous dispersion,
/// Lorentz-polarization factor, and March-Dollase preferred orientation.

///|
/// March-Dollase uniaxial preferred orientation model along preferred plane `(h, k, l)`.
#derive(Eq, Debug)
pub struct PreferredOrientation {
  h : Int32
  k : Int32
  l : Int32
  /// March-Dollase parameter `r`: `r = 1` isotropic, `r < 1` platy, `r > 1` needle.
  r : Double
}

///|
pub fn PreferredOrientation::new(
  h : Int32,
  k : Int32,
  l : Int32,
  r : Double,
) -> PreferredOrientation {
  { h, k, l, r, }
}

///|
/// A symmetry-unique powder reflection with precomputed Laue multiplicity.
#derive(Eq, Debug)
pub struct ReflectionIndex {
  h : Int32
  k : Int32
  l : Int32
  multiplicity : Int32
}

///|
/// Evaluated powder XRD reflection at a specific wavelength.
#derive(Debug)
pub struct Reflection {
  h : Int32
  k : Int32
  l : Int32
  d_spacing : Double
  two_theta : Double
  sin_theta_over_lambda : Double
  multiplicity : Int32
  f_re : Double
  f_im : Double
  f_sq : Double
  lp_factor : Double
  pref_orient : Double
  /// Integrated reflection intensity `m * LP * |F|^2 * P_hkl`.
  intensity : Double
}

///|
/// Configuration for powder XRD reflection generation.
#derive(Debug)
pub struct DiffractionConfig {
  radiation : Radiation
  two_theta_min : Double
  two_theta_max : Double
  /// Optional monochromator diffraction angle 2*theta_m (degrees). `None` = unpolarized Bragg-Brentano.
  monochromator_2theta : Double?
  preferred_orientation : PreferredOrientation?
  anomalous : Map[String, AnomalousDispersion]
  min_f_sq : Double
}

///|
pub fn DiffractionConfig::default(
  radiation~ : Radiation = CuKa1,
  two_theta_min~ : Double = 5.0,
  two_theta_max~ : Double = 90.0,
  monochromator_2theta~ : Double? = None,
  preferred_orientation~ : PreferredOrientation? = None,
  anomalous~ : Map[String, AnomalousDispersion] = Map([]),
  min_f_sq~ : Double = 1.0e-8,
) -> DiffractionConfig {
  {
    radiation,
    two_theta_min,
    two_theta_max,
    monochromator_2theta,
    preferred_orientation,
    anomalous,
    min_f_sq,
  }
}

///|
fn canonical_laue_hkl(
  h : Int32,
  k : Int32,
  l : Int32,
  laue_rots : Array[FixedArray[Int32]],
) -> ((Int32, Int32, Int32), Int32) {
  let seen : Map[String, Bool] = Map([])
  let mut best_h = h
  let mut best_k = k
  let mut best_l = l
  let mut first = true
  let mut count = 0
  for r in laue_rots {
    let h2 = h * r[0] + k * r[3] + l * r[6]
    let k2 = h * r[1] + k * r[4] + l * r[7]
    let l2 = h * r[2] + k * r[5] + l * r[8]
    let key = "\{h2},\{k2},\{l2}"
    if !seen.contains(key) {
      seen.set(key, true)
      count += 1
      if first ||
        h2 > best_h ||
        (h2 == best_h && k2 > best_k) ||
        (h2 == best_h && k2 == best_k && l2 > best_l) {
        best_h = h2
        best_k = k2
        best_l = l2
        first = false
      }
    }
  }
  ((best_h, best_k, best_l), count)
}

///|
/// Generates all Laue-unique, non-systematically-absent reflection indices
/// with `d_spacing >= d_min` (using Cauchy-Schwarz bounds from the lattice lengths).
pub fn generate_reflection_indices(
  lattice : @crystal.Lattice,
  space_group : @crystal.SpaceGroup,
  d_min : Double,
) -> Array[ReflectionIndex] raise XrdError {
  if d_min <= 0.0 || d_min.is_nan() || d_min.is_inf() {
    raise InvalidRange("d_min must be positive finite")
  }
  let g_max = 1.0 / d_min
  let g_max_sq = g_max * g_max + 1.0e-12
  let h_max = (g_max * lattice.a).floor().to_int() + 1
  let k_max = (g_max * lattice.b).floor().to_int() + 1
  let l_max = (g_max * lattice.c).floor().to_int() + 1
  let laue_rots = space_group.laue_rotations()
  let seen : Map[String, Bool] = Map([])
  let indices : Array[ReflectionIndex] = []
  for h = -h_max; h <= h_max; h = h + 1 {
    for k = -k_max; k <= k_max; k = k + 1 {
      for l = -l_max; l <= l_max; l = l + 1 {
        if h == 0 && k == 0 && l == 0 {
          continue
        }
        let g2 = lattice.reciprocal_length_sq(h, k, l)
        if g2 > g_max_sq {
          continue
        }
        if space_group.is_systematically_absent(h, k, l) {
          continue
        }
        let ((ch, ck, cl), mult) = canonical_laue_hkl(h, k, l, laue_rots)
        let key = "\{ch},\{ck},\{cl}"
        if !seen.contains(key) {
          seen.set(key, true)
          indices.push({ h: ch, k: ck, l: cl, multiplicity: mult, })
        }
      }
    }
  }
  indices
}

///|
/// Lorentz-polarization factor for powder diffraction (Bragg-Brentano geometry):
/// `LP(theta) = (1 + K * cos^2(2*theta)) / ((1 + K) * sin^2(theta) * cos(theta))`
/// where `K = cos^2(2*theta_m)` (`K = 1` for unpolarized radiation without monochromator).
pub fn lorentz_polarization(
  two_theta_deg : Double,
  monochromator_2theta~ : Double? = None,
) -> Double {
  let tt_rad = @units.deg_to_rad(two_theta_deg)
  let t_rad = 0.5 * tt_rad
  let s = @math.sin(t_rad)
  let c = @math.cos(t_rad)
  let c2 = @math.cos(tt_rad)
  let k_pol = match monochromator_2theta {
    Some(tm) => {
      let cm = @math.cos(@units.deg_to_rad(tm))
      cm * cm
    }
    None => 1.0
  }
  (1.0 + k_pol * c2 * c2) / ((1.0 + k_pol) * s * s * c)
}

///|
/// March-Dollase preferred orientation factor for reflection `(h, k, l)` averaged over
/// its Laue-equivalent planes.
fn march_dollase_factor(
  lattice : @crystal.Lattice,
  laue_rots : Array[FixedArray[Int32]],
  h : Int32,
  k : Int32,
  l : Int32,
  po : PreferredOrientation,
) -> Double {
  if (po.r - 1.0).abs() < 1.0e-12 {
    return 1.0
  }
  let gs = lattice.reciprocal_metric
  let ph = po.h.to_double()
  let pk = po.k.to_double()
  let pl = po.l.to_double()
  let p_norm_sq = ph * (gs[0] * ph + gs[1] * pk + gs[2] * pl) +
    pk * (gs[3] * ph + gs[4] * pk + gs[5] * pl) +
    pl * (gs[6] * ph + gs[7] * pk + gs[8] * pl)
  if p_norm_sq <= 1.0e-16 {
    return 1.0
  }
  let p_norm = p_norm_sq.sqrt()
  let r2 = po.r * po.r
  let inv_r = 1.0 / po.r
  let seen : Map[String, Bool] = Map([])
  let mut sum = 0.0
  let mut count = 0
  for rot in laue_rots {
    let h2 = h * rot[0] + k * rot[3] + l * rot[6]
    let k2 = h * rot[1] + k * rot[4] + l * rot[7]
    let l2 = h * rot[2] + k * rot[5] + l * rot[8]
    let key = "\{h2},\{k2},\{l2}"
    if seen.contains(key) {
      continue
    }
    seen.set(key, true)
    let hd = h2.to_double()
    let kd = k2.to_double()
    let ld = l2.to_double()
    let g_norm = lattice.reciprocal_length_sq(h2, k2, l2).sqrt()
    let dot_gp = hd * (gs[0] * ph + gs[1] * pk + gs[2] * pl) +
      kd * (gs[3] * ph + gs[4] * pk + gs[5] * pl) +
      ld * (gs[6] * ph + gs[7] * pk + gs[8] * pl)
    let mut cos_a = dot_gp / (g_norm * p_norm)
    if cos_a > 1.0 {
      cos_a = 1.0
    } else if cos_a < -1.0 {
      cos_a = -1.0
    }
    let cos2 = cos_a * cos_a
    let sin2 = 1.0 - cos2
    let base = r2 * cos2 + inv_r * sin2
    sum += @math.pow(base, -1.5)
    count += 1
  }
  if count > 0 {
    sum / count.to_double()
  } else {
    1.0
  }
}

///|
/// Pre-resolved atomic site scatterer entry for fast structure-factor evaluation.
priv struct ResolvedAtom {
  x : Double
  y : Double
  z : Double
  b_iso : Double
  aniso_beta : FixedArray[Double]?
  occupancy : Double
  coeffs : FormFactorCoeffs
  f_prime : Double
  f_double_prime : Double
}

///|
fn resolve_expanded_atoms(
  structure : @crystal.CrystalStructure,
  anomalous : Map[String, AnomalousDispersion],
) -> Array[ResolvedAtom] raise XrdError {
  let sites = structure.expanded_sites()
  let atoms : Array[ResolvedAtom] = []
  for site in sites {
    let aniso_beta = match site.aniso_u {
      Some(u) => Some(u.to_beta(structure.lattice))
      None => None
    }
    for occ in site.occupancies {
      if occ.occupancy <= 0.0 {
        continue
      }
      let coeffs = lookup_form_factor(occ.species)
      let anom = match anomalous.get(occ.species.label()) {
        Some(a) => a
        None =>
          anomalous
          .get(occ.species.element.symbol)
          .unwrap_or(AnomalousDispersion::zero())
      }
      atoms.push({
        x: site.frac.x,
        y: site.frac.y,
        z: site.frac.z,
        b_iso: site.b_iso,
        aniso_beta,
        occupancy: occ.occupancy,
        coeffs,
        f_prime: anom.f_prime,
        f_double_prime: anom.f_double_prime,
      })
    }
  }
  atoms
}

///|
/// Computes the complex structure factor `(F_re, F_im)` for reflection `(h, k, l)`.
pub fn structure_factor(
  structure : @crystal.CrystalStructure,
  h : Int32,
  k : Int32,
  l : Int32,
  anomalous~ : Map[String, AnomalousDispersion] = Map([]),
) -> (Double, Double) raise XrdError {
  let atoms = resolve_expanded_atoms(structure, anomalous)
  let s = structure.lattice.sin_theta_over_lambda(h, k, l)
  eval_structure_factor_fast(atoms, h, k, l, s)
}

///|
fn eval_structure_factor_fast(
  atoms : Array[ResolvedAtom],
  h : Int32,
  k : Int32,
  l : Int32,
  s : Double,
) -> (Double, Double) {
  let s2 = s * s
  let two_pi = 2.0 * @math.PI
  let hd = h.to_double()
  let kd = k.to_double()
  let ld = l.to_double()
  let mut f_re = 0.0
  let mut f_im = 0.0
  for atom in atoms {
    let f0 = atom.coeffs.eval(s)
    let dw = match atom.aniso_beta {
      Some(b) => {
        let exponent = b[0] * hd * hd +
          b[1] * kd * kd +
          b[2] * ld * ld +
          2.0 * (b[3] * hd * kd + b[4] * hd * ld + b[5] * kd * ld)
        @math.exp(-exponent)
      }
      None => @math.exp(-atom.b_iso * s2)
    }
    let w = atom.occupancy * dw
    let fr = w * (f0 + atom.f_prime)
    let fi = w * atom.f_double_prime
    let phase = two_pi * (hd * atom.x + kd * atom.y + ld * atom.z)
    let cp = @math.cos(phase)
    let sp = @math.sin(phase)
    f_re += fr * cp - fi * sp
    f_im += fr * sp + fi * cp
  }
  (f_re, f_im)
}

///|
/// Evaluates reflections for a given wavelength over a precomputed list of unique `ReflectionIndex`es.
/// Designed for fast repeated evaluation during Rietveld refinement.
pub fn evaluate_reflections(
  structure : @crystal.CrystalStructure,
  indices : Array[ReflectionIndex],
  wavelength : Double,
  two_theta_min : Double,
  two_theta_max : Double,
  monochromator_2theta~ : Double? = None,
  preferred_orientation~ : PreferredOrientation? = None,
  anomalous~ : Map[String, AnomalousDispersion] = Map([]),
  min_f_sq~ : Double = 1.0e-8,
) -> Array[Reflection] raise XrdError {
  let atoms = resolve_expanded_atoms(structure, anomalous)
  let mut has_anomalous_im = false
  if !structure.space_group.centrosymmetric {
    for atom in atoms {
      if atom.f_double_prime.abs() > 1.0e-15 {
        has_anomalous_im = true
        break
      }
    }
  }
  let laue_rots = match preferred_orientation {
    Some(_) => structure.space_group.laue_rotations()
    None => []
  }
  let out : Array[Reflection] = []
  for idx in indices {
    let g2 = structure.lattice.reciprocal_length_sq(idx.h, idx.k, idx.l)
    if g2 <= 0.0 {
      continue
    }
    let d = 1.0 / g2.sqrt()
    let sin_theta = wavelength / (2.0 * d)
    if sin_theta >= 1.0 || sin_theta <= 0.0 {
      continue
    }
    let two_theta = @units.rad_to_deg(2.0 * @math.asin(sin_theta))
    if two_theta < two_theta_min || two_theta > two_theta_max {
      continue
    }
    let s = 0.5 / d
    let (f_re, f_im) = eval_structure_factor_fast(atoms, idx.h, idx.k, idx.l, s)
    let f_sq_plus = f_re * f_re + f_im * f_im
    // In non-centrosymmetric crystals with f'' != 0, Friedel's law breaks:
    // the powder Laue-orbit average over Bijvoet pairs is (|F(hkl)|^2 + |F(-h,-k,-l)|^2) / 2.
    let f_sq = if has_anomalous_im {
      let (fm_re, fm_im) = eval_structure_factor_fast(
        atoms,
        -idx.h,
        -idx.k,
        -idx.l,
        s,
      )
      0.5 * (f_sq_plus + fm_re * fm_re + fm_im * fm_im)
    } else {
      f_sq_plus
    }
    if f_sq < min_f_sq {
      continue
    }
    let lp = lorentz_polarization(two_theta, monochromator_2theta~)
    let po = match preferred_orientation {
      Some(p) =>
        march_dollase_factor(
          structure.lattice,
          laue_rots,
          idx.h,
          idx.k,
          idx.l,
          p,
        )
      None => 1.0
    }
    let intensity = idx.multiplicity.to_double() * lp * f_sq * po
    out.push({
      h: idx.h,
      k: idx.k,
      l: idx.l,
      d_spacing: d,
      two_theta,
      sin_theta_over_lambda: s,
      multiplicity: idx.multiplicity,
      f_re,
      f_im,
      f_sq,
      lp_factor: lp,
      pref_orient: po,
      intensity,
    })
  }
  out.sort_by(fn(a, b) {
    if a.two_theta < b.two_theta {
      -1
    } else if a.two_theta > b.two_theta {
      1
    } else {
      0
    }
  })
  out
}

///|
/// Generates and evaluates all powder XRD reflections for `structure` using the primary wavelength
/// of `config.radiation`, sorted by ascending `2*theta`.
pub fn generate_reflections(
  structure : @crystal.CrystalStructure,
  config : DiffractionConfig,
) -> Array[Reflection] raise XrdError {
  if config.two_theta_min < 0.0 ||
    config.two_theta_max >= 180.0 ||
    config.two_theta_min >= config.two_theta_max {
    raise InvalidRange(
      "invalid 2theta range [\{config.two_theta_min}, \{config.two_theta_max}]",
    )
  }
  let lambda = config.radiation.wavelength_angstrom()
  let sin_max = @math.sin(@units.deg_to_rad(0.5 * config.two_theta_max))
  let d_min = lambda / (2.0 * sin_max)
  let indices = generate_reflection_indices(
    structure.lattice,
    structure.space_group,
    d_min,
  )
  evaluate_reflections(
    structure,
    indices,
    lambda,
    config.two_theta_min,
    config.two_theta_max,
    monochromator_2theta=config.monochromator_2theta,
    preferred_orientation=config.preferred_orientation,
    anomalous=config.anomalous,
    min_f_sq=config.min_f_sq,
  )
}
