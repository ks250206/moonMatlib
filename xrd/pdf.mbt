///|
/// X-ray total scattering Pair Distribution Function (PDF) `G(r)` simulator
/// (Egami & Billinge, *Underneath the Bragg Peaks*):
/// computes exact periodic pair distances weighted by Waasmaier-Kirfel X-ray scattering powers
/// `f_i(0) * f_j(0) / <f(0)>^2`, correlated thermal Gaussian broadening, finite-`Q_max`
/// sinc termination ripples, and instrumental resolution damping `Q_damp`.

///|
/// Configuration for reduced Pair Distribution Function `G(r)` simulation.
#derive(Debug)
pub struct PdfConfig {
  r_min : Double
  r_max : Double
  r_step : Double
  /// Momentum transfer cutoff `Q_max` in A^-1 (e.g. 25.0 A^-1 for synchrotron, 0.0 = infinite Q).
  q_max : Double
  /// Instrumental reciprocal-space resolution damping `Q_damp` in A^-1 (default 0.04 A^-1).
  q_damp : Double
  /// Correlated atomic motion parameter `delta1` (A, linear sharpening `sqrt(1 - delta1/r)`).
  delta1 : Double
  /// Correlated atomic motion parameter `delta2` (A^2, quadratic sharpening `sqrt(1 - delta2/r^2)`).
  delta2 : Double
}

///|
pub fn PdfConfig::default(
  r_min~ : Double = 1.0,
  r_max~ : Double = 10.0,
  r_step~ : Double = 0.02,
  q_max~ : Double = 25.0,
  q_damp~ : Double = 0.04,
  delta1~ : Double = 0.0,
  delta2~ : Double = 0.0,
) -> PdfConfig {
  { r_min, r_max, r_step, q_max, q_damp, delta1, delta2, }
}

///|
/// Simulated X-ray Pair Distribution Function dataset.
#derive(Debug)
pub struct PdfPattern {
  r : Array[Double]
  /// Reduced PDF `G(r) = R(r)/r - 4 * pi * r * rho0` (A^-2).
  g_of_r : Array[Double]
  /// Radial distribution function `R(r)` (A^-1).
  rdf_of_r : Array[Double]
  /// Atomic number density `rho0 = N / V` (atoms / A^3).
  rho0 : Double
}

///|
/// Simulates the X-ray reduced Pair Distribution Function `G(r)` for `structure`.
pub fn simulate_pdf(
  structure : @crystal.CrystalStructure,
  config~ : PdfConfig = PdfConfig::default(),
) -> PdfPattern raise XrdError {
  if config.r_step <= 0.0 || config.r_max <= config.r_min {
    raise InvalidRange("invalid PDF r-range")
  }
  let sites = structure.expanded_sites()
  if sites.is_empty() {
    raise InvalidRange("structure has no atomic sites for PDF simulation")
  }
  let n_sites = sites.length()
  // Compute Q=0 X-ray scattering power f_i(0) and isotropic U_iso for each expanded site
  let f0_site : Array[Double] = []
  let u_site : Array[Double] = []
  let occ_site : Array[Double] = []
  let mut total_atoms = 0.0
  let mut sum_f0 = 0.0
  for s in sites {
    let mut f0_eff = 0.0
    let mut occ_tot = 0.0
    for o in s.occupancies {
      let c = lookup_form_factor(o.species)
      f0_eff += o.occupancy * c.eval(0.0)
      occ_tot += o.occupancy
    }
    f0_site.push(f0_eff)
    occ_site.push(occ_tot)
    total_atoms += occ_tot
    sum_f0 += f0_eff
    let u_val = match s.aniso_u {
      Some(u) => u.u_eq(structure.lattice)
      None => @crystal.b_iso_to_u_iso(s.b_iso)
    }
    u_site.push(if u_val > 1.0e-5 { u_val } else { 0.004 })
  }
  let avg_f0 = sum_f0 / total_atoms
  let avg_f0_sq = avg_f0 * avg_f0
  let rho0 = total_atoms / structure.lattice.volume
  let half_w_ang = if config.q_max > 0.0 {
    (24.0 * @math.PI / config.q_max).max(8.0).min(24.0)
  } else {
    0.0
  }
  let pad = if config.q_max > 0.0 { half_w_ang + 1.0 } else { 1.0 }
  let r_search = config.r_max + pad
  // Build internal fine grid starting near 0 up to r_max + pad for clean sinc convolution
  let dr = config.r_step
  let r_ext_max = config.r_max + pad
  let n_ext = (r_ext_max / dr).ceil().to_int() + 1
  let rdf_ext : Array[Double] = Array::make(n_ext, 0.0)
  let inv_sqrt_2pi = 1.0 / (2.0 * @math.PI).sqrt()
  for i = 0; i < n_sites; i = i + 1 {
    let nbs = structure.neighbors(i, r_search) catch {
      _ => raise InvalidRange("neighbor search failed during PDF calculation")
    }
    let fi = f0_site[i]
    let ui = u_site[i]
    for nb in nbs {
      let j = nb.site_index
      let rij = nb.distance
      if rij < 0.1 {
        continue
      }
      let fj = f0_site[j]
      let uj = u_site[j]
      let mut corr = 1.0 - config.delta1 / rij - config.delta2 / (rij * rij)
      if corr < 0.05 {
        corr = 0.05
      }
      let sigma = ((ui + uj) * corr).sqrt()
      let w_ij = fi * fj / (total_atoms * avg_f0_sq)
      let lo = ((rij - 4.5 * sigma) / dr).floor().to_int()
      let hi = ((rij + 4.5 * sigma) / dr).ceil().to_int()
      let i_lo = if lo < 1 { 1 } else { lo }
      let i_hi = if hi >= n_ext { n_ext - 1 } else { hi }
      let norm = w_ij * inv_sqrt_2pi / sigma
      let inv_2s2 = 1.0 / (2.0 * sigma * sigma)
      for k = i_lo; k <= i_hi; k = k + 1 {
        let rk = k.to_double() * dr
        let d = rk - rij
        rdf_ext[k] += norm * @math.exp(-d * d * inv_2s2)
      }
    }
  }
  // Reduced PDF before Q_max termination: G_ideal(r) = R(r)/r - 4*pi*r*rho0
  let g_ext : Array[Double] = Array::make(n_ext, 0.0)
  let four_pi_rho0 = 4.0 * @math.PI * rho0
  for k = 1; k < n_ext; k = k + 1 {
    let rk = k.to_double() * dr
    g_ext[k] = rdf_ext[k] / rk - four_pi_rho0 * rk
  }
  // Output grid [r_min, r_max] with optional finite-Q_max sinc convolution & Q_damp envelope
  let r_out : Array[Double] = []
  let g_out : Array[Double] = []
  let rdf_out : Array[Double] = []
  let n_out = ((config.r_max - config.r_min) / dr + 1.0e-9).floor().to_int() + 1
  for m = 0; m < n_out; m = m + 1 {
    let rm = config.r_min + m.to_double() * dr
    r_out.push(rm)
    let damp = if config.q_damp > 0.0 {
      @math.exp(-0.5 * config.q_damp * config.q_damp * rm * rm)
    } else {
      1.0
    }
    let idx_f = rm / dr
    let idx_i = idx_f.round().to_int()
    let rdf_val = if idx_i >= 0 && idx_i < n_ext { rdf_ext[idx_i] } else { 0.0 }
    rdf_out.push(rdf_val)
    if config.q_max > 0.0 {
      // Convolve G_ideal(r') with odd-extended sinc kernel
      // sin(Q_max*(r - r')) / (pi*(r - r')) - sin(Q_max*(r + r')) / (pi*(r + r'))
      // over a wide half-window >= max(8 A, 24*pi/Q_max) with a smooth outer Tukey taper
      // (flat 1.0 on inner 65%, raised-cosine taper on outer 35%) to eliminate boxcar baseline bias.
      let half_w = (half_w_ang / dr).ceil().to_int()
      let taper_start = 0.65 * half_w_ang
      let taper_span = half_w_ang - taper_start
      let k0 = if idx_i - half_w < 1 { 1 } else { idx_i - half_w }
      let k1 = if idx_i + half_w >= n_ext { n_ext - 1 } else { idx_i + half_w }
      let mut conv = 0.0
      for k = k0; k <= k1; k = k + 1 {
        let rk = k.to_double() * dr
        let d = rm - rk
        let ad = d.abs()
        if ad >= half_w_ang {
          continue
        }
        let w_dir = if ad <= taper_start {
          1.0
        } else {
          0.5 * (1.0 + @math.cos(@math.PI * (ad - taper_start) / taper_span))
        }
        let sinc = if ad < 1.0e-12 {
          config.q_max / @math.PI
        } else {
          @math.sin(config.q_max * d) / (@math.PI * d)
        }
        // Symmetric odd-extension reflection term -sin(Q_max*(r + r'))/(pi*(r + r'))
        let s_sum = rm + rk
        let w_ref = if s_sum <= taper_start {
          1.0
        } else if s_sum >= half_w_ang {
          0.0
        } else {
          0.5 * (1.0 + @math.cos(@math.PI * (s_sum - taper_start) / taper_span))
        }
        let sinc_ref = if w_ref > 0.0 {
          @math.sin(config.q_max * s_sum) / (@math.PI * s_sum)
        } else {
          0.0
        }
        conv += g_ext[k] * (w_dir * sinc - w_ref * sinc_ref) * dr
      }
      g_out.push(conv * damp)
    } else {
      let g_val = if idx_i >= 0 && idx_i < n_ext { g_ext[idx_i] } else { 0.0 }
      g_out.push(g_val * damp)
    }
  }
  { r: r_out, g_of_r: g_out, rdf_of_r: rdf_out, rho0, }
}
