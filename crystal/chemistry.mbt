///|
/// Crystal-chemical structure analysis:
/// - Periodic bond-length & bond-angle geometry
/// - Coordination polyhedron distortion metrics (Baur distortion index, effective CN, angle variance)
/// - Bond Valence Sum (BVS) structural validation using Brown & Altermatt (1985) / Brese & O'Keeffe (1991) parameters.

///|
/// A periodic chemical bond between expanded site `site_i` and periodic image of `site_j`.
#derive(Eq, Debug)
pub struct BondInfo {
  site_i : Int32
  site_j : Int32
  label_i : String
  label_j : String
  species_i : String
  species_j : String
  length : Double
  image_shift : (Int32, Int32, Int32)
}

///|
/// Quantitative geometric descriptors of a coordination polyhedron around a central site.
#derive(Debug)
pub struct PolyhedronMetrics {
  center_index : Int32
  center_label : String
  center_species : String
  coordination_number : Int32
  /// Hoppe (1979) effective coordination number (ECoN).
  effective_cn : Double
  mean_bond_length : Double
  min_bond_length : Double
  max_bond_length : Double
  /// Baur (1974) bond-length distortion index `D = (1/n) sum_i |l_i - l_mean| / l_mean`.
  distortion_index : Double
  /// Robinson (1971) bond-angle variance `sigma^2 = (1/(m-1)) sum (theta_i - theta_0)^2` (deg^2),
  /// computed relative to ideal tetrahedral (109.4712 deg) for CN=4 or octahedral (90 deg) for CN=6.
  angle_variance : Double
  bond_lengths : Array[Double]
  angles_deg : Array[Double]
}

///|
/// Bond Valence Sum (BVS) calculation result for an expanded crystallographic site.
#derive(Debug)
pub struct BvsResult {
  site_index : Int32
  label : String
  species : String
  formal_charge : Int32
  /// Sum of bond valences `V = sum_j exp((R0 - R_ij) / B)`.
  bvs : Double
  /// Difference `bvs - |formal_charge|` (close to 0 for well-refined inorganic crystals).
  deviation : Double
  num_bonds : Int32
}

///|
/// Computes all unique periodic bonds in the expanded unit cell with length in `[min_dist, cutoff]` (A).
pub fn CrystalStructure::compute_bonds(
  self : CrystalStructure,
  cutoff~ : Double = 3.0,
  min_dist~ : Double = 0.4,
) -> Array[BondInfo] raise CrystalError {
  let sites = self.expanded_sites()
  let n = sites.length()
  let bonds : Array[BondInfo] = []
  for i = 0; i < n; i = i + 1 {
    let nbs = self.neighbors(i, cutoff)
    let sp_i = sites[i].occupancies[0].species.label()
    for nb in nbs {
      if nb.distance < min_dist {
        continue
      }
      // Deduplicate undirected pairs: keep i < j, or (i == j and lexicographically positive shift)
      let (sx, sy, sz) = nb.image_shift
      let keep = if i < nb.site_index {
        true
      } else if i == nb.site_index {
        sx > 0 || (sx == 0 && sy > 0) || (sx == 0 && sy == 0 && sz > 0)
      } else {
        false
      }
      if keep {
        let sp_j = sites[nb.site_index].occupancies[0].species.label()
        bonds.push({
          site_i: i,
          site_j: nb.site_index,
          label_i: sites[i].label,
          label_j: nb.label,
          species_i: sp_i,
          species_j: sp_j,
          length: nb.distance,
          image_shift: nb.image_shift,
        })
      }
    }
  }
  bonds
}

///|
/// Computes coordination polyhedron geometry metrics around expanded site `site_index`
/// using all periodic neighbors within `cutoff` (A), optionally filtered to `ligand_element`
/// (e.g. `"O"` for oxide polyhedra).
pub fn CrystalStructure::coordination_polyhedron(
  self : CrystalStructure,
  site_index : Int32,
  cutoff~ : Double = 2.6,
  ligand_element~ : String = "",
) -> PolyhedronMetrics raise CrystalError {
  let sites = self.expanded_sites()
  if site_index < 0 || site_index >= sites.length() {
    raise InvalidStructure("site_index \{site_index} out of bounds")
  }
  let center = sites[site_index]
  let all_nbs = self.neighbors(site_index, cutoff)
  let ligs : Array[NeighborSite] = []
  for nb in all_nbs {
    if !ligand_element.is_empty() {
      let elem = sites[nb.site_index].occupancies[0].species.element.symbol
      if elem != ligand_element {
        continue
      }
    }
    ligs.push(nb)
  }
  let cn = ligs.length()
  if cn == 0 {
    return {
      center_index: site_index,
      center_label: center.label,
      center_species: center.occupancies[0].species.label(),
      coordination_number: 0,
      effective_cn: 0.0,
      mean_bond_length: 0.0,
      min_bond_length: 0.0,
      max_bond_length: 0.0,
      distortion_index: 0.0,
      angle_variance: 0.0,
      bond_lengths: [],
      angles_deg: [],
    }
  }
  let lengths : Array[Double] = []
  let mut sum_l = 0.0
  let mut min_l = ligs[0].distance
  let mut max_l = ligs[0].distance
  for nb in ligs {
    lengths.push(nb.distance)
    sum_l += nb.distance
    if nb.distance < min_l {
      min_l = nb.distance
    }
    if nb.distance > max_l {
      max_l = nb.distance
    }
  }
  let mean_l = sum_l / cn.to_double()
  // Baur distortion index D
  let mut sum_dev = 0.0
  for l in lengths {
    sum_dev += (l - mean_l).abs()
  }
  let distortion_index = if mean_l > 0.0 {
    sum_dev / (cn.to_double() * mean_l)
  } else {
    0.0
  }
  // Hoppe Effective Coordination Number (ECoN) iterative average l_av
  let mut l_av = min_l
  for _iter = 0; _iter < 25; _iter = _iter + 1 {
    let mut num = 0.0
    let mut den = 0.0
    for l in lengths {
      let ratio = l / l_av
      let r6 = ratio * ratio * ratio * ratio * ratio * ratio
      let w = @math.exp(1.0 - r6)
      num += l * w
      den += w
    }
    if den > 1.0e-15 {
      l_av = num / den
    }
  }
  let mut econ = 0.0
  for l in lengths {
    let ratio = l / l_av
    let r6 = ratio * ratio * ratio * ratio * ratio * ratio
    econ += @math.exp(1.0 - r6)
  }
  // Ligand-center-ligand bond angles
  let angles : Array[Double] = []
  for a = 0; a < cn; a = a + 1 {
    for b = a + 1; b < cn; b = b + 1 {
      let va = ligs[a].displacement_cart
      let vb = ligs[b].displacement_cart
      let cos_t = @numeric.clamp(
        va.dot(vb) / (ligs[a].distance * ligs[b].distance),
        -1.0,
        1.0,
      )
      angles.push(@units.rad_to_deg(@math.acos(cos_t)))
    }
  }
  // Robinson bond-angle variance:
  // For CN=6 octahedron, use the 12 cis angles (< 135 deg) vs 90 deg;
  // For CN=4 tetrahedron, use all 6 angles vs 109.4712206 deg;
  // Otherwise use variance around mean angle.
  let angle_variance = if cn == 6 {
    let mut s2 = 0.0
    let mut cnt = 0
    for ang in angles {
      if ang < 135.0 {
        let d = ang - 90.0
        s2 += d * d
        cnt += 1
      }
    }
    if cnt > 1 {
      s2 / (cnt - 1).to_double()
    } else {
      0.0
    }
  } else if cn == 4 {
    let ideal = 109.47122063449069
    let mut s2 = 0.0
    for ang in angles {
      let d = ang - ideal
      s2 += d * d
    }
    if angles.length() > 1 {
      s2 / (angles.length() - 1).to_double()
    } else {
      0.0
    }
  } else if angles.length() > 1 {
    let mut m_ang = 0.0
    for ang in angles {
      m_ang += ang
    }
    m_ang /= angles.length().to_double()
    let mut s2 = 0.0
    for ang in angles {
      let d = ang - m_ang
      s2 += d * d
    }
    s2 / (angles.length() - 1).to_double()
  } else {
    0.0
  }
  {
    center_index: site_index,
    center_label: center.label,
    center_species: center.occupancies[0].species.label(),
    coordination_number: cn,
    effective_cn: econ,
    mean_bond_length: mean_l,
    min_bond_length: min_l,
    max_bond_length: max_l,
    distortion_index,
    angle_variance,
    bond_lengths: lengths,
    angles_deg: angles,
  }
}

///|
/// Looks up Brown & Altermatt (1985) / Brese & O'Keeffe (1991) bond-valence parameters `(R0, B)`
/// in Angstrom for a `(cation_species, anion_species)` pair (order-independent).
/// Standard universal `B = 0.37` A unless specified otherwise.
pub fn lookup_bvs_params(sp_a : Species, sp_b : Species) -> (Double, Double)? {
  let check = fn(cat : Species, an : Species) -> (Double, Double)? {
    let ce = cat.element.symbol
    let cq = cat.charge
    let ae = an.element.symbol
    let aq = an.charge
    // Oxides (anion O / O2-)
    if ae == "O" && (aq == -2 || aq == 0) {
      let r0 : Double? = match (ce, cq) {
        ("Li", 1) | ("Li", 0) => Some(1.466)
        ("Na", 1) | ("Na", 0) => Some(1.803)
        ("K", 1) | ("K", 0) => Some(2.132)
        ("Mg", 2) | ("Mg", 0) => Some(1.693)
        ("Ca", 2) | ("Ca", 0) => Some(1.967)
        ("Sr", 2) | ("Sr", 0) => Some(2.118)
        ("Ba", 2) | ("Ba", 0) => Some(2.285)
        ("Al", 3) | ("Al", 0) => Some(1.651)
        ("Si", 4) | ("Si", 0) => Some(1.624)
        ("P", 5) | ("P", 0) => Some(1.617)
        ("Ti", 4) | ("Ti", 0) => Some(1.815)
        ("Ti", 3) => Some(1.791)
        ("V", 5) => Some(1.803)
        ("V", 4) => Some(1.784)
        ("V", 3) => Some(1.743)
        ("Cr", 3) => Some(1.724)
        ("Mn", 2) => Some(1.790)
        ("Mn", 3) => Some(1.760)
        ("Mn", 4) => Some(1.753)
        ("Fe", 2) => Some(1.734)
        ("Fe", 3) | ("Fe", 0) => Some(1.759)
        ("Co", 2) => Some(1.692)
        ("Co", 3) => Some(1.700)
        ("Ni", 2) | ("Ni", 0) => Some(1.654)
        ("Cu", 1) => Some(1.593)
        ("Cu", 2) | ("Cu", 0) => Some(1.679)
        ("Zn", 2) | ("Zn", 0) => Some(1.704)
        ("Ga", 3) | ("Ga", 0) => Some(1.730)
        ("Ge", 4) | ("Ge", 0) => Some(1.748)
        ("Y", 3) | ("Y", 0) => Some(2.019)
        ("Zr", 4) | ("Zr", 0) => Some(1.937)
        ("Nb", 5) | ("Nb", 0) => Some(1.911)
        ("Sn", 4) | ("Sn", 0) => Some(1.905)
        ("La", 3) | ("La", 0) => Some(2.172)
        ("Ce", 3) => Some(2.151)
        ("Ce", 4) | ("Ce", 0) => Some(2.028)
        ("Pb", 2) => Some(2.112)
        ("Bi", 3) | ("Bi", 0) => Some(2.094)
        _ => None
      }
      match r0 {
        Some(v) => return Some((v, 0.37))
        None => ()
      }
    }
    // Fluorides (F / F-)
    if ae == "F" && (aq == -1 || aq == 0) {
      let r0 : Double? = match (ce, cq) {
        ("Li", 1) | ("Li", 0) => Some(1.36)
        ("Na", 1) | ("Na", 0) => Some(1.677)
        ("K", 1) | ("K", 0) => Some(1.992)
        ("Mg", 2) | ("Mg", 0) => Some(1.578)
        ("Ca", 2) | ("Ca", 0) => Some(1.842)
        ("Al", 3) | ("Al", 0) => Some(1.545)
        ("Fe", 3) => Some(1.65)
        _ => None
      }
      match r0 {
        Some(v) => return Some((v, 0.37))
        None => ()
      }
    }
    // Chlorides (Cl / Cl-)
    if ae == "Cl" && (aq == -1 || aq == 0) {
      let r0 : Double? = match (ce, cq) {
        ("Li", 1) | ("Li", 0) => Some(1.91)
        ("Na", 1) | ("Na", 0) => Some(2.15)
        ("K", 1) | ("K", 0) => Some(2.519)
        ("Mg", 2) | ("Mg", 0) => Some(2.08)
        ("Ca", 2) | ("Ca", 0) => Some(2.37)
        ("Cs", 1) | ("Cs", 0) => Some(2.791)
        ("Pb", 2) => Some(2.53)
        _ => None
      }
      match r0 {
        Some(v) => return Some((v, 0.37))
        None => ()
      }
    }
    // Sulfides (S / S2-)
    if ae == "S" && (aq == -2 || aq == 0) {
      let r0 : Double? = match (ce, cq) {
        ("Zn", 2) | ("Zn", 0) => Some(2.09)
        ("Cd", 2) | ("Cd", 0) => Some(2.29)
        ("Fe", 2) => Some(2.16)
        ("Cu", 1) => Some(1.86)
        ("Pb", 2) => Some(2.55)
        _ => None
      }
      match r0 {
        Some(v) => return Some((v, 0.37))
        None => ()
      }
    }
    // Nitrides (N / N3-)
    if ae == "N" && (aq == -3 || aq == 0) {
      let r0 : Double? = match (ce, cq) {
        ("Al", 3) | ("Al", 0) => Some(1.79)
        ("Ga", 3) | ("Ga", 0) => Some(1.84)
        ("Si", 4) | ("Si", 0) => Some(1.77)
        ("Ti", 3) => Some(1.93)
        _ => None
      }
      match r0 {
        Some(v) => return Some((v, 0.37))
        None => ()
      }
    }
    None
  }
  match check(sp_a, sp_b) {
    Some(p) => Some(p)
    None => check(sp_b, sp_a)
  }
}

///|
/// Computes the Bond Valence Sum (BVS) `V = sum_j exp((R0 - R_ij) / B)` for expanded site
/// `site_index` over all oppositely-charged / tabulated neighbors within `cutoff` (A).
pub fn CrystalStructure::bond_valence_sum(
  self : CrystalStructure,
  site_index : Int32,
  cutoff~ : Double = 3.2,
) -> BvsResult raise CrystalError {
  let sites = self.expanded_sites()
  if site_index < 0 || site_index >= sites.length() {
    raise InvalidStructure("site_index \{site_index} out of bounds")
  }
  let center = sites[site_index]
  let sp_c = center.occupancies[0].species
  let nbs = self.neighbors(site_index, cutoff)
  let mut bvs = 0.0
  let mut num_bonds = 0
  for nb in nbs {
    let other = sites[nb.site_index]
    for occ in other.occupancies {
      match lookup_bvs_params(sp_c, occ.species) {
        Some((r0, b)) => {
          // Skip homonuclear pairs
          if sp_c.element.symbol == occ.species.element.symbol {
            continue
          }
          bvs += occ.occupancy * @math.exp((r0 - nb.distance) / b)
          num_bonds += 1
        }
        None => ()
      }
    }
  }
  let q_abs = if sp_c.charge < 0 { -sp_c.charge } else { sp_c.charge }
  {
    site_index,
    label: center.label,
    species: sp_c.label(),
    formal_charge: sp_c.charge,
    bvs,
    deviation: bvs - q_abs.to_double(),
    num_bonds,
  }
}

///|
/// Computes Bond Valence Sum validation results for each unique asymmetric-unit site.
pub fn CrystalStructure::bvs_report(
  self : CrystalStructure,
  cutoff~ : Double = 3.2,
) -> Array[BvsResult] raise CrystalError {
  let exp = self.expanded_sites()
  let out : Array[BvsResult] = []
  let seen_labels : Map[String, Bool] = Map([])
  for i = 0; i < exp.length(); i = i + 1 {
    let lbl = exp[i].label
    if !seen_labels.contains(lbl) {
      seen_labels.set(lbl, true)
      out.push(self.bond_valence_sum(i, cutoff~))
    }
  }
  out
}
