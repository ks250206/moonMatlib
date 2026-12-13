///|
/// Partial or full occupancy of a chemical species on a crystallographic site.
#derive(Eq, Debug)
pub struct SiteOccupancy {
  species : Species
  occupancy : Double
}

///|
pub fn SiteOccupancy::new(
  species : Species,
  occupancy~ : Double = 1.0,
) -> SiteOccupancy raise CrystalError {
  if occupancy < 0.0 || occupancy.is_nan() || occupancy.is_inf() {
    raise InvalidStructure("site occupancy must be non-negative finite")
  }
  { species, occupancy, }
}

///|
/// Crystallographic atomic site in fractional coordinates with isotropic displacement `b_iso` (A^2)
/// and optional anisotropic displacement tensor `aniso_u` (`U_ij` in A^2, CIF convention).
#derive(Eq, Debug)
pub struct Site {
  label : String
  occupancies : Array[SiteOccupancy]
  frac : Vec3
  b_iso : Double
  aniso_u : AnisoU?
}

///|
const EIGHT_PI_SQ : Double = 78.95683520871486

///|
/// Converts isotropic mean-square displacement `U_iso` (A^2) to Debye-Waller `B_iso = 8 pi^2 U_iso`.
pub fn u_iso_to_b_iso(u_iso : Double) -> Double {
  u_iso * EIGHT_PI_SQ
}

///|
/// Converts Debye-Waller `B_iso` (A^2) to `U_iso = B_iso / (8 pi^2)`.
pub fn b_iso_to_u_iso(b_iso : Double) -> Double {
  b_iso / EIGHT_PI_SQ
}

///|
/// Creates a single-species site at fractional coordinates `frac`.
pub fn Site::single(
  label : String,
  species_str : String,
  frac : Vec3,
  occupancy~ : Double = 1.0,
  b_iso~ : Double = 0.5,
  aniso_u~ : AnisoU? = None,
) -> Site raise CrystalError {
  let sp = Species::parse(species_str)
  let occ = SiteOccupancy::new(sp, occupancy~)
  { label, occupancies: [occ], frac: frac.wrap_unit(), b_iso, aniso_u, }
}

///|
/// Creates a possibly disordered / mixed-occupancy site.
pub fn Site::mixed(
  label : String,
  occupancies : Array[SiteOccupancy],
  frac : Vec3,
  b_iso~ : Double = 0.5,
  aniso_u~ : AnisoU? = None,
) -> Site raise CrystalError {
  if occupancies.is_empty() {
    raise InvalidStructure("site '\{label}' must have at least one species")
  }
  { label, occupancies, frac: frac.wrap_unit(), b_iso, aniso_u, }
}

///|
/// Returns a copy of this site with anisotropic displacement tensor `u` attached
/// and `b_iso` updated to the equivalent isotropic `B_eq(u, lattice)`.
pub fn Site::with_aniso_u(self : Site, u : AnisoU, lattice : Lattice) -> Site {
  {
    label: self.label,
    occupancies: self.occupancies,
    frac: self.frac,
    b_iso: u.b_eq(lattice),
    aniso_u: Some(u),
  }
}

///|
pub fn Site::total_occupancy(self : Site) -> Double {
  let mut sum = 0.0
  for o in self.occupancies {
    sum += o.occupancy
  }
  sum
}

///|
/// Neighbor search result for a periodic crystal structure.
#derive(Eq, Debug)
pub struct NeighborSite {
  site_index : Int32
  label : String
  image_shift : (Int32, Int32, Int32)
  displacement_cart : Vec3
  distance : Double
}

///|
/// Space-group-aware crystal structure model storing the asymmetric unit.
#derive(Debug)
pub struct CrystalStructure {
  name : String
  lattice : Lattice
  space_group : SpaceGroup
  asymmetric_sites : Array[Site]
}

///|
pub fn CrystalStructure::new(
  name : String,
  lattice : Lattice,
  space_group : SpaceGroup,
  asymmetric_sites : Array[Site],
) -> CrystalStructure {
  { name, lattice, space_group, asymmetric_sites, }
}

///|
/// Expands all asymmetric sites through the space group to obtain all sites in the
/// conventional unit cell. Disordered entries sitting on the same Wyckoff coordinate
/// (within `tol`) are merged into a single mixed-occupancy site.
pub fn CrystalStructure::expanded_sites(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> Array[Site] {
  let merged_asym : Array[Site] = []
  for s in self.asymmetric_sites {
    let mut found = -1
    for i = 0; i < merged_asym.length(); i = i + 1 {
      if frac_periodic_close(merged_asym[i].frac, s.frac, tol) {
        found = i
        break
      }
    }
    if found >= 0 {
      let existing = merged_asym[found]
      let combined : Array[SiteOccupancy] = []
      for o in existing.occupancies {
        combined.push(o)
      }
      for o in s.occupancies {
        combined.push(o)
      }
      let merged_aniso = match existing.aniso_u {
        Some(u) => Some(u)
        None => s.aniso_u
      }
      merged_asym[found] = {
        label: existing.label,
        occupancies: combined,
        frac: existing.frac,
        b_iso: existing.b_iso,
        aniso_u: merged_aniso,
      }
    } else {
      merged_asym.push(s)
    }
  }
  let expanded : Array[Site] = []
  for asym in merged_asym {
    for op in self.space_group.operations {
      let pos = op.apply_frac_wrapped(asym.frac)
      // Guard against both site-stabilizer duplicates and symmetry-equivalent asymmetric entries
      let mut dup = false
      for ex in expanded {
        if frac_periodic_close(ex.frac, pos, tol) {
          dup = true
          break
        }
      }
      if !dup {
        let transformed_aniso = match asym.aniso_u {
          Some(u) => Some(u.transform(op, self.lattice))
          None => None
        }
        expanded.push({
          label: asym.label,
          occupancies: asym.occupancies,
          frac: pos,
          b_iso: asym.b_iso,
          aniso_u: transformed_aniso,
        })
      }
    }
  }
  expanded
}

///|
/// Number of atomic sites in the expanded conventional unit cell.
pub fn CrystalStructure::num_sites(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> Int32 {
  self.expanded_sites(tol~).length()
}

///|
/// Returns the element counts (sum of occupancies per element symbol) in the conventional unit cell.
pub fn CrystalStructure::unit_cell_composition(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> Map[String, Double] {
  let counts : Map[String, Double] = Map([])
  for s in self.expanded_sites(tol~) {
    for o in s.occupancies {
      let sym = o.species.element.symbol
      let cur = counts.get(sym).unwrap_or(0.0)
      counts.set(sym, cur + o.occupancy)
    }
  }
  counts
}

///|
/// Molar mass of one conventional unit cell (g/mol).
pub fn CrystalStructure::unit_cell_molar_mass(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> Double {
  let mut mass = 0.0
  for s in self.expanded_sites(tol~) {
    for o in s.occupancies {
      mass += o.occupancy * o.species.element.atomic_weight
    }
  }
  mass
}

///|
/// Theoretical crystallographic density in g/cm^3:
/// `rho = M_cell / (N_A * V_cell * 1e-24)` where `N_A = 6.02214076e23 mol^-1`.
pub fn CrystalStructure::density_g_cm3(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> Double {
  let mass = self.unit_cell_molar_mass(tol~)
  let na_times_1e_minus_24 = 0.602214076
  mass / (na_times_1e_minus_24 * self.lattice.volume)
}

///|
fn is_orthorhombic_like(lat : Lattice) -> Bool {
  (lat.alpha - 90.0).abs() < 1.0e-6 &&
  (lat.beta - 90.0).abs() < 1.0e-6 &&
  (lat.gamma - 90.0).abs() < 1.0e-6
}

///|
/// Finds all periodic neighbor sites within `radius` (Angstrom) of expanded site `site_index`,
/// sorted by ascending distance. Uses `Quietcatalpa/kdtree` periodic acceleration in lattice-aligned
/// coordinates for orthogonal cells when `radius < min(a, b, c) / 2`, and exact reciprocal-bounded
/// periodic image search in general.
pub fn CrystalStructure::neighbors(
  self : CrystalStructure,
  site_index : Int32,
  radius : Double,
  tol~ : Double = 1.0e-4,
) -> Array[NeighborSite] raise CrystalError {
  if radius <= 0.0 {
    return []
  }
  let sites = self.expanded_sites(tol~)
  if site_index < 0 || site_index >= sites.length() {
    raise InvalidStructure(
      "site_index \{site_index} out of bounds for \{sites.length()} expanded sites",
    )
  }
  let origin_frac = sites[site_index].frac
  let lat = self.lattice
  let out : Array[NeighborSite] = []
  let min_edge = if lat.a < lat.b {
    if lat.a < lat.c {
      lat.a
    } else {
      lat.c
    }
  } else if lat.b < lat.c {
    lat.b
  } else {
    lat.c
  }
  // Fast periodic k-d tree path for orthogonal lattices within single-image half-box radius.
  // Coordinates are projected onto the orthonormal lattice axes `(wrap(u)*a, wrap(v)*b, wrap(w)*c)`
  // so rotated/reflected orthogonal bases (e.g. from Lattice::from_vectors or POSCAR) remain exact.
  if is_orthorhombic_like(lat) && radius + 1.0e-7 < 0.5 * min_edge {
    let rows : Array[Array[Double]] = []
    for s in sites {
      rows.push([
        wrap_unit_scalar(s.frac.x) * lat.a,
        wrap_unit_scalar(s.frac.y) * lat.b,
        wrap_unit_scalar(s.frac.z) * lat.c,
      ])
    }
    let pts = @kdtree.Points::from_rows(rows) catch {
      _ => raise InvalidStructure("failed to build periodic k-d tree points")
    }
    let box = @kdtree.BoxSize::PerAxis([lat.a, lat.b, lat.c])
    let tree = @kdtree.KdTree::new(pts, boxsize=box) catch {
      _ => raise InvalidStructure("failed to build periodic k-d tree")
    }
    let idxs = tree.within_radius(
      [
        wrap_unit_scalar(origin_frac.x) * lat.a,
        wrap_unit_scalar(origin_frac.y) * lat.b,
        wrap_unit_scalar(origin_frac.z) * lat.c,
      ],
      radius + 1.0e-7,
    ) catch {
      _ => raise InvalidStructure("periodic k-d tree radius query failed")
    }
    for idx32 in idxs {
      let j = idx32.to_int()
      if j == site_index {
        continue
      }
      let (df, dist) = lat.minimum_image(origin_frac, sites[j].frac)
      if dist > 1.0e-8 && dist <= radius + 1.0e-9 {
        let sx = (df.x - (sites[j].frac.x - origin_frac.x)).round().to_int()
        let sy = (df.y - (sites[j].frac.y - origin_frac.y)).round().to_int()
        let sz = (df.z - (sites[j].frac.z - origin_frac.z)).round().to_int()
        out.push({
          site_index: j,
          label: sites[j].label,
          image_shift: (sx, sy, sz),
          displacement_cart: lat.frac_to_cart(df),
          distance: dist,
        })
      }
    }
  } else {
    // Exact general triclinic search: cell image bounds from reciprocal lattice lengths
    let gs = lat.reciprocal_metric
    let nx = (radius * gs[0].sqrt()).ceil().to_int() + 1
    let ny = (radius * gs[4].sqrt()).ceil().to_int() + 1
    let nz = (radius * gs[8].sqrt()).ceil().to_int() + 1
    let r2 = (radius + 1.0e-9) * (radius + 1.0e-9)
    for j = 0; j < sites.length(); j = j + 1 {
      let base = sites[j].frac - origin_frac
      for ix = -nx; ix <= nx; ix = ix + 1 {
        for iy = -ny; iy <= ny; iy = iy + 1 {
          for iz = -nz; iz <= nz; iz = iz + 1 {
            if j == site_index && ix == 0 && iy == 0 && iz == 0 {
              continue
            }
            let df = Vec3::new(
              base.x + ix.to_double(),
              base.y + iy.to_double(),
              base.z + iz.to_double(),
            )
            let d2 = lat.frac_norm_sq(df)
            if d2 > 1.0e-16 && d2 <= r2 {
              out.push({
                site_index: j,
                label: sites[j].label,
                image_shift: (ix, iy, iz),
                displacement_cart: lat.frac_to_cart(df),
                distance: d2.sqrt(),
              })
            }
          }
        }
      }
    }
  }
  out.sort_by(fn(a, b) {
    if a.distance < b.distance {
      -1
    } else if a.distance > b.distance {
      1
    } else {
      a.site_index - b.site_index
    }
  })
  out
}

///|
/// Coordination number of expanded site `site_index` within cutoff `radius` (Angstrom).
pub fn CrystalStructure::coordination_number(
  self : CrystalStructure,
  site_index : Int32,
  radius : Double,
  tol~ : Double = 1.0e-4,
) -> Int32 raise CrystalError {
  self.neighbors(site_index, radius, tol~).length()
}
