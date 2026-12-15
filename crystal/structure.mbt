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
fn blend_aniso_u(u1 : AnisoU, w1 : Double, u2 : AnisoU, w2 : Double) -> AnisoU {
  let wt = w1 + w2
  if wt <= 0.0 {
    return u1
  }
  let f1 = w1 / wt
  let f2 = w2 / wt
  AnisoU::new(
    f1 * u1.u11 + f2 * u2.u11,
    f1 * u1.u22 + f2 * u2.u22,
    f1 * u1.u33 + f2 * u2.u33,
    f1 * u1.u12 + f2 * u2.u12,
    f1 * u1.u13 + f2 * u2.u13,
    f1 * u1.u23 + f2 * u2.u23,
  )
}

///|
/// Expands all asymmetric sites through the space group to obtain all sites in the
/// conventional unit cell. Special positions with rounded CIF coordinates (e.g. `0.333, 0.667`)
/// are snapped to their exact site-symmetry fixed-point average, and symmetry-equivalent
/// disordered entries with distinct species landing on the same orbit position are merged
/// into a single mixed-occupancy site with occupancy-weighted `b_iso` and `aniso_u`.
pub fn CrystalStructure::expanded_sites(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> Array[Site] {
  let cart_tol = effective_cart_tol(self.lattice, tol)
  let expanded : Array[Site] = []
  for asym in self.asymmetric_sites {
    let base_frac = snap_frac_to_symmetry(
      self.space_group,
      self.lattice,
      asym.frac,
      cart_tol,
    )
    // Expand this asymmetric site's own orbit first (deduplicating stabilizer self-images)
    let own_orbit : Array[(Vec3, AnisoU?)] = []
    for op in self.space_group.operations {
      let pos = op.apply_frac_wrapped(base_frac)
      let mut seen_own = false
      for item in own_orbit {
        if periodic_close_cart(self.lattice, item.0, pos, cart_tol) {
          seen_own = true
          break
        }
      }
      if !seen_own {
        let transformed_aniso = match asym.aniso_u {
          Some(u) => Some(u.transform(op, self.lattice))
          None => None
        }
        own_orbit.push((pos, transformed_aniso))
      }
    }
    // Merge orbit images into expanded cell; distinct species from different asymmetric sites
    // landing on the same orbit position are combined into mixed-occupancy sites.
    for item in own_orbit {
      let (pos, transformed_aniso) = item
      let mut found = -1
      for idx = 0; idx < expanded.length(); idx = idx + 1 {
        if periodic_close_cart(self.lattice, expanded[idx].frac, pos, cart_tol) {
          found = idx
          break
        }
      }
      if found < 0 {
        let occs_copy : Array[SiteOccupancy] = []
        for o in asym.occupancies {
          occs_copy.push(o)
        }
        expanded.push({
          label: asym.label,
          occupancies: occs_copy,
          frac: pos,
          b_iso: asym.b_iso,
          aniso_u: transformed_aniso,
        })
      } else {
        // Merge independent asymmetric-unit entries landing on the same orbit site:
        // own_orbit already deduplicated stabilizer images of `asym`, so matching species
        // from distinct entries represent independent partial occupancy contributions.
        let existing = expanded[found]
        let w_old = existing.total_occupancy()
        let w_new = asym.total_occupancy()
        let w_tot = w_old + w_new
        let merged_b_iso = if w_tot > 0.0 {
          (w_old * existing.b_iso + w_new * asym.b_iso) / w_tot
        } else {
          0.5 * (existing.b_iso + asym.b_iso)
        }
        let merged_aniso : AnisoU? = match
          (existing.aniso_u, transformed_aniso) {
          (Some(u1), Some(u2)) => Some(blend_aniso_u(u1, w_old, u2, w_new))
          (Some(u1), None) => {
            let u2 = AnisoU::from_b_iso(asym.b_iso, self.lattice)
            Some(blend_aniso_u(u1, w_old, u2, w_new))
          }
          (None, Some(u2)) => {
            let u1 = AnisoU::from_b_iso(existing.b_iso, self.lattice)
            Some(blend_aniso_u(u1, w_old, u2, w_new))
          }
          (None, None) => None
        }
        let combined : Array[SiteOccupancy] = []
        for eo in existing.occupancies {
          combined.push(eo)
        }
        for o in asym.occupancies {
          let mut merged_idx = -1
          for k = 0; k < combined.length(); k = k + 1 {
            if combined[k].species == o.species {
              merged_idx = k
              break
            }
          }
          if merged_idx >= 0 {
            combined[merged_idx] = {
              species: combined[merged_idx].species,
              occupancy: combined[merged_idx].occupancy + o.occupancy,
            }
          } else {
            combined.push(o)
          }
        }
        expanded[found] = {
          label: existing.label,
          occupancies: combined,
          frac: existing.frac,
          b_iso: merged_b_iso,
          aniso_u: merged_aniso,
        }
      }
    }
  }
  expanded
}

///|
/// Validates that no expanded site has total occupancy exceeding `1.0 + 1e-3`.
pub fn CrystalStructure::validate_occupancies(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> Unit raise CrystalError {
  for s in self.expanded_sites(tol~) {
    let tot = s.total_occupancy()
    if tot > 1.0 + 1.0e-3 {
      raise InvalidStructure(
        "merged site '\{s.label}' has total occupancy \{tot} exceeding 1.0",
      )
    }
  }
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
/// Returns the unit-cell `@composition.Composition` by summing elemental occupancies
/// across all symmetry-expanded sites (handling partial occupancies and mixed sites cleanly).
pub fn CrystalStructure::composition(
  self : CrystalStructure,
  tol~ : Double = 1.0e-4,
) -> @composition.Composition raise CrystalError {
  let counts = self.unit_cell_composition(tol~)
  let amounts : Array[(String, Double)] = []
  counts.each(fn(sym, amt) { if amt > 0.0 { amounts.push((sym, amt)) } })
  if amounts.is_empty() {
    raise InvalidStructure(
      "crystal structure '\{self.name}' has no positively occupied sites",
    )
  }
  @composition.Composition::from_amounts(amounts) catch {
    @composition.UnknownElement(msg) => raise InvalidElement(msg)
    @composition.InvalidFormula(msg)
    | @composition.InvalidAmount(msg)
    | @composition.UnbalancedBatch(msg)
    | @composition.InvalidParameter(msg) => raise InvalidStructure(msg)
  }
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
/// sorted by ascending distance. Uses `ks250206/moonScienceCore/spatial` periodic acceleration in lattice-aligned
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
    let n_sites = sites.length()
    let flat = FixedArray::make(n_sites * 3, 0.0)
    for i = 0; i < n_sites; i = i + 1 {
      let s = sites[i]
      flat.unsafe_set(i * 3, wrap_unit_scalar(s.frac.x) * lat.a)
      flat.unsafe_set(i * 3 + 1, wrap_unit_scalar(s.frac.y) * lat.b)
      flat.unsafe_set(i * 3 + 2, wrap_unit_scalar(s.frac.z) * lat.c)
    }
    let box = @spatial.BoxSize::Orthogonal([lat.a, lat.b, lat.c])
    let tree = @spatial.KdTree::from_flat(flat, 3, boxsize=box) catch {
      _ => raise InvalidStructure("failed to build periodic k-d tree")
    }
    let idxs = tree.radius_search_indices(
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
