///|
/// Crystallographic space group containing metadata and exact symmetry operations.
#derive(Debug)
pub struct SpaceGroup {
  number : Int32
  hall_number : Int32
  hall : String
  hm_symbol : String
  choice : String
  crystal_system : CrystalSystem
  centering : Centering
  centrosymmetric : Bool
  operations : Array[SymOp]
  centering_translations : Array[SymOp]
}

///|
/// Crystal system corresponding to International Tables space-group number (1..230).
pub fn crystal_system_from_number(
  number : Int32,
) -> CrystalSystem raise CrystalError {
  if number < 1 || number > 230 {
    raise UnknownSpaceGroup(
      "space-group number must be in 1..230, got \{number}",
    )
  }
  if number <= 2 {
    Triclinic
  } else if number <= 15 {
    Monoclinic
  } else if number <= 74 {
    Orthorhombic
  } else if number <= 142 {
    Tetragonal
  } else if number <= 167 {
    Trigonal
  } else if number <= 194 {
    Hexagonal
  } else {
    Cubic
  }
}

///|
fn infer_crystal_system_from_ops(ops : Array[SymOp]) -> CrystalSystem {
  let mut has_6 = false
  let mut has_4 = false
  let mut count_3 = 0
  let mut count_2 = 0
  let seen_rot : Map[String, Bool] = Map([])
  for op in ops {
    let key = rot_key(op.rot)
    if seen_rot.contains(key) {
      continue
    }
    seen_rot.set(key, true)
    let det = op.det()
    let tr = op.trace()
    // Proper rotation or improper rotation order from (det, trace)
    let proper_tr = if det == 1 { tr } else { -tr }
    if proper_tr == 2 {
      has_6 = true
    } else if proper_tr == 1 {
      has_4 = true
    } else if proper_tr == 0 {
      count_3 += 1
    } else if proper_tr == -1 {
      count_2 += 1
    }
  }
  if count_3 >= 8 {
    Cubic
  } else if has_6 {
    Hexagonal
  } else if count_3 >= 2 {
    Trigonal
  } else if has_4 {
    Tetragonal
  } else if count_2 >= 3 {
    Orthorhombic
  } else if count_2 >= 1 {
    Monoclinic
  } else {
    Triclinic
  }
}

///|
fn rot_key(r : FixedArray[Int32]) -> String {
  let buf = StringBuilder()
  for i = 0; i < 9; i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(r[i].to_string())
  }
  buf.to_string()
}

///|
fn infer_centering_from_translations(trans : Array[SymOp]) -> Centering {
  let n = trans.length()
  if n == 1 {
    return Primitive
  }
  if n == 4 {
    return Face
  }
  if n == 3 {
    return Rhombohedral
  }
  if n == 2 {
    let h = rat(1L, 2L)
    let z = rat(0L, 1L)
    for t in trans {
      if t.is_identity() {
        continue
      }
      if t.trans[0] == z && t.trans[1] == h && t.trans[2] == h {
        return AFace
      }
      if t.trans[0] == h && t.trans[1] == z && t.trans[2] == h {
        return BFace
      }
      if t.trans[0] == h && t.trans[1] == h && t.trans[2] == z {
        return CFace
      }
      if t.trans[0] == h && t.trans[1] == h && t.trans[2] == h {
        return Body
      }
    }
  }
  Primitive
}

///|
fn build_space_group(
  number : Int32,
  hall_number : Int32,
  hall : String,
  hm_symbol : String,
  choice : String,
  crystal_system : CrystalSystem,
  centering : Centering,
  operations : Array[SymOp],
) -> SpaceGroup {
  let mut centro = false
  let translations : Array[SymOp] = []
  for op in operations {
    if op.is_inversion_rotation() {
      centro = true
    }
    if op.is_pure_translation() {
      translations.push(op)
    }
  }
  {
    number,
    hall_number,
    hall,
    hm_symbol,
    choice,
    crystal_system,
    centering,
    centrosymmetric: centro,
    operations,
    centering_translations: translations,
  }
}

///|
fn normalize_symbol(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    if ch == ' ' || ch == '\t' || ch == '_' || ch == '\r' || ch == '\n' {
      continue
    }
    if ch >= 'A' && ch <= 'Z' {
      buf.write_char(Int32::unsafe_to_char(ch.to_int() + 32))
    } else if ch == '=' {
      buf.write_char('"')
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
fn normalize_hall(s : String) -> String {
  let parts = split_whitespace(s)
  let buf = StringBuilder()
  for i = 0; i < parts.length(); i = i + 1 {
    if i > 0 {
      buf.write_char(' ')
    }
    for ch in parts[i] {
      if ch == '=' {
        buf.write_char('"')
      } else {
        buf.write_char(ch)
      }
    }
  }
  buf.to_string()
}

///|
/// Builds a `SpaceGroup` from an ITC Hall setting number `1..530`.
pub fn SpaceGroup::from_hall_number(
  hall_number : Int32,
) -> SpaceGroup raise CrystalError {
  if hall_number < 1 || hall_number > spacegroup_table.length() {
    raise UnknownSpaceGroup(
      "hall_number must be in 1..\{spacegroup_table.length()}, got \{hall_number}",
    )
  }
  let e = spacegroup_table[hall_number - 1]
  let (centering, ops) = parse_hall_symbol(e.hall)
  let sys = crystal_system_from_number(e.number)
  build_space_group(
    e.number,
    e.hall_number,
    e.hall,
    e.hm_short,
    e.choice,
    sys,
    centering,
    ops,
  )
}

///|
/// Builds a `SpaceGroup` directly from any valid Hall symbol (e.g. `"-F 4vw 2vw 3"`).
pub fn SpaceGroup::from_hall(hall : String) -> SpaceGroup raise CrystalError {
  let norm = normalize_hall(hall)
  for i = 0; i < spacegroup_table.length(); i = i + 1 {
    let e = spacegroup_table[i]
    if normalize_hall(e.hall) == norm {
      return SpaceGroup::from_hall_number(e.hall_number)
    }
  }
  let (centering, ops) = parse_hall_symbol(hall)
  let sys = infer_crystal_system_from_ops(ops)
  build_space_group(0, 0, norm, "", "", sys, centering, ops)
}

///|
/// Builds a `SpaceGroup` from its International Tables number (`1..230`).
/// When `choice` is omitted, selects the modern ITC/CIF standard setting:
/// - origin choice `"2"` (centrosymmetric origin) if available,
/// - hexagonal axes `"H"` for rhombohedral R-centered groups,
/// - otherwise the standard first ITC setting (e.g. monoclinic unique axis `b`, cell choice `1`).
pub fn SpaceGroup::from_number(
  number : Int32,
  choice~ : String = "",
) -> SpaceGroup raise CrystalError {
  if number < 1 || number > 230 {
    raise UnknownSpaceGroup(
      "space-group number must be in 1..230, got \{number}",
    )
  }
  let matches : Array[SpaceGroupEntry] = []
  for i = 0; i < spacegroup_table.length(); i = i + 1 {
    let e = spacegroup_table[i]
    if e.number == number {
      matches.push(e)
    }
  }
  if matches.is_empty() {
    raise UnknownSpaceGroup("no table entry for space group \{number}")
  }
  if !choice.is_empty() {
    let target = normalize_symbol(choice)
    for e in matches {
      if normalize_symbol(e.choice) == target {
        return SpaceGroup::from_hall_number(e.hall_number)
      }
    }
    raise UnknownSpaceGroup(
      "choice '\{choice}' not found for space group \{number}",
    )
  }
  // Prefer origin choice 2 or hexagonal setting H when available
  for e in matches {
    if e.choice == "2" || e.choice == "H" {
      return SpaceGroup::from_hall_number(e.hall_number)
    }
  }
  SpaceGroup::from_hall_number(matches[0].hall_number)
}

///|
/// Builds a `SpaceGroup` from a Hermann-Mauguin symbol (short, full, or spaced,
/// optionally with setting suffix such as `"Fd-3m:2"`, `"R-3c:H"`, `"R-3c:R"`, `"P 2_1/c"`).
pub fn SpaceGroup::from_hm(
  hm : String,
  choice~ : String = "",
) -> SpaceGroup raise CrystalError {
  // Split optional ":choice" suffix
  let mut base_hm = hm
  let mut eff_choice = choice
  let chars = hm.to_array()
  let mut colon = -1
  for i = 0; i < chars.length(); i = i + 1 {
    if chars[i] == ':' {
      colon = i
      break
    }
  }
  if colon >= 0 {
    let b1 = StringBuilder()
    let b2 = StringBuilder()
    for i = 0; i < colon; i = i + 1 {
      b1.write_char(chars[i])
    }
    for i = colon + 1; i < chars.length(); i = i + 1 {
      b2.write_char(chars[i])
    }
    base_hm = b1.to_string()
    if eff_choice.is_empty() {
      eff_choice = b2.to_string()
    }
  }
  let target = normalize_symbol(base_hm)
  let matches : Array[SpaceGroupEntry] = []
  for i = 0; i < spacegroup_table.length(); i = i + 1 {
    let e = spacegroup_table[i]
    if normalize_symbol(e.hm_short) == target ||
      normalize_symbol(e.hm_ita) == target ||
      normalize_symbol(e.hm_full) == target {
      matches.push(e)
    }
  }
  if matches.is_empty() {
    raise UnknownSpaceGroup("unknown Hermann-Mauguin symbol '\{hm}'")
  }
  if !eff_choice.is_empty() {
    let c_target = normalize_symbol(eff_choice)
    for e in matches {
      if normalize_symbol(e.choice) == c_target {
        return SpaceGroup::from_hall_number(e.hall_number)
      }
    }
    raise UnknownSpaceGroup(
      "choice '\{eff_choice}' not found for Hermann-Mauguin symbol '\{hm}'",
    )
  }
  for e in matches {
    if e.choice == "2" || e.choice == "H" {
      return SpaceGroup::from_hall_number(e.hall_number)
    }
  }
  SpaceGroup::from_hall_number(matches[0].hall_number)
}

///|
/// Builds a `SpaceGroup` from an explicit list of Jones faithful `xyz` strings
/// (e.g. from CIF `_space_group_symop_operation_xyz`), automatically closing the group.
pub fn SpaceGroup::from_xyz_ops(
  xyz_ops : Array[String],
  number~ : Int32 = 0,
  hm_symbol~ : String = "",
) -> SpaceGroup raise CrystalError {
  if xyz_ops.is_empty() {
    raise InvalidSymOp("cannot construct space group from empty operation list")
  }
  let gens : Array[SymOp] = []
  for s in xyz_ops {
    gens.push(SymOp::parse_xyz(s))
  }
  let ops = generate_group(gens)
  let translations : Array[SymOp] = []
  for op in ops {
    if op.is_pure_translation() {
      translations.push(op)
    }
  }
  let centering = infer_centering_from_translations(translations)
  let sys = if number >= 1 && number <= 230 {
    crystal_system_from_number(number)
  } else {
    infer_crystal_system_from_ops(ops)
  }
  build_space_group(number, 0, "", hm_symbol, "", sys, centering, ops)
}

///|
/// Total number of symmetry operations in the conventional unit cell (group order).
pub fn SpaceGroup::order(self : SpaceGroup) -> Int32 {
  self.operations.length()
}

///|
/// Distinct rotation matrices of the crystallographic point group.
pub fn SpaceGroup::point_group_rotations(
  self : SpaceGroup,
) -> Array[FixedArray[Int32]] {
  let seen : Map[String, Bool] = Map([])
  let rots : Array[FixedArray[Int32]] = []
  for op in self.operations {
    let k = rot_key(op.rot)
    if !seen.contains(k) {
      seen.set(k, true)
      rots.push(op.rot)
    }
  }
  rots
}

///|
/// Distinct rotation matrices of the Laue group (`point_group ∪ (-1) * point_group`),
/// governing Friedel-equivalent diffraction intensities.
pub fn SpaceGroup::laue_rotations(
  self : SpaceGroup,
) -> Array[FixedArray[Int32]] {
  let seen : Map[String, Bool] = Map([])
  let rots : Array[FixedArray[Int32]] = []
  for op in self.operations {
    let k1 = rot_key(op.rot)
    if !seen.contains(k1) {
      seen.set(k1, true)
      rots.push(op.rot)
    }
    let neg = neg_rot(op.rot)
    let k2 = rot_key(neg)
    if !seen.contains(k2) {
      seen.set(k2, true)
      rots.push(neg)
    }
  }
  rots
}

///|
/// Exact systematic-absence check for reflection `(h, k, l)`.
/// A reflection is systematically absent if any space-group operation `(W, w)`
/// leaves `h` invariant (`h * W = h`) while imparting a non-integer phase shift (`h . w ∉ Z`).
/// Covers all centering, screw-axis, and glide-plane extinctions across all 230 space groups.
pub fn SpaceGroup::is_systematically_absent(
  self : SpaceGroup,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Bool {
  for op in self.operations {
    let (h2, k2, l2) = op.apply_hkl(h, k, l)
    if h2 == h && k2 == k && l2 == l {
      let phase = op.phase_cycles(h, k, l)
      if !@rational.is_integer(phase) {
        return true
      }
    }
  }
  false
}

///|
/// Returns all distinct Laue-equivalent Miller indices `(h', k', l')` for `(h, k, l)`.
pub fn SpaceGroup::equivalent_hkls(
  self : SpaceGroup,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Array[(Int32, Int32, Int32)] {
  let seen : Map[String, Bool] = Map([])
  let res : Array[(Int32, Int32, Int32)] = []
  let rots = self.laue_rotations()
  for r in rots {
    let h2 = h * r[0] + k * r[3] + l * r[6]
    let k2 = h * r[1] + k * r[4] + l * r[7]
    let l2 = h * r[2] + k * r[5] + l * r[8]
    let key = "\{h2},\{k2},\{l2}"
    if !seen.contains(key) {
      seen.set(key, true)
      res.push((h2, k2, l2))
    }
  }
  res
}

///|
/// Powder diffraction reflection multiplicity `m_{hkl}` under the Laue group.
pub fn SpaceGroup::multiplicity_hkl(
  self : SpaceGroup,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Int32 {
  self.equivalent_hkls(h, k, l).length()
}

///|
fn frac_periodic_close(a : Vec3, b : Vec3, tol : Double) -> Bool {
  wrap_half_scalar(a.x - b.x).abs() <= tol &&
  wrap_half_scalar(a.y - b.y).abs() <= tol &&
  wrap_half_scalar(a.z - b.z).abs() <= tol
}

///|
/// Returns the site-symmetry stabilizer subgroup `G_x = { g ∈ G | g(x) ≡ x (mod 1) }`.
pub fn SpaceGroup::site_symmetry(
  self : SpaceGroup,
  frac : Vec3,
  tol~ : Double = 1.0e-4,
) -> Array[SymOp] {
  let stab : Array[SymOp] = []
  for op in self.operations {
    let img = op.apply_frac(frac)
    if frac_periodic_close(img, frac, tol) {
      stab.push(op)
    }
  }
  stab
}

///|
/// Expands a fractional coordinate under all space-group operations, deduplicating
/// periodic images within `tol` (in fractional units). The returned length is the Wyckoff multiplicity.
pub fn SpaceGroup::expand_position(
  self : SpaceGroup,
  frac : Vec3,
  tol~ : Double = 1.0e-4,
) -> Array[Vec3] {
  let pts : Array[Vec3] = []
  for op in self.operations {
    let p = op.apply_frac_wrapped(frac)
    let mut dup = false
    for q in pts {
      if frac_periodic_close(p, q, tol) {
        dup = true
        break
      }
    }
    if !dup {
      pts.push(p)
    }
  }
  pts
}

///|
/// Wyckoff multiplicity of a site at fractional coordinate `frac`.
pub fn SpaceGroup::site_multiplicity(
  self : SpaceGroup,
  frac : Vec3,
  tol~ : Double = 1.0e-4,
) -> Int32 {
  self.expand_position(frac, tol~).length()
}

///|
/// Allowed displacement subspace for refining a Wyckoff site without breaking space-group symmetry.
/// Any symmetry-preserving displacement has the form `delta_frac = sum_i c_i * free_directions[i]`.
#derive(Debug)
pub struct SitePositionConstraint {
  multiplicity : Int32
  site_symmetry_order : Int32
  /// Orthonormal basis vectors in fractional-coordinate space for free refinement directions (0..3).
  free_directions : Array[Vec3]
}

///|
/// Computes the exact linear refinement constraints for a site at `frac` from its site-symmetry subgroup:
/// free directions are the nullspace of stacked `(W - I)` for all `W ∈ G_x` (solved via `@linalg.svd`).
pub fn SpaceGroup::site_position_constraint(
  self : SpaceGroup,
  frac : Vec3,
  tol~ : Double = 1.0e-4,
) -> SitePositionConstraint raise CrystalError {
  let stab = self.site_symmetry(frac, tol~)
  let mult = self.expand_position(frac, tol~).length()
  let stab_order = stab.length()
  if stab_order <= 1 {
    return {
      multiplicity: mult,
      site_symmetry_order: stab_order,
      free_directions: [
        Vec3::new(1.0, 0.0, 0.0),
        Vec3::new(0.0, 1.0, 0.0),
        Vec3::new(0.0, 0.0, 1.0),
      ],
    }
  }
  // Build A^T A = sum_{W in G_x} (W - I)^T (W - I) (3x3 symmetric PSD matrix)
  // Nullspace of A equals zero-eigenvalue eigenvectors of A^T A!
  let ata : Array[Double] = Array::make(9, 0.0)
  for op in stab {
    let w = op.rot
    let d = FixedArray::make(9, 0.0)
    for r = 0; r < 3; r = r + 1 {
      for c = 0; c < 3; c = c + 1 {
        d[r * 3 + c] = (w[r * 3 + c] - (if r == c { 1 } else { 0 })).to_double()
      }
    }
    for i = 0; i < 3; i = i + 1 {
      for j = 0; j < 3; j = j + 1 {
        let mut s = 0.0
        for k = 0; k < 3; k = k + 1 {
          s += d[k * 3 + i] * d[k * 3 + j]
        }
        ata[i * 3 + j] += s
      }
    }
  }
  let mat = @linalg.Matrix::new(3, 3, ata)
  let (evals, evecs) = @linalg.eig_sym(mat) catch {
    _ => raise InvalidSymOp("failed to compute site-symmetry eigensystem")
  }
  let dirs : Array[Vec3] = []
  for col = 0; col < 3; col = col + 1 {
    if evals.get(col).abs() < 1.0e-8 {
      dirs.push(
        Vec3::new(evecs.get(0, col), evecs.get(1, col), evecs.get(2, col)),
      )
    }
  }
  {
    multiplicity: mult,
    site_symmetry_order: stab_order,
    free_directions: dirs,
  }
}
