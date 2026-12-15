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
fn has_trans(
  trans : Array[SymOp],
  tx : @rational.Rational[Int64],
  ty : @rational.Rational[Int64],
  tz : @rational.Rational[Int64],
) -> Bool {
  for t in trans {
    if t.trans[0] == tx && t.trans[1] == ty && t.trans[2] == tz {
      return true
    }
  }
  false
}

///|
fn infer_centering_from_translations(trans : Array[SymOp]) -> Centering {
  let n = trans.length()
  let z = rat(0L, 1L)
  let h = rat(1L, 2L)
  if n == 1 {
    return Primitive
  }
  if n == 4 {
    if has_trans(trans, z, h, h) &&
      has_trans(trans, h, z, h) &&
      has_trans(trans, h, h, z) {
      return Face
    }
    return Primitive
  }
  if n == 3 {
    let t1 = rat(1L, 3L)
    let t2 = rat(2L, 3L)
    // Obverse R: (2/3, 1/3, 1/3), (1/3, 2/3, 2/3)
    // Reverse R: (1/3, 2/3, 1/3), (2/3, 1/3, 2/3)
    if (has_trans(trans, t2, t1, t1) && has_trans(trans, t1, t2, t2)) ||
      (has_trans(trans, t1, t2, t1) && has_trans(trans, t2, t1, t2)) {
      return Rhombohedral
    }
    return Primitive
  }
  if n == 2 {
    if has_trans(trans, z, h, h) {
      return AFace
    }
    if has_trans(trans, h, z, h) {
      return BFace
    }
    if has_trans(trans, h, h, z) {
      return CFace
    }
    if has_trans(trans, h, h, h) {
      return Body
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
fn is_rhombohedral_group_number(number : Int32) -> Bool {
  number == 146 ||
  number == 148 ||
  number == 155 ||
  number == 160 ||
  number == 161 ||
  number == 166 ||
  number == 167
}

///|
fn trim_ascii_ws(s : String) -> String {
  let chars = s.to_array()
  let mut lo = 0
  let mut hi = chars.length()
  while lo < hi &&
        (
          chars[lo] == ' ' ||
          chars[lo] == '\t' ||
          chars[lo] == '\r' ||
          chars[lo] == '\n'
        ) {
    lo += 1
  }
  while hi > lo &&
        (
          chars[hi - 1] == ' ' ||
          chars[hi - 1] == '\t' ||
          chars[hi - 1] == '\r' ||
          chars[hi - 1] == '\n'
        ) {
    hi -= 1
  }
  let buf = StringBuilder()
  for i = lo; i < hi; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
fn ascii_lower_str(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    if ch >= 'A' && ch <= 'Z' {
      buf.write_char(Int32::unsafe_to_char(ch.to_int() + 32))
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
/// Extracts base Hermann-Mauguin symbol and optional setting/origin choice from strings such as:
/// `"Fd-3m:1"`, `"R-3m:R"`, `"F d -3 m (origin choice 1)"`, `"F d -3 m O1"`, `"R -3 m R"`, `"R -3 m (rhombohedral)"`.
fn parse_hm_and_choice(hm : String, choice : String) -> (String, String) {
  let mut base_hm = trim_ascii_ws(hm)
  let mut eff_choice = trim_ascii_ws(choice)
  // 1. Split optional ":choice" suffix
  let chars = base_hm.to_array()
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
    base_hm = trim_ascii_ws(b1.to_string())
    if eff_choice.is_empty() {
      eff_choice = trim_ascii_ws(b2.to_string())
    }
  }
  // 2. Check trailing parenthesized qualifier "(origin choice 1)", "(1)", "(R)", "(rhombohedral)", etc.
  let bchars = base_hm.to_array()
  let mut popen = -1
  let mut pclose = -1
  for i = 0; i < bchars.length(); i = i + 1 {
    if bchars[i] == '(' {
      popen = i
    } else if bchars[i] == ')' {
      pclose = i
    }
  }
  if popen > 0 && pclose == bchars.length() - 1 {
    let inside_buf = StringBuilder()
    for i = popen + 1; i < pclose; i = i + 1 {
      inside_buf.write_char(bchars[i])
    }
    let inside = ascii_lower_str(trim_ascii_ws(inside_buf.to_string()))
    let parsed_c = if inside == "1" ||
      inside == "origin 1" ||
      inside == "origin choice 1" ||
      inside == "o1" {
      "1"
    } else if inside == "2" ||
      inside == "origin 2" ||
      inside == "origin choice 2" ||
      inside == "o2" {
      "2"
    } else if inside == "r" || inside == "rhombohedral" || inside == "rhomb" {
      "R"
    } else if inside == "h" || inside == "hexagonal" || inside == "hex" {
      "H"
    } else {
      ""
    }
    if !parsed_c.is_empty() {
      let left_buf = StringBuilder()
      for i = 0; i < popen; i = i + 1 {
        left_buf.write_char(bchars[i])
      }
      base_hm = trim_ascii_ws(left_buf.to_string())
      if eff_choice.is_empty() {
        eff_choice = parsed_c
      }
    }
  }
  // 3. Check unparenthesized trailing qualifiers: "O1", "O2", "origin choice 1/2", or rhombohedral " H"/" R"
  let parts = split_whitespace(base_hm)
  if parts.length() >= 2 {
    let last_low = ascii_lower_str(parts[parts.length() - 1])
    let mut drop_count = 0
    let mut found_c = ""
    if last_low == "o1" {
      found_c = "1"
      drop_count = 1
    } else if last_low == "o2" {
      found_c = "2"
      drop_count = 1
    } else if parts.length() >= 4 &&
      ascii_lower_str(parts[parts.length() - 3]) == "origin" &&
      ascii_lower_str(parts[parts.length() - 2]) == "choice" &&
      (last_low == "1" || last_low == "2") {
      found_c = last_low
      drop_count = 3
    } else if parts.length() >= 3 &&
      ascii_lower_str(parts[parts.length() - 2]) == "origin" &&
      (last_low == "1" || last_low == "2") {
      found_c = last_low
      drop_count = 2
    } else if (last_low == "h" || last_low == "r") &&
      ascii_lower_str(parts[0]).has_prefix("r") {
      found_c = if last_low == "h" { "H" } else { "R" }
      drop_count = 1
    }
    if drop_count > 0 {
      let rebuilt = StringBuilder()
      for k = 0; k < parts.length() - drop_count; k = k + 1 {
        if k > 0 {
          rebuilt.write_char(' ')
        }
        rebuilt.write_string(parts[k])
      }
      base_hm = rebuilt.to_string()
      if eff_choice.is_empty() {
        eff_choice = found_c
      }
    }
  }
  // Normalize choice aliases ("origin choice 1" -> "1", "rhombohedral" -> "R", etc.)
  let clow = ascii_lower_str(eff_choice)
  eff_choice = if clow == "o1" ||
    clow == "origin 1" ||
    clow == "origin choice 1" {
    "1"
  } else if clow == "o2" || clow == "origin 2" || clow == "origin choice 2" {
    "2"
  } else if clow == "rhombohedral" || clow == "rhomb" {
    "R"
  } else if clow == "hexagonal" || clow == "hex" {
    "H"
  } else {
    eff_choice
  }
  (base_hm, eff_choice)
}

///|
/// Builds a `SpaceGroup` from a Hermann-Mauguin symbol (short, full, or spaced,
/// optionally with setting suffix such as `"Fd-3m:2"`, `"Fd-3m:1"`, `"R-3c:H"`, `"R-3c:R"`, `"P 2_1/c"`).
pub fn SpaceGroup::from_hm(
  hm : String,
  choice~ : String = "",
) -> SpaceGroup raise CrystalError {
  let (base_hm, eff_choice_init) = parse_hm_and_choice(hm, choice)
  let mut eff_choice = eff_choice_init
  let mut target = normalize_symbol(base_hm)
  let mut matches : Array[SpaceGroupEntry] = []
  for i = 0; i < spacegroup_table.length(); i = i + 1 {
    let e = spacegroup_table[i]
    if normalize_symbol(e.hm_short) == target ||
      normalize_symbol(e.hm_ita) == target ||
      normalize_symbol(e.hm_full) == target {
      matches.push(e)
    }
  }
  // Handle compact rhombohedral suffix without separator, e.g. "R-3mR", "R-3mH"
  if matches.is_empty() && eff_choice.is_empty() && target.length() >= 3 {
    let tchars = target.to_array()
    let last = tchars[tchars.length() - 1]
    if tchars[0] == 'r' && (last == 'r' || last == 'h') {
      let sb = StringBuilder()
      for k = 0; k < tchars.length() - 1; k = k + 1 {
        sb.write_char(tchars[k])
      }
      target = sb.to_string()
      eff_choice = if last == 'r' { "R" } else { "H" }
      let m2 : Array[SpaceGroupEntry] = []
      for i = 0; i < spacegroup_table.length(); i = i + 1 {
        let e = spacegroup_table[i]
        if normalize_symbol(e.hm_short) == target ||
          normalize_symbol(e.hm_ita) == target ||
          normalize_symbol(e.hm_full) == target {
          m2.push(e)
        }
      }
      matches = m2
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
fn hall_centering_char(hall : String) -> Char {
  let chars = hall.to_array()
  if chars.length() >= 2 && chars[0] == '-' {
    chars[1]
  } else if chars.length() >= 1 {
    chars[0]
  } else {
    'P'
  }
}

///|
fn hall_centering_matches(hall : String, centering : Centering) -> Bool {
  match (hall_centering_char(hall), centering) {
    ('P', Primitive) | ('p', Primitive) => true
    ('A', AFace) | ('a', AFace) => true
    ('B', BFace) | ('b', BFace) => true
    ('C', CFace) | ('c', CFace) => true
    ('I', Body) | ('i', Body) => true
    ('F', Face) | ('f', Face) => true
    ('R', Rhombohedral) | ('r', Rhombohedral) => true
    _ => false
  }
}

///|
fn ops_match_entry(
  key_set : Map[String, Bool],
  order : Int32,
  e : SpaceGroupEntry,
) -> Bool {
  if e.expected_order != order {
    return false
  }
  let (_, cand_ops) = parse_hall_symbol(e.hall) catch { _ => return false }
  if cand_ops.length() != order {
    return false
  }
  for op in cand_ops {
    if !key_set.contains(op.canonical_key()) {
      return false
    }
  }
  true
}

///|
fn match_hall_number_from_ops(
  ops : Array[SymOp],
  centering : Centering,
  number~ : Int32 = 0,
  hm_symbol~ : String = "",
  hall_hint~ : String = "",
) -> Int32 {
  let order = ops.length()
  let key_set : Map[String, Bool] = Map([])
  for op in ops {
    key_set.set(op.canonical_key(), true)
  }
  // 1. Fast path: verify Hall hint if provided
  if !hall_hint.is_empty() {
    let norm_hint = normalize_hall(hall_hint)
    for i = 0; i < spacegroup_table.length(); i = i + 1 {
      let e = spacegroup_table[i]
      if normalize_hall(e.hall) == norm_hint &&
        ops_match_entry(key_set, order, e) {
        return e.hall_number
      }
    }
  }
  // 2. Check entries matching IT number (preferring matching H-M symbol if given)
  if number >= 1 && number <= 230 {
    let norm_hm = if hm_symbol.is_empty() {
      ""
    } else {
      let (base, _) = parse_hm_and_choice(hm_symbol, "")
      normalize_symbol(base)
    }
    if !norm_hm.is_empty() {
      for i = 0; i < spacegroup_table.length(); i = i + 1 {
        let e = spacegroup_table[i]
        if e.number == number &&
          hall_centering_matches(e.hall, centering) &&
          (
            normalize_symbol(e.hm_short) == norm_hm ||
            normalize_symbol(e.hm_ita) == norm_hm ||
            normalize_symbol(e.hm_full) == norm_hm
          ) &&
          ops_match_entry(key_set, order, e) {
          return e.hall_number
        }
      }
    }
    for i = 0; i < spacegroup_table.length(); i = i + 1 {
      let e = spacegroup_table[i]
      if e.number == number &&
        hall_centering_matches(e.hall, centering) &&
        ops_match_entry(key_set, order, e) {
        return e.hall_number
      }
    }
  }
  // 3. Full table search filtered by order and centering
  for i = 0; i < spacegroup_table.length(); i = i + 1 {
    let e = spacegroup_table[i]
    if e.expected_order == order &&
      hall_centering_matches(e.hall, centering) &&
      ops_match_entry(key_set, order, e) {
      return e.hall_number
    }
  }
  0
}

///|
fn from_xyz_ops_with_hall_hint(
  xyz_ops : Array[String],
  number~ : Int32 = 0,
  hm_symbol~ : String = "",
  hall_hint~ : String = "",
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
  let matched_hall = match_hall_number_from_ops(
    ops,
    centering,
    number~,
    hm_symbol~,
    hall_hint~,
  )
  if matched_hall >= 1 && matched_hall <= spacegroup_table.length() {
    return SpaceGroup::from_hall_number(matched_hall)
  }
  let sys = if number >= 1 && number <= 230 {
    crystal_system_from_number(number)
  } else {
    infer_crystal_system_from_ops(ops)
  }
  build_space_group(number, 0, "", hm_symbol, "", sys, centering, ops)
}

///|
/// Builds a `SpaceGroup` from an explicit list of Jones faithful `xyz` strings
/// (e.g. from CIF `_space_group_symop_operation_xyz`), automatically closing the group
/// and matching against the canonical 530-setting ITC Hall table when applicable.
pub fn SpaceGroup::from_xyz_ops(
  xyz_ops : Array[String],
  number~ : Int32 = 0,
  hm_symbol~ : String = "",
) -> SpaceGroup raise CrystalError {
  from_xyz_ops_with_hall_hint(xyz_ops, number~, hm_symbol~)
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
/// Computes the Cartesian distance tolerance (Angstrom) corresponding to a fractional tolerance `tol`.
/// At the default `tol = 1e-4`, yields `0.022 A` (or `tol * max_edge` for very large cells),
/// collapsing 3-digit CIF special-position rounding (< 0.02 A) while never collapsing
/// distinct sites separated by > 0.05 A.
fn effective_cart_tol(lat : Lattice, tol : Double) -> Double {
  let max_edge = if lat.a >= lat.b {
    if lat.a >= lat.c {
      lat.a
    } else {
      lat.c
    }
  } else if lat.b >= lat.c {
    lat.b
  } else {
    lat.c
  }
  let t1 = tol * 220.0
  let t2 = tol * max_edge
  if t1 >= t2 {
    t1
  } else {
    t2
  }
}

///|
fn periodic_close_cart(
  lat : Lattice,
  a : Vec3,
  b : Vec3,
  cart_tol : Double,
) -> Bool {
  if frac_periodic_close(a, b, 1.0e-12) &&
    1.0e-12 * (lat.a + lat.b + lat.c) <= cart_tol {
    return true
  }
  lat.periodic_distance(a, b) <= cart_tol
}

///|
/// Snaps a fractional coordinate `frac` onto its exact site-symmetry fixed point
/// `x_snapped = (1/|G_s|) sum_{g in G_s} (g*x wrapped near x)` whenever a valid
/// stabilizer subgroup `G_s` maps `frac` within `cart_tol` (Angstrom) of itself.
fn snap_frac_to_symmetry(
  sg : SpaceGroup,
  lat : Lattice,
  frac : Vec3,
  cart_tol : Double,
) -> Vec3 {
  let wrapped = wrap_unit(frac)
  let cand : Array[SymOp] = []
  for op in sg.operations {
    let img = op.apply_frac_wrapped(wrapped)
    if periodic_close_cart(lat, img, wrapped, cart_tol) {
      cand.push(op)
    }
  }
  if cand.length() <= 1 {
    return wrapped
  }
  // Close candidate stabilizer into an exact subgroup of sg
  let stab = generate_group(cand, max_order=sg.order()) catch {
    _ => return wrapped
  }
  // A true site stabilizer cannot contain a non-identity pure lattice translation
  for op in stab {
    if op.is_pure_translation() && !op.is_identity() {
      return wrapped
    }
  }
  let mut dx = 0.0
  let mut dy = 0.0
  let mut dz = 0.0
  for op in stab {
    let img = op.apply_frac_wrapped(wrapped)
    let (df, _) = lat.minimum_image(wrapped, img)
    dx += df.x
    dy += df.y
    dz += df.z
  }
  let inv_n = 1.0 / stab.length().to_double()
  let snapped = wrap_unit(
    Vec3::new(
      wrapped.x + dx * inv_n,
      wrapped.y + dy * inv_n,
      wrapped.z + dz * inv_n,
    ),
  )
  // Verify snapped coordinate stays within cart_tol of input and is fixed by every op in stab
  if lat.periodic_distance(snapped, wrapped) > cart_tol {
    return wrapped
  }
  for op in stab {
    if lat.periodic_distance(op.apply_frac_wrapped(snapped), snapped) > 1.0e-6 {
      return wrapped
    }
  }
  snapped
}

///|
fn orbit_multiplicity_cart(
  sg : SpaceGroup,
  lat : Lattice,
  frac : Vec3,
  cart_tol : Double,
) -> Int32 {
  let snapped = snap_frac_to_symmetry(sg, lat, frac, cart_tol)
  let pts : Array[Vec3] = []
  for op in sg.operations {
    let p = op.apply_frac_wrapped(snapped)
    let mut dup = false
    for q in pts {
      if periodic_close_cart(lat, p, q, cart_tol) {
        dup = true
        break
      }
    }
    if !dup {
      pts.push(p)
    }
  }
  pts.length()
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
  let mat = @matrix.Matrix::new(3, 3, ata) catch {
    _ => raise InvalidSymOp("failed to build site-symmetry matrix")
  }
  let eig = @linalg.eigh(mat) catch {
    _ => raise InvalidSymOp("failed to compute site-symmetry eigensystem")
  }
  let dirs : Array[Vec3] = []
  for col = 0; col < 3; col = col + 1 {
    if eig.eigenvalues[col].abs() < 1.0e-8 {
      dirs.push(
        Vec3::new(
          eig.eigenvectors.unsafe_get(0, col),
          eig.eigenvectors.unsafe_get(1, col),
          eig.eigenvectors.unsafe_get(2, col),
        ),
      )
    }
  }
  {
    multiplicity: mult,
    site_symmetry_order: stab_order,
    free_directions: dirs,
  }
}
