///|
/// Crystal structure I/O for DFT and atomistic simulation formats:
/// - VASP `POSCAR` / `CONTCAR` (VASP 4 & 5, Direct / Cartesian, Selective Dynamics)
/// - Quantum ESPRESSO (`pw.x`) input (`.in` / `.pwi`) and relaxation output logs
/// - Extended XYZ (`EXTXYZ`) with `Lattice="..."` metadata (ASE / OVITO compatible)

///|
fn io_split_lines(s : String) -> Array[String] {
  let out : Array[String] = []
  let buf = StringBuilder()
  for ch in s {
    if ch == '\n' {
      out.push(buf.to_string())
      buf.reset()
    } else if ch != '\r' {
      buf.write_char(ch)
    }
  }
  let tail = buf.to_string()
  if !tail.is_empty() || out.is_empty() {
    out.push(tail)
  }
  out
}

///|
fn io_trim(s : String) -> String {
  let chars = s.to_array()
  let mut lo = 0
  let mut hi = chars.length()
  while lo < hi && (chars[lo] == ' ' || chars[lo] == '\t' || chars[lo] == '\r') {
    lo += 1
  }
  while hi > lo &&
        (chars[hi - 1] == ' ' || chars[hi - 1] == '\t' || chars[hi - 1] == '\r') {
    hi -= 1
  }
  let buf = StringBuilder()
  for i = lo; i < hi; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
fn io_split_ws(s : String) -> Array[String] {
  let out : Array[String] = []
  let buf = StringBuilder()
  for ch in s {
    if ch == ' ' || ch == '\t' || ch == '\r' {
      let tok = buf.to_string()
      if !tok.is_empty() {
        out.push(tok)
        buf.reset()
      }
    } else {
      buf.write_char(ch)
    }
  }
  let tail = buf.to_string()
  if !tail.is_empty() {
    out.push(tail)
  }
  out
}

///|
fn io_lowercase(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    let code = ch.to_int()
    if code >= 65 && code <= 90 {
      buf.write_char(Int32::unsafe_to_char(code + 32))
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
fn io_parse_double(s : String) -> Double raise CrystalError {
  // Handle Fortran 'd'/'D' exponents (common in QE input/output!)
  let clean = StringBuilder()
  for ch in s {
    if ch == 'd' || ch == 'D' {
      clean.write_char('e')
    } else if ch != ',' && ch != ';' && ch != '\'' && ch != '"' {
      clean.write_char(ch)
    }
  }
  let t = io_trim(clean.to_string())
  @string.parse_double(t) catch {
    _ => raise InvalidStructure("invalid floating-point number '\{s}'")
  }
}

///|
fn io_parse_int(s : String) -> Int32 raise CrystalError {
  let clean = StringBuilder()
  for ch in s {
    if ch != ',' && ch != ';' {
      clean.write_char(ch)
    }
  }
  let t = io_trim(clean.to_string())
  @string.parse_int(t) catch {
    _ => raise InvalidStructure("invalid integer '\{s}'")
  }
}

///|
fn io_is_int_token(s : String) -> Bool {
  let t = io_trim(s)
  if t.is_empty() {
    return false
  }
  let chars = t.to_array()
  let start = if chars[0] == '+' || chars[0] == '-' { 1 } else { 0 }
  if start >= chars.length() {
    return false
  }
  for i = start; i < chars.length(); i = i + 1 {
    let c = chars[i].to_int()
    if c < 48 || c > 57 {
      return false
    }
  }
  true
}

// ---------------------------------------------------------------------------
// 1. VASP POSCAR / CONTCAR
// ---------------------------------------------------------------------------

///|
/// Parses a VASP 4 or VASP 5 `POSCAR` / `CONTCAR` string into a P1 `CrystalStructure`.
/// Supports positive scaling factors, negative target-volume scaling, optional
/// `Selective dynamics`, and both `Direct` and `Cartesian` coordinates.
/// For VASP 4 files lacking an element-symbol line, pass `species_override`.
pub fn CrystalStructure::from_poscar(
  input : String,
  species_override~ : Array[String] = [],
) -> CrystalStructure raise CrystalError {
  let lines = io_split_lines(input)
  if lines.length() < 8 {
    raise InvalidStructure("POSCAR has fewer than 8 lines")
  }
  let comment = io_trim(lines[0])
  let scale_raw = io_parse_double(io_trim(lines[1]))
  let parse_vec = fn(line : String) -> Vec3 raise CrystalError {
    let toks = io_split_ws(line)
    if toks.length() < 3 {
      raise InvalidStructure("POSCAR lattice vector line has < 3 numbers")
    }
    Vec3::new(
      io_parse_double(toks[0]),
      io_parse_double(toks[1]),
      io_parse_double(toks[2]),
    )
  }
  let a0 = parse_vec(lines[2])
  let b0 = parse_vec(lines[3])
  let c0 = parse_vec(lines[4])
  let raw_vol = a0.dot(b0.cross(c0)).abs()
  if raw_vol < 1.0e-12 {
    raise InvalidLattice("POSCAR lattice vectors are linearly dependent")
  }
  let scale = if scale_raw < 0.0 {
    @math.pow(-scale_raw / raw_vol, 1.0 / 3.0)
  } else {
    scale_raw
  }
  let lattice = Lattice::from_vectors(
    a0.scale(scale),
    b0.scale(scale),
    c0.scale(scale),
  )
  let mut idx = 5
  let line5_toks = io_split_ws(lines[idx])
  if line5_toks.is_empty() {
    raise InvalidStructure("POSCAR missing species/counts on line 6")
  }
  let species_names : Array[String] = []
  let counts : Array[Int32] = []
  if !io_is_int_token(line5_toks[0]) {
    // VASP 5 format: species symbols on line 6, counts on line 7
    for tok in line5_toks {
      species_names.push(tok)
    }
    idx += 1
    if idx >= lines.length() {
      raise InvalidStructure("POSCAR missing atom counts line")
    }
    let cnt_toks = io_split_ws(lines[idx])
    for tok in cnt_toks {
      counts.push(io_parse_int(tok))
    }
  } else {
    // VASP 4 format: counts directly on line 6
    for tok in line5_toks {
      counts.push(io_parse_int(tok))
    }
    if species_override.length() == counts.length() {
      for sp in species_override {
        species_names.push(sp)
      }
    } else {
      raise InvalidStructure(
        "VASP 4 POSCAR without element line requires species_override",
      )
    }
  }
  if species_names.length() != counts.length() {
    raise InvalidStructure(
      "POSCAR species count (\{species_names.length()}) != atom counts (\{counts.length()})",
    )
  }
  idx += 1
  if idx >= lines.length() {
    raise InvalidStructure("POSCAR missing coordinate mode line")
  }
  // Optional Selective dynamics line
  let mut mode_line = io_lowercase(io_trim(lines[idx]))
  if mode_line.has_prefix("s") {
    idx += 1
    if idx >= lines.length() {
      raise InvalidStructure("POSCAR missing Direct/Cartesian line")
    }
    mode_line = io_lowercase(io_trim(lines[idx]))
  }
  let is_cartesian = mode_line.has_prefix("c") || mode_line.has_prefix("k")
  idx += 1
  let sites : Array[Site] = []
  let mut total_expected = 0
  for c in counts {
    total_expected += c
  }
  let mut sp_i = 0
  let mut sp_rem = if counts.is_empty() { 0 } else { counts[0] }
  let mut sp_counter = 0
  for a = 0; a < total_expected; a = a + 1 {
    while sp_rem <= 0 && sp_i + 1 < counts.length() {
      sp_i += 1
      sp_rem = counts[sp_i]
      sp_counter = 0
    }
    if idx >= lines.length() {
      raise InvalidStructure(
        "POSCAR ended early: expected \{total_expected} atoms, got \{a}",
      )
    }
    let toks = io_split_ws(lines[idx])
    idx += 1
    if toks.length() < 3 {
      raise InvalidStructure("POSCAR coordinate line has < 3 numbers")
    }
    let v = Vec3::new(
      io_parse_double(toks[0]),
      io_parse_double(toks[1]),
      io_parse_double(toks[2]),
    )
    let frac = if is_cartesian {
      lattice.cart_to_frac(v.scale(scale))
    } else {
      v
    }
    sp_counter += 1
    let sp = species_names[sp_i]
    sites.push(Site::single("\{sp}\{sp_counter}", sp, frac))
    sp_rem -= 1
  }
  let sg = SpaceGroup::from_hall_number(1)
  let name = if comment.is_empty() { "POSCAR" } else { comment }
  CrystalStructure::new(name, lattice, sg, sites)
}

///|
/// Serializes this crystal structure (expanded to the full unit cell) into VASP 5 `POSCAR` format.
pub fn CrystalStructure::to_poscar(
  self : CrystalStructure,
  cartesian~ : Bool = false,
) -> String {
  let sites = self.expanded_sites()
  // Group sites by primary element symbol preserving first-seen order
  let species_order : Array[String] = []
  let grouped : Map[String, Array[Site]] = Map([])
  for s in sites {
    let sym = s.occupancies[0].species.element.symbol
    match grouped.get(sym) {
      Some(arr) => arr.push(s)
      None => {
        species_order.push(sym)
        grouped.set(sym, [s])
      }
    }
  }
  let out = StringBuilder()
  let title = if self.name.is_empty() { "moonMatlib" } else { self.name }
  out.write_string("\{title}\n")
  out.write_string("1.000000000000\n")
  let m = self.lattice.matrix
  out.write_string("  \{m[0]}  \{m[1]}  \{m[2]}\n")
  out.write_string("  \{m[3]}  \{m[4]}  \{m[5]}\n")
  out.write_string("  \{m[6]}  \{m[7]}  \{m[8]}\n")
  for i = 0; i < species_order.length(); i = i + 1 {
    if i > 0 {
      out.write_char(' ')
    }
    out.write_string("  \{species_order[i]}")
  }
  out.write_char('\n')
  for i = 0; i < species_order.length(); i = i + 1 {
    if i > 0 {
      out.write_char(' ')
    }
    let cnt = grouped.get(species_order[i]).unwrap().length()
    out.write_string("  \{cnt}")
  }
  out.write_char('\n')
  out.write_string(if cartesian { "Cartesian\n" } else { "Direct\n" })
  for sym in species_order {
    for s in grouped.get(sym).unwrap() {
      let v = if cartesian { self.lattice.frac_to_cart(s.frac) } else { s.frac }
      out.write_string("  \{v.x}  \{v.y}  \{v.z}\n")
    }
  }
  out.to_string()
}

// ---------------------------------------------------------------------------
// 2. Quantum ESPRESSO (pw.x) Input & Relaxation Output
// ---------------------------------------------------------------------------

///|
fn qe_strip_comment(line : String) -> String {
  let buf = StringBuilder()
  for ch in line {
    if ch == '!' || ch == '#' {
      break
    }
    buf.write_char(ch)
  }
  buf.to_string()
}

///|
/// Extracts `key = value` pairs from Quantum ESPRESSO namelists (`&SYSTEM`, etc.).
fn qe_extract_namelist_kv(lines : Array[String]) -> Map[String, String] {
  let kv : Map[String, String] = Map([])
  let mut in_nl = false
  for raw in lines {
    let line = io_trim(qe_strip_comment(raw))
    if line.is_empty() {
      continue
    }
    if line.has_prefix("&") {
      in_nl = true
      continue
    }
    if in_nl && (line == "/" || line.has_prefix("/")) {
      in_nl = false
      continue
    }
    if !in_nl {
      continue
    }
    // Split by ',' while respecting simple quoted values
    let chars = line.to_array()
    let segs : Array[String] = []
    let cur = StringBuilder()
    let mut in_q = false
    for ch in chars {
      if ch == '\'' || ch == '"' {
        in_q = !in_q
        cur.write_char(ch)
      } else if ch == ',' && !in_q {
        segs.push(cur.to_string())
        cur.reset()
      } else {
        cur.write_char(ch)
      }
    }
    let tail = cur.to_string()
    if !tail.is_empty() {
      segs.push(tail)
    }
    for seg in segs {
      let sc = seg.to_array()
      let mut eq = -1
      for i = 0; i < sc.length(); i = i + 1 {
        if sc[i] == '=' {
          eq = i
          break
        }
      }
      if eq > 0 {
        let kb = StringBuilder()
        for i = 0; i < eq; i = i + 1 {
          kb.write_char(sc[i])
        }
        let vb = StringBuilder()
        for i = eq + 1; i < sc.length(); i = i + 1 {
          vb.write_char(sc[i])
        }
        let kb_raw = io_lowercase(io_trim(kb.to_string()))
        let key_buf = StringBuilder()
        for ch in kb_raw {
          if ch != ' ' && ch != '\t' {
            key_buf.write_char(ch)
          }
        }
        let key = key_buf.to_string()
        let val = io_trim(vb.to_string())
        if !key.is_empty() && !val.is_empty() {
          kv.set(key, val)
        }
      }
    }
  }
  kv
}

///|
fn qe_card_unit(header_lower : String) -> String {
  if header_lower.contains("angstrom") {
    "angstrom"
  } else if header_lower.contains("bohr") {
    "bohr"
  } else if header_lower.contains("crystal") {
    "crystal"
  } else {
    "alat"
  }
}

///|
/// Builds lattice from Quantum ESPRESSO `ibrav != 0` convention (`Modules/latgen.f90` & `abc2celldm.f90`).
/// Supports `celldm(1..6)` (Bohr + ratios + cosines) and crystallographic `A, B, C, cosAB, cosAC, cosBC` (Angstrom).
fn qe_lattice_from_ibrav(
  ibrav : Int32,
  alat_ang : Double,
  kv : Map[String, String],
) -> Lattice raise CrystalError {
  let celldm = fn(i : Int32) -> Double raise CrystalError {
    match kv.get("celldm(\{i})") {
      Some(v) => io_parse_double(v)
      None => 0.0
    }
  }
  let b_over_a = match kv.get("b") {
    Some(v) => io_parse_double(v) / alat_ang
    None => celldm(2)
  }
  let c_over_a = match kv.get("c") {
    Some(v) => io_parse_double(v) / alat_ang
    None => celldm(3)
  }
  let a = alat_ang
  let b = a * b_over_a
  let c = a * c_over_a
  match ibrav {
    1 => Lattice::cubic(a)
    2 =>
      Lattice::from_vectors(
        Vec3::new(-0.5 * a, 0.0, 0.5 * a),
        Vec3::new(0.0, 0.5 * a, 0.5 * a),
        Vec3::new(-0.5 * a, 0.5 * a, 0.0),
      )
    3 =>
      Lattice::from_vectors(
        Vec3::new(0.5 * a, 0.5 * a, 0.5 * a),
        Vec3::new(-0.5 * a, 0.5 * a, 0.5 * a),
        Vec3::new(-0.5 * a, -0.5 * a, 0.5 * a),
      )
    -3 =>
      Lattice::from_vectors(
        Vec3::new(-0.5 * a, 0.5 * a, 0.5 * a),
        Vec3::new(0.5 * a, -0.5 * a, 0.5 * a),
        Vec3::new(0.5 * a, 0.5 * a, -0.5 * a),
      )
    4 => Lattice::hexagonal(a, c)
    5 => {
      // Trigonal R (3-fold axis along z): QE abc2celldm maps cosAB -> celldm(4)
      let c4 = match kv.get("cosab") {
        Some(v) => io_parse_double(v)
        None =>
          match kv.get("celldm(4)") {
            Some(v) => io_parse_double(v)
            None =>
              match kv.get("cosbc") {
                Some(v) => io_parse_double(v)
                None => 0.0
              }
          }
      }
      if c4 <= -0.5 || c4 >= 1.0 {
        raise InvalidLattice(
          "QE ibrav=5 requires -0.5 < cos(gamma) < 1.0, got \{c4}",
        )
      }
      let tx = ((1.0 - c4) / 2.0).sqrt()
      let ty = ((1.0 - c4) / 6.0).sqrt()
      let tz = ((1.0 + 2.0 * c4) / 3.0).sqrt()
      Lattice::from_vectors(
        Vec3::new(a * tx, -a * ty, a * tz),
        Vec3::new(0.0, 2.0 * a * ty, a * tz),
        Vec3::new(-a * tx, -a * ty, a * tz),
      )
    }
    -5 => {
      // Trigonal R (3-fold axis along [111]): QE latgen.f90
      let c4 = match kv.get("cosab") {
        Some(v) => io_parse_double(v)
        None =>
          match kv.get("celldm(4)") {
            Some(v) => io_parse_double(v)
            None =>
              match kv.get("cosbc") {
                Some(v) => io_parse_double(v)
                None => 0.0
              }
          }
      }
      if c4 <= -0.5 || c4 >= 1.0 {
        raise InvalidLattice(
          "QE ibrav=-5 requires -0.5 < cos(gamma) < 1.0, got \{c4}",
        )
      }
      let ty = ((1.0 - c4) / 6.0).sqrt()
      let tz = ((1.0 + 2.0 * c4) / 3.0).sqrt()
      let ap = a / 3.0.sqrt()
      let sqrt2 = 2.0.sqrt()
      let u = tz - 2.0 * sqrt2 * ty
      let v = tz + sqrt2 * ty
      Lattice::from_vectors(
        Vec3::new(ap * u, ap * v, ap * v),
        Vec3::new(ap * v, ap * u, ap * v),
        Vec3::new(ap * v, ap * v, ap * u),
      )
    }
    6 => Lattice::tetragonal(a, c)
    7 =>
      Lattice::from_vectors(
        Vec3::new(0.5 * a, -0.5 * a, 0.5 * c),
        Vec3::new(0.5 * a, 0.5 * a, 0.5 * c),
        Vec3::new(-0.5 * a, -0.5 * a, 0.5 * c),
      )
    8 => Lattice::orthorhombic(a, b, c)
    9 =>
      Lattice::from_vectors(
        Vec3::new(0.5 * a, 0.5 * b, 0.0),
        Vec3::new(-0.5 * a, 0.5 * b, 0.0),
        Vec3::new(0.0, 0.0, c),
      )
    -9 =>
      Lattice::from_vectors(
        Vec3::new(0.5 * a, -0.5 * b, 0.0),
        Vec3::new(0.5 * a, 0.5 * b, 0.0),
        Vec3::new(0.0, 0.0, c),
      )
    10 =>
      Lattice::from_vectors(
        Vec3::new(0.5 * a, 0.0, 0.5 * c),
        Vec3::new(0.5 * a, 0.5 * b, 0.0),
        Vec3::new(0.0, 0.5 * b, 0.5 * c),
      )
    11 =>
      Lattice::from_vectors(
        Vec3::new(0.5 * a, 0.5 * b, 0.5 * c),
        Vec3::new(-0.5 * a, 0.5 * b, 0.5 * c),
        Vec3::new(-0.5 * a, -0.5 * b, 0.5 * c),
      )
    12 => {
      // Monoclinic P, unique axis c (QE ibrav=12: celldm(4) = cosAB = cos(gamma))
      let cg = match kv.get("cosab") {
        Some(v) => io_parse_double(v)
        None => celldm(4)
      }
      if cg.abs() >= 1.0 {
        raise InvalidLattice("QE ibrav=12 requires |cos(gamma)| < 1.0")
      }
      let sg = (1.0 - cg * cg).sqrt()
      Lattice::from_vectors(
        Vec3::new(a, 0.0, 0.0),
        Vec3::new(b * cg, b * sg, 0.0),
        Vec3::new(0.0, 0.0, c),
      )
    }
    -12 => {
      // Monoclinic P, unique axis b (QE ibrav=-12: celldm(5) = cosAC = cos(beta))
      let cb = match kv.get("cosac") {
        Some(v) => io_parse_double(v)
        None => celldm(5)
      }
      if cb.abs() >= 1.0 {
        raise InvalidLattice("QE ibrav=-12 requires |cos(beta)| < 1.0")
      }
      let sb = (1.0 - cb * cb).sqrt()
      Lattice::from_vectors(
        Vec3::new(a, 0.0, 0.0),
        Vec3::new(0.0, b, 0.0),
        Vec3::new(c * cb, 0.0, c * sb),
      )
    }
    13 => {
      // Monoclinic base-centered, unique axis c (QE ibrav=13: celldm(4) = cosAB = cos(gamma))
      let cg = match kv.get("cosab") {
        Some(v) => io_parse_double(v)
        None => celldm(4)
      }
      if cg.abs() >= 1.0 {
        raise InvalidLattice("QE ibrav=13 requires |cos(gamma)| < 1.0")
      }
      let sg = (1.0 - cg * cg).sqrt()
      Lattice::from_vectors(
        Vec3::new(0.5 * a, 0.0, -0.5 * c),
        Vec3::new(b * cg, b * sg, 0.0),
        Vec3::new(0.5 * a, 0.0, 0.5 * c),
      )
    }
    -13 => {
      // Monoclinic base-centered, unique axis b (QE ibrav=-13: celldm(5) = cosAC = cos(beta))
      let cb = match kv.get("cosac") {
        Some(v) => io_parse_double(v)
        None => celldm(5)
      }
      if cb.abs() >= 1.0 {
        raise InvalidLattice("QE ibrav=-13 requires |cos(beta)| < 1.0")
      }
      let sb = (1.0 - cb * cb).sqrt()
      Lattice::from_vectors(
        Vec3::new(0.5 * a, 0.5 * b, 0.0),
        Vec3::new(-0.5 * a, 0.5 * b, 0.0),
        Vec3::new(c * cb, 0.0, c * sb),
      )
    }
    14 => {
      // Triclinic (QE ibrav=14):
      //   celldm(4) = cosBC = cos(alpha)
      //   celldm(5) = cosAC = cos(beta)
      //   celldm(6) = cosAB = cos(gamma)
      let ca = match kv.get("cosbc") {
        Some(v) => io_parse_double(v)
        None => celldm(4)
      }
      let cb = match kv.get("cosac") {
        Some(v) => io_parse_double(v)
        None => celldm(5)
      }
      let cg = match kv.get("cosab") {
        Some(v) => io_parse_double(v)
        None => celldm(6)
      }
      if cg.abs() >= 1.0 {
        raise InvalidLattice("QE ibrav=14 requires |cos(gamma)| < 1.0")
      }
      let sg = (1.0 - cg * cg).sqrt()
      let vol_sq = 1.0 + 2.0 * ca * cb * cg - ca * ca - cb * cb - cg * cg
      if vol_sq <= 1.0e-14 {
        raise InvalidLattice(
          "QE ibrav=14 inconsistent cell angles (non-positive volume factor)",
        )
      }
      Lattice::from_vectors(
        Vec3::new(a, 0.0, 0.0),
        Vec3::new(b * cg, b * sg, 0.0),
        Vec3::new(c * cb, c * (ca - cb * cg) / sg, c * vol_sq.sqrt() / sg),
      )
    }
    _ =>
      raise InvalidStructure(
        "unsupported Quantum ESPRESSO ibrav=\{ibrav}; use ibrav=0 with CELL_PARAMETERS or standard ibrav",
      )
  }
}

///|
/// Strips trailing numeric/underscore suffixes from QE species labels (e.g. `"Fe1"`, `"O_s"` -> `"Fe"`, `"O"`).
fn qe_species_to_symbol(tok : String) -> String {
  let chars = tok.to_array()
  let buf = StringBuilder()
  for i = 0; i < chars.length(); i = i + 1 {
    let ch = chars[i]
    let c = ch.to_int()
    if (c >= 65 && c <= 90) || (c >= 97 && c <= 122) {
      if i > 0 && c >= 65 && c <= 90 {
        break
      }
      buf.write_char(ch)
    } else {
      break
    }
  }
  let res = buf.to_string()
  if res.is_empty() {
    tok
  } else {
    res
  }
}

///|
/// Parses a Quantum ESPRESSO `pw.x` input file (`.in` / `.pwi`) into a P1 `CrystalStructure`.
/// Supports `ibrav = 0` (`CELL_PARAMETERS` in `angstrom`/`bohr`/`alat`) as well as standard
/// `ibrav` values (`1..8, 12, -12, 14`), and `ATOMIC_POSITIONS` in `crystal`/`angstrom`/`bohr`/`alat`.
pub fn CrystalStructure::from_qe_input(
  input : String,
) -> CrystalStructure raise CrystalError {
  let lines = io_split_lines(input)
  let kv = qe_extract_namelist_kv(lines)
  let ibrav = match kv.get("ibrav") {
    Some(v) => io_parse_int(v)
    None => 0
  }
  let mut alat_ang = match kv.get("a") {
    Some(v) => io_parse_double(v)
    None =>
      match kv.get("celldm(1)") {
        Some(v) =>
          io_parse_double(v) * (@units.BOHR_RADIUS / @units.ANGSTROM_TO_M)
        None => 0.0
      }
  }
  let nat_opt : Int32? = match kv.get("nat") {
    Some(v) => Some(io_parse_int(v))
    None => None
  }
  let mut cell_vecs : (Vec3, Vec3, Vec3)? = None
  let mut cell_unit = "angstrom"
  let raw_atoms : Array[(String, Vec3)] = []
  let mut pos_unit = "crystal"
  let mut i = 0
  while i < lines.length() {
    let line = io_trim(qe_strip_comment(lines[i]))
    let low = io_lowercase(line)
    if low.has_prefix("cell_parameters") {
      cell_unit = qe_card_unit(low)
      // Check optional inline alat=(...) or similar
      let vecs : Array[Vec3] = []
      i += 1
      while i < lines.length() && vecs.length() < 3 {
        let l2 = io_trim(qe_strip_comment(lines[i]))
        i += 1
        if l2.is_empty() {
          continue
        }
        let toks = io_split_ws(l2)
        if toks.length() >= 3 {
          vecs.push(
            Vec3::new(
              io_parse_double(toks[0]),
              io_parse_double(toks[1]),
              io_parse_double(toks[2]),
            ),
          )
        }
      }
      if vecs.length() == 3 {
        cell_vecs = Some((vecs[0], vecs[1], vecs[2]))
      }
      continue
    }
    if low.has_prefix("atomic_positions") {
      pos_unit = qe_card_unit(low)
      i += 1
      while i < lines.length() {
        let l2 = io_trim(qe_strip_comment(lines[i]))
        if l2.is_empty() {
          i += 1
          continue
        }
        let l2_low = io_lowercase(l2)
        // Stop at next QE card keyword
        if l2_low.has_prefix("k_points") ||
          l2_low.has_prefix("cell_parameters") ||
          l2_low.has_prefix("atomic_species") ||
          l2_low.has_prefix("constraints") ||
          l2_low.has_prefix("occupations") ||
          l2_low.has_prefix("atomic_forces") ||
          l2_low.has_prefix("hubbard") ||
          l2_low.has_prefix("&") {
          break
        }
        let toks = io_split_ws(l2)
        if toks.length() >= 4 {
          raw_atoms.push(
            (
              toks[0],
              Vec3::new(
                io_parse_double(toks[1]),
                io_parse_double(toks[2]),
                io_parse_double(toks[3]),
              ),
            ),
          )
          i += 1
          match nat_opt {
            Some(nat) if raw_atoms.length() >= nat => break
            _ => ()
          }
        } else {
          break
        }
      }
      continue
    }
    i += 1
  }
  let lattice = match cell_vecs {
    Some((va, vb, vc)) => {
      let factor = match cell_unit {
        "angstrom" => 1.0
        "bohr" => @units.BOHR_RADIUS / @units.ANGSTROM_TO_M
        _ =>
          if alat_ang > 0.0 {
            alat_ang
          } else {
            raise InvalidLattice(
              "CELL_PARAMETERS (alat) requires A or celldm(1) in &SYSTEM",
            )
          }
      }
      let la = va.scale(factor)
      let lb = vb.scale(factor)
      let lc = vc.scale(factor)
      if alat_ang <= 0.0 {
        alat_ang = la.norm()
      }
      Lattice::from_vectors(la, lb, lc)
    }
    None =>
      if ibrav != 0 && alat_ang > 0.0 {
        qe_lattice_from_ibrav(ibrav, alat_ang, kv)
      } else {
        raise InvalidLattice(
          "Quantum ESPRESSO input missing CELL_PARAMETERS or valid ibrav/celldm(1)",
        )
      }
  }
  if raw_atoms.is_empty() {
    raise InvalidStructure(
      "Quantum ESPRESSO input contains no ATOMIC_POSITIONS",
    )
  }
  let sites : Array[Site] = []
  let sp_counts : Map[String, Int32] = Map([])
  for item in raw_atoms {
    let (raw_sp, pos) = item
    let frac = match pos_unit {
      "crystal" => pos
      "angstrom" => lattice.cart_to_frac(pos)
      "bohr" =>
        lattice.cart_to_frac(
          pos.scale(@units.BOHR_RADIUS / @units.ANGSTROM_TO_M),
        )
      _ => {
        let sc = if alat_ang > 0.0 { alat_ang } else { lattice.a }
        lattice.cart_to_frac(pos.scale(sc))
      }
    }
    let sym = qe_species_to_symbol(raw_sp)
    let cnt = sp_counts.get(sym).unwrap_or(0) + 1
    sp_counts.set(sym, cnt)
    sites.push(Site::single("\{sym}\{cnt}", sym, frac))
  }
  let prefix = match kv.get("prefix") {
    Some(v) => {
      let buf = StringBuilder()
      for ch in v {
        if ch != '\'' && ch != '"' {
          buf.write_char(ch)
        }
      }
      buf.to_string()
    }
    None => "QE"
  }
  let sg = SpaceGroup::from_hall_number(1)
  CrystalStructure::new(prefix, lattice, sg, sites)
}

///|
/// Parses the final (last) structure from a Quantum ESPRESSO `pw.x` stdout log
/// (`vc-relax` or `relax` output containing `CELL_PARAMETERS` and `ATOMIC_POSITIONS`).
pub fn CrystalStructure::from_qe_output(
  input : String,
) -> CrystalStructure raise CrystalError {
  let lines = io_split_lines(input)
  let mut alat_bohr = 0.0
  let mut last_cell : (Vec3, Vec3, Vec3)? = None
  let mut last_cell_unit = "angstrom"
  let mut last_cell_alat_bohr = 0.0
  let mut last_atoms : Array[(String, Vec3)] = []
  let mut last_pos_unit = "crystal"
  let mut i = 0
  while i < lines.length() {
    let line = io_trim(lines[i])
    let low = io_lowercase(line)
    if low.contains("lattice parameter (alat)") && low.contains("=") {
      let toks = io_split_ws(line)
      for t_idx = 0; t_idx < toks.length(); t_idx = t_idx + 1 {
        if toks[t_idx] == "=" && t_idx + 1 < toks.length() {
          alat_bohr = io_parse_double(toks[t_idx + 1])
          break
        }
      }
    }
    if low.has_prefix("cell_parameters") {
      last_cell_unit = qe_card_unit(low)
      // Check for `CELL_PARAMETERS (alat= 10.2612)`
      if low.contains("alat=") {
        let chars = low.to_array()
        let mut eq = -1
        for k = 0; k < chars.length(); k = k + 1 {
          if chars[k] == '=' {
            eq = k
            break
          }
        }
        if eq >= 0 {
          let nb = StringBuilder()
          for k = eq + 1; k < chars.length(); k = k + 1 {
            if chars[k] == ')' {
              break
            }
            nb.write_char(chars[k])
          }
          let val = io_parse_double(nb.to_string())
          if val > 0.0 {
            last_cell_alat_bohr = val
          }
        }
      }
      let vecs : Array[Vec3] = []
      i += 1
      while i < lines.length() && vecs.length() < 3 {
        let l2 = io_trim(lines[i])
        i += 1
        if l2.is_empty() {
          continue
        }
        let toks = io_split_ws(l2)
        if toks.length() >= 3 {
          vecs.push(
            Vec3::new(
              io_parse_double(toks[0]),
              io_parse_double(toks[1]),
              io_parse_double(toks[2]),
            ),
          )
        }
      }
      if vecs.length() == 3 {
        last_cell = Some((vecs[0], vecs[1], vecs[2]))
      }
      continue
    }
    if low.has_prefix("atomic_positions") {
      last_pos_unit = qe_card_unit(low)
      let cur_atoms : Array[(String, Vec3)] = []
      i += 1
      while i < lines.length() {
        let l2 = io_trim(lines[i])
        if l2.is_empty() {
          break
        }
        let l2_low = io_lowercase(l2)
        if l2_low.has_prefix("end final coordinates") ||
          l2_low.has_prefix("writing") ||
          l2_low.has_prefix("bfgs") {
          break
        }
        let toks = io_split_ws(l2)
        if toks.length() >= 4 {
          cur_atoms.push(
            (
              toks[0],
              Vec3::new(
                io_parse_double(toks[1]),
                io_parse_double(toks[2]),
                io_parse_double(toks[3]),
              ),
            ),
          )
          i += 1
        } else {
          break
        }
      }
      if !cur_atoms.is_empty() {
        last_atoms = cur_atoms
      }
      continue
    }
    i += 1
  }
  let eff_alat_ang = if last_cell_alat_bohr > 0.0 {
    last_cell_alat_bohr * (@units.BOHR_RADIUS / @units.ANGSTROM_TO_M)
  } else if alat_bohr > 0.0 {
    alat_bohr * (@units.BOHR_RADIUS / @units.ANGSTROM_TO_M)
  } else {
    0.0
  }
  let lattice = match last_cell {
    Some((va, vb, vc)) => {
      let sc = match last_cell_unit {
        "angstrom" => 1.0
        "bohr" => @units.BOHR_RADIUS / @units.ANGSTROM_TO_M
        _ =>
          if eff_alat_ang > 0.0 {
            eff_alat_ang
          } else {
            raise InvalidLattice(
              "QE output CELL_PARAMETERS (alat) missing alat",
            )
          }
      }
      Lattice::from_vectors(va.scale(sc), vb.scale(sc), vc.scale(sc))
    }
    None => raise InvalidLattice("QE output contains no CELL_PARAMETERS block")
  }
  if last_atoms.is_empty() {
    raise InvalidStructure("QE output contains no ATOMIC_POSITIONS block")
  }
  let sites : Array[Site] = []
  let sp_counts : Map[String, Int32] = Map([])
  for item in last_atoms {
    let (raw_sp, pos) = item
    let frac = match last_pos_unit {
      "crystal" => pos
      "angstrom" => lattice.cart_to_frac(pos)
      "bohr" =>
        lattice.cart_to_frac(
          pos.scale(@units.BOHR_RADIUS / @units.ANGSTROM_TO_M),
        )
      _ => {
        let sc = if eff_alat_ang > 0.0 { eff_alat_ang } else { lattice.a }
        lattice.cart_to_frac(pos.scale(sc))
      }
    }
    let sym = qe_species_to_symbol(raw_sp)
    let cnt = sp_counts.get(sym).unwrap_or(0) + 1
    sp_counts.set(sym, cnt)
    sites.push(Site::single("\{sym}\{cnt}", sym, frac))
  }
  CrystalStructure::new(
    "QE_relaxed",
    lattice,
    SpaceGroup::from_hall_number(1),
    sites,
  )
}

///|
/// Serializes this crystal structure (expanded to the full unit cell) into a clean,
/// ready-to-run Quantum ESPRESSO `pw.x` input file (`ibrav = 0`, `CELL_PARAMETERS (angstrom)`,
/// `ATOMIC_POSITIONS (crystal)`).
pub fn CrystalStructure::to_qe_input(
  self : CrystalStructure,
  calculation~ : String = "scf",
  ecutwfc~ : Double = 60.0,
  ecutrho~ : Double = 480.0,
  kpoints~ : (Int32, Int32, Int32) = (6, 6, 6),
) -> String {
  let sites = self.expanded_sites()
  let species_order : Array[String] = []
  let species_mass : Map[String, Double] = Map([])
  for s in sites {
    let elem = s.occupancies[0].species.element
    if !species_mass.contains(elem.symbol) {
      species_order.push(elem.symbol)
      species_mass.set(elem.symbol, elem.atomic_weight)
    }
  }
  let prefix = if self.name.is_empty() { "moonMatlib" } else { self.name }
  let out = StringBuilder()
  out.write_string("&CONTROL\n")
  out.write_string("  calculation = '\{calculation}',\n")
  out.write_string("  prefix = '\{prefix}',\n")
  out.write_string("  pseudo_dir = './pseudo/',\n")
  out.write_string("  outdir = './out/',\n")
  out.write_string("/\n")
  out.write_string("&SYSTEM\n")
  out.write_string("  ibrav = 0,\n")
  out.write_string("  nat = \{sites.length()},\n")
  out.write_string("  ntyp = \{species_order.length()},\n")
  out.write_string("  ecutwfc = \{ecutwfc},\n")
  out.write_string("  ecutrho = \{ecutrho},\n")
  out.write_string("/\n")
  out.write_string("&ELECTRONS\n")
  out.write_string("  conv_thr = 1.0d-8,\n")
  out.write_string("/\n")
  out.write_string("ATOMIC_SPECIES\n")
  for sym in species_order {
    let mass = species_mass.get(sym).unwrap()
    out.write_string("  \{sym}  \{mass}  \{sym}.UPF\n")
  }
  out.write_string("CELL_PARAMETERS (angstrom)\n")
  let m = self.lattice.matrix
  out.write_string("  \{m[0]}  \{m[1]}  \{m[2]}\n")
  out.write_string("  \{m[3]}  \{m[4]}  \{m[5]}\n")
  out.write_string("  \{m[6]}  \{m[7]}  \{m[8]}\n")
  out.write_string("ATOMIC_POSITIONS (crystal)\n")
  for s in sites {
    let sym = s.occupancies[0].species.element.symbol
    out.write_string("  \{sym}  \{s.frac.x}  \{s.frac.y}  \{s.frac.z}\n")
  }
  let (kx, ky, kz) = kpoints
  out.write_string("K_POINTS automatic\n")
  out.write_string("  \{kx} \{ky} \{kz} 0 0 0\n")
  out.to_string()
}

// ---------------------------------------------------------------------------
// 3. Extended XYZ (EXTXYZ)
// ---------------------------------------------------------------------------

///|
fn extract_extxyz_lattice(comment : String) -> Lattice? raise CrystalError {
  let chars = comment.to_array()
  let n = chars.length()
  let low = io_lowercase(comment).to_array()
  // Search for `lattice="`
  let key : FixedArray[Char] = ['l', 'a', 't', 't', 'i', 'c', 'e', '=']
  let mut pos = -1
  for i = 0; i + 8 <= n; i = i + 1 {
    let mut ok = true
    for j = 0; j < 8; j = j + 1 {
      if low[i + j] != key[j] {
        ok = false
        break
      }
    }
    if ok {
      pos = i + 8
      break
    }
  }
  if pos < 0 || pos >= n {
    return None
  }
  let quote = chars[pos]
  let start = if quote == '"' || quote == '\'' { pos + 1 } else { pos }
  let buf = StringBuilder()
  for i = start; i < n; i = i + 1 {
    if (quote == '"' || quote == '\'') && chars[i] == quote {
      break
    }
    buf.write_char(chars[i])
  }
  let toks = io_split_ws(buf.to_string())
  if toks.length() < 9 {
    raise InvalidLattice("EXTXYZ Lattice attribute must contain 9 numbers")
  }
  let a = Vec3::new(
    io_parse_double(toks[0]),
    io_parse_double(toks[1]),
    io_parse_double(toks[2]),
  )
  let b = Vec3::new(
    io_parse_double(toks[3]),
    io_parse_double(toks[4]),
    io_parse_double(toks[5]),
  )
  let c = Vec3::new(
    io_parse_double(toks[6]),
    io_parse_double(toks[7]),
    io_parse_double(toks[8]),
  )
  Some(Lattice::from_vectors(a, b, c))
}

///|
/// Parses an Extended XYZ (`EXTXYZ`) or standard XYZ string into a P1 `CrystalStructure`.
/// Reads the `Lattice="..."` 9-number basis matrix from the comment line when present;
/// if absent, wraps the Cartesian atoms in an orthorhombic bounding box with 10 A vacuum padding.
pub fn CrystalStructure::from_extxyz(
  input : String,
) -> CrystalStructure raise CrystalError {
  let lines = io_split_lines(input)
  if lines.length() < 3 {
    raise InvalidStructure("EXTXYZ file has fewer than 3 lines")
  }
  let nat = io_parse_int(io_trim(lines[0]))
  if nat <= 0 {
    raise InvalidStructure("EXTXYZ atom count must be positive")
  }
  let comment = lines[1]
  let raw_atoms : Array[(String, Vec3)] = []
  for i = 0; i < nat; i = i + 1 {
    if i + 2 >= lines.length() {
      raise InvalidStructure("EXTXYZ ended early at atom \{i}")
    }
    let toks = io_split_ws(lines[i + 2])
    if toks.length() < 4 {
      raise InvalidStructure("EXTXYZ atom line has < 4 columns")
    }
    raw_atoms.push(
      (
        toks[0],
        Vec3::new(
          io_parse_double(toks[1]),
          io_parse_double(toks[2]),
          io_parse_double(toks[3]),
        ),
      ),
    )
  }
  let lattice = match extract_extxyz_lattice(comment) {
    Some(lat) => lat
    None => {
      let mut min_x = raw_atoms[0].1.x
      let mut max_x = min_x
      let mut min_y = raw_atoms[0].1.y
      let mut max_y = min_y
      let mut min_z = raw_atoms[0].1.z
      let mut max_z = min_z
      for item in raw_atoms {
        let p = item.1
        if p.x < min_x {
          min_x = p.x
        }
        if p.x > max_x {
          max_x = p.x
        }
        if p.y < min_y {
          min_y = p.y
        }
        if p.y > max_y {
          max_y = p.y
        }
        if p.z < min_z {
          min_z = p.z
        }
        if p.z > max_z {
          max_z = p.z
        }
      }
      Lattice::orthorhombic(
        max_x - min_x + 10.0,
        max_y - min_y + 10.0,
        max_z - min_z + 10.0,
      )
    }
  }
  let sites : Array[Site] = []
  let sp_counts : Map[String, Int32] = Map([])
  for item in raw_atoms {
    let (sp, cart) = item
    let frac = lattice.cart_to_frac(cart)
    let cnt = sp_counts.get(sp).unwrap_or(0) + 1
    sp_counts.set(sp, cnt)
    sites.push(Site::single("\{sp}\{cnt}", sp, frac))
  }
  CrystalStructure::new(
    "EXTXYZ",
    lattice,
    SpaceGroup::from_hall_number(1),
    sites,
  )
}

///|
/// Serializes this crystal structure (expanded to the full unit cell) into ASE/OVITO-compatible
/// Extended XYZ (`EXTXYZ`) format.
pub fn CrystalStructure::to_extxyz(self : CrystalStructure) -> String {
  let sites = self.expanded_sites()
  let m = self.lattice.matrix
  let out = StringBuilder()
  out.write_string("\{sites.length()}\n")
  out.write_string(
    "Lattice=\"\{m[0]} \{m[1]} \{m[2]} \{m[3]} \{m[4]} \{m[5]} \{m[6]} \{m[7]} \{m[8]}\" Properties=species:S:1:pos:R:3 pbc=\"T T T\"\n",
  )
  for s in sites {
    let sym = s.occupancies[0].species.element.symbol
    let c = self.lattice.frac_to_cart(s.frac)
    out.write_string("\{sym} \{c.x} \{c.y} \{c.z}\n")
  }
  out.to_string()
}
