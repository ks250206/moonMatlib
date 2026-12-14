///|
/// CIF 1.1 (STAR syntax) parser and writer for crystallographic structures.

///|
#derive(Eq, Debug)
pub struct CifLoop {
  columns : Array[String]
  rows : Array[Array[String]]
}

///|
#derive(Eq, Debug)
pub struct CifBlock {
  name : String
  tags : Map[String, String]
  loops : Array[CifLoop]
}

///|
priv enum CifToken {
  DataHeader(String)
  Loop
  Tag(String)
  Value(String)
}

///|
fn to_ascii_lower(s : String) -> String {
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
fn is_cif_ws(ch : Char) -> Bool {
  ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n'
}

///|
fn tokenize_cif(input : String) -> Array[CifToken] raise CrystalError {
  let chars = input.to_array()
  let n = chars.length()
  let tokens : Array[CifToken] = []
  let mut i = 0
  let mut at_line_start = true
  while i < n {
    let ch = chars[i]
    if ch == '\n' {
      at_line_start = true
      i = i + 1
      continue
    }
    if ch == '\r' {
      i = i + 1
      continue
    }
    if ch == ' ' || ch == '\t' {
      at_line_start = false
      i = i + 1
      continue
    }
    // Comment until end of line
    if ch == '#' {
      while i < n && chars[i] != '\n' {
        i = i + 1
      }
      continue
    }
    // Semicolon-delimited multiline text field (only valid at start of line)
    if ch == ';' && at_line_start {
      i = i + 1
      let buf = StringBuilder()
      let mut closed = false
      let mut line_start = false
      while i < n {
        let c = chars[i]
        if c == ';' && line_start {
          i = i + 1
          closed = true
          break
        }
        buf.write_char(c)
        line_start = c == '\n'
        i = i + 1
      }
      if !closed {
        raise InvalidCif("unterminated semicolon text field in CIF")
      }
      tokens.push(Value(buf.to_string()))
      at_line_start = false
      continue
    }
    // Quoted string ('...' or "..."): ends at matching quote followed by whitespace or EOF
    if ch == '\'' || ch == '"' {
      let quote = ch
      i = i + 1
      let buf = StringBuilder()
      let mut closed = false
      while i < n {
        let c = chars[i]
        if c == quote && (i + 1 >= n || is_cif_ws(chars[i + 1])) {
          i = i + 1
          closed = true
          break
        }
        buf.write_char(c)
        i = i + 1
      }
      if !closed {
        raise InvalidCif("unterminated quoted string in CIF")
      }
      tokens.push(Value(buf.to_string()))
      at_line_start = false
      continue
    }
    // Unquoted word / tag / directive
    let buf = StringBuilder()
    while i < n && !is_cif_ws(chars[i]) {
      buf.write_char(chars[i])
      i = i + 1
    }
    at_line_start = false
    let word = buf.to_string()
    let lower = to_ascii_lower(word)
    if lower == "loop_" {
      tokens.push(Loop)
    } else if lower.has_prefix("data_") {
      let wchars = word.to_array()
      let nb = StringBuilder()
      for k = 5; k < wchars.length(); k = k + 1 {
        nb.write_char(wchars[k])
      }
      tokens.push(DataHeader(nb.to_string()))
    } else if lower == "global_" ||
      lower.has_prefix("save_") ||
      lower == "stop_" {
      // Ignore STAR directives rarely seen in CIF 1.1
      continue
    } else if word.has_prefix("_") {
      tokens.push(Tag(lower))
    } else {
      tokens.push(Value(word))
    }
  }
  tokens
}

///|
/// Parses CIF 1.1 text into one or more `CifBlock` structures.
pub fn parse_cif(input : String) -> Array[CifBlock] raise CrystalError {
  let tokens = tokenize_cif(input)
  let blocks : Array[CifBlock] = []
  let mut cur : CifBlock? = None
  let n = tokens.length()
  let mut i = 0
  while i < n {
    match tokens[i] {
      DataHeader(name) => {
        match cur {
          Some(b) => blocks.push(b)
          None => ()
        }
        cur = Some({ name, tags: Map([]), loops: [], })
        i = i + 1
      }
      Loop => {
        let block = match cur {
          Some(b) => b
          None => {
            let b : CifBlock = { name: "default", tags: Map([]), loops: [], }
            cur = Some(b)
            b
          }
        }
        i = i + 1
        let cols : Array[String] = []
        while i < n {
          match tokens[i] {
            Tag(t) => {
              cols.push(t)
              i = i + 1
            }
            _ => break
          }
        }
        if cols.is_empty() {
          raise InvalidCif("loop_ without any column tags")
        }
        let vals : Array[String] = []
        while i < n {
          match tokens[i] {
            Value(v) => {
              vals.push(v)
              i = i + 1
            }
            _ => break
          }
        }
        let ncols = cols.length()
        if vals.length() % ncols != 0 {
          raise InvalidCif(
            "loop_ value count (\{vals.length()}) is not a multiple of column count (\{ncols})",
          )
        }
        let rows : Array[Array[String]] = []
        let mut r = 0
        while r < vals.length() {
          let row : Array[String] = []
          for c = 0; c < ncols; c = c + 1 {
            row.push(vals[r + c])
          }
          rows.push(row)
          r += ncols
        }
        block.loops.push({ columns: cols, rows, })
      }
      Tag(t) => {
        let block = match cur {
          Some(b) => b
          None => {
            let b : CifBlock = { name: "default", tags: Map([]), loops: [], }
            cur = Some(b)
            b
          }
        }
        if i + 1 >= n {
          raise InvalidCif("tag '\{t}' missing value at end of CIF")
        }
        match tokens[i + 1] {
          Value(v) => {
            block.tags.set(t, v)
            i = i + 2
          }
          _ => raise InvalidCif("expected value after CIF tag '\{t}'")
        }
      }
      Value(v) =>
        raise InvalidCif("unexpected standalone value '\{v}' outside tag/loop")
    }
  }
  match cur {
    Some(b) => blocks.push(b)
    None => ()
  }
  blocks
}

///|
/// Parses a CIF numeric string, stripping trailing uncertainty parentheses like `"5.4309(5)"`.
pub fn parse_cif_number(s : String) -> Double raise CrystalError {
  if s == "." || s == "?" || s.is_empty() {
    raise InvalidCif("missing CIF numeric value '\{s}'")
  }
  let buf = StringBuilder()
  for ch in s {
    if ch == '(' {
      break
    }
    if ch != ' ' && ch != '\t' {
      buf.write_char(ch)
    }
  }
  let clean = buf.to_string()
  @string.parse_double(clean) catch {
    _ => raise InvalidCif("invalid CIF number '\{s}'")
  }
}

///|
fn cif_get_tag(block : CifBlock, names : Array[String]) -> String? {
  for name in names {
    match block.tags.get(name) {
      Some(v) if v != "." && v != "?" && !v.is_empty() => return Some(v)
      _ => ()
    }
  }
  None
}

///|
fn cif_find_loop_col(
  block : CifBlock,
  names : Array[String],
) -> (CifLoop, Int32)? {
  for lp in block.loops {
    for idx = 0; idx < lp.columns.length(); idx = idx + 1 {
      let col = lp.columns[idx]
      for name in names {
        if col == name {
          return Some((lp, idx))
        }
      }
    }
  }
  None
}

///|
fn loop_col_index(lp : CifLoop, names : Array[String]) -> Int32? {
  for idx = 0; idx < lp.columns.length(); idx = idx + 1 {
    let col = lp.columns[idx]
    for name in names {
      if col == name {
        return Some(idx)
      }
    }
  }
  None
}

///|
fn infer_rhombohedral_choice_from_lattice(lat : Lattice) -> String {
  let max_ab = if lat.a >= lat.b { lat.a } else { lat.b }
  let max_bc = if lat.b >= lat.c { lat.b } else { lat.c }
  let ab_eq = (lat.a - lat.b).abs() <= 0.01 * max_ab
  let bc_eq = (lat.b - lat.c).abs() <= 0.01 * max_bc
  if ab_eq &&
    (lat.alpha - 90.0).abs() <= 0.5 &&
    (lat.beta - 90.0).abs() <= 0.5 &&
    (lat.gamma - 120.0).abs() <= 0.5 {
    return "H"
  }
  if ab_eq &&
    bc_eq &&
    (lat.alpha - lat.beta).abs() <= 0.5 &&
    (lat.beta - lat.gamma).abs() <= 0.5 &&
    (lat.gamma - 120.0).abs() > 0.5 {
    return "R"
  }
  ""
}

///|
fn infer_monoclinic_axis_choice(lat : Lattice) -> String {
  let a90 = (lat.alpha - 90.0).abs() <= 0.5
  let b90 = (lat.beta - 90.0).abs() <= 0.5
  let g90 = (lat.gamma - 90.0).abs() <= 0.5
  if a90 && b90 && !g90 {
    "c"
  } else if b90 && g90 && !a90 {
    "a"
  } else {
    ""
  }
}

///|
fn resolve_cif_space_group(
  block : CifBlock,
  lattice : Lattice,
) -> (SpaceGroup, Bool) raise CrystalError {
  let hall_tag = cif_get_tag(block, [
    "_space_group_name_hall", "_symmetry_space_group_name_hall",
  ])
  let hm_tag = cif_get_tag(block, [
    "_space_group_name_h-m_alt", "_symmetry_space_group_name_h-m", "_space_group_name_h-m_full",
    "_space_group_name_h-m_ref",
  ])
  let setting_tag = cif_get_tag(block, [
    "_space_group_setting", "_symmetry_space_group_setting",
  ]).unwrap_or("")
  // Priority 1: explicit symmetry operations in loop
  match
    cif_find_loop_col(block, [
      "_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz",
    ]) {
    Some((lp, col)) => {
      let xyzs : Array[String] = []
      for row in lp.rows {
        xyzs.push(row[col])
      }
      if !xyzs.is_empty() {
        let num = match
          cif_get_tag(block, [
            "_space_group_it_number", "_symmetry_int_tables_number",
          ]) {
          Some(ns) =>
            match parse_int64_str(ns) {
              Some(v) => v.to_int()
              None => 0
            }
          None => 0
        }
        let hm = hm_tag.unwrap_or("")
        let hall_hint = hall_tag.unwrap_or("")
        return (
          from_xyz_ops_with_hall_hint(
            xyzs,
            number=num,
            hm_symbol=hm,
            hall_hint~,
          ),
          true,
        )
      }
    }
    None => ()
  }
  // Priority 2: Hall symbol
  match hall_tag {
    Some(hall) => return (SpaceGroup::from_hall(hall), true)
    None => ()
  }
  // Priority 3: Hermann-Mauguin symbol
  match hm_tag {
    Some(hm) => {
      let (base_hm, parsed_choice) = parse_hm_and_choice(hm, setting_tag)
      if !parsed_choice.is_empty() {
        return (SpaceGroup::from_hm(base_hm, choice=parsed_choice), true)
      }
      let sg = SpaceGroup::from_hm(hm)
      if is_rhombohedral_group_number(sg.number) {
        let rc = infer_rhombohedral_choice_from_lattice(lattice)
        if !rc.is_empty() {
          return (SpaceGroup::from_number(sg.number, choice=rc), true)
        }
      }
      if sg.number >= 3 && sg.number <= 15 {
        let mc = infer_monoclinic_axis_choice(lattice)
        if !mc.is_empty() {
          let alt = SpaceGroup::from_hm(base_hm, choice=mc) catch { _ => sg }
          return (alt, false)
        }
      }
      return (sg, false)
    }
    None => ()
  }
  // Priority 4: International Tables number
  match
    cif_get_tag(block, ["_space_group_it_number", "_symmetry_int_tables_number"]) {
    Some(ns) =>
      match parse_int64_str(ns) {
        Some(v) => {
          let num = v.to_int()
          if !setting_tag.is_empty() {
            return (SpaceGroup::from_number(num, choice=setting_tag), true)
          }
          if is_rhombohedral_group_number(num) {
            let rc = infer_rhombohedral_choice_from_lattice(lattice)
            if !rc.is_empty() {
              return (SpaceGroup::from_number(num, choice=rc), true)
            }
          }
          return (SpaceGroup::from_number(num), false)
        }
        None => raise InvalidCif("invalid space-group number '\{ns}'")
      }
    None => ()
  }
  // Default: P 1
  (SpaceGroup::from_number(1), true)
}

///|
/// Converts a parsed `CifBlock` into a `CrystalStructure`.
pub fn CrystalStructure::from_cif_block(
  block : CifBlock,
) -> CrystalStructure raise CrystalError {
  let get_num = fn(
    tag : String,
    default : Double?,
  ) -> Double raise CrystalError {
    match cif_get_tag(block, [tag]) {
      Some(v) => parse_cif_number(v)
      None =>
        match default {
          Some(d) => d
          None => raise InvalidCif("missing required CIF tag '\{tag}'")
        }
    }
  }
  let a = get_num("_cell_length_a", None)
  let b = get_num("_cell_length_b", None)
  let c = get_num("_cell_length_c", None)
  let alpha = get_num("_cell_angle_alpha", Some(90.0))
  let beta = get_num("_cell_angle_beta", Some(90.0))
  let gamma = get_num("_cell_angle_gamma", Some(90.0))
  let lattice = Lattice::from_parameters(a, b, c, alpha, beta, gamma)
  let (sg_init, has_explicit_setting) = resolve_cif_space_group(block, lattice)
  let mut sg = sg_init
  let sites : Array[Site] = []
  let site_cif_mults : Array[Int32?] = []
  match cif_find_loop_col(block, ["_atom_site_fract_x"]) {
    Some((lp, ix)) => {
      let iy = match loop_col_index(lp, ["_atom_site_fract_y"]) {
        Some(idx) => idx
        None => raise InvalidCif("missing _atom_site_fract_y column")
      }
      let iz = match loop_col_index(lp, ["_atom_site_fract_z"]) {
        Some(idx) => idx
        None => raise InvalidCif("missing _atom_site_fract_z column")
      }
      let ilabel = loop_col_index(lp, ["_atom_site_label"])
      let itype = loop_col_index(lp, ["_atom_site_type_symbol"])
      let imult = loop_col_index(lp, ["_atom_site_symmetry_multiplicity"])
      let iocc = loop_col_index(lp, ["_atom_site_occupancy"])
      let ibiso = loop_col_index(lp, ["_atom_site_b_iso_or_equiv"])
      let iuiso = loop_col_index(lp, ["_atom_site_u_iso_or_equiv"])
      // Optional anisotropic displacement loop `_atom_site_aniso_*`
      let aniso_map : Map[String, AnisoU] = Map([])
      match cif_find_loop_col(block, ["_atom_site_aniso_label"]) {
        Some((alp, alabel)) => {
          let iu11 = loop_col_index(alp, ["_atom_site_aniso_u_11"])
          let iu22 = loop_col_index(alp, ["_atom_site_aniso_u_22"])
          let iu33 = loop_col_index(alp, ["_atom_site_aniso_u_33"])
          let iu12 = loop_col_index(alp, ["_atom_site_aniso_u_12"])
          let iu13 = loop_col_index(alp, ["_atom_site_aniso_u_13"])
          let iu23 = loop_col_index(alp, ["_atom_site_aniso_u_23"])
          let ib11 = loop_col_index(alp, ["_atom_site_aniso_b_11"])
          let ib22 = loop_col_index(alp, ["_atom_site_aniso_b_22"])
          let ib33 = loop_col_index(alp, ["_atom_site_aniso_b_33"])
          let ib12 = loop_col_index(alp, ["_atom_site_aniso_b_12"])
          let ib13 = loop_col_index(alp, ["_atom_site_aniso_b_13"])
          let ib23 = loop_col_index(alp, ["_atom_site_aniso_b_23"])
          for ar = 0; ar < alp.rows.length(); ar = ar + 1 {
            let arow = alp.rows[ar]
            let lbl = arow[alabel]
            match (iu11, iu22, iu33) {
              (Some(c11), Some(c22), Some(c33)) => {
                let u11 = parse_cif_number(arow[c11])
                let u22 = parse_cif_number(arow[c22])
                let u33 = parse_cif_number(arow[c33])
                let u12 = match iu12 {
                  Some(c) if arow[c] != "." && arow[c] != "?" =>
                    parse_cif_number(arow[c])
                  _ => 0.0
                }
                let u13 = match iu13 {
                  Some(c) if arow[c] != "." && arow[c] != "?" =>
                    parse_cif_number(arow[c])
                  _ => 0.0
                }
                let u23 = match iu23 {
                  Some(c) if arow[c] != "." && arow[c] != "?" =>
                    parse_cif_number(arow[c])
                  _ => 0.0
                }
                aniso_map.set(lbl, AnisoU::new(u11, u22, u33, u12, u13, u23))
              }
              _ =>
                match (ib11, ib22, ib33) {
                  (Some(c11), Some(c22), Some(c33)) => {
                    let b11 = parse_cif_number(arow[c11])
                    let b22 = parse_cif_number(arow[c22])
                    let b33 = parse_cif_number(arow[c33])
                    let b12 = match ib12 {
                      Some(c) if arow[c] != "." && arow[c] != "?" =>
                        parse_cif_number(arow[c])
                      _ => 0.0
                    }
                    let b13 = match ib13 {
                      Some(c) if arow[c] != "." && arow[c] != "?" =>
                        parse_cif_number(arow[c])
                      _ => 0.0
                    }
                    let b23 = match ib23 {
                      Some(c) if arow[c] != "." && arow[c] != "?" =>
                        parse_cif_number(arow[c])
                      _ => 0.0
                    }
                    // CIF _atom_site_aniso_B_ij = 8*pi^2 * U_ij
                    aniso_map.set(
                      lbl,
                      AnisoU::new(
                        b_iso_to_u_iso(b11),
                        b_iso_to_u_iso(b22),
                        b_iso_to_u_iso(b33),
                        b_iso_to_u_iso(b12),
                        b_iso_to_u_iso(b13),
                        b_iso_to_u_iso(b23),
                      ),
                    )
                  }
                  _ => ()
                }
            }
          }
        }
        None => ()
      }
      for r = 0; r < lp.rows.length(); r = r + 1 {
        let row = lp.rows[r]
        let fx = parse_cif_number(row[ix])
        let fy = parse_cif_number(row[iy])
        let fz = parse_cif_number(row[iz])
        let label = match ilabel {
          Some(idx) => row[idx]
          None =>
            match itype {
              Some(idx) => "\{row[idx]}\{r + 1}"
              None => raise InvalidCif("missing atom label and type_symbol")
            }
        }
        let sp_str = match itype {
          Some(idx) if row[idx] != "." && row[idx] != "?" => row[idx]
          _ => label
        }
        let occ = match iocc {
          Some(idx) if row[idx] != "." && row[idx] != "?" =>
            parse_cif_number(row[idx])
          _ => 1.0
        }
        let cif_mult : Int32? = match imult {
          Some(idx) if row[idx] != "." && row[idx] != "?" =>
            match parse_int64_str(row[idx]) {
              Some(v) if v > 0L => Some(v.to_int())
              _ => None
            }
          _ => None
        }
        let aniso_u = aniso_map.get(label)
        let b_iso = match ibiso {
          Some(idx) if row[idx] != "." && row[idx] != "?" =>
            parse_cif_number(row[idx])
          _ =>
            match iuiso {
              Some(idx) if row[idx] != "." && row[idx] != "?" =>
                u_iso_to_b_iso(parse_cif_number(row[idx]))
              _ =>
                match aniso_u {
                  Some(u) => u.b_eq(lattice)
                  None => 0.5
                }
            }
        }
        sites.push(
          Site::single(
            label,
            sp_str,
            Vec3::new(fx, fy, fz),
            occupancy=occ,
            b_iso~,
            aniso_u~,
          ),
        )
        site_cif_mults.push(cif_mult)
      }
    }
    None => raise InvalidCif("missing _atom_site_fract_x loop in CIF")
  }
  let cart_tol = effective_cart_tol(lattice, 1.0e-4)
  // If no explicit origin choice/symops/Hall was provided and CIF includes
  // _atom_site_symmetry_multiplicity, disambiguate origin choice 1 vs 2 when needed.
  let mut has_any_mult = false
  for m_opt in site_cif_mults {
    if m_opt is Some(_) {
      has_any_mult = true
      break
    }
  }
  if !has_explicit_setting && has_any_mult && sg.choice == "2" && sg.number > 0 {
    let mut all_match_cur = true
    for i = 0; i < sites.length(); i = i + 1 {
      match site_cif_mults[i] {
        Some(m_cif) =>
          if orbit_multiplicity_cart(sg, lattice, sites[i].frac, cart_tol) !=
            m_cif {
            all_match_cur = false
            break
          }
        None => ()
      }
    }
    if !all_match_cur {
      let sg_o1_opt : SpaceGroup? = Some(
        SpaceGroup::from_number(sg.number, choice="1"),
      ) catch {
        _ => None
      }
      match sg_o1_opt {
        Some(sg_o1) => {
          let mut all_match_o1 = true
          for i = 0; i < sites.length(); i = i + 1 {
            match site_cif_mults[i] {
              Some(m_cif) =>
                if orbit_multiplicity_cart(
                    sg_o1,
                    lattice,
                    sites[i].frac,
                    cart_tol,
                  ) !=
                  m_cif {
                  all_match_o1 = false
                  break
                }
              None => ()
            }
          }
          if all_match_o1 {
            sg = sg_o1
          }
        }
        None => ()
      }
    }
  }
  // Validate _atom_site_symmetry_multiplicity when present, snapping rounded special positions.
  // SHELXL-97 writes the site-symmetry order |G| / multiplicity under this tag instead of
  // the Wyckoff multiplicity, so both conventions are accepted.
  let sg_order = sg.order()
  let mult_ok = fn(m_actual : Int32, m_cif : Int32) -> Bool {
    m_actual == m_cif || m_actual * m_cif == sg_order
  }
  for i = 0; i < sites.length(); i = i + 1 {
    match site_cif_mults[i] {
      Some(m_cif) => {
        let s = sites[i]
        let snapped = snap_frac_to_symmetry(sg, lattice, s.frac, cart_tol)
        let m_actual = orbit_multiplicity_cart(sg, lattice, snapped, cart_tol)
        if mult_ok(m_actual, m_cif) {
          sites[i] = {
            label: s.label,
            occupancies: s.occupancies,
            frac: snapped,
            b_iso: s.b_iso,
            aniso_u: s.aniso_u,
          }
        } else {
          let wide_tol = if cart_tol > 0.08 { cart_tol } else { 0.08 }
          let snapped_wide = snap_frac_to_symmetry(
            sg,
            lattice,
            s.frac,
            wide_tol,
          )
          let m_wide = orbit_multiplicity_cart(
            sg, lattice, snapped_wide, wide_tol,
          )
          if mult_ok(m_wide, m_cif) {
            sites[i] = {
              label: s.label,
              occupancies: s.occupancies,
              frac: snapped_wide,
              b_iso: s.b_iso,
              aniso_u: s.aniso_u,
            }
          } else {
            raise InvalidCif(
              "site '\{s.label}' multiplicity mismatch: CIF specifies \{m_cif}, space group gives \{m_actual}",
            )
          }
        }
      }
      None => ()
    }
  }
  let structure = CrystalStructure::new(block.name, lattice, sg, sites)
  structure.validate_occupancies()
  structure
}

///|
/// Parses the first crystal structure block from CIF 1.1 text.
/// Blocks without a unit cell and an atom-site loop (e.g. the `data_global` publication
/// block of IUCr CIFs) are skipped.
pub fn CrystalStructure::from_cif(
  input : String,
) -> CrystalStructure raise CrystalError {
  let blocks = parse_cif(input)
  if blocks.is_empty() {
    raise InvalidCif("CIF contains no data blocks")
  }
  for b in blocks {
    if cif_block_has_structure(b) {
      return CrystalStructure::from_cif_block(b)
    }
  }
  // No block looks like a structure: report the first block's missing tags.
  CrystalStructure::from_cif_block(blocks[0])
}

///|
/// Parses all structure data blocks from CIF 1.1 text into crystal structures,
/// skipping blocks that carry no unit cell / atom-site loop (e.g. `data_global`).
pub fn parse_cif_structures(
  input : String,
) -> Array[CrystalStructure] raise CrystalError {
  let blocks = parse_cif(input)
  let out : Array[CrystalStructure] = []
  for b in blocks {
    if cif_block_has_structure(b) {
      out.push(CrystalStructure::from_cif_block(b))
    }
  }
  if out.is_empty() && !blocks.is_empty() {
    // Surface the parse error of the first block instead of silently returning nothing.
    out.push(CrystalStructure::from_cif_block(blocks[0]))
  }
  out
}

///|
fn cif_block_has_structure(block : CifBlock) -> Bool {
  cif_get_tag(block, ["_cell_length_a"]) is Some(_) &&
  cif_find_loop_col(block, ["_atom_site_fract_x"]) is Some(_)
}

///|
fn cif_quote(s : String) -> String {
  let mut needs_quote = s.is_empty()
  let mut has_single = false
  for ch in s {
    if is_cif_ws(ch) || ch == '#' || ch == ';' {
      needs_quote = true
    }
    if ch == '\'' {
      has_single = true
    }
  }
  if !needs_quote {
    s
  } else if !has_single {
    "'\{s}'"
  } else {
    "\"\{s}\""
  }
}

///|
fn allocate_unique_cif_label(base : String, used : Map[String, Bool]) -> String {
  if !used.contains(base) {
    used.set(base, true)
    return base
  }
  let mut suffix = 2
  while true {
    let cand = "\{base}_\{suffix}"
    if !used.contains(cand) {
      used.set(cand, true)
      return cand
    }
    suffix += 1
  }
  base
}

///|
/// Serializes this crystal structure (with asymmetric unit and explicit space-group operations)
/// to standard CIF 1.1 text.
pub fn CrystalStructure::to_cif(self : CrystalStructure) -> String {
  let out = StringBuilder()
  let block_name = if self.name.is_empty() { "moonMatlib" } else { self.name }
  out.write_string("data_\{block_name}\n")
  out.write_string("_cell_length_a \{self.lattice.a}\n")
  out.write_string("_cell_length_b \{self.lattice.b}\n")
  out.write_string("_cell_length_c \{self.lattice.c}\n")
  out.write_string("_cell_angle_alpha \{self.lattice.alpha}\n")
  out.write_string("_cell_angle_beta \{self.lattice.beta}\n")
  out.write_string("_cell_angle_gamma \{self.lattice.gamma}\n")
  if self.space_group.number > 0 {
    out.write_string("_space_group_IT_number \{self.space_group.number}\n")
  }
  if !self.space_group.hm_symbol.is_empty() {
    out.write_string(
      "_space_group_name_H-M_alt \{cif_quote(self.space_group.hm_symbol)}\n",
    )
  }
  if !self.space_group.hall.is_empty() {
    out.write_string(
      "_space_group_name_Hall \{cif_quote(self.space_group.hall)}\n",
    )
  }
  out.write_string("loop_\n")
  out.write_string("  _space_group_symop_operation_xyz\n")
  for op in self.space_group.operations {
    out.write_string("  \{cif_quote(op.to_xyz())}\n")
  }
  out.write_string("loop_\n")
  out.write_string("  _atom_site_label\n")
  out.write_string("  _atom_site_type_symbol\n")
  let has_wyckoff = self.space_group.hall_number >= 1 &&
    self.space_group.hall_number <= 530
  if has_wyckoff {
    out.write_string("  _atom_site_symmetry_multiplicity\n")
    out.write_string("  _atom_site_Wyckoff_symbol\n")
  }
  out.write_string("  _atom_site_fract_x\n")
  out.write_string("  _atom_site_fract_y\n")
  out.write_string("  _atom_site_fract_z\n")
  out.write_string("  _atom_site_occupancy\n")
  out.write_string("  _atom_site_B_iso_or_equiv\n")
  let used_labels : Map[String, Bool] = Map([])
  let aniso_rows : Array[(String, AnisoU)] = []
  let cart_tol = effective_cart_tol(self.lattice, 1.0e-4)
  for site in self.asymmetric_sites {
    let snapped = snap_frac_to_symmetry(
      self.space_group,
      self.lattice,
      site.frac,
      cart_tol,
    )
    let wyck_str = if has_wyckoff {
      match self.space_group.identify_wyckoff(snapped) {
        Some(w) => " \{w.multiplicity} \{w.letter}"
        None => {
          let m = self.space_group.site_multiplicity(snapped)
          " \{m} ?"
        }
      }
    } else {
      ""
    }
    let is_mixed = site.occupancies.length() > 1
    for occ in site.occupancies {
      let preferred = if !is_mixed {
        site.label
      } else {
        let cand_sym = "\{site.label}_\{occ.species.element.symbol}"
        if !used_labels.contains(cand_sym) {
          cand_sym
        } else {
          "\{site.label}_\{occ.species.label()}"
        }
      }
      let row_label = allocate_unique_cif_label(preferred, used_labels)
      match site.aniso_u {
        Some(u) => aniso_rows.push((row_label, u))
        None => ()
      }
      out.write_string(
        "  \{cif_quote(row_label)} \{cif_quote(occ.species.label())}\{wyck_str} \{site.frac.x} \{site.frac.y} \{site.frac.z} \{occ.occupancy} \{site.b_iso}\n",
      )
    }
  }
  if !aniso_rows.is_empty() {
    out.write_string("loop_\n")
    out.write_string("  _atom_site_aniso_label\n")
    out.write_string("  _atom_site_aniso_U_11\n")
    out.write_string("  _atom_site_aniso_U_22\n")
    out.write_string("  _atom_site_aniso_U_33\n")
    out.write_string("  _atom_site_aniso_U_12\n")
    out.write_string("  _atom_site_aniso_U_13\n")
    out.write_string("  _atom_site_aniso_U_23\n")
    for item in aniso_rows {
      let (lbl, u) = item
      out.write_string(
        "  \{cif_quote(lbl)} \{u.u11} \{u.u22} \{u.u33} \{u.u12} \{u.u13} \{u.u23}\n",
      )
    }
  }
  out.to_string()
}
