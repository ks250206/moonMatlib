///|
/// ITC Vol. B / S. R. Hall (1981) space-group Hall symbol parser.
/// Supports standard Hall symbols including both `"` and `=` for double-prime axes,
/// explicit origin shift `(vx vy vz)` in units of 1/12, and all 530 ITC settings.

///|
fn lattice_centering_translations(
  letter : Char,
) -> (Centering, Array[SymOp]) raise CrystalError {
  let z = rat(0L, 1L)
  let h = rat(1L, 2L)
  let t1 = rat(1L, 3L)
  let t2 = rat(2L, 3L)
  match letter {
    'P' | 'p' => (Primitive, [SymOp::identity()])
    'A' | 'a' => (AFace, [SymOp::identity(), SymOp::translation(z, h, h)])
    'B' | 'b' => (BFace, [SymOp::identity(), SymOp::translation(h, z, h)])
    'C' | 'c' => (CFace, [SymOp::identity(), SymOp::translation(h, h, z)])
    'I' | 'i' => (Body, [SymOp::identity(), SymOp::translation(h, h, h)])
    'R' | 'r' =>
      (
        Rhombohedral,
        [
          SymOp::identity(),
          SymOp::translation(t2, t1, t1),
          SymOp::translation(t1, t2, t2),
        ],
      )
    'F' | 'f' =>
      (
        Face,
        [
          SymOp::identity(),
          SymOp::translation(z, h, h),
          SymOp::translation(h, z, h),
          SymOp::translation(h, h, z),
        ],
      )
    _ => raise InvalidHallSymbol("unknown lattice centering symbol '\{letter}'")
  }
}

///|
fn neg_rot(r : FixedArray[Int32]) -> FixedArray[Int32] {
  let out = FixedArray::make(9, 0)
  for i = 0; i < 9; i = i + 1 {
    out[i] = -r[i]
  }
  out
}

///|
fn hall_rotation_matrix(
  order : Int32,
  axis : Char,
  prev_order : Int32,
  prev_axis : Char,
  hall : String,
) -> FixedArray[Int32] raise CrystalError {
  match (order, axis) {
    (1, _) => [1, 0, 0, 0, 1, 0, 0, 0, 1]
    (2, 'x') => [1, 0, 0, 0, -1, 0, 0, 0, -1]
    (2, 'y') => [-1, 0, 0, 0, 1, 0, 0, 0, -1]
    (2, 'z') => [-1, 0, 0, 0, -1, 0, 0, 0, 1]
    (3, 'z') => [0, -1, 0, 1, -1, 0, 0, 0, 1]
    (3, '*') => [0, 0, 1, 1, 0, 0, 0, 1, 0]
    (4, 'x') => [1, 0, 0, 0, 0, -1, 0, 1, 0]
    (4, 'y') => [0, 0, 1, 0, 1, 0, -1, 0, 0]
    (4, 'z') => [0, -1, 0, 1, 0, 0, 0, 0, 1]
    (6, 'z') => [1, -1, 0, 1, 0, 0, 0, 0, 1]
    // Hall (1981): the 2' / 2" direction depends only on the preceding axis:
    // x -> b-c / b+c, y -> a-c / a+c, z -> a-b / a+b.
    (2, '\'') =>
      if (prev_axis == 'z' && (prev_order == 3 || prev_order == 6)) ||
        (prev_axis == '*' && prev_order == 3) {
        [0, -1, 0, -1, 0, 0, 0, 0, -1]
      } else if prev_axis == 'z' && (prev_order == 2 || prev_order == 4) {
        [0, -1, 0, -1, 0, 0, 0, 0, -1]
      } else if prev_axis == 'x' && (prev_order == 2 || prev_order == 4) {
        [-1, 0, 0, 0, 0, -1, 0, -1, 0]
      } else if prev_axis == 'y' && (prev_order == 2 || prev_order == 4) {
        [0, 0, -1, 0, -1, 0, -1, 0, 0]
      } else {
        raise InvalidHallSymbol("invalid prime axis in Hall symbol '\{hall}'")
      }
    (2, '"') =>
      if prev_axis == 'z' && (prev_order == 3 || prev_order == 6) {
        [0, 1, 0, 1, 0, 0, 0, 0, -1]
      } else if prev_axis == 'z' && (prev_order == 2 || prev_order == 4) {
        [0, 1, 0, 1, 0, 0, 0, 0, -1]
      } else if prev_axis == 'x' && (prev_order == 2 || prev_order == 4) {
        [-1, 0, 0, 0, 0, 1, 0, 1, 0]
      } else if prev_axis == 'y' && (prev_order == 2 || prev_order == 4) {
        [0, 0, 1, 0, -1, 0, 1, 0, 0]
      } else {
        raise InvalidHallSymbol(
          "invalid double-prime axis in Hall symbol '\{hall}'",
        )
      }
    _ =>
      raise InvalidHallSymbol(
        "unsupported rotation (\{order}, \{axis}) in Hall symbol '\{hall}'",
      )
  }
}

///|
fn split_whitespace(s : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in s {
    if ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n' {
      if !cur.is_empty() {
        out.push(cur.to_string())
        cur.reset()
      }
    } else {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
/// Parses a Hall symbol into `(centering, all_symmetry_operations)`.
pub fn parse_hall_symbol(
  hall : String,
) -> (Centering, Array[SymOp]) raise CrystalError {
  // Separate optional origin shift "(vx vy vz)"
  let chars = hall.to_array()
  let mut paren_open = -1
  let mut paren_close = -1
  for i = 0; i < chars.length(); i = i + 1 {
    if chars[i] == '(' {
      paren_open = i
    } else if chars[i] == ')' {
      paren_close = i
    }
  }
  let mut shift : FixedArray[@rational.Rational[Int64]] = [
    rat(0L, 1L),
    rat(0L, 1L),
    rat(0L, 1L),
  ]
  let main_str = if paren_open >= 0 {
    if paren_close <= paren_open {
      raise InvalidHallSymbol("unclosed origin shift in Hall symbol '\{hall}'")
    }
    let shift_buf = StringBuilder()
    for i = paren_open + 1; i < paren_close; i = i + 1 {
      shift_buf.write_char(chars[i])
    }
    let sparts = split_whitespace(shift_buf.to_string())
    if sparts.length() != 3 {
      raise InvalidHallSymbol(
        "origin shift must have 3 integer components in '\{hall}'",
      )
    }
    let vs : FixedArray[Int64] = [0L, 0L, 0L]
    for k = 0; k < 3; k = k + 1 {
      match parse_int64_str(sparts[k]) {
        Some(v) => vs[k] = v
        None =>
          raise InvalidHallSymbol("invalid origin shift integer in '\{hall}'")
      }
    }
    shift = [rat(vs[0], 12L), rat(vs[1], 12L), rat(vs[2], 12L)]
    let mb = StringBuilder()
    for i = 0; i < paren_open; i = i + 1 {
      mb.write_char(chars[i])
    }
    mb.to_string()
  } else {
    hall
  }
  let tokens = split_whitespace(main_str)
  if tokens.length() < 2 {
    raise InvalidHallSymbol("Hall symbol too short: '\{hall}'")
  }
  // Parse lattice prefix (optional leading '-' for centrosymmetry)
  let lat_tok = tokens[0].to_array()
  let (centro, lat_char) = if lat_tok.length() == 2 && lat_tok[0] == '-' {
    (true, lat_tok[1])
  } else if lat_tok.length() == 1 {
    (false, lat_tok[0])
  } else {
    raise InvalidHallSymbol(
      "invalid lattice symbol '\{tokens[0]}' in '\{hall}'",
    )
  }
  let (centering, gens) = lattice_centering_translations(lat_char)
  if centro {
    gens.push(SymOp::inversion())
  }
  let mut prev_order = 1
  let mut prev_axis = 'z'
  for pos = 1; pos < tokens.length(); pos = pos + 1 {
    let tok = tokens[pos].to_array()
    let tlen = tok.length()
    let mut i = 0
    let mut improper = false
    if i < tlen && tok[i] == '-' {
      improper = true
      i = i + 1
    }
    if i >= tlen {
      raise InvalidHallSymbol("empty generator token in '\{hall}'")
    }
    let order = match tok[i] {
      '1' => 1
      '2' => 2
      '3' => 3
      '4' => 4
      '6' => 6
      _ =>
        raise InvalidHallSymbol(
          "invalid rotation order '\{tok[i]}' in '\{hall}'",
        )
    }
    i = i + 1
    // Explicit or implicit axis
    let mut axis = '\u0000'
    if i < tlen {
      let c = tok[i]
      if c == 'x' || c == 'y' || c == 'z' || c == '\'' || c == '"' || c == '*' {
        axis = c
        i = i + 1
      } else if c == '=' {
        axis = '"'
        i = i + 1
      }
    }
    if axis == '\u0000' {
      if order == 1 || pos == 1 {
        axis = 'z'
      } else if pos == 2 {
        if prev_order == 2 || prev_order == 4 {
          axis = 'x'
        } else if prev_order == 3 || prev_order == 6 {
          axis = '\''
        } else {
          axis = 'x'
        }
      } else if pos == 3 && order == 3 {
        axis = '*'
      } else {
        axis = 'x'
      }
    }
    let mut rmat = hall_rotation_matrix(
      order, axis, prev_order, prev_axis, hall,
    )
    if improper {
      rmat = neg_rot(rmat)
    }
    // Translation modifiers
    let mut tx = rat(0L, 1L)
    let mut ty = rat(0L, 1L)
    let mut tz = rat(0L, 1L)
    while i < tlen {
      let ch = tok[i]
      if ch >= '1' && ch <= '5' {
        let sub = (ch.to_int() - '0'.to_int()).to_int64()
        let frac = rat(sub, order.to_int64())
        if axis == 'x' {
          tx = tx + frac
        } else if axis == 'y' {
          ty = ty + frac
        } else if axis == 'z' {
          tz = tz + frac
        } else {
          raise InvalidHallSymbol(
            "screw subscript on non-principal axis in '\{hall}'",
          )
        }
      } else {
        match ch {
          'a' => tx = tx + rat(1L, 2L)
          'b' => ty = ty + rat(1L, 2L)
          'c' => tz = tz + rat(1L, 2L)
          'n' => {
            tx = tx + rat(1L, 2L)
            ty = ty + rat(1L, 2L)
            tz = tz + rat(1L, 2L)
          }
          'u' => tx = tx + rat(1L, 4L)
          'v' => ty = ty + rat(1L, 4L)
          'w' => tz = tz + rat(1L, 4L)
          'd' => {
            tx = tx + rat(1L, 4L)
            ty = ty + rat(1L, 4L)
            tz = tz + rat(1L, 4L)
          }
          _ =>
            raise InvalidHallSymbol(
              "unknown translation modifier '\{ch}' in '\{hall}'",
            )
        }
      }
      i = i + 1
    }
    gens.push(SymOp::from_rot_trans(rmat, [tx, ty, tz]))
    if pos == 1 {
      prev_order = order
      prev_axis = axis
    }
  }
  // Apply origin shift V: g' = (I, +V) ∘ g ∘ (I, -V) => w' = (w + (I - W) V) mod 1
  let has_shift = shift[0] != rat(0L, 1L) ||
    shift[1] != rat(0L, 1L) ||
    shift[2] != rat(0L, 1L)
  let final_gens = if has_shift {
    let shifted : Array[SymOp] = []
    for g in gens {
      let w = g.rot
      let nt : FixedArray[@rational.Rational[Int64]] = FixedArray::make(
        3,
        rat(0L, 1L),
      )
      for r = 0; r < 3; r = r + 1 {
        let mut delta = rat(0L, 1L)
        for c = 0; c < 3; c = c + 1 {
          let id_minus_w = (if r == c { 1 } else { 0 }) - w[r * 3 + c]
          delta = delta + rat(id_minus_w.to_int64(), 1L) * shift[c]
        }
        nt[r] = wrap_rat(g.trans[r] + delta)
      }
      shifted.push(SymOp::from_rot_trans(w, nt))
    }
    shifted
  } else {
    gens
  }
  let ops = generate_group(final_gens)
  (centering, ops)
}
