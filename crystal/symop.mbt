///|
/// Exact crystallographic symmetry operation `(W, w)` where:
/// - `rot` is a row-major 3x3 integer unimodular matrix (`det = +1` or `-1`),
/// - `trans` is a length-3 exact rational translation vector normalized modulo 1 into `[0, 1)`.
#derive(Eq, Debug)
pub struct SymOp {
  rot : FixedArray[Int32]
  trans : FixedArray[@rational.Rational[Int64]]
}

///|
fn rat(num : Int64, den : Int64) -> @rational.Rational[Int64] {
  match @rational.new(num, den) {
    Some(r) => r
    None => abort("zero denominator in rational construction")
  }
}

///|
fn wrap_rat(r : @rational.Rational[Int64]) -> @rational.Rational[Int64] {
  let f = @rational.floor(r)
  let w = r - rat(f, 1L)
  if w < rat(0L, 1L) {
    w + rat(1L, 1L)
  } else if w >= rat(1L, 1L) {
    w - rat(1L, 1L)
  } else {
    w
  }
}

///|
fn det3_int(m : FixedArray[Int32]) -> Int32 {
  m[0] * (m[4] * m[8] - m[5] * m[7]) -
  m[1] * (m[3] * m[8] - m[5] * m[6]) +
  m[2] * (m[3] * m[7] - m[4] * m[6])
}

///|
/// Creates a `SymOp` from a row-major 3x3 integer rotation matrix and 3 rational translations.
pub fn SymOp::from_rot_trans(
  rot : FixedArray[Int32],
  trans : FixedArray[@rational.Rational[Int64]],
) -> SymOp raise CrystalError {
  if rot.length() != 9 || trans.length() != 3 {
    raise InvalidSymOp("rotation must have 9 entries and translation 3 entries")
  }
  let d = det3_int(rot)
  if d != 1 && d != -1 {
    raise InvalidSymOp(
      "rotation matrix must be unimodular (det = +/-1), got \{d}",
    )
  }
  let r_copy = FixedArray::make(9, 0)
  for i = 0; i < 9; i = i + 1 {
    r_copy[i] = rot[i]
  }
  let t_copy : FixedArray[@rational.Rational[Int64]] = [
    wrap_rat(trans[0]),
    wrap_rat(trans[1]),
    wrap_rat(trans[2]),
  ]
  { rot: r_copy, trans: t_copy, }
}

///|
/// Creates a `SymOp` from integer rotation matrix and translation fractions `(n/d)`.
pub fn SymOp::from_ints(
  rot : FixedArray[Int32],
  tn : FixedArray[Int64],
  td : FixedArray[Int64],
) -> SymOp raise CrystalError {
  if td.length() != 3 || tn.length() != 3 {
    raise InvalidSymOp(
      "translation numerator/denominator arrays must have length 3",
    )
  }
  if td[0] == 0L || td[1] == 0L || td[2] == 0L {
    raise InvalidSymOp("zero denominator in symmetry translation")
  }
  SymOp::from_rot_trans(rot, [
    rat(tn[0], td[0]),
    rat(tn[1], td[1]),
    rat(tn[2], td[2]),
  ])
}

///|
pub fn SymOp::identity() -> SymOp {
  {
    rot: [1, 0, 0, 0, 1, 0, 0, 0, 1],
    trans: [rat(0L, 1L), rat(0L, 1L), rat(0L, 1L)],
  }
}

///|
pub fn SymOp::inversion() -> SymOp {
  {
    rot: [-1, 0, 0, 0, -1, 0, 0, 0, -1],
    trans: [rat(0L, 1L), rat(0L, 1L), rat(0L, 1L)],
  }
}

///|
pub fn SymOp::translation(
  tx : @rational.Rational[Int64],
  ty : @rational.Rational[Int64],
  tz : @rational.Rational[Int64],
) -> SymOp {
  {
    rot: [1, 0, 0, 0, 1, 0, 0, 0, 1],
    trans: [wrap_rat(tx), wrap_rat(ty), wrap_rat(tz)],
  }
}

///|
pub fn SymOp::det(self : SymOp) -> Int32 {
  det3_int(self.rot)
}

///|
pub fn SymOp::trace(self : SymOp) -> Int32 {
  self.rot[0] + self.rot[4] + self.rot[8]
}

///|
pub fn SymOp::is_identity(self : SymOp) -> Bool {
  self.is_pure_translation() &&
  self.trans[0] == rat(0L, 1L) &&
  self.trans[1] == rat(0L, 1L) &&
  self.trans[2] == rat(0L, 1L)
}

///|
pub fn SymOp::is_pure_translation(self : SymOp) -> Bool {
  let r = self.rot
  r[0] == 1 &&
  r[1] == 0 &&
  r[2] == 0 &&
  r[3] == 0 &&
  r[4] == 1 &&
  r[5] == 0 &&
  r[6] == 0 &&
  r[7] == 0 &&
  r[8] == 1
}

///|
pub fn SymOp::is_inversion_rotation(self : SymOp) -> Bool {
  let r = self.rot
  r[0] == -1 &&
  r[1] == 0 &&
  r[2] == 0 &&
  r[3] == 0 &&
  r[4] == -1 &&
  r[5] == 0 &&
  r[6] == 0 &&
  r[7] == 0 &&
  r[8] == -1
}

///|
/// Composes two symmetry operations: `(self ∘ other)(x) = self(other(x))`.
pub fn SymOp::compose(self : SymOp, other : SymOp) -> SymOp {
  let a = self.rot
  let b = other.rot
  let rot = FixedArray::make(9, 0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      rot[i * 3 + j] = a[i * 3] * b[j] +
        a[i * 3 + 1] * b[3 + j] +
        a[i * 3 + 2] * b[6 + j]
    }
  }
  let trans : FixedArray[@rational.Rational[Int64]] = FixedArray::make(
    3,
    rat(0L, 1L),
  )
  for i = 0; i < 3; i = i + 1 {
    let sum = rat(a[i * 3].to_int64(), 1L) * other.trans[0] +
      rat(a[i * 3 + 1].to_int64(), 1L) * other.trans[1] +
      rat(a[i * 3 + 2].to_int64(), 1L) * other.trans[2] +
      self.trans[i]
    trans[i] = wrap_rat(sum)
  }
  { rot, trans, }
}

///|
/// Exact group inverse `(W^{-1}, (-W^{-1} w) mod 1)`.
pub fn SymOp::inverse(self : SymOp) -> SymOp {
  let m = self.rot
  let d = det3_int(m)
  let inv = FixedArray::make(9, 0)
  inv[0] = (m[4] * m[8] - m[5] * m[7]) * d
  inv[1] = (m[2] * m[7] - m[1] * m[8]) * d
  inv[2] = (m[1] * m[5] - m[2] * m[4]) * d
  inv[3] = (m[5] * m[6] - m[3] * m[8]) * d
  inv[4] = (m[0] * m[8] - m[2] * m[6]) * d
  inv[5] = (m[2] * m[3] - m[0] * m[5]) * d
  inv[6] = (m[3] * m[7] - m[4] * m[6]) * d
  inv[7] = (m[1] * m[6] - m[0] * m[7]) * d
  inv[8] = (m[0] * m[4] - m[1] * m[3]) * d
  let trans : FixedArray[@rational.Rational[Int64]] = FixedArray::make(
    3,
    rat(0L, 1L),
  )
  for i = 0; i < 3; i = i + 1 {
    let sum = -(rat(inv[i * 3].to_int64(), 1L) * self.trans[0] +
      rat(inv[i * 3 + 1].to_int64(), 1L) * self.trans[1] +
      rat(inv[i * 3 + 2].to_int64(), 1L) * self.trans[2])
    trans[i] = wrap_rat(sum)
  }
  { rot: inv, trans, }
}

///|
/// Applies this symmetry operation to fractional coordinates without wrapping into `[0, 1)`.
pub fn SymOp::apply_frac(self : SymOp, f : Vec3) -> Vec3 {
  let r = self.rot
  let t0 = self.trans[0].to_double()
  let t1 = self.trans[1].to_double()
  let t2 = self.trans[2].to_double()
  {
    x: r[0].to_double() * f.x +
    r[1].to_double() * f.y +
    r[2].to_double() * f.z +
    t0,
    y: r[3].to_double() * f.x +
    r[4].to_double() * f.y +
    r[5].to_double() * f.z +
    t1,
    z: r[6].to_double() * f.x +
    r[7].to_double() * f.y +
    r[8].to_double() * f.z +
    t2,
  }
}

///|
/// Applies this symmetry operation to fractional coordinates and wraps into `[0, 1)`.
pub fn SymOp::apply_frac_wrapped(self : SymOp, f : Vec3) -> Vec3 {
  self.apply_frac(f).wrap_unit()
}

///|
/// Transforms Miller indices `(h, k, l)` in reciprocal space: `h' = h * W`.
pub fn SymOp::apply_hkl(
  self : SymOp,
  h : Int32,
  k : Int32,
  l : Int32,
) -> (Int32, Int32, Int32) {
  let r = self.rot
  (
    h * r[0] + k * r[3] + l * r[6],
    h * r[1] + k * r[4] + l * r[7],
    h * r[2] + k * r[5] + l * r[8],
  )
}

///|
/// Returns the exact fractional phase shift `h * w_x + k * w_y + l * w_z` (in cycles, not radians).
pub fn SymOp::phase_cycles(
  self : SymOp,
  h : Int32,
  k : Int32,
  l : Int32,
) -> @rational.Rational[Int64] {
  rat(h.to_int64(), 1L) * self.trans[0] +
  rat(k.to_int64(), 1L) * self.trans[1] +
  rat(l.to_int64(), 1L) * self.trans[2]
}

///|
/// Returns the phase shift `2 * pi * (h . w)` in radians for structure factor calculations.
pub fn SymOp::phase_radians(
  self : SymOp,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Double {
  2.0 * @math.PI * self.phase_cycles(h, k, l).to_double()
}

///|
/// Canonical unique string key for exact deduplication in group closure.
pub fn SymOp::canonical_key(self : SymOp) -> String {
  let buf = StringBuilder()
  for i = 0; i < 9; i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(self.rot[i].to_string())
  }
  buf.write_char('|')
  for i = 0; i < 3; i = i + 1 {
    if i > 0 {
      buf.write_char(',')
    }
    buf.write_string(self.trans[i].numerator().to_string())
    buf.write_char('/')
    buf.write_string(self.trans[i].denominator().to_string())
  }
  buf.to_string()
}

///|
fn format_rat_term(r : @rational.Rational[Int64], has_prior : Bool) -> String {
  let n = r.numerator()
  let d = r.denominator()
  if n == 0L {
    return ""
  }
  let prefix = if has_prior && n > 0L { "+" } else { "" }
  if d == 1L {
    "\{prefix}\{n}"
  } else {
    "\{prefix}\{n}/\{d}"
  }
}

///|
/// Formats this symmetry operation in standard Jones faithful notation (e.g. `"-x+1/2, y+1/2, -z"`).
pub fn SymOp::to_xyz(self : SymOp) -> String {
  let axes = ['x', 'y', 'z']
  let out = StringBuilder()
  for row = 0; row < 3; row = row + 1 {
    if row > 0 {
      out.write_string(", ")
    }
    let mut has_term = false
    for col = 0; col < 3; col = col + 1 {
      let c = self.rot[row * 3 + col]
      if c == 0 {
        continue
      }
      if c > 0 {
        if has_term {
          out.write_char('+')
        }
        if c != 1 {
          out.write_string(c.to_string())
        }
      } else if c == -1 {
        out.write_char('-')
      } else {
        out.write_string(c.to_string())
      }
      out.write_char(axes[col])
      has_term = true
    }
    let t_str = format_rat_term(self.trans[row], has_term)
    if !t_str.is_empty() {
      out.write_string(t_str)
      has_term = true
    }
    if !has_term {
      out.write_char('0')
    }
  }
  out.to_string()
}

///|
fn parse_int64_str(s : String) -> Int64? {
  if s.is_empty() {
    return None
  }
  let mut i = 0
  let mut sign = 1L
  let chars = s.to_array()
  if chars[0] == '-' {
    sign = -1L
    i = 1
  } else if chars[0] == '+' {
    i = 1
  }
  if i >= chars.length() {
    return None
  }
  let mut acc = 0L
  while i < chars.length() {
    let ch = chars[i]
    if ch < '0' || ch > '9' {
      return None
    }
    acc = acc * 10L + (ch.to_int() - '0'.to_int()).to_int64()
    i = i + 1
  }
  Some(sign * acc)
}

///|
fn parse_decimal_to_rational(s : String) -> @rational.Rational[Int64]? {
  // Snap standard crystallographic decimals (denominators 1, 2, 3, 4, 6, 8, 12)
  // before falling back to general decimal rational parsing.
  let v = @string.parse_double(s) catch { _ => return None }
  let dens : FixedArray[Int64] = [1L, 2L, 3L, 4L, 6L, 8L, 12L]
  for i = 0; i < dens.length(); i = i + 1 {
    let d = dens[i]
    let scaled = v * d.to_double()
    let nearest = scaled.round()
    // Compare in fractional-coordinate space so the tolerance does not shrink with `d`
    // (0.667 must snap to 2/3 just like 0.333 snaps to 1/3).
    if (v - nearest / d.to_double()).abs() < 1.0e-3 {
      return Some(rat(nearest.to_int64(), d))
    }
  }
  let r = @rational.from_double(v) catch { _ => return None }
  Some(r)
}

///|
fn parse_xyz_component(
  expr : String,
) -> (Int32, Int32, Int32, @rational.Rational[Int64]) raise CrystalError {
  // Strip whitespace and lowercase
  let cleaned = StringBuilder()
  for ch in expr {
    if ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n' {
      continue
    }
    if ch == 'X' {
      cleaned.write_char('x')
    } else if ch == 'Y' {
      cleaned.write_char('y')
    } else if ch == 'Z' {
      cleaned.write_char('z')
    } else {
      cleaned.write_char(ch)
    }
  }
  let s = cleaned.to_string()
  if s.is_empty() {
    raise InvalidSymOp("empty component in xyz symmetry expression")
  }
  let chars = s.to_array()
  let n = chars.length()
  let mut i = 0
  let mut cx = 0
  let mut cy = 0
  let mut cz = 0
  let mut trans = rat(0L, 1L)
  while i < n {
    let mut sign = 1
    if chars[i] == '+' {
      i = i + 1
    } else if chars[i] == '-' {
      sign = -1
      i = i + 1
    }
    if i >= n {
      raise InvalidSymOp("dangling sign in xyz component '\{expr}'")
    }
    let start = i
    while i < n && chars[i] != '+' && chars[i] != '-' {
      i = i + 1
    }
    let term_buf = StringBuilder()
    for k = start; k < i; k = k + 1 {
      term_buf.write_char(chars[k])
    }
    if i == start {
      raise InvalidSymOp("empty term in xyz component '\{expr}'")
    }
    let term = term_buf.to_string()
    let tchars = term.to_array()
    let tlen = tchars.length()
    let last = tchars[tlen - 1]
    if last == 'x' || last == 'y' || last == 'z' {
      let coeff_str_buf = StringBuilder()
      let mut end_idx = tlen - 1
      if end_idx > 0 && tchars[end_idx - 1] == '*' {
        end_idx = end_idx - 1
      }
      for k = 0; k < end_idx; k = k + 1 {
        coeff_str_buf.write_char(tchars[k])
      }
      let coeff_str = coeff_str_buf.to_string()
      let coeff = if coeff_str.is_empty() {
        1
      } else {
        match parse_int64_str(coeff_str) {
          Some(v) => v.to_int()
          None =>
            raise InvalidSymOp(
              "invalid axis coefficient '\{term}' in '\{expr}'",
            )
        }
      }
      let signed = sign * coeff
      if last == 'x' {
        cx += signed
      } else if last == 'y' {
        cy += signed
      } else {
        cz += signed
      }
    } else {
      // Pure numeric or fraction term
      let mut slash_idx = -1
      for k = 0; k < tlen; k = k + 1 {
        if tchars[k] == '/' {
          slash_idx = k
          break
        }
      }
      let val = if slash_idx >= 0 {
        let nb = StringBuilder()
        let db = StringBuilder()
        for k = 0; k < slash_idx; k = k + 1 {
          nb.write_char(tchars[k])
        }
        for k = slash_idx + 1; k < tlen; k = k + 1 {
          db.write_char(tchars[k])
        }
        match
          (parse_int64_str(nb.to_string()), parse_int64_str(db.to_string())) {
          (Some(num), Some(den)) if den != 0L => rat(num, den)
          _ => raise InvalidSymOp("invalid fraction '\{term}' in '\{expr}'")
        }
      } else {
        match parse_decimal_to_rational(term) {
          Some(r) => r
          None =>
            raise InvalidSymOp("invalid numeric term '\{term}' in '\{expr}'")
        }
      }
      if sign < 0 {
        trans = trans - val
      } else {
        trans = trans + val
      }
    }
  }
  (cx, cy, cz, wrap_rat(trans))
}

///|
/// Parses a Jones faithful symmetry operation string such as `"-x+1/2, y+1/2, -z"`.
pub fn SymOp::parse_xyz(s : String) -> SymOp raise CrystalError {
  let parts : Array[String] = []
  let cur = StringBuilder()
  for ch in s {
    if ch == ',' {
      parts.push(cur.to_string())
      cur.reset()
    } else {
      cur.write_char(ch)
    }
  }
  parts.push(cur.to_string())
  if parts.length() != 3 {
    raise InvalidSymOp(
      "expected 3 comma-separated components in '\{s}', got \{parts.length()}",
    )
  }
  let (r00, r01, r02, t0) = parse_xyz_component(parts[0])
  let (r10, r11, r12, t1) = parse_xyz_component(parts[1])
  let (r20, r21, r22, t2) = parse_xyz_component(parts[2])
  SymOp::from_rot_trans([r00, r01, r02, r10, r11, r12, r20, r21, r22], [
    t0, t1, t2,
  ])
}

///|
/// Generates the full finite space group (modulo lattice translations) from a list of generators.
pub fn generate_group(
  generators : Array[SymOp],
  max_order~ : Int32 = 192,
) -> Array[SymOp] raise CrystalError {
  let seen : Map[String, Bool] = Map([])
  let ops : Array[SymOp] = []
  let id = SymOp::identity()
  seen.set(id.canonical_key(), true)
  ops.push(id)
  let gens : Array[SymOp] = []
  for g in generators {
    gens.push(g)
    let inv = g.inverse()
    gens.push(inv)
  }
  let mut head = 0
  while head < ops.length() {
    let cur = ops[head]
    head = head + 1
    for g in gens {
      let c1 = cur.compose(g)
      let k1 = c1.canonical_key()
      if !seen.contains(k1) {
        if ops.length() >= max_order {
          raise InvalidSymOp(
            "symmetry group closure exceeded max_order=\{max_order}",
          )
        }
        seen.set(k1, true)
        ops.push(c1)
      }
      let c2 = g.compose(cur)
      let k2 = c2.canonical_key()
      if !seen.contains(k2) {
        if ops.length() >= max_order {
          raise InvalidSymOp(
            "symmetry group closure exceeded max_order=\{max_order}",
          )
        }
        seen.set(k2, true)
        ops.push(c2)
      }
    }
  }
  ops
}
