///|
/// Wyckoff position metadata for a crystallographic site in a standard ITC space-group setting.
#derive(Eq, Debug)
pub struct WyckoffInfo {
  multiplicity : Int32
  letter : String
  label : String
  site_symmetry_symbol : String
  representative_xyz : String
}

///|
fn wyckoff_letter_from_index(idx : Int32) -> String {
  if idx >= 0 && idx < 26 {
    let ch = Int32::unsafe_to_char(97 + idx) // 'a'..'z'
    ch.to_string()
  } else if idx == 26 {
    "A"
  } else {
    "?"
  }
}

///|
fn decode_wyckoff_affine(
  code : Int32,
) -> (FixedArray[Int32], FixedArray[Int32]) {
  let rot_enc = code % 91125
  let r0 = rot_enc / 2025
  let r1 = rot_enc % 2025 / 45
  let r2 = rot_enc % 45
  let rows : FixedArray[Int32] = [r0, r1, r2]
  let rot = FixedArray::make(9, 0)
  for i = 0; i < 3; i = i + 1 {
    rot[i * 3 + 0] = rows[i] / 9 - 2
    rot[i * 3 + 1] = rows[i] % 9 / 3 - 1
    rot[i * 3 + 2] = rows[i] % 3 - 1
  }
  let trans_enc = code / 91125
  let t24 : FixedArray[Int32] = [
    trans_enc / 576,
    trans_enc % 576 / 24,
    trans_enc % 24,
  ]
  (rot, t24)
}

///|
fn wyckoff_gcd(a : Int32, b : Int32) -> Int32 {
  let mut x = if a < 0 { -a } else { a }
  let mut y = if b < 0 { -b } else { b }
  while y != 0 {
    let t = x % y
    x = y
    y = t
  }
  if x == 0 {
    1
  } else {
    x
  }
}

///|
fn format_wyckoff_component(
  c0 : Int32,
  c1 : Int32,
  c2 : Int32,
  t24 : Int32,
) -> String {
  let buf = StringBuilder()
  let coeffs : FixedArray[Int32] = [c0, c1, c2]
  let vars : FixedArray[String] = ["x", "y", "z"]
  let mut has_term = false
  for j = 0; j < 3; j = j + 1 {
    let c = coeffs[j]
    if c == 0 {
      continue
    }
    if has_term {
      if c > 0 {
        buf.write_char('+')
      } else {
        buf.write_char('-')
      }
    } else if c < 0 {
      buf.write_char('-')
    }
    let abs_c = if c < 0 { -c } else { c }
    if abs_c != 1 {
      buf.write_string(abs_c.to_string())
    }
    buf.write_string(vars[j])
    has_term = true
  }
  let t = (t24 % 24 + 24) % 24
  if t != 0 {
    let g = wyckoff_gcd(t, 24)
    let num = t / g
    let den = 24 / g
    if has_term {
      buf.write_char('+')
    }
    buf.write_string("\{num}/\{den}")
    has_term = true
  }
  if !has_term {
    "0"
  } else {
    buf.to_string()
  }
}

///|
fn format_wyckoff_xyz(
  rot : FixedArray[Int32],
  t24 : FixedArray[Int32],
) -> String {
  let s0 = format_wyckoff_component(rot[0], rot[1], rot[2], t24[0])
  let s1 = format_wyckoff_component(rot[3], rot[4], rot[5], t24[1])
  let s2 = format_wyckoff_component(rot[6], rot[7], rot[8], t24[2])
  "\{s0}, \{s1}, \{s2}"
}

///|
fn make_wyckoff_info(entry_idx : Int32, local_idx : Int32) -> WyckoffInfo {
  let mult = wyckoff_mults[entry_idx]
  let letter = wyckoff_letter_from_index(local_idx)
  let sym = wyckoff_site_sym_names[wyckoff_site_sym_idx[entry_idx]]
  let (rot, t24) = decode_wyckoff_affine(wyckoff_coords[entry_idx])
  {
    multiplicity: mult,
    letter,
    label: "\{mult}\{letter}",
    site_symmetry_symbol: sym,
    representative_xyz: format_wyckoff_xyz(rot, t24),
  }
}

///|
fn wrap_signed_unit(d : Double) -> Double {
  let mut v = d - d.floor()
  if v >= 0.5 {
    v -= 1.0
  }
  v
}

///|
fn matches_wyckoff_affine(
  p : Vec3,
  rot : FixedArray[Int32],
  t24 : FixedArray[Int32],
  tol : Double,
) -> Bool {
  let rx = rot[0].to_double() * p.x +
    rot[1].to_double() * p.y +
    rot[2].to_double() * p.z +
    t24[0].to_double() / 24.0
  let ry = rot[3].to_double() * p.x +
    rot[4].to_double() * p.y +
    rot[5].to_double() * p.z +
    t24[1].to_double() / 24.0
  let rz = rot[6].to_double() * p.x +
    rot[7].to_double() * p.y +
    rot[8].to_double() * p.z +
    t24[2].to_double() / 24.0
  wrap_signed_unit(rx - p.x).abs() <= tol &&
  wrap_signed_unit(ry - p.y).abs() <= tol &&
  wrap_signed_unit(rz - p.z).abs() <= tol
}

///|
/// Lists all Wyckoff positions of this space-group setting in ascending ITC letter order
/// (`a`, `b`, ..., general position). Returns an empty array if `hall_number` is not in `1..530`.
pub fn SpaceGroup::wyckoff_positions(self : SpaceGroup) -> Array[WyckoffInfo] {
  let h = self.hall_number
  if h < 1 || h > 530 {
    return []
  }
  let start = wyckoff_offsets[h - 1]
  let end = wyckoff_offsets[h]
  let out : Array[WyckoffInfo] = []
  for i = start; i < end; i = i + 1 {
    out.push(make_wyckoff_info(i, i - start))
  }
  out
}

///|
/// Identifies the ITC Wyckoff position (multiplicity, letter, site-symmetry symbol, and
/// representative coordinates) for a fractional coordinate `frac` in this space group.
///
/// Works for any symmetry-equivalent image of a Wyckoff site by testing the full orbit
/// `self.expand_position(frac, tol~)` against the ITC Wyckoff affine manifolds of matching
/// multiplicity.
pub fn SpaceGroup::identify_wyckoff(
  self : SpaceGroup,
  frac : Vec3,
  tol~ : Double = 1.0e-3,
) -> WyckoffInfo? {
  let h = self.hall_number
  if h < 1 || h > 530 {
    return None
  }
  let start = wyckoff_offsets[h - 1]
  let end = wyckoff_offsets[h]
  let orbit = self.expand_position(frac, tol~)
  let mult = orbit.length()
  // Pass 1: exact multiplicity match
  for i = start; i < end; i = i + 1 {
    if wyckoff_mults[i] != mult {
      continue
    }
    let (rot, t24) = decode_wyckoff_affine(wyckoff_coords[i])
    for p in orbit {
      if matches_wyckoff_affine(p, rot, t24, tol) {
        return Some(make_wyckoff_info(i, i - start))
      }
    }
  }
  // Pass 2: fallback to lowest-multiplicity matching manifold (handles borderline tolerances)
  for i = start; i < end; i = i + 1 {
    let (rot, t24) = decode_wyckoff_affine(wyckoff_coords[i])
    for p in orbit {
      if matches_wyckoff_affine(p, rot, t24, tol) {
        return Some(make_wyckoff_info(i, i - start))
      }
    }
  }
  None
}

///|
/// Identifies the Wyckoff position metadata for each asymmetric site in this crystal structure.
pub fn CrystalStructure::wyckoff_infos(
  self : CrystalStructure,
  tol~ : Double = 1.0e-3,
) -> Array[WyckoffInfo?] {
  let snap_tol = effective_cart_tol(
    self.lattice,
    if tol < 1.0e-4 {
      tol
    } else {
      1.0e-4
    },
  )
  let out : Array[WyckoffInfo?] = []
  for s in self.asymmetric_sites {
    let snapped = snap_frac_to_symmetry(
      self.space_group,
      self.lattice,
      s.frac,
      snap_tol,
    )
    out.push(self.space_group.identify_wyckoff(snapped, tol~))
  }
  out
}

///|
/// Returns Wyckoff labels (e.g. `"8a"`, `"12c"`, `"18e"`) for each asymmetric site.
/// Falls back to `"{multiplicity}?"` if the space group has no standard Hall number.
pub fn CrystalStructure::wyckoff_labels(
  self : CrystalStructure,
  tol~ : Double = 1.0e-3,
) -> Array[String] {
  let snap_tol = effective_cart_tol(
    self.lattice,
    if tol < 1.0e-4 {
      tol
    } else {
      1.0e-4
    },
  )
  let out : Array[String] = []
  for s in self.asymmetric_sites {
    let snapped = snap_frac_to_symmetry(
      self.space_group,
      self.lattice,
      s.frac,
      snap_tol,
    )
    match self.space_group.identify_wyckoff(snapped, tol~) {
      Some(w) => out.push(w.label)
      None => {
        let m = self.space_group.site_multiplicity(snapped, tol~)
        out.push("\{m}?")
      }
    }
  }
  out
}
