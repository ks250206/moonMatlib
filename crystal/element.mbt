///|
/// Chemical element metadata (atomic number Z = 1..118, symbol, standard atomic weight).
#derive(Eq, Debug)
pub struct Element {
  z : Int32
  symbol : String
  atomic_weight : Double
}

///|
/// Standard periodic table (Z = 1..118, IUPAC standard atomic weights).
let periodic_table : FixedArray[(String, Double)] = [
  ("H", 1.008),
  ("He", 4.002602),
  ("Li", 6.94),
  ("Be", 9.0121831),
  ("B", 10.81),
  ("C", 12.011),
  ("N", 14.007),
  ("O", 15.999),
  ("F", 18.998403163),
  ("Ne", 20.1797),
  ("Na", 22.98976928),
  ("Mg", 24.305),
  ("Al", 26.9815385),
  ("Si", 28.085),
  ("P", 30.973761998),
  ("S", 32.06),
  ("Cl", 35.45),
  ("Ar", 39.948),
  ("K", 39.0983),
  ("Ca", 40.078),
  ("Sc", 44.955908),
  ("Ti", 47.867),
  ("V", 50.9415),
  ("Cr", 51.9961),
  ("Mn", 54.938044),
  ("Fe", 55.845),
  ("Co", 58.933194),
  ("Ni", 58.6934),
  ("Cu", 63.546),
  ("Zn", 65.38),
  ("Ga", 69.723),
  ("Ge", 72.63),
  ("As", 74.921595),
  ("Se", 78.971),
  ("Br", 79.904),
  ("Kr", 83.798),
  ("Rb", 85.4678),
  ("Sr", 87.62),
  ("Y", 88.90584),
  ("Zr", 91.224),
  ("Nb", 92.90637),
  ("Mo", 95.95),
  ("Tc", 98.0),
  ("Ru", 101.07),
  ("Rh", 102.9055),
  ("Pd", 106.42),
  ("Ag", 107.8682),
  ("Cd", 112.414),
  ("In", 114.818),
  ("Sn", 118.71),
  ("Sb", 121.76),
  ("Te", 127.6),
  ("I", 126.90447),
  ("Xe", 131.293),
  ("Cs", 132.90545196),
  ("Ba", 137.327),
  ("La", 138.90547),
  ("Ce", 140.116),
  ("Pr", 140.90766),
  ("Nd", 144.242),
  ("Pm", 145.0),
  ("Sm", 150.36),
  ("Eu", 151.964),
  ("Gd", 157.25),
  ("Tb", 158.92535),
  ("Dy", 162.5),
  ("Ho", 164.93033),
  ("Er", 167.259),
  ("Tm", 168.93422),
  ("Yb", 173.045),
  ("Lu", 174.9668),
  ("Hf", 178.49),
  ("Ta", 180.94788),
  ("W", 183.84),
  ("Re", 186.207),
  ("Os", 190.23),
  ("Ir", 192.217),
  ("Pt", 195.084),
  ("Au", 196.966569),
  ("Hg", 200.592),
  ("Tl", 204.38),
  ("Pb", 207.2),
  ("Bi", 208.9804),
  ("Po", 209.0),
  ("At", 210.0),
  ("Rn", 222.0),
  ("Fr", 223.0),
  ("Ra", 226.0),
  ("Ac", 227.0),
  ("Th", 232.0377),
  ("Pa", 231.03588),
  ("U", 238.02891),
  ("Np", 237.0),
  ("Pu", 244.0),
  ("Am", 243.0),
  ("Cm", 247.0),
  ("Bk", 247.0),
  ("Cf", 251.0),
  ("Es", 252.0),
  ("Fm", 257.0),
  ("Md", 258.0),
  ("No", 259.0),
  ("Lr", 266.0),
  ("Rf", 267.0),
  ("Db", 268.0),
  ("Sg", 269.0),
  ("Bh", 270.0),
  ("Hs", 277.0),
  ("Mt", 278.0),
  ("Ds", 281.0),
  ("Rg", 282.0),
  ("Cn", 285.0),
  ("Nh", 286.0),
  ("Fl", 289.0),
  ("Mc", 290.0),
  ("Lv", 293.0),
  ("Ts", 294.0),
  ("Og", 294.0),
]

///|
pub fn Element::from_z(z : Int32) -> Element raise CrystalError {
  if z < 1 || z > periodic_table.length() {
    raise InvalidElement("atomic number must be in 1..118, got \{z}")
  }
  let (symbol, atomic_weight) = periodic_table[z - 1]
  { z, symbol, atomic_weight, }
}

///|
fn normalize_element_case(sym : String) -> String {
  let chars = sym.to_array()
  if chars.is_empty() {
    return ""
  }
  let buf = StringBuilder()
  let c0 = chars[0]
  if c0 >= 'a' && c0 <= 'z' {
    buf.write_char(Int32::unsafe_to_char(c0.to_int() - 32))
  } else {
    buf.write_char(c0)
  }
  for i = 1; i < chars.length(); i = i + 1 {
    let c = chars[i]
    if c >= 'A' && c <= 'Z' {
      buf.write_char(Int32::unsafe_to_char(c.to_int() + 32))
    } else {
      buf.write_char(c)
    }
  }
  buf.to_string()
}

///|
fn is_ascii_alpha(ch : Char) -> Bool {
  (ch >= 'A' && ch <= 'Z') || (ch >= 'a' && ch <= 'z')
}

///|
fn try_element_from_symbol(symbol : String) -> Element? {
  let norm = normalize_element_case(symbol)
  if norm == "D" || norm == "T" {
    return Some({
      z: 1,
      symbol: "H",
      atomic_weight: if norm == "D" {
        2.0141
      } else {
        3.0160
      },
    })
  }
  for i = 0; i < periodic_table.length(); i = i + 1 {
    let (s, w) = periodic_table[i]
    if s == norm {
      return Some({ z: i + 1, symbol: s, atomic_weight: w, })
    }
  }
  None
}

///|
pub fn Element::from_symbol(symbol : String) -> Element raise CrystalError {
  match try_element_from_symbol(symbol) {
    Some(e) => e
    None => raise InvalidElement("unknown element symbol '\{symbol}'")
  }
}

///|
/// Chemical species (element with optional oxidation state / formal charge, e.g. `Fe3+`, `O2-`, `Si`).
#derive(Eq, Debug)
pub struct Species {
  element : Element
  charge : Int32
}

///|
pub fn Species::new(element : Element, charge~ : Int32 = 0) -> Species {
  { element, charge, }
}

///|
/// Parses a numeric magnitude prefix/body for a formal charge (supporting integer
/// or decimal strings like `"3"` or `"2.5"`, returning the integer part without
/// concatenating fractional digits). Returns `None` if any invalid character appears.
fn parse_charge_magnitude(
  chars : Array[Char],
  start : Int32,
  end : Int32,
) -> (Bool, Int32)? {
  let mut has_digit = false
  let mut seen_dot = false
  let mut int_part = 0
  for k = start; k < end; k = k + 1 {
    let ch = chars[k]
    if ch >= '0' && ch <= '9' {
      has_digit = true
      if !seen_dot {
        int_part = int_part * 10 + (ch.to_int() - '0'.to_int())
      }
    } else if ch == '.' && !seen_dot {
      seen_dot = true
    } else {
      return None
    }
  }
  Some((has_digit, int_part))
}

///|
/// Parses a species string such as `"Si"`, `"Fe3+"`, `"Fe+3"`, `"Fe2.5+"`, `"O2-"`,
/// `"O-2"`, `"Na+"`, `"Cl-"`, or CIF atom-site labels such as `"Al1"`, `"Oa1"`, `"OH1"`, `"C_a1"`.
pub fn Species::parse(s : String) -> Species raise CrystalError {
  let trimmed = StringBuilder()
  for ch in s {
    if ch != ' ' && ch != '\t' {
      trimmed.write_char(ch)
    }
  }
  let chars = trimmed.to_string().to_array()
  if chars.is_empty() {
    raise InvalidElement("empty species string")
  }
  if !is_ascii_alpha(chars[0]) {
    raise InvalidElement("no element symbol found in '\{s}'")
  }
  // Extract valid 2-letter or 1-letter element prefix.
  // Try 2-letter element first when second character is alphabetic; fall back to
  // 1-letter element when 2-letter prefix is not a real element (e.g. "Oa1" -> "O", "OH1" -> "O").
  let mut i = 0
  let mut elem_opt : Element? = None
  if chars.length() >= 2 && is_ascii_alpha(chars[1]) {
    let two = StringBuilder()
    two.write_char(chars[0])
    two.write_char(chars[1])
    match try_element_from_symbol(two.to_string()) {
      Some(e) => {
        elem_opt = Some(e)
        i = 2
      }
      None => ()
    }
  }
  if elem_opt is None {
    let one = chars[0].to_string()
    match try_element_from_symbol(one) {
      Some(e) => {
        elem_opt = Some(e)
        i = 1
      }
      None => raise InvalidElement("unknown element symbol in '\{s}'")
    }
  }
  let elem = elem_opt.unwrap()
  let n = chars.length()
  if i >= n {
    return { element: elem, charge: 0, }
  }
  // Check for repeated pure signs such as "Fe++" or "O--"
  let mut all_plus = true
  let mut all_minus = true
  for k = i; k < n; k = k + 1 {
    if chars[k] != '+' {
      all_plus = false
    }
    if chars[k] != '-' {
      all_minus = false
    }
  }
  if all_plus {
    return { element: elem, charge: n - i, }
  }
  if all_minus {
    return { element: elem, charge: -(n - i), }
  }
  // Parse optional formal charge suffix:
  //   Form 1: "+3", "-2", "+2.5", "-1.5"
  //   Form 2: "3+", "2-", "2.5+", "1.5-"
  // Any other suffix (e.g. CIF labels "1", "a1", "H1", "_a1", "1-a") has charge 0.
  let first = chars[i]
  let last = chars[n - 1]
  let charge = if first == '+' || first == '-' {
    let sign = if first == '+' { 1 } else { -1 }
    match parse_charge_magnitude(chars, i + 1, n) {
      Some((true, mag)) => sign * mag
      Some((false, _)) => sign
      None => 0
    }
  } else if last == '+' || last == '-' {
    let sign = if last == '+' { 1 } else { -1 }
    match parse_charge_magnitude(chars, i, n - 1) {
      Some((true, mag)) => sign * mag
      Some((false, _)) => sign
      None => 0
    }
  } else {
    0
  }
  { element: elem, charge, }
}

///|
pub fn Species::label(self : Species) -> String {
  if self.charge == 0 {
    self.element.symbol
  } else if self.charge == 1 {
    "\{self.element.symbol}+"
  } else if self.charge == -1 {
    "\{self.element.symbol}-"
  } else if self.charge > 0 {
    "\{self.element.symbol}\{self.charge}+"
  } else {
    "\{self.element.symbol}\{-self.charge}-"
  }
}
