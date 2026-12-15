///|
/// Immutable chemical composition storing strictly positive elemental amounts
/// in canonical order (ascending atomic number Z).
#derive(Eq, Debug)
pub struct Composition {
  priv items : Array[(String, Double)]
}

///|
fn is_ws_cu(cu : Int32) -> Bool {
  cu == 32 || cu == 9 || cu == 10 || cu == 13
}

///|
fn is_digit_cu(cu : Int32) -> Bool {
  cu >= 48 && cu <= 57
}

///|
fn is_upper_cu(cu : Int32) -> Bool {
  cu >= 65 && cu <= 90
}

///|
fn is_lower_cu(cu : Int32) -> Bool {
  cu >= 97 && cu <= 122
}

///|
fn is_adduct_sep_cu(cu : Int32) -> Bool {
  cu == 46 ||
  cu == 42 ||
  cu == 183 ||
  cu == 8226 ||
  cu == 8729 ||
  cu == 8901 ||
  cu == 12539
}

///|
fn matching_close_cu(open : Int32) -> Int32 {
  if open == 40 {
    41
  } else if open == 91 {
    93
  } else if open == 123 {
    125
  } else {
    0
  }
}

///|
fn is_close_bracket_cu(cu : Int32) -> Bool {
  cu == 41 || cu == 93 || cu == 125
}

///|
fn cu_to_display(cu : Int32) -> String {
  if (cu >= 0 && cu <= 0xD7FF) || (cu >= 0xE000 && cu <= 0xFFFF) {
    Int32::unsafe_to_char(cu).to_string()
  } else {
    "\\u{\{cu}}"
  }
}

///|
let pow10_table : FixedArray[Double] = [
  1.0, 10.0, 100.0, 1.0e3, 1.0e4, 1.0e5, 1.0e6, 1.0e7, 1.0e8, 1.0e9, 1.0e10, 1.0e11,
  1.0e12, 1.0e13, 1.0e14, 1.0e15,
]

///|
let known_solvate_units : FixedArray[String] = [
  "H2O2", "H2O", "D2O", "NH3", "HCl", "HNO3", "H2SO4", "CH3OH", "C2H5OH",
]

///|
fn matches_known_solvate(src : String, len : Int32, pos : Int32) -> Bool {
  if pos >= len {
    return false
  }
  let first = src.code_unit_at(pos).to_int()
  // Fast rejection: all known solvates start with H, D, N, or C.
  if first != 72 && first != 68 && first != 78 && first != 67 {
    return false
  }
  for u = 0; u < known_solvate_units.length(); u = u + 1 {
    let unit = known_solvate_units.unsafe_get(u)
    let ulen = unit.length()
    if pos + ulen <= len && unit.code_unit_at(0).to_int() == first {
      let mut ok = true
      for i = 1; i < ulen; i = i + 1 {
        if src.code_unit_at(pos + i) != unit.code_unit_at(i) {
          ok = false
          break
        }
      }
      if ok {
        let end_pos = pos + ulen
        if end_pos == len {
          return true
        }
        let next_cu = src.code_unit_at(end_pos).to_int()
        if is_ws_cu(next_cu) ||
          is_adduct_sep_cu(next_cu) ||
          is_close_bracket_cu(next_cu) {
          return true
        }
      }
    }
  }
  false
}

///|
fn parse_decimal_slice(
  src : String,
  start : Int32,
  end : Int32,
) -> Double raise CompositionError {
  if start >= end {
    raise InvalidFormula("empty numeric token in formula")
  }
  let mut seen_dot = false
  let mut has_digit = false
  let mut mantissa = 0L
  let mut sig_digits = 0
  let mut frac_digits = 0
  let mut overflow = false
  for i = start; i < end; i = i + 1 {
    let cu = src.code_unit_at(i).to_int()
    if is_digit_cu(cu) {
      has_digit = true
      let d = (cu - 48).to_int64()
      if seen_dot {
        frac_digits = frac_digits + 1
      }
      if !overflow {
        if mantissa != 0L || d != 0L {
          sig_digits = sig_digits + 1
          if sig_digits <= 15 {
            mantissa = mantissa * 10L + d
          } else {
            overflow = true
          }
        }
      }
    } else if cu == 46 && !seen_dot {
      seen_dot = true
    } else {
      raise InvalidFormula("invalid numeric token in formula")
    }
  }
  if !has_digit {
    raise InvalidFormula("invalid numeric token in formula")
  }
  if !overflow && frac_digits <= 15 {
    return mantissa.to_double() / pow10_table.unsafe_get(frac_digits)
  }
  let buf = StringBuilder()
  for i = start; i < end; i = i + 1 {
    buf.write_char(Int32::unsafe_to_char(src.code_unit_at(i).to_int()))
  }
  let val = @string.parse_double(buf.to_string()) catch {
    _ => raise InvalidFormula("invalid numeric token in formula")
  }
  if val.is_nan() || val.is_inf() {
    raise InvalidFormula("invalid numeric token in formula")
  }
  val
}

///|
priv struct FormulaParser {
  src : String
  len : Int32
  mut pos : Int32
  elems : Array[(Int32, Double)]
}

///|
fn FormulaParser::skip_ws(self : FormulaParser) -> Unit {
  while self.pos < self.len &&
        is_ws_cu(self.src.code_unit_at(self.pos).to_int()) {
    self.pos = self.pos + 1
  }
}

///|
/// Reads a leading coefficient at the start of an adduct term (e.g. `2` in `2H2O`,
/// `0.5` in `0.5SrTiO3`). Does not consume a trailing `.` that is not followed by digits.
fn FormulaParser::read_leading_coeff(
  self : FormulaParser,
) -> Double raise CompositionError {
  let start = self.pos
  while self.pos < self.len &&
        is_digit_cu(self.src.code_unit_at(self.pos).to_int()) {
    self.pos = self.pos + 1
  }
  if self.pos < self.len &&
    self.src.code_unit_at(self.pos).to_int() == 46 &&
    self.pos + 1 < self.len &&
    is_digit_cu(self.src.code_unit_at(self.pos + 1).to_int()) {
    self.pos = self.pos + 1
    while self.pos < self.len &&
          is_digit_cu(self.src.code_unit_at(self.pos).to_int()) {
      self.pos = self.pos + 1
    }
  }
  let val = parse_decimal_slice(self.src, start, self.pos)
  if val <= 0.0 {
    raise InvalidAmount(
      "stoichiometric multiplier must be positive, got \{val}",
    )
  }
  val
}

///|
/// Reads an optional stoichiometric count immediately following an element symbol or
/// closing bracket, carefully disambiguating decimal points (e.g. `La0.7`, `O6.95`,
/// `Li1.5Al0.5Ge1.5(PO4)3`) from ASCII period adduct separators (e.g. `CuSO4.5H2O`,
/// `CaSO4.0.5H2O`, `CuSO4.H2O`, `Ni(NO3)2.6H2O`, `BaTiO3.0.5SrTiO3`, `BaTiO3.SrTiO3`,
/// `BaTiO2.95.0.5SrTiO3`).
fn FormulaParser::read_stoich_number(
  self : FormulaParser,
) -> Double raise CompositionError {
  if self.pos >= self.len ||
    !is_digit_cu(self.src.code_unit_at(self.pos).to_int()) {
    return 1.0
  }
  let start = self.pos
  // Inspect the contiguous run of digits and '.' characters in registers
  // without allocating a dot-position array.
  let mut k = 0
  let mut d0 = -1
  let mut d1 = -1
  let mut d2 = -1
  let mut prev_dot = -2
  let mut scan = start
  while scan < self.len {
    let cu = self.src.code_unit_at(scan).to_int()
    if is_digit_cu(cu) {
      scan = scan + 1
    } else if cu == 46 {
      if prev_dot + 1 == scan {
        raise InvalidFormula("consecutive dots in formula")
      }
      prev_dot = scan
      if k == 0 {
        d0 = scan
      } else if k == 1 {
        d1 = scan
      } else if k == 2 {
        d2 = scan
      }
      k = k + 1
      scan = scan + 1
    } else {
      break
    }
  }
  let end_pos = if k == 0 {
    scan
  } else if k == 1 {
    if d0 + 1 == scan {
      // Trailing dot before element/bracket/whitespace, e.g. "BaTiO3.SrTiO3", "CuSO4.H2O"
      d0
    } else if matches_known_solvate(self.src, self.len, scan) {
      // Check for hydrate/solvate adduct like "CuSO4.5H2O", "Ni(NO3)2.6H2O", "CoCl2.6NH3":
      // split at '.' when both prefix stoichiometry and following multiplier are strictly positive.
      let prefix_val = parse_decimal_slice(self.src, start, d0)
      let suffix_val = parse_decimal_slice(self.src, d0 + 1, scan)
      if prefix_val > 0.0 && suffix_val > 0.0 {
        d0
      } else {
        scan
      }
    } else {
      // Single decimal number, e.g. "0.8", "6.95", "1.5"
      scan
    }
  } else if k == 2 {
    if d1 + 1 == scan {
      // Decimal stoichiometry followed by adduct dot, e.g. "BaTiO2.95.SrTiO3"
      d1
    } else {
      // Disambiguate "0.5.2H2O" (decimal < 1 + integer adduct coeff) vs
      // "CaSO4.0.5H2O" (integer + decimal adduct coeff < 1). When both segments
      // before d0 and between d0..d1 are non-zero (e.g. "TiO1.5.2H2O"), reject
      // as ambiguous so users separate adducts with '·' or '*'.
      let p0 = parse_decimal_slice(self.src, start, d0)
      let p1 = parse_decimal_slice(self.src, d0 + 1, d1)
      if p0 == 0.0 {
        d1
      } else if p1 == 0.0 {
        d0
      } else {
        raise InvalidFormula(
          "ambiguous double-dot numeric sequence in formula; use '·' or '*' to separate adducts",
        )
      }
    }
  } else if k == 3 {
    if d2 + 1 == scan {
      raise InvalidFormula("ambiguous dot sequence in formula")
    }
    // Decimal stoichiometry + adduct dot + decimal coeff, e.g. "BaTiO2.95.0.5SrTiO3"
    d1
  } else {
    raise InvalidFormula("too many dots in numeric sequence")
  }
  self.pos = end_pos
  let val = parse_decimal_slice(self.src, start, end_pos)
  if val <= 0.0 {
    raise InvalidAmount("stoichiometric count must be positive, got \{val}")
  }
  val
}

///|
fn FormulaParser::parse_element_index(
  self : FormulaParser,
) -> Int32 raise CompositionError {
  if self.pos >= self.len {
    raise InvalidFormula("expected element symbol at position \{self.pos}")
  }
  let c0 = self.src.code_unit_at(self.pos).to_int()
  if !is_upper_cu(c0) {
    raise InvalidFormula("expected element symbol at position \{self.pos}")
  }
  let mut has_lower = false
  let mut c1 = 0
  if self.pos + 1 < self.len {
    let next_cu = self.src.code_unit_at(self.pos + 1).to_int()
    if is_lower_cu(next_cu) {
      has_lower = true
      c1 = next_cu
      let idx2 = find_element_index_ascii2(c0, c1)
      if idx2 >= 0 {
        self.pos = self.pos + 2
        return idx2
      }
    }
  }
  let idx1 = find_element_index_ascii1(c0)
  if idx1 >= 0 {
    self.pos = self.pos + 1
    return idx1
  }
  if has_lower {
    let buf = StringBuilder()
    buf.write_char(Int32::unsafe_to_char(c0))
    buf.write_char(Int32::unsafe_to_char(c1))
    raise UnknownElement("unknown element symbol '\{buf.to_string()}'")
  } else {
    let one = Int32::unsafe_to_char(c0).to_string()
    raise UnknownElement("unknown element symbol '\{one}'")
  }
}

///|
fn FormulaParser::scale_from(
  self : FormulaParser,
  start_idx : Int32,
  factor : Double,
) -> Unit {
  if factor == 1.0 {
    return
  }
  let n = self.elems.length()
  for i = start_idx; i < n; i = i + 1 {
    let pair = self.elems.unsafe_get(i)
    self.elems.unsafe_set(i, (pair.0, pair.1 * factor))
  }
}

///|
fn FormulaParser::parse_adduct_term(
  self : FormulaParser,
) -> Unit raise CompositionError {
  self.skip_ws()
  let mut leading = 1.0
  if self.pos < self.len &&
    is_digit_cu(self.src.code_unit_at(self.pos).to_int()) {
    leading = self.read_leading_coeff()
    self.skip_ws()
  }
  let term_start = self.elems.length()
  let mut unit_count = 0
  while true {
    self.skip_ws()
    if self.pos >= self.len {
      break
    }
    let cu = self.src.code_unit_at(self.pos).to_int()
    if is_adduct_sep_cu(cu) || is_close_bracket_cu(cu) {
      break
    }
    let expected_close = matching_close_cu(cu)
    if expected_close != 0 {
      self.pos = self.pos + 1
      let grp_start = self.elems.length()
      self.parse_formula_expr(expected_close)
      self.skip_ws()
      if self.pos < self.len &&
        self.src.code_unit_at(self.pos).to_int() == expected_close {
        self.pos = self.pos + 1
      } else {
        raise InvalidFormula(
          "unclosed bracket '\{cu_to_display(cu)}', expected '\{cu_to_display(expected_close)}'",
        )
      }
      let mult = self.read_stoich_number()
      self.scale_from(grp_start, mult)
      unit_count = unit_count + 1
    } else if is_upper_cu(cu) {
      let elem_idx = self.parse_element_index()
      let mult = self.read_stoich_number()
      self.elems.push((elem_idx, mult))
      unit_count = unit_count + 1
    } else {
      raise InvalidFormula(
        "unexpected character '\{cu_to_display(cu)}' at position \{self.pos}",
      )
    }
  }
  if unit_count == 0 {
    raise InvalidFormula("empty formula group at position \{self.pos}")
  }
  self.scale_from(term_start, leading)
}

///|
fn FormulaParser::parse_formula_expr(
  self : FormulaParser,
  stop_close : Int32,
) -> Unit raise CompositionError {
  self.parse_adduct_term()
  while true {
    self.skip_ws()
    if self.pos >= self.len {
      break
    }
    let cu = self.src.code_unit_at(self.pos).to_int()
    if is_adduct_sep_cu(cu) {
      self.pos = self.pos + 1
      self.parse_adduct_term()
    } else if is_close_bracket_cu(cu) {
      if stop_close != 0 && cu == stop_close {
        break
      } else {
        raise InvalidFormula(
          "unmatched closing bracket '\{cu_to_display(cu)}' at position \{self.pos}",
        )
      }
    } else {
      raise InvalidFormula(
        "unexpected character '\{cu_to_display(cu)}' at position \{self.pos}",
      )
    }
  }
}

///|
/// Builds a canonical `Composition` from a flat list of `(element_index, amount)` pairs
/// using stable insertion sort and in-place duplicate coalescing (zero map allocations).
fn composition_from_elem_pairs(
  elems : Array[(Int32, Double)],
) -> Composition raise CompositionError {
  let n = elems.length()
  if n == 0 {
    raise InvalidAmount(
      "composition must contain at least one positive element amount",
    )
  }
  // Stable insertion sort by ascending element index (ascending atomic number Z).
  for i = 1; i < n; i = i + 1 {
    let key = elems.unsafe_get(i)
    let mut j = i - 1
    while j >= 0 && elems.unsafe_get(j).0 > key.0 {
      elems.unsafe_set(j + 1, elems.unsafe_get(j))
      j = j - 1
    }
    elems.unsafe_set(j + 1, key)
  }
  // Count distinct positive elements after coalescing adjacent equal indices.
  let items : Array[(String, Double)] = []
  let mut i = 0
  while i < n {
    let idx = elems.unsafe_get(i).0
    let mut amt = elems.unsafe_get(i).1
    let mut j = i + 1
    while j < n && elems.unsafe_get(j).0 == idx {
      amt = amt + elems.unsafe_get(j).1
      j = j + 1
    }
    if amt > 0.0 {
      items.push((element_records.unsafe_get(idx).symbol, amt))
    }
    i = j
  }
  if items.is_empty() {
    raise InvalidAmount(
      "composition must contain at least one positive element amount",
    )
  }
  { items, }
}

///|
/// Parses a chemical formula string into a canonical `Composition`.
///
/// Supports:
/// - Nested parentheses and brackets: `Li(Ni0.8Mn0.1Co0.1)O2`, `Ca3(PO4)2`, `[Fe(CN)6]`,
///   `((TiO2)0.8(SiO2)0.2)`
/// - Hydrates and adducts separated by `·`, `•`, `⋅`, `*`, or `.`:
///   `CaSO4·2H2O`, `CuSO4*5H2O`, `BaTiO3.0.5SrTiO3`, `BaTiO3.SrTiO3`
/// - Decimal stoichiometries: `La0.7Sr0.3MnO3`, `YBa2Cu3O6.95`, `Fe0.5Mg0.5O`
/// - Arbitrary whitespace around groups and adduct separators.
pub fn Composition::parse(
  formula : String,
) -> Composition raise CompositionError {
  let parser : FormulaParser = {
    src: formula,
    len: formula.length(),
    pos: 0,
    elems: [],
  }
  parser.skip_ws()
  if parser.pos >= parser.len {
    raise InvalidFormula("empty chemical formula")
  }
  parser.parse_formula_expr(0)
  parser.skip_ws()
  if parser.pos < parser.len {
    let cu = parser.src.code_unit_at(parser.pos).to_int()
    raise InvalidFormula(
      "unexpected trailing character '\{cu_to_display(cu)}' at position \{parser.pos}",
    )
  }
  composition_from_elem_pairs(parser.elems)
}

///|
/// Constructs a `Composition` from explicit `(symbol, amount)` pairs.
/// Duplicate element symbols are summed; negative or non-finite amounts are rejected;
/// total amount must be strictly positive.
pub fn Composition::from_amounts(
  entries : Array[(String, Double)],
) -> Composition raise CompositionError {
  if entries.is_empty() {
    raise InvalidAmount("composition entries cannot be empty")
  }
  let elems : Array[(Int32, Double)] = []
  for entry in entries {
    let (sym, amt) = entry
    if amt.is_nan() || amt.is_inf() || amt < 0.0 {
      raise InvalidAmount(
        "element amount must be finite and non-negative, got \{amt} for '\{sym}'",
      )
    }
    let idx = find_element_index_normalized_raw(sym)
    if idx < 0 {
      raise UnknownElement("unknown element symbol '\{sym}'")
    }
    if amt > 0.0 {
      elems.push((idx, amt))
    }
  }
  composition_from_elem_pairs(elems)
}

///|
/// Constructs a normalized `Composition` from atomic fractions (or atomic percentages).
/// Validates non-negative finite values with positive sum and normalizes so `total_atoms() == 1.0`.
pub fn Composition::from_atomic_fractions(
  entries : Array[(String, Double)],
) -> Composition raise CompositionError {
  let raw = Composition::from_amounts(entries)
  raw.fractional_composition()
}

///|
/// Constructs a normalized `Composition` (`total_atoms() == 1.0`) from weight fractions
/// (or weight percentages) using exact IUPAC atomic weights (`n_i = w_i / M_i`).
pub fn Composition::from_weight_fractions(
  entries : Array[(String, Double)],
) -> Composition raise CompositionError {
  if entries.is_empty() {
    raise InvalidAmount("weight fraction entries cannot be empty")
  }
  let elems : Array[(Int32, Double)] = []
  for entry in entries {
    let (sym, wt) = entry
    if wt.is_nan() || wt.is_inf() || wt < 0.0 {
      raise InvalidAmount(
        "weight fraction must be finite and non-negative, got \{wt} for '\{sym}'",
      )
    }
    let idx = find_element_index_normalized_raw(sym)
    if idx < 0 {
      raise UnknownElement("unknown element symbol '\{sym}'")
    }
    if wt > 0.0 {
      elems.push((idx, wt / element_records.unsafe_get(idx).atomic_weight))
    }
  }
  let comp = composition_from_elem_pairs(elems)
  comp.fractional_composition()
}

///|
/// Returns the element symbols in canonical order (ascending atomic number Z).
pub fn Composition::elements(self : Composition) -> Array[String] {
  Array::makei(self.items.length(), fn(i) { self.items[i].0 })
}

///|
/// Returns `(symbol, amount)` pairs in canonical order (ascending atomic number Z).
pub fn Composition::entries(self : Composition) -> Array[(String, Double)] {
  Array::makei(self.items.length(), fn(i) { self.items[i] })
}

///|
/// Returns the stoichiometric amount of `symbol` in the formula unit (`0.0` if absent).
pub fn Composition::amount(self : Composition, symbol : String) -> Double {
  let items = self.items
  let n = items.length()
  if is_canonical_symbol_shape(symbol) {
    for i = 0; i < n; i = i + 1 {
      let item = items.unsafe_get(i)
      if item.0 == symbol {
        return item.1
      }
    }
    return 0.0
  }
  let idx = find_element_index_normalized_raw(symbol)
  if idx < 0 {
    return 0.0
  }
  let canon = element_records.unsafe_get(idx).symbol
  for i = 0; i < n; i = i + 1 {
    let item = items.unsafe_get(i)
    if item.0 == canon {
      return item.1
    }
  }
  0.0
}

///|
/// Total number of atoms in the formula unit as written.
pub fn Composition::total_atoms(self : Composition) -> Double {
  let mut sum = 0.0
  for item in self.items {
    sum = sum + item.1
  }
  sum
}

///|
/// Molar mass of the formula unit as written (g/mol), using IUPAC atomic weights.
pub fn Composition::molar_mass(self : Composition) -> Double {
  let mut sum = 0.0
  for item in self.items {
    let idx = find_element_index_exact_raw(item.0)
    if idx >= 0 {
      sum = sum + item.1 * element_records.unsafe_get(idx).atomic_weight
    }
  }
  sum
}

///|
/// Mean atomic weight per atom (g/mol per atom) = `molar_mass() / total_atoms()`.
pub fn Composition::mean_atomic_weight(self : Composition) -> Double {
  self.molar_mass() / self.total_atoms()
}

///|
/// Atomic (molar) fraction of `symbol` in `[0, 1]` (`0.0` if absent).
pub fn Composition::atomic_fraction(
  self : Composition,
  symbol : String,
) -> Double {
  let target = if is_canonical_symbol_shape(symbol) {
    symbol
  } else {
    let idx = find_element_index_normalized_raw(symbol)
    if idx < 0 {
      return 0.0
    }
    element_records.unsafe_get(idx).symbol
  }
  let items = self.items
  let n = items.length()
  let mut amt = 0.0
  let mut total = 0.0
  for i = 0; i < n; i = i + 1 {
    let item = items.unsafe_get(i)
    total = total + item.1
    if item.0 == target {
      amt = item.1
    }
  }
  if amt == 0.0 {
    0.0
  } else {
    amt / total
  }
}

///|
/// Atomic fractions `(symbol, fraction)` for all elements in canonical order.
pub fn Composition::atomic_fractions(
  self : Composition,
) -> Array[(String, Double)] {
  let total = self.total_atoms()
  Array::makei(self.items.length(), fn(i) {
    (self.items[i].0, self.items[i].1 / total)
  })
}

///|
/// Weight (mass) fraction of `symbol` in `[0, 1]` (`0.0` if absent).
pub fn Composition::weight_fraction(
  self : Composition,
  symbol : String,
) -> Double {
  let idx = find_element_index_normalized_raw(symbol)
  if idx < 0 {
    return 0.0
  }
  let rec = element_records.unsafe_get(idx)
  let amt = self.amount(rec.symbol)
  if amt == 0.0 {
    0.0
  } else {
    amt * rec.atomic_weight / self.molar_mass()
  }
}

///|
/// Weight (mass) fractions `(symbol, fraction)` for all elements in canonical order.
pub fn Composition::weight_fractions(
  self : Composition,
) -> Array[(String, Double)] {
  let mm = self.molar_mass()
  Array::makei(self.items.length(), fn(i) {
    let (sym, amt) = self.items[i]
    let idx = find_element_index_exact_raw(sym)
    let aw = if idx >= 0 {
      element_records.unsafe_get(idx).atomic_weight
    } else {
      0.0
    }
    (sym, amt * aw / mm)
  })
}

///|
/// Returns the composition normalized so `total_atoms() == 1.0`.
pub fn Composition::fractional_composition(self : Composition) -> Composition {
  let total = self.total_atoms()
  let items = Array::makei(self.items.length(), fn(i) {
    (self.items[i].0, self.items[i].1 / total)
  })
  { items, }
}

///|
fn gcd_i64(a : Int64, b : Int64) -> Int64 {
  let mut x = if a < 0L { -a } else { a }
  let mut y = if b < 0L { -b } else { b }
  while y != 0L {
    let t = x % y
    x = y
    y = t
  }
  if x == 0L {
    1L
  } else {
    x
  }
}

///|
fn is_near_int(x : Double, tol : Double) -> Bool {
  (x - x.round()).abs() <= tol * (1.0 + x.abs())
}

///|
/// Returns `(reduced_composition, factor)` such that `reduced_composition.scale(factor)`
/// reproduces `self` (e.g., `Fe4O6 -> (Fe2O3, 2.0)`, `Fe0.4O0.6 -> (Fe2O3, 0.2)`).
///
/// For non-integer solid solutions whose integer expansion would exceed small stoichiometry
/// (e.g. `La0.7Sr0.3MnO3`, `YBa2Cu3O6.95`), preserves the written formula unit with `factor = 1.0`.
pub fn Composition::reduced_composition(
  self : Composition,
) -> (Composition, Double) {
  // Case 1: All amounts are near positive integers -> exact integer GCD reduction.
  let mut all_int = true
  for item in self.items {
    if !is_near_int(item.1, 1.0e-6) || item.1.round() < 1.0 {
      all_int = false
      break
    }
  }
  if all_int {
    let mut g = self.items[0].1.round().to_int64()
    for i = 1; i < self.items.length(); i = i + 1 {
      g = gcd_i64(g, self.items[i].1.round().to_int64())
    }
    let factor = g.to_double()
    let items = Array::makei(self.items.length(), fn(i) {
      let reduced_int = (self.items[i].1.round().to_int64() / g).to_double()
      (self.items[i].0, reduced_int)
    })
    return ({ items, }, factor)
  }
  // Case 2: Fractional / small-rational composition (e.g. Fe0.4O0.6 -> Fe2O3, factor 0.2).
  for d = 2; d <= 12; d = d + 1 {
    let df = d.to_double()
    let mut ok = true
    let ints : Array[Int64] = []
    for item in self.items {
      let scaled = item.1 * df
      if !is_near_int(scaled, 1.0e-5) || scaled.round() < 1.0 {
        ok = false
        break
      }
      ints.push(scaled.round().to_int64())
    }
    if ok {
      let mut g = ints[0]
      for i = 1; i < ints.length(); i = i + 1 {
        g = gcd_i64(g, ints[i])
      }
      let mut max_red = 0L
      for v in ints {
        let r = v / g
        if r > max_red {
          max_red = r
        }
      }
      if max_red <= 12L {
        let factor = g.to_double() / df
        let items = Array::makei(self.items.length(), fn(i) {
          (self.items[i].0, (ints[i] / g).to_double())
        })
        return ({ items, }, factor)
      }
    }
  }
  // Case 3: General decimal stoichiometry (e.g. La0.7Sr0.3MnO3, YBa2Cu3O6.95).
  (self, 1.0)
}

///|
/// Returns `true` if `symbol` is present with a positive amount.
pub fn Composition::contains(self : Composition, symbol : String) -> Bool {
  self.amount(symbol) > 0.0
}

///|
/// Number of distinct chemical elements in the composition.
pub fn Composition::num_elements(self : Composition) -> Int32 {
  self.items.length()
}

///|
/// Compares two compositions by their fractional (normalized) elemental amounts
/// within absolute tolerance `tol` (default `1e-6`).
pub fn Composition::almost_equals(
  self : Composition,
  other : Composition,
  tol~ : Double = 1.0e-6,
) -> Bool {
  if self.items.length() != other.items.length() {
    return false
  }
  let t1 = self.total_atoms()
  let t2 = other.total_atoms()
  for i = 0; i < self.items.length(); i = i + 1 {
    if self.items[i].0 != other.items[i].0 {
      return false
    }
    let f1 = self.items[i].1 / t1
    let f2 = other.items[i].1 / t2
    if (f1 - f2).abs() > tol {
      return false
    }
  }
  true
}

///|
fn format_stoich_value(v : Double) -> String {
  if is_near_int(v, 1.0e-7) {
    return v.round().to_int64().to_string()
  }
  let scaled = (v * 1000000.0).round().to_int64()
  let int_part = scaled / 1000000L
  let frac_part = scaled % 1000000L
  if frac_part == 0L {
    return int_part.to_string()
  }
  let frac_raw = frac_part.to_string()
  let padded = StringBuilder()
  let pad_len = 6 - frac_raw.length()
  for _i = 0; _i < pad_len; _i = _i + 1 {
    padded.write_char('0')
  }
  padded.write_string(frac_raw)
  let frac_chars = padded.to_string().to_array()
  let mut end = frac_chars.length()
  while end > 0 && frac_chars[end - 1] == '0' {
    end = end - 1
  }
  let buf = StringBuilder()
  buf.write_string(int_part.to_string())
  if end > 0 {
    buf.write_char('.')
    for i = 0; i < end; i = i + 1 {
      buf.write_char(frac_chars[i])
    }
  }
  buf.to_string()
}

///|
fn format_formula_pairs(
  pairs : Array[(String, Double)],
  markup : Bool,
) -> String {
  let buf = StringBuilder()
  for pair in pairs {
    let (sym, amt) = pair
    buf.write_string(sym)
    if (amt - 1.0).abs() > 1.0e-7 {
      let num_str = format_stoich_value(amt)
      if markup {
        buf.write_string("_{\{num_str}}")
      } else {
        buf.write_string(num_str)
      }
    }
  }
  buf.to_string()
}

///|
fn sort_by_electronegativity(
  items : Array[(String, Double)],
) -> Array[(String, Double)] {
  let keyed : Array[(Double, Int32, String, Double)] = Array::makei(
    items.length(),
    fn(i) {
      let (sym, amt) = items[i]
      let idx = find_element_index_exact_raw(sym)
      let (en, z) = if idx >= 0 {
        let r = element_records.unsafe_get(idx)
        (r.electronegativity.unwrap_or(0.0), idx + 1)
      } else {
        (0.0, 0)
      }
      (en, z, sym, amt)
    },
  )
  keyed.sort_by(fn(a, b) {
    let c = a.0.compare(b.0)
    if c != 0 {
      c
    } else {
      a.1.compare(b.1)
    }
  })
  Array::makei(keyed.length(), fn(i) { (keyed[i].2, keyed[i].3) })
}

///|
fn lex_compare(a : String, b : String) -> Int32 {
  let ca = a.to_array()
  let cb = b.to_array()
  let n = if ca.length() < cb.length() { ca.length() } else { cb.length() }
  for i = 0; i < n; i = i + 1 {
    let cmp = ca[i].to_int().compare(cb[i].to_int())
    if cmp != 0 {
      return cmp
    }
  }
  ca.length().compare(cb.length())
}

///|
/// Formats the composition in the standard Hill system:
/// `C` first, `H` second (when `C` is present), and all remaining elements alphabetically;
/// if `C` is absent, all elements are ordered alphabetically.
pub fn Composition::hill_formula(self : Composition) -> String {
  let has_c = self.contains("C")
  let ordered : Array[(String, Double)] = []
  let rest : Array[(String, Double)] = []
  for item in self.items {
    if has_c && item.0 == "C" {
      ordered.push(item)
    } else if !has_c || item.0 != "H" {
      rest.push(item)
    }
  }
  if has_c && self.contains("H") {
    ordered.push(("H", self.amount("H")))
  }
  rest.sort_by(fn(a, b) { lex_compare(a.0, b.0) })
  for item in rest {
    ordered.push(item)
  }
  format_formula_pairs(ordered, false)
}

///|
/// Formats the reduced composition ordered by increasing Pauling electronegativity
/// (pymatgen convention, e.g. `Fe4O6 -> "Fe2O3"`, `BaTiO3 -> "BaTiO3"`).
pub fn Composition::reduced_formula(self : Composition) -> String {
  let (red, _) = self.reduced_composition()
  let ordered = sort_by_electronegativity(red.items)
  format_formula_pairs(ordered, false)
}

///|
/// Formats the reduced composition in anonymous prototype form with ascending stoichiometry
/// (e.g. `MgAl2O4 -> "AB2C4"`, `LiFePO4 -> "ABCD4"`, `BaTiO3 -> "ABC3"`).
pub fn Composition::anonymous_formula(self : Composition) -> String {
  let (red, _) = self.reduced_composition()
  let amts : Array[Double] = Array::makei(red.items.length(), fn(i) {
    red.items[i].1
  })
  amts.sort_by(fn(a, b) { a.compare(b) })
  let pairs : Array[(String, Double)] = Array::makei(amts.length(), fn(i) {
    let letter = Int32::unsafe_to_char('A'.to_int() + i % 26).to_string()
    let cycle = i / 26
    let label = if cycle == 0 { letter } else { "\{letter}\{cycle}" }
    (label, amts[i])
  })
  format_formula_pairs(pairs, false)
}

///|
/// Formats the composition with `_{...}` subscript markup compatible with `moonMatlib/plot`
/// scientific text rendering (ordered by increasing Pauling electronegativity, e.g. `"TiO_{2}"`).
pub fn Composition::markup_formula(self : Composition) -> String {
  let ordered = sort_by_electronegativity(self.items)
  format_formula_pairs(ordered, true)
}

///|
/// Adds the stoichiometric amounts of two compositions element-by-element.
pub fn Composition::add(self : Composition, other : Composition) -> Composition {
  // Both `self.items` and `other.items` are already sorted by ascending atomic number Z.
  let a = self.items
  let b = other.items
  let na = a.length()
  let nb = b.length()
  let items : Array[(String, Double)] = []
  let mut i = 0
  let mut j = 0
  while i < na && j < nb {
    let ai = a.unsafe_get(i)
    let bj = b.unsafe_get(j)
    let za = find_element_index_exact_raw(ai.0)
    let zb = find_element_index_exact_raw(bj.0)
    if za == zb {
      items.push((ai.0, ai.1 + bj.1))
      i = i + 1
      j = j + 1
    } else if za < zb {
      items.push(ai)
      i = i + 1
    } else {
      items.push(bj)
      j = j + 1
    }
  }
  while i < na {
    items.push(a.unsafe_get(i))
    i = i + 1
  }
  while j < nb {
    items.push(b.unsafe_get(j))
    j = j + 1
  }
  { items, }
}

///|
/// Scales all elemental amounts by a strictly positive finite `factor`.
pub fn Composition::scale(
  self : Composition,
  factor : Double,
) -> Composition raise CompositionError {
  if factor.is_nan() || factor.is_inf() || factor <= 0.0 {
    raise InvalidAmount(
      "scale factor must be finite and positive, got \{factor}",
    )
  }
  let items = Array::makei(self.items.length(), fn(i) {
    (self.items[i].0, self.items[i].1 * factor)
  })
  { items, }
}

///|
/// Linearly blends the **atomic-fraction** (1-atom-normalized) compositions of `self`
/// and `other`:
/// `(1 - x) * self.fractional_composition() + x * other.fractional_composition()` for `x in [0, 1]`.
///
/// Note: Because both inputs are first normalized to `total_atoms() == 1.0`, `x` is the
/// atomic-fraction weight rather than a formula-unit mole fraction when `self` and `other`
/// have different numbers of atoms per formula unit. For formula-unit molar blending
/// `(1 - x) * self + x * other`, use `self.scale(1.0 - x).add(other.scale(x))` (as used in
/// `discovery::optimize_composition_simplex`).
pub fn Composition::blend(
  self : Composition,
  other : Composition,
  x : Double,
) -> Composition raise CompositionError {
  if x.is_nan() || x.is_inf() || x < 0.0 || x > 1.0 {
    raise InvalidParameter("blend fraction x must be in [0, 1], got \{x}")
  }
  if x == 0.0 {
    return self.fractional_composition()
  }
  if x == 1.0 {
    return other.fractional_composition()
  }
  let a = self.fractional_composition().scale(1.0 - x)
  let b = other.fractional_composition().scale(x)
  a.add(b)
}

///|
/// Substitutes a fraction (`fraction in [0, 1]`) of `from_symbol` with `to_symbol`
/// (e.g., `LaMnO3.substitute("La", "Sr", 0.3)` produces `La0.7Sr0.3MnO3`).
pub fn Composition::substitute(
  self : Composition,
  from_symbol : String,
  to_symbol : String,
  fraction : Double,
) -> Composition raise CompositionError {
  if fraction.is_nan() || fraction.is_inf() || fraction < 0.0 || fraction > 1.0 {
    raise InvalidParameter(
      "substitution fraction must be in [0, 1], got \{fraction}",
    )
  }
  let from_idx = find_element_index_normalized_raw(from_symbol)
  if from_idx < 0 {
    raise UnknownElement("unknown element symbol '\{from_symbol}'")
  }
  let to_idx = find_element_index_normalized_raw(to_symbol)
  if to_idx < 0 {
    raise UnknownElement("unknown element symbol '\{to_symbol}'")
  }
  let from_sym = element_records.unsafe_get(from_idx).symbol
  let orig = self.amount(from_sym)
  if orig <= 0.0 {
    raise InvalidParameter(
      "element '\{from_sym}' is not present in composition",
    )
  }
  if fraction == 0.0 || from_idx == to_idx {
    return self
  }
  let replaced = orig * fraction
  let remaining = orig - replaced
  let elems : Array[(Int32, Double)] = []
  for item in self.items {
    let idx = find_element_index_exact_raw(item.0)
    if idx == from_idx {
      if remaining > 1.0e-15 {
        elems.push((idx, remaining))
      }
    } else if idx >= 0 {
      elems.push((idx, item.1))
    }
  }
  if replaced > 0.0 {
    elems.push((to_idx, replaced))
  }
  composition_from_elem_pairs(elems)
}
