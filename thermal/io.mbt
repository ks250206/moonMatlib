///|
/// Experimental thermal analysis CSV/TSV/XY data parsers:
/// - Thermogravimetric Analysis (`parse_tga_xy`)
/// - Differential Scanning Calorimetry (`parse_dsc_xy`)

///|
fn split_lines(text : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in text {
    if ch == '\n' {
      out.push(cur.to_string())
      cur.reset()
    } else if ch != '\r' {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
fn split_delimited_fields(line : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in line {
    if ch == ' ' || ch == '\t' || ch == ',' || ch == ';' {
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
fn try_parse_double(s : String) -> Double? {
  let v = @string.parse_double(s) catch { _ => return None }
  if v.is_nan() || v.is_inf() {
    None
  } else {
    Some(v)
  }
}

///|
fn is_comment_line(line : String) -> Bool {
  for ch in line {
    if ch == ' ' || ch == '\t' {
      continue
    }
    return ch == '#' || ch == '!' || ch == ';'
  }
  true
}

///|
fn parse_sorted_two_column_xy(
  text : String,
) -> (Array[Double], Array[Double]) raise ThermalError {
  let lines = split_lines(text)
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  for line in lines {
    if is_comment_line(line) {
      continue
    }
    let fields = split_delimited_fields(line)
    if fields.length() < 2 {
      continue
    }
    let f0 = fields[0]
    if f0.has_prefix("#") ||
      f0.has_prefix("!") ||
      f0.has_prefix(";") ||
      f0.has_prefix("//") {
      continue
    }
    match (try_parse_double(fields[0]), try_parse_double(fields[1])) {
      (Some(x), Some(y)) => {
        xs.push(x)
        ys.push(y)
      }
      _ => continue
    }
  }
  let n = xs.length()
  if n < 2 {
    raise InvalidCurve(
      "XY/CSV thermal input contains fewer than 2 numeric rows",
    )
  }
  (xs, ys)
}

///|
/// Parses 2-column delimited (`temp_c, mass_pct` or `temp_c, mass_mg` when
/// `is_mass_mg=true`) CSV/TSV/whitespace TGA heating-scan text recorded at
/// `heating_rate_k_min` (K/min), skipping comment and header lines, preserving
/// file scan order (so cooling or heat-cool-heat scans are rejected with
/// `InvalidCurve`), and averaging any consecutive duplicate-temperature rows.
pub fn parse_tga_xy(
  text : String,
  heating_rate_k_min : Double,
  is_mass_mg~ : Bool = false,
) -> TgaCurve raise ThermalError {
  let (ts, ys) = parse_sorted_two_column_xy(text)
  if is_mass_mg {
    TgaCurve::from_mass_mg(ts, ys, heating_rate_k_min~)
  } else {
    TgaCurve::new(ts, ys, heating_rate_k_min~)
  }
}

///|
/// Parses 2-column delimited (`temp_c, heat_flow_mw_mg`) CSV/TSV/whitespace DSC
/// heating-scan text recorded at `heating_rate_k_min` (K/min), skipping comment
/// and header lines, preserving file scan order (so cooling or heat-cool-heat
/// scans are rejected with `InvalidCurve`), and averaging any consecutive
/// duplicate-temperature rows.
pub fn parse_dsc_xy(
  text : String,
  heating_rate_k_min : Double,
  endo_up~ : Bool = true,
) -> DscCurve raise ThermalError {
  let (ts, qs) = parse_sorted_two_column_xy(text)
  DscCurve::new(ts, qs, heating_rate_k_min~, endo_up~)
}
