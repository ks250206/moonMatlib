///|
/// Experimental electrochemistry CSV/TSV/XY data parsers:
/// - Galvanostatic charge/discharge half-cycles (`parse_half_cycle_xy`)
/// - Cyclic voltammetry scans (`parse_cv_xy`)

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
fn parse_two_column_xy(text : String) -> (Array[Double], Array[Double]) {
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
  (xs, ys)
}

///|
/// Parses 2-column delimited (`voltage_v, capacity_mah_g`) CSV/TSV/whitespace
/// galvanostatic half-cycle text, skipping comment (`#`, `!`, `;`, `//`) and
/// non-numeric header lines.
pub fn parse_half_cycle_xy(text : String) -> HalfCycle raise ElectrochemError {
  let (vs, qs) = parse_two_column_xy(text)
  HalfCycle::new(vs, qs)
}

///|
/// Parses 2-column delimited (`potential_v, current_a`) CSV/TSV/whitespace
/// cyclic voltammetry text recorded at `scan_rate_v_s` (V/s), skipping comment
/// (`#`, `!`, `;`, `//`) and non-numeric header lines.
pub fn parse_cv_xy(
  text : String,
  scan_rate_v_s : Double,
) -> CvScan raise ElectrochemError {
  let (ps, is_) = parse_two_column_xy(text)
  CvScan::new(ps, is_, scan_rate_v_s)
}
