///|
/// Experimental optical spectroscopy XY/CSV/TSV parser (`parse_uvvis_xy`).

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
/// Parses 2-column delimited UV-Vis / optical spectroscopy text
/// `(wavelength_nm_or_eV, value)` from CSV, TSV, semicolon-separated, or
/// whitespace-delimited formats, skipping comment (`#`, `!`, `;`, `//`) and
/// text header lines, and sorting the returned `(x, y)` arrays in ascending
/// order of the first column.
pub fn parse_uvvis_xy(
  text : String,
) -> (Array[Double], Array[Double]) raise OpticsError {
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
    raise InvalidSpectrum(
      "UV-Vis XY input contains fewer than 2 valid numeric rows",
    )
  }
  let mut is_asc = true
  for i = 1; i < n; i = i + 1 {
    if xs[i] < xs[i - 1] {
      is_asc = false
      break
    }
  }
  if is_asc {
    (xs, ys)
  } else {
    let order = Array::makei(n, fn(i) { i })
    order.sort_by(fn(a, b) {
      if xs[a] < xs[b] {
        -1
      } else if xs[a] > xs[b] {
        1
      } else {
        0
      }
    })
    let xs_s = Array::makei(n, fn(i) { xs[order[i]] })
    let ys_s = Array::makei(n, fn(i) { ys[order[i]] })
    (xs_s, ys_s)
  }
}
