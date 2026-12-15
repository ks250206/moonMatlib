///|
/// Experimental optical spectroscopy XY/CSV/TSV parser (`parse_uvvis_xy`).

///|
/// Parses 2-column delimited UV-Vis / optical spectroscopy text
/// `(wavelength_nm_or_eV, value)` from CSV, TSV, semicolon-separated, or
/// whitespace-delimited formats, skipping comment (`#`, `!`, `;`, `//`) and
/// text header lines, and sorting the returned `(x, y)` arrays in ascending
/// order of the first column.
pub fn parse_uvvis_xy(
  text : String,
) -> (Array[Double], Array[Double]) raise OpticsError {
  let (xs, ys) = @io.parse_xy_columns(text) catch {
    _ =>
      raise InvalidSpectrum(
        "UV-Vis XY input contains fewer than 2 valid numeric rows",
      )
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
