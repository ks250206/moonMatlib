///|
/// Experimental thermal analysis CSV/TSV/XY data parsers:
/// - Thermogravimetric Analysis (`parse_tga_xy`)
/// - Differential Scanning Calorimetry (`parse_dsc_xy`)

///|
fn parse_two_column_xy(
  text : String,
) -> (Array[Double], Array[Double]) raise ThermalError {
  let (xs, ys) = @io.parse_xy_columns(text) catch {
    _ =>
      raise InvalidCurve(
        "XY/CSV thermal input contains fewer than 2 numeric rows",
      )
  }
  if xs.length() < 2 {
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
  let (ts, ys) = parse_two_column_xy(text)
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
  let (ts, qs) = parse_two_column_xy(text)
  DscCurve::new(ts, qs, heating_rate_k_min~, endo_up~)
}
