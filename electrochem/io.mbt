///|
/// Experimental electrochemistry CSV/TSV/XY data parsers:
/// - Galvanostatic charge/discharge half-cycles (`parse_half_cycle_xy`)
/// - Cyclic voltammetry scans (`parse_cv_xy`)

///|
/// Parses 2-column delimited (`voltage_v, capacity_mah_g`) CSV/TSV/whitespace
/// galvanostatic half-cycle text, skipping comment (`#`, `!`, `;`, `//`) and
/// non-numeric header lines.
pub fn parse_half_cycle_xy(text : String) -> HalfCycle raise ElectrochemError {
  let (vs, qs) = @io.parse_xy_columns(text) catch { _ => ([], []) }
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
  let (ps, is_) = @io.parse_xy_columns(text) catch { _ => ([], []) }
  CvScan::new(ps, is_, scan_rate_v_s)
}
