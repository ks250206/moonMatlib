///|
/// Experimental XPS file parsers:
/// - Delimited XY / CSV / TSV spectra (ascending or descending binding energy)
/// - VAMAS ISO 14976 (`.vms`) regular-format multi-block spectra

///|
/// A parsed VAMAS ISO 14976 block carrying metadata and normalized `XpsSpectrum`.
#derive(Debug)
pub struct VamasBlock {
  block_id : String
  sample_id : String
  species : String
  transition : String
  work_function : Double
  spectrum : XpsSpectrum
}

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
fn trim_ascii(s : String) -> String {
  let chars = s.to_array()
  let mut lo = 0
  let mut hi = chars.length()
  while lo < hi && (chars[lo] == ' ' || chars[lo] == '\t' || chars[lo] == '\r') {
    lo += 1
  }
  while hi > lo &&
        (chars[hi - 1] == ' ' || chars[hi - 1] == '\t' || chars[hi - 1] == '\r') {
    hi -= 1
  }
  let buf = StringBuilder()
  for i = lo; i < hi; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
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
fn parse_int_line(lines : Array[String], idx : Int32) -> Int32 raise XpsError {
  if idx >= lines.length() {
    raise InvalidSpectrum("unexpected end of VAMAS file at line \{idx}")
  }
  let s = trim_ascii(lines[idx])
  let v = @string.parse_int(s) catch {
    _ =>
      raise InvalidSpectrum(
        "expected integer at VAMAS line \{idx + 1}, got '\{s}'",
      )
  }
  v
}

///|
fn parse_double_line(
  lines : Array[String],
  idx : Int32,
) -> Double raise XpsError {
  if idx >= lines.length() {
    raise InvalidSpectrum("unexpected end of VAMAS file at line \{idx}")
  }
  let s = trim_ascii(lines[idx])
  match try_parse_double(s) {
    Some(v) => v
    None =>
      raise InvalidSpectrum(
        "expected float at VAMAS line \{idx + 1}, got '\{s}'",
      )
  }
}

///|
fn to_lower_ascii(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    if ch >= 'A' && ch <= 'Z' {
      buf.write_char(Int32::unsafe_to_char(ch.to_int() + 32))
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
fn contains_substr(s : String, sub : String) -> Bool {
  let h = s.to_array()
  let n = sub.to_array()
  if n.length() == 0 || n.length() > h.length() {
    return false
  }
  for i = 0; i <= h.length() - n.length(); i = i + 1 {
    let mut ok = true
    for j = 0; j < n.length(); j = j + 1 {
      if h[i + j] != n[j] {
        ok = false
        break
      }
    }
    if ok {
      return true
    }
  }
  false
}

///|
/// Parses delimited XY / CSV / TSV XPS spectrum text (`binding_energy, intensity`),
/// automatically handling comment/header lines and ascending or descending BE axes.
pub fn parse_xps_xy(
  text : String,
  source~ : XpsSource = AlKa,
) -> XpsSpectrum raise XpsError {
  let lines = split_lines(text)
  let be : Array[Double] = []
  let iy : Array[Double] = []
  for line in lines {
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
        be.push(x)
        iy.push(y)
      }
      _ => continue
    }
  }
  XpsSpectrum::new(be, iy, source~)
}

///|
/// Parses a VAMAS ISO 14976 (`.vms`) regular-format XPS file containing one or more blocks.
/// Reads the analyser work function `phi` (ISO 14976 block parameter 25) and converts Kinetic
/// Energy axes to Binding Energy via the CasaXPS / ISO 14976 convention `BE = h*nu - KE - phi`
/// (preserving Binding Energy axes as-is). Also handles ISO 14976 experiment-header inclusion/
/// exclusion lists (40 block-parameter flags) and MAP/MAPDP header layouts.
pub fn parse_vamas(text : String) -> Array[VamasBlock] raise XpsError {
  let lines = split_lines(text)
  if lines.length() < 30 {
    raise InvalidSpectrum("VAMAS input is too short to contain a valid header")
  }
  let mut idx = 0
  let format_id = trim_ascii(lines[idx])
  if !contains_substr(to_lower_ascii(format_id), "vamas") {
    raise InvalidSpectrum("missing VAMAS format identifier on line 1")
  }
  // Experiment header (ISO 14976):
  // 0: format_id
  // 1: institution_id
  // 2: instrument_model_id
  // 3: operator_id
  // 4: experiment_id
  // 5: num_comment_lines
  idx = 5
  let n_comments = parse_int_line(lines, idx)
  idx += 1 + n_comments
  // experiment_mode (e.g. NORM / MAP / MAPDP / SDP / MAPSV / MAPSVDP / SDPSV / SEM)
  let exp_mode = to_lower_ascii(trim_ascii(lines[idx]))
  idx += 1
  // scan_mode (e.g. REGULAR)
  let scan_mode = to_lower_ascii(trim_ascii(lines[idx]))
  idx += 1
  // For MAP/MAPDP/NORM/SDP: number of spectral regions (1 line)
  if exp_mode == "map" ||
    exp_mode == "mapdp" ||
    exp_mode == "norm" ||
    exp_mode == "sdp" {
    idx += 1 // num_spectral_regions
  }
  // ISO 14976 MAP / MAPDP: 3 integer lines (analysis_positions, discrete_x, discrete_y)
  if exp_mode == "map" || exp_mode == "mapdp" {
    idx += 3
  }
  // num_exp_vars
  let n_exp_vars = parse_int_line(lines, idx)
  idx += 1 + 2 * n_exp_vars // label + unit per exp var
  // Parameter inclusion/exclusion list (ISO 14976, 40 1-indexed block parameters):
  // n_incl == 0: all 40 parameters included in every block
  // n_incl > 0:  inclusion list for blocks 2..N (block 1 always includes all 40)
  // n_incl < 0:  exclusion list of |n_incl| items for blocks 2..N
  let n_incl = parse_int_line(lines, idx)
  idx += 1
  let param_included = Array::make(41, true)
  if n_incl > 0 {
    for k = 1; k <= 40; k = k + 1 {
      param_included[k] = false
    }
    for _j = 0; _j < n_incl; _j = _j + 1 {
      let pnum = parse_int_line(lines, idx)
      idx += 1
      if pnum >= 1 && pnum <= 40 {
        param_included[pnum] = true
      }
    }
  } else if n_incl < 0 {
    let n_excl = -n_incl
    for _j = 0; _j < n_excl; _j = _j + 1 {
      let pnum = parse_int_line(lines, idx)
      idx += 1
      if pnum >= 1 && pnum <= 40 {
        param_included[pnum] = false
      }
    }
  }
  // num_manual_blocks
  let n_manual = parse_int_line(lines, idx)
  idx += 1 + n_manual
  // num_future_upgrade_exp_entries
  let n_fut_exp = parse_int_line(lines, idx)
  // num_future_upgrade_block_entries
  let n_fut_blk = parse_int_line(lines, idx + 1)
  idx += 2 + n_fut_exp
  // num_blocks
  let n_blocks = parse_int_line(lines, idx)
  idx += 1
  if n_blocks <= 0 {
    raise InvalidSpectrum("VAMAS file declares \{n_blocks} blocks")
  }
  let blocks : Array[VamasBlock] = []
  // Persistent block state inherited when optional parameters are omitted in blocks 2..N
  let mut technique = "xps"
  let mut source_energy = 1486.68
  let mut work_function = 0.0
  let mut species = ""
  let mut transition = ""
  let mut abscissa_label = "binding energy"
  let mut abs_start = 0.0
  let mut abs_step = 1.0
  let mut n_vars = 1
  // Parse each block sequentially (ISO 14976 block layout with 40 optional parameters;
  // numbered as in ISO 14976 / xylib, so inclusion and exclusion lists pick the right lines)
  for b = 0; b < n_blocks; b = b + 1 {
    if idx >= lines.length() {
      break
    }
    let has_p = fn(k : Int32) -> Bool { b == 0 || param_included[k] }
    let block_id = trim_ascii(lines[idx])
    idx += 1
    let sample_id = trim_ascii(lines[idx])
    idx += 1
    // Params 1..7: year, month, day, hours, minutes, seconds, gmt_offset
    for k = 1; k <= 7; k = k + 1 {
      if has_p(k) {
        idx += 1
      }
    }
    // Param 8: block comment lines
    if has_p(8) {
      let n_b_comm = parse_int_line(lines, idx)
      idx += 1 + n_b_comm
    }
    // Param 9: technique (e.g. XPS)
    if has_p(9) {
      technique = to_lower_ascii(trim_ascii(lines[idx]))
      idx += 1
    }
    // Param 10: x_coord, y_coord (MAP / MAPDP)
    if has_p(10) && (exp_mode == "map" || exp_mode == "mapdp") {
      idx += 2
    }
    // Param 11: values of experimental variables
    if has_p(11) {
      idx += n_exp_vars
    }
    // Param 12: analysis source label
    if has_p(12) {
      idx += 1
    }
    // Param 13: sputtering ion info for depth-profile modes (MAPDP/MAPSVDP/SDP/SDPSV)
    // or SIMS/ISS/SNMS/FABMS techniques (ISO 14976; same rule as xylib).
    if has_p(13) &&
      (
        exp_mode == "mapdp" ||
        exp_mode == "mapsvdp" ||
        exp_mode == "sdp" ||
        exp_mode == "sdpsv" ||
        contains_substr(technique, "sims") ||
        contains_substr(technique, "iss") ||
        contains_substr(technique, "snms") ||
        contains_substr(technique, "fabms")
      ) {
      idx += 3
    }
    // Param 14: analysis source characteristic energy (eV)
    if has_p(14) {
      source_energy = parse_double_line(lines, idx)
      idx += 1
    }
    // Param 15: analysis source strength
    if has_p(15) {
      idx += 1
    }
    // Param 16: analysis source beam width x, y (2 lines)
    if has_p(16) {
      idx += 2
    }
    // Param 17: field of view x, y (MAP / MAPDP / MAPSV / MAPSVDP / SEM)
    if has_p(17) &&
      (
        exp_mode == "map" ||
        exp_mode == "mapdp" ||
        exp_mode == "mapsv" ||
        exp_mode == "mapsvdp" ||
        exp_mode == "sem"
      ) {
      idx += 2
    }
    // Param 18: first linescan start x, y, finish x, y and last linescan finish x, y
    // (6 lines; MAPSV / MAPSVDP / SEM)
    if has_p(18) &&
      (exp_mode == "mapsv" || exp_mode == "mapsvdp" || exp_mode == "sem") {
      idx += 6
    }
    // Param 19: analysis source polar angle
    if has_p(19) {
      idx += 1
    }
    // Param 20: analysis source azimuth
    if has_p(20) {
      idx += 1
    }
    // Param 21: analyzer mode (FAT / FRR)
    if has_p(21) {
      idx += 1
    }
    // Param 22: analyzer pass energy or retard ratio
    if has_p(22) {
      idx += 1
    }
    // Param 23: differential width (AES diff only)
    if has_p(23) && technique == "aes diff" {
      idx += 1
    }
    // Param 24: magnification of analyzer transfer lens
    if has_p(24) {
      idx += 1
    }
    // Param 25: analyzer work function or acceptance energy (eV)
    if has_p(25) {
      work_function = parse_double_line(lines, idx)
      idx += 1
    }
    // Param 26: target bias
    if has_p(26) {
      idx += 1
    }
    // Param 27: analysis width x, y (2 lines)
    if has_p(27) {
      idx += 2
    }
    // Param 28: analyzer axis takeoff polar angle, azimuth (2 lines)
    if has_p(28) {
      idx += 2
    }
    // Param 29: species label
    if has_p(29) {
      species = trim_ascii(lines[idx])
      idx += 1
    }
    // Param 30: transition/charge state label + charge of detected particle (-1 for electrons)
    if has_p(30) {
      transition = trim_ascii(lines[idx])
      idx += 2
    }
    // Param 31: abscissa label, units, start, increment (REGULAR scan mode)
    if has_p(31) && scan_mode == "regular" {
      abscissa_label = to_lower_ascii(trim_ascii(lines[idx]))
      idx += 1
      idx += 1 // abscissa units (e.g. eV)
      abs_start = parse_double_line(lines, idx)
      idx += 1
      abs_step = parse_double_line(lines, idx)
      idx += 1
    }
    // Param 32: number of corresponding variables + (label, units) per variable
    if has_p(32) {
      n_vars = parse_int_line(lines, idx)
      idx += 1 + 2 * n_vars
    }
    // Params 33..36: signal mode, collection time, num scans, signal time correction
    for k = 33; k <= 36; k = k + 1 {
      if has_p(k) {
        idx += 1
      }
    }
    // Param 37: sputtering source (7 lines; depth-profile modes for electron/photon techniques)
    if has_p(37) &&
      (
        exp_mode == "sdp" ||
        exp_mode == "mapdp" ||
        exp_mode == "sdpsv" ||
        exp_mode == "mapsvdp"
      ) &&
      (
        technique == "xps" ||
        technique == "ups" ||
        contains_substr(technique, "aes") ||
        technique == "edx" ||
        technique == "els" ||
        technique == "xrf"
      ) {
      idx += 7
    }
    // Param 38: sample normal polar angle of tilt, tilt azimuth (2 lines)
    if has_p(38) {
      idx += 2
    }
    // Param 39: sample rotation angle
    if has_p(39) {
      idx += 1
    }
    // Param 40: additional numerical parameters
    if has_p(40) {
      let n_add_params = parse_int_line(lines, idx)
      idx += 1 + 3 * n_add_params // label, unit, value per param
    }
    // Future upgrade block entries
    idx += n_fut_blk
    // Number of ordinate values (total = n_points * n_vars)
    let n_ord = parse_int_line(lines, idx)
    idx += 1
    // Min and max ordinate for each corresponding variable
    idx += 2 * n_vars
    if n_vars <= 0 || n_ord <= 0 || n_ord % n_vars != 0 {
      raise InvalidSpectrum(
        "invalid VAMAS ordinate count \{n_ord} for \{n_vars} variables",
      )
    }
    let n_pts = n_ord / n_vars
    let is_ke = contains_substr(abscissa_label, "kinetic")
    let be = Array::make(n_pts, 0.0)
    let iy = Array::make(n_pts, 0.0)
    // Read primary channel (channel 0 of each n_vars group)
    for p = 0; p < n_pts; p = p + 1 {
      let x_val = abs_start + p.to_double() * abs_step
      be[p] = if is_ke { source_energy - x_val - work_function } else { x_val }
      iy[p] = parse_double_line(lines, idx)
      idx += n_vars
    }
    let source = if (source_energy - 1486.68).abs() < 0.5 {
      AlKa
    } else if (source_energy - 1253.64).abs() < 0.5 {
      MgKa
    } else {
      Custom(source_energy)
    }
    let spec = XpsSpectrum::new(be, iy, source~)
    blocks.push({
      block_id,
      sample_id,
      species,
      transition,
      work_function,
      spectrum: spec,
    })
  }
  blocks
}
