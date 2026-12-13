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
/// Automatically converts Kinetic Energy axes to Binding Energy (`BE = h*nu - KE`) when needed.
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
  // experiment_mode (e.g. NORM / MAP / SDP)
  let exp_mode = to_lower_ascii(trim_ascii(lines[idx]))
  idx += 1
  // scan_mode (e.g. REGULAR)
  let scan_mode = to_lower_ascii(trim_ascii(lines[idx]))
  idx += 1
  // For MAP/MAPDP/NORM/SDP: optional spectral regions count
  if exp_mode == "map" ||
    exp_mode == "mapdp" ||
    exp_mode == "norm" ||
    exp_mode == "sdp" {
    idx += 1 // num_spectral_regions
  }
  if exp_mode == "map" || exp_mode == "mapdp" {
    idx += 4 // analysis_positions, discrete_x, discrete_y, num_fov
  }
  // num_exp_vars
  let n_exp_vars = parse_int_line(lines, idx)
  idx += 1 + 2 * n_exp_vars // label + unit per exp var
  // num_inclusion_entries (parameter inclusion/exclusion list)
  let n_incl = parse_int_line(lines, idx)
  idx += 1 + n_incl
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
  // Parse each block sequentially (ISO 14976 standard XPS REGULAR block layout)
  for _b = 0; _b < n_blocks; _b = _b + 1 {
    if idx >= lines.length() {
      break
    }
    let block_id = trim_ascii(lines[idx])
    idx += 1
    let sample_id = trim_ascii(lines[idx])
    idx += 1
    // Date/time: year, month, day, hours, minutes, seconds, gmt_offset (7 lines)
    idx += 7
    // Block comment lines
    let n_b_comm = parse_int_line(lines, idx)
    idx += 1 + n_b_comm
    // Technique (e.g. XPS)
    let technique = to_lower_ascii(trim_ascii(lines[idx]))
    idx += 1
    if exp_mode == "map" || exp_mode == "mapdp" {
      idx += 2 // x_coord, y_coord
    }
    // Values of experimental variables
    idx += n_exp_vars
    // Analysis source label
    idx += 1
    // Optional sputtering ion info if technique includes SNMS/SIMS/FABMS/ISS
    if contains_substr(technique, "sims") || contains_substr(technique, "iss") {
      idx += 3
    }
    // Analysis source characteristic energy (eV)
    let source_energy = parse_double_line(lines, idx)
    idx += 1
    // Analysis source strength, beam width x, beam width y (3 lines)
    idx += 3
    if exp_mode == "map" || exp_mode == "mapdp" || exp_mode == "mapsv" {
      idx += 2 // field of view x, y
    }
    // Analysis source polar angle, azimuth (2 lines)
    idx += 2
    // Analyzer mode (FAT / FRR)
    idx += 1
    // Analyzer pass energy or retard ratio
    idx += 1
    // Magnification
    idx += 1
    // Analyzer work function or acceptance energy
    idx += 1
    // Target bias
    idx += 1
    // Analysis width x, y (2 lines)
    idx += 2
    // Analyzer axis takeoff polar angle, azimuth (2 lines)
    idx += 2
    // Species label & transition/charge state label
    let species = trim_ascii(lines[idx])
    idx += 1
    let transition = trim_ascii(lines[idx])
    idx += 1
    // Charge of detected particle (-1 for electrons)
    idx += 1
    // Abscissa label, units, start, increment
    let abscissa_label = to_lower_ascii(trim_ascii(lines[idx]))
    idx += 1
    idx += 1 // abscissa units (e.g. eV)
    let abs_start = parse_double_line(lines, idx)
    idx += 1
    let abs_step = parse_double_line(lines, idx)
    idx += 1
    // Number of corresponding variables
    let n_vars = parse_int_line(lines, idx)
    idx += 1
    // For each variable: label + units
    idx += 2 * n_vars
    // Signal mode, signal collection time, num scans, source time correction (4 lines)
    idx += 4
    // Sample normal polar tilt, azimuth, sample rotation angle (3 lines)
    idx += 3
    // Additional numerical parameters
    let n_add_params = parse_int_line(lines, idx)
    idx += 1 + 3 * n_add_params // label, unit, value per param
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
      let x_val = if scan_mode == "regular" {
        abs_start + p.to_double() * abs_step
      } else {
        abs_start + p.to_double() * abs_step
      }
      be[p] = if is_ke { source_energy - x_val } else { x_val }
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
    blocks.push({ block_id, sample_id, species, transition, spectrum: spec, })
  }
  blocks
}
