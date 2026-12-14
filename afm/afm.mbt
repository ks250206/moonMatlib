///|
/// Gwyddion-grade Atomic Force Microscopy (AFM) Surface Analysis in pure MoonBit.
///
/// Provides 2D height-field representation, genuine Gwyddion Simple Field (GSF 1.0)
/// binary I/O (IEEE-754 little-endian float32 with 4-byte NUL header alignment),
/// ASCII text height-matrix I/O, global plane and polynomial bow leveling, row-by-row
/// scanline drift alignment, horizontal scar removal, ISO 25178 areal surface
/// roughness parameters, bilinear line profile extraction and step-height measurement,
/// 4-connected grain/island segmentation, and height-height correlation function H(r).

///|
#derive(Eq, Debug)
pub(all) suberror AfmError {
  InvalidImage(String)
  InvalidFormat(String)
  InvalidParameter(String)
}

///|
/// 2D Atomic Force Microscopy height map stored in row-major order (`y * nx + x`)
/// with lateral dimensions (`width_nm`, `height_nm`) and heights (`z_nm`) in nanometers.
#derive(Debug)
pub struct AfmImage {
  nx : Int32
  ny : Int32
  width_nm : Double
  height_nm : Double
  z_nm : Array[Double]
}

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// Constructs a validated `AfmImage` from dimensions (px), physical scan size (nm),
/// and a row-major height array `z_nm` of length `nx * ny`.
pub fn AfmImage::new(
  nx : Int32,
  ny : Int32,
  width_nm : Double,
  height_nm : Double,
  z_nm : Array[Double],
) -> AfmImage raise AfmError {
  if nx <= 0 || ny <= 0 {
    raise InvalidImage("image dimensions must be positive, got \{nx}x\{ny}")
  }
  if !is_finite(width_nm) ||
    width_nm <= 0.0 ||
    !is_finite(height_nm) ||
    height_nm <= 0.0 {
    raise InvalidImage(
      "physical scan dimensions must be positive finite numbers",
    )
  }
  if z_nm.length() != nx * ny {
    raise InvalidImage(
      "height array length \{z_nm.length()} does not match nx * ny = \{nx * ny}",
    )
  }
  for v in z_nm {
    if !is_finite(v) {
      raise InvalidImage("height array contains non-finite value")
    }
  }
  { nx, ny, width_nm, height_nm, z_nm: z_nm.copy(), }
}

///|
/// Returns the height in nanometers at pixel `(x, y)`.
pub fn AfmImage::get(
  self : AfmImage,
  x : Int32,
  y : Int32,
) -> Double raise AfmError {
  if x < 0 || x >= self.nx || y < 0 || y >= self.ny {
    raise InvalidParameter(
      "pixel coordinates (\{x}, \{y}) out of bounds for \{self.nx}x\{self.ny} image",
    )
  }
  self.z_nm[y * self.nx + x]
}

///|
/// Lateral pixel pitch along the fast-scan X axis in nanometers.
pub fn AfmImage::dx_nm(self : AfmImage) -> Double {
  self.width_nm / self.nx.to_double()
}

///|
/// Lateral pixel pitch along the slow-scan Y axis in nanometers.
pub fn AfmImage::dy_nm(self : AfmImage) -> Double {
  self.height_nm / self.ny.to_double()
}

// ============================================================================
// Gwyddion Simple Field (GSF 1.0) Binary I/O & ASCII Height-Matrix I/O
// ============================================================================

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
  let rem = cur.to_string()
  if rem.length() > 0 {
    out.push(rem)
  }
  out
}

///|
fn trim_ascii(s : String) -> String {
  let chars : Array[Char] = []
  for ch in s {
    chars.push(ch)
  }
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
fn to_lower_ascii(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    let code = ch.to_int()
    if code >= 65 && code <= 90 {
      buf.write_char((code + 32).unsafe_to_char())
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
fn split_tokens(s : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in s {
    if ch == ' ' || ch == '\t' || ch == ',' || ch == ';' {
      let tok = cur.to_string()
      if tok.length() > 0 {
        out.push(tok)
        cur.reset()
      }
    } else {
      cur.write_char(ch)
    }
  }
  let rem = cur.to_string()
  if rem.length() > 0 {
    out.push(rem)
  }
  out
}

///|
fn split_key_val(line : String, sep : Char) -> (String, String)? {
  let kbuf = StringBuilder()
  let vbuf = StringBuilder()
  let mut found = false
  for ch in line {
    if !found && ch == sep {
      found = true
    } else if !found {
      kbuf.write_char(ch)
    } else {
      vbuf.write_char(ch)
    }
  }
  if found {
    Some((trim_ascii(kbuf.to_string()), trim_ascii(vbuf.to_string())))
  } else {
    None
  }
}

///|
/// Converts a physical length unit to its factor in nm.
/// `A` is read as Ångström (0.1 nm), as AFM exports use it, not as the SI ampere: these
/// header fields (`XYUnits`, `ZUnits`, ASCII `# ... Unit`) always describe lengths here.
fn unit_scale_to_nm(unit_str : String) -> Double raise AfmError {
  let u = to_lower_ascii(trim_ascii(unit_str))
  if u == "m" || u == "meter" || u == "meters" {
    1.0e9
  } else if u == "mm" || u == "millimeter" || u == "millimeters" {
    1.0e6
  } else if u == "um" ||
    u == "µm" ||
    u == "μm" ||
    u == "micron" ||
    u == "microns" ||
    u == "micrometer" ||
    u == "micrometers" {
    1.0e3
  } else if u == "nm" || u == "nanometer" || u == "nanometers" {
    1.0
  } else if u == "a" ||
    u == "angstrom" ||
    u == "angstroms" ||
    u == "å" ||
    u == "Å" ||
    u == "Å" {
    0.1
  } else if u == "pm" || u == "picometer" || u == "picometers" {
    1.0e-3
  } else {
    raise InvalidFormat("unrecognized physical length unit '\{unit_str}'")
  }
}

///|
fn try_parse_double(s : String) -> Double? {
  let v = @string.parse_double(s) catch { _ => return None }
  if is_finite(v) {
    Some(v)
  } else {
    None
  }
}

///|
fn try_parse_int(s : String) -> Int32? {
  let v = @string.parse_int(s) catch { _ => return None }
  Some(v)
}

///|
const GSF_MAGIC : String = "Gwyddion Simple Field 1.0\n"

///|
/// Serializes an `AfmImage` into the genuine Gwyddion Simple Field (GSF 1.0)
/// binary format: UTF-8 `Gwyddion Simple Field 1.0\n` header with `Key = Value`
/// fields, 1..4 NUL (`0x00`) padding bytes aligning the payload to a 4-byte
/// boundary, and `XRes * YRes` IEEE-754 little-endian `float32` height samples
/// in row-major order.
pub fn to_gsf_bytes(img : AfmImage) -> Bytes {
  let sb = StringBuilder()
  sb.write_string(GSF_MAGIC)
  sb.write_string("XRes = \{img.nx}\n")
  sb.write_string("YRes = \{img.ny}\n")
  sb.write_string("XReal = \{img.width_nm}\n")
  sb.write_string("YReal = \{img.height_nm}\n")
  sb.write_string("XYUnits = nm\n")
  sb.write_string("ZUnits = nm\n")
  sb.write_string("Title = AFM Topography\n")
  let hdr_bytes = @utf8.encode(sb.to_string())
  let hdr_len = hdr_bytes.length()
  let pad = 4 - hdr_len % 4
  let n_px = img.nx * img.ny
  let total_len = hdr_len + pad + n_px * 4
  let out : Array[Byte] = Array::make(total_len, b'\x00')
  for i = 0; i < hdr_len; i = i + 1 {
    out[i] = hdr_bytes[i]
  }
  // Bytes [hdr_len ..< hdr_len + pad] are already b'\x00' (1..4 NUL padding bytes).
  let mut off = hdr_len + pad
  for i = 0; i < n_px; i = i + 1 {
    let bits = Float::from_double(img.z_nm[i]).reinterpret_as_uint()
    out[off] = (bits & 0xFFU).to_byte()
    out[off + 1] = ((bits >> 8) & 0xFFU).to_byte()
    out[off + 2] = ((bits >> 16) & 0xFFU).to_byte()
    out[off + 3] = ((bits >> 24) & 0xFFU).to_byte()
    off += 4
  }
  Bytes::from_array(out)
}

///|
/// Method alias for `to_gsf_bytes(self)`.
pub fn AfmImage::to_gsf_bytes(self : AfmImage) -> Bytes {
  to_gsf_bytes(self)
}

///|
/// Parses a genuine Gwyddion Simple Field (GSF 1.0) binary file into an `AfmImage`.
/// Validates the `Gwyddion Simple Field 1.0\n` magic line, 1..4 NUL alignment bytes,
/// strict physical length units (`m`, `mm`, `um`, `µm`, `μm`, `nm`, `pm`, `A`, `Å`, `angstrom`;
/// `A` means Ångström, not ampere), and exact IEEE-754 little-endian `float32` payload size.
pub fn parse_gsf_bytes(data : Bytes) -> AfmImage raise AfmError {
  let magic_bytes = @utf8.encode(GSF_MAGIC)
  let magic_len = magic_bytes.length()
  if data.length() < magic_len + 1 {
    raise InvalidFormat("GSF data too short for magic header")
  }
  for i = 0; i < magic_len; i = i + 1 {
    if data[i] != magic_bytes[i] {
      raise InvalidFormat(
        "invalid GSF magic header (expected 'Gwyddion Simple Field 1.0\\n')",
      )
    }
  }
  // Locate the first NUL byte terminating the text header.
  let mut nul_pos = -1
  for i = magic_len; i < data.length(); i = i + 1 {
    if data[i] == b'\x00' {
      nul_pos = i
      break
    }
  }
  if nul_pos < 0 {
    raise InvalidFormat("missing NUL padding terminator in GSF binary header")
  }
  // GSF 1.0 spec: 1..4 NUL bytes pad header to a 4-byte boundary.
  let pad = 4 - nul_pos % 4
  let data_offset = nul_pos + pad
  if data_offset > data.length() {
    raise InvalidFormat("truncated NUL padding in GSF binary header")
  }
  for i = nul_pos; i < data_offset; i = i + 1 {
    if data[i] != b'\x00' {
      raise InvalidFormat("non-NUL byte inside GSF 4-byte alignment padding")
    }
  }
  let hdr_text = @utf8.decode(data[magic_len:nul_pos]) catch {
    _ => raise InvalidFormat("GSF header contains invalid UTF-8")
  }
  let lines = split_lines(hdr_text)
  let mut hdr_nx : Int32? = None
  let mut hdr_ny : Int32? = None
  let mut hdr_xreal : Double? = None
  let mut hdr_yreal : Double? = None
  let mut xy_unit = "nm"
  let mut z_unit = "nm"
  for raw_line in lines {
    let line = trim_ascii(raw_line)
    if line.length() == 0 {
      continue
    }
    match split_key_val(line, '=') {
      Some((k_raw, v_raw)) => {
        let k = to_lower_ascii(k_raw)
        if k == "xres" {
          match try_parse_int(v_raw) {
            Some(n) => hdr_nx = Some(n)
            None => raise InvalidFormat("invalid GSF XRes value '\{v_raw}'")
          }
        } else if k == "yres" {
          match try_parse_int(v_raw) {
            Some(n) => hdr_ny = Some(n)
            None => raise InvalidFormat("invalid GSF YRes value '\{v_raw}'")
          }
        } else if k == "xreal" {
          match try_parse_double(v_raw) {
            Some(v) => hdr_xreal = Some(v)
            None => raise InvalidFormat("invalid GSF XReal value '\{v_raw}'")
          }
        } else if k == "yreal" {
          match try_parse_double(v_raw) {
            Some(v) => hdr_yreal = Some(v)
            None => raise InvalidFormat("invalid GSF YReal value '\{v_raw}'")
          }
        } else if k == "xyunits" {
          xy_unit = v_raw
        } else if k == "zunits" {
          z_unit = v_raw
        }
      }
      None =>
        raise InvalidFormat("malformed GSF header line without '=': '\{line}'")
    }
  }
  let nx = match hdr_nx {
    Some(n) => n
    None => raise InvalidFormat("missing required GSF header field 'XRes'")
  }
  let ny = match hdr_ny {
    Some(n) => n
    None => raise InvalidFormat("missing required GSF header field 'YRes'")
  }
  if nx <= 0 || ny <= 0 {
    raise InvalidImage("GSF dimensions must be positive, got \{nx}x\{ny}")
  }
  let expected_bytes = nx.to_int64() * ny.to_int64() * 4L
  let actual_bytes = (data.length() - data_offset).to_int64()
  if actual_bytes != expected_bytes {
    raise InvalidFormat(
      "GSF float32 payload size mismatch: expected \{expected_bytes} bytes, got \{actual_bytes}",
    )
  }
  let xy_scale = unit_scale_to_nm(xy_unit)
  let z_scale = unit_scale_to_nm(z_unit)
  let width_nm = match hdr_xreal {
    Some(w) => w * xy_scale
    None => 1.0 * xy_scale
  }
  let height_nm = match hdr_yreal {
    Some(h) => h * xy_scale
    None => 1.0 * xy_scale
  }
  let n_px = nx * ny
  let z_nm : Array[Double] = Array::make(n_px, 0.0)
  let mut off = data_offset
  for i = 0; i < n_px; i = i + 1 {
    let b0 = data[off].to_uint()
    let b1 = data[off + 1].to_uint()
    let b2 = data[off + 2].to_uint()
    let b3 = data[off + 3].to_uint()
    let bits = b0 | (b1 << 8) | (b2 << 16) | (b3 << 24)
    let v = Float::reinterpret_from_uint(bits).to_double() * z_scale
    if !is_finite(v) {
      raise InvalidImage("GSF binary payload contains non-finite float32 value")
    }
    z_nm[i] = v
    off += 4
  }
  AfmImage::new(nx, ny, width_nm, height_nm, z_nm)
}

///|
/// Method alias for `parse_gsf_bytes(data)`.
pub fn AfmImage::from_gsf_bytes(data : Bytes) -> AfmImage raise AfmError {
  parse_gsf_bytes(data)
}

///|
/// Serializes an `AfmImage` into a text-header + row-major ASCII height matrix in nanometers.
/// Note: for the standard binary Gwyddion Simple Field (GSF 1.0) format, use `to_gsf_bytes`.
pub fn to_ascii_grid(img : AfmImage) -> String {
  let sb = StringBuilder()
  sb.write_string("Gwyddion Simple Field 1.0\n")
  sb.write_string("XRes = \{img.nx}\n")
  sb.write_string("YRes = \{img.ny}\n")
  sb.write_string("XReal = \{img.width_nm}\n")
  sb.write_string("YReal = \{img.height_nm}\n")
  sb.write_string("XYUnits = nm\n")
  sb.write_string("ZUnits = nm\n")
  for y = 0; y < img.ny; y = y + 1 {
    for x = 0; x < img.nx; x = x + 1 {
      if x > 0 {
        sb.write_char(' ')
      }
      sb.write_string(img.z_nm[y * img.nx + x].to_string())
    }
    sb.write_char('\n')
  }
  sb.to_string()
}

///|
/// Method alias for `to_ascii_grid(self)`.
pub fn AfmImage::to_ascii_grid(self : AfmImage) -> String {
  to_ascii_grid(self)
}

///|
/// Parses a text-header + ASCII height matrix into an `AfmImage`.
/// Supports `Key = Value` headers (`XRes`, `YRes`, `XReal`, `YReal`, `XYUnits`, `ZUnits`),
/// `# Key: Value` comment headers, and strict physical length unit conversion
/// (`m`, `mm`, `um`, `µm`, `μm`, `nm`, `pm`, `A`, `Å`, `angstrom`) into nanometers.
/// Note: for genuine binary Gwyddion Simple Field (GSF 1.0) files, use `parse_gsf_bytes`.
pub fn from_ascii_grid(text : String) -> AfmImage raise AfmError {
  let lines = split_lines(text)
  let mut hdr_nx : Int32? = None
  let mut hdr_ny : Int32? = None
  let mut hdr_xreal : Double? = None
  let mut hdr_yreal : Double? = None
  let mut xy_unit = "nm"
  let mut z_unit = "nm"
  let rows : Array[Array[Double]] = []
  for raw_line in lines {
    let line = trim_ascii(raw_line)
    if line.length() == 0 {
      continue
    }
    let lower = to_lower_ascii(line)
    if lower.has_prefix("gwyddion simple field") {
      continue
    }
    if line.has_prefix("#") {
      // Strip leading '#' and check for key: value or key = value metadata
      let body = trim_ascii(line.clamped_view(start=1).to_owned())
      let kv = match split_key_val(body, '=') {
        Some(pair) => Some(pair)
        None => split_key_val(body, ':')
      }
      match kv {
        Some((k_raw, v_raw)) => {
          let k = to_lower_ascii(k_raw)
          let toks = split_tokens(v_raw)
          if k == "xres" || k == "width_px" {
            if toks.length() > 0 {
              hdr_nx = try_parse_int(toks[0])
            }
          } else if k == "yres" || k == "height_px" {
            if toks.length() > 0 {
              hdr_ny = try_parse_int(toks[0])
            }
          } else if k == "xreal" || k == "width" {
            if toks.length() > 0 {
              hdr_xreal = try_parse_double(toks[0])
              if toks.length() > 1 {
                xy_unit = toks[1]
              }
            }
          } else if k == "yreal" || k == "height" {
            if toks.length() > 0 {
              hdr_yreal = try_parse_double(toks[0])
              if toks.length() > 1 {
                xy_unit = toks[1]
              }
            }
          } else if k == "xyunits" {
            xy_unit = v_raw
          } else if k == "zunits" || k == "value units" {
            z_unit = v_raw
          }
        }
        None => ()
      }
      continue
    }
    // Check for GSF Key = Value line
    match split_key_val(line, '=') {
      Some((k_raw, v_raw)) => {
        let k = to_lower_ascii(k_raw)
        if k == "xres" {
          hdr_nx = try_parse_int(v_raw)
        } else if k == "yres" {
          hdr_ny = try_parse_int(v_raw)
        } else if k == "xreal" {
          hdr_xreal = try_parse_double(v_raw)
        } else if k == "yreal" {
          hdr_yreal = try_parse_double(v_raw)
        } else if k == "xyunits" {
          xy_unit = v_raw
        } else if k == "zunits" {
          z_unit = v_raw
        }
        continue
      }
      None => ()
    }
    // Otherwise parse numeric matrix row
    let toks = split_tokens(line)
    if toks.length() == 0 {
      continue
    }
    let row : Array[Double] = Array(capacity=toks.length())
    for tok in toks {
      match try_parse_double(tok) {
        Some(v) => row.push(v)
        None =>
          raise InvalidFormat(
            "failed to parse numeric value '\{tok}' in ASCII grid",
          )
      }
    }
    rows.push(row)
  }
  if rows.length() == 0 {
    raise InvalidFormat("no height matrix rows found in ASCII grid")
  }
  let inferred_ny = rows.length()
  let inferred_nx = rows[0].length()
  if inferred_nx == 0 {
    raise InvalidFormat("empty height matrix row in ASCII grid")
  }
  for r = 0; r < inferred_ny; r = r + 1 {
    if rows[r].length() != inferred_nx {
      raise InvalidFormat(
        "inconsistent row width at row \{r}: expected \{inferred_nx}, got \{rows[r].length()}",
      )
    }
  }
  let nx = match hdr_nx {
    Some(n) => {
      if n != inferred_nx {
        raise InvalidFormat(
          "header XRes=\{n} does not match matrix column count \{inferred_nx}",
        )
      }
      n
    }
    None => inferred_nx
  }
  let ny = match hdr_ny {
    Some(n) => {
      if n != inferred_ny {
        raise InvalidFormat(
          "header YRes=\{n} does not match matrix row count \{inferred_ny}",
        )
      }
      n
    }
    None => inferred_ny
  }
  let xy_scale = unit_scale_to_nm(xy_unit)
  let z_scale = unit_scale_to_nm(z_unit)
  let width_nm = match hdr_xreal {
    Some(w) => w * xy_scale
    None => nx.to_double()
  }
  let height_nm = match hdr_yreal {
    Some(h) => h * xy_scale
    None => ny.to_double()
  }
  let z_nm : Array[Double] = Array::make(nx * ny, 0.0)
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      z_nm[y * nx + x] = rows[y][x] * z_scale
    }
  }
  AfmImage::new(nx, ny, width_nm, height_nm, z_nm)
}

///|
/// Method alias for `from_ascii_grid(text)`.
pub fn AfmImage::from_ascii_grid(text : String) -> AfmImage raise AfmError {
  from_ascii_grid(text)
}

// ============================================================================
// Internal Math & Statistics Helpers
// ============================================================================

///|
fn median_of_copy(values : Array[Double]) -> Double {
  let n = values.length()
  if n == 0 {
    return 0.0
  }
  let sorted = values.copy()
  sorted.sort()
  if n % 2 == 1 {
    sorted[n / 2]
  } else {
    0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
  }
}

///|
fn norm_coord(idx : Int32, count : Int32) -> Double {
  if count <= 1 {
    0.0
  } else {
    idx.to_double() / (count - 1).to_double() - 0.5
  }
}

///|
/// Solves a small normal-equation system `(A^T A) c = A^T b` via `@linalg.lstsq`.
fn solve_normal_equations(
  ata : Array[Double],
  atb : Array[Double],
  p : Int32,
) -> Array[Double] raise AfmError {
  let mat = @matrix.Matrix::new(p, p, ata) catch {
    _ =>
      raise InvalidParameter("least-squares polynomial leveling matrix failed")
  }
  let sol = @linalg.lstsq(mat, atb) catch {
    _ =>
      raise InvalidParameter("least-squares polynomial leveling solve failed")
  }
  sol.x
}

// ============================================================================
// Leveling & Flattening
// ============================================================================

///|
/// Subtracts a global 2D polynomial surface of degree `order` (`1` = plane, `2` = quadratic bow,
/// also supports `0` and `3`) fitted via `@linalg.lstsq`.
pub fn level_polynomial(
  img : AfmImage,
  order~ : Int32 = 2,
) -> AfmImage raise AfmError {
  if order < 0 || order > 3 {
    raise InvalidParameter(
      "polynomial leveling order must be between 0 and 3, got \{order}",
    )
  }
  // Build active monomial exponent pairs (ex, ey) with ex + ey <= order.
  // Skip powers of u if nx <= 1, and powers of v if ny <= 1, keeping the design full-rank.
  let ex_list : Array[Int32] = []
  let ey_list : Array[Int32] = []
  for deg = 0; deg <= order; deg = deg + 1 {
    for ey = 0; ey <= deg; ey = ey + 1 {
      let ex = deg - ey
      if (ex > 0 && img.nx <= ex) || (ey > 0 && img.ny <= ey) {
        continue
      }
      ex_list.push(ex)
      ey_list.push(ey)
    }
  }
  let p = ex_list.length()
  let ata : Array[Double] = Array::make(p * p, 0.0)
  let atb : Array[Double] = Array::make(p, 0.0)
  let basis : Array[Double] = Array::make(p, 0.0)
  let u_pow : Array[Double] = Array::make(4, 1.0)
  let v_pow : Array[Double] = Array::make(4, 1.0)
  for y = 0; y < img.ny; y = y + 1 {
    let v = norm_coord(y, img.ny)
    v_pow[0] = 1.0
    v_pow[1] = v
    v_pow[2] = v * v
    v_pow[3] = v * v * v
    let row_off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let u = norm_coord(x, img.nx)
      u_pow[0] = 1.0
      u_pow[1] = u
      u_pow[2] = u * u
      u_pow[3] = u * u * u
      for k = 0; k < p; k = k + 1 {
        basis[k] = u_pow[ex_list[k]] * v_pow[ey_list[k]]
      }
      let z = img.z_nm[row_off + x]
      for i = 0; i < p; i = i + 1 {
        let bi = basis[i]
        atb[i] += bi * z
        for j = i; j < p; j = j + 1 {
          ata[i * p + j] += bi * basis[j]
        }
      }
    }
  }
  for i = 0; i < p; i = i + 1 {
    for j = 0; j < i; j = j + 1 {
      ata[i * p + j] = ata[j * p + i]
    }
  }
  let coeffs = solve_normal_equations(ata, atb, p)
  let out : Array[Double] = Array::make(img.nx * img.ny, 0.0)
  for y = 0; y < img.ny; y = y + 1 {
    let v = norm_coord(y, img.ny)
    v_pow[0] = 1.0
    v_pow[1] = v
    v_pow[2] = v * v
    v_pow[3] = v * v * v
    let row_off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let u = norm_coord(x, img.nx)
      u_pow[0] = 1.0
      u_pow[1] = u
      u_pow[2] = u * u
      u_pow[3] = u * u * u
      let mut bg = 0.0
      for k = 0; k < p; k = k + 1 {
        bg += coeffs[k] * u_pow[ex_list[k]] * v_pow[ey_list[k]]
      }
      out[row_off + x] = img.z_nm[row_off + x] - bg
    }
  }
  {
    nx: img.nx,
    ny: img.ny,
    width_nm: img.width_nm,
    height_nm: img.height_nm,
    z_nm: out,
  }
}

///|
/// Subtracts the global best-fit 2D plane `a + b*x + c*y` via `@linalg.lstsq`.
pub fn level_plane(img : AfmImage) -> AfmImage raise AfmError {
  level_polynomial(img, order=1)
}

///|
/// Aligns horizontal scanlines by subtracting each row's median height, removing
/// slow-axis piezo Z-drift while preserving step edges crossing the fast-scan axis.
pub fn align_rows_median(img : AfmImage) -> AfmImage {
  let out : Array[Double] = Array::make(img.nx * img.ny, 0.0)
  let row_buf : Array[Double] = Array::make(img.nx, 0.0)
  for y = 0; y < img.ny; y = y + 1 {
    let off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      row_buf[x] = img.z_nm[off + x]
    }
    let med = median_of_copy(row_buf)
    for x = 0; x < img.nx; x = x + 1 {
      out[off + x] = img.z_nm[off + x] - med
    }
  }
  {
    nx: img.nx,
    ny: img.ny,
    width_nm: img.width_nm,
    height_nm: img.height_nm,
    z_nm: out,
  }
}

///|
/// Detrends each horizontal scanline independently by subtracting a 1D least-squares
/// polynomial of degree `order` (`0..=3`, default `1`).
pub fn align_rows_poly(
  img : AfmImage,
  order~ : Int32 = 1,
) -> AfmImage raise AfmError {
  if order < 0 || order > 3 {
    raise InvalidParameter(
      "row polynomial order must be between 0 and 3, got \{order}",
    )
  }
  let eff_order = if order >= img.nx { img.nx - 1 } else { order }
  let p = eff_order + 1
  // Precompute constant Gram matrix A^T A (identical for every row)
  let ata : Array[Double] = Array::make(p * p, 0.0)
  let us : Array[Double] = Array::makei(img.nx, fn(x) { norm_coord(x, img.nx) })
  for x = 0; x < img.nx; x = x + 1 {
    let u = us[x]
    let mut ui = 1.0
    for i = 0; i < p; i = i + 1 {
      let mut uj = 1.0
      for j = 0; j < p; j = j + 1 {
        ata[i * p + j] += ui * uj
        uj *= u
      }
      ui *= u
    }
  }
  let out : Array[Double] = Array::make(img.nx * img.ny, 0.0)
  let atb : Array[Double] = Array::make(p, 0.0)
  for y = 0; y < img.ny; y = y + 1 {
    for i = 0; i < p; i = i + 1 {
      atb[i] = 0.0
    }
    let off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let u = us[x]
      let z = img.z_nm[off + x]
      let mut ui = 1.0
      for i = 0; i < p; i = i + 1 {
        atb[i] += ui * z
        ui *= u
      }
    }
    let coeffs = solve_normal_equations(ata, atb, p)
    for x = 0; x < img.nx; x = x + 1 {
      let u = us[x]
      let mut bg = 0.0
      let mut ui = 1.0
      for i = 0; i < p; i = i + 1 {
        bg += coeffs[i] * ui
        ui *= u
      }
      out[off + x] = img.z_nm[off + x] - bg
    }
  }
  {
    nx: img.nx,
    ny: img.ny,
    width_nm: img.width_nm,
    height_nm: img.height_nm,
    z_nm: out,
  }
}

///|
/// Detects single-row horizontal AFM tip-skip scars using robust vertical-neighbor
/// residual statistics and replaces affected pixels via vertical linear interpolation.
pub fn remove_scars(
  img : AfmImage,
  threshold_sigma~ : Double = 3.5,
) -> AfmImage raise AfmError {
  if !is_finite(threshold_sigma) || threshold_sigma <= 0.0 {
    raise InvalidParameter("threshold_sigma must be positive finite")
  }
  let out = img.z_nm.copy()
  if img.ny < 3 {
    return {
      nx: img.nx,
      ny: img.ny,
      width_nm: img.width_nm,
      height_nm: img.height_nm,
      z_nm: out,
    }
  }
  let interior = img.nx * (img.ny - 2)
  let residuals : Array[Double] = Array::make(interior, 0.0)
  let mut idx = 0
  for y = 1; y < img.ny - 1; y = y + 1 {
    let row_up = (y - 1) * img.nx
    let row_cur = y * img.nx
    let row_dn = (y + 1) * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let v_avg = 0.5 * (img.z_nm[row_up + x] + img.z_nm[row_dn + x])
      residuals[idx] = img.z_nm[row_cur + x] - v_avg
      idx += 1
    }
  }
  let med = median_of_copy(residuals)
  let abs_dev : Array[Double] = Array::makei(interior, fn(i) {
    (residuals[i] - med).abs()
  })
  let mad = median_of_copy(abs_dev)
  let mut sigma = 1.4826 * mad
  if sigma < 1.0e-12 {
    // Fallback to RMS residual when surface is nearly noiseless except for scars
    let mut sum_sq = 0.0
    for r in residuals {
      let d = r - med
      sum_sq += d * d
    }
    sigma = (sum_sq / interior.to_double()).sqrt()
  }
  if sigma <= 1.0e-15 {
    return {
      nx: img.nx,
      ny: img.ny,
      width_nm: img.width_nm,
      height_nm: img.height_nm,
      z_nm: out,
    }
  }
  let limit = threshold_sigma * sigma
  for y = 1; y < img.ny - 1; y = y + 1 {
    let row_up = (y - 1) * img.nx
    let row_cur = y * img.nx
    let row_dn = (y + 1) * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let zu = img.z_nm[row_up + x]
      let zd = img.z_nm[row_dn + x]
      let v_avg = 0.5 * (zu + zd)
      let res = (img.z_nm[row_cur + x] - v_avg).abs()
      let v_diff = (zu - zd).abs()
      if res > limit && res > 2.0 * v_diff {
        out[row_cur + x] = v_avg
      }
    }
  }
  {
    nx: img.nx,
    ny: img.ny,
    width_nm: img.width_nm,
    height_nm: img.height_nm,
    z_nm: out,
  }
}

// ============================================================================
// ISO 25178 Surface Roughness
// ============================================================================

///|
/// ISO 25178 areal surface texture height parameters.
/// Note: `kurtosis` (`S_ku`) is the raw fourth standardized moment (3.0 for Gaussian,
/// 1.5 for pure sinusoidal height waves).
#derive(Debug)
pub struct SurfaceRoughness {
  mean_nm : Double
  sa_nm : Double
  sq_nm : Double
  sz_nm : Double
  sp_nm : Double
  sv_nm : Double
  skewness : Double
  kurtosis : Double
}

///|
/// Computes ISO 25178 areal surface roughness parameters (`Sa`, `Sq`, `Sz`, `Sp`, `Sv`, `Ssk`, `Sku`).
pub fn surface_roughness(img : AfmImage) -> SurfaceRoughness {
  let n = img.z_nm.length()
  let nd = n.to_double()
  let mut sum = 0.0
  for v in img.z_nm {
    sum += v
  }
  let mean_nm = sum / nd
  let mut sum_abs = 0.0
  let mut sum_sq = 0.0
  let mut sum_cube = 0.0
  let mut sum_quad = 0.0
  let mut max_dz = img.z_nm[0] - mean_nm
  let mut min_dz = max_dz
  for v in img.z_nm {
    let dz = v - mean_nm
    sum_abs += dz.abs()
    let dz2 = dz * dz
    sum_sq += dz2
    sum_cube += dz2 * dz
    sum_quad += dz2 * dz2
    if dz > max_dz {
      max_dz = dz
    }
    if dz < min_dz {
      min_dz = dz
    }
  }
  let sa_nm = sum_abs / nd
  let sq_nm = (sum_sq / nd).sqrt()
  let sp_nm = if max_dz > 0.0 { max_dz } else { 0.0 }
  let sv_nm = if min_dz < 0.0 { -min_dz } else { 0.0 }
  let sz_nm = max_dz - min_dz
  // Relative threshold: a constant height offset leaves O(eps * |mean|) rounding noise
  // in `dz`, which must not be reported as a skewed/peaked surface.
  let sq_floor = 1.0e-12 *
    (if mean_nm.abs() > 1.0 { mean_nm.abs() } else { 1.0 })
  let (skewness, kurtosis) = if sq_nm > sq_floor {
    let sq2 = sq_nm * sq_nm
    let ssk = sum_cube / (nd * sq2 * sq_nm)
    let sku = sum_quad / (nd * sq2 * sq2)
    (ssk, sku)
  } else {
    (0.0, 0.0)
  }
  { mean_nm, sa_nm, sq_nm, sz_nm, sp_nm, sv_nm, skewness, kurtosis, }
}

// ============================================================================
// Line Profile & Step Height
// ============================================================================

///|
/// Extracted 1D height profile across an AFM image.
#derive(Debug)
pub struct LineProfile {
  distance_nm : Array[Double]
  height_nm : Array[Double]
}

///|
/// Step height measurement result between two terrace levels.
#derive(Debug)
pub struct StepHeightResult {
  step_height_nm : Double
  lower_terrace_nm : Double
  upper_terrace_nm : Double
}

///|
fn clamp_double(x : Double, lo : Double, hi : Double) -> Double {
  if x < lo {
    lo
  } else if x > hi {
    hi
  } else {
    x
  }
}

///|
fn sample_bilinear(img : AfmImage, px : Double, py : Double) -> Double {
  let cx = clamp_double(px, 0.0, (img.nx - 1).to_double())
  let cy = clamp_double(py, 0.0, (img.ny - 1).to_double())
  let x0 = cx.floor().to_int()
  let y0 = cy.floor().to_int()
  let x1 = if x0 + 1 < img.nx { x0 + 1 } else { x0 }
  let y1 = if y0 + 1 < img.ny { y0 + 1 } else { y0 }
  let fx = cx - x0.to_double()
  let fy = cy - y0.to_double()
  let z00 = img.z_nm[y0 * img.nx + x0]
  let z10 = img.z_nm[y0 * img.nx + x1]
  let z01 = img.z_nm[y1 * img.nx + x0]
  let z11 = img.z_nm[y1 * img.nx + x1]
  let top = z00 + fx * (z10 - z00)
  let bot = z01 + fx * (z11 - z01)
  top + fy * (bot - top)
}

///|
/// Extracts a height profile from `(x0_nm, y0_nm)` to `(x1_nm, y1_nm)` via bilinear
/// interpolation, optionally averaging across a perpendicular strip of width `strip_width_px`.
pub fn extract_line_profile(
  img : AfmImage,
  x0_nm : Double,
  y0_nm : Double,
  x1_nm : Double,
  y1_nm : Double,
  samples~ : Int32 = 200,
  strip_width_px~ : Int32 = 1,
) -> LineProfile raise AfmError {
  if samples < 2 {
    raise InvalidParameter("samples must be >= 2, got \{samples}")
  }
  if strip_width_px < 1 {
    raise InvalidParameter("strip_width_px must be >= 1, got \{strip_width_px}")
  }
  let dlx = x1_nm - x0_nm
  let dly = y1_nm - y0_nm
  let length_nm = (dlx * dlx + dly * dly).sqrt()
  if !is_finite(length_nm) || length_nm <= 0.0 {
    raise InvalidParameter("line profile endpoints must be distinct and finite")
  }
  let dx = img.dx_nm()
  let dy = img.dy_nm()
  // Unit normal in pixel coordinates
  let px_dx = dlx / dx
  let px_dy = dly / dy
  let px_len = (px_dx * px_dx + px_dy * px_dy).sqrt()
  let perp_x = if px_len > 0.0 { -px_dy / px_len } else { 0.0 }
  let perp_y = if px_len > 0.0 { px_dx / px_len } else { 0.0 }
  let distance_nm : Array[Double] = Array::make(samples, 0.0)
  let height_nm : Array[Double] = Array::make(samples, 0.0)
  let half = (strip_width_px - 1).to_double() * 0.5
  let inv_strip = 1.0 / strip_width_px.to_double()
  for i = 0; i < samples; i = i + 1 {
    let t = i.to_double() / (samples - 1).to_double()
    distance_nm[i] = t * length_nm
    // Pixel (i, j) covers [i*dx, (i+1)*dx) x [j*dy, (j+1)*dy); its center sits at
    // ((i + 0.5) * dx, (j + 0.5) * dy), so convert physical nm to pixel-center indices.
    let cx_px = (x0_nm + t * dlx) / dx - 0.5
    let cy_px = (y0_nm + t * dly) / dy - 0.5
    let mut acc = 0.0
    for s = 0; s < strip_width_px; s = s + 1 {
      let off = s.to_double() - half
      acc += sample_bilinear(img, cx_px + off * perp_x, cy_px + off * perp_y)
    }
    height_nm[i] = acc * inv_strip
  }
  { distance_nm, height_nm, }
}

///|
/// Measures step height between two terraces separated at `split_fraction` along a `LineProfile`
/// using robust median terrace levels on each side of the step.
pub fn measure_step_height(
  profile : LineProfile,
  split_fraction~ : Double = 0.5,
) -> StepHeightResult raise AfmError {
  let n = profile.height_nm.length()
  if n < 2 {
    raise InvalidParameter("line profile must contain at least 2 points")
  }
  if !is_finite(split_fraction) ||
    split_fraction <= 0.0 ||
    split_fraction >= 1.0 {
    raise InvalidParameter("split_fraction must be strictly between 0 and 1")
  }
  let mut split = (n.to_double() * split_fraction).round().to_int()
  if split < 1 {
    split = 1
  }
  if split > n - 1 {
    split = n - 1
  }
  let left : Array[Double] = Array::makei(split, fn(i) { profile.height_nm[i] })
  let right : Array[Double] = Array::makei(n - split, fn(i) {
    profile.height_nm[split + i]
  })
  let l_med = median_of_copy(left)
  let r_med = median_of_copy(right)
  let lower_terrace_nm = if l_med <= r_med { l_med } else { r_med }
  let upper_terrace_nm = if l_med >= r_med { l_med } else { r_med }
  {
    step_height_nm: upper_terrace_nm - lower_terrace_nm,
    lower_terrace_nm,
    upper_terrace_nm,
  }
}

// ============================================================================
// Grain / Island Segmentation
// ============================================================================

///|
/// Individual segmented AFM surface grain or nano-island.
#derive(Debug)
pub struct AfmGrain {
  id : Int32
  pixel_count : Int32
  area_nm2 : Double
  equiv_diameter_nm : Double
  max_height_nm : Double
  mean_height_nm : Double
  centroid_x_nm : Double
  centroid_y_nm : Double
}

///|
/// Summary statistics of segmented AFM grains/islands.
#derive(Debug)
pub struct AfmGrainStats {
  threshold_nm : Double
  grains : Array[AfmGrain]
  count : Int32
  coverage_pct : Double
  mean_diameter_nm : Double
  mean_height_nm : Double
}

///|
/// Computes automatic Otsu height threshold over a 256-bin histogram, choosing
/// the midpoint of all tied maximum between-class variance bins.
fn otsu_height_threshold(values : Array[Double]) -> Double {
  let n = values.length()
  if n == 0 {
    return 0.0
  }
  let mut z_min = values[0]
  let mut z_max = values[0]
  for v in values {
    if v < z_min {
      z_min = v
    }
    if v > z_max {
      z_max = v
    }
  }
  let span = z_max - z_min
  if span <= 1.0e-12 {
    return z_max + 1.0
  }
  let bins = 256
  let hist : Array[Int32] = Array::make(bins, 0)
  for v in values {
    let mut b = ((v - z_min) / span * (bins - 1).to_double()).round().to_int()
    if b < 0 {
      b = 0
    }
    if b >= bins {
      b = bins - 1
    }
    hist[b] += 1
  }
  let total = n.to_double()
  let mut sum_all = 0.0
  for b = 0; b < bins; b = b + 1 {
    sum_all += b.to_double() * hist[b].to_double()
  }
  let mut w_bg = 0.0
  let mut sum_bg = 0.0
  let mut best_var = -1.0
  let mut best_sum_idx = 0.0
  let mut best_count = 0
  for b = 0; b < bins - 1; b = b + 1 {
    w_bg += hist[b].to_double()
    if w_bg == 0.0 {
      continue
    }
    let w_fg = total - w_bg
    if w_fg == 0.0 {
      break
    }
    sum_bg += b.to_double() * hist[b].to_double()
    let mu_bg = sum_bg / w_bg
    let mu_fg = (sum_all - sum_bg) / w_fg
    let diff = mu_bg - mu_fg
    let between = w_bg * w_fg * diff * diff
    if between > best_var * (1.0 + 1.0e-12) {
      best_var = between
      best_sum_idx = b.to_double() + 0.5
      best_count = 1
    } else if (between - best_var).abs() <= best_var * 1.0e-12 {
      best_sum_idx += b.to_double() + 0.5
      best_count += 1
    }
  }
  let best_bin = if best_count > 0 {
    best_sum_idx / best_count.to_double()
  } else {
    (bins - 1).to_double() * 0.5
  }
  z_min + best_bin / (bins - 1).to_double() * span
}

///|
/// Segments raised grains / nano-islands using Otsu (default) or user-supplied height threshold
/// and 4-connected component labeling.
pub fn detect_grains(
  img : AfmImage,
  threshold_nm~ : Double? = None,
  min_pixels~ : Int32 = 4,
) -> AfmGrainStats raise AfmError {
  if min_pixels < 1 {
    raise InvalidParameter("min_pixels must be >= 1, got \{min_pixels}")
  }
  let thresh = match threshold_nm {
    Some(t) => {
      if !is_finite(t) {
        raise InvalidParameter("threshold_nm must be finite")
      }
      t
    }
    None => otsu_height_threshold(img.z_nm)
  }
  let n_total = img.nx * img.ny
  let visited : Array[Bool] = Array::make(n_total, false)
  let dx = img.dx_nm()
  let dy = img.dy_nm()
  let px_area = dx * dy
  let grains : Array[AfmGrain] = []
  let queue_x : Array[Int32] = []
  let queue_y : Array[Int32] = []
  let mut next_id = 1
  let mut covered_pixels = 0
  for sy = 0; sy < img.ny; sy = sy + 1 {
    for sx = 0; sx < img.nx; sx = sx + 1 {
      let s_idx = sy * img.nx + sx
      if visited[s_idx] || img.z_nm[s_idx] < thresh {
        continue
      }
      visited[s_idx] = true
      queue_x.clear()
      queue_y.clear()
      queue_x.push(sx)
      queue_y.push(sy)
      let mut head = 0
      let mut count_px = 0
      let mut sum_z = 0.0
      let mut max_z = img.z_nm[s_idx]
      let mut sum_x = 0.0
      let mut sum_y = 0.0
      while head < queue_x.length() {
        let cx = queue_x[head]
        let cy = queue_y[head]
        head += 1
        let c_idx = cy * img.nx + cx
        let z = img.z_nm[c_idx]
        count_px += 1
        sum_z += z
        if z > max_z {
          max_z = z
        }
        sum_x += cx.to_double()
        sum_y += cy.to_double()
        // 4-connected neighbors
        if cx > 0 {
          let ni = c_idx - 1
          if !visited[ni] && img.z_nm[ni] >= thresh {
            visited[ni] = true
            queue_x.push(cx - 1)
            queue_y.push(cy)
          }
        }
        if cx + 1 < img.nx {
          let ni = c_idx + 1
          if !visited[ni] && img.z_nm[ni] >= thresh {
            visited[ni] = true
            queue_x.push(cx + 1)
            queue_y.push(cy)
          }
        }
        if cy > 0 {
          let ni = c_idx - img.nx
          if !visited[ni] && img.z_nm[ni] >= thresh {
            visited[ni] = true
            queue_x.push(cx)
            queue_y.push(cy - 1)
          }
        }
        if cy + 1 < img.ny {
          let ni = c_idx + img.nx
          if !visited[ni] && img.z_nm[ni] >= thresh {
            visited[ni] = true
            queue_x.push(cx)
            queue_y.push(cy + 1)
          }
        }
      }
      if count_px >= min_pixels {
        let area_nm2 = count_px.to_double() * px_area
        let equiv_diameter_nm = 2.0 * (area_nm2 / @math.PI).sqrt()
        grains.push({
          id: next_id,
          pixel_count: count_px,
          area_nm2,
          equiv_diameter_nm,
          max_height_nm: max_z,
          mean_height_nm: sum_z / count_px.to_double(),
          // Pixel centers sit at (i + 0.5) * dx (cell convention, dx = width / nx).
          centroid_x_nm: (sum_x / count_px.to_double() + 0.5) * dx,
          centroid_y_nm: (sum_y / count_px.to_double() + 0.5) * dy,
        })
        next_id += 1
        covered_pixels += count_px
      }
    }
  }
  let count = grains.length()
  let mut sum_d = 0.0
  let mut sum_h = 0.0
  for g in grains {
    sum_d += g.equiv_diameter_nm
    sum_h += g.mean_height_nm
  }
  let mean_diameter_nm = if count > 0 { sum_d / count.to_double() } else { 0.0 }
  let mean_height_nm = if count > 0 { sum_h / count.to_double() } else { 0.0 }
  let coverage_pct = 100.0 * covered_pixels.to_double() / n_total.to_double()
  {
    threshold_nm: thresh,
    grains,
    count,
    coverage_pct,
    mean_diameter_nm,
    mean_height_nm,
  }
}

// ============================================================================
// Height-Height Correlation Function H(r)
// ============================================================================

///|
/// Result of 1D isotropic Height-Height Correlation Function `H(r) = <[z(x+r) - z(x)]^2>`.
/// For a self-affine rough surface, `H(r) = 2 * sigma^2 * (1 - exp(-(r / xi)^(2 * alpha)))`,
/// where `sigma_nm` is RMS roughness, `xi_nm` is lateral correlation length, and
/// `alpha` is the Hurst roughness exponent (`0 < alpha <= 1`).
#derive(Debug)
pub struct HhcfResult {
  r_nm : Array[Double]
  h_r : Array[Double]
  sigma_nm : Double
  xi_nm : Double
  alpha : Double
}

///|
/// Computes the Height-Height Correlation Function `H(r)` along X and Y lag directions
/// up to `max_lag_px`, and estimates lateral correlation length `xi_nm` and Hurst exponent `alpha`.
pub fn height_height_correlation(
  img : AfmImage,
  max_lag_px~ : Int32 = 40,
) -> HhcfResult raise AfmError {
  if max_lag_px < 1 {
    raise InvalidParameter("max_lag_px must be >= 1, got \{max_lag_px}")
  }
  let dx = img.dx_nm()
  let dy = img.dy_nm()
  // With non-square pixels the same pixel lag means different physical distances along
  // X and Y, so only one direction (the fast-scan X axis when possible) is used.
  let square = (dx - dy).abs() <= 1.0e-9 * (if dx > dy { dx } else { dy })
  let use_x = square || img.nx >= 2
  let use_y = square || !use_x
  let max_dim = if square {
    if img.nx > img.ny {
      img.nx
    } else {
      img.ny
    }
  } else if use_x {
    img.nx
  } else {
    img.ny
  }
  let max_lag = if max_lag_px < max_dim - 1 { max_lag_px } else { max_dim - 1 }
  if max_lag < 1 {
    raise InvalidParameter(
      "image too small to compute height-height correlation",
    )
  }
  let r_nm : Array[Double] = Array::make(max_lag, 0.0)
  let h_r : Array[Double] = Array::make(max_lag, 0.0)
  for lag = 1; lag <= max_lag; lag = lag + 1 {
    let mut sum_sq = 0.0
    let mut count_x = 0
    let mut count_y = 0
    if use_x && lag < img.nx {
      for y = 0; y < img.ny; y = y + 1 {
        let off = y * img.nx
        for x = 0; x < img.nx - lag; x = x + 1 {
          let d = img.z_nm[off + x + lag] - img.z_nm[off + x]
          sum_sq += d * d
        }
      }
      count_x = (img.nx - lag) * img.ny
    }
    if use_y && lag < img.ny {
      for y = 0; y < img.ny - lag; y = y + 1 {
        let off0 = y * img.nx
        let off1 = (y + lag) * img.nx
        for x = 0; x < img.nx; x = x + 1 {
          let d = img.z_nm[off1 + x] - img.z_nm[off0 + x]
          sum_sq += d * d
        }
      }
      count_y = img.nx * (img.ny - lag)
    }
    let total_pairs = count_x + count_y
    let ld = lag.to_double()
    r_nm[lag - 1] = (
        count_x.to_double() * ld * dx + count_y.to_double() * ld * dy
      ) /
      total_pairs.to_double()
    h_r[lag - 1] = sum_sq / total_pairs.to_double()
  }
  let rough = surface_roughness(img)
  let sigma_nm = rough.sq_nm
  let h_sat = 2.0 * sigma_nm * sigma_nm
  if h_sat <= 1.0e-18 {
    return { r_nm, h_r, sigma_nm: 0.0, xi_nm: 0.0, alpha: 0.0, }
  }
  // Estimate correlation length xi where H(r) crosses 2 * sigma^2 * (1 - 1/e)
  let target = h_sat * (1.0 - @math.exp(-1.0))
  let mut xi_nm = r_nm[max_lag - 1]
  let mut found_xi = false
  let mut prev_r = 0.0
  let mut prev_h = 0.0
  for i = 0; i < max_lag; i = i + 1 {
    if h_r[i] >= target {
      let dh = h_r[i] - prev_h
      xi_nm = if dh > 1.0e-18 {
        prev_r + (target - prev_h) / dh * (r_nm[i] - prev_r)
      } else {
        r_nm[i]
      }
      found_xi = true
      break
    }
    prev_r = r_nm[i]
    prev_h = h_r[i]
  }
  // Estimate Hurst exponent alpha from initial small-lag power-law regime:
  // ln(H(r)) ~ C + 2*alpha*ln(r) for r << xi (stop once H(r) reaches 0.5 * h_sat)
  let log_r : Array[Double] = []
  let log_h : Array[Double] = []
  for i = 0; i < max_lag; i = i + 1 {
    if h_r[i] >= 0.5 * h_sat {
      break
    }
    if h_r[i] > 1.0e-18 && r_nm[i] > 0.0 {
      log_r.push(@math.ln(r_nm[i]))
      log_h.push(@math.ln(h_r[i]))
    }
  }
  // Ensure at least 3 small-lag points if surface has very short correlation length
  if log_r.length() < 2 {
    log_r.clear()
    log_h.clear()
    let take = if max_lag < 4 { max_lag } else { 4 }
    for i = 0; i < take; i = i + 1 {
      if h_r[i] > 1.0e-18 && r_nm[i] > 0.0 {
        log_r.push(@math.ln(r_nm[i]))
        log_h.push(@math.ln(h_r[i]))
      }
    }
  }
  let mut alpha = 0.5
  let m = log_r.length()
  if m >= 2 {
    let mut mx = 0.0
    let mut my = 0.0
    for i = 0; i < m; i = i + 1 {
      mx += log_r[i]
      my += log_h[i]
    }
    mx /= m.to_double()
    my /= m.to_double()
    let mut sxx = 0.0
    let mut sxy = 0.0
    for i = 0; i < m; i = i + 1 {
      let dx_l = log_r[i] - mx
      sxx += dx_l * dx_l
      sxy += dx_l * (log_h[i] - my)
    }
    if sxx > 1.0e-18 {
      alpha = clamp_double(0.5 * (sxy / sxx), 0.0, 1.0)
    }
  }
  // If H(r) never reached target within max_lag, extrapolate xi from last valid lag
  if !found_xi && alpha > 0.05 {
    let h_last = h_r[max_lag - 1]
    if h_last > 0.0 && h_last < h_sat {
      let ratio = -@math.ln(1.0 - h_last / h_sat)
      if ratio > 1.0e-12 {
        xi_nm = r_nm[max_lag - 1] / @math.pow(ratio, 0.5 / alpha)
      }
    }
  }
  { r_nm, h_r, sigma_nm, xi_nm, alpha, }
}
