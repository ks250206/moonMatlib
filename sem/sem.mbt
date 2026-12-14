///|
/// Scanning Electron Microscopy (SEM) Image Processing, Particle/Pore Segmentation,
/// Size-Distribution Statistics, and ASTM E112 Heyn Linear Intercept Grain Size Analysis
/// in pure MoonBit.

///|
#derive(Eq, Debug)
pub(all) suberror SemError {
  InvalidImage(String)
  DecodeFailed(String)
  InvalidParameter(String)
}

///|
/// Grayscale Scanning Electron Microscopy image with normalized intensities in `[0.0, 1.0]`
/// stored in row-major order (`y * nx + x`) and calibrated pixel pitch `pixel_size_nm`.
#derive(Debug)
pub struct SemImage {
  nx : Int32
  ny : Int32
  pixel_size_nm : Double
  data : Array[Double]
}

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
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
fn clamp_int(x : Int32, lo : Int32, hi : Int32) -> Int32 {
  if x < lo {
    lo
  } else if x > hi {
    hi
  } else {
    x
  }
}

///|
/// Constructs a validated `SemImage` from pixel dimensions, row-major intensity array,
/// and calibrated `pixel_size_nm` (default `1.0` nm/px).
pub fn SemImage::new(
  nx : Int32,
  ny : Int32,
  data : Array[Double],
  pixel_size_nm~ : Double = 1.0,
) -> SemImage raise SemError {
  if nx <= 0 || ny <= 0 {
    raise InvalidImage("image dimensions must be positive, got \{nx}x\{ny}")
  }
  if !is_finite(pixel_size_nm) || pixel_size_nm <= 0.0 {
    raise InvalidParameter("pixel_size_nm must be positive finite")
  }
  if data.length() != nx * ny {
    raise InvalidImage(
      "data length \{data.length()} does not match nx * ny = \{nx * ny}",
    )
  }
  for v in data {
    if !is_finite(v) {
      raise InvalidImage("image data contains non-finite value")
    }
  }
  { nx, ny, pixel_size_nm, data: data.copy(), }
}

///|
/// Returns the normalized intensity at pixel `(x, y)`.
pub fn SemImage::get(
  self : SemImage,
  x : Int32,
  y : Int32,
) -> Double raise SemError {
  if x < 0 || x >= self.nx || y < 0 || y >= self.ny {
    raise InvalidParameter(
      "pixel coordinates (\{x}, \{y}) out of bounds for \{self.nx}x\{self.ny} image",
    )
  }
  self.data[y * self.nx + x]
}

///|
/// Crops a rectangular region `[x0, x0 + width) x [y0, y0 + height)` from this `SemImage`,
/// preserving the calibrated `pixel_size_nm`.
pub fn SemImage::crop(
  self : SemImage,
  x0 : Int32,
  y0 : Int32,
  width : Int32,
  height : Int32,
) -> SemImage raise SemError {
  if width <= 0 || height <= 0 {
    raise InvalidParameter(
      "crop dimensions must be positive, got \{width}x\{height}",
    )
  }
  if x0 < 0 || y0 < 0 || width > self.nx - x0 || height > self.ny - y0 {
    raise InvalidParameter(
      "crop region (\{x0}, \{y0}, \{width}x\{height}) out of bounds for \{self.nx}x\{self.ny} image",
    )
  }
  let out : Array[Double] = Array::make(width * height, 0.0)
  for y = 0; y < height; y = y + 1 {
    let src_off = (y0 + y) * self.nx + x0
    let dst_off = y * width
    for x = 0; x < width; x = x + 1 {
      out[dst_off + x] = self.data[src_off + x]
    }
  }
  { nx: width, ny: height, pixel_size_nm: self.pixel_size_nm, data: out, }
}

///|
/// Excludes the bottom SEM instrument annotation/data bar occupying `bar_fraction`
/// of the image height (e.g., `0.08` to strip an 8% bottom data bar), returning
/// the cropped micrograph with `pixel_size_nm` preserved.
pub fn SemImage::exclude_bottom_bar(
  self : SemImage,
  bar_fraction : Double,
) -> SemImage raise SemError {
  if !is_finite(bar_fraction) || bar_fraction < 0.0 || bar_fraction >= 1.0 {
    raise InvalidParameter(
      "bar_fraction must be finite and satisfy 0.0 <= bar_fraction < 1.0",
    )
  }
  let bar_rows = (self.ny.to_double() * bar_fraction).round().to_int()
  let keep_rows = self.ny - bar_rows
  if keep_rows <= 0 {
    raise InvalidParameter(
      "bar_fraction \{bar_fraction} leaves no image rows for height \{self.ny}",
    )
  }
  self.crop(0, 0, self.nx, keep_rows)
}

// ============================================================================
// Full-Precision SEM TIFF Decoder (Little-Endian 'II' & Big-Endian 'MM',
// 12-bit-in-16-bit & 16-bit Floating-Point Precision Preservation)
// ============================================================================

///|
fn is_tiff_bytes(bytes : Bytes) -> Bool {
  if bytes.length() < 8 {
    return false
  }
  let is_le = bytes[0] == b'I' &&
    bytes[1] == b'I' &&
    bytes[2] == b'\x2A' &&
    bytes[3] == b'\x00'
  let is_be = bytes[0] == b'M' &&
    bytes[1] == b'M' &&
    bytes[2] == b'\x00' &&
    bytes[3] == b'\x2A'
  is_le || is_be
}

///|
fn tiff_read_u16(
  bytes : Bytes,
  off : Int32,
  is_le : Bool,
) -> Int32 raise SemError {
  if off < 0 || off > bytes.length() - 2 {
    raise DecodeFailed("TIFF: truncated u16 field")
  }
  let b0 = bytes[off].to_int()
  let b1 = bytes[off + 1].to_int()
  if is_le {
    b0 | (b1 << 8)
  } else {
    (b0 << 8) | b1
  }
}

///|
fn tiff_read_u32(
  bytes : Bytes,
  off : Int32,
  is_le : Bool,
) -> UInt32 raise SemError {
  if off < 0 || off > bytes.length() - 4 {
    raise DecodeFailed("TIFF: truncated u32 field")
  }
  let b0 = bytes[off].to_uint()
  let b1 = bytes[off + 1].to_uint()
  let b2 = bytes[off + 2].to_uint()
  let b3 = bytes[off + 3].to_uint()
  if is_le {
    b0 | (b1 << 8) | (b2 << 16) | (b3 << 24)
  } else {
    (b0 << 24) | (b1 << 16) | (b2 << 8) | b3
  }
}

///|
fn tiff_read_u32_int(
  bytes : Bytes,
  off : Int32,
  is_le : Bool,
) -> Int32 raise SemError {
  let u = tiff_read_u32(bytes, off, is_le)
  if u > 0x7FFFFFFFU {
    raise DecodeFailed("TIFF: u32 value exceeds Int32 range")
  }
  u.reinterpret_as_int()
}

///|
fn tiff_resolve_int_values(
  bytes : Bytes,
  typ : Int32,
  count : Int32,
  val_field_off : Int32,
  is_le : Bool,
) -> Array[Int32] raise SemError {
  if count < 0 {
    raise DecodeFailed("TIFF: negative IFD value count")
  }
  let elem_size = match typ {
    1 => 1
    3 => 2
    4 => 4
    _ => raise DecodeFailed("TIFF: unsupported integer IFD type \{typ}")
  }
  let total_bytes = count.to_int64() * elem_size.to_int64()
  let data_off = if total_bytes <= 4L {
    val_field_off
  } else {
    let off = tiff_read_u32_int(bytes, val_field_off, is_le)
    if off < 0 || total_bytes > (bytes.length() - off).to_int64() {
      raise DecodeFailed("TIFF: indirect IFD value out of bounds")
    }
    off
  }
  let vals : Array[Int32] = Array::make(count, 0)
  for i = 0; i < count; i = i + 1 {
    vals[i] = match typ {
      1 => bytes[data_off + i].to_int()
      3 => tiff_read_u16(bytes, data_off + i * 2, is_le)
      _ => tiff_read_u32_int(bytes, data_off + i * 4, is_le)
    }
  }
  vals
}

///|
fn tiff_packbits_decode(
  src : Bytes,
  start : Int32,
  len : Int32,
  expected : Int32,
) -> Array[Byte] raise SemError {
  let out : Array[Byte] = Array(capacity=expected)
  let end = start + len
  let mut p = start
  while p < end && out.length() < expected {
    let hdr = src[p].to_int()
    p += 1
    if hdr <= 127 {
      let run = hdr + 1
      if p + run > end {
        raise DecodeFailed("TIFF PackBits: truncated literal run")
      }
      for _i = 0; _i < run && out.length() < expected; _i = _i + 1 {
        out.push(src[p])
        p += 1
      }
    } else if hdr >= 129 {
      let run = 257 - hdr
      if p >= end {
        raise DecodeFailed("TIFF PackBits: truncated repeat run")
      }
      let b = src[p]
      p += 1
      for _i = 0; _i < run && out.length() < expected; _i = _i + 1 {
        out.push(b)
      }
    }
    // hdr == 128 is PackBits no-op
  }
  out
}

///|
fn tiff_lzw_decode(
  src : Bytes,
  start : Int32,
  len : Int32,
  expected : Int32,
) -> Array[Byte] raise SemError {
  let out : Array[Byte] = Array(capacity=expected)
  let prefix : Array[Int32] = Array::make(4096, -1)
  let suffix : Array[Byte] = Array::make(4096, b'\x00')
  let stack : Array[Byte] = Array::make(4096, b'\x00')
  for i = 0; i < 256; i = i + 1 {
    suffix[i] = i.to_byte()
  }
  let mut next_code = 258
  let mut code_size = 9
  let mut bit_buf : UInt32 = 0U
  let mut bits_in_buf = 0
  let end = start + len
  let mut pos = start
  let read_code = fn(width : Int32) -> Int32 {
    while bits_in_buf < width && pos < end {
      bit_buf = (bit_buf << 8) | src[pos].to_uint()
      bits_in_buf += 8
      pos += 1
    }
    if bits_in_buf < width {
      return 257 // EOI
    }
    bits_in_buf -= width
    let mask = (1U << width) - 1U
    ((bit_buf >> bits_in_buf) & mask).reinterpret_as_int()
  }
  let mut old_code = -1
  let mut first_byte = b'\x00'
  while out.length() < expected {
    let code = read_code(code_size)
    if code == 257 {
      break
    }
    if code == 256 {
      next_code = 258
      code_size = 9
      old_code = -1
      continue
    }
    if old_code < 0 {
      if code >= 256 {
        raise DecodeFailed("TIFF LZW: invalid initial code \{code}")
      }
      let b = code.to_byte()
      out.push(b)
      old_code = code
      first_byte = b
      continue
    }
    let mut sp = 0
    let mut cur = code
    if cur == next_code {
      stack[sp] = first_byte
      sp += 1
      cur = old_code
    } else if cur > next_code {
      raise DecodeFailed("TIFF LZW: out-of-range code \{cur}")
    }
    while cur >= 256 {
      if sp >= 4096 {
        raise DecodeFailed("TIFF LZW: dictionary cycle detected")
      }
      stack[sp] = suffix[cur]
      sp += 1
      cur = prefix[cur]
    }
    first_byte = suffix[cur]
    stack[sp] = first_byte
    sp += 1
    while sp > 0 && out.length() < expected {
      sp -= 1
      out.push(stack[sp])
    }
    if next_code < 4096 {
      prefix[next_code] = old_code
      suffix[next_code] = first_byte
      next_code += 1
      // TIFF LZW uses early-change width bump
      if next_code == 511 || next_code == 1023 || next_code == 2047 {
        code_size += 1
      }
    }
    old_code = code
  }
  out
}

///|
fn decode_sem_tiff(
  bytes : Bytes,
  pixel_size_nm : Double,
  sample_bit_depth : Int32?,
) -> SemImage raise SemError {
  if bytes.length() < 8 {
    raise DecodeFailed("TIFF: file too small for header")
  }
  let is_le = if bytes[0] == b'I' &&
    bytes[1] == b'I' &&
    bytes[2] == b'\x2A' &&
    bytes[3] == b'\x00' {
    true
  } else if bytes[0] == b'M' &&
    bytes[1] == b'M' &&
    bytes[2] == b'\x00' &&
    bytes[3] == b'\x2A' {
    false
  } else {
    raise DecodeFailed("TIFF: invalid byte order or magic header")
  }
  let ifd_off = tiff_read_u32_int(bytes, 4, is_le)
  if ifd_off < 8 || ifd_off > bytes.length() - 2 {
    raise DecodeFailed("TIFF: IFD offset out of bounds")
  }
  let n_entries = tiff_read_u16(bytes, ifd_off, is_le)
  let entries_start = ifd_off + 2
  if entries_start.to_int64() + n_entries.to_int64() * 12L >
    bytes.length().to_int64() {
    raise DecodeFailed("TIFF: truncated IFD entries")
  }

  let mut width = 0
  let mut height = 0
  let mut bits_arr : Array[Int32] = [1]
  let mut compression = 1
  let mut photometric = 1
  let mut samples_per_pixel = 1
  let mut rows_per_strip = 0
  let mut planar_config = 1
  let mut predictor = 1
  let mut sample_format = 1
  let mut strip_offsets : Array[Int32] = []
  let mut strip_byte_counts : Array[Int32] = []
  let mut color_map : Array[Int32] = []

  for i = 0; i < n_entries; i = i + 1 {
    let e_off = entries_start + i * 12
    let tag = tiff_read_u16(bytes, e_off, is_le)
    let typ = tiff_read_u16(bytes, e_off + 2, is_le)
    let cnt = tiff_read_u32_int(bytes, e_off + 4, is_le)
    let val_off = e_off + 8
    match tag {
      256 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          width = v[0]
        }
      }
      257 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          height = v[0]
        }
      }
      258 => bits_arr = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
      259 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          compression = v[0]
        }
      }
      262 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          photometric = v[0]
        }
      }
      273 =>
        strip_offsets = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
      277 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          samples_per_pixel = v[0]
        }
      }
      278 =>
        // RowsPerStrip may legally be 2^32-1 ("all rows in one strip", the TIFF 6.0
        // default); treat any value beyond Int32 range as a single strip.
        if typ == 4 && cnt == 1 {
          let u = tiff_read_u32(bytes, val_off, is_le)
          rows_per_strip = if u > 0x7FFFFFFFU {
            0
          } else {
            u.reinterpret_as_int()
          }
        } else {
          let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
          if v.length() > 0 {
            rows_per_strip = v[0]
          }
        }
      279 =>
        strip_byte_counts = tiff_resolve_int_values(
          bytes, typ, cnt, val_off, is_le,
        )
      284 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          planar_config = v[0]
        }
      }
      317 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          predictor = v[0]
        }
      }
      320 =>
        color_map = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
      339 => {
        let v = tiff_resolve_int_values(bytes, typ, cnt, val_off, is_le)
        if v.length() > 0 {
          sample_format = v[0]
        }
      }
      _ => () // Safely ignore vendor/SEM metadata tags (FEI, Zeiss, JEOL, EXIF, etc.)
    }
  }

  if width <= 0 || height <= 0 {
    raise InvalidImage("TIFF: non-positive dimensions \{width}x\{height}")
  }
  if bits_arr.length() == 0 {
    raise DecodeFailed("TIFF: missing BitsPerSample")
  }
  let bits = bits_arr[0]
  for b in bits_arr {
    if b != bits {
      raise DecodeFailed("TIFF: non-uniform BitsPerSample unsupported")
    }
  }
  if bits != 1 && bits != 2 && bits != 4 && bits != 8 && bits != 16 {
    raise DecodeFailed("TIFF: unsupported BitsPerSample \{bits}")
  }
  if planar_config != 1 {
    raise DecodeFailed("TIFF: only chunky PlanarConfiguration (1) supported")
  }
  if sample_format != 1 {
    raise DecodeFailed(
      "TIFF: only unsigned integer SampleFormat (1) supported, got \{sample_format}",
    )
  }
  if predictor != 1 && predictor != 2 {
    raise DecodeFailed("TIFF: unsupported Predictor \{predictor}")
  }
  match photometric {
    0 | 1 =>
      if samples_per_pixel != 1 && samples_per_pixel != 2 {
        raise DecodeFailed(
          "TIFF: grayscale requires SamplesPerPixel 1 or 2, got \{samples_per_pixel}",
        )
      }
    2 =>
      if samples_per_pixel != 3 && samples_per_pixel != 4 {
        raise DecodeFailed(
          "TIFF: RGB requires SamplesPerPixel 3 or 4, got \{samples_per_pixel}",
        )
      }
    3 =>
      if samples_per_pixel != 1 {
        raise DecodeFailed("TIFF: palette requires SamplesPerPixel 1")
      }
    _ =>
      raise DecodeFailed(
        "TIFF: unsupported PhotometricInterpretation \{photometric}",
      )
  }

  // Fallback for Deflate-compressed 8-bit little-endian TIFFs via moonbit_image
  if (compression == 8 || compression == 32946) && is_le && bits == 8 {
    return decode_via_moonbit_image(bytes, pixel_size_nm)
  }
  if compression != 1 && compression != 5 && compression != 32773 {
    raise DecodeFailed("TIFF: unsupported compression \{compression}")
  }
  if strip_offsets.length() == 0 {
    raise DecodeFailed("TIFF: missing StripOffsets")
  }
  let row_bytes = (width * samples_per_pixel * bits + 7) / 8
  let rps = if rows_per_strip <= 0 || rows_per_strip > height {
    height
  } else {
    rows_per_strip
  }
  if strip_byte_counts.length() == 0 &&
    compression == 1 &&
    strip_offsets.length() == 1 {
    strip_byte_counts = [row_bytes * height]
  }
  if strip_byte_counts.length() != strip_offsets.length() {
    raise DecodeFailed("TIFF: StripOffsets and StripByteCounts length mismatch")
  }

  let raw : Array[Byte] = Array(capacity=row_bytes * height)
  for s = 0; s < strip_offsets.length(); s = s + 1 {
    let off = strip_offsets[s]
    let cnt = strip_byte_counts[s]
    if off < 0 ||
      cnt < 0 ||
      off.to_int64() + cnt.to_int64() > bytes.length().to_int64() {
      raise DecodeFailed("TIFF: strip \{s} out of file bounds")
    }
    let rows_in_strip = if (s + 1) * rps > height {
      height - s * rps
    } else {
      rps
    }
    if rows_in_strip <= 0 {
      continue
    }
    let expected = rows_in_strip * row_bytes
    let strip_bytes : Array[Byte] = match compression {
      1 => {
        if cnt < expected {
          raise DecodeFailed("TIFF: uncompressed strip \{s} truncated")
        }
        Array::makei(expected, fn(i) { bytes[off + i] })
      }
      32773 => tiff_packbits_decode(bytes, off, cnt, expected)
      5 => tiff_lzw_decode(bytes, off, cnt, expected)
      _ => raise DecodeFailed("TIFF: unsupported compression \{compression}")
    }
    if strip_bytes.length() < expected {
      raise DecodeFailed("TIFF: decompressed strip \{s} shorter than expected")
    }
    for i = 0; i < expected; i = i + 1 {
      raw.push(strip_bytes[i])
    }
  }
  if raw.length() < row_bytes * height {
    raise DecodeFailed("TIFF: strips cover fewer rows than ImageLength")
  }

  // Undo 8-bit horizontal differencing predictor in-place on raw bytes
  if predictor == 2 && bits == 8 {
    for y = 0; y < height; y = y + 1 {
      let row_off = y * row_bytes
      for x = 1; x < width; x = x + 1 {
        let cur_px = row_off + x * samples_per_pixel
        let prev_px = row_off + (x - 1) * samples_per_pixel
        for c = 0; c < samples_per_pixel; c = c + 1 {
          raw[cur_px + c] = ((
            raw[cur_px + c].to_int() + raw[prev_px + c].to_int()
          ) &
          0xFF).to_byte()
        }
      }
    }
  }

  let total = width * height
  let data : Array[Double] = Array::make(total, 0.0)
  if bits == 16 {
    // Decode all 16-bit samples in file endianness with full floating-point precision
    let total_samples = total * samples_per_pixel
    let sbuf : Array[Int32] = Array::make(total_samples, 0)
    for i = 0; i < total_samples; i = i + 1 {
      let b0 = raw[i * 2].to_int()
      let b1 = raw[i * 2 + 1].to_int()
      sbuf[i] = if is_le { b0 | (b1 << 8) } else { (b0 << 8) | b1 }
    }
    // Undo 16-bit horizontal differencing predictor per row
    if predictor == 2 {
      for y = 0; y < height; y = y + 1 {
        let row_off = y * width * samples_per_pixel
        for x = 1; x < width; x = x + 1 {
          let cur_px = row_off + x * samples_per_pixel
          let prev_px = row_off + (x - 1) * samples_per_pixel
          for c = 0; c < samples_per_pixel; c = c + 1 {
            sbuf[cur_px + c] = (sbuf[cur_px + c] + sbuf[prev_px + c]) & 0xFFFF
          }
        }
      }
    }
    // Normalize 16-bit samples using the declared sample range (65535.0 by default)
    // or an explicit detector bit depth (e.g., `sample_bit_depth=Some(12)` -> 4095.0),
    // ensuring continuous, reproducible intensity calibration without 8-bit truncation.
    let denom = match sample_bit_depth {
      Some(d) =>
        if d < 1 || d > 16 {
          raise InvalidParameter(
            "sample_bit_depth must be between 1 and 16, got \{d}",
          )
        } else {
          ((1 << d) - 1).to_double()
        }
      None => 65535.0
    }
    let inv_denom = 1.0 / denom
    if photometric == 2 {
      for i = 0; i < total; i = i + 1 {
        let base = i * samples_per_pixel
        let r = sbuf[base].to_double() * inv_denom
        let g = sbuf[base + 1].to_double() * inv_denom
        let b = sbuf[base + 2].to_double() * inv_denom
        data[i] = clamp_double(0.299 * r + 0.587 * g + 0.114 * b, 0.0, 1.0)
      }
    } else {
      for i = 0; i < total; i = i + 1 {
        let norm = clamp_double(
          sbuf[i * samples_per_pixel].to_double() * inv_denom,
          0.0,
          1.0,
        )
        data[i] = if photometric == 0 { 1.0 - norm } else { norm }
      }
    }
  } else if bits == 8 {
    let inv255 = 1.0 / 255.0
    if photometric == 0 || photometric == 1 {
      for i = 0; i < total; i = i + 1 {
        let norm = raw[i * samples_per_pixel].to_int().to_double() * inv255
        data[i] = if photometric == 0 { 1.0 - norm } else { norm }
      }
    } else if photometric == 2 {
      for i = 0; i < total; i = i + 1 {
        let base = i * samples_per_pixel
        let r = raw[base].to_int().to_double()
        let g = raw[base + 1].to_int().to_double()
        let b = raw[base + 2].to_int().to_double()
        data[i] = (0.299 * r + 0.587 * g + 0.114 * b) * inv255
      }
    } else {
      // Palette (photometric == 3)
      let n_col = 1 << bits
      if color_map.length() < n_col * 3 {
        raise DecodeFailed("TIFF: ColorMap missing or too short")
      }
      let mut cmap_max = 0
      for v in color_map {
        if v > cmap_max {
          cmap_max = v
        }
      }
      let inv_cm = if cmap_max <= 255 { 1.0 / 255.0 } else { 1.0 / 65535.0 }
      for i = 0; i < total; i = i + 1 {
        let idx = raw[i].to_int()
        let r = color_map[idx].to_double() * inv_cm
        let g = color_map[n_col + idx].to_double() * inv_cm
        let b = color_map[2 * n_col + idx].to_double() * inv_cm
        data[i] = clamp_double(0.299 * r + 0.587 * g + 0.114 * b, 0.0, 1.0)
      }
    }
  } else {
    // Sub-byte packed (1, 2, or 4 bits per sample, MSB-first per TIFF 6.0 FillOrder=1)
    let mask = (1 << bits) - 1
    let inv_max = 1.0 / mask.to_double()
    let n_col = 1 << bits
    let mut inv_cm = 1.0 / 65535.0
    if photometric == 3 {
      if color_map.length() < n_col * 3 {
        raise DecodeFailed("TIFF: ColorMap missing or too short")
      }
      let mut cmap_max = 0
      for v in color_map {
        if v > cmap_max {
          cmap_max = v
        }
      }
      if cmap_max <= 255 {
        inv_cm = 1.0 / 255.0
      }
    }
    for y = 0; y < height; y = y + 1 {
      let r_off = y * row_bytes
      for x = 0; x < width; x = x + 1 {
        let bit_pos = x * bits
        let byte_idx = r_off + bit_pos / 8
        let shift = 8 - bits - bit_pos % 8
        let v = (raw[byte_idx].to_int() >> shift) & mask
        if photometric == 3 {
          let r = color_map[v].to_double() * inv_cm
          let g = color_map[n_col + v].to_double() * inv_cm
          let b = color_map[2 * n_col + v].to_double() * inv_cm
          data[y * width + x] = clamp_double(
            0.299 * r + 0.587 * g + 0.114 * b,
            0.0,
            1.0,
          )
        } else {
          let norm = v.to_double() * inv_max
          data[y * width + x] = if photometric == 0 { 1.0 - norm } else { norm }
        }
      }
    }
  }
  { nx: width, ny: height, pixel_size_nm, data, }
}

///|
fn decode_via_moonbit_image(
  bytes : Bytes,
  pixel_size_nm : Double,
) -> SemImage raise SemError {
  let decoded = @img.decode(bytes) catch {
    _ => raise DecodeFailed("failed to decode SEM image bytes")
  }
  let nx = decoded.width
  let ny = decoded.height
  if nx <= 0 || ny <= 0 {
    raise InvalidImage("decoded image has non-positive dimensions \{nx}x\{ny}")
  }
  let total = nx * ny
  let data : Array[Double] = Array::make(total, 0.0)
  let inv255 = 1.0 / 255.0
  match decoded.format {
    @img.PixelFormat::Gray8 =>
      for i = 0; i < total; i = i + 1 {
        data[i] = decoded.data[i].to_int().to_double() * inv255
      }
    @img.PixelFormat::GrayA8 =>
      for i = 0; i < total; i = i + 1 {
        data[i] = decoded.data[i * 2].to_int().to_double() * inv255
      }
    @img.PixelFormat::RGB8 =>
      for i = 0; i < total; i = i + 1 {
        let base = i * 3
        let r = decoded.data[base].to_int().to_double()
        let g = decoded.data[base + 1].to_int().to_double()
        let b = decoded.data[base + 2].to_int().to_double()
        data[i] = (0.299 * r + 0.587 * g + 0.114 * b) * inv255
      }
    @img.PixelFormat::RGBA8 =>
      for i = 0; i < total; i = i + 1 {
        let base = i * 4
        let r = decoded.data[base].to_int().to_double()
        let g = decoded.data[base + 1].to_int().to_double()
        let b = decoded.data[base + 2].to_int().to_double()
        data[i] = (0.299 * r + 0.587 * g + 0.114 * b) * inv255
      }
  }
  { nx, ny, pixel_size_nm, data, }
}

///|
/// Decodes an encoded TIFF (little-endian `II` or big-endian `MM`, 1/2/4/8/16-bit,
/// preserving full floating-point precision in `Double`), PNG, JPEG, BMP, GIF, QOI, or TGA
/// byte buffer into a normalized `[0.0, 1.0]` grayscale `SemImage`.
///
/// For 16-bit TIFF containers carrying sub-16-bit detector counts (e.g., 12-bit SEM data
/// in `0..4095`), pass `sample_bit_depth=12` to normalize by `4095.0`; otherwise the
/// declared 16-bit full range (`65535.0`) is used for continuous intensity calibration.
pub fn SemImage::from_image_bytes(
  bytes : Bytes,
  pixel_size_nm~ : Double = 1.0,
  sample_bit_depth? : Int32,
) -> SemImage raise SemError {
  if !is_finite(pixel_size_nm) || pixel_size_nm <= 0.0 {
    raise InvalidParameter("pixel_size_nm must be positive finite")
  }
  if is_tiff_bytes(bytes) {
    return decode_sem_tiff(bytes, pixel_size_nm, sample_bit_depth)
  }
  decode_via_moonbit_image(bytes, pixel_size_nm)
}

///|
/// Encodes a `SemImage` into an 8-bit grayscale PNG byte buffer via `riantr/moonbit_image`.
pub fn SemImage::to_png_bytes(self : SemImage) -> Bytes raise SemError {
  let total = self.nx * self.ny
  let raw : Array[Byte] = Array::make(total, b'\x00')
  for i = 0; i < total; i = i + 1 {
    let clamped = clamp_double(self.data[i], 0.0, 1.0)
    let v = clamp_int((clamped * 255.0 + 0.5).floor().to_int(), 0, 255)
    raw[i] = v.to_byte()
  }
  let img = @img.Image::new(
    self.nx,
    self.ny,
    @img.PixelFormat::Gray8,
    Bytes::from_array(raw),
  )
  @img.encode(img, @img.ImageFormat::PNG) catch {
    _ => raise DecodeFailed("failed to encode SEM image to PNG")
  }
}

// ============================================================================
// Filters & Edge Detection
// ============================================================================

///|
/// Separable 2D Gaussian smoothing filter with standard deviation `sigma_px` (pixels).
pub fn gaussian_blur(
  img : SemImage,
  sigma_px~ : Double = 1.0,
) -> SemImage raise SemError {
  if !is_finite(sigma_px) || sigma_px < 0.0 {
    raise InvalidParameter("sigma_px must be non-negative finite")
  }
  if sigma_px == 0.0 {
    return {
      nx: img.nx,
      ny: img.ny,
      pixel_size_nm: img.pixel_size_nm,
      data: img.data.copy(),
    }
  }
  let raw_rad = (3.0 * sigma_px).ceil().to_int()
  let radius = if raw_rad < 1 { 1 } else { raw_rad }
  let klen = 2 * radius + 1
  let kernel : Array[Double] = Array::make(klen, 0.0)
  let inv_2s2 = 0.5 / (sigma_px * sigma_px)
  let mut ksum = 0.0
  for i = -radius; i <= radius; i = i + 1 {
    let w = @math.exp(-(i * i).to_double() * inv_2s2)
    kernel[i + radius] = w
    ksum += w
  }
  for i = 0; i < klen; i = i + 1 {
    kernel[i] /= ksum
  }
  let total = img.nx * img.ny
  let tmp : Array[Double] = Array::make(total, 0.0)
  // Horizontal pass
  for y = 0; y < img.ny; y = y + 1 {
    let off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let mut acc = 0.0
      for k = -radius; k <= radius; k = k + 1 {
        let sx = clamp_int(x + k, 0, img.nx - 1)
        acc += img.data[off + sx] * kernel[k + radius]
      }
      tmp[off + x] = acc
    }
  }
  // Vertical pass
  let out : Array[Double] = Array::make(total, 0.0)
  for y = 0; y < img.ny; y = y + 1 {
    let off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let mut acc = 0.0
      for k = -radius; k <= radius; k = k + 1 {
        let sy = clamp_int(y + k, 0, img.ny - 1)
        acc += tmp[sy * img.nx + x] * kernel[k + radius]
      }
      out[off + x] = acc
    }
  }
  { nx: img.nx, ny: img.ny, pixel_size_nm: img.pixel_size_nm, data: out, }
}

///|
/// Square-window 2D median filter of half-width `radius` (`(2*radius + 1) x (2*radius + 1)`).
pub fn median_filter(
  img : SemImage,
  radius~ : Int32 = 1,
) -> SemImage raise SemError {
  if radius < 0 {
    raise InvalidParameter("radius must be >= 0, got \{radius}")
  }
  if radius == 0 {
    return {
      nx: img.nx,
      ny: img.ny,
      pixel_size_nm: img.pixel_size_nm,
      data: img.data.copy(),
    }
  }
  let side = 2 * radius + 1
  let win_size = side * side
  let buf : Array[Double] = Array::make(win_size, 0.0)
  let out : Array[Double] = Array::make(img.nx * img.ny, 0.0)
  for y = 0; y < img.ny; y = y + 1 {
    let off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let mut idx = 0
      for dy = -radius; dy <= radius; dy = dy + 1 {
        let sy = clamp_int(y + dy, 0, img.ny - 1)
        let soff = sy * img.nx
        for dx = -radius; dx <= radius; dx = dx + 1 {
          let sx = clamp_int(x + dx, 0, img.nx - 1)
          buf[idx] = img.data[soff + sx]
          idx += 1
        }
      }
      buf.sort()
      out[off + x] = buf[win_size / 2]
    }
  }
  { nx: img.nx, ny: img.ny, pixel_size_nm: img.pixel_size_nm, data: out, }
}

///|
fn percentile_sorted(sorted : Array[Double], pct : Double) -> Double {
  let n = sorted.length()
  if n == 0 {
    return 0.0
  }
  if n == 1 {
    return sorted[0]
  }
  let pos = clamp_double(pct, 0.0, 100.0) / 100.0 * (n - 1).to_double()
  let lo = pos.floor().to_int()
  let hi = if lo + 1 < n { lo + 1 } else { lo }
  let frac = pos - lo.to_double()
  sorted[lo] + frac * (sorted[hi] - sorted[lo])
}

///|
/// Linearly stretches image contrast so the `low_pct` percentile maps to `0.0`
/// and the `high_pct` percentile maps to `1.0`, clipping outliers.
pub fn percentile_contrast(
  img : SemImage,
  low_pct~ : Double = 1.0,
  high_pct~ : Double = 99.0,
) -> SemImage raise SemError {
  if !is_finite(low_pct) ||
    !is_finite(high_pct) ||
    low_pct < 0.0 ||
    high_pct > 100.0 ||
    low_pct >= high_pct {
    raise InvalidParameter(
      "percentiles must satisfy 0 <= low_pct < high_pct <= 100",
    )
  }
  let sorted = img.data.copy()
  sorted.sort()
  let lo_val = percentile_sorted(sorted, low_pct)
  let hi_val = percentile_sorted(sorted, high_pct)
  let span = hi_val - lo_val
  let out : Array[Double] = Array::make(img.data.length(), 0.0)
  if span > 1.0e-15 {
    let inv = 1.0 / span
    for i = 0; i < img.data.length(); i = i + 1 {
      out[i] = clamp_double((img.data[i] - lo_val) * inv, 0.0, 1.0)
    }
  }
  { nx: img.nx, ny: img.ny, pixel_size_nm: img.pixel_size_nm, data: out, }
}

///|
/// Computes normalized Sobel edge gradient magnitude in `[0.0, 1.0]` using standard
/// 3x3 horizontal and vertical Sobel operators.
pub fn sobel_edges(img : SemImage) -> SemImage {
  let out : Array[Double] = Array::make(img.nx * img.ny, 0.0)
  let sample = fn(x : Int32, y : Int32) -> Double {
    let cx = clamp_int(x, 0, img.nx - 1)
    let cy = clamp_int(y, 0, img.ny - 1)
    img.data[cy * img.nx + cx]
  }
  for y = 0; y < img.ny; y = y + 1 {
    let off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let p00 = sample(x - 1, y - 1)
      let p10 = sample(x, y - 1)
      let p20 = sample(x + 1, y - 1)
      let p01 = sample(x - 1, y)
      let p21 = sample(x + 1, y)
      let p02 = sample(x - 1, y + 1)
      let p12 = sample(x, y + 1)
      let p22 = sample(x + 1, y + 1)
      let gx = -p00 + p20 - 2.0 * p01 + 2.0 * p21 - p02 + p22
      let gy = -p00 - 2.0 * p10 - p20 + p02 + 2.0 * p12 + p22
      out[off + x] = clamp_double((gx * gx + gy * gy).sqrt() * 0.25, 0.0, 1.0)
    }
  }
  { nx: img.nx, ny: img.ny, pixel_size_nm: img.pixel_size_nm, data: out, }
}

// ============================================================================
// Thresholding & Binary Morphology
// ============================================================================

///|
/// 2D row-major binary segmentation mask (`true` = foreground particle/boundary).
#derive(Debug)
pub struct BinaryMask {
  nx : Int32
  ny : Int32
  data : Array[Bool]
}

///|
/// Constructs a validated `BinaryMask`.
pub fn BinaryMask::new(
  nx : Int32,
  ny : Int32,
  data : Array[Bool],
) -> BinaryMask raise SemError {
  if nx <= 0 || ny <= 0 {
    raise InvalidImage("mask dimensions must be positive, got \{nx}x\{ny}")
  }
  if data.length() != nx * ny {
    raise InvalidImage(
      "mask length \{data.length()} does not match nx * ny = \{nx * ny}",
    )
  }
  { nx, ny, data: data.copy(), }
}

///|
/// Returns the boolean mask value at `(x, y)`.
pub fn BinaryMask::get(
  self : BinaryMask,
  x : Int32,
  y : Int32,
) -> Bool raise SemError {
  if x < 0 || x >= self.nx || y < 0 || y >= self.ny {
    raise InvalidParameter(
      "mask coordinates (\{x}, \{y}) out of bounds for \{self.nx}x\{self.ny} mask",
    )
  }
  self.data[y * self.nx + x]
}

///|
/// Computes the optimal Otsu inter-class variance threshold over a 256-bin histogram,
/// averaging tied argmax bins to center the threshold cleanly in bimodal valleys.
pub fn otsu_threshold(img : SemImage) -> Double {
  let n = img.data.length()
  if n == 0 {
    return 0.5
  }
  let mut v_min = img.data[0]
  let mut v_max = img.data[0]
  for v in img.data {
    if v < v_min {
      v_min = v
    }
    if v > v_max {
      v_max = v
    }
  }
  let span = v_max - v_min
  if span <= 1.0e-12 {
    // Uniform image: no foreground (threshold_binary uses `>=`).
    return v_max + 1.0
  }
  let bins = 256
  let hist : Array[Int32] = Array::make(bins, 0)
  for v in img.data {
    let mut b = ((v - v_min) / span * (bins - 1).to_double()).round().to_int()
    b = clamp_int(b, 0, bins - 1)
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
  v_min + best_bin / (bins - 1).to_double() * span
}

///|
/// Applies a global threshold to produce a `BinaryMask`.
/// Foreground is `intensity >= thresh` when `invert = false`, or `intensity < thresh` when `invert = true`.
pub fn threshold_binary(
  img : SemImage,
  thresh : Double,
  invert~ : Bool = false,
) -> BinaryMask {
  let out : Array[Bool] = Array::makei(img.data.length(), fn(i) {
    if invert {
      img.data[i] < thresh
    } else {
      img.data[i] >= thresh
    }
  })
  { nx: img.nx, ny: img.ny, data: out, }
}

///|
/// Local mean adaptive thresholding using an O(N) 2D summed-area table (integral image).
/// Foreground is `I > local_mean + offset` (`invert = false`) or `I < local_mean - offset` (`invert = true`).
pub fn adaptive_threshold(
  img : SemImage,
  window_radius~ : Int32 = 7,
  offset~ : Double = 0.02,
  invert~ : Bool = false,
) -> BinaryMask raise SemError {
  if window_radius < 1 {
    raise InvalidParameter("window_radius must be >= 1, got \{window_radius}")
  }
  if !is_finite(offset) {
    raise InvalidParameter("offset must be finite")
  }
  let stride = img.nx + 1
  let sat : Array[Double] = Array::make((img.ny + 1) * stride, 0.0)
  for y = 0; y < img.ny; y = y + 1 {
    let mut row_acc = 0.0
    let src_off = y * img.nx
    let dst_off = (y + 1) * stride
    let prev_off = y * stride
    for x = 0; x < img.nx; x = x + 1 {
      row_acc += img.data[src_off + x]
      sat[dst_off + x + 1] = sat[prev_off + x + 1] + row_acc
    }
  }
  let out : Array[Bool] = Array::make(img.nx * img.ny, false)
  for y = 0; y < img.ny; y = y + 1 {
    let y0 = clamp_int(y - window_radius, 0, img.ny - 1)
    let y1 = clamp_int(y + window_radius, 0, img.ny - 1)
    let off = y * img.nx
    for x = 0; x < img.nx; x = x + 1 {
      let x0 = clamp_int(x - window_radius, 0, img.nx - 1)
      let x1 = clamp_int(x + window_radius, 0, img.nx - 1)
      let area = ((x1 - x0 + 1) * (y1 - y0 + 1)).to_double()
      let box_sum = sat[(y1 + 1) * stride + (x1 + 1)] -
        sat[y0 * stride + (x1 + 1)] -
        sat[(y1 + 1) * stride + x0] +
        sat[y0 * stride + x0]
      let mean = box_sum / area
      let v = img.data[off + x]
      out[off + x] = if invert { v < mean - offset } else { v > mean + offset }
    }
  }
  { nx: img.nx, ny: img.ny, data: out, }
}

///|
fn disk_offsets(radius : Int32) -> Array[(Int32, Int32)] {
  let offs : Array[(Int32, Int32)] = []
  let r2 = radius * radius
  for dy = -radius; dy <= radius; dy = dy + 1 {
    for dx = -radius; dx <= radius; dx = dx + 1 {
      if dx * dx + dy * dy <= r2 {
        offs.push((dx, dy))
      }
    }
  }
  offs
}

///|
/// Binary morphological erosion using an isotropic disk structuring element of radius `radius`.
pub fn erode(
  mask : BinaryMask,
  radius~ : Int32 = 1,
) -> BinaryMask raise SemError {
  if radius < 0 {
    raise InvalidParameter("radius must be >= 0, got \{radius}")
  }
  if radius == 0 {
    return { nx: mask.nx, ny: mask.ny, data: mask.data.copy(), }
  }
  let offs = disk_offsets(radius)
  let out : Array[Bool] = Array::make(mask.nx * mask.ny, false)
  for y = 0; y < mask.ny; y = y + 1 {
    let off = y * mask.nx
    for x = 0; x < mask.nx; x = x + 1 {
      let mut all_true = true
      for d in offs {
        let sx = clamp_int(x + d.0, 0, mask.nx - 1)
        let sy = clamp_int(y + d.1, 0, mask.ny - 1)
        if !mask.data[sy * mask.nx + sx] {
          all_true = false
          break
        }
      }
      out[off + x] = all_true
    }
  }
  { nx: mask.nx, ny: mask.ny, data: out, }
}

///|
/// Binary morphological dilation using an isotropic disk structuring element of radius `radius`.
pub fn dilate(
  mask : BinaryMask,
  radius~ : Int32 = 1,
) -> BinaryMask raise SemError {
  if radius < 0 {
    raise InvalidParameter("radius must be >= 0, got \{radius}")
  }
  if radius == 0 {
    return { nx: mask.nx, ny: mask.ny, data: mask.data.copy(), }
  }
  let offs = disk_offsets(radius)
  let out : Array[Bool] = Array::make(mask.nx * mask.ny, false)
  for y = 0; y < mask.ny; y = y + 1 {
    let off = y * mask.nx
    for x = 0; x < mask.nx; x = x + 1 {
      let mut any_true = false
      for d in offs {
        let sx = x + d.0
        let sy = y + d.1
        if sx >= 0 && sx < mask.nx && sy >= 0 && sy < mask.ny {
          if mask.data[sy * mask.nx + sx] {
            any_true = true
            break
          }
        }
      }
      out[off + x] = any_true
    }
  }
  { nx: mask.nx, ny: mask.ny, data: out, }
}

///|
/// Morphological opening (`erode` followed by `dilate`) to remove isolated noise specks.
pub fn morph_open(
  mask : BinaryMask,
  radius~ : Int32 = 1,
) -> BinaryMask raise SemError {
  dilate(erode(mask, radius~), radius~)
}

///|
/// Morphological closing (`dilate` followed by `erode`) to bridge narrow gaps and pinholes.
pub fn morph_close(
  mask : BinaryMask,
  radius~ : Int32 = 1,
) -> BinaryMask raise SemError {
  erode(dilate(mask, radius~), radius~)
}

///|
/// Fills interior background holes completely enclosed by foreground pixels using
/// border-seeded 4-connected BFS flood fill.
pub fn fill_holes(mask : BinaryMask) -> BinaryMask {
  let n = mask.nx * mask.ny
  let ext_bg : Array[Bool] = Array::make(n, false)
  let qx : Array[Int32] = []
  let qy : Array[Int32] = []
  let push_bg = fn(x : Int32, y : Int32) -> Unit {
    let idx = y * mask.nx + x
    if !mask.data[idx] && !ext_bg[idx] {
      ext_bg[idx] = true
      qx.push(x)
      qy.push(y)
    }
  }
  for x = 0; x < mask.nx; x = x + 1 {
    push_bg(x, 0)
    push_bg(x, mask.ny - 1)
  }
  for y = 1; y < mask.ny - 1; y = y + 1 {
    push_bg(0, y)
    push_bg(mask.nx - 1, y)
  }
  let mut head = 0
  while head < qx.length() {
    let cx = qx[head]
    let cy = qy[head]
    head += 1
    if cx > 0 {
      push_bg(cx - 1, cy)
    }
    if cx + 1 < mask.nx {
      push_bg(cx + 1, cy)
    }
    if cy > 0 {
      push_bg(cx, cy - 1)
    }
    if cy + 1 < mask.ny {
      push_bg(cx, cy + 1)
    }
  }
  let out : Array[Bool] = Array::makei(n, fn(i) { !ext_bg[i] })
  { nx: mask.nx, ny: mask.ny, data: out, }
}

// ============================================================================
// Particle / Pore Analysis
// ============================================================================

///|
/// Geometric and morphological descriptor of a single segmented SEM particle or pore.
#derive(Debug)
pub struct SemParticle {
  id : Int32
  pixel_count : Int32
  area_nm2 : Double
  perimeter_nm : Double
  equiv_diameter_nm : Double
  centroid_x_px : Double
  centroid_y_px : Double
  major_axis_nm : Double
  minor_axis_nm : Double
  aspect_ratio : Double
  orientation_deg : Double
  circularity : Double
}

///|
/// Particle equivalent-diameter histogram with fitted log-normal probability density overlay.
#derive(Debug)
pub struct SizeHistogram {
  bin_centers_nm : Array[Double]
  counts : Array[Int32]
  lognorm_pdf : Array[Double]
}

///|
/// Population-level particle/pore size statistics and fitted log-normal distribution.
#derive(Debug)
pub struct SemParticleStats {
  particles : Array[SemParticle]
  count : Int32
  area_fraction_pct : Double
  mean_diameter_nm : Double
  std_diameter_nm : Double
  d10_nm : Double
  d50_nm : Double
  d90_nm : Double
  lognorm_mu : Double
  lognorm_sigma : Double
  histogram : SizeHistogram
}

///|
/// Labels 4-connected particles/pores in `mask`, computes Cauchy-Crofton 4-direction
/// Euclidean perimeters, second-moment ellipse axes, circularity, D10/D50/D90 quantiles,
/// log-normal distribution parameters, and a binned size histogram.
pub fn analyze_particles(
  mask : BinaryMask,
  pixel_size_nm : Double,
  min_pixels~ : Int32 = 4,
  exclude_border~ : Bool = true,
  num_bins~ : Int32 = 12,
) -> SemParticleStats raise SemError {
  if !is_finite(pixel_size_nm) || pixel_size_nm <= 0.0 {
    raise InvalidParameter("pixel_size_nm must be positive finite")
  }
  if min_pixels < 1 {
    raise InvalidParameter("min_pixels must be >= 1, got \{min_pixels}")
  }
  if num_bins < 1 {
    raise InvalidParameter("num_bins must be >= 1, got \{num_bins}")
  }
  let n_total = mask.nx * mask.ny
  let labels : Array[Int32] = Array::make(n_total, 0)
  let px_area = pixel_size_nm * pixel_size_nm
  let particles : Array[SemParticle] = []
  let comp_x : Array[Int32] = []
  let comp_y : Array[Int32] = []
  let mut raw_label = 0
  let mut next_id = 1
  let mut total_particle_px = 0
  let inv_sqrt2 = 1.0 / 2.0.sqrt()
  let rad_to_deg = 180.0 / @math.PI

  for sy = 0; sy < mask.ny; sy = sy + 1 {
    for sx = 0; sx < mask.nx; sx = sx + 1 {
      let s_idx = sy * mask.nx + sx
      if !mask.data[s_idx] || labels[s_idx] != 0 {
        continue
      }
      raw_label += 1
      labels[s_idx] = raw_label
      comp_x.clear()
      comp_y.clear()
      comp_x.push(sx)
      comp_y.push(sy)
      let mut head = 0
      let mut touches_border = false
      while head < comp_x.length() {
        let cx = comp_x[head]
        let cy = comp_y[head]
        head += 1
        if cx == 0 || cx == mask.nx - 1 || cy == 0 || cy == mask.ny - 1 {
          touches_border = true
        }
        let c_idx = cy * mask.nx + cx
        if cx > 0 {
          let ni = c_idx - 1
          if mask.data[ni] && labels[ni] == 0 {
            labels[ni] = raw_label
            comp_x.push(cx - 1)
            comp_y.push(cy)
          }
        }
        if cx + 1 < mask.nx {
          let ni = c_idx + 1
          if mask.data[ni] && labels[ni] == 0 {
            labels[ni] = raw_label
            comp_x.push(cx + 1)
            comp_y.push(cy)
          }
        }
        if cy > 0 {
          let ni = c_idx - mask.nx
          if mask.data[ni] && labels[ni] == 0 {
            labels[ni] = raw_label
            comp_x.push(cx)
            comp_y.push(cy - 1)
          }
        }
        if cy + 1 < mask.ny {
          let ni = c_idx + mask.nx
          if mask.data[ni] && labels[ni] == 0 {
            labels[ni] = raw_label
            comp_x.push(cx)
            comp_y.push(cy + 1)
          }
        }
      }
      let pcount = comp_x.length()
      if pcount < min_pixels || (exclude_border && touches_border) {
        continue
      }
      let pd = pcount.to_double()
      let mut sum_x = 0.0
      let mut sum_y = 0.0
      for i = 0; i < pcount; i = i + 1 {
        sum_x += comp_x[i].to_double()
        sum_y += comp_y[i].to_double()
      }
      let cx_mean = sum_x / pd
      let cy_mean = sum_y / pd

      // Second central moments + 4-direction Cauchy-Crofton boundary crossings
      let mut sxx = 0.0
      let mut syy = 0.0
      let mut sxy = 0.0
      let mut c0 = 0
      let mut c90 = 0
      let mut c45 = 0
      let mut c135 = 0
      let is_same = fn(x : Int32, y : Int32) -> Bool {
        if x < 0 || x >= mask.nx || y < 0 || y >= mask.ny {
          false
        } else {
          labels[y * mask.nx + x] == raw_label
        }
      }
      for i = 0; i < pcount; i = i + 1 {
        let px = comp_x[i]
        let py = comp_y[i]
        let dx = px.to_double() - cx_mean
        let dy = py.to_double() - cy_mean
        sxx += dx * dx
        syy += dy * dy
        sxy += dx * dy
        // 0 deg (horizontal)
        if !is_same(px - 1, py) {
          c0 += 1
        }
        if !is_same(px + 1, py) {
          c0 += 1
        }
        // 90 deg (vertical)
        if !is_same(px, py - 1) {
          c90 += 1
        }
        if !is_same(px, py + 1) {
          c90 += 1
        }
        // 45 deg (diagonal)
        if !is_same(px - 1, py - 1) {
          c45 += 1
        }
        if !is_same(px + 1, py + 1) {
          c45 += 1
        }
        // 135 deg (anti-diagonal)
        if !is_same(px - 1, py + 1) {
          c135 += 1
        }
        if !is_same(px + 1, py - 1) {
          c135 += 1
        }
      }
      let perim_px = @math.PI *
        0.125 *
        ((c0 + c90).to_double() + (c45 + c135).to_double() * inv_sqrt2)
      let area_nm2 = pd * px_area
      let perimeter_nm = perim_px * pixel_size_nm
      let equiv_diameter_nm = 2.0 * (area_nm2 / @math.PI).sqrt()
      let raw_circ = if perimeter_nm > 1.0e-12 {
        4.0 * @math.PI * area_nm2 / (perimeter_nm * perimeter_nm)
      } else {
        0.0
      }
      let circularity = clamp_double(raw_circ, 0.0, 1.0)

      // Equivalent ellipse axes from second central moments (+ 1/12 unit-pixel variance)
      let mu_xx = sxx / pd + 1.0 / 12.0
      let mu_yy = syy / pd + 1.0 / 12.0
      let mu_xy = sxy / pd
      let common = 0.5 * (mu_xx + mu_yy)
      let half_diff = 0.5 * (mu_xx - mu_yy)
      let rad = (half_diff * half_diff + mu_xy * mu_xy).sqrt()
      let lam1 = if common + rad > 1.0e-12 { common + rad } else { 1.0e-12 }
      let lam2 = if common - rad > 1.0e-12 { common - rad } else { 1.0e-12 }
      let major_axis_nm = 4.0 * lam1.sqrt() * pixel_size_nm
      let minor_axis_nm = 4.0 * lam2.sqrt() * pixel_size_nm
      let aspect_ratio = major_axis_nm / minor_axis_nm
      let orientation_deg = 0.5 *
        @math.atan2(2.0 * mu_xy, mu_xx - mu_yy) *
        rad_to_deg

      particles.push({
        id: next_id,
        pixel_count: pcount,
        area_nm2,
        perimeter_nm,
        equiv_diameter_nm,
        centroid_x_px: cx_mean,
        centroid_y_px: cy_mean,
        major_axis_nm,
        minor_axis_nm,
        aspect_ratio,
        orientation_deg,
        circularity,
      })
      next_id += 1
      total_particle_px += pcount
    }
  }

  let count = particles.length()
  let area_fraction_pct = 100.0 *
    total_particle_px.to_double() /
    n_total.to_double()
  if count == 0 {
    return {
      particles,
      count: 0,
      area_fraction_pct: 0.0,
      mean_diameter_nm: 0.0,
      std_diameter_nm: 0.0,
      d10_nm: 0.0,
      d50_nm: 0.0,
      d90_nm: 0.0,
      lognorm_mu: 0.0,
      lognorm_sigma: 0.0,
      histogram: {
        bin_centers_nm: Array::make(num_bins, 0.0),
        counts: Array::make(num_bins, 0),
        lognorm_pdf: Array::make(num_bins, 0.0),
      },
    }
  }

  let diams : Array[Double] = Array::makei(count, fn(i) {
    particles[i].equiv_diameter_nm
  })
  let cd = count.to_double()
  let mut sum_d = 0.0
  let mut sum_lnd = 0.0
  for d in diams {
    sum_d += d
    sum_lnd += @math.ln(d)
  }
  let mean_diameter_nm = sum_d / cd
  let lognorm_mu = sum_lnd / cd
  let mut var_d = 0.0
  let mut var_lnd = 0.0
  for d in diams {
    let dd = d - mean_diameter_nm
    var_d += dd * dd
    let dl = @math.ln(d) - lognorm_mu
    var_lnd += dl * dl
  }
  let std_diameter_nm = (var_d / cd).sqrt()
  let lognorm_sigma = (var_lnd / cd).sqrt()

  let sorted_d = diams.copy()
  sorted_d.sort()
  let d10_nm = percentile_sorted(sorted_d, 10.0)
  let d50_nm = percentile_sorted(sorted_d, 50.0)
  let d90_nm = percentile_sorted(sorted_d, 90.0)

  let mut d_min = sorted_d[0]
  let mut d_max = sorted_d[count - 1]
  if d_max <= d_min * (1.0 + 1.0e-9) {
    let pad = if d_min > 0.0 { 0.5 * d_min } else { 1.0 }
    d_min = if d_min > pad { d_min - pad } else { 0.0 }
    d_max = d_max + pad
  }
  let bin_w = (d_max - d_min) / num_bins.to_double()
  let bin_centers_nm : Array[Double] = Array::makei(num_bins, fn(k) {
    d_min + (k.to_double() + 0.5) * bin_w
  })
  let counts : Array[Int32] = Array::make(num_bins, 0)
  for d in diams {
    let mut b = ((d - d_min) / bin_w).floor().to_int()
    b = clamp_int(b, 0, num_bins - 1)
    counts[b] += 1
  }
  let sqrt_2pi = (2.0 * @math.PI).sqrt()
  let lognorm_pdf : Array[Double] = Array::makei(num_bins, fn(k) {
    let x = bin_centers_nm[k]
    if lognorm_sigma > 1.0e-12 && x > 0.0 {
      let z = (@math.ln(x) - lognorm_mu) / lognorm_sigma
      @math.exp(-0.5 * z * z) / (x * lognorm_sigma * sqrt_2pi)
    } else {
      0.0
    }
  })

  {
    particles,
    count,
    area_fraction_pct,
    mean_diameter_nm,
    std_diameter_nm,
    d10_nm,
    d50_nm,
    d90_nm,
    lognorm_mu,
    lognorm_sigma,
    histogram: { bin_centers_nm, counts, lognorm_pdf, },
  }
}

// ============================================================================
// ASTM E112 Heyn Linear Intercept Grain Size
// ============================================================================

///|
/// ASTM E112 Heyn linear intercept grain size measurement result.
#derive(Debug)
pub struct HeynGrainResult {
  total_line_length_um : Double
  intercept_count : Int32
  mean_intercept_um : Double
  astm_g : Double
}

///|
fn count_row_intercepts(mask : BinaryMask, y : Int32) -> (Int32, Int32) {
  let off = y * mask.nx
  let mut intercepts = 0
  let mut true_px = 0
  let mut prev = false
  for x = 0; x < mask.nx; x = x + 1 {
    let cur = mask.data[off + x]
    if cur {
      true_px += 1
      if !prev {
        intercepts += 1
      }
    }
    prev = cur
  }
  (intercepts, true_px)
}

///|
fn count_col_intercepts(mask : BinaryMask, x : Int32) -> (Int32, Int32) {
  let mut intercepts = 0
  let mut true_px = 0
  let mut prev = false
  for y = 0; y < mask.ny; y = y + 1 {
    let cur = mask.data[y * mask.nx + x]
    if cur {
      true_px += 1
      if !prev {
        intercepts += 1
      }
    }
    prev = cur
  }
  (intercepts, true_px)
}

///|
fn count_diag_intercepts(
  mask : BinaryMask,
  x0 : Int32,
  y0 : Int32,
  dx : Int32,
  dy : Int32,
  n_px : Int32,
) -> (Int32, Int32) {
  let mut intercepts = 0
  let mut true_px = 0
  let mut prev = false
  let mut prev_x = x0
  let mut prev_y = y0
  for i = 0; i < n_px; i = i + 1 {
    let x = x0 + i * dx
    let y = y0 + i * dy
    let cur = mask.data[y * mask.nx + x]
    if cur {
      true_px += 1
      if !prev {
        intercepts += 1
      }
    } else if i > 0 && !prev {
      // Detect diagonal traversal across a 1-px thin 8-connected boundary
      let adj1 = mask.data[prev_y * mask.nx + x]
      let adj2 = mask.data[y * mask.nx + prev_x]
      if adj1 && adj2 {
        intercepts += 1
      }
    }
    prev = cur
    prev_x = x
    prev_y = y
  }
  (intercepts, true_px)
}

///|
fn diag45_span(nx : Int32, ny : Int32, d : Int32) -> (Int32, Int32, Int32) {
  let x0 = if d < 0 { -d } else { 0 }
  let y0 = if d > 0 { d } else { 0 }
  let len_x = nx - x0
  let len_y = ny - y0
  let n_px = if len_x < len_y { len_x } else { len_y }
  (x0, y0, n_px)
}

///|
fn diag135_span(nx : Int32, ny : Int32, s : Int32) -> (Int32, Int32, Int32) {
  let x0 = if s > ny - 1 { s - (ny - 1) } else { 0 }
  let y0 = s - x0
  let x1 = if s < nx - 1 { s } else { nx - 1 }
  let n_px = x1 - x0 + 1
  (x0, y0, n_px)
}

///|
/// Estimates grain size via the ASTM E112 Heyn Linear Intercept method across `num_lines`
/// evenly spaced test lines over a binary grain-boundary mask.
/// When `include_diagonals = true` (default, ASTM E112 4-direction isotropic grid), samples
/// 0°, 90°, 45°, and 135° lines using exact `sqrt(2) * pixel_size_nm` diagonal step length
/// to reduce orientation bias on anisotropic/elongated grains. When `include_diagonals = false`,
/// samples only horizontal (0°) and vertical (90°) lines.
/// Computes `astm_g = -3.2877 - 6.643856 * log10(mean_intercept_mm)`.
pub fn heyn_grain_size(
  boundary_mask : BinaryMask,
  pixel_size_nm : Double,
  num_lines~ : Int32 = 12,
  include_diagonals~ : Bool = true,
) -> HeynGrainResult raise SemError {
  if !is_finite(pixel_size_nm) || pixel_size_nm <= 0.0 {
    raise InvalidParameter("pixel_size_nm must be positive finite")
  }
  let min_lines = if include_diagonals { 4 } else { 2 }
  if num_lines < min_lines {
    raise InvalidParameter(
      "num_lines must be >= \{min_lines}, got \{num_lines}",
    )
  }
  let (n_horiz, n_vert, n_diag45, n_diag135) = if include_diagonals {
    let base = num_lines / 4
    let rem = num_lines % 4
    (
      base + (if rem > 0 { 1 } else { 0 }),
      base + (if rem > 1 { 1 } else { 0 }),
      base + (if rem > 2 { 1 } else { 0 }),
      base,
    )
  } else {
    let nh = num_lines / 2
    (nh, num_lines - nh, 0, 0)
  }
  let mut intercept_count = 0
  let px_um = pixel_size_nm * 1.0e-3
  let diag_px_um = 2.0.sqrt() * px_um
  let mut total_line_length_um = 0.0

  // 0 deg: Horizontal test lines (if a line lies directly along a horizontal boundary, nudge by 1 px)
  for k = 0; k < n_horiz; k = k + 1 {
    let mut y = ((k.to_double() + 0.5) *
      boundary_mask.ny.to_double() /
      n_horiz.to_double())
      .floor()
      .to_int()
    y = clamp_int(y, 0, boundary_mask.ny - 1)
    let (ic, tp) = count_row_intercepts(boundary_mask, y)
    if tp * 5 > boundary_mask.nx * 4 && boundary_mask.ny > 2 {
      let alt_y = if y + 1 < boundary_mask.ny { y + 1 } else { y - 1 }
      let (alt_ic, _) = count_row_intercepts(boundary_mask, alt_y)
      intercept_count += alt_ic
    } else {
      intercept_count += ic
    }
    total_line_length_um += boundary_mask.nx.to_double() * px_um
  }

  // 90 deg: Vertical test lines (if a line lies directly along a vertical boundary, nudge by 1 px)
  for k = 0; k < n_vert; k = k + 1 {
    let mut x = ((k.to_double() + 0.5) *
      boundary_mask.nx.to_double() /
      n_vert.to_double())
      .floor()
      .to_int()
    x = clamp_int(x, 0, boundary_mask.nx - 1)
    let (ic, tp) = count_col_intercepts(boundary_mask, x)
    if tp * 5 > boundary_mask.ny * 4 && boundary_mask.nx > 2 {
      let alt_x = if x + 1 < boundary_mask.nx { x + 1 } else { x - 1 }
      let (alt_ic, _) = count_col_intercepts(boundary_mask, alt_x)
      intercept_count += alt_ic
    } else {
      intercept_count += ic
    }
    total_line_length_um += boundary_mask.ny.to_double() * px_um
  }

  // 45 deg: Down-right diagonal test lines (y - x = d, step (+1, +1), length = n_px * sqrt(2) * px_um)
  let d_span = 0.5 * (boundary_mask.nx + boundary_mask.ny).to_double()
  for k = 0; k < n_diag45; k = k + 1 {
    let t = (k.to_double() + 0.5) / n_diag45.to_double()
    let mut d = (-0.5 * boundary_mask.nx.to_double() + t * d_span)
      .round()
      .to_int()
    d = clamp_int(d, -(boundary_mask.nx - 1), boundary_mask.ny - 1)
    let (x0, y0, n_px) = diag45_span(boundary_mask.nx, boundary_mask.ny, d)
    let (ic, tp) = count_diag_intercepts(boundary_mask, x0, y0, 1, 1, n_px)
    if tp * 5 > n_px * 4 && boundary_mask.nx > 2 && boundary_mask.ny > 2 {
      let alt_d = if d + 1 <= boundary_mask.ny - 1 { d + 1 } else { d - 1 }
      let (ax0, ay0, an_px) = diag45_span(
        boundary_mask.nx,
        boundary_mask.ny,
        alt_d,
      )
      let (alt_ic, _) = count_diag_intercepts(
        boundary_mask, ax0, ay0, 1, 1, an_px,
      )
      intercept_count += alt_ic
      total_line_length_um += an_px.to_double() * diag_px_um
    } else {
      intercept_count += ic
      total_line_length_um += n_px.to_double() * diag_px_um
    }
  }

  // 135 deg: Up-right diagonal test lines (x + y = s, step (+1, -1), mirror-symmetric to 45 deg)
  let max_s = boundary_mask.nx + boundary_mask.ny - 2
  for k = 0; k < n_diag135; k = k + 1 {
    let t = (k.to_double() + 0.5) / n_diag135.to_double()
    let d = (-0.5 * boundary_mask.nx.to_double() + t * d_span).round().to_int()
    let s = clamp_int(boundary_mask.nx - 1 + d, 0, max_s)
    let (x0, y0, n_px) = diag135_span(boundary_mask.nx, boundary_mask.ny, s)
    let (ic, tp) = count_diag_intercepts(boundary_mask, x0, y0, 1, -1, n_px)
    if tp * 5 > n_px * 4 && boundary_mask.nx > 2 && boundary_mask.ny > 2 {
      let alt_s = if s + 1 <= max_s { s + 1 } else { s - 1 }
      let (ax0, ay0, an_px) = diag135_span(
        boundary_mask.nx,
        boundary_mask.ny,
        alt_s,
      )
      let (alt_ic, _) = count_diag_intercepts(
        boundary_mask, ax0, ay0, 1, -1, an_px,
      )
      intercept_count += alt_ic
      total_line_length_um += an_px.to_double() * diag_px_um
    } else {
      intercept_count += ic
      total_line_length_um += n_px.to_double() * diag_px_um
    }
  }

  if intercept_count == 0 {
    raise InvalidParameter(
      "no grain boundary intercepts detected along test lines",
    )
  }
  let mean_intercept_um = total_line_length_um / intercept_count.to_double()
  let mean_intercept_mm = mean_intercept_um * 1.0e-3
  let astm_g = -3.2877 - 6.643856 * @math.log10(mean_intercept_mm)
  { total_line_length_um, intercept_count, mean_intercept_um, astm_g, }
}
