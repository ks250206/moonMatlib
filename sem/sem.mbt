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
/// Decodes an encoded PNG, JPEG, TIFF, BMP, GIF, QOI, or TGA byte buffer via `riantr/moonbit_image`
/// into a normalized `[0.0, 1.0]` grayscale `SemImage`.
pub fn SemImage::from_image_bytes(
  bytes : Bytes,
  pixel_size_nm~ : Double = 1.0,
) -> SemImage raise SemError {
  if !is_finite(pixel_size_nm) || pixel_size_nm <= 0.0 {
    raise InvalidParameter("pixel_size_nm must be positive finite")
  }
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
    return v_min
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
/// Estimates grain size via the ASTM E112 Heyn Linear Intercept method across `num_lines`
/// evenly spaced horizontal and vertical test lines over a binary grain-boundary mask.
/// Computes `astm_g = -3.2877 - 6.643856 * log10(mean_intercept_mm)`.
pub fn heyn_grain_size(
  boundary_mask : BinaryMask,
  pixel_size_nm : Double,
  num_lines~ : Int32 = 12,
) -> HeynGrainResult raise SemError {
  if !is_finite(pixel_size_nm) || pixel_size_nm <= 0.0 {
    raise InvalidParameter("pixel_size_nm must be positive finite")
  }
  if num_lines < 2 {
    raise InvalidParameter("num_lines must be >= 2, got \{num_lines}")
  }
  let n_horiz = num_lines / 2
  let n_vert = num_lines - n_horiz
  let mut intercept_count = 0

  // Horizontal test lines (if a line lies directly along a horizontal boundary, nudge by 1 px)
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
  }

  // Vertical test lines (if a line lies directly along a vertical boundary, nudge by 1 px)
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
  }

  if intercept_count == 0 {
    raise InvalidParameter(
      "no grain boundary intercepts detected along test lines",
    )
  }
  let horiz_len_um = boundary_mask.nx.to_double() * pixel_size_nm * 1.0e-3
  let vert_len_um = boundary_mask.ny.to_double() * pixel_size_nm * 1.0e-3
  let total_line_length_um = n_horiz.to_double() * horiz_len_um +
    n_vert.to_double() * vert_len_um
  let mean_intercept_um = total_line_length_um / intercept_count.to_double()
  let mean_intercept_mm = mean_intercept_um * 1.0e-3
  let astm_g = -3.2877 - 6.643856 * @math.log10(mean_intercept_mm)
  { total_line_length_um, intercept_count, mean_intercept_um, astm_g, }
}
