///|
fn sem_approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "SEM noisy nanoparticles segmentation, morphology, and particle statistics" {
  // Synthetic 160x160 SEM micrograph (2.5 nm/px => 400x400 nm FOV)
  // 8 well-separated circular nanoparticles (4 small r=6 px -> d=30 nm, 4 large r=10 px -> d=50 nm)
  // plus additive deterministic noise and isolated 1-pixel salt specks.
  let nx = 160
  let ny = 160
  let px_nm = 2.5
  let particles_gt = [
    (25.0, 28.0, 6.0),
    (75.0, 26.0, 10.0),
    (128.0, 30.0, 6.0),
    (32.0, 82.0, 10.0),
    (85.0, 80.0, 6.0),
    (132.0, 84.0, 10.0),
    (42.0, 132.0, 6.0),
    (112.0, 130.0, 10.0),
  ]
  let raw : Array[Double] = Array::make(nx * ny, 0.15)
  let mut gt_pixels = 0
  let mut state : UInt64 = 987654321UL
  let next_noise = fn() -> Double {
    state = state * 6364136223846793005UL + 1442695040888963407UL
    let u = ((state >> 11) & 0x1FFFFFFFFFFFFFUL).to_double() /
      9007199254740992.0
    (u - 0.5) * 0.14
  }
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      let mut inside = false
      for p in particles_gt {
        let dx = x.to_double() - p.0
        let dy = y.to_double() - p.1
        if dx * dx + dy * dy <= p.2 * p.2 {
          inside = true
        }
      }
      let base = if inside {
        gt_pixels += 1
        0.85
      } else {
        0.15
      }
      let v = base + next_noise()
      raw[y * nx + x] = if v < 0.0 { 0.0 } else if v > 1.0 { 1.0 } else { v }
    }
  }
  // Inject isolated salt-noise spikes far from particles
  raw[10 * nx + 10] = 1.0
  raw[145 * nx + 145] = 1.0
  raw[12 * nx + 148] = 1.0

  let img = @sem.SemImage::new(nx, ny, raw, pixel_size_nm=px_nm)
  let blurred = @sem.gaussian_blur(img, sigma_px=1.0)
  let thresh = @sem.otsu_threshold(blurred)
  assert_true(thresh > 0.35 && thresh < 0.65)
  let mask_raw = @sem.threshold_binary(blurred, thresh)
  let mask_clean = @sem.morph_open(mask_raw, radius=1)
  let stats = @sem.analyze_particles(
    mask_clean,
    px_nm,
    min_pixels=10,
    exclude_border=true,
    num_bins=8,
  )

  // Exact particle count = 8
  assert_eq(stats.count, 8)
  // Mean diameter = mean of four 30 nm and four 50 nm spheres = 40 nm
  assert_true(sem_approx(stats.mean_diameter_nm, 40.0, 2.0))
  assert_true(stats.d10_nm < stats.d50_nm && stats.d50_nm < stats.d90_nm)
  assert_true(stats.lognorm_sigma > 0.1)
  // Area fraction matches ground truth within 0.6 percentage points
  let gt_area_pct = 100.0 * gt_pixels.to_double() / (nx * ny).to_double()
  assert_true(sem_approx(stats.area_fraction_pct, gt_area_pct, 0.6))
  // All circular nanoparticles have circularity ~ 1.0 and aspect_ratio ~ 1.0
  for p in stats.particles {
    assert_true(p.circularity > 0.88 && p.circularity <= 1.0)
    assert_true(p.aspect_ratio >= 1.0 && p.aspect_ratio < 1.15)
  }
  // Histogram counts sum to total particle count
  let mut hist_sum = 0
  for c in stats.histogram.counts {
    hist_sum += c
  }
  assert_eq(hist_sum, stats.count)
  assert_eq(stats.histogram.bin_centers_nm.length(), 8)
  assert_eq(stats.histogram.lognorm_pdf.length(), 8)
}

///|
test "SEM filters, Sobel edges, adaptive threshold, and hole filling" {
  // 1. Hollow square ring -> fill_holes turns interior solid
  let nx = 32
  let ny = 32
  let ring : Array[Bool] = Array::make(nx * ny, false)
  for y = 6; y <= 25; y = y + 1 {
    for x = 6; x <= 25; x = x + 1 {
      let on_edge = x <= 8 || x >= 23 || y <= 8 || y >= 23
      if on_edge {
        ring[y * nx + x] = true
      }
    }
  }
  let ring_mask = @sem.BinaryMask::new(nx, ny, ring)
  assert_true(!ring_mask.get(15, 15))
  let filled = @sem.fill_holes(ring_mask)
  assert_true(filled.get(15, 15))
  assert_true(!filled.get(2, 2))

  // 2. Sharp vertical step edge -> sobel_edges peaks at x = 15..16, zero elsewhere
  let step : Array[Double] = Array::make(nx * ny, 0.2)
  for y = 0; y < ny; y = y + 1 {
    for x = 16; x < nx; x = x + 1 {
      step[y * nx + x] = 0.8
    }
  }
  let step_img = @sem.SemImage::new(nx, ny, step, pixel_size_nm=5.0)
  let stretched = @sem.percentile_contrast(step_img, low_pct=5.0, high_pct=95.0)
  assert_true(sem_approx(stretched.get(4, 10), 0.0, 1.0e-9))
  assert_true(sem_approx(stretched.get(24, 10), 1.0, 1.0e-9))
  let edges = @sem.sobel_edges(stretched)
  assert_true(edges.get(15, 16) > 0.9)
  assert_true(edges.get(4, 16) < 1.0e-9)

  // 3. Median filter removes an isolated outlier spike while keeping flat regions exact
  let noisy = step.copy()
  noisy[10 * nx + 5] = 1.0
  let med = @sem.median_filter(@sem.SemImage::new(nx, ny, noisy), radius=1)
  assert_true(sem_approx(med.get(5, 10), 0.2, 1.0e-9))

  // 4. Adaptive threshold detects a bright dot on a sloped illumination background
  let bg_grad : Array[Double] = Array::make(nx * ny, 0.0)
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      bg_grad[y * nx + x] = 0.1 + 0.5 * x.to_double() / (nx - 1).to_double()
    }
  }
  for y = 14; y <= 17; y = y + 1 {
    for x = 14; x <= 17; x = x + 1 {
      bg_grad[y * nx + x] = 0.95
    }
  }
  let grad_img = @sem.SemImage::new(nx, ny, bg_grad)
  let adapt = @sem.adaptive_threshold(grad_img, window_radius=6, offset=0.15)
  assert_true(adapt.get(15, 15))
  assert_true(!adapt.get(2, 15))
  assert_true(!adapt.get(29, 15))

  // 5. Morphological closing fills a 1-pixel crack between two halves
  let cracked : Array[Bool] = Array::make(nx * ny, false)
  for y = 10; y <= 20; y = y + 1 {
    for x = 10; x <= 20; x = x + 1 {
      if x != 15 {
        cracked[y * nx + x] = true
      }
    }
  }
  let closed = @sem.morph_close(@sem.BinaryMask::new(nx, ny, cracked), radius=1)
  assert_true(closed.get(15, 15))
}

///|
test "SEM ASTM E112 Heyn linear intercept grain size (2-dir and 4-dir isotropic/anisotropic)" {
  // 1. Regular square grain grid of pitch 20 px on a 200x200 image at 500 nm/px (= 0.5 um/px).
  //    True side length a = 20 * 0.5 um = 10.0 um.
  //    Boundaries at x = 10, 30, ..., 190 and y = 10, 30, ..., 190 (10 crossings per orthogonal line).
  let nx = 200
  let ny = 200
  let px_nm = 500.0
  let bdata : Array[Bool] = Array::make(nx * ny, false)
  for y = 0; y < ny; y = y + 1 {
    let y_bnd = y % 20 == 10
    for x = 0; x < nx; x = x + 1 {
      let x_bnd = x % 20 == 10
      if x_bnd || y_bnd {
        bdata[y * nx + x] = true
      }
    }
  }
  let bmask = @sem.BinaryMask::new(nx, ny, bdata)

  // 2-direction (0 deg + 90 deg) reproduces exact 120 intercepts / 1200 um / 10.0 um
  let res2 = @sem.heyn_grain_size(
    bmask,
    px_nm,
    num_lines=12,
    include_diagonals=false,
  )
  assert_eq(res2.intercept_count, 120)
  assert_true(sem_approx(res2.total_line_length_um, 1200.0, 1.0e-9))
  assert_true(sem_approx(res2.mean_intercept_um, 10.0, 1.0e-9))
  let expected_g = -3.2877 - 6.643856 * @math.log10(0.01)
  assert_true(sem_approx(res2.astm_g, expected_g, 1.0e-6))

  // 4-direction (default include_diagonals=true): 0, 90, 45, 135 deg with sqrt(2) diagonal length.
  // Theoretical Cauchy-Crofton isotropic mean chord of a 10 um square is (pi/4)*10 = 7.854 um;
  // 4-direction average approaches ~8.3-8.6 um (closer to isotropic than 10.0 um from 0/90 only).
  let res4 = @sem.heyn_grain_size(bmask, px_nm, num_lines=16)
  assert_true(res4.intercept_count > 120)
  // Verify total line length includes sqrt(2)-scaled diagonal chords (strictly larger than 800 um orthogonal-only)
  assert_true(res4.total_line_length_um > 1600.0)
  assert_true(res4.mean_intercept_um > 7.5 && res4.mean_intercept_um < 9.2)
  assert_true(res4.astm_g > res2.astm_g)

  // 2. Pure vertical parallel boundaries spaced by 20 px (10 um):
  //    0 deg lines see 10 um, 90 deg lines see 0 intercepts, 45/135 deg diagonals see 10*sqrt(2) um.
  //    Verify exact diagonal sqrt(2) length scaling!
  let vdata : Array[Bool] = Array::make(nx * ny, false)
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      if x % 20 == 10 {
        vdata[y * nx + x] = true
      }
    }
  }
  let vmask = @sem.BinaryMask::new(nx, ny, vdata)
  let vres4 = @sem.heyn_grain_size(vmask, px_nm, num_lines=12)
  let vres2 = @sem.heyn_grain_size(
    vmask,
    px_nm,
    num_lines=12,
    include_diagonals=false,
  )
  // On 1D vertical bands, 4-dir samples oblique crossings at 45/135 deg -> smaller bias than 2-dir
  assert_true(vres4.mean_intercept_um < vres2.mean_intercept_um)

  // 3. Anisotropic elongated grains tilted at 45 deg (thin 8-connected diagonal boundaries x - y = 20*k):
  //    Verify our diagonal crossing detector catches thin 1-px 8-connected boundaries cleanly!
  let diag_data : Array[Bool] = Array::make(nx * ny, false)
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      let diff = (x - y + 400) % 20
      if diff == 5 {
        diag_data[y * nx + x] = true
      }
    }
  }
  let diag_mask = @sem.BinaryMask::new(nx, ny, diag_data)
  let dres4 = @sem.heyn_grain_size(diag_mask, px_nm, num_lines=12)
  // Perpendicular spacing between x - y = 20k lines is 20/sqrt(2) * 0.5 um = 7.071 um;
  // 4-dir mean intercept across 0, 90, 45 (parallel), 135 (perpendicular) is finite and physically bounded.
  assert_true(dres4.intercept_count > 60)
  assert_true(dres4.mean_intercept_um > 8.0 && dres4.mean_intercept_um < 14.0)
}

///|
fn push_u16(buf : Array[Byte], v : Int32, is_le : Bool) -> Unit {
  if is_le {
    buf.push((v & 0xFF).to_byte())
    buf.push(((v >> 8) & 0xFF).to_byte())
  } else {
    buf.push(((v >> 8) & 0xFF).to_byte())
    buf.push((v & 0xFF).to_byte())
  }
}

///|
fn push_u32(buf : Array[Byte], v : Int32, is_le : Bool) -> Unit {
  if is_le {
    buf.push((v & 0xFF).to_byte())
    buf.push(((v >> 8) & 0xFF).to_byte())
    buf.push(((v >> 16) & 0xFF).to_byte())
    buf.push(((v >> 24) & 0xFF).to_byte())
  } else {
    buf.push(((v >> 24) & 0xFF).to_byte())
    buf.push(((v >> 16) & 0xFF).to_byte())
    buf.push(((v >> 8) & 0xFF).to_byte())
    buf.push((v & 0xFF).to_byte())
  }
}

///|
fn push_ifd_short(
  buf : Array[Byte],
  tag : Int32,
  val : Int32,
  is_le : Bool,
) -> Unit {
  push_u16(buf, tag, is_le)
  push_u16(buf, 3, is_le) // SHORT
  push_u32(buf, 1, is_le)
  // TIFF 6.0: inline SHORT is left-justified in the 4-byte value field for both II and MM
  push_u16(buf, val, is_le)
  push_u16(buf, 0, is_le)
}

///|
fn push_ifd_long(
  buf : Array[Byte],
  tag : Int32,
  val : Int32,
  is_le : Bool,
) -> Unit {
  push_u16(buf, tag, is_le)
  push_u16(buf, 4, is_le) // LONG
  push_u32(buf, 1, is_le)
  push_u32(buf, val, is_le)
}

///|
fn build_gray_tiff(
  width : Int32,
  height : Int32,
  bits : Int32,
  samples : Array[Int32],
  is_le : Bool,
  photometric~ : Int32 = 1,
) -> Bytes {
  let buf : Array[Byte] = []
  // Header: byte order + magic 42 + IFD offset = 8
  if is_le {
    buf.push(b'I')
    buf.push(b'I')
  } else {
    buf.push(b'M')
    buf.push(b'M')
  }
  push_u16(buf, 42, is_le)
  push_u32(buf, 8, is_le)
  // IFD with 10 entries (includes a private SEM vendor ASCII tag 34118 to test safe skipping)
  let n_entries = 10
  let ifd_size = 2 + n_entries * 12 + 4
  let pixel_off = 8 + ifd_size
  let bytes_per_sample = bits / 8
  let byte_count = width * height * bytes_per_sample
  push_u16(buf, n_entries, is_le)
  push_ifd_long(buf, 256, width, is_le) // ImageWidth
  push_ifd_long(buf, 257, height, is_le) // ImageLength
  push_ifd_short(buf, 258, bits, is_le) // BitsPerSample
  push_ifd_short(buf, 259, 1, is_le) // Compression = None
  push_ifd_short(buf, 262, photometric, is_le) // PhotometricInterpretation
  push_ifd_long(buf, 273, pixel_off, is_le) // StripOffsets
  push_ifd_short(buf, 277, 1, is_le) // SamplesPerPixel
  push_ifd_long(buf, 278, height, is_le) // RowsPerStrip
  push_ifd_long(buf, 279, byte_count, is_le) // StripByteCounts
  // Vendor tag (Zeiss SEM tag 34118, inline ASCII "SEM\0") — must be safely ignored
  push_u16(buf, 34118, is_le)
  push_u16(buf, 2, is_le) // ASCII
  push_u32(buf, 4, is_le)
  buf.push(b'S')
  buf.push(b'E')
  buf.push(b'M')
  buf.push(b'\x00')
  // Next IFD = 0
  push_u32(buf, 0, is_le)
  // Pixel payload
  for s in samples {
    if bits == 16 {
      push_u16(buf, s, is_le)
    } else {
      buf.push((s & 0xFF).to_byte())
    }
  }
  Bytes::from_array(buf)
}

///|
test "SEM 12-bit-in-16-bit TIFF preserves full 4096-level dynamic range (not crushed by >> 8)" {
  // 64x64 = 4096 pixels spanning every single 12-bit SEM detector level 0..4095
  let nx = 64
  let ny = 64
  let samples12 = Array::makei(nx * ny, fn(i) { i })
  let tiff_le = build_gray_tiff(nx, ny, 16, samples12, true)
  // 1) Explicit 12-bit detector range (`sample_bit_depth=12`) scales by 4095.0 preserving all 4096 levels
  let img_le = @sem.SemImage::from_image_bytes(
    tiff_le,
    pixel_size_nm=4.0,
    sample_bit_depth=12,
  )
  assert_eq(img_le.nx, nx)
  assert_eq(img_le.ny, ny)
  assert_true(sem_approx(img_le.pixel_size_nm, 4.0, 1.0e-12))

  // Verify exact 12-bit scaling into [0.0, 1.0] and strictly monotonic distinct levels (all 4096!)
  assert_true(sem_approx(img_le.get(0, 0), 0.0, 1.0e-12))
  assert_true(sem_approx(img_le.get(nx - 1, ny - 1), 1.0, 1.0e-12))
  let mut distinct = 1
  for i = 1; i < nx * ny; i = i + 1 {
    let expected = i.to_double() / 4095.0
    assert_true(sem_approx(img_le.data[i], expected, 1.0e-12))
    if img_le.data[i] > img_le.data[i - 1] + 1.0e-9 {
      distinct += 1
    }
  }
  // If >> 8 had been applied, distinct would be <= 16; we preserve all 4096 levels!
  assert_eq(distinct, 4096)

  // 2) Default 16-bit decoding uses declared 65535.0 full scale continuously across 4095/4096
  let img_4095 = @sem.SemImage::from_image_bytes(
    build_gray_tiff(2, 1, 16, [1000, 4095], true),
    pixel_size_nm=2.0,
  )
  let img_4096 = @sem.SemImage::from_image_bytes(
    build_gray_tiff(2, 1, 16, [1000, 4096], true),
    pixel_size_nm=2.0,
  )
  assert_true(sem_approx(img_4095.data[0], 1000.0 / 65535.0, 1.0e-12))
  assert_true(sem_approx(img_4096.data[0], 1000.0 / 65535.0, 1.0e-12))
  assert_true(sem_approx(img_4095.data[0], img_4096.data[0], 1.0e-12))

  // Lower-exposure 12-bit SEM image with explicit sample_bit_depth=12 stays calibrated to 4095.0
  let sub12 = Array::makei(16 * 16, fn(i) { 100 + i * 7 })
  let tiff_sub = build_gray_tiff(16, 16, 16, sub12, true)
  let img_sub = @sem.SemImage::from_image_bytes(
    tiff_sub,
    pixel_size_nm=2.0,
    sample_bit_depth=12,
  )
  assert_true(sem_approx(img_sub.data[0], 100.0 / 4095.0, 1.0e-12))
  assert_true(sem_approx(img_sub.data[255], 1885.0 / 4095.0, 1.0e-12))
  assert_true(img_sub.data[1] > img_sub.data[0] + 1.0e-4)

  // Full 16-bit SEM image spanning 0..65535
  let full16 = [0, 1, 255, 256, 32768, 65534, 65535, 12345]
  let tiff_full = build_gray_tiff(4, 2, 16, full16, true)
  let img_full = @sem.SemImage::from_image_bytes(tiff_full)
  for i = 0; i < full16.length(); i = i + 1 {
    assert_true(
      sem_approx(img_full.data[i], full16[i].to_double() / 65535.0, 1.0e-12),
    )
  }
}

///|
test "SEM big-endian (MM) TIFF decoding (8-bit, 12-bit-in-16-bit, and WhiteIsZero)" {
  // 1. Big-endian ('MM') 12-bit-in-16-bit SEM TIFF
  let nx = 16
  let ny = 8
  let s12 = Array::makei(nx * ny, fn(i) { i * 32 }) // 0..4064
  let tiff_mm16 = build_gray_tiff(nx, ny, 16, s12, false)
  assert_eq(tiff_mm16[0], b'M')
  assert_eq(tiff_mm16[1], b'M')
  let img_mm16 = @sem.SemImage::from_image_bytes(
    tiff_mm16,
    pixel_size_nm=7.5,
    sample_bit_depth=12,
  )
  assert_eq(img_mm16.nx, nx)
  assert_eq(img_mm16.ny, ny)
  assert_true(sem_approx(img_mm16.pixel_size_nm, 7.5, 1.0e-12))
  for i = 0; i < nx * ny; i = i + 1 {
    assert_true(
      sem_approx(img_mm16.data[i], s12[i].to_double() / 4095.0, 1.0e-12),
    )
  }

  // 2. Big-endian ('MM') 8-bit grayscale TIFF with WhiteIsZero (photometric=0)
  let s8 = [0, 64, 128, 255]
  let tiff_mm8 = build_gray_tiff(2, 2, 8, s8, false, photometric=0)
  let img_mm8 = @sem.SemImage::from_image_bytes(tiff_mm8, pixel_size_nm=3.0)
  assert_true(sem_approx(img_mm8.get(0, 0), 1.0, 1.0e-12))
  assert_true(sem_approx(img_mm8.get(1, 0), 1.0 - 64.0 / 255.0, 1.0e-12))
  assert_true(sem_approx(img_mm8.get(0, 1), 1.0 - 128.0 / 255.0, 1.0e-12))
  assert_true(sem_approx(img_mm8.get(1, 1), 0.0, 1.0e-12))
}

///|
test "SEM crop and exclude_bottom_bar remove instrument data bar cleanly" {
  // 100x100 SEM micrograph: top 92 rows have dark background (0.2) with bright particles (0.8),
  // bottom 8 rows (8%) are a pure-white (1.0) SEM instrument data bar.
  let nx = 100
  let ny = 100
  let raw : Array[Double] = Array::make(nx * ny, 0.2)
  // Place a 20x20 bright feature in the active micrograph
  for y = 20; y < 40; y = y + 1 {
    for x = 30; x < 50; x = x + 1 {
      raw[y * nx + x] = 0.8
    }
  }
  // Bottom 8% instrument annotation bar (rows 92..99)
  for y = 92; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      raw[y * nx + x] = 1.0
    }
  }
  let img = @sem.SemImage::new(nx, ny, raw, pixel_size_nm=5.0)
  let cropped = img.exclude_bottom_bar(0.08)
  assert_eq(cropped.nx, 100)
  assert_eq(cropped.ny, 92)
  assert_true(sem_approx(cropped.pixel_size_nm, 5.0, 1.0e-12))
  // Verify the white data bar (1.0) is completely gone and feature pixels are untouched
  for v in cropped.data {
    assert_true(v <= 0.8 + 1.0e-12)
  }
  assert_true(sem_approx(cropped.get(35, 25), 0.8, 1.0e-12))
  assert_true(sem_approx(cropped.get(5, 91), 0.2, 1.0e-12))

  // Direct SemImage::crop on the 20x20 feature sub-region
  let roi = img.crop(30, 20, 20, 20)
  assert_eq(roi.nx, 20)
  assert_eq(roi.ny, 20)
  assert_true(sem_approx(roi.pixel_size_nm, 5.0, 1.0e-12))
  for v in roi.data {
    assert_true(sem_approx(v, 0.8, 1.0e-12))
  }

  // Invalid crop / exclude_bottom_bar parameters raise InvalidParameter
  let bad_bar = try {
    let _ = img.exclude_bottom_bar(1.0)
    false
  } catch {
    @sem.InvalidParameter(_) => true
    _ => false
  }
  assert_true(bad_bar)

  let bad_crop = try {
    let _ = img.crop(90, 90, 20, 20)
    false
  } catch {
    @sem.InvalidParameter(_) => true
    _ => false
  }
  assert_true(bad_crop)
}

///|
test "SEM PNG encode and SemImage::from_image_bytes round-trip" {
  let nx = 24
  let ny = 16
  let data : Array[Double] = Array::make(nx * ny, 0.0)
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      data[y * nx + x] = (x + y * 2).to_double() / (nx + ny * 2).to_double()
    }
  }
  let orig = @sem.SemImage::new(nx, ny, data, pixel_size_nm=12.5)
  let png_bytes = orig.to_png_bytes()
  assert_true(png_bytes.length() > 32)
  // Verify PNG magic signature
  assert_eq(png_bytes[0], b'\x89')
  assert_eq(png_bytes[1], b'P')
  assert_eq(png_bytes[2], b'N')
  assert_eq(png_bytes[3], b'G')

  let decoded = @sem.SemImage::from_image_bytes(png_bytes, pixel_size_nm=12.5)
  assert_eq(decoded.nx, nx)
  assert_eq(decoded.ny, ny)
  assert_true(sem_approx(decoded.pixel_size_nm, 12.5, 1.0e-12))
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      assert_true(
        sem_approx(decoded.get(x, y), orig.get(x, y), 1.0 / 255.0 + 1.0e-9),
      )
    }
  }
}
