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
test "SEM ASTM E112 Heyn linear intercept grain size on synthetic grain grid" {
  // Regular square grain grid of pitch 20 px on a 200x200 image at 500 nm/px (= 0.5 um/px).
  // True grain intercept length = 20 * 0.5 um = 10.0 um = 0.010 mm.
  // Boundaries placed at x = 10, 30, 50, ..., 190 and y = 10, 30, 50, ..., 190 (10 crossings per line).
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
  let res = @sem.heyn_grain_size(bmask, px_nm, num_lines=12)
  // 12 lines * 100 um/line = 1200 um total, 12 * 10 = 120 intercepts => 10.0 um exact!
  assert_eq(res.intercept_count, 120)
  assert_true(sem_approx(res.total_line_length_um, 1200.0, 1.0e-9))
  assert_true(sem_approx(res.mean_intercept_um, 10.0, 1.0e-9))
  let expected_g = -3.2877 - 6.643856 * @math.log10(0.01)
  assert_true(sem_approx(res.astm_g, expected_g, 1.0e-6))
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
