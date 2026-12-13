///|
fn afm_approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "AFM GSF ASCII grid round-trip and unit conversion" {
  let z = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5]
  let img = @afm.AfmImage::new(3, 2, 30.0, 20.0, z)
  assert_true(afm_approx(img.dx_nm(), 10.0, 1.0e-12))
  assert_true(afm_approx(img.dy_nm(), 10.0, 1.0e-12))
  assert_true(afm_approx(img.get(2, 1), 2.5, 1.0e-12))

  let gsf = @afm.to_ascii_grid(img)
  let parsed = @afm.from_ascii_grid(gsf)
  assert_eq(parsed.nx, 3)
  assert_eq(parsed.ny, 2)
  assert_true(afm_approx(parsed.width_nm, 30.0, 1.0e-9))
  assert_true(afm_approx(parsed.height_nm, 20.0, 1.0e-9))
  for i = 0; i < z.length(); i = i + 1 {
    assert_true(afm_approx(parsed.z_nm[i], z[i], 1.0e-9))
  }

  // Unit conversion from micrometers / meters to nm
  let um_gsf =
    #|Gwyddion Simple Field 1.0
    #|XRes = 2
    #|YRes = 2
    #|XReal = 1.5
    #|YReal = 2.0
    #|XYUnits = um
    #|ZUnits = A
    #|3.9 7.8
    #|0.0 3.9
    #|
  let conv = @afm.from_ascii_grid(um_gsf)
  assert_true(afm_approx(conv.width_nm, 1500.0, 1.0e-9))
  assert_true(afm_approx(conv.height_nm, 2000.0, 1.0e-9))
  assert_true(afm_approx(conv.get(0, 0), 0.39, 1.0e-9))
  assert_true(afm_approx(conv.get(1, 0), 0.78, 1.0e-9))
}

///|
fn build_raw_gsf(header : String, floats : Array[Double]) -> Bytes {
  // Encode UTF-8 header manually via ASCII/Unicode helpers
  let hdr_bytes : Array[Byte] = []
  for ch in header {
    let cp = ch.to_int()
    if cp < 0x80 {
      hdr_bytes.push(cp.to_byte())
    } else if cp < 0x800 {
      hdr_bytes.push((0xC0 | (cp >> 6)).to_byte())
      hdr_bytes.push((0x80 | (cp & 0x3F)).to_byte())
    } else {
      hdr_bytes.push((0xE0 | (cp >> 12)).to_byte())
      hdr_bytes.push((0x80 | ((cp >> 6) & 0x3F)).to_byte())
      hdr_bytes.push((0x80 | (cp & 0x3F)).to_byte())
    }
  }
  let pad = 4 - hdr_bytes.length() % 4
  for _i = 0; _i < pad; _i = _i + 1 {
    hdr_bytes.push(b'\x00')
  }
  for v in floats {
    let bits = Float::from_double(v).reinterpret_as_uint()
    hdr_bytes.push((bits & 0xFFU).to_byte())
    hdr_bytes.push(((bits >> 8) & 0xFFU).to_byte())
    hdr_bytes.push(((bits >> 16) & 0xFFU).to_byte())
    hdr_bytes.push(((bits >> 24) & 0xFFU).to_byte())
  }
  Bytes::from_array(hdr_bytes)
}

///|
test "AFM binary Gwyddion GSF 1.0 round-trip, 4-byte NUL alignment, IEEE-754 LE f32, and units" {
  // Include 0.0 as first sample (0x00 0x00 0x00 0x00) to verify NUL padding does NOT eat payload zeros,
  // plus exact IEEE-754 values 1.0 (00 00 80 3F) and -2.5 (00 00 20 C0).
  let z = [0.0, 1.0, -2.5, 0.39, 42.25, -0.125]
  let img = @afm.AfmImage::new(3, 2, 150.0, 100.0, z)
  let raw = img.to_gsf_bytes()

  // 1. Verify exact magic bytes "Gwyddion Simple Field 1.0\n"
  let magic = "Gwyddion Simple Field 1.0\n"
  let mut m_idx = 0
  for ch in magic {
    assert_eq(raw[m_idx], ch.to_int().to_byte())
    m_idx += 1
  }

  // 2. Verify 1..4 NUL padding bytes aligning payload to a 4-byte boundary
  let mut nul_pos = -1
  for i = m_idx; i < raw.length(); i = i + 1 {
    if raw[i] == b'\x00' {
      nul_pos = i
      break
    }
  }
  assert_true(nul_pos > m_idx)
  let pad = 4 - nul_pos % 4
  assert_true(pad >= 1 && pad <= 4)
  let data_off = nul_pos + pad
  assert_eq(data_off % 4, 0)
  for i = nul_pos; i < data_off; i = i + 1 {
    assert_eq(raw[i], b'\x00')
  }
  assert_eq(raw.length() - data_off, z.length() * 4)

  // 3. Verify exact IEEE-754 little-endian float32 byte encoding of z[0]=0.0, z[1]=1.0, z[2]=-2.5
  // 0.0f -> 00 00 00 00
  assert_eq(raw[data_off], b'\x00')
  assert_eq(raw[data_off + 1], b'\x00')
  assert_eq(raw[data_off + 2], b'\x00')
  assert_eq(raw[data_off + 3], b'\x00')
  // 1.0f -> 00 00 80 3F
  assert_eq(raw[data_off + 4], b'\x00')
  assert_eq(raw[data_off + 5], b'\x00')
  assert_eq(raw[data_off + 6], b'\x80')
  assert_eq(raw[data_off + 7], b'\x3F')
  // -2.5f -> 00 00 20 C0
  assert_eq(raw[data_off + 8], b'\x00')
  assert_eq(raw[data_off + 9], b'\x00')
  assert_eq(raw[data_off + 10], b'\x20')
  assert_eq(raw[data_off + 11], b'\xC0')

  // 4. Round-trip parse via parse_gsf_bytes
  let parsed = @afm.parse_gsf_bytes(raw)
  assert_eq(parsed.nx, 3)
  assert_eq(parsed.ny, 2)
  assert_true(afm_approx(parsed.width_nm, 150.0, 1.0e-9))
  assert_true(afm_approx(parsed.height_nm, 100.0, 1.0e-9))
  for i = 0; i < z.length(); i = i + 1 {
    assert_true(afm_approx(parsed.z_nm[i], z[i], 1.0e-5))
  }

  // 5. Verify all 4 NUL padding lengths (pad = 1, 2, 3, 4) with varied header titles
  for extra = 0; extra < 4; extra = extra + 1 {
    let mut pad_title = "T"
    for _j = 0; _j < extra; _j = _j + 1 {
      pad_title = pad_title + "x"
    }
    let hdr = "Gwyddion Simple Field 1.0\nXRes = 2\nYRes = 1\nXReal = 20\nYReal = 10\nXYUnits = nm\nZUnits = nm\nTitle = \{pad_title}\n"
    let b = build_raw_gsf(hdr, [0.0, 3.25])
    let img_p = @afm.parse_gsf_bytes(b)
    assert_true(afm_approx(img_p.get(0, 0), 0.0, 1.0e-6))
    assert_true(afm_approx(img_p.get(1, 0), 3.25, 1.0e-6))
  }

  // 6. Unit conversions in binary GSF: meters (m), micrometers (µm / μm / um), nanometers (nm), Angstroms (Å)
  let si_m_hdr = "Gwyddion Simple Field 1.0\nXRes = 2\nYRes = 2\nXReal = 1.0e-6\nYReal = 2.0e-6\nXYUnits = m\nZUnits = m\nTitle = SI Meters\n"
  let si_m = @afm.parse_gsf_bytes(
    build_raw_gsf(si_m_hdr, [0.0, 1.0e-9, 2.5e-9, 5.0e-9]),
  )
  assert_true(afm_approx(si_m.width_nm, 1000.0, 1.0e-6))
  assert_true(afm_approx(si_m.height_nm, 2000.0, 1.0e-6))
  assert_true(afm_approx(si_m.get(1, 0), 1.0, 1.0e-5))
  assert_true(afm_approx(si_m.get(1, 1), 5.0, 1.0e-5))

  let unicode_hdr = "Gwyddion Simple Field 1.0\nXRes = 2\nYRes = 1\nXReal = 0.5\nYReal = 0.25\nXYUnits = µm\nZUnits = Å\n"
  let uni = @afm.parse_gsf_bytes(build_raw_gsf(unicode_hdr, [3.9, 7.8]))
  assert_true(afm_approx(uni.width_nm, 500.0, 1.0e-6))
  assert_true(afm_approx(uni.height_nm, 250.0, 1.0e-6))
  assert_true(afm_approx(uni.get(0, 0), 0.39, 1.0e-5))
  assert_true(afm_approx(uni.get(1, 0), 0.78, 1.0e-5))

  let greek_um_hdr = "Gwyddion Simple Field 1.0\nXRes = 1\nYRes = 1\nXReal = 1.2\nYReal = 1.2\nXYUnits = μm\nZUnits = pm\n"
  let greek = @afm.parse_gsf_bytes(build_raw_gsf(greek_um_hdr, [500.0]))
  assert_true(afm_approx(greek.width_nm, 1200.0, 1.0e-6))
  assert_true(afm_approx(greek.get(0, 0), 0.5, 1.0e-5))
}

///|
test "AFM strict physical unit validation rejects unknown units" {
  // Unknown XYUnits in binary GSF must raise InvalidFormat
  let bad_xy_hdr = "Gwyddion Simple Field 1.0\nXRes = 2\nYRes = 1\nXReal = 10\nYReal = 10\nXYUnits = parsecs\nZUnits = nm\n"
  let bad_xy_failed = try {
    let _ = @afm.parse_gsf_bytes(build_raw_gsf(bad_xy_hdr, [1.0, 2.0]))
    false
  } catch {
    @afm.InvalidFormat(_) => true
    _ => false
  }
  assert_true(bad_xy_failed)

  // Unknown ZUnits (e.g. non-length voltage unit "V") in binary GSF must raise InvalidFormat
  let bad_z_hdr = "Gwyddion Simple Field 1.0\nXRes = 2\nYRes = 1\nXReal = 10\nYReal = 10\nXYUnits = nm\nZUnits = V\n"
  let bad_z_failed = try {
    let _ = @afm.parse_gsf_bytes(build_raw_gsf(bad_z_hdr, [1.0, 2.0]))
    false
  } catch {
    @afm.InvalidFormat(_) => true
    _ => false
  }
  assert_true(bad_z_failed)

  // Unknown unit in ASCII grid must also raise InvalidFormat
  let bad_ascii =
    #|Gwyddion Simple Field 1.0
    #|XRes = 2
    #|YRes = 1
    #|XReal = 10
    #|YReal = 10
    #|XYUnits = furlongs
    #|ZUnits = nm
    #|1.0 2.0
    #|
  let bad_ascii_failed = try {
    let _ = @afm.from_ascii_grid(bad_ascii)
    false
  } catch {
    @afm.InvalidFormat(_) => true
    _ => false
  }
  assert_true(bad_ascii_failed)

  // Bad magic header must raise InvalidFormat
  let bad_magic_failed = try {
    let _ = @afm.parse_gsf_bytes(b"NOT A GSF FILE\x00\x00\x00\x00")
    false
  } catch {
    @afm.InvalidFormat(_) => true
    _ => false
  }
  assert_true(bad_magic_failed)
}

///|
test "AFM leveling, row alignment, scar removal, and SrTiO3 0.39 nm step height" {
  // 1. Tilted + bowed + scanline-drifted flat surface -> zero residual roughness
  let nx = 48
  let ny = 48
  let flat_distorted : Array[Double] = Array::make(nx * ny, 0.0)
  for y = 0; y < ny; y = y + 1 {
    let yn = y.to_double() / (ny - 1).to_double() - 0.5
    // Deterministic per-row piezo Z-drift
    let row_drift = 1.7 * @math.sin(y.to_double() * 1.37) +
      0.4 * (y % 5 - 2).to_double()
    for x = 0; x < nx; x = x + 1 {
      let xn = x.to_double() / (nx - 1).to_double() - 0.5
      let plane_and_bow = 5.2 +
        8.4 * xn -
        6.1 * yn +
        3.5 * xn * xn -
        2.2 * xn * yn +
        4.1 * yn * yn
      flat_distorted[y * nx + x] = plane_and_bow + row_drift
    }
  }
  let img_bow = @afm.AfmImage::new(nx, ny, 480.0, 480.0, flat_distorted)
  let leveled_poly = @afm.level_polynomial(img_bow, order=2)
  let aligned_flat = @afm.align_rows_median(leveled_poly)
  let flat_rough = @afm.surface_roughness(aligned_flat)
  assert_true(flat_rough.sq_nm < 1.0e-9)
  assert_true(flat_rough.sa_nm < 1.0e-9)

  // 2. SrTiO3 unit-cell terrace (0.39 nm step) with 2D x+y tilt and per-row scanline drift:
  //    symmetric mesa terrace [nx/4, 3*nx/4) is orthogonal to linear tilt, so
  //    level_plane + align_rows_median restores exact 0.39 nm step height and zero terrace roughness
  let sto_data : Array[Double] = Array::make(nx * ny, 0.0)
  for y = 0; y < ny; y = y + 1 {
    let yn = y.to_double() / (ny - 1).to_double() - 0.5
    let row_drift = 2.3 * @math.cos(y.to_double() * 0.83) +
      0.8 * (y % 7 - 3).to_double()
    for x = 0; x < nx; x = x + 1 {
      let xn = x.to_double() / (nx - 1).to_double() - 0.5
      let step_z = if x >= nx / 4 && x < 3 * nx / 4 { 0.39 } else { 0.0 }
      let tilt_2d = 4.5 + 7.4 * xn + 9.2 * yn
      sto_data[y * nx + x] = step_z + tilt_2d + row_drift
    }
  }
  let sto_raw = @afm.AfmImage::new(nx, ny, 480.0, 480.0, sto_data)
  let sto_leveled = @afm.align_rows_median(@afm.level_plane(sto_raw))
  let prof = @afm.extract_line_profile(
    sto_leveled,
    10.0,
    240.0,
    230.0,
    240.0,
    samples=160,
    strip_width_px=5,
  )
  let step = @afm.measure_step_height(prof, split_fraction=0.5)
  assert_true(afm_approx(step.step_height_nm, 0.39, 1.0e-6))

  // Verify zero residual roughness on each terrace independently
  let left_z : Array[Double] = []
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx / 4; x = x + 1 {
      left_z.push(sto_leveled.get(x, y))
    }
  }
  let left_terrace = @afm.AfmImage::new(nx / 4, ny, 120.0, 480.0, left_z)
  assert_true(@afm.surface_roughness(left_terrace).sq_nm < 1.0e-9)

  // 3. Per-row polynomial detrending removes independent per-row tilt
  let row_tilt : Array[Double] = Array::make(nx * ny, 0.0)
  for y = 0; y < ny; y = y + 1 {
    let slope = (y - ny / 2).to_double() * 0.15
    let offset = (y % 4).to_double() * 1.2
    for x = 0; x < nx; x = x + 1 {
      row_tilt[y * nx + x] = offset + slope * x.to_double()
    }
  }
  let img_rt = @afm.AfmImage::new(nx, ny, 480.0, 480.0, row_tilt)
  let detrended = @afm.align_rows_poly(img_rt, order=1)
  assert_true(@afm.surface_roughness(detrended).sq_nm < 1.0e-9)

  // 4. Horizontal scar detection and vertical neighbor interpolation
  let scar_data : Array[Double] = Array::make(nx * ny, 1.0)
  for x = 10; x < 38; x = x + 1 {
    scar_data[20 * nx + x] = 15.0 // sharp horizontal tip-skip scar
  }
  let img_scar = @afm.AfmImage::new(nx, ny, 480.0, 480.0, scar_data)
  let cleaned = @afm.remove_scars(img_scar, threshold_sigma=3.5)
  assert_true(@afm.surface_roughness(cleaned).sq_nm < 1.0e-9)
}

///|
test "AFM ISO 25178 surface roughness on sinusoidal and Gaussian surfaces" {
  // 1. Exact sinusoidal wave z(x) = A * sin(2*pi*k*x/nx), k = 4 full periods:
  //    Sa = 2*A/pi, Sq = A/sqrt(2), Sz = 2*A, Sp = Sv = A, Ssk = 0, Sku = 1.5
  let nx = 128
  let ny = 16
  let amp = 4.0
  let sin_z : Array[Double] = Array::make(nx * ny, 0.0)
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      let phase = 2.0 * @math.PI * 4.0 * x.to_double() / nx.to_double()
      sin_z[y * nx + x] = 10.0 + amp * @math.sin(phase)
    }
  }
  let sin_img = @afm.AfmImage::new(nx, ny, 1280.0, 160.0, sin_z)
  let sr = @afm.surface_roughness(sin_img)
  assert_true(afm_approx(sr.mean_nm, 10.0, 1.0e-9))
  assert_true(afm_approx(sr.sa_nm, 2.0 * amp / @math.PI, 0.02))
  assert_true(afm_approx(sr.sq_nm, amp / 2.0.sqrt(), 1.0e-9))
  assert_true(afm_approx(sr.sz_nm, 2.0 * amp, 1.0e-9))
  assert_true(afm_approx(sr.sp_nm, amp, 1.0e-9))
  assert_true(afm_approx(sr.sv_nm, amp, 1.0e-9))
  assert_true(afm_approx(sr.skewness, 0.0, 1.0e-9))
  assert_true(afm_approx(sr.kurtosis, 1.5, 1.0e-9))

  // 2. Deterministic pseudo-Gaussian rough surface via Box-Muller transform:
  //    verify Sq ~ sigma, Sa ~ sigma * sqrt(2/pi), Ssk ~ 0, Sku ~ 3.0
  let gn = 100
  let sigma = 2.5
  let gauss_z : Array[Double] = Array::make(gn * gn, 0.0)
  let mut state : UInt64 = 123456789UL
  let next_u = fn() -> Double {
    state = state * 6364136223846793005UL + 1442695040888963407UL
    let bits = (state >> 11) & 0x1FFFFFFFFFFFFFUL
    (bits.to_double() + 0.5) / 9007199254740992.0
  }
  for i = 0; i < gn * gn; i = i + 2 {
    let u1 = next_u()
    let u2 = next_u()
    let r = (-2.0 * @math.ln(u1)).sqrt()
    let theta = 2.0 * @math.PI * u2
    gauss_z[i] = sigma * r * @math.cos(theta)
    if i + 1 < gn * gn {
      gauss_z[i + 1] = sigma * r * @math.sin(theta)
    }
  }
  let gauss_img = @afm.AfmImage::new(gn, gn, 1000.0, 1000.0, gauss_z)
  let gr = @afm.surface_roughness(gauss_img)
  assert_true(afm_approx(gr.sq_nm, sigma, 0.12))
  assert_true(afm_approx(gr.sa_nm, sigma * (2.0 / @math.PI).sqrt(), 0.12))
  assert_true(gr.skewness.abs() < 0.15)
  assert_true(afm_approx(gr.kurtosis, 3.0, 0.25))
}

///|
test "AFM nano-islands grain detection and HHCF correlation length" {
  // 1. Synthetic 100x100 nm image (1 nm/px) with 4 circular nano-islands (r = 8 nm, h = 5.0 nm)
  let nx = 100
  let ny = 100
  let z : Array[Double] = Array::make(nx * ny, 0.0)
  let centers = [(25.0, 25.0), (75.0, 25.0), (25.0, 75.0), (75.0, 75.0)]
  let radius = 8.0
  let mut expected_pixels = 0
  for y = 0; y < ny; y = y + 1 {
    for x = 0; x < nx; x = x + 1 {
      let mut inside = false
      for c in centers {
        let dx = x.to_double() - c.0
        let dy = y.to_double() - c.1
        if dx * dx + dy * dy <= radius * radius {
          inside = true
        }
      }
      if inside {
        z[y * nx + x] = 5.0
        expected_pixels += 1
      }
    }
  }
  let img = @afm.AfmImage::new(nx, ny, 100.0, 100.0, z)
  let stats = @afm.detect_grains(img, min_pixels=4)
  assert_eq(stats.count, 4)
  assert_true(afm_approx(stats.mean_diameter_nm, 2.0 * radius, 0.4))
  assert_true(afm_approx(stats.mean_height_nm, 5.0, 1.0e-9))
  let expected_cov = 100.0 * expected_pixels.to_double() / (nx * ny).to_double()
  assert_true(afm_approx(stats.coverage_pct, expected_cov, 1.0e-9))
  for g in stats.grains {
    assert_true(afm_approx(g.max_height_nm, 5.0, 1.0e-9))
    assert_true(afm_approx(g.equiv_diameter_nm, 2.0 * radius, 0.4))
  }

  // 2. HHCF on smoothly correlated surface: H(r) rises monotonically at small lags
  //    and saturates near 2 * sigma^2 with finite positive correlation length xi and alpha in (0, 1]
  let hn = 80
  let hz : Array[Double] = Array::make(hn * hn, 0.0)
  for y = 0; y < hn; y = y + 1 {
    for x = 0; x < hn; x = x + 1 {
      let xd = x.to_double()
      let yd = y.to_double()
      hz[y * hn + x] = @math.sin(2.0 * @math.PI * xd / 20.0) *
        @math.cos(2.0 * @math.PI * yd / 20.0) +
        0.5 * @math.sin(2.0 * @math.PI * (xd + yd) / 25.0)
    }
  }
  let himg = @afm.AfmImage::new(hn, hn, 800.0, 800.0, hz)
  let hhcf = @afm.height_height_correlation(himg, max_lag_px=30)
  assert_eq(hhcf.r_nm.length(), 30)
  assert_eq(hhcf.h_r.length(), 30)
  assert_true(hhcf.h_r[0] < hhcf.h_r[4])
  assert_true(hhcf.xi_nm > 10.0 && hhcf.xi_nm < 150.0)
  assert_true(hhcf.alpha > 0.5 && hhcf.alpha <= 1.0)
}
