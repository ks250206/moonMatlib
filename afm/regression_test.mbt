///|
test "grain centroids and line profiles use pixel-center coordinates" {
  // 10x4 px over 100x40 nm: a whole-image grain is centred at (50, 20) nm.
  let img = @afm.AfmImage::new(10, 4, 100.0, 40.0, Array::make(40, 1.0))
  let g = @afm.detect_grains(img, threshold_nm=Some(0.5), min_pixels=1)
  assert_true((g.grains[0].centroid_x_nm - 50.0).abs() < 1.0e-9)
  assert_true((g.grains[0].centroid_y_nm - 20.0).abs() < 1.0e-9)
  // z = pixel column index; pixel i is centred at (i + 0.5) * 10 nm.
  let ramp = @afm.AfmImage::new(
    10,
    4,
    100.0,
    40.0,
    Array::makei(40, fn(i) { (i % 10).to_double() }),
  )
  let lp = @afm.extract_line_profile(ramp, 0.0, 20.0, 100.0, 20.0, samples=11)
  assert_true((lp.height_nm[5] - 4.5).abs() < 1.0e-9)
  assert_true((lp.height_nm[9] - 8.5).abs() < 1.0e-9)
}

///|
test "flat surfaces with a height offset report zero skewness and kurtosis" {
  let img = @afm.AfmImage::new(4, 4, 1.0, 1.0, Array::make(16, 1000.1))
  let r = @afm.surface_roughness(img)
  assert_eq(r.skewness, 0.0)
  assert_eq(r.kurtosis, 0.0)
  let img2 = @afm.AfmImage::new(5, 3, 1.0, 1.0, Array::make(15, 1234.567))
  let r2 = @afm.surface_roughness(img2)
  assert_eq(r2.skewness, 0.0)
  assert_eq(r2.kurtosis, 0.0)
}

///|
test "HHCF with non-square pixels does not mix X and Y distances" {
  // z = cos(k x) + cos(k y): axial H(r) = 1 - cos(k r) exactly along X and Y.
  let k = 0.5
  let n = 64
  let dx = 1.0
  let dy = 2.0
  let z = Array::makei(n * n, fn(i) {
    let x = (i % n).to_double() * dx
    let y = (i / n).to_double() * dy
    @math.cos(k * x) + @math.cos(k * y)
  })
  let img = @afm.AfmImage::new(n, n, n.to_double() * dx, n.to_double() * dy, z)
  let h = @afm.height_height_correlation(img, max_lag_px=3)
  for i = 0; i < 3; i = i + 1 {
    let r = h.r_nm[i]
    assert_true((r - (i + 1).to_double() * dx).abs() < 1.0e-9)
    let exact = 1.0 - @math.cos(k * r)
    assert_true((h.h_r[i] - exact).abs() < 0.05 * exact)
  }
}
