///|
test "v0.4.0: gaussian_blur_gpu preserves constant image and smooths impulse" {
  let nx = 16
  let ny = 16
  let const_img = @sem.SemImage::new(nx, ny, Array::make(nx * ny, 0.75))
  let blurred_const = @sem.gaussian_blur_gpu(const_img, sigma_px=1.2)
  assert_true((blurred_const.get(0, 0) - 0.75).abs() < 1.0e-4)
  assert_true((blurred_const.get(8, 8) - 0.75).abs() < 1.0e-4)

  let data = Array::make(nx * ny, 0.0)
  data[8 * nx + 8] = 1.0
  let imp = @sem.SemImage::new(nx, ny, data)
  let sm = @sem.gaussian_blur_gpu(imp, sigma_px=1.0)
  assert_true(sm.get(8, 8) < 0.5 && sm.get(8, 8) > 0.05)
  assert_true(sm.get(8, 9) > 0.01)
}
