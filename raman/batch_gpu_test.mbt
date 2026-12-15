///|
test "v0.4.0: batch_fit_gaussian_map recovers shifted Raman peak map" {
  let shift = Array::makei(41, fn(k) { 500.0 + k.to_double() })
  let n_spec = 6
  let spectra : Array[Array[Double]] = []
  let inits : Array[(Double, Double, Double, Double)] = []
  let fwhm_to_sig = 1.0 / (2.0 * (2.0 * @math.ln(2.0)).sqrt())
  for s = 0; s < n_spec; s = s + 1 {
    let amp = 80.0 + 10.0 * s.to_double()
    let center = 518.0 + 0.8 * s.to_double()
    let fwhm = 6.0 + 0.4 * s.to_double()
    let sig = fwhm * fwhm_to_sig
    let bg = 5.0 + s.to_double()
    let y = shift.map(fn(x) {
      let t = (x - center) / sig
      amp * @math.exp(-0.5 * t * t) + bg
    })
    spectra.push(y)
    inits.push((amp * 0.85, center + 1.0, fwhm * 1.15, bg * 0.8))
  }
  let res = @raman.batch_fit_gaussian_map(shift, spectra, inits, max_iter=35)
  assert_eq(res.centers_cm1.length(), n_spec)
  assert_true(res.backend.length() > 0)
  for s = 0; s < n_spec; s = s + 1 {
    assert_true((res.amplitudes[s] - (80.0 + 10.0 * s.to_double())).abs() < 0.5)
    assert_true((res.centers_cm1[s] - (518.0 + 0.8 * s.to_double())).abs() < 0.05)
    assert_true((res.fwhms_cm1[s] - (6.0 + 0.4 * s.to_double())).abs() < 0.1)
    assert_true((res.backgrounds[s] - (5.0 + s.to_double())).abs() < 0.3)
  }
}
