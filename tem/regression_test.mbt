///|
test "Mott-Bethe electron form factor is continuous at small s" {
  for z = 1; z <= 92; z = z + 1 {
    let el = @crystal.Element::from_z(z) catch { _ => continue }
    let f0 = @tem.electron_form_factor(el, 0.0) catch { _ => continue }
    let f1 = @tem.electron_form_factor(el, 2.0e-5)
    let f2 = @tem.electron_form_factor(el, 0.005)
    assert_true((f1 - f0).abs() < 1.0e-3 * f0)
    assert_true(f2 <= f0 * 1.0001 && f2 > 0.8 * f0)
  }
}
