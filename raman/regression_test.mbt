///|
test "shift grid includes the stop value despite floating-point rounding" {
  let g = @raman.shift_grid(0.0, 0.7, 0.1)
  assert_eq(g.length(), 8)
  assert_true((g[7] - 0.7).abs() < 1.0e-9)
}
