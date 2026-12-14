///|
test "neutron SLD distinguishes deuterium from hydrogen" {
  let s = @crystal.CrystalStructure::new(
    "D-lattice",
    @crystal.Lattice::cubic(5.0),
    @crystal.SpaceGroup::from_number(1),
    [@crystal.Site::single("D1", "D", @crystal.Vec3::new(0.0, 0.0, 0.0))],
  )
  let sld = @xrr.neutron_sld_from_structure(s)
  assert_true((sld - 10.0 * 6.671 / 125.0).abs() < 1.0e-9)
}

///|
test "absorbing ambient never yields R > 1" {
  let amb = @xrr.Layer::new("liquid", 0.0, 9.4, sld_imag=0.05)
  let sub = @xrr.Layer::substrate("Si", 20.1, sld_imag=0.0)
  for q in [0.02, 0.05, 0.1, 0.2] {
    let r = @xrr.reflectivity_point(q, amb, [], sub)
    assert_true(r >= 0.0 && r <= 1.0)
  }
}

///|
test "reflectivity fit accepts count-scaled data and large backgrounds" {
  let air = @xrr.Layer::vacuum()
  let film = @xrr.Layer::new(
    "TiO2",
    120.0,
    34.0,
    sld_imag=1.2,
    roughness_angstrom=4.5,
  )
  let si = @xrr.Layer::substrate(
    "Si",
    20.1,
    sld_imag=0.46,
    roughness_angstrom=2.0,
  )
  let qz = @xrr.qz_grid(0.01, 0.35, 120)
  let init = @xrr.Layer::new(
    "TiO2",
    115.0,
    32.0,
    sld_imag=1.2,
    roughness_angstrom=3.0,
  )
  let r_counts = @xrr.simulate_reflectivity(
    qz,
    air,
    [film],
    si,
    scale=1.0e5,
    background=2.0,
  )
  let fit = @xrr.fit_reflectivity(
    qz,
    r_counts,
    air,
    [init],
    si,
    scale=1.0e5,
    background=2.0,
  )
  assert_true((fit.layers[0].thickness_angstrom - 120.0).abs() < 0.5)
  let r_bg = @xrr.simulate_reflectivity(qz, air, [film], si, background=0.5)
  let _ = @xrr.fit_reflectivity(qz, r_bg, air, [init], si, background=0.5)
}
