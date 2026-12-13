///|
fn tem_approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "TEM electron wavelength, Mott-Bethe scattering, SAED, and stereographic projection" {
  // 1. Relativistic electron wavelength at standard TEM voltages
  assert_true(
    tem_approx(@tem.electron_wavelength_angstrom(120.0), 0.03349, 2.0e-5),
  )
  assert_true(
    tem_approx(@tem.electron_wavelength_angstrom(200.0), 0.02508, 2.0e-5),
  )
  assert_true(
    tem_approx(@tem.electron_wavelength_angstrom(300.0), 0.01969, 2.0e-5),
  )

  // 2. Mott-Bethe form factor positivity and smooth s=0 limit
  let si_el = @crystal.Element::from_symbol("Si")
  let fe0 = @tem.electron_form_factor(si_el, 0.0)
  let fe1 = @tem.electron_form_factor(si_el, 0.25)
  let fe2 = @tem.electron_form_factor(si_el, 0.6)
  assert_true(fe0 > fe1 && fe1 > fe2 && fe2 > 0.0)

  // 3. Silicon [1 1 0] SAED at 200 kV: diamond extinctions + exact (1 -1 1) d-spacing
  let si = @crystal.CrystalStructure::new(
    "Si",
    @crystal.Lattice::cubic(5.431),
    @crystal.SpaceGroup::from_number(227),
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
        b_iso=0.45,
      ),
    ],
  )
  let saed = @tem.simulate_saed(
    si,
    (1, 1, 0),
    config=@tem.SaedConfig::default(voltage_kv=200.0, g_max=0.9),
  )
  let mut has_111 = false
  let mut has_220 = false
  let mut has_002_forbidden = false
  for sp in saed.spots {
    if sp.h == 1 && sp.k == -1 && sp.l == 1 {
      has_111 = true
      assert_true(tem_approx(sp.d_spacing, 5.431 / 3.0.sqrt(), 1.0e-4))
    }
    if sp.h == 2 && sp.k == -2 && sp.l == 0 {
      has_220 = true
    }
    if sp.h == 0 && sp.k == 0 && sp.l == 2 {
      has_002_forbidden = true
    }
  }
  assert_true(has_111)
  assert_true(has_220)
  assert_true(!has_002_forbidden) // diamond-glide forbidden!

  // 4. Interplanar / inter-directional angles & stereographic projection
  let lat_c = @crystal.Lattice::cubic(5.431)
  assert_true(
    tem_approx(
      @tem.interplanar_angle_deg(lat_c, 1, 0, 0, 1, 1, 1),
      54.7356,
      1.0e-3,
    ),
  )
  assert_true(
    tem_approx(
      @tem.interplanar_angle_deg(lat_c, 1, -1, 1, 1, -1, -1),
      70.5288,
      1.0e-3,
    ),
  )
  let stereo = @tem.stereographic_projection(lat_c, (0, 0, 1), max_index=2)
  assert_true(stereo.poles.length() >= 15)
  for p in stereo.poles {
    assert_true(p.x * p.x + p.y * p.y <= 1.0 + 1.0e-6)
  }
  let wulff = @tem.wulff_net_curves(step_deg=15.0)
  assert_true(wulff.length() >= 16)
}
