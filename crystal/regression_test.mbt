///|
test "SHELXL-97 CIFs with site-symmetry-order multiplicities parse" {
  let cif =
    #|data_test
    #|_cell_length_a 7.0
    #|_cell_length_b 8.0
    #|_cell_length_c 9.0
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 100.0
    #|_cell_angle_gamma 90
    #|_symmetry_space_group_name_H-M 'P 21/c'
    #|loop_
    #|_symmetry_equiv_pos_as_xyz
    #|'x, y, z'
    #|'-x, y+1/2, -z+1/2'
    #|'-x, -y, -z'
    #|'x, -y-1/2, z-1/2'
    #|loop_
    #|_atom_site_label
    #|_atom_site_type_symbol
    #|_atom_site_fract_x
    #|_atom_site_fract_y
    #|_atom_site_fract_z
    #|_atom_site_U_iso_or_equiv
    #|_atom_site_adp_type
    #|_atom_site_occupancy
    #|_atom_site_symmetry_multiplicity
    #|_atom_site_calc_flag
    #|Cu1 Cu 0.5000 0.5000 0.5000 0.0245(2) Uani 1 2 d
    #|O1 O 0.6372(3) 0.3471(3) 0.6227(3) 0.0315(6) Uani 1 1 d
  let s = @crystal.CrystalStructure::from_cif(cif)
  assert_eq(s.space_group.number, 14)
  assert_eq(s.num_sites(), 6)
}

///|
test "CIFs starting with a data_global block select the structure block" {
  let cif =
    #|data_global
    #|_journal_name_full 'Acta Crystallographica Section E'
    #|_publ_contact_author_name 'A. Author'
    #|data_I
    #|_cell_length_a 5.64
    #|_cell_length_b 5.64
    #|_cell_length_c 5.64
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 90
    #|_symmetry_space_group_name_H-M 'F m -3 m'
    #|loop_
    #|_atom_site_label
    #|_atom_site_fract_x
    #|_atom_site_fract_y
    #|_atom_site_fract_z
    #|Na1 0 0 0
    #|Cl1 0.5 0.5 0.5
  let s = @crystal.CrystalStructure::from_cif(cif)
  assert_eq(s.space_group.number, 225)
  let all = @crystal.parse_cif_structures(cif)
  assert_eq(all.length(), 1)
}

///|
test "detect_space_group transforms anisotropic ADPs into the standard basis" {
  // Pnma given in a cyclically permuted P1 cell (a', b', c') = (b, c, a).
  let lat = @crystal.Lattice::orthorhombic(5.57, 7.85, 5.53)
  let s = @crystal.CrystalStructure::new(
    "pnma",
    lat,
    @crystal.SpaceGroup::from_number(62),
    [
      @crystal.Site::single("A", "Ca", @crystal.Vec3::new(0.05, 0.25, 0.99)),
      @crystal.Site::single("B", "Ti", @crystal.Vec3::new(0.0, 0.0, 0.5)),
      @crystal.Site::single("O1", "O", @crystal.Vec3::new(0.47, 0.25, 0.09)),
      @crystal.Site::single("O2", "O", @crystal.Vec3::new(0.29, 0.04, 0.71)),
    ],
  )
  let exp = s.expanded_sites()
  let plat = @crystal.Lattice::from_vectors(
    lat.b_vec(),
    lat.c_vec(),
    lat.a_vec(),
  )
  let sites : Array[@crystal.Site] = []
  for i = 0; i < exp.length(); i = i + 1 {
    let e = exp[i]
    // Ti: U11 = 0.001, U22 = 0.002, U33 = 0.030 in the original (standard) abc basis,
    // i.e. (0.002, 0.030, 0.001) in the permuted basis.
    let au : @crystal.AnisoU? = if e.occupancies[0].species.element.symbol ==
      "Ti" {
      Some(@crystal.AnisoU::new(0.002, 0.030, 0.001, 0.0, 0.0, 0.0))
    } else {
      None
    }
    sites.push(
      @crystal.Site::mixed(
        "\{e.label}_\{i}",
        e.occupancies,
        @crystal.Vec3::new(e.frac.y, e.frac.z, e.frac.x),
        b_iso=e.b_iso,
        aniso_u=au,
      ),
    )
  }
  let p1 = @crystal.CrystalStructure::new(
    "p1",
    plat,
    @crystal.SpaceGroup::from_hall_number(1),
    sites,
  )
  let ds = @crystal.detect_space_group(p1)
  assert_eq(ds.number, 62)
  let mut found = false
  for a in ds.asymmetric_sites {
    match a.aniso_u {
      Some(u) => {
        found = true
        assert_true((u.u11 - 0.001).abs() < 1.0e-6)
        assert_true((u.u22 - 0.002).abs() < 1.0e-6)
        assert_true((u.u33 - 0.030).abs() < 1.0e-6)
      }
      None => ()
    }
  }
  assert_true(found)
}

///|
test "monoclinic groups without cell choices standardize to unique axis b" {
  // P2_1 (unique axis b) given with permuted axes (a', b', c') = (b, c, a).
  let lat = @crystal.Lattice::monoclinic(6.0, 7.0, 8.0, 101.0)
  let s = @crystal.CrystalStructure::new(
    "p21",
    lat,
    @crystal.SpaceGroup::from_number(4),
    [
      @crystal.Site::single("C", "K", @crystal.Vec3::new(0.3, 0.63, 0.81)),
      @crystal.Site::single("A", "Na", @crystal.Vec3::new(0.1, 0.2, 0.3)),
      @crystal.Site::single("B", "Cl", @crystal.Vec3::new(0.4, 0.7, 0.05)),
    ],
  )
  let exp = s.expanded_sites()
  let plat = @crystal.Lattice::from_vectors(
    lat.b_vec(),
    lat.c_vec(),
    lat.a_vec(),
  )
  let sites : Array[@crystal.Site] = []
  for i = 0; i < exp.length(); i = i + 1 {
    let e = exp[i]
    sites.push(
      @crystal.Site::mixed(
        "\{e.label}_\{i}",
        e.occupancies,
        @crystal.Vec3::new(e.frac.y, e.frac.z, e.frac.x),
        b_iso=e.b_iso,
      ),
    )
  }
  let p1 = @crystal.CrystalStructure::new(
    "p1",
    plat,
    @crystal.SpaceGroup::from_hall_number(1),
    sites,
  )
  let ds = @crystal.detect_space_group(p1)
  assert_eq(ds.number, 4)
  assert_eq(ds.hall_number, @crystal.SpaceGroup::from_number(4).hall_number)
}

///|
test "Hall 2' / 2\" axes follow Hall (1981) for a preceding z axis" {
  let (_, ops) = @crystal.parse_hall_symbol("P 2c 2'")
  let xyz = ops.map(fn(op) { op.to_xyz() })
  assert_true(xyz.contains("-y, -x, -z"))
  let (_, ops2) = @crystal.parse_hall_symbol("P 2c 2\"")
  let xyz2 = ops2.map(fn(op) { op.to_xyz() })
  assert_true(xyz2.contains("y, x, -z"))
}

///|
test "three-digit decimal translations snap to thirds and malformed xyz raises" {
  let ops = [
    "x,y,z", "-y,x-y,z", "-x+y,-x,z", "x+0.667,y+0.333,z+0.333", "x+0.333,y+0.667,z+0.667",
  ]
  let sg = @crystal.SpaceGroup::from_xyz_ops(ops)
  assert_eq(sg.number, 146)
  let raised = try {
    let _ = @crystal.SymOp::parse_xyz("x+-1/2, y, z")
    false
  } catch {
    @crystal.InvalidSymOp(_) => true
    _ => false
  }
  assert_true(raised)
}

///|
test "principal_axes returns ADP eigenvectors, not just eigenvalues" {
  let lat = @crystal.Lattice::cubic(5.0)
  let check = fn(u : @crystal.AnisoU, big : Int32) raise {
    let axes = u.principal_axes(lat)
    assert_true((axes[2].0 - 0.05).abs() < 1.0e-9)
    let e = axes[2].1
    let comp = [e.x.abs(), e.y.abs(), e.z.abs()]
    assert_true((comp[big] - 1.0).abs() < 1.0e-9)
    let (u0, u1, u2) = u.principal_u(lat)
    assert_true(u0 <= u1 && u1 <= u2)
  }
  check(@crystal.AnisoU::new(0.05, 0.01, 0.01, 0.0, 0.0, 0.0), 0)
  check(@crystal.AnisoU::new(0.01, 0.05, 0.01, 0.0, 0.0, 0.0), 1)
  // Off-diagonal U12 tilts the major axis to the [110] diagonal.
  let tilted = @crystal.AnisoU::new(0.03, 0.03, 0.01, 0.02, 0.0, 0.0)
  let axes = tilted.principal_axes(lat)
  assert_true((axes[2].0 - 0.05).abs() < 1.0e-9)
  assert_true((axes[2].1.x.abs() - 0.5.sqrt()).abs() < 1.0e-9)
  assert_true((axes[2].1.y.abs() - 0.5.sqrt()).abs() < 1.0e-9)
}
