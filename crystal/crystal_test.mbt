///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "lattice metrics, reciprocal space, d-spacing, and triclinic periodic distance" {
  // @crystal.Cubic Si
  let si_lat = @crystal.Lattice::cubic(5.43095)
  assert_true(approx(si_lat.volume, 160.187, 1.0e-2))
  assert_true(approx(si_lat.d_spacing(1, 1, 1), 5.43095 / 3.0.sqrt(), 1.0e-10))
  assert_true(approx(si_lat.d_spacing(2, 2, 0), 5.43095 / 8.0.sqrt(), 1.0e-10))
  assert_true(si_lat.matches_crystal_system(@crystal.Cubic))
  let rec = si_lat.reciprocal()
  assert_true(approx(rec.a, 1.0 / 5.43095, 1.0e-12))

  // @crystal.Hexagonal lattice: 1/d^2 = (4/3)*(h^2 + h*k + k^2)/a^2 + l^2/c^2
  let hex = @crystal.Lattice::hexagonal(4.7589, 12.991)
  assert_true(hex.matches_crystal_system(@crystal.Hexagonal))
  assert_true(hex.matches_crystal_system(@crystal.Trigonal))
  let expected_inv_d2 = 4.0 / 3.0 * (1.0 + 1.0 + 1.0) / (4.7589 * 4.7589) +
    4.0 / (12.991 * 12.991)
  assert_true(
    approx(hex.d_spacing(1, 1, 2), 1.0 / expected_inv_d2.sqrt(), 1.0e-10),
  )

  // Round-trip frac <-> cart on a general triclinic cell
  let tri = @crystal.Lattice::from_parameters(5.2, 6.1, 7.3, 76.5, 82.3, 108.4)
  let f = @crystal.Vec3::new(0.23, 0.77, 0.41)
  let c = tri.frac_to_cart(f)
  let f_back = tri.cart_to_frac(c)
  assert_true(approx(f_back.x, f.x, 1.0e-12))
  assert_true(approx(f_back.y, f.y, 1.0e-12))
  assert_true(approx(f_back.z, f.z, 1.0e-12))

  // Periodic minimum-image distance across a 120-degree hexagonal cell boundary
  // (0.5, 0.5, 0) vs (0, 0, 0): vector (0.5, 0.5, 0) has length 0.5*a = 2.0 (since gamma=120 => |a+b|=a)
  let hex2 = @crystal.Lattice::hexagonal(4.0, 6.0)
  let d_hex = hex2.periodic_distance(
    @crystal.Vec3::zero(),
    @crystal.Vec3::new(0.5, 0.5, 0.0),
  )
  assert_true(approx(d_hex, 2.0, 1.0e-10))
}

///|
test "exact @crystal.SymOp parsing, formatting, composition, and inverse" {
  let op1 = @crystal.SymOp::parse_xyz("-x+1/2, y+1/2, -z+1/4")
  let op2 = @crystal.SymOp::parse_xyz("y, -x+y, z+1/3")
  assert_eq(@crystal.SymOp::parse_xyz(op1.to_xyz()), op1)
  assert_eq(@crystal.SymOp::parse_xyz(op2.to_xyz()), op2)
  assert_true(op1.compose(op1.inverse()).is_identity())
  assert_true(op2.compose(op2.inverse()).is_identity())
  // Decimal snapping in CIF xyz strings
  let op_dec = @crystal.SymOp::parse_xyz("-x+0.5, y+0.333333, z+0.75")
  let op_frac = @crystal.SymOp::parse_xyz("-x+1/2, y+1/3, z+3/4")
  assert_eq(op_dec, op_frac)
}

///|
test "all 530 ITC space-group settings parse with exact expected group order and closure" {
  assert_eq(@crystal.spacegroup_table.length(), 530)
  for i = 1; i <= 530; i = i + 1 {
    let entry = @crystal.spacegroup_table[i - 1]
    let sg = @crystal.SpaceGroup::from_hall_number(i)
    assert_eq(sg.number, entry.number)
    assert_eq(sg.order(), entry.expected_order)
    // Verify identity and every inverse belong to the generated group
    let keys : Map[String, Bool] = Map([])
    let mut has_id = false
    for op in sg.operations {
      keys.set(op.canonical_key(), true)
      if op.is_identity() {
        has_id = true
      }
    }
    assert_true(has_id)
    for op in sg.operations {
      assert_true(keys.contains(op.inverse().canonical_key()))
    }
  }
}

///|
test "origin-shifted Hall symbols match ITC Vol. A (No. 151 and No. 178)" {
  // No. 151 P 31 1 2 ("P 31 2 (0 0 4)") must contain (-y, -x, -z+2/3) and (x, x-y, -z)
  let sg151 = @crystal.SpaceGroup::from_number(151)
  assert_eq(sg151.order(), 6)
  let expected_op = @crystal.SymOp::parse_xyz("-y, -x, -z+2/3")
  let expected_op2 = @crystal.SymOp::parse_xyz("x, x-y, -z")
  let mut found1 = false
  let mut found2 = false
  for op in sg151.operations {
    if op == expected_op {
      found1 = true
    }
    if op == expected_op2 {
      found2 = true
    }
  }
  assert_true(found1)
  assert_true(found2)

  // No. 178 P 61 2 2 ("P 61 2 (0 0 5)") must contain (-y, -x, -z+5/6)
  let sg178 = @crystal.SpaceGroup::from_number(178)
  assert_eq(sg178.order(), 12)
  let expected_178 = @crystal.SymOp::parse_xyz("-y, -x, -z+5/6")
  let mut found178 = false
  for op in sg178.operations {
    if op == expected_178 {
      found178 = true
    }
  }
  assert_true(found178)
}

///|
test "silicon Fd-3m (No. 227 origin 2): Wyckoff 8a, tetrahedral bonds, extinctions, and multiplicity" {
  let sg = @crystal.SpaceGroup::from_hm("Fd-3m") // default origin choice 2
  assert_eq(sg.number, 227)
  assert_eq(sg.choice, "2")
  assert_eq(sg.order(), 192)
  assert_true(sg.centrosymmetric)
  let lat = @crystal.Lattice::cubic(5.43095)
  let si_site = @crystal.Site::single(
    "Si1",
    "Si",
    @crystal.Vec3::new(0.125, 0.125, 0.125),
  )
  let si = @crystal.CrystalStructure::new("Silicon", lat, sg, [si_site])
  let expanded = si.expanded_sites()
  assert_eq(expanded.length(), 8)
  assert_true(approx(si.density_g_cm3(), 2.329, 5.0e-3))

  // @crystal.Site symmetry constraints: 8a is fixed (0 free directions)
  let c8a = sg.site_position_constraint(@crystal.Vec3::new(0.125, 0.125, 0.125))
  assert_eq(c8a.multiplicity, 8)
  assert_eq(c8a.free_directions.length(), 0)

  // Coordination: 4 nearest neighbors at sqrt(3)/4 * a
  let nn = si.neighbors(0, 2.6)
  assert_eq(nn.length(), 4)
  let expected_bond = 5.43095 * 3.0.sqrt() / 4.0
  for nb in nn {
    assert_true(approx(nb.distance, expected_bond, 1.0e-6))
  }

  // Systematic absences and powder multiplicities
  assert_true(sg.is_systematically_absent(1, 0, 0))
  assert_true(sg.is_systematically_absent(1, 1, 0))
  assert_true(sg.is_systematically_absent(2, 0, 0)) // d-glide forbids h00 with h != 4n
  assert_false(sg.is_systematically_absent(4, 0, 0))
  assert_false(sg.is_systematically_absent(1, 1, 1))
  assert_false(sg.is_systematically_absent(2, 2, 0))
  assert_false(sg.is_systematically_absent(3, 1, 1))
  assert_eq(sg.multiplicity_hkl(1, 1, 1), 8)
  assert_eq(sg.multiplicity_hkl(2, 2, 0), 12)
  assert_eq(sg.multiplicity_hkl(3, 1, 1), 24)
  assert_eq(sg.multiplicity_hkl(4, 0, 0), 6)
}

///|
test "corundum alpha-Al2O3 (R-3c:H No. 167): 30-atom cell, distorted octahedra, and 1D Wyckoff constraints" {
  let sg = @crystal.SpaceGroup::from_hm("R-3c:H")
  assert_eq(sg.number, 167)
  assert_eq(sg.order(), 36)
  assert_eq(sg.centering, @crystal.Rhombohedral)
  let lat = @crystal.Lattice::hexagonal(4.7589, 12.991)
  let al = @crystal.Site::single(
    "Al1",
    "Al3+",
    @crystal.Vec3::new(0.0, 0.0, 0.35216),
  )
  let ox = @crystal.Site::single(
    "O1",
    "O2-",
    @crystal.Vec3::new(0.30624, 0.0, 0.25),
  )
  let corundum = @crystal.CrystalStructure::new("Corundum", lat, sg, [al, ox])
  let expanded = corundum.expanded_sites()
  assert_eq(expanded.length(), 30)
  let comp = corundum.unit_cell_composition()
  assert_true(approx(comp.get("Al").unwrap(), 12.0, 1.0e-9))
  assert_true(approx(comp.get("O").unwrap(), 18.0, 1.0e-9))
  assert_true(approx(corundum.density_g_cm3(), 3.987, 1.0e-2))

  // Wyckoff constraints: 12c (0,0,z) has 1 free direction (z), 18e (x,0,1/4) has 1 free direction (x)
  let c_al = sg.site_position_constraint(@crystal.Vec3::new(0.0, 0.0, 0.35216))
  assert_eq(c_al.multiplicity, 12)
  assert_eq(c_al.free_directions.length(), 1)
  assert_true(approx(c_al.free_directions[0].z.abs(), 1.0, 1.0e-8))
  let c_o = sg.site_position_constraint(@crystal.Vec3::new(0.30624, 0.0, 0.25))
  assert_eq(c_o.multiplicity, 18)
  assert_eq(c_o.free_directions.length(), 1)
  assert_true(approx(c_o.free_directions[0].x.abs(), 1.0, 1.0e-8))

  // AlO6 distorted octahedron: 3 short bonds (~1.855 A) + 3 long bonds (~1.972 A)
  let nn_al = corundum.neighbors(0, 2.2)
  assert_eq(nn_al.length(), 6)
  assert_true(approx(nn_al[0].distance, 1.855, 0.01))
  assert_true(approx(nn_al[2].distance, 1.855, 0.01))
  assert_true(approx(nn_al[3].distance, 1.972, 0.01))
  assert_true(approx(nn_al[5].distance, 1.972, 0.01))

  // R-centering extinction (-h + k + l != 0 mod 3) and c-glide extinction
  assert_true(sg.is_systematically_absent(1, 0, 0))
  assert_false(sg.is_systematically_absent(0, 1, 2)) // -0 + 1 + 2 = 3 (012 is strong corundum peak!)
  assert_false(sg.is_systematically_absent(1, 0, 4)) // -1 + 0 + 4 = 3
  assert_true(sg.is_systematically_absent(0, 0, 3)) // c-glide: 00l requires l = 6n
  assert_false(sg.is_systematically_absent(0, 0, 6))
}

///|
test "rutile TiO2 (P4_2/mnm No. 136) and alpha-quartz SiO2 (P3_1 2 1 No. 152)" {
  // Rutile TiO2
  let sg_r = @crystal.SpaceGroup::from_hm("P 4_2/m n m")
  assert_eq(sg_r.number, 136)
  assert_eq(sg_r.order(), 16)
  let rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    sg_r,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
      ),
    ],
  )
  assert_eq(rutile.num_sites(), 6)
  assert_true(approx(rutile.density_g_cm3(), 4.249, 1.0e-2))
  assert_eq(rutile.coordination_number(0, 2.1), 6)
  // 4f site (x, x, 0) has 1 free direction along (1, 1, 0) / sqrt(2)
  let c_4f = sg_r.site_position_constraint(
    @crystal.Vec3::new(0.3048, 0.3048, 0.0),
  )
  assert_eq(c_4f.multiplicity, 4)
  assert_eq(c_4f.free_directions.length(), 1)
  assert_true(approx(c_4f.free_directions[0].x.abs(), 1.0 / 2.0.sqrt(), 1.0e-8))
  assert_true(approx(c_4f.free_directions[0].y.abs(), 1.0 / 2.0.sqrt(), 1.0e-8))
  assert_true(approx(c_4f.free_directions[0].z, 0.0, 1.0e-8))

  // Alpha-Quartz SiO2 (No. 152 P3_1 2 1, ITC standard: Si 3a at (x,0,1/3), O 6c at (x,y,z))
  let sg_q = @crystal.SpaceGroup::from_number(152)
  let quartz = @crystal.CrystalStructure::new(
    "AlphaQuartz",
    @crystal.Lattice::hexagonal(4.9134, 5.4052),
    sg_q,
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.4697, 0.0, 1.0 / 3.0),
      ),
      @crystal.Site::single(
        "O1",
        "O",
        @crystal.Vec3::new(0.4133, 0.2672, 0.2145),
      ),
    ],
  )
  assert_eq(quartz.num_sites(), 9)
  assert_true(approx(quartz.density_g_cm3(), 2.648, 1.0e-2))
  let nn_si = quartz.neighbors(0, 1.8)
  assert_eq(nn_si.length(), 4)
  assert_true(approx(nn_si[0].distance, 1.6052, 0.005))
  assert_true(approx(nn_si[3].distance, 1.6134, 0.005))
}

///|
test "CIF 1.1 parsing (with uncertainties, U_iso, mixed occupancy) and round-trip serialization" {
  let cif_text =
    #|# Example CIF for NaCl and disordered perovskite
    #|data_NaCl
    #|_cell_length_a 5.6402(4)
    #|_cell_length_b 5.6402(4)
    #|_cell_length_c 5.6402(4)
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 90
    #|_space_group_name_H-M_alt 'F m -3 m'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  _atom_site_occupancy
    #|  _atom_site_U_iso_or_equiv
    #|  Na1 Na+ 0.0 0.0 0.0 1.0 0.020(1)
    #|  Cl1 Cl- 0.5 0.5 0.5 1.0 0.015(1)
    #|
  let nacl = @crystal.CrystalStructure::from_cif(cif_text)
  assert_eq(nacl.name, "NaCl")
  assert_eq(nacl.space_group.number, 225)
  assert_eq(nacl.num_sites(), 8)
  assert_true(approx(nacl.density_g_cm3(), 2.163, 5.0e-3))
  assert_true(
    approx(
      nacl.asymmetric_sites[0].b_iso,
      @crystal.u_iso_to_b_iso(0.020),
      1.0e-9,
    ),
  )
  assert_eq(nacl.coordination_number(0, 3.0), 6)

  // Round-trip to_cif -> from_cif
  let written = nacl.to_cif()
  let reloaded = @crystal.CrystalStructure::from_cif(written)
  assert_eq(reloaded.num_sites(), nacl.num_sites())
  assert_eq(reloaded.space_group.order(), nacl.space_group.order())
  assert_true(approx(reloaded.density_g_cm3(), nacl.density_g_cm3(), 1.0e-9))

  // Disordered (mixed occupancy) perovskite La0.7Sr0.3MnO3 in Pm-3m
  let lsmo_cif =
    #|data_LSMO
    #|_cell_length_a 3.88
    #|_cell_length_b 3.88
    #|_cell_length_c 3.88
    #|_space_group_IT_number 221
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  _atom_site_occupancy
    #|  La1 La3+ 0.0 0.0 0.0 0.7
    #|  Sr1 Sr2+ 0.0 0.0 0.0 0.3
    #|  Mn1 Mn3+ 0.5 0.5 0.5 1.0
    #|  O1  O2-  0.5 0.5 0.0 1.0
    #|
  let lsmo = @crystal.CrystalStructure::from_cif(lsmo_cif)
  assert_eq(lsmo.num_sites(), 5)
  let comp = lsmo.unit_cell_composition()
  assert_true(approx(comp.get("La").unwrap(), 0.7, 1.0e-9))
  assert_true(approx(comp.get("Sr").unwrap(), 0.3, 1.0e-9))
  assert_true(approx(comp.get("Mn").unwrap(), 1.0, 1.0e-9))
  assert_true(approx(comp.get("O").unwrap(), 3.0, 1.0e-9))
}

///|
test "wyckoff identification across all 530 settings and standard crystals" {
  // 1. Validate all 530 ITC settings have consistent Wyckoff tables totaling 3,467 entries
  let mut total_wyck = 0
  for h = 1; h <= 530; h = h + 1 {
    let sg = @crystal.SpaceGroup::from_hall_number(h)
    let ws = sg.wyckoff_positions()
    assert_true(ws.length() >= 1)
    assert_eq(ws[ws.length() - 1].multiplicity, sg.order())
    assert_eq(ws[0].letter, "a")
    total_wyck += ws.length()
  }
  assert_eq(total_wyck, 3467)

  // 2. Silicon Fd-3m:2 (No. 227): Si on 8a (-43m), including symmetry-equivalent image
  let sg_si = @crystal.SpaceGroup::from_number(227)
  let w_si = sg_si
    .identify_wyckoff(@crystal.Vec3::new(0.125, 0.125, 0.125))
    .unwrap()
  assert_eq(w_si.label, "8a")
  assert_eq(w_si.site_symmetry_symbol, "-43m")
  let w_si_img = sg_si
    .identify_wyckoff(@crystal.Vec3::new(0.875, 0.875, 0.875))
    .unwrap()
  assert_eq(w_si_img.label, "8a")

  // 3. Corundum R-3c:H (No. 167): Al 12c, O 18e
  let sg_al2o3 = @crystal.SpaceGroup::from_hm("R-3c:H")
  let corundum = @crystal.CrystalStructure::new(
    "Corundum",
    @crystal.Lattice::hexagonal(4.758, 12.991),
    sg_al2o3,
    [
      @crystal.Site::single("Al1", "Al3+", @crystal.Vec3::new(0.0, 0.0, 0.3522)),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3062, 0.0, 0.25)),
    ],
  )
  assert_eq(corundum.wyckoff_labels(), ["12c", "18e"])

  // 4. Rutile P4_2/mnm (No. 136): Ti 2a, O 4f
  let sg_ru = @crystal.SpaceGroup::from_number(136)
  let rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    sg_ru,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
      ),
    ],
  )
  assert_eq(rutile.wyckoff_labels(), ["2a", "4f"])

  // 5. Anatase I4_1/amd:2 (No. 141): Ti 4a, O 8e
  let sg_an = @crystal.SpaceGroup::from_number(141)
  let anatase = @crystal.CrystalStructure::new(
    "Anatase",
    @crystal.Lattice::tetragonal(3.7845, 9.5143),
    sg_an,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::new(0.0, 0.75, 0.125)),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.0, 0.75, 0.3331)),
    ],
  )
  assert_eq(anatase.wyckoff_labels(), ["4a", "8e"])

  // 6. Alpha-Quartz P3_1 2 1 (No. 152): Si 3a, O 6c
  let sg_qz = @crystal.SpaceGroup::from_number(152)
  let quartz = @crystal.CrystalStructure::new(
    "Quartz",
    @crystal.Lattice::hexagonal(4.9134, 5.4052),
    sg_qz,
    [
      @crystal.Site::single(
        "Si1",
        "Si4+",
        @crystal.Vec3::new(0.4697, 0.0, 1.0 / 3.0),
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.4133, 0.2672, 0.2145),
      ),
    ],
  )
  assert_eq(quartz.wyckoff_labels(), ["3a", "6c"])

  // 7. CIF export includes Wyckoff columns
  let cif_text = corundum.to_cif()
  assert_true(cif_text.contains("_atom_site_Wyckoff_symbol"))
  assert_true(cif_text.contains("_atom_site_symmetry_multiplicity"))
  assert_true(cif_text.contains("12 c"))
  assert_true(cif_text.contains("18 e"))
}

///|
test "anisotropic displacement parameters, site constraints, expansion, and CIF round-trip" {
  // 1. Metric-consistent isotropic tensor on non-orthogonal hexagonal & triclinic lattices
  let hex_lat = @crystal.Lattice::hexagonal(4.758, 12.991)
  let u_iso = 0.012
  let u_hex = @crystal.AnisoU::from_iso(u_iso, hex_lat)
  // For hexagonal gamma = 120 deg -> gamma* = 60 deg -> cos(gamma*) = 0.5 -> U12 = 0.5 * U_iso
  assert_true(approx(u_hex.u12, 0.5 * u_iso, 1.0e-12))
  assert_true(approx(u_hex.u_eq(hex_lat), u_iso, 1.0e-12))
  assert_true(u_hex.is_positive_definite(hex_lat))
  let (e0, e1, e2) = u_hex.principal_u(hex_lat)
  assert_true(approx(e0, u_iso, 1.0e-12))
  assert_true(approx(e1, u_iso, 1.0e-12))
  assert_true(approx(e2, u_iso, 1.0e-12))
  // Debye-Waller factor matches isotropic exp(-B_iso * s^2) for general (h,k,l)
  let s = hex_lat.sin_theta_over_lambda(1, 2, 4)
  let dw_iso = @math.exp(-@crystal.u_iso_to_b_iso(u_iso) * s * s)
  let dw_aniso = u_hex.debye_waller(hex_lat, 1, 2, 4)
  assert_true(approx(dw_aniso, dw_iso, 1.0e-12))

  let tri_lat = @crystal.Lattice::from_parameters(
    5.1, 6.2, 7.3, 78.0, 84.0, 107.0,
  )
  let u_tri = @crystal.AnisoU::from_iso(0.015, tri_lat)
  assert_true(approx(u_tri.u_eq(tri_lat), 0.015, 1.0e-12))
  let s_tri = tri_lat.sin_theta_over_lambda(2, -1, 3)
  let dw_tri_iso = @math.exp(-@crystal.u_iso_to_b_iso(0.015) * s_tri * s_tri)
  assert_true(
    approx(u_tri.debye_waller(tri_lat, 2, -1, 3), dw_tri_iso, 1.0e-12),
  )

  // 2. Site-symmetry ADP constraints DOF counts
  let sg_si = @crystal.SpaceGroup::from_number(227)
  let c_si = sg_si.site_adp_constraint(@crystal.Vec3::new(0.125, 0.125, 0.125))
  assert_eq(c_si.num_free_params, 1) // cubic -43m: 1 isotropic DOF

  let sg_al2o3 = @crystal.SpaceGroup::from_hm("R-3c:H")
  let c_al = sg_al2o3.site_adp_constraint(@crystal.Vec3::new(0.0, 0.0, 0.3522))
  assert_eq(c_al.num_free_params, 2) // trigonal 3.: U11=U22=2*U12 and U33

  let sg_ru = @crystal.SpaceGroup::from_number(136)
  let c_ti = sg_ru.site_adp_constraint(@crystal.Vec3::zero())
  assert_eq(c_ti.num_free_params, 3) // tetragonal m.mm: U11=U22, U33, U12

  let c_gen = sg_ru.site_adp_constraint(@crystal.Vec3::new(0.17, 0.29, 0.41))
  assert_eq(c_gen.num_free_params, 6) // general site 16k: all 6 DOFs

  // 3. Reynolds symmetrization onto hexagonal 3. site (Al 12c)
  let noisy_u = @crystal.AnisoU::new(0.010, 0.020, 0.030, 0.004, 0.005, -0.003)
  let sym_u = sg_al2o3.symmetrize_adp(
    @crystal.Vec3::new(0.0, 0.0, 0.3522),
    noisy_u,
    hex_lat,
  )
  assert_true(approx(sym_u.u11, sym_u.u22, 1.0e-12))
  assert_true(approx(sym_u.u12, 0.5 * sym_u.u11, 1.0e-12))
  assert_true(approx(sym_u.u13, 0.0, 1.0e-12))
  assert_true(approx(sym_u.u23, 0.0, 1.0e-12))
  assert_true(approx(sym_u.u33, 0.030, 1.0e-12))

  // 4. Expanded sites transform U_ij properly: in Rutile (P4_2/mnm), Ti at (0,0,0) and (0.5,0.5,0.5)
  // are related by a 90-degree 4_2 screw rotation, which flips the sign of U12!
  let ru_lat = @crystal.Lattice::tetragonal(4.5937, 2.9587)
  let ti_u = @crystal.AnisoU::new(0.0068, 0.0068, 0.0048, -0.0012, 0.0, 0.0)
  let ti_site = @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()).with_aniso_u(
    ti_u, ru_lat,
  )
  let rutile_aniso = @crystal.CrystalStructure::new(
    "RutileAniso",
    ru_lat,
    sg_ru,
    [
      ti_site,
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
      ),
    ],
  )
  let exp = rutile_aniso.expanded_sites()
  let mut found_ti0 = false
  let mut found_ti1 = false
  for s in exp {
    if s.label == "Ti1" {
      let u = s.aniso_u.unwrap()
      assert_true(approx(u.u_eq(ru_lat), ti_u.u_eq(ru_lat), 1.0e-12))
      if s.frac.x < 0.1 {
        assert_true(approx(u.u12, -0.0012, 1.0e-12))
        found_ti0 = true
      } else {
        assert_true(approx(u.u12, 0.0012, 1.0e-12))
        found_ti1 = true
      }
    }
  }
  assert_true(found_ti0 && found_ti1)

  // 5. CIF _atom_site_aniso_* write & parse round-trip
  let cif = rutile_aniso.to_cif()
  assert_true(cif.contains("_atom_site_aniso_U_11"))
  let reloaded = @crystal.CrystalStructure::from_cif(cif)
  let u_re = reloaded.asymmetric_sites[0].aniso_u.unwrap()
  assert_true(approx(u_re.u11, 0.0068, 1.0e-9))
  assert_true(approx(u_re.u33, 0.0048, 1.0e-9))
  assert_true(approx(u_re.u12, -0.0012, 1.0e-9))
  assert_true(reloaded.asymmetric_sites[1].aniso_u is None)
}

///|
fn make_shifted_p1(
  structure : @crystal.CrystalStructure,
  shift : @crystal.Vec3,
  noise~ : Double = 0.0,
) -> @crystal.CrystalStructure raise @crystal.CrystalError {
  let sg_p1 = @crystal.SpaceGroup::from_hall_number(1)
  let exp = structure.expanded_sites()
  let p1_sites : Array[@crystal.Site] = []
  for i = 0; i < exp.length(); i = i + 1 {
    let s = exp[i]
    let phase = (i + 1).to_double()
    let nx = noise * @math.sin(phase * 1.7)
    let ny = noise * @math.cos(phase * 2.3)
    let nz = noise * @math.sin(phase * 3.1)
    let shifted = @crystal.Vec3::new(
      s.frac.x + shift.x + nx,
      s.frac.y + shift.y + ny,
      s.frac.z + shift.z + nz,
    ).wrap_unit()
    p1_sites.push(
      @crystal.Site::mixed(
        "\{s.label}_\{i}",
        s.occupancies,
        shifted,
        b_iso=s.b_iso,
      ),
    )
  }
  @crystal.CrystalStructure::new(
    "\{structure.name}_P1",
    structure.lattice,
    sg_p1,
    p1_sites,
  )
}

///|
test "Niggli reduction, primitive cell extraction, and P1 space-group auto-detection" {
  // 1. Niggli reduction of a heavily sheared cubic lattice recovers exact a=b=c, 90/90/90
  let sheared = @crystal.Lattice::from_vectors(
    @crystal.Vec3::new(5.0, 0.0, 0.0),
    @crystal.Vec3::new(10.0, 5.0, 0.0),
    @crystal.Vec3::new(15.0, 10.0, 5.0),
  )
  let (nig, _) = @crystal.niggli_reduce(sheared)
  assert_true(approx(nig.a, 5.0, 1.0e-9))
  assert_true(approx(nig.b, 5.0, 1.0e-9))
  assert_true(approx(nig.c, 5.0, 1.0e-9))
  assert_true(approx(nig.alpha, 90.0, 1.0e-7))
  assert_true(approx(nig.beta, 90.0, 1.0e-7))
  assert_true(approx(nig.gamma, 90.0, 1.0e-7))
  assert_true(approx(nig.volume, sheared.volume, 1.0e-9))

  let shift = @crystal.Vec3::new(0.37, 0.19, 0.81)

  // 2. Silicon Fd-3m (No. 227): conventional P1 shifted + noisy
  let si_conv = @crystal.CrystalStructure::new(
    "Si",
    @crystal.Lattice::cubic(5.431),
    @crystal.SpaceGroup::from_number(227),
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
      ),
    ],
  )
  let si_p1 = make_shifted_p1(si_conv, shift, noise=1.0e-4)
  let ds_si = @crystal.detect_space_group(si_p1, symprec=5.0e-3)
  assert_eq(ds_si.number, 227)
  assert_eq(ds_si.point_group, "m-3m")
  assert_eq(ds_si.asymmetric_sites.length(), 1)
  assert_eq(ds_si.wyckoff_labels, ["8a"])

  // 2b. Silicon from PRIMITIVE FCC cell (only 2 atoms in P1, shifted!)
  let (si_prim, _) = @crystal.find_primitive_cell(si_p1, symprec=5.0e-3)
  assert_eq(si_prim.asymmetric_sites.length(), 2)
  assert_true(
    approx(si_prim.lattice.volume * 4.0, si_conv.lattice.volume, 1.0e-6),
  )
  let ds_si_prim = @crystal.detect_space_group(si_prim, symprec=5.0e-3)
  assert_eq(ds_si_prim.number, 227)
  assert_eq(ds_si_prim.point_group, "m-3m")
  assert_eq(ds_si_prim.wyckoff_labels, ["8a"])

  // 3. NaCl Fm-3m (No. 225) shifted P1
  let nacl = @crystal.CrystalStructure::new(
    "NaCl",
    @crystal.Lattice::cubic(5.64),
    @crystal.SpaceGroup::from_number(225),
    [
      @crystal.Site::single("Na1", "Na+", @crystal.Vec3::zero()),
      @crystal.Site::single("Cl1", "Cl-", @crystal.Vec3::new(0.5, 0.5, 0.5)),
    ],
  )
  let ds_nacl = @crystal.detect_space_group(make_shifted_p1(nacl, shift))
  assert_eq(ds_nacl.number, 225)
  assert_eq(ds_nacl.point_group, "m-3m")
  assert_eq(ds_nacl.asymmetric_sites.length(), 2)

  // 4. Corundum R-3c (No. 167): hexagonal P1 shifted AND primitive rhombohedral P1 (10 atoms)!
  let corundum = @crystal.CrystalStructure::new(
    "Corundum",
    @crystal.Lattice::hexagonal(4.758, 12.991),
    @crystal.SpaceGroup::from_hm("R-3c:H"),
    [
      @crystal.Site::single("Al1", "Al3+", @crystal.Vec3::new(0.0, 0.0, 0.3522)),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3062, 0.0, 0.25)),
    ],
  )
  let corundum_p1 = make_shifted_p1(corundum, shift)
  let ds_cor = @crystal.detect_space_group(corundum_p1)
  assert_eq(ds_cor.number, 167)
  assert_eq(ds_cor.point_group, "-3m")
  assert_eq(ds_cor.asymmetric_sites.length(), 2)
  assert_eq(ds_cor.wyckoff_labels, ["12c", "18e"])

  let (cor_prim, _) = @crystal.find_primitive_cell(corundum_p1)
  assert_eq(cor_prim.asymmetric_sites.length(), 10)
  let ds_cor_prim = @crystal.detect_space_group(cor_prim)
  assert_eq(ds_cor_prim.number, 167)
  assert_eq(ds_cor_prim.point_group, "-3m")
  assert_eq(ds_cor_prim.asymmetric_sites.length(), 2)

  // 5. Rutile P4_2/mnm (No. 136) shifted P1
  let rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    @crystal.SpaceGroup::from_number(136),
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
      ),
    ],
  )
  let ds_ru = @crystal.detect_space_group(make_shifted_p1(rutile, shift))
  assert_eq(ds_ru.number, 136)
  assert_eq(ds_ru.point_group, "4/mmm")
  assert_eq(ds_ru.asymmetric_sites.length(), 2)

  // 6. Anatase I4_1/amd (No. 141) shifted P1
  let anatase = @crystal.CrystalStructure::new(
    "Anatase",
    @crystal.Lattice::tetragonal(3.7845, 9.5143),
    @crystal.SpaceGroup::from_number(141),
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::new(0.0, 0.75, 0.125)),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.0, 0.75, 0.3331)),
    ],
  )
  let ds_an = @crystal.detect_space_group(make_shifted_p1(anatase, shift))
  assert_eq(ds_an.number, 141)
  assert_eq(ds_an.point_group, "4/mmm")
  assert_eq(ds_an.asymmetric_sites.length(), 2)

  // 7. Alpha-Quartz P3_1 2 1 (No. 152, chiral non-centrosymmetric!) shifted P1
  let quartz = @crystal.CrystalStructure::new(
    "Quartz",
    @crystal.Lattice::hexagonal(4.9134, 5.4052),
    @crystal.SpaceGroup::from_number(152),
    [
      @crystal.Site::single(
        "Si1",
        "Si4+",
        @crystal.Vec3::new(0.4697, 0.0, 1.0 / 3.0),
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.4133, 0.2672, 0.2145),
      ),
    ],
  )
  let ds_qz = @crystal.detect_space_group(make_shifted_p1(quartz, shift))
  assert_eq(ds_qz.number, 152)
  assert_eq(ds_qz.point_group, "32")
  assert_eq(ds_qz.asymmetric_sites.length(), 2)

  // 8. Orthorhombic Pnma (No. 62) shifted P1
  let pnma = @crystal.CrystalStructure::new(
    "OlivineLike",
    @crystal.Lattice::orthorhombic(10.2, 5.98, 4.75),
    @crystal.SpaceGroup::from_number(62),
    [
      @crystal.Site::single("Mg1", "Mg2+", @crystal.Vec3::zero()),
      @crystal.Site::single(
        "Si1",
        "Si4+",
        @crystal.Vec3::new(0.426, 0.25, 0.094),
      ),
    ],
  )
  let ds_pnma = @crystal.detect_space_group(make_shifted_p1(pnma, shift))
  assert_eq(ds_pnma.number, 62)
  assert_eq(ds_pnma.point_group, "mmm")
  assert_eq(ds_pnma.asymmetric_sites.length(), 2)

  // 9. Monoclinic P2_1/c (No. 14) shifted P1
  let mono = @crystal.CrystalStructure::new(
    "ZrO2Mono",
    @crystal.Lattice::monoclinic(5.15, 5.21, 5.31, 99.2),
    @crystal.SpaceGroup::from_number(14),
    [
      @crystal.Site::single(
        "Zr1",
        "Zr4+",
        @crystal.Vec3::new(0.275, 0.04, 0.208),
      ),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.07, 0.33, 0.345)),
    ],
  )
  let ds_mono = @crystal.detect_space_group(make_shifted_p1(mono, shift))
  assert_eq(ds_mono.number, 14)
  assert_eq(ds_mono.point_group, "2/m")
  assert_eq(ds_mono.asymmetric_sites.length(), 2)

  // 10. Triclinic P-1 (No. 2) shifted P1 + symmetrize() density invariance
  let tri = @crystal.CrystalStructure::new(
    "TriclinicDemo",
    @crystal.Lattice::from_parameters(5.3, 6.1, 7.2, 79.0, 85.0, 104.0),
    @crystal.SpaceGroup::from_number(2),
    [@crystal.Site::single("Cu1", "Cu2+", @crystal.Vec3::new(0.17, 0.29, 0.41))],
  )
  let tri_p1 = make_shifted_p1(tri, shift)
  let ds_tri = @crystal.detect_space_group(tri_p1)
  assert_eq(ds_tri.number, 2)
  assert_eq(ds_tri.point_group, "-1")
  assert_eq(ds_tri.asymmetric_sites.length(), 1)
  let sym_cor = corundum_p1.symmetrize()
  assert_eq(sym_cor.space_group.number, 167)
  assert_true(approx(sym_cor.density_g_cm3(), corundum.density_g_cm3(), 1.0e-6))

  // 11. Polar hexagonal Wurtzite ZnO (P6_3mc, No. 186, floating z-origin!) shifted P1
  let wurtzite = @crystal.CrystalStructure::new(
    "ZnO",
    @crystal.Lattice::hexagonal(3.249, 5.207),
    @crystal.SpaceGroup::from_number(186),
    [
      @crystal.Site::single(
        "Zn1",
        "Zn2+",
        @crystal.Vec3::new(1.0 / 3.0, 2.0 / 3.0, 0.0),
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(1.0 / 3.0, 2.0 / 3.0, 0.382),
      ),
    ],
  )
  let ds_zno = @crystal.detect_space_group(make_shifted_p1(wurtzite, shift))
  assert_eq(ds_zno.number, 186)
  assert_eq(ds_zno.point_group, "6mm")
  assert_eq(ds_zno.asymmetric_sites.length(), 2)
  assert_eq(ds_zno.wyckoff_labels, ["2b", "2b"])

  // 12. Non-centrosymmetric Zincblende GaAs (F-43m, No. 216) shifted P1
  let gaas = @crystal.CrystalStructure::new(
    "GaAs",
    @crystal.Lattice::cubic(5.653),
    @crystal.SpaceGroup::from_number(216),
    [
      @crystal.Site::single("Ga1", "Ga", @crystal.Vec3::zero()),
      @crystal.Site::single("As1", "As", @crystal.Vec3::new(0.25, 0.25, 0.25)),
    ],
  )
  let ds_gaas = @crystal.detect_space_group(make_shifted_p1(gaas, shift))
  assert_eq(ds_gaas.number, 216)
  assert_eq(ds_gaas.point_group, "-43m")
  assert_eq(ds_gaas.asymmetric_sites.length(), 2)

  // 13. Chiral enantiomorph preservation: P3_2 2 1 (No. 154) must NOT be misidentified as P3_1 2 1 (No. 152)
  let left_quartz = @crystal.CrystalStructure::new(
    "LeftQuartz",
    @crystal.Lattice::hexagonal(4.9134, 5.4052),
    @crystal.SpaceGroup::from_number(154),
    [
      @crystal.Site::single(
        "Si1",
        "Si4+",
        @crystal.Vec3::new(0.4697, 0.0, 2.0 / 3.0),
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.4133, 0.2672, 0.7855),
      ),
    ],
  )
  let ds_lqz = @crystal.detect_space_group(make_shifted_p1(left_quartz, shift))
  assert_eq(ds_lqz.number, 154)
  assert_eq(ds_lqz.point_group, "32")

  // 14. 2x1x1 P1 supercell of NaCl (16 atoms) recovers primitive cell (2 atoms) & Fm-3m (No. 225)
  let nacl_exp = nacl.expanded_sites()
  let super_sites : Array[@crystal.Site] = []
  for i = 0; i < nacl_exp.length(); i = i + 1 {
    let s = nacl_exp[i]
    super_sites.push(
      @crystal.Site::mixed(
        "\{s.label}_a\{i}",
        s.occupancies,
        @crystal.Vec3::new(s.frac.x * 0.5, s.frac.y, s.frac.z),
      ),
    )
    super_sites.push(
      @crystal.Site::mixed(
        "\{s.label}_b\{i}",
        s.occupancies,
        @crystal.Vec3::new(s.frac.x * 0.5 + 0.5, s.frac.y, s.frac.z),
      ),
    )
  }
  let nacl_super = @crystal.CrystalStructure::new(
    "NaCl_2x1x1",
    @crystal.Lattice::orthorhombic(11.28, 5.64, 5.64),
    @crystal.SpaceGroup::from_hall_number(1),
    super_sites,
  )
  let ds_super = @crystal.detect_space_group(nacl_super)
  assert_eq(ds_super.number, 225)
  assert_eq(ds_super.asymmetric_sites.length(), 2)
  assert_true(approx(ds_super.standard_lattice.a, 5.64, 1.0e-6))
}

///|
test "VASP POSCAR, Quantum ESPRESSO input/output, and EXTXYZ I/O round-trips" {
  // Build Rutile TiO2 (6 atoms in unit cell)
  let rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    @crystal.SpaceGroup::from_number(136),
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
      ),
    ],
  )

  // 1. VASP 5 POSCAR Direct & Cartesian round-trip + space-group recovery
  let poscar_dir = rutile.to_poscar()
  let from_poscar = @crystal.CrystalStructure::from_poscar(poscar_dir)
  assert_eq(from_poscar.num_sites(), 6)
  assert_true(approx(from_poscar.lattice.a, 4.5937, 1.0e-6))
  assert_true(approx(from_poscar.lattice.c, 2.9587, 1.0e-6))
  assert_eq(@crystal.detect_space_group(from_poscar).number, 136)

  let poscar_cart = rutile.to_poscar(cartesian=true)
  let from_poscar_c = @crystal.CrystalStructure::from_poscar(poscar_cart)
  assert_eq(from_poscar_c.num_sites(), 6)
  assert_eq(@crystal.detect_space_group(from_poscar_c).number, 136)

  // VASP Selective dynamics + negative-volume scaling
  let vasp_sd =
    #|Si_diamond
    #|-160.2
    #|1.0 0.0 0.0
    #|0.0 1.0 0.0
    #|0.0 0.0 1.0
    #|Si
    #|2
    #|Selective dynamics
    #|Direct
    #|0.0 0.0 0.0 F F F
    #|0.25 0.25 0.25 T T T
    #|
  let si_sd = @crystal.CrystalStructure::from_poscar(vasp_sd)
  assert_true(approx(si_sd.lattice.volume, 160.2, 1.0e-6))
  assert_eq(si_sd.num_sites(), 2)

  // 2. Quantum ESPRESSO pw.x input round-trip (ibrav = 0) + space-group recovery
  let qe_in = rutile.to_qe_input(calculation="vc-relax", ecutwfc=70.0)
  assert_true(qe_in.contains("CELL_PARAMETERS (angstrom)"))
  assert_true(qe_in.contains("ATOMIC_POSITIONS (crystal)"))
  let from_qe = @crystal.CrystalStructure::from_qe_input(qe_in)
  assert_eq(from_qe.num_sites(), 6)
  assert_true(approx(from_qe.lattice.a, 4.5937, 1.0e-6))
  assert_eq(@crystal.detect_space_group(from_qe).number, 136)

  // Quantum ESPRESSO ibrav = 2 (FCC primitive Si) with celldm(1) in Bohr & alat coords
  let qe_si_ibrav2 =
    #|&CONTROL
    #|  calculation = 'scf',
    #|  prefix = 'Si_fcc',
    #|/
    #|&SYSTEM
    #|  ibrav = 2, celldm(1) = 10.2631, nat = 2, ntyp = 1,
    #|/
    #|ATOMIC_SPECIES
    #|  Si 28.085 Si.UPF
    #|ATOMIC_POSITIONS (alat)
    #|  Si 0.00 0.00 0.00
    #|  Si 0.25 0.25 0.25
    #|
  let si_qe = @crystal.CrystalStructure::from_qe_input(qe_si_ibrav2)
  assert_eq(si_qe.num_sites(), 2)
  assert_eq(@crystal.detect_space_group(si_qe).number, 227)

  // Quantum ESPRESSO vc-relax stdout log parser (reads last/final coordinates)
  let qe_out =
    #|     lattice parameter (alat)  =      10.2631  a.u.
    #|CELL_PARAMETERS (angstrom)
    #|   4.620000000   0.000000000   0.000000000
    #|   0.000000000   4.620000000   0.000000000
    #|   0.000000000   0.000000000   2.980000000
    #|ATOMIC_POSITIONS (crystal)
    #|Ti  0.0 0.0 0.0
    #|O   0.30 0.30 0.0
    #|
    #|Begin final coordinates
    #|CELL_PARAMETERS (angstrom)
    #|   4.593700000   0.000000000   0.000000000
    #|   0.000000000   4.593700000   0.000000000
    #|   0.000000000   0.000000000   2.958700000
    #|ATOMIC_POSITIONS (crystal)
    #|Ti  0.0000  0.0000  0.0000
    #|Ti  0.5000  0.5000  0.5000
    #|O   0.3048  0.3048  0.0000
    #|O   0.6952  0.6952  0.0000
    #|O   0.8048  0.1952  0.5000
    #|O   0.1952  0.8048  0.5000
    #|End final coordinates
    #|
  let from_qe_out = @crystal.CrystalStructure::from_qe_output(qe_out)
  assert_eq(from_qe_out.num_sites(), 6)
  assert_true(approx(from_qe_out.lattice.a, 4.5937, 1.0e-6))
  assert_eq(@crystal.detect_space_group(from_qe_out).number, 136)

  // 3. Extended XYZ round-trip
  let xyz = rutile.to_extxyz()
  let from_xyz = @crystal.CrystalStructure::from_extxyz(xyz)
  assert_eq(from_xyz.num_sites(), 6)
  assert_eq(@crystal.detect_space_group(from_xyz).number, 136)
}

///|
test "crystal chemistry: coordination polyhedra, distortion metrics, and Bond Valence Sum" {
  // 1. Rutile TiO2: distorted TiO6 octahedron (4 eq ~1.948 A, 2 ap ~1.980 A), BVS(Ti4+) ~ 4.0
  let rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    @crystal.SpaceGroup::from_number(136),
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
      ),
    ],
  )
  let poly_ti = rutile.coordination_polyhedron(
    0,
    cutoff=2.3,
    ligand_element="O",
  )
  assert_eq(poly_ti.coordination_number, 6)
  assert_true(approx(poly_ti.mean_bond_length, 1.959, 0.01))
  assert_true(poly_ti.distortion_index > 0.005)
  assert_true(poly_ti.effective_cn > 5.8 && poly_ti.effective_cn <= 6.0)
  let bvs_report = rutile.bvs_report(cutoff=2.6)
  assert_eq(bvs_report.length(), 2)
  assert_true(approx(bvs_report[0].bvs, 4.0, 0.25)) // Ti4+
  assert_true(approx(bvs_report[1].bvs, 2.0, 0.15)) // O2-

  // 2. Alpha-Quartz SiO4 tetrahedron: CN = 4, mean Si-O ~ 1.61 A, BVS(Si4+) ~ 4.0
  let quartz = @crystal.CrystalStructure::new(
    "Quartz",
    @crystal.Lattice::hexagonal(4.9134, 5.4052),
    @crystal.SpaceGroup::from_number(152),
    [
      @crystal.Site::single(
        "Si1",
        "Si4+",
        @crystal.Vec3::new(0.4697, 0.0, 1.0 / 3.0),
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.4133, 0.2672, 0.2145),
      ),
    ],
  )
  let poly_si = quartz.coordination_polyhedron(
    0,
    cutoff=2.0,
    ligand_element="O",
  )
  assert_eq(poly_si.coordination_number, 4)
  assert_true(approx(poly_si.mean_bond_length, 1.61, 0.02))
  let bvs_si = quartz.bond_valence_sum(0, cutoff=2.2)
  assert_true(approx(bvs_si.bvs, 4.0, 0.2))

  // 3. NaCl ideal regular octahedron: CN = 6, distortion = 0, angle_variance = 0, BVS(Na+) ~ 1.0
  let nacl = @crystal.CrystalStructure::new(
    "NaCl",
    @crystal.Lattice::cubic(5.64),
    @crystal.SpaceGroup::from_number(225),
    [
      @crystal.Site::single("Na1", "Na+", @crystal.Vec3::zero()),
      @crystal.Site::single("Cl1", "Cl-", @crystal.Vec3::new(0.5, 0.5, 0.5)),
    ],
  )
  let poly_na = nacl.coordination_polyhedron(0, cutoff=3.2, ligand_element="Cl")
  assert_eq(poly_na.coordination_number, 6)
  assert_true(approx(poly_na.distortion_index, 0.0, 1.0e-9))
  assert_true(approx(poly_na.angle_variance, 0.0, 1.0e-9))
  let bvs_na = nacl.bond_valence_sum(0, cutoff=3.2)
  assert_true(approx(bvs_na.bvs, 1.0, 0.15))
}

///|
test "rotated orthogonal cell periodic neighbors and skewed unreduced minimum_image" {
  // 1. Rotated orthogonal cell from Lattice::from_vectors (not aligned with Cartesian axes)
  let rot_lat = @crystal.Lattice::from_vectors(
    @crystal.Vec3::new(6.0, 8.0, 0.0),
    @crystal.Vec3::new(-8.0, 6.0, 0.0),
    @crystal.Vec3::new(0.0, 0.0, 10.0),
  )
  let rot_s = @crystal.CrystalStructure::new(
    "RotatedOrtho",
    rot_lat,
    @crystal.SpaceGroup::from_hall_number(1),
    [
      @crystal.Site::single("O1", "O", @crystal.Vec3::new(0.05, 0.0, 0.0)),
      @crystal.Site::single("O2", "O", @crystal.Vec3::new(0.95, 0.0, 0.0)),
    ],
  )
  let nbrs = rot_s.neighbors(0, 1.1)
  assert_eq(nbrs.length(), 1)
  assert_eq(nbrs[0].site_index, 1)
  assert_true(approx(nbrs[0].distance, 1.0, 1.0e-9))

  // 2. Strongly skewed unreduced triclinic cell requiring image shift outside [-1, 1]
  let skew_lat = @crystal.Lattice::from_vectors(
    @crystal.Vec3::new(1.0, 0.0, 0.0),
    @crystal.Vec3::new(10.0, 0.1, 0.0),
    @crystal.Vec3::new(0.0, 0.0, 1.0),
  )
  let (df, dist) = skew_lat.minimum_image(
    @crystal.Vec3::zero(),
    @crystal.Vec3::new(0.0, 0.49, 0.0),
  )
  // Exact nearest image is shift (-5, 0, 0) -> cart (-0.1, 0.049, 0.0), dist = sqrt(0.012401)
  let expected_dist = (0.1 * 0.1 + 0.049 * 0.049).sqrt()
  assert_true(approx(df.x, -5.0, 1.0e-9))
  assert_true(approx(df.y, 0.49, 1.0e-9))
  assert_true(approx(dist, expected_dist, 1.0e-9))

  // 3. Adversarial reversed skew cell where first basis vector is long and nearly parallel to second
  let rev_skew = @crystal.Lattice::from_vectors(
    @crystal.Vec3::new(100.0, 0.0, 0.0),
    @crystal.Vec3::new(100.0, 0.01, 0.0),
    @crystal.Vec3::new(0.0, 0.0, 1.0),
  )
  let d_rev = rev_skew.periodic_distance(
    @crystal.Vec3::zero(),
    @crystal.Vec3::new(0.49, -0.49, 0.0),
  )
  assert_true(approx(d_rev, 0.0049, 1.0e-9))
}
