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
    let shifted = @crystal.wrap_unit(
      @crystal.Vec3::new(
        s.frac.x + shift.x + nx,
        s.frac.y + shift.y + ny,
        s.frac.z + shift.z + nz,
      ),
    )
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

///|
test "F-01: 3-digit CIF special-position snapping (ZnO P6_3mc), close distinct sites, and multiplicity validation" {
  // 1. ZnO wurtzite CIF with 3-digit rounded special positions (0.333, 0.667, z)
  let zno_cif =
    #|data_ZnO_3digit
    #|_cell_length_a 3.249
    #|_cell_length_b 3.249
    #|_cell_length_c 5.207
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 120
    #|_space_group_name_H-M_alt 'P 6_3 m c'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_symmetry_multiplicity
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  Zn1 Zn2+ 2 0.333 0.667 0.000
    #|  O1  O2-  2 0.333 0.667 0.382
    #|
  let zno = @crystal.CrystalStructure::from_cif(zno_cif)
  assert_eq(zno.space_group.number, 186)
  let exp = zno.expanded_sites()
  assert_eq(exp.length(), 4)
  assert_true(approx(zno.density_g_cm3(), 5.677, 0.02))
  assert_eq(zno.wyckoff_labels(), ["2b", "2b"])
  // Verify coordinates were snapped to exact (1/3, 2/3, 0) / (2/3, 1/3, 0.5)
  let mut found_exact_zn = false
  for s in exp {
    if s.label == "Zn1" && approx(s.frac.z, 0.0, 1.0e-9) {
      assert_true(approx(s.frac.x, 1.0 / 3.0, 1.0e-9))
      assert_true(approx(s.frac.y, 2.0 / 3.0, 1.0e-9))
      found_exact_zn = true
    }
  }
  assert_true(found_exact_zn)

  // 2. Same 3-digit coordinates constructed directly (without CIF multiplicity tag)
  let zno_direct = @crystal.CrystalStructure::new(
    "ZnO_direct",
    @crystal.Lattice::hexagonal(3.249, 5.207),
    @crystal.SpaceGroup::from_hm("P6_3mc"),
    [
      @crystal.Site::single("Zn1", "Zn", @crystal.Vec3::new(0.333, 0.667, 0.0)),
      @crystal.Site::single("O1", "O", @crystal.Vec3::new(0.333, 0.667, 0.382)),
    ],
  )
  assert_eq(zno_direct.num_sites(), 4)
  assert_true(approx(zno_direct.density_g_cm3(), 5.677, 0.02))
  assert_eq(zno_direct.wyckoff_labels(), ["2b", "2b"])

  // 3. Close but distinct sites (> 0.05 A apart) must NEVER collapse
  let close_distinct = @crystal.CrystalStructure::new(
    "CloseDistinct",
    @crystal.Lattice::cubic(5.0),
    @crystal.SpaceGroup::from_number(1),
    [
      @crystal.Site::single("O1", "O", @crystal.Vec3::new(0.0, 0.0, 0.0)),
      @crystal.Site::single("O2", "O", @crystal.Vec3::new(0.012, 0.0, 0.0)), // 0.06 A apart
    ],
  )
  assert_eq(close_distinct.num_sites(), 2)

  // 4. Contradicting _atom_site_symmetry_multiplicity raises InvalidCif
  //    (2b in P6_3mc has multiplicity 2 and site-symmetry order 6; 4 matches neither)
  let bad_mult_cif =
    #|data_BadMult
    #|_cell_length_a 3.249
    #|_cell_length_b 3.249
    #|_cell_length_c 5.207
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 120
    #|_space_group_name_H-M_alt 'P 6_3 m c'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_symmetry_multiplicity
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  Zn1 Zn2+ 4 0.333333333 0.666666667 0.0
    #|
  let mut caught_bad_mult = false
  let _ : @crystal.CrystalStructure? = Some(
    @crystal.CrystalStructure::from_cif(bad_mult_cif),
  ) catch {
    @crystal.InvalidCif(_) => {
      caught_bad_mult = true
      None
    }
    _ => None
  }
  assert_true(caught_bad_mult)
}

///|
test "F-04: orbit-level substitutional disorder merging with occupancy-weighted B_iso and AnisoU" {
  // Fe at (0.1, 0.2, 0.3) and Mg at (-0.1, -0.2, -0.3) are symmetry-equivalent in P-1!
  let lat = @crystal.Lattice::from_parameters(5.0, 5.5, 6.0, 80.0, 85.0, 100.0)
  let sg = @crystal.SpaceGroup::from_hm("P-1")
  let u_fe = @crystal.AnisoU::new(0.010, 0.012, 0.014, 0.001, 0.0, 0.0)
  let u_mg = @crystal.AnisoU::new(0.020, 0.024, 0.028, 0.003, 0.0, 0.0)
  let s_fe = @crystal.Site::single(
    "Fe1",
    "Fe2+",
    @crystal.Vec3::new(0.1, 0.2, 0.3),
    occupancy=0.5,
    b_iso=0.6,
    aniso_u=Some(u_fe),
  )
  let s_mg = @crystal.Site::single(
    "Mg1",
    "Mg2+",
    @crystal.Vec3::new(-0.1, -0.2, -0.3),
    occupancy=0.5,
    b_iso=1.0,
    aniso_u=Some(u_mg),
  )
  let st = @crystal.CrystalStructure::new("FeMgDisorder", lat, sg, [s_fe, s_mg])
  let exp = st.expanded_sites()
  assert_eq(exp.length(), 2)
  let comp = st.unit_cell_composition()
  assert_true(approx(comp.get("Fe").unwrap(), 1.0, 1.0e-9))
  assert_true(approx(comp.get("Mg").unwrap(), 1.0, 1.0e-9))
  for s in exp {
    assert_eq(s.occupancies.length(), 2)
    assert_true(approx(s.total_occupancy(), 1.0, 1.0e-9))
    assert_true(approx(s.b_iso, 0.8, 1.0e-9))
    let u = s.aniso_u.unwrap()
    assert_true(approx(u.u11, 0.015, 1.0e-9))
    assert_true(approx(u.u22, 0.018, 1.0e-9))
    assert_true(approx(u.u33, 0.021, 1.0e-9))
    assert_true(approx(u.u12, 0.002, 1.0e-9))
  }

  // Over-occupied orbit disorder in CIF raises InvalidStructure
  let overocc_cif =
    #|data_OverOcc
    #|_cell_length_a 5.0
    #|_cell_length_b 5.0
    #|_cell_length_c 5.0
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 90
    #|_space_group_name_H-M_alt 'P -1'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  _atom_site_occupancy
    #|  Fe1 Fe 0.1 0.2 0.3 0.7
    #|  Mg1 Mg -0.1 -0.2 -0.3 0.6
    #|
  let mut caught_overocc = false
  let _ : @crystal.CrystalStructure? = Some(
    @crystal.CrystalStructure::from_cif(overocc_cif),
  ) catch {
    @crystal.InvalidStructure(_) => {
      caught_overocc = true
      None
    }
    _ => None
  }
  assert_true(caught_overocc)
}

///|
fn vec3_approx(a : @crystal.Vec3, b : @crystal.Vec3, tol : Double) -> Bool {
  approx(a.x, b.x, tol) && approx(a.y, b.y, tol) && approx(a.z, b.z, tol)
}

///|
test "F-02 & F-10: Quantum ESPRESSO all ibrav values match exact QE latgen.f90 vectors" {
  let bohr = 0.529177210903
  let make_qe = fn(sys_body : String, pos_block : String) -> String {
    "&SYSTEM\n" +
    sys_body +
    "\n  nat = 1, ntyp = 1,\n/\n" +
    "ATOMIC_POSITIONS " +
    pos_block +
    "\n"
  }

  // ibrav = 1 (cubic P)
  let s1 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 1, A = 4.0,", "(crystal)\n  Cu 0 0 0"),
  )
  assert_true(
    vec3_approx(s1.lattice.a_vec(), @crystal.Vec3::new(4.0, 0.0, 0.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s1.lattice.b_vec(), @crystal.Vec3::new(0.0, 4.0, 0.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s1.lattice.c_vec(), @crystal.Vec3::new(0.0, 0.0, 4.0), 1.0e-10),
  )

  // ibrav = 2 (FCC)
  let s2 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 2, A = 4.0,", "(crystal)\n  Cu 0 0 0"),
  )
  assert_true(
    vec3_approx(s2.lattice.a_vec(), @crystal.Vec3::new(-2.0, 0.0, 2.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s2.lattice.b_vec(), @crystal.Vec3::new(0.0, 2.0, 2.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s2.lattice.c_vec(), @crystal.Vec3::new(-2.0, 2.0, 0.0), 1.0e-10),
  )

  // ibrav = 3 and -3 (BCC)
  let s3 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 3, A = 4.0,", "(crystal)\n  Fe 0 0 0"),
  )
  assert_true(
    vec3_approx(s3.lattice.a_vec(), @crystal.Vec3::new(2.0, 2.0, 2.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s3.lattice.b_vec(), @crystal.Vec3::new(-2.0, 2.0, 2.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(
      s3.lattice.c_vec(),
      @crystal.Vec3::new(-2.0, -2.0, 2.0),
      1.0e-10,
    ),
  )
  let sm3 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = -3, A = 4.0,", "(crystal)\n  Fe 0 0 0"),
  )
  assert_true(
    vec3_approx(
      sm3.lattice.a_vec(),
      @crystal.Vec3::new(-2.0, 2.0, 2.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      sm3.lattice.b_vec(),
      @crystal.Vec3::new(2.0, -2.0, 2.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      sm3.lattice.c_vec(),
      @crystal.Vec3::new(2.0, 2.0, -2.0),
      1.0e-10,
    ),
  )

  // ibrav = 4 (hexagonal)
  let s4 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 4, A = 3.0, C = 5.0,", "(crystal)\n  Mg 0 0 0"),
  )
  assert_true(
    vec3_approx(s4.lattice.a_vec(), @crystal.Vec3::new(3.0, 0.0, 0.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(
      s4.lattice.b_vec(),
      @crystal.Vec3::new(-1.5, 1.5 * 3.0.sqrt(), 0.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(s4.lattice.c_vec(), @crystal.Vec3::new(0.0, 0.0, 5.0), 1.0e-10),
  )

  // F-10: ibrav = 5 (trigonal R, 3-fold axis z) with cosAB AND celldm(4) + Cartesian alignment
  let c4 = 0.5 // alpha = 60 deg -> primitive FCC!
  let a5 = 4.0
  let tx = ((1.0 - c4) / 2.0).sqrt()
  let ty = ((1.0 - c4) / 6.0).sqrt()
  let tz = ((1.0 + 2.0 * c4) / 3.0).sqrt()
  let s5_cosab = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 5, A = 4.0, cosAB = 0.5,", "(crystal)\n  Cu 0 0 0"),
  )
  assert_true(
    vec3_approx(
      s5_cosab.lattice.a_vec(),
      @crystal.Vec3::new(a5 * tx, -a5 * ty, a5 * tz),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      s5_cosab.lattice.b_vec(),
      @crystal.Vec3::new(0.0, 2.0 * a5 * ty, a5 * tz),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      s5_cosab.lattice.c_vec(),
      @crystal.Vec3::new(-a5 * tx, -a5 * ty, a5 * tz),
      1.0e-10,
    ),
  )
  assert_true(approx(s5_cosab.lattice.alpha, 60.0, 1.0e-9))
  assert_true(approx(s5_cosab.lattice.beta, 60.0, 1.0e-9))
  assert_true(approx(s5_cosab.lattice.gamma, 60.0, 1.0e-9))
  // Cartesian atom at (0, 0, 1.5 * a5 * tz) must land at fractional (0.5, 0.5, 0.5) along 3-fold z-axis!
  let z_mid = 1.5 * a5 * tz
  let s5_cart = @crystal.CrystalStructure::from_qe_input(
    "&SYSTEM\n  ibrav = 5, celldm(1) = \{a5 / bohr}, celldm(4) = 0.5, nat = 2, ntyp = 1,\n/\n" +
    "ATOMIC_POSITIONS (angstrom)\n  Cu 0.0 0.0 0.0\n  Cu 0.0 0.0 \{z_mid}\n",
  )
  assert_true(
    vec3_approx(
      s5_cart.asymmetric_sites[1].frac,
      @crystal.Vec3::new(0.5, 0.5, 0.5),
      1.0e-9,
    ),
  )

  // F-10: ibrav = -5 (trigonal R, 3-fold axis [111]): at cosAB = 0.5 gives standard FCC primitive!
  let sm5 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = -5, A = 4.0, cosAB = 0.5,", "(crystal)\n  Cu 0 0 0"),
  )
  let fcc_e = a5 / 2.0.sqrt()
  assert_true(
    vec3_approx(
      sm5.lattice.a_vec(),
      @crystal.Vec3::new(0.0, fcc_e, fcc_e),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      sm5.lattice.b_vec(),
      @crystal.Vec3::new(fcc_e, 0.0, fcc_e),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      sm5.lattice.c_vec(),
      @crystal.Vec3::new(fcc_e, fcc_e, 0.0),
      1.0e-10,
    ),
  )
  assert_eq(@crystal.detect_space_group(sm5).number, 225)

  // ibrav = 6, 7, 8, 9, -9, 10, 11
  let s6 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 6, A = 3.0, C = 5.0,", "(crystal)\n  Ti 0 0 0"),
  )
  assert_true(
    vec3_approx(s6.lattice.c_vec(), @crystal.Vec3::new(0.0, 0.0, 5.0), 1.0e-10),
  )
  let s7 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 7, A = 4.0, C = 6.0,", "(crystal)\n  Ti 0 0 0"),
  )
  assert_true(
    vec3_approx(s7.lattice.a_vec(), @crystal.Vec3::new(2.0, -2.0, 3.0), 1.0e-10),
  )
  let s8 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 8, A = 3.0, B = 4.0, C = 5.0,", "(crystal)\n  S 0 0 0"),
  )
  assert_true(
    vec3_approx(s8.lattice.b_vec(), @crystal.Vec3::new(0.0, 4.0, 0.0), 1.0e-10),
  )
  let s9 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 9, A = 4.0, B = 6.0, C = 8.0,", "(crystal)\n  S 0 0 0"),
  )
  assert_true(
    vec3_approx(s9.lattice.a_vec(), @crystal.Vec3::new(2.0, 3.0, 0.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s9.lattice.b_vec(), @crystal.Vec3::new(-2.0, 3.0, 0.0), 1.0e-10),
  )
  let sm9 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = -9, A = 4.0, B = 6.0, C = 8.0,", "(crystal)\n  S 0 0 0"),
  )
  assert_true(
    vec3_approx(
      sm9.lattice.a_vec(),
      @crystal.Vec3::new(2.0, -3.0, 0.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(sm9.lattice.b_vec(), @crystal.Vec3::new(2.0, 3.0, 0.0), 1.0e-10),
  )
  let s10 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 10, A = 4.0, B = 6.0, C = 8.0,", "(crystal)\n  S 0 0 0"),
  )
  assert_true(
    vec3_approx(s10.lattice.a_vec(), @crystal.Vec3::new(2.0, 0.0, 4.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s10.lattice.b_vec(), @crystal.Vec3::new(2.0, 3.0, 0.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(s10.lattice.c_vec(), @crystal.Vec3::new(0.0, 3.0, 4.0), 1.0e-10),
  )
  let s11 = @crystal.CrystalStructure::from_qe_input(
    make_qe("  ibrav = 11, A = 4.0, B = 6.0, C = 8.0,", "(crystal)\n  S 0 0 0"),
  )
  assert_true(
    vec3_approx(s11.lattice.a_vec(), @crystal.Vec3::new(2.0, 3.0, 4.0), 1.0e-10),
  )
  assert_true(
    vec3_approx(
      s11.lattice.b_vec(),
      @crystal.Vec3::new(-2.0, 3.0, 4.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      s11.lattice.c_vec(),
      @crystal.Vec3::new(-2.0, -3.0, 4.0),
      1.0e-10,
    ),
  )

  // ibrav = 12, -12, 13, -13
  let s12 = @crystal.CrystalStructure::from_qe_input(
    make_qe(
      "  ibrav = 12, celldm(1) = \{5.0 / bohr}, celldm(2) = 1.2, celldm(3) = 1.4, celldm(4) = -0.25,",
      "(crystal)\n  O 0 0 0",
    ),
  )
  assert_true(
    approx(@math.cos(s12.lattice.gamma * @math.PI / 180.0), -0.25, 1.0e-10),
  )
  assert_true(approx(s12.lattice.alpha, 90.0, 1.0e-10))
  assert_true(approx(s12.lattice.beta, 90.0, 1.0e-10))

  let sm12 = @crystal.CrystalStructure::from_qe_input(
    make_qe(
      "  ibrav = -12, celldm(1) = \{5.0 / bohr}, celldm(2) = 1.2, celldm(3) = 1.4, celldm(5) = -0.2,",
      "(crystal)\n  O 0 0 0",
    ),
  )
  assert_true(
    approx(@math.cos(sm12.lattice.beta * @math.PI / 180.0), -0.2, 1.0e-10),
  )
  assert_true(approx(sm12.lattice.alpha, 90.0, 1.0e-10))
  assert_true(approx(sm12.lattice.gamma, 90.0, 1.0e-10))

  let s13 = @crystal.CrystalStructure::from_qe_input(
    make_qe(
      "  ibrav = 13, A = 4.0, B = 6.0, C = 8.0, cosAB = -0.5,", "(crystal)\n  O 0 0 0",
    ),
  )
  assert_true(
    vec3_approx(
      s13.lattice.a_vec(),
      @crystal.Vec3::new(2.0, 0.0, -4.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      s13.lattice.b_vec(),
      @crystal.Vec3::new(-3.0, 3.0 * 3.0.sqrt(), 0.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(s13.lattice.c_vec(), @crystal.Vec3::new(2.0, 0.0, 4.0), 1.0e-10),
  )

  let sm13 = @crystal.CrystalStructure::from_qe_input(
    make_qe(
      "  ibrav = -13, A = 4.0, B = 6.0, C = 8.0, cosAC = -0.5,", "(crystal)\n  O 0 0 0",
    ),
  )
  assert_true(
    vec3_approx(
      sm13.lattice.a_vec(),
      @crystal.Vec3::new(2.0, 3.0, 0.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      sm13.lattice.b_vec(),
      @crystal.Vec3::new(-2.0, 3.0, 0.0),
      1.0e-10,
    ),
  )
  assert_true(
    vec3_approx(
      sm13.lattice.c_vec(),
      @crystal.Vec3::new(-4.0, 0.0, 4.0 * 3.0.sqrt()),
      1.0e-10,
    ),
  )

  // F-02: ibrav = 14 (triclinic) with DISTINCT celldm(4)=cos(alpha), celldm(5)=cos(beta), celldm(6)=cos(gamma)
  let ca = 0.25 // cos(alpha)
  let cb = 0.10 // cos(beta)
  let cg = -0.30 // cos(gamma)
  let a14 = 5.0
  let b14 = 6.0
  let c14 = 7.0
  let sg14 = (1.0 - cg * cg).sqrt()
  let vsq = 1.0 + 2.0 * ca * cb * cg - ca * ca - cb * cb - cg * cg
  let s14_dm = @crystal.CrystalStructure::from_qe_input(
    make_qe(
      "  ibrav = 14, celldm(1) = \{a14 / bohr}, celldm(2) = \{b14 / a14}, celldm(3) = \{c14 / a14}, celldm(4) = \{ca}, celldm(5) = \{cb}, celldm(6) = \{cg},",
      "(crystal)\n  Cu 0 0 0",
    ),
  )
  assert_true(
    vec3_approx(
      s14_dm.lattice.a_vec(),
      @crystal.Vec3::new(a14, 0.0, 0.0),
      1.0e-9,
    ),
  )
  assert_true(
    vec3_approx(
      s14_dm.lattice.b_vec(),
      @crystal.Vec3::new(b14 * cg, b14 * sg14, 0.0),
      1.0e-9,
    ),
  )
  assert_true(
    vec3_approx(
      s14_dm.lattice.c_vec(),
      @crystal.Vec3::new(
        c14 * cb,
        c14 * (ca - cb * cg) / sg14,
        c14 * vsq.sqrt() / sg14,
      ),
      1.0e-9,
    ),
  )
  assert_true(
    approx(@math.cos(s14_dm.lattice.alpha * @math.PI / 180.0), ca, 1.0e-9),
  )
  assert_true(
    approx(@math.cos(s14_dm.lattice.beta * @math.PI / 180.0), cb, 1.0e-9),
  )
  assert_true(
    approx(@math.cos(s14_dm.lattice.gamma * @math.PI / 180.0), cg, 1.0e-9),
  )

  // Verify A/B/C/cosBC/cosAC/cosAB matches celldm(1..6) identically
  let s14_abc = @crystal.CrystalStructure::from_qe_input(
    make_qe(
      "  ibrav = 14, A = \{a14}, B = \{b14}, C = \{c14}, cosBC = \{ca}, cosAC = \{cb}, cosAB = \{cg},",
      "(crystal)\n  Cu 0 0 0",
    ),
  )
  assert_true(
    vec3_approx(s14_abc.lattice.a_vec(), s14_dm.lattice.a_vec(), 1.0e-9),
  )
  assert_true(
    vec3_approx(s14_abc.lattice.b_vec(), s14_dm.lattice.b_vec(), 1.0e-9),
  )
  assert_true(
    vec3_approx(s14_abc.lattice.c_vec(), s14_dm.lattice.c_vec(), 1.0e-9),
  )
}

///|
test "F-03: rhombohedral H/R metric inference and origin choice 1/2 handling from CIF" {
  // 1. Rhombohedral Cu with 'R -3 m' and rhombohedral primitive cell (a=b=c, alpha=beta=gamma=60)
  // Must infer :R (1 Cu atom, density ~8.93 g/cm^3), NOT :H (3 Cu atoms, 26.8 g/cm^3)!
  let cu_rhomb_cif =
    #|data_Cu_rhombohedral
    #|_cell_length_a 2.556
    #|_cell_length_b 2.556
    #|_cell_length_c 2.556
    #|_cell_angle_alpha 60
    #|_cell_angle_beta 60
    #|_cell_angle_gamma 60
    #|_space_group_name_H-M_alt 'R -3 m'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  Cu1 Cu 0.0 0.0 0.0
    #|
  let cu_r = @crystal.CrystalStructure::from_cif(cu_rhomb_cif)
  assert_eq(cu_r.space_group.number, 166)
  assert_eq(cu_r.space_group.choice, "R")
  assert_eq(cu_r.space_group.hall_number, 459)
  assert_eq(cu_r.num_sites(), 1)
  assert_true(approx(cu_r.density_g_cm3(), 8.93, 0.05))

  // 2. Hexagonal axes with 'R -3 m' infers :H (Hall 458, 3 Cu atoms)
  let cu_hex_cif =
    #|data_Cu_hexagonal
    #|_cell_length_a 2.556
    #|_cell_length_b 2.556
    #|_cell_length_c 6.261
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 120
    #|_space_group_name_H-M_alt 'R -3 m'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  Cu1 Cu 0.0 0.0 0.0
    #|
  let cu_h = @crystal.CrystalStructure::from_cif(cu_hex_cif)
  assert_eq(cu_h.space_group.number, 166)
  assert_eq(cu_h.space_group.choice, "H")
  assert_eq(cu_h.space_group.hall_number, 458)
  assert_eq(cu_h.num_sites(), 3)
  assert_true(approx(cu_h.density_g_cm3(), 8.93, 0.05))

  // 3. Origin choice 1 CIF notations: ":1", "(origin choice 1)", and multiplicity-disambiguated
  let si_o1_colon =
    #|data_Si_O1
    #|_cell_length_a 5.43095
    #|_cell_length_b 5.43095
    #|_cell_length_c 5.43095
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 90
    #|_space_group_name_H-M_alt 'F d -3 m :1'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  Si1 Si 0.0 0.0 0.0
    #|
  let si1 = @crystal.CrystalStructure::from_cif(si_o1_colon)
  assert_eq(si1.space_group.hall_number, 525)
  assert_eq(si1.space_group.choice, "1")
  assert_eq(si1.num_sites(), 8)
  assert_true(approx(si1.density_g_cm3(), 2.329, 5.0e-3))

  let sg_o1_paren = @crystal.SpaceGroup::from_hm("F d -3 m (origin choice 1)")
  assert_eq(sg_o1_paren.hall_number, 525)
  assert_eq(sg_o1_paren.choice, "1")
  let sg_r_trailing = @crystal.SpaceGroup::from_hm("R -3 m R")
  assert_eq(sg_r_trailing.hall_number, 459)
  assert_eq(sg_r_trailing.choice, "R")

  // Origin choice 1 disambiguated via _atom_site_symmetry_multiplicity when H-M lacks ":1"
  let si_o1_mult =
    #|data_Si_O1_Mult
    #|_cell_length_a 5.43095
    #|_cell_length_b 5.43095
    #|_cell_length_c 5.43095
    #|_cell_angle_alpha 90
    #|_cell_angle_beta 90
    #|_cell_angle_gamma 90
    #|_space_group_name_H-M_alt 'F d -3 m'
    #|loop_
    #|  _atom_site_label
    #|  _atom_site_type_symbol
    #|  _atom_site_symmetry_multiplicity
    #|  _atom_site_fract_x
    #|  _atom_site_fract_y
    #|  _atom_site_fract_z
    #|  Si1 Si 8 0.0 0.0 0.0
    #|
  let si1m = @crystal.CrystalStructure::from_cif(si_o1_mult)
  assert_eq(si1m.space_group.hall_number, 525)
  assert_eq(si1m.space_group.choice, "1")
  assert_eq(si1m.num_sites(), 8)
}

///|
test "F-22: CIF self round-trip preserves hall_number, wyckoff_labels, and unique mixed-site labels" {
  // 1. Corundum (R-3c:H, hall_number=460)
  let corundum = @crystal.CrystalStructure::new(
    "Corundum",
    @crystal.Lattice::hexagonal(4.7589, 12.991),
    @crystal.SpaceGroup::from_hm("R-3c:H"),
    [
      @crystal.Site::single(
        "Al1",
        "Al3+",
        @crystal.Vec3::new(0.0, 0.0, 0.35216),
      ),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.30624, 0.0, 0.25)),
    ],
  )
  let cor_cif = corundum.to_cif()
  assert_true(cor_cif.contains("_space_group_name_Hall"))
  let cor_rt = @crystal.CrystalStructure::from_cif(cor_cif)
  assert_eq(cor_rt.space_group.hall_number, corundum.space_group.hall_number)
  assert_eq(cor_rt.space_group.hall, corundum.space_group.hall)
  assert_eq(cor_rt.space_group.choice, corundum.space_group.choice)
  assert_eq(cor_rt.wyckoff_labels(), ["12c", "18e"])

  // 2. Origin choice 1 Silicon (Fd-3m:1, hall_number=525)
  let si_o1 = @crystal.CrystalStructure::new(
    "Si_O1",
    @crystal.Lattice::cubic(5.43095),
    @crystal.SpaceGroup::from_hm("Fd-3m:1"),
    [@crystal.Site::single("Si1", "Si", @crystal.Vec3::zero())],
  )
  let si_rt = @crystal.CrystalStructure::from_cif(si_o1.to_cif())
  assert_eq(si_rt.space_group.hall_number, 525)
  assert_eq(si_rt.space_group.choice, "1")
  assert_eq(si_rt.wyckoff_labels(), ["8a"])

  // 3. Mixed-occupancy site with AnisoU: unique labels emitted & full round-trip preserved
  let lat_p = @crystal.Lattice::cubic(3.88)
  let u_m = @crystal.AnisoU::new(0.011, 0.011, 0.011, 0.0, 0.0, 0.0)
  let mixed_site = @crystal.Site::mixed(
    "A1",
    [
      @crystal.SiteOccupancy::new(
        @crystal.Species::parse("La3+"),
        occupancy=0.7,
      ),
      @crystal.SiteOccupancy::new(
        @crystal.Species::parse("Sr2+"),
        occupancy=0.3,
      ),
    ],
    @crystal.Vec3::zero(),
    b_iso=u_m.b_eq(lat_p),
    aniso_u=Some(u_m),
  )
  let lsmo = @crystal.CrystalStructure::new(
    "LSMO",
    lat_p,
    @crystal.SpaceGroup::from_number(221),
    [
      mixed_site,
      @crystal.Site::single("Mn1", "Mn3+", @crystal.Vec3::new(0.5, 0.5, 0.5)),
      @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.5, 0.5, 0.0)),
    ],
  )
  let lsmo_cif = lsmo.to_cif()
  // Verify all _atom_site_label entries are strictly unique
  let blocks = @crystal.parse_cif(lsmo_cif)
  let seen_lbls : Map[String, Bool] = Map([])
  for lp in blocks[0].loops {
    for c = 0; c < lp.columns.length(); c = c + 1 {
      if lp.columns[c] == "_atom_site_label" {
        for row in lp.rows {
          assert_false(seen_lbls.contains(row[c]))
          seen_lbls.set(row[c], true)
        }
      }
    }
  }
  assert_eq(seen_lbls.length(), 4) // A1_La, A1_Sr, Mn1, O1
  let lsmo_rt = @crystal.CrystalStructure::from_cif(lsmo_cif)
  assert_eq(lsmo_rt.space_group.hall_number, lsmo.space_group.hall_number)
  assert_eq(lsmo_rt.num_sites(), 5)
  let comp_rt = lsmo_rt.unit_cell_composition()
  assert_true(approx(comp_rt.get("La").unwrap(), 0.7, 1.0e-9))
  assert_true(approx(comp_rt.get("Sr").unwrap(), 0.3, 1.0e-9))
  assert_true(approx(lsmo_rt.density_g_cm3(), lsmo.density_g_cm3(), 1.0e-9))
  let exp_rt = lsmo_rt.expanded_sites()
  assert_true(approx(exp_rt[0].aniso_u.unwrap().u11, 0.011, 1.0e-9))
}

///|
test "F-23: rigorous 530/530 mathematical group axioms, uniqueness, Laue classes, and cross-setting invariants" {
  let seen_fingerprints : Map[String, Int32] = Map([])
  let num_pg_order : Map[Int32, Int32] = Map([])
  let num_laue_order : Map[Int32, Int32] = Map([])
  let num_centro : Map[Int32, Bool] = Map([])
  let num_wyck_cnt : Map[Int32, Int32] = Map([])

  for h = 1; h <= 530; h = h + 1 {
    let entry = @crystal.spacegroup_table[h - 1]
    let sg = @crystal.SpaceGroup::from_hall_number(h)
    assert_eq(sg.hall_number, h)
    assert_eq(sg.number, entry.number)
    assert_eq(sg.order(), entry.expected_order)

    // 1. Centering count & coset decomposition: |G| == |PG| * |T_cent|
    let cent_n = sg.centering_translations.length()
    let expected_cent_n = match sg.centering {
      @crystal.Primitive => 1
      @crystal.AFace | @crystal.BFace | @crystal.CFace | @crystal.Body => 2
      @crystal.Rhombohedral => 3
      @crystal.Face => 4
    }
    assert_eq(cent_n, expected_cent_n)
    let pg_n = sg.point_group_rotations().length()
    assert_eq(sg.order(), pg_n * cent_n)

    // 2. Centrosymmetry & valid crystallographic Laue group order
    let laue_n = sg.laue_rotations().length()
    if sg.centrosymmetric {
      assert_eq(laue_n, pg_n)
    } else {
      assert_eq(laue_n, 2 * pg_n)
    }
    assert_true(
      laue_n == 2 ||
      laue_n == 4 ||
      laue_n == 6 ||
      laue_n == 8 ||
      laue_n == 12 ||
      laue_n == 16 ||
      laue_n == 24 ||
      laue_n == 48,
    )

    // 3. Full group axioms: unimodular det, identity, inverses, and FULL pairwise closure a*b in G
    let keys : Map[String, Bool] = Map([])
    let sorted_keys : Array[String] = []
    let mut has_id = false
    for op in sg.operations {
      let d = op.det()
      assert_true(d == 1 || d == -1)
      let k = op.canonical_key()
      assert_false(keys.contains(k))
      keys.set(k, true)
      sorted_keys.push(k)
      if op.is_identity() {
        has_id = true
      }
    }
    assert_true(has_id)
    for op in sg.operations {
      assert_true(keys.contains(op.inverse().canonical_key()))
    }
    for a in sg.operations {
      for b in sg.operations {
        assert_true(keys.contains(a.compose(b).canonical_key()))
      }
    }

    // 4. Operation-set uniqueness across all 530 Hall settings:
    // In ITC Vol. B / spglib, 527 of 530 settings have unique operation sets; the ONLY 3 identical
    // pairs are the origin-choice-1 axis permutations of No. 68 (Ccce): (322,324), (326,328), (330,332).
    sorted_keys.sort()
    let fp = StringBuilder()
    for k in sorted_keys {
      fp.write_string(k)
      fp.write_char(';')
    }
    let fp_str = fp.to_string()
    match seen_fingerprints.get(fp_str) {
      Some(prev_h) =>
        assert_true(
          (prev_h == 322 && h == 324) ||
          (prev_h == 326 && h == 328) ||
          (prev_h == 330 && h == 332),
        )
      None => seen_fingerprints.set(fp_str, h)
    }

    // 5. Cross-setting invariance for all Hall settings sharing the same IT number (1..230)
    let ws = sg.wyckoff_positions()
    let w_cnt = ws.length()
    for w in ws {
      assert_eq(sg.order() % w.multiplicity, 0)
    }
    match num_pg_order.get(sg.number) {
      Some(prev_pg) => {
        assert_eq(pg_n, prev_pg)
        assert_eq(laue_n, num_laue_order.get(sg.number).unwrap())
        assert_eq(sg.centrosymmetric, num_centro.get(sg.number).unwrap())
        assert_eq(w_cnt, num_wyck_cnt.get(sg.number).unwrap())
      }
      None => {
        num_pg_order.set(sg.number, pg_n)
        num_laue_order.set(sg.number, laue_n)
        num_centro.set(sg.number, sg.centrosymmetric)
        num_wyck_cnt.set(sg.number, w_cnt)
      }
    }
  }
  assert_eq(seen_fingerprints.length(), 527)
  assert_eq(num_pg_order.length(), 230)

  // Verify from_xyz_ops uniquely recovers hall_number for representative settings
  // across all crystal systems, origin choices 1/2, monoclinic axes, and R/H settings
  let sample_halls = [
    1, 2, 3, 6, 81, 335, 336, 426, 427, 458, 459, 460, 461, 480, 525, 526, 530,
  ]
  for h in sample_halls {
    let sg = @crystal.SpaceGroup::from_hall_number(h)
    let xyzs : Array[String] = []
    for op in sg.operations {
      xyzs.push(op.to_xyz())
    }
    let recovered = @crystal.SpaceGroup::from_xyz_ops(xyzs)
    assert_eq(recovered.hall_number, h)
  }
}

///|
test "F-24 & F-32: Species::parse edge cases and exact centering inference" {
  // F-24: Fractional oxidation states must NOT concatenate digits across '.'
  let fe25 = @crystal.Species::parse("Fe2.5+")
  assert_eq(fe25.element.symbol, "Fe")
  assert_eq(fe25.charge, 2)
  let fe25_alt = @crystal.Species::parse("Fe+2.5")
  assert_eq(fe25_alt.element.symbol, "Fe")
  assert_eq(fe25_alt.charge, 2)
  let o15 = @crystal.Species::parse("O1.5-")
  assert_eq(o15.element.symbol, "O")
  assert_eq(o15.charge, -1)

  // CIF labels without type_symbol
  let oa1 = @crystal.Species::parse("Oa1")
  assert_eq(oa1.element.symbol, "O")
  assert_eq(oa1.charge, 0)
  let oh1 = @crystal.Species::parse("OH1")
  assert_eq(oh1.element.symbol, "O")
  assert_eq(oh1.charge, 0)
  let ca1 = @crystal.Species::parse("C_a1")
  assert_eq(ca1.element.symbol, "C")
  assert_eq(ca1.charge, 0)
  let o_hyph = @crystal.Species::parse("O1-a")
  assert_eq(o_hyph.element.symbol, "O")
  assert_eq(o_hyph.charge, 0)
  let fe3 = @crystal.Species::parse("Fe3+")
  assert_eq(fe3.element.symbol, "Fe")
  assert_eq(fe3.charge, 3)
  let o2m = @crystal.Species::parse("O2-")
  assert_eq(o2m.element.symbol, "O")
  assert_eq(o2m.charge, -2)
  let deut = @crystal.Species::parse("D")
  assert_eq(deut.element.symbol, "H")
  assert_true(approx(deut.element.atomic_weight, 2.0141, 1.0e-4))

  let mut caught_invalid = false
  let _ : @crystal.Species? = Some(@crystal.Species::parse("Zz1")) catch {
    @crystal.InvalidElement(_) => {
      caught_invalid = true
      None
    }
    _ => None
  }
  assert_true(caught_invalid)

  // F-32: Exact centering inference — supercell translations must NOT be misclassified as F or R!
  let super4 = @crystal.SpaceGroup::from_xyz_ops([
    "x, y, z", "x+1/2, y, z", "x, y+1/2, z",
  ])
  assert_eq(super4.order(), 4)
  assert_eq(super4.centering, @crystal.Primitive)

  let super3 = @crystal.SpaceGroup::from_xyz_ops(["x, y, z", "x+1/3, y, z"])
  assert_eq(super3.order(), 3)
  assert_eq(super3.centering, @crystal.Primitive)

  // True reverse rhombohedral centering IS recognized as Rhombohedral
  let rev_r = @crystal.SpaceGroup::from_xyz_ops([
    "x, y, z", "x+1/3, y+2/3, z+1/3",
  ])
  assert_eq(rev_r.order(), 3)
  assert_eq(rev_r.centering, @crystal.Rhombohedral)

  // True F, I, A, B, C centerings
  let sg_f = @crystal.SpaceGroup::from_xyz_ops([
    "x, y, z", "x, y+1/2, z+1/2", "x+1/2, y, z+1/2",
  ])
  assert_eq(sg_f.centering, @crystal.Face)
  let sg_i = @crystal.SpaceGroup::from_xyz_ops([
    "x, y, z", "x+1/2, y+1/2, z+1/2",
  ])
  assert_eq(sg_i.centering, @crystal.Body)
  let sg_c = @crystal.SpaceGroup::from_xyz_ops(["x, y, z", "x+1/2, y+1/2, z"])
  assert_eq(sg_c.centering, @crystal.CFace)
}

///|
test "coincident independent same-species asymmetric sites accumulate occupancy" {
  let s = @crystal.CrystalStructure::new(
    "SplitSameSpecies",
    @crystal.Lattice::cubic(5.0),
    @crystal.SpaceGroup::from_hall_number(1),
    [
      @crystal.Site::single(
        "O1a",
        "O",
        @crystal.Vec3::new(0.25, 0.25, 0.25),
        occupancy=0.5,
        b_iso=0.8,
      ),
      @crystal.Site::single(
        "O1b",
        "O",
        @crystal.Vec3::new(0.25, 0.25, 0.25),
        occupancy=0.5,
        b_iso=1.2,
      ),
    ],
  )
  let exp = s.expanded_sites()
  assert_eq(exp.length(), 1)
  assert_eq(exp[0].occupancies.length(), 1)
  assert_true(approx(exp[0].total_occupancy(), 1.0, 1.0e-12))
  assert_true(approx(exp[0].b_iso, 1.0, 1.0e-12))
}

///|
test "CrystalStructure::composition bridge for rutile TiO2 and disordered mixed-site perovskite" {
  // 1. Rutile TiO2 (P4_2/mnm No. 136, Z = 2: 2 Ti + 4 O in conventional unit cell)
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
  let comp_ru = rutile.composition()
  assert_eq(comp_ru.reduced_formula(), "TiO2")
  assert_true(approx(comp_ru.amount("Ti"), 2.0, 1.0e-12))
  assert_true(approx(comp_ru.amount("O"), 4.0, 1.0e-12))
  assert_true(approx(comp_ru.total_atoms(), 6.0, 1.0e-12))
  let (red_ru, z_ru) = comp_ru.reduced_composition()
  assert_true(approx(z_ru, 2.0, 1.0e-12))
  assert_true(
    approx(
      red_ru.molar_mass(),
      @composition.Composition::parse("TiO2").molar_mass(),
      1.0e-10,
    ),
  )
  assert_true(
    approx(comp_ru.molar_mass(), rutile.unit_cell_molar_mass(), 1.0e-6),
  )
  assert_true(approx(comp_ru.atomic_fraction("Ti"), 1.0 / 3.0, 1.0e-12))
  assert_true(approx(comp_ru.atomic_fraction("O"), 2.0 / 3.0, 1.0e-12))

  // 2. Disordered mixed-site + oxygen-deficient perovskite: La0.7Sr0.3MnO2.85 (Pm-3m, Z = 1)
  let mixed_a = @crystal.Site::mixed(
    "A1",
    [
      @crystal.SiteOccupancy::new(
        @crystal.Species::parse("La3+"),
        occupancy=0.7,
      ),
      @crystal.SiteOccupancy::new(
        @crystal.Species::parse("Sr2+"),
        occupancy=0.3,
      ),
    ],
    @crystal.Vec3::zero(),
  )
  let lsmo = @crystal.CrystalStructure::new(
    "LSMO_vac",
    @crystal.Lattice::cubic(3.88),
    @crystal.SpaceGroup::from_number(221),
    [
      mixed_a,
      @crystal.Site::single("Mn1", "Mn3+", @crystal.Vec3::new(0.5, 0.5, 0.5)),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.5, 0.5, 0.0),
        occupancy=0.95,
      ),
    ],
  )
  let comp_lsmo = lsmo.composition()
  let expected_lsmo = @composition.Composition::parse("La0.7Sr0.3MnO2.85")
  assert_true(comp_lsmo.almost_equals(expected_lsmo, tol=1.0e-12))
  assert_true(approx(comp_lsmo.amount("La"), 0.7, 1.0e-12))
  assert_true(approx(comp_lsmo.amount("Sr"), 0.3, 1.0e-12))
  assert_true(approx(comp_lsmo.amount("Mn"), 1.0, 1.0e-12))
  assert_true(approx(comp_lsmo.amount("O"), 2.85, 1.0e-12))
  assert_true(
    approx(comp_lsmo.molar_mass(), expected_lsmo.molar_mass(), 1.0e-10),
  )
  assert_true(
    approx(comp_lsmo.molar_mass(), lsmo.unit_cell_molar_mass(), 1.0e-5),
  )

  // 3. Empty structure raises InvalidStructure
  let empty = @crystal.CrystalStructure::new(
    "Empty",
    @crystal.Lattice::cubic(4.0),
    @crystal.SpaceGroup::from_number(1),
    [],
  )
  assert_true(
    (Ok(empty.composition()) catch { e => Err(e) })
    is Err(@crystal.InvalidStructure(_)),
  )
}
