///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
fn find_decomp(
  products : Array[@thermo.DecompositionProduct],
  name : String,
) -> Double? {
  for p in products {
    if p.entry_name == name {
      return Some(p.atomic_fraction)
    }
  }
  None
}

///|
fn find_mu(pairs : Array[(String, Double)], element : String) -> Double? {
  for pair in pairs {
    if pair.0 == element {
      return Some(pair.1)
    }
  }
  None
}

///|
test "binary Fe-O convex hull: ground states, metastable phase, decomposition, chemical potentials" {
  // Reference energies: Fe = -8.30 eV/atom, O2 total = -9.80 eV (-4.90 eV/atom)
  let fe = @thermo.PhaseEntry::new("Fe_bcc", "Fe", -8.30)
  let fe_fcc = @thermo.PhaseEntry::new("Fe_fcc", "Fe", -8.20)
  let o2 = @thermo.PhaseEntry::from_total_energy("O2_gas", "O2", -9.80)
  assert_true(approx(o2.energy_per_atom_ev, -4.90, 1.0e-12))

  // FeO: x_Fe=0.5, x_O=0.5, E_ref = -6.60. Set dHf = -1.52 -> E = -8.12
  // (below Fe + Fe3O4 tie-line at -1.47 eV/atom, so FeO is a strict ground state)
  let feo = @thermo.PhaseEntry::new("FeO", "FeO", -8.12)
  // Fe3O4: x_Fe=3/7, x_O=4/7, E_ref = (3*-8.30 + 4*-4.90)/7 = -44.50/7
  // Set dHf = -1.68 -> E_total = -44.50 + 7*(-1.68) = -56.26
  let fe3o4 = @thermo.PhaseEntry::from_total_energy("Fe3O4", "Fe3O4", -56.26)
  // Fe2O3: x_Fe=0.4, x_O=0.6, E_ref = -6.26. Set dHf = -1.70 -> E = -7.96
  let fe2o3 = @thermo.PhaseEntry::new("Fe2O3", "Fe2O3", -7.96)
  // Metastable Fe2O3 polymorph (maghemite): 0.08 eV/atom above hematite
  let fe2o3_meta = @thermo.PhaseEntry::new("Fe2O3_meta", "Fe2O3", -7.88)
  // Unstable FeO2: x_Fe=1/3, x_O=2/3, E_ref = (-8.30 + 2*-4.90)/3 = -18.10/3
  // Hull at x_O=2/3 lies between Fe2O3 (x_O=0.6, dHf=-1.70) and O2 (x_O=1.0, dHf=0.0):
  // w_Fe2O3 = (1 - 2/3) / (1 - 0.6) = (1/3) / (2/5) = 5/6, w_O2 = 1/6
  // Hull dHf = (5/6)*(-1.70) = -17/12 = -1.4166666666666667
  // Set FeO2 dHf = -1.20 -> E_above_hull = 0.2166666666666667
  let feo2 = @thermo.PhaseEntry::new("FeO2", "FeO2", -18.10 / 3.0 - 1.20)

  let pd = @thermo.PhaseDiagram::build([
    fe, fe_fcc, o2, feo, fe3o4, fe2o3, fe2o3_meta, feo2,
  ])

  // Expected stable vertices: Fe_bcc, FeO, Fe3O4, Fe2O3, O2_gas (5 vertices, 4 simplices)
  assert_eq(pd.stable_entries().length(), 5)
  assert_eq(pd.simplices.length(), 4)

  // Check ground states
  let s_fe = pd.evaluate(fe)
  assert_true(s_fe.is_stable)
  assert_true(approx(s_fe.formation_energy_ev_atom, 0.0, 1.0e-12))
  assert_true(approx(s_fe.e_above_hull_ev_atom, 0.0, 1.0e-12))

  let s_fe_fcc = pd.evaluate(fe_fcc)
  assert_true(!s_fe_fcc.is_stable)
  assert_true(approx(s_fe_fcc.e_above_hull_ev_atom, 0.10, 1.0e-10))
  assert_eq(find_decomp(s_fe_fcc.decomposition, "Fe_bcc"), Some(1.0))

  let s_fe3o4 = pd.evaluate(fe3o4)
  assert_true(s_fe3o4.is_stable)
  assert_true(approx(s_fe3o4.formation_energy_ev_atom, -1.68, 1.0e-10))
  assert_true(approx(s_fe3o4.e_above_hull_ev_atom, 0.0, 1.0e-12))

  let s_meta = pd.evaluate(fe2o3_meta)
  assert_true(!s_meta.is_stable)
  assert_true(approx(s_meta.e_above_hull_ev_atom, 0.08, 1.0e-10))
  assert_true(
    approx(find_decomp(s_meta.decomposition, "Fe2O3").unwrap(), 1.0, 1.0e-10),
  )

  let s_feo2 = pd.evaluate(feo2)
  assert_true(!s_feo2.is_stable)
  assert_true(approx(s_feo2.formation_energy_ev_atom, -1.20, 1.0e-10))
  assert_true(approx(s_feo2.e_above_hull_ev_atom, 17.0 / 12.0 - 1.20, 1.0e-10))
  assert_eq(s_feo2.decomposition.length(), 2)
  assert_true(
    approx(
      find_decomp(s_feo2.decomposition, "Fe2O3").unwrap(),
      5.0 / 6.0,
      1.0e-10,
    ),
  )
  assert_true(
    approx(
      find_decomp(s_feo2.decomposition, "O2_gas").unwrap(),
      1.0 / 6.0,
      1.0e-10,
    ),
  )

  // Chemical potentials of Fe2O3 (touches two facets: [Fe3O4, Fe2O3] and [Fe2O3, O2_gas])
  let chempots = pd.chemical_potentials("Fe2O3")
  assert_eq(chempots.length(), 2)
  for facet_mu in chempots {
    let mu_fe = find_mu(facet_mu, "Fe").unwrap()
    let mu_o = find_mu(facet_mu, "O").unwrap()
    // 0.4 * mu_Fe + 0.6 * mu_O == E(Fe2O3) = -7.96
    assert_true(approx(0.4 * mu_fe + 0.6 * mu_o, -7.96, 1.0e-9))
    // Chemical potentials cannot exceed pure elemental references
    assert_true(mu_fe <= -8.30 + 1.0e-9)
    assert_true(mu_o <= -4.90 + 1.0e-9)
  }

  let all_s = pd.all_stabilities()
  assert_eq(all_s.length(), 8)
}

///|
test "ternary Li-Fe-O convex hull: exact 3-phase decomposition & hyperplane verification" {
  let li = @thermo.PhaseEntry::new("Li", "Li", -1.90)
  let fe = @thermo.PhaseEntry::new("Fe", "Fe", -8.30)
  let o2 = @thermo.PhaseEntry::from_total_energy("O2", "O2", -9.80)
  // Li2O: E_ref = -2.90, dHf = -2.00 -> E = -4.90
  let li2o = @thermo.PhaseEntry::new("Li2O", "Li2O", -4.90)
  // FeO: E_ref = -6.60, dHf = -1.50 -> E = -8.10
  let feo = @thermo.PhaseEntry::new("FeO", "FeO", -8.10)
  // Fe2O3: E_ref = -6.26, dHf = -1.70 -> E = -7.96
  let fe2o3 = @thermo.PhaseEntry::new("Fe2O3", "Fe2O3", -7.96)
  // Stable ternary LiFeO2: E_ref = -5.00, dHf = -2.05 -> E = -7.05
  let lifeo2 = @thermo.PhaseEntry::new("LiFeO2", "LiFeO2", -7.05)
  // Unstable ternary Li2FeO3: x=(1/3, 1/6, 1/2), E_ref = -4.466666666666667, dHf = -1.75
  // Hand-computed decomposition into {LiFeO2 (2/3), Li2O (1/4), O2 (1/12)}:
  // Hull dHf = (2/3)*(-2.05) + (1/4)*(-2.00) + (1/12)*0 = -1.8666666666666667
  // Exact E_above_hull = 7/60 = 0.1166666666666667 eV/atom
  let e_ref_li2feo3 = (-1.90 * 2.0 - 8.30 - 4.90 * 3.0) / 6.0
  let li2feo3 = @thermo.PhaseEntry::new(
    "Li2FeO3",
    "Li2FeO3",
    e_ref_li2feo3 - 1.75,
  )

  let pd = @thermo.PhaseDiagram::build([
    li, fe, o2, li2o, feo, fe2o3, lifeo2, li2feo3,
  ])

  // All 7 except Li2FeO3 are stable ground states
  assert_eq(pd.stable_entries().length(), 7)

  let s_lifeo2 = pd.evaluate(lifeo2)
  assert_true(s_lifeo2.is_stable)
  assert_true(approx(s_lifeo2.formation_energy_ev_atom, -2.05, 1.0e-10))
  assert_true(approx(s_lifeo2.e_above_hull_ev_atom, 0.0, 1.0e-12))

  let s_li2feo3 = pd.evaluate(li2feo3)
  assert_true(!s_li2feo3.is_stable)
  assert_true(approx(s_li2feo3.formation_energy_ev_atom, -1.75, 1.0e-10))
  assert_true(approx(s_li2feo3.e_above_hull_ev_atom, 7.0 / 60.0, 1.0e-10))
  assert_eq(s_li2feo3.decomposition.length(), 3)
  assert_true(
    approx(
      find_decomp(s_li2feo3.decomposition, "LiFeO2").unwrap(),
      2.0 / 3.0,
      1.0e-10,
    ),
  )
  assert_true(
    approx(find_decomp(s_li2feo3.decomposition, "Li2O").unwrap(), 0.25, 1.0e-10),
  )
  assert_true(
    approx(
      find_decomp(s_li2feo3.decomposition, "O2").unwrap(),
      1.0 / 12.0,
      1.0e-10,
    ),
  )

  // Verify chemical potentials of every facet touching LiFeO2 satisfy exact energy balance
  let chempots = pd.chemical_potentials("LiFeO2")
  assert_true(chempots.length() >= 3)
  for facet_mu in chempots {
    let mu_li = find_mu(facet_mu, "Li").unwrap()
    let mu_fe = find_mu(facet_mu, "Fe").unwrap()
    let mu_o = find_mu(facet_mu, "O").unwrap()
    assert_true(
      approx(0.25 * mu_li + 0.25 * mu_fe + 0.50 * mu_o, -7.05, 1.0e-9),
    )
    assert_true(mu_li <= -1.90 + 1.0e-9)
    assert_true(mu_fe <= -8.30 + 1.0e-9)
    assert_true(mu_o <= -4.90 + 1.0e-9)
  }
}

///|
test "quaternary (N=4) and quinary (N=5) convex hull phase diagrams and error cases" {
  // Quaternary Li-Ni-Mn-O with zero elemental references for clean hand-checked energies
  let li = @thermo.PhaseEntry::new("Li", "Li", 0.0)
  let ni = @thermo.PhaseEntry::new("Ni", "Ni", 0.0)
  let mn = @thermo.PhaseEntry::new("Mn", "Mn", 0.0)
  let o = @thermo.PhaseEntry::new("O", "O", 0.0)
  let li2o = @thermo.PhaseEntry::new("Li2O", "Li2O", -2.0)
  let nio = @thermo.PhaseEntry::new("NiO", "NiO", -1.2)
  let mno2 = @thermo.PhaseEntry::new("MnO2", "MnO2", -1.8)
  // Li2NiMnO4 = (1/4 Li2O + 1/4 NiO + 1/4 MnO2 ... let's check atom fractions):
  // Li2NiMnO4 has 8 atoms: 2 Li, 1 Ni, 1 Mn, 4 O
  // = 3/8 Li2O (2 Li, 1 O -> 3 atoms) + 2/8 NiO (1 Ni, 1 O -> 2 atoms) + 3/8 MnO2 (1 Mn, 2 O -> 3 atoms)!
  // Exact mixture hull energy = (3/8)*(-2.0) + (2/8)*(-1.2) + (3/8)*(-1.8)
  //                           = -0.75 - 0.30 - 0.675 = -1.725 eV/atom
  // Set Li2NiMnO4 energy = -1.60 eV/atom (unstable by 0.125 eV/atom!)
  let lnmo = @thermo.PhaseEntry::new("Li2NiMnO4", "Li2NiMnO4", -1.60)
  let pd4 = @thermo.PhaseDiagram::build([li, ni, mn, o, li2o, nio, mno2, lnmo])
  let s_lnmo = pd4.evaluate(lnmo)
  assert_true(!s_lnmo.is_stable)
  assert_true(approx(s_lnmo.e_above_hull_ev_atom, 0.125, 1.0e-10))
  assert_eq(s_lnmo.decomposition.length(), 3)
  assert_true(
    approx(find_decomp(s_lnmo.decomposition, "Li2O").unwrap(), 0.375, 1.0e-10),
  )
  assert_true(
    approx(find_decomp(s_lnmo.decomposition, "NiO").unwrap(), 0.25, 1.0e-10),
  )
  assert_true(
    approx(find_decomp(s_lnmo.decomposition, "MnO2").unwrap(), 0.375, 1.0e-10),
  )

  // Quinary (N=5) Li-Ni-Mn-Co-O with a stable 5-component phase and an unstable 5-component phase
  let co = @thermo.PhaseEntry::new("Co", "Co", 0.0)
  let nmc111 = @thermo.PhaseEntry::new("Li3NiMnCoO6", "Li3NiMnCoO6", -2.20)
  // Unstable phase at exact midpoint of Li3NiMnCoO6 (0.5) and O (0.5):
  // Composition: 3 Li, 1 Ni, 1 Mn, 1 Co, 18 O -> 24 atoms
  // Hull dHf = 0.5 * (-2.20) + 0.5 * 0.0 = -1.10; set dHf = -0.95 -> E_hull = 0.15
  let nmc_ox = @thermo.PhaseEntry::new("Li3NiMnCoO18", "Li3NiMnCoO18", -0.95)
  let pd5 = @thermo.PhaseDiagram::build([li, ni, mn, co, o, nmc111, nmc_ox])
  let s_nmc = pd5.evaluate(nmc111)
  assert_true(s_nmc.is_stable)
  assert_true(approx(s_nmc.e_above_hull_ev_atom, 0.0, 1.0e-12))
  let s_ox = pd5.evaluate(nmc_ox)
  assert_true(!s_ox.is_stable)
  assert_true(approx(s_ox.e_above_hull_ev_atom, 0.15, 1.0e-10))
  assert_true(
    approx(
      find_decomp(s_ox.decomposition, "Li3NiMnCoO6").unwrap(),
      0.5,
      1.0e-10,
    ),
  )
  assert_true(
    approx(find_decomp(s_ox.decomposition, "O").unwrap(), 0.5, 1.0e-10),
  )

  // Missing elemental reference raises IncompleteSystem
  assert_true(
    (Ok(@thermo.PhaseDiagram::build([li, li2o])) catch { e => Err(e) })
    is Err(@thermo.IncompleteSystem(_)),
  )
  // Empty entries raises InvalidEntry
  assert_true(
    (Ok(@thermo.PhaseDiagram::build([])) catch { e => Err(e) })
    is Err(@thermo.InvalidEntry(_)),
  )
}

///|
test "regular solution omega = 20000 J/mol: exact Tc, binodal, spinodal, and single-phase above Tc" {
  let omega = 20000.0
  let model = @thermo.RedlichKisterModel::regular(omega)
  let tc = @thermo.regular_solution_critical_temp_k(omega)
  let expected_tc = omega / (2.0 * @thermo.GAS_CONST_J_MOL_K)
  assert_true(approx(tc, expected_tc, 1.0e-12))
  assert_true(approx(tc, 1202.72355, 1.0e-4))

  // Above Tc: strictly single-phase (no miscibility gap)
  let gap_above = model.find_miscibility_gap(1300.0)
  assert_true(!gap_above.has_gap)
  let gap_at_tc = model.find_miscibility_gap(tc + 1.0e-3)
  assert_true(!gap_at_tc.has_gap)

  // Below Tc at T = 900 K, 600 K, and 1150 K
  let temps = [600.0, 900.0, 1150.0]
  for t in temps {
    let gap = model.find_miscibility_gap(t)
    assert_true(gap.has_gap)
    assert_true(gap.binodal_x1 > 0.0 && gap.binodal_x1 < gap.spinodal_x1)
    assert_true(gap.spinodal_x1 < gap.spinodal_x2)
    assert_true(gap.spinodal_x2 < gap.binodal_x2 && gap.binodal_x2 < 1.0)

    // Exact symmetry for regular solution
    assert_true(approx(gap.binodal_x1 + gap.binodal_x2, 1.0, 1.0e-10))
    assert_true(approx(gap.spinodal_x1 + gap.spinodal_x2, 1.0, 1.0e-10))

    // Exact textbook binodal equation: ln((1 - x) / x) = (omega / (R * T)) * (1 - 2x)
    let rt = @thermo.GAS_CONST_J_MOL_K * t
    let lhs = @math.ln((1.0 - gap.binodal_x1) / gap.binodal_x1)
    let rhs = omega / rt * (1.0 - 2.0 * gap.binodal_x1)
    assert_true(approx(lhs, rhs, 1.0e-9))

    // Exact textbook spinodal equation: x * (1 - x) = R * T / (2 * omega)
    let spin_prod = gap.spinodal_x1 * (1.0 - gap.spinodal_x1)
    let expected_prod = rt / (2.0 * omega)
    assert_true(approx(spin_prod, expected_prod, 1.0e-10))
    assert_true(approx(model.d2g_dx2_j_mol(gap.spinodal_x1, t), 0.0, 1.0e-7))
    assert_true(approx(model.d2g_dx2_j_mol(gap.spinodal_x2, t), 0.0, 1.0e-7))
  }

  // Endpoint ideal mixing Gibbs = 0
  assert_true(
    approx(@thermo.ideal_mixing_gibbs_j_mol(0.0, 1000.0), 0.0, 1.0e-12),
  )
  assert_true(
    approx(@thermo.ideal_mixing_gibbs_j_mol(1.0, 1000.0), 0.0, 1.0e-12),
  )
  // Equimolar ideal mixing Gibbs = -R * T * ln(2)
  assert_true(
    approx(
      @thermo.ideal_mixing_gibbs_j_mol(0.5, 1000.0),
      -@thermo.GAS_CONST_J_MOL_K * 1000.0 * @math.ln(2.0),
      1.0e-9,
    ),
  )
}

///|
test "asymmetric subregular Redlich-Kister model: analytical d2g_dx2 and common-tangent binodal" {
  let model = @thermo.RedlichKisterModel::new([18000.0, 4500.0, 2000.0], l_temp_j_mol_k=[
    -2.0, 1.5, 0.0,
  ])
  let t = 800.0

  // Verify analytical d2g_dx2 against central finite difference
  let h = 1.0e-5
  for x in [0.15, 0.35, 0.65, 0.85] {
    let g_m = model.mixing_gibbs_j_mol(x - h, t)
    let g_0 = model.mixing_gibbs_j_mol(x, t)
    let g_p = model.mixing_gibbs_j_mol(x + h, t)
    let fd = (g_p - 2.0 * g_0 + g_m) / (h * h)
    let exact = model.d2g_dx2_j_mol(x, t)
    assert_true(approx(exact, fd, 1.0e-3 * (1.0 + exact.abs())))
  }

  let gap = model.find_miscibility_gap(t)
  assert_true(gap.has_gap)
  // Asymmetric gap (binodal_x1 + binodal_x2 != 1)
  assert_true((gap.binodal_x1 + gap.binodal_x2 - 1.0).abs() > 0.02)
  // Spinodal roots satisfy d2g/dx2 = 0
  assert_true(approx(model.d2g_dx2_j_mol(gap.spinodal_x1, t), 0.0, 1.0e-6))
  assert_true(approx(model.d2g_dx2_j_mol(gap.spinodal_x2, t), 0.0, 1.0e-6))
  // Common tangent verification via finite-difference slope & chord slope
  let eps = 1.0e-6
  let g1 = model.mixing_gibbs_j_mol(gap.binodal_x1, t)
  let g2 = model.mixing_gibbs_j_mol(gap.binodal_x2, t)
  let chord = (g2 - g1) / (gap.binodal_x2 - gap.binodal_x1)
  let slope1 = (
      model.mixing_gibbs_j_mol(gap.binodal_x1 + eps, t) -
      model.mixing_gibbs_j_mol(gap.binodal_x1 - eps, t)
    ) /
    (2.0 * eps)
  let slope2 = (
      model.mixing_gibbs_j_mol(gap.binodal_x2 + eps, t) -
      model.mixing_gibbs_j_mol(gap.binodal_x2 - eps, t)
    ) /
    (2.0 * eps)
  assert_true(approx(slope1, chord, 1.0e-4))
  assert_true(approx(slope2, chord, 1.0e-4))
}

///|
test "Ellingham diagram: FeO vs CO carbothermic reduction crossover and equilibrium log10(pO2)" {
  // 2 Fe + O2 -> 2 FeO: dH0 = -529.0 kJ/mol O2, dS0 = -130.6 J/(mol O2 * K)
  let feo = @thermo.EllinghamLine::new(
    "2 Fe + O2 -> 2 FeO",
    -529.0,
    -130.6,
    t_min_k=298.15,
    t_max_k=1650.0,
  )
  // 2 C + O2 -> 2 CO: dH0 = -221.0 kJ/mol O2, dS0 = +179.4 J/(mol O2 * K)
  let co = @thermo.EllinghamLine::new(
    "2 C + O2 -> 2 CO",
    -221.0,
    179.4,
    t_min_k=298.15,
    t_max_k=2500.0,
  )

  let t_cross = @thermo.ellingham_crossover_temp_k(feo, co).unwrap()
  let expected_t = 1000.0 * (-529.0 - -221.0) / (-130.6 - 179.4)
  assert_true(approx(t_cross, expected_t, 1.0e-10))
  assert_true(approx(t_cross, 993.548387, 1.0e-5))
  // At crossover, Delta G values are equal
  assert_true(approx(feo.delta_g_kj(t_cross), co.delta_g_kj(t_cross), 1.0e-10))
  // Above crossover (1200 K), CO is more negative => C reduces FeO
  assert_true(co.delta_g_kj(1200.0) < feo.delta_g_kj(1200.0))
  // Below crossover (800 K), FeO is more negative => FeO is stable against C
  assert_true(feo.delta_g_kj(800.0) < co.delta_g_kj(800.0))

  // Equilibrium log10(pO2) of Fe/FeO at 1000 K
  let dg_1000 = feo.delta_g_kj(1000.0)
  assert_true(approx(dg_1000, -398.4, 1.0e-10))
  let log_po2 = feo.eq_log10_po2(1000.0)
  let expected_log_po2 = 1000.0 *
    dg_1000 /
    (@thermo.GAS_CONST_J_MOL_K * 1000.0 * @math.ln(10.0))
  assert_true(approx(log_po2, expected_log_po2, 1.0e-10))
  assert_true(approx(log_po2, -20.810, 1.0e-2))

  // Parallel lines have no crossover
  let parallel = @thermo.EllinghamLine::new("parallel", -400.0, -130.6)
  assert_eq(@thermo.ellingham_crossover_temp_k(feo, parallel), None)
}

///|
test "Pourbaix E-pH diagram: water lines and textbook Fe-H2O equilibria at 10^-6 M" {
  // Water HER & OER stability window at 298.15 K
  let kn = @thermo.GAS_CONST_J_MOL_K *
    298.15 *
    @math.ln(10.0) /
    @thermo.FARADAY_C_MOL
  assert_true(approx(kn, 0.05915935, 1.0e-6))
  assert_true(approx(@thermo.water_her_potential_v(0.0), 0.0, 1.0e-12))
  assert_true(approx(@thermo.water_oer_potential_v(0.0), 1.229, 1.0e-12))
  assert_true(approx(@thermo.water_her_potential_v(7.0), -7.0 * kn, 1.0e-12))
  assert_true(
    approx(@thermo.water_oer_potential_v(7.0), 1.229 - 7.0 * kn, 1.0e-12),
  )

  // Textbook Fe-H2O Pourbaix species at c = 10^-6 M, 298.15 K:
  // Fe(s): G0 = 0.0 eV
  // Fe2+(aq): E0(Fe2+/Fe) = -0.440 V => G0 = -0.880 eV
  // Fe3+(aq): E0(Fe3+/Fe2+) = +0.771 V => G0 = -0.880 + 0.771 = -0.109 eV
  // Fe2O3(s): dGf0 = -742.2 kJ/mol = -7.69236 eV
  // Fe3O4(s): dGf0 = -1015.4 kJ/mol = -10.52388 eV
  let fe_s = @thermo.PourbaixSpecies::new(
    "Fe", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0,
  )
  let fe2 = @thermo.PourbaixSpecies::new(
    "Fe2+",
    "Fe2+",
    false,
    2,
    -0.880,
    1.0,
    0.0,
    0.0,
    log10_conc=-6.0,
  )
  let fe3 = @thermo.PourbaixSpecies::new(
    "Fe3+",
    "Fe3+",
    false,
    3,
    -0.109,
    1.0,
    0.0,
    0.0,
    log10_conc=-6.0,
  )
  let fe2o3 = @thermo.PourbaixSpecies::new(
    "Fe2O3",
    "Fe2O3",
    true,
    0,
    -742.2 / @thermo.EV_TO_KJ_MOL,
    2.0,
    3.0,
    0.0,
  )
  let fe3o4 = @thermo.PourbaixSpecies::new(
    "Fe3O4",
    "Fe3O4",
    true,
    0,
    -1015.4 / @thermo.EV_TO_KJ_MOL,
    3.0,
    4.0,
    0.0,
  )
  let species = [fe_s, fe2, fe3, fe2o3, fe3o4]

  // 1) Exact Fe / Fe2+ equilibrium at E = -0.440 + (kn / 2) * (-6) = -0.61748 V
  let e_fe_fe2 = -0.440 - 3.0 * kn
  assert_true(approx(e_fe_fe2, -0.61748, 1.0e-4))
  assert_true(
    approx(
      fe_s.grand_potential_ev(2.0, e_fe_fe2),
      fe2.grand_potential_ev(2.0, e_fe_fe2),
      1.0e-12,
    ),
  )
  // Below -0.617 V at pH 2 => metallic Fe immune domain (index 0)
  assert_eq(@thermo.dominant_pourbaix_species(species, 2.0, -0.65).0, 0)
  // Above -0.617 V at pH 2 => Fe2+ corrosion domain (index 1)
  assert_eq(@thermo.dominant_pourbaix_species(species, 2.0, -0.55).0, 1)

  // 2) Exact Fe2+ / Fe3+ equilibrium at E = +0.771 V (at acidic pH = 0)
  assert_true(
    approx(
      fe2.grand_potential_ev(0.0, 0.771),
      fe3.grand_potential_ev(0.0, 0.771),
      1.0e-12,
    ),
  )
  assert_eq(@thermo.dominant_pourbaix_species(species, 0.0, 0.70).0, 1)
  assert_eq(@thermo.dominant_pourbaix_species(species, 0.0, 0.85).0, 2)

  // 3) Passivation domain of Fe2O3 (index 3) at neutral & alkaline oxidizing pH
  assert_eq(@thermo.dominant_pourbaix_species(species, 7.0, 0.2).0, 3)
  assert_eq(@thermo.dominant_pourbaix_species(species, 10.0, 0.0).0, 3)

  // 4) Magnetite Fe3O4 domain (index 4) at alkaline moderately reducing potential
  assert_eq(@thermo.dominant_pourbaix_species(species, 11.0, -0.60).0, 4)

  // 5) Full 2D Pourbaix grid covers all 5 species domains
  let grid = @thermo.compute_pourbaix_diagram(
    species,
    ph_min=0.0,
    ph_max=14.0,
    n_ph=71,
    e_min_v=-1.5,
    e_max_v=1.5,
    n_e=61,
  )
  assert_eq(grid.nx_ph, 71)
  assert_eq(grid.ny_e, 61)
  assert_eq(grid.ph_values.length(), 71)
  assert_eq(grid.e_values.length(), 61)
  assert_eq(grid.dominant_index.length(), 71 * 61)
  let seen : Array[Bool] = Array::make(5, false)
  for idx in grid.dominant_index {
    seen[idx] = true
  }
  for k = 0; k < 5; k = k + 1 {
    assert_true(seen[k])
  }
}

///|
test "unary system, ternary triangulation completeness, and error validation" {
  // Unary Fe system with multiple polymorphs
  let fe_bcc = @thermo.PhaseEntry::new("Fe_bcc", "Fe", -8.30)
  let fe_hcp = @thermo.PhaseEntry::new("Fe_hcp", "Fe", -8.15)
  let pd1 = @thermo.PhaseDiagram::build([fe_bcc, fe_hcp])
  assert_eq(pd1.stable_entries().length(), 1)
  assert_eq(pd1.simplices.length(), 1)
  let s_hcp = pd1.evaluate(fe_hcp)
  assert_true(!s_hcp.is_stable)
  assert_true(approx(s_hcp.e_above_hull_ev_atom, 0.15, 1.0e-12))
  let mu1 = pd1.chemical_potentials("Fe_bcc")
  assert_eq(mu1.length(), 1)
  assert_true(approx(find_mu(mu1[0], "Fe").unwrap(), -8.30, 1.0e-12))

  // Verify ternary triangulation covers the entire compositional simplex: sum |det(X_F)| == 1.0
  let a = @thermo.PhaseEntry::new("Li", "Li", 0.0)
  let b = @thermo.PhaseEntry::new("Fe", "Fe", 0.0)
  let c = @thermo.PhaseEntry::new("O", "O", 0.0)
  let ab1 = @thermo.PhaseEntry::new("Li2Fe", "Li2Fe", -0.3)
  let ab2 = @thermo.PhaseEntry::new("LiFe2", "LiFe2", -0.35)
  let ac = @thermo.PhaseEntry::new("Li2O", "Li2O", -1.9)
  let bc = @thermo.PhaseEntry::new("FeO", "FeO", -1.4)
  let abc1 = @thermo.PhaseEntry::new("LiFeO2", "LiFeO2", -2.1)
  let abc2 = @thermo.PhaseEntry::new("Li3FeO3", "Li3FeO3", -1.8)
  let pd3 = @thermo.PhaseDiagram::build([a, b, c, ab1, ab2, ac, bc, abc1, abc2])
  let mut vol_sum = 0.0
  for s in pd3.simplices {
    let rows = Array::makei(3, fn(r) {
      let comp = pd3.entries[s[r]].composition
      Array::makei(3, fn(k) { comp.atomic_fraction(pd3.elements[k]) })
    })
    let mat = @matrix.Matrix::from_rows(rows)
    vol_sum = vol_sum + @linalg.det(mat).abs()
  }
  assert_true(approx(vol_sum, 1.0, 1.0e-10))

  // Error handling across all modules
  assert_true(
    (Ok(@thermo.PhaseEntry::new("", "FeO", -8.0)) catch { e => Err(e) })
    is Err(@thermo.InvalidEntry(_)),
  )
  assert_true(
    (Ok(@thermo.PhaseEntry::new("bad", "Xx2O3", -8.0)) catch { e => Err(e) })
    is Err(@thermo.InvalidEntry(_)),
  )
  assert_true(
    (Ok(pd1.evaluate(@thermo.PhaseEntry::new("FeO", "FeO", -8.0))) catch {
      e => Err(e)
    })
    is Err(@thermo.IncompleteSystem(_)),
  )
  assert_true(
    (Ok(@thermo.ideal_mixing_gibbs_j_mol(-0.1, 300.0)) catch { e => Err(e) })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.ideal_mixing_gibbs_j_mol(0.5, 0.0)) catch { e => Err(e) })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.regular_solution_critical_temp_k(-1000.0)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  let reg = @thermo.RedlichKisterModel::regular(10000.0)
  assert_true(
    (Ok(reg.d2g_dx2_j_mol(0.0, 500.0)) catch { e => Err(e) })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(
      @thermo.EllinghamLine::new(
        "bad",
        -100.0,
        -50.0,
        t_min_k=1000.0,
        t_max_k=500.0,
      ),
    ) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.dominant_pourbaix_species([], 7.0, 0.0)) catch { e => Err(e) })
    is Err(@thermo.InvalidEntry(_)),
  )
  assert_true(
    (Ok(@thermo.PourbaixSpecies::new("bad", "Fe", true, 0, 0.0, 0.0, 0.0, 0.0)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
}

///|
fn has_gp_phase(
  phases : Array[@thermo.GrandPotentialEntry],
  name : String,
) -> Bool {
  for p in phases {
    if p.name == name {
      return true
    }
  }
  false
}

///|
fn find_gp_entry(
  entries : Array[@thermo.GrandPotentialEntry],
  name : String,
) -> @thermo.GrandPotentialEntry? {
  for e in entries {
    if e.name == name {
      return Some(e)
    }
  }
  None
}

///|
test "open-oxygen grand potential stability: binary Fe-O phase sequence and ternary Li-Fe-O lower hull" {
  // 1. Binary Fe-O system with open O: exact analytical transition chemical potentials
  // Fe_bcc: -8.30 eV/atom (Phi = -8.30)
  // FeO:    -8.12 eV/atom (E_tot = -16.24, Phi = -16.24 - mu_O) -> Fe/FeO at mu_O = -7.94 eV
  // Fe3O4:  -56.26 eV/f.u. (Phi = (-56.26 - 4*mu_O)/3) -> FeO/Fe3O4 at mu_O = -7.54 eV
  // Fe2O3:  -7.96 eV/atom (E_tot = -39.80, Phi = (-39.80 - 3*mu_O)/2) -> Fe3O4/Fe2O3 at mu_O = -6.88 eV
  let fe = @thermo.PhaseEntry::new("Fe_bcc", "Fe", -8.30)
  let o2 = @thermo.PhaseEntry::from_total_energy("O2_gas", "O2", -9.80)
  let feo = @thermo.PhaseEntry::new("FeO", "FeO", -8.12)
  let fe3o4 = @thermo.PhaseEntry::from_total_energy("Fe3O4", "Fe3O4", -56.26)
  let fe2o3 = @thermo.PhaseEntry::new("Fe2O3", "Fe2O3", -7.96)
  let pd_feo = @thermo.PhaseDiagram::build([fe, o2, feo, fe3o4, fe2o3])

  // Pure O2 is excluded from non-open entries
  let gp_reducing = pd_feo.grand_potential("O", -8.20)
  assert_eq(gp_reducing.open_element, "O")
  assert_eq(gp_reducing.entries.length(), 4)
  assert_eq(gp_reducing.stable_phases.length(), 1)
  assert_eq(gp_reducing.stable_phases[0].name, "Fe_bcc")
  let e_fe3o4 = find_gp_entry(gp_reducing.entries, "Fe3O4").unwrap()
  assert_true(approx(e_fe3o4.open_fraction_per_non_open, 4.0 / 3.0, 1.0e-12))
  assert_true(
    approx(
      e_fe3o4.grand_potential_ev_per_non_open,
      (-56.26 - 4.0 * -8.20) / 3.0,
      1.0e-12,
    ),
  )

  // Exact coexistence at Fe / FeO boundary mu_O = -7.94 eV
  let gp_fe_feo = pd_feo.grand_potential("O", -7.94)
  assert_eq(gp_fe_feo.stable_phases.length(), 2)
  assert_true(has_gp_phase(gp_fe_feo.stable_phases, "Fe_bcc"))
  assert_true(has_gp_phase(gp_fe_feo.stable_phases, "FeO"))

  // Wustite FeO window (-7.94 < mu_O < -7.54)
  let gp_wustite = pd_feo.grand_potential("O", -7.70)
  assert_eq(gp_wustite.stable_phases.length(), 1)
  assert_eq(gp_wustite.stable_phases[0].name, "FeO")

  // Exact coexistence at FeO / Fe3O4 boundary mu_O = -7.54 eV
  let gp_feo_mag = pd_feo.grand_potential("O", -7.54)
  assert_eq(gp_feo_mag.stable_phases.length(), 2)
  assert_true(has_gp_phase(gp_feo_mag.stable_phases, "FeO"))
  assert_true(has_gp_phase(gp_feo_mag.stable_phases, "Fe3O4"))

  // Magnetite Fe3O4 window (-7.54 < mu_O < -6.88)
  let gp_mag = pd_feo.grand_potential("O", -7.20)
  assert_eq(gp_mag.stable_phases.length(), 1)
  assert_eq(gp_mag.stable_phases[0].name, "Fe3O4")

  // Hematite Fe2O3 window (mu_O > -6.88, e.g. O-rich mu_O = -4.90 eV)
  let gp_hem = pd_feo.grand_potential("O", -4.90)
  assert_eq(gp_hem.stable_phases.length(), 1)
  assert_eq(gp_hem.stable_phases[0].name, "Fe2O3")
  assert_true(
    approx(gp_hem.stable_phases[0].open_fraction_per_non_open, 1.5, 1.0e-12),
  )
  assert_true(
    approx(
      gp_hem.stable_phases[0].grand_potential_ev_per_non_open,
      -12.55,
      1.0e-12,
    ),
  )

  // 2. Ternary Li-Fe-O with open O (binary Li-Fe closed-element lower hull)
  let li = @thermo.PhaseEntry::new("Li", "Li", -1.90)
  let li2o = @thermo.PhaseEntry::new("Li2O", "Li2O", -4.90)
  let feo_t = @thermo.PhaseEntry::new("FeO", "FeO", -8.10)
  let lifeo2 = @thermo.PhaseEntry::new("LiFeO2", "LiFeO2", -7.05)
  let e_ref_li2feo3 = (-1.90 * 2.0 - 8.30 - 4.90 * 3.0) / 6.0
  let li2feo3 = @thermo.PhaseEntry::new(
    "Li2FeO3",
    "Li2FeO3",
    e_ref_li2feo3 - 1.75,
  )
  let pd_lifeo = @thermo.PhaseDiagram::build([
    li, fe, o2, li2o, feo_t, fe2o3, lifeo2, li2feo3,
  ])
  let gp_lifeo = pd_lifeo.grand_potential("O", -4.90)
  assert_eq(gp_lifeo.stable_phases.length(), 3)
  assert_true(has_gp_phase(gp_lifeo.stable_phases, "Li2O"))
  assert_true(has_gp_phase(gp_lifeo.stable_phases, "LiFeO2"))
  assert_true(has_gp_phase(gp_lifeo.stable_phases, "Fe2O3"))
  assert_true(!has_gp_phase(gp_lifeo.stable_phases, "Li2FeO3"))
  assert_true(!has_gp_phase(gp_lifeo.stable_phases, "FeO"))
}

///|
test "battery voltage profile: Li_x FePO4 single plateau (3.45 V, 169.9 mAh/g) and grand potential switching" {
  // Elemental references (chosen so FePO4 & LiFePO4 are deeply stable on the quaternary hull)
  let mu_li0 = -1.90
  let li = @thermo.PhaseEntry::new("Li", "Li", mu_li0)
  let fe = @thermo.PhaseEntry::new("Fe", "Fe", -5.00)
  let p = @thermo.PhaseEntry::new("P", "P", -5.00)
  let o2 = @thermo.PhaseEntry::new("O2", "O2", -5.00)

  // E(FePO4) = -40.00 eV/f.u. (dHf = -10.00 eV/f.u.)
  // Exact 3.45 V plateau => E(LiFePO4) = E(FePO4) + mu_Li0 - 3.45 = -45.35 eV/f.u.
  let e_fepo4 = -40.00
  let v_expected = 3.45
  let e_lifepo4 = e_fepo4 + mu_li0 - v_expected
  let fepo4 = @thermo.PhaseEntry::from_total_energy("FePO4", "FePO4", e_fepo4)
  let lifepo4 = @thermo.PhaseEntry::from_total_energy(
    "LiFePO4", "LiFePO4", e_lifepo4,
  )
  // Unstable intermediate Li0.5FePO4 lying +0.08 eV/f.u. above the two-phase tie-line
  let li05_unstable = @thermo.PhaseEntry::from_total_energy(
    "Li0.5FePO4_unstable",
    "Li0.5FePO4",
    0.5 * (e_fepo4 + e_lifepo4) + 0.08,
  )
  // Higher-energy polymorph of LiFePO4 (+0.12 eV/f.u.)
  let lifepo4_meta = @thermo.PhaseEntry::from_total_energy(
    "LiFePO4_meta",
    "LiFePO4",
    e_lifepo4 + 0.12,
  )

  let pd = @thermo.PhaseDiagram::build([
    li, fe, p, o2, fepo4, lifepo4, li05_unstable, lifepo4_meta,
  ])
  let host = @composition.Composition::parse("FePO4")
  let prof = @thermo.compute_voltage_profile(pd, "Li", host)

  assert_eq(prof.working_ion, "Li")
  assert_eq(prof.host_formula, "FePO4")
  assert_eq(prof.steps.length(), 1)
  assert_eq(prof.steps[0].phase_low, "FePO4")
  assert_eq(prof.steps[0].phase_high, "LiFePO4")
  assert_true(approx(prof.steps[0].x_low, 0.0, 1.0e-12))
  assert_true(approx(prof.steps[0].x_high, 1.0, 1.0e-12))
  assert_true(approx(prof.steps[0].voltage_v, v_expected, 1.0e-10))
  assert_true(approx(prof.average_voltage_v, v_expected, 1.0e-10))

  // Exact theoretical gravimetric capacity per discharged LiFePO4 formula unit:
  // Q = F / (3.6 * M(LiFePO4)) = 96485.33212 / (3.6 * 157.754761998) = 169.8933 mAh/g
  let m_lifepo4 = @composition.Composition::parse("LiFePO4").molar_mass()
  let expected_cap = @thermo.FARADAY_C_MOL / (3.6 * m_lifepo4)
  assert_true(approx(expected_cap, 169.9, 0.05))
  assert_true(approx(prof.steps[0].capacity_mah_g, expected_cap, 1.0e-10))
  assert_true(approx(prof.total_capacity_mah_g, expected_cap, 1.0e-10))
  assert_true(
    approx(prof.total_energy_wh_kg, v_expected * expected_cap, 1.0e-9),
  )

  // Explicit ion_ref_energy_ev override shifts voltage by exact Delta mu_Li^0
  let prof_shifted = @thermo.compute_voltage_profile(
    pd,
    "Li",
    host,
    ion_ref_energy_ev=mu_li0 + 0.15,
  )
  assert_true(
    approx(prof_shifted.average_voltage_v, v_expected + 0.15, 1.0e-10),
  )

  // Open-Li grand potential switches sharply across V = 3.45 V (mu_Li = mu_Li0 - V)
  let gp_charged = pd.grand_potential("Li", mu_li0 - 3.60)
  assert_true(has_gp_phase(gp_charged.stable_phases, "FePO4"))
  assert_true(!has_gp_phase(gp_charged.stable_phases, "LiFePO4"))

  let gp_plateau = pd.grand_potential("Li", mu_li0 - 3.45)
  assert_true(has_gp_phase(gp_plateau.stable_phases, "FePO4"))
  assert_true(has_gp_phase(gp_plateau.stable_phases, "LiFePO4"))

  let gp_discharged = pd.grand_potential("Li", mu_li0 - 3.30)
  assert_true(!has_gp_phase(gp_discharged.stable_phases, "FePO4"))
  assert_true(has_gp_phase(gp_discharged.stable_phases, "LiFePO4"))
}

///|
test "multi-step intercalation (x = 0, 0.5, 1.0): monotonic voltage steps and grand potential switching" {
  let mu_li0 = -1.90
  let li = @thermo.PhaseEntry::new("Li", "Li", mu_li0)
  let fe = @thermo.PhaseEntry::new("Fe", "Fe", -5.00)
  let p = @thermo.PhaseEntry::new("P", "P", -5.00)
  let o2 = @thermo.PhaseEntry::new("O2", "O2", -5.00)

  // Step 1 (x: 0 -> 0.5): V1 = 3.60 V
  // Step 2 (x: 0.5 -> 1.0): V2 = 3.30 V
  // Average voltage = 3.45 V
  let e0 = -40.00
  let v1 = 3.60
  let v2 = 3.30
  let e05 = e0 + 0.5 * (mu_li0 - v1)
  let e10 = e05 + 0.5 * (mu_li0 - v2)

  let p0 = @thermo.PhaseEntry::from_total_energy("FePO4", "FePO4", e0)
  let p05 = @thermo.PhaseEntry::from_total_energy(
    "Li0.5FePO4", "Li0.5FePO4", e05,
  )
  let p10 = @thermo.PhaseEntry::from_total_energy("LiFePO4", "LiFePO4", e10)
  // Unstable x = 0.25 phase lying above the (0, 0.5) convex hull edge
  let p025_bad = @thermo.PhaseEntry::from_total_energy(
    "Li0.25FePO4_unstable",
    "Li0.25FePO4",
    0.5 * (e0 + e05) + 0.05,
  )

  let pd = @thermo.PhaseDiagram::build([li, fe, p, o2, p0, p05, p10, p025_bad])
  let host = @composition.Composition::parse("FePO4")
  let prof = @thermo.compute_voltage_profile(pd, "Li", host)

  assert_eq(prof.steps.length(), 2)
  assert_eq(prof.steps[0].phase_low, "FePO4")
  assert_eq(prof.steps[0].phase_high, "Li0.5FePO4")
  assert_eq(prof.steps[1].phase_low, "Li0.5FePO4")
  assert_eq(prof.steps[1].phase_high, "LiFePO4")
  assert_true(approx(prof.steps[0].x_low, 0.0, 1.0e-12))
  assert_true(approx(prof.steps[0].x_high, 0.5, 1.0e-12))
  assert_true(approx(prof.steps[1].x_low, 0.5, 1.0e-12))
  assert_true(approx(prof.steps[1].x_high, 1.0, 1.0e-12))
  assert_true(approx(prof.steps[0].voltage_v, v1, 1.0e-10))
  assert_true(approx(prof.steps[1].voltage_v, v2, 1.0e-10))
  // Strict thermodynamic monotonicity: V_0 > V_1
  assert_true(prof.steps[0].voltage_v > prof.steps[1].voltage_v)
  assert_true(approx(prof.average_voltage_v, 0.5 * (v1 + v2), 1.0e-10))

  // Capacity & specific energy additivity
  assert_true(
    approx(
      prof.steps[0].capacity_mah_g + prof.steps[1].capacity_mah_g,
      prof.total_capacity_mah_g,
      1.0e-10,
    ),
  )
  assert_true(
    approx(
      prof.steps[0].voltage_v * prof.steps[0].capacity_mah_g +
      prof.steps[1].voltage_v * prof.steps[1].capacity_mah_g,
      prof.total_energy_wh_kg,
      1.0e-10,
    ),
  )
  assert_true(
    approx(
      prof.total_energy_wh_kg,
      prof.average_voltage_v * prof.total_capacity_mah_g,
      1.0e-10,
    ),
  )

  // Verify exact open-Li grand_potential switching across BOTH plateau voltages
  // V = 3.80 V (> 3.60 V): FePO4 stable
  let gp_hi = pd.grand_potential("Li", mu_li0 - 3.80)
  assert_true(has_gp_phase(gp_hi.stable_phases, "FePO4"))
  assert_true(!has_gp_phase(gp_hi.stable_phases, "Li0.5FePO4"))
  assert_true(!has_gp_phase(gp_hi.stable_phases, "LiFePO4"))

  // V = 3.60 V (first plateau): FePO4 & Li0.5FePO4 coexist
  let gp_p1 = pd.grand_potential("Li", mu_li0 - 3.60)
  assert_true(has_gp_phase(gp_p1.stable_phases, "FePO4"))
  assert_true(has_gp_phase(gp_p1.stable_phases, "Li0.5FePO4"))
  assert_true(!has_gp_phase(gp_p1.stable_phases, "LiFePO4"))

  // V = 3.45 V (between 3.60 V and 3.30 V): Li0.5FePO4 uniquely stable
  let gp_mid = pd.grand_potential("Li", mu_li0 - 3.45)
  assert_true(!has_gp_phase(gp_mid.stable_phases, "FePO4"))
  assert_true(has_gp_phase(gp_mid.stable_phases, "Li0.5FePO4"))
  assert_true(!has_gp_phase(gp_mid.stable_phases, "LiFePO4"))

  // V = 3.30 V (second plateau): Li0.5FePO4 & LiFePO4 coexist
  let gp_p2 = pd.grand_potential("Li", mu_li0 - 3.30)
  assert_true(!has_gp_phase(gp_p2.stable_phases, "FePO4"))
  assert_true(has_gp_phase(gp_p2.stable_phases, "Li0.5FePO4"))
  assert_true(has_gp_phase(gp_p2.stable_phases, "LiFePO4"))

  // V = 3.10 V (< 3.30 V): LiFePO4 uniquely stable
  let gp_lo = pd.grand_potential("Li", mu_li0 - 3.10)
  assert_true(!has_gp_phase(gp_lo.stable_phases, "FePO4"))
  assert_true(!has_gp_phase(gp_lo.stable_phases, "Li0.5FePO4"))
  assert_true(has_gp_phase(gp_lo.stable_phases, "LiFePO4"))

  // Error validation for grand_potential & compute_voltage_profile
  assert_true(
    (Ok(pd.grand_potential("Na", -1.5)) catch { e => Err(e) })
    is Err(@thermo.IncompleteSystem(_)),
  )
  let pd_unary = @thermo.PhaseDiagram::build([li])
  assert_true(
    (Ok(pd_unary.grand_potential("Li", -1.9)) catch { e => Err(e) })
    is Err(@thermo.IncompleteSystem(_)),
  )
  assert_true(
    (Ok(pd.grand_potential("Li", -1.9, tol=-1.0e-5)) catch { e => Err(e) })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.compute_voltage_profile(pd, "Xx", host)) catch { e => Err(e) })
    is Err(@thermo.InvalidParameter(_)),
  )
  let bad_host = @composition.Composition::parse("LiFePO4")
  assert_true(
    (Ok(@thermo.compute_voltage_profile(pd, "Li", bad_host)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  let missing_host = @composition.Composition::parse("Fe2O3")
  assert_true(
    (Ok(@thermo.compute_voltage_profile(pd, "Li", missing_host)) catch {
      e => Err(e)
    })
    is Err(@thermo.IncompleteSystem(_)),
  )
}

///|
test "multivalent working ion valence in compute_voltage_profile (Mg2+, Al3+, unknown ion)" {
  // 1. Mg2+ intercalation into TiS2 (z = 2 auto-resolved):
  // E(TiS2) = -18.00 eV/f.u., mu_Mg0 = -1.50 eV/atom
  // Set Delta G = E(MgTiS2) - E(TiS2) - mu_Mg0 = -4.00 eV/f.u.
  // Naive z=1 voltage would be 4.00 V; exact Mg2+ (z=2) voltage is 2.00 V (1/2x)
  // Exact Mg2+ capacity is 2 * F / (3.6 * M(MgTiS2)) (2x naive z=1)
  let mu_mg0 = -1.50
  let mg = @thermo.PhaseEntry::new("Mg", "Mg", mu_mg0)
  let ti = @thermo.PhaseEntry::new("Ti", "Ti", -7.00)
  let s = @thermo.PhaseEntry::new("S", "S", -4.00)
  let e_tis2 = -18.00
  let e_mgtis2 = e_tis2 + mu_mg0 - 4.00
  let tis2 = @thermo.PhaseEntry::from_total_energy("TiS2", "TiS2", e_tis2)
  let mgtis2 = @thermo.PhaseEntry::from_total_energy(
    "MgTiS2", "MgTiS2", e_mgtis2,
  )
  let pd_mg = @thermo.PhaseDiagram::build([mg, ti, s, tis2, mgtis2])
  let host_tis2 = @composition.Composition::parse("TiS2")

  let prof_mg = @thermo.compute_voltage_profile(pd_mg, "Mg", host_tis2)
  let prof_mg_z1 = @thermo.compute_voltage_profile(
    pd_mg,
    "Mg",
    host_tis2,
    ion_charge=1,
  )
  assert_eq(prof_mg.working_ion, "Mg")
  assert_eq(prof_mg.ion_charge, 2)
  assert_eq(prof_mg.steps.length(), 1)
  assert_true(approx(prof_mg.steps[0].voltage_v, 2.00, 1.0e-10))
  assert_true(approx(prof_mg.average_voltage_v, 2.00, 1.0e-10))
  assert_true(
    approx(
      prof_mg.average_voltage_v,
      0.5 * prof_mg_z1.average_voltage_v,
      1.0e-12,
    ),
  )
  let m_mgtis2 = @composition.Composition::parse("MgTiS2").molar_mass()
  let cap_z1 = @thermo.FARADAY_C_MOL / (3.6 * m_mgtis2)
  assert_true(approx(prof_mg.total_capacity_mah_g, 2.0 * cap_z1, 1.0e-10))
  assert_true(
    approx(
      prof_mg.total_capacity_mah_g,
      2.0 * prof_mg_z1.total_capacity_mah_g,
      1.0e-10,
    ),
  )
  assert_true(
    approx(
      prof_mg.total_energy_wh_kg,
      prof_mg.average_voltage_v * prof_mg.total_capacity_mah_g,
      1.0e-9,
    ),
  )

  // 2. Al3+ intercalation with explicit ion_charge=3 and auto-resolution:
  let mu_al0 = -3.70
  let al = @thermo.PhaseEntry::new("Al", "Al", mu_al0)
  let v_el = @thermo.PhaseEntry::new("V", "V", -8.00)
  let o_el = @thermo.PhaseEntry::new("O", "O", -4.90)
  let e_v2o5 = -50.00
  // Delta G = -5.40 eV => V(z=3) = 1.80 V (vs naive z=1: 5.40 V)
  let e_alv2o5 = e_v2o5 + mu_al0 - 5.40
  let v2o5 = @thermo.PhaseEntry::from_total_energy("V2O5", "V2O5", e_v2o5)
  let alv2o5 = @thermo.PhaseEntry::from_total_energy(
    "AlV2O5", "AlV2O5", e_alv2o5,
  )
  let pd_al = @thermo.PhaseDiagram::build([al, v_el, o_el, v2o5, alv2o5])
  let host_v2o5 = @composition.Composition::parse("V2O5")

  let prof_al_auto = @thermo.compute_voltage_profile(pd_al, "Al", host_v2o5)
  let prof_al_explicit = @thermo.compute_voltage_profile(
    pd_al,
    "Al",
    host_v2o5,
    ion_charge=3,
  )
  assert_eq(prof_al_auto.ion_charge, 3)
  assert_eq(prof_al_explicit.ion_charge, 3)
  assert_true(approx(prof_al_explicit.average_voltage_v, 1.80, 1.0e-10))
  assert_true(
    approx(
      prof_al_auto.average_voltage_v,
      prof_al_explicit.average_voltage_v,
      1.0e-12,
    ),
  )
  let m_alv2o5 = @composition.Composition::parse("AlV2O5").molar_mass()
  let expected_al_cap = 3.0 * @thermo.FARADAY_C_MOL / (3.6 * m_alv2o5)
  assert_true(
    approx(prof_al_explicit.total_capacity_mah_g, expected_al_cap, 1.0e-10),
  )

  // 3. Unknown working ion (Fe) without ion_charge raises InvalidParameter,
  //    while explicit ion_charge succeeds; non-positive ion_charge raises InvalidParameter.
  let fe = @thermo.PhaseEntry::new("Fe", "Fe", -8.30)
  let fetis2 = @thermo.PhaseEntry::from_total_energy(
    "FeTiS2",
    "FeTiS2",
    e_tis2 - 8.30 - 3.00,
  )
  let pd_fe = @thermo.PhaseDiagram::build([fe, ti, s, tis2, fetis2])
  assert_true(
    (Ok(@thermo.compute_voltage_profile(pd_fe, "Fe", host_tis2)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  let prof_fe2 = @thermo.compute_voltage_profile(
    pd_fe,
    "Fe",
    host_tis2,
    ion_charge=2,
  )
  assert_eq(prof_fe2.ion_charge, 2)
  assert_true(approx(prof_fe2.average_voltage_v, 1.50, 1.0e-10))
  assert_true(
    (Ok(@thermo.compute_voltage_profile(pd_mg, "Mg", host_tis2, ion_charge=0)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.compute_voltage_profile(pd_mg, "Mg", host_tis2, ion_charge=-2)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
}

///|
test "PhaseDiagram::evaluate preserves negative hull distance for candidates below the hull" {
  let fe = @thermo.PhaseEntry::new("Fe", "Fe", -8.30)
  let o2 = @thermo.PhaseEntry::from_total_energy("O2", "O2", -9.80)
  // Fe2O3: x_Fe=0.4, x_O=0.6, E_ref = -6.26, dHf = -1.70 -> E = -7.96
  let fe2o3 = @thermo.PhaseEntry::new("Fe2O3", "Fe2O3", -7.96)
  let pd = @thermo.PhaseDiagram::build([fe, o2, fe2o3])

  // New candidate phase FeO at x_O = 0.5:
  // Existing hull tie-line Fe (x_O=0, dHf=0) -- Fe2O3 (x_O=0.6, dHf=-1.70)
  // At x_O = 0.5: E_hull_hf = (5/6) * (-1.70) = -17/12 = -1.4166666666666667 eV/atom
  // Set candidate dHf = -1.5666666666666667 (exactly 0.15 eV/atom BELOW the hull!)
  let e_ref_feo = 0.5 * -8.30 + 0.5 * -4.90
  let hull_hf_feo = 5.0 / 6.0 * -1.70
  let stab_delta = -0.15
  let cand_below = @thermo.PhaseEntry::new(
    "FeO_candidate",
    "FeO",
    e_ref_feo + hull_hf_feo + stab_delta,
  )

  // Default (allow_negative=false): distance_to_hull_ev_atom is signed (-0.15), e_above_hull_ev_atom is clamped (0.0)
  let res_clamped = pd.evaluate(cand_below)
  assert_true(res_clamped.is_stable)
  assert_true(approx(res_clamped.distance_to_hull_ev_atom, stab_delta, 1.0e-10))
  assert_true(res_clamped.distance_to_hull_ev_atom < 0.0)
  assert_true(approx(res_clamped.e_above_hull_ev_atom, 0.0, 1.0e-12))

  // With allow_negative=true: BOTH distance_to_hull_ev_atom and e_above_hull_ev_atom retain -0.15
  let res_signed = pd.evaluate(cand_below, allow_negative=true)
  assert_true(res_signed.is_stable)
  assert_true(approx(res_signed.distance_to_hull_ev_atom, stab_delta, 1.0e-10))
  assert_true(approx(res_signed.e_above_hull_ev_atom, stab_delta, 1.0e-10))
  assert_true(res_signed.e_above_hull_ev_atom < 0.0)
}

///|
test "ThermoError Show, Pourbaix validation, and temperature-dependent OER potential" {
  // Show implementation on ThermoError variants
  let e1 : @thermo.ThermoError = @thermo.InvalidEntry("bad entry")
  let e2 : @thermo.ThermoError = @thermo.IncompleteSystem("missing ref")
  let e3 : @thermo.ThermoError = @thermo.InvalidParameter("bad param")
  let e4 : @thermo.ThermoError = @thermo.SolverFailed("no convergence")
  assert_eq("\{e1}", "InvalidEntry(bad entry)")
  assert_eq("\{e2}", "IncompleteSystem(missing ref)")
  assert_eq("\{e3}", "InvalidParameter(bad param)")
  assert_eq("\{e4}", "SolverFailed(no convergence)")

  // Temperature-dependent water OER line: E_OER(pH, T) = 1.229 - 0.000846*(T - 298.15) - k_N(T)*pH
  let t_hot = 373.15
  let kn_hot = @thermo.GAS_CONST_J_MOL_K *
    t_hot *
    @math.ln(10.0) /
    @thermo.FARADAY_C_MOL
  let expected_oer_0 = 1.229 - 0.000846 * (t_hot - 298.15)
  assert_true(
    approx(
      @thermo.water_oer_potential_v(0.0, temp_k=t_hot),
      expected_oer_0,
      1.0e-12,
    ),
  )
  assert_true(
    approx(
      @thermo.water_oer_potential_v(7.0, temp_k=t_hot),
      expected_oer_0 - 7.0 * kn_hot,
      1.0e-12,
    ),
  )

  // Pourbaix grid validation rejects n_ph < 2, n_e < 2, ph_max <= ph_min, e_max_v <= e_min_v
  let sp = [
    @thermo.PourbaixSpecies::new("Fe", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
    @thermo.PourbaixSpecies::new("Fe2+", "Fe2+", false, 2, -0.88, 1.0, 0.0, 0.0),
  ]
  assert_true(
    (Ok(@thermo.compute_pourbaix_diagram(sp, n_ph=1, n_e=5)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.compute_pourbaix_diagram(sp, n_ph=5, n_e=1)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.compute_pourbaix_diagram(sp, ph_min=7.0, ph_max=7.0)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@thermo.compute_pourbaix_diagram(sp, e_min_v=1.0, e_max_v=0.5)) catch {
      e => Err(e)
    })
    is Err(@thermo.InvalidParameter(_)),
  )
  let g_hot = @thermo.compute_pourbaix_diagram(sp, n_ph=5, n_e=5, temp_k=t_hot)
  assert_true(approx(g_hot.temperature_k, t_hot, 1.0e-12))
  assert_eq(g_hot.species_charges, [0, 2])
}

///|
fn verify_nd_hull_kkt_exactness(pd : @thermo.PhaseDiagram) -> Unit raise {
  let n_el = pd.elements.length()
  let m = pd.entries.length()
  let x_vecs : Array[Array[Double]] = Array::makei(m, fn(i) {
    Array::makei(n_el, fn(k) {
      pd.entries[i].composition.atomic_fraction(pd.elements[k])
    })
  })
  let hfs : Array[Double] = []
  for i = 0; i < m; i = i + 1 {
    hfs.push(pd.formation_energy(pd.entries[i]))
  }

  // Solve independent reference hyperplane dmu_f for every simplex facet using @linalg.solve.
  let facet_dmus : Array[Array[Double]] = []
  for s in pd.simplices {
    assert_eq(s.length(), n_el)
    let rows : Array[Array[Double]] = Array::makei(n_el, fn(r) {
      x_vecs[s[r]].copy()
    })
    let rhs : Array[Double] = Array::makei(n_el, fn(r) { hfs[s[r]] })
    let mat = @matrix.Matrix::from_rows(rows)
    let dmu = @linalg.solve(mat, rhs)
    // Verify hyperplane passes through all facet vertices.
    for r = 0; r < n_el; r = r + 1 {
      let mut dot = 0.0
      for k = 0; k < n_el; k = k + 1 {
        dot = dot + x_vecs[s[r]][k] * dmu[k]
      }
      assert_true(approx(dot, hfs[s[r]], 1.0e-9))
    }
    facet_dmus.push(dmu)
  }

  let stabilities = pd.all_stabilities()
  assert_eq(stabilities.length(), m)
  let name_to_idx : Map[String, Int32] = Map([])
  for i = 0; i < m; i = i + 1 {
    name_to_idx.set(pd.entries[i].name, i)
  }

  // Verify KKT optimality (dual lower bound + primal-dual equality + exact mass balance) for EVERY entry.
  for i = 0; i < m; i = i + 1 {
    let st = stabilities[i]
    let st_direct = pd.evaluate(pd.entries[i])
    assert_true(
      approx(st.e_above_hull_ev_atom, st_direct.e_above_hull_ev_atom, 1.0e-12),
    )
    assert_true(
      approx(
        st.distance_to_hull_ev_atom,
        st_direct.distance_to_hull_ev_atom,
        1.0e-12,
      ),
    )
    assert_eq(st.is_stable, st_direct.is_stable)
    assert_eq(st.decomposition.length(), st_direct.decomposition.length())

    // Global lower-bound check: no entry can lie strictly below ANY facet hyperplane.
    let mut dual_e_hull = -1.0e300
    for dmu in facet_dmus {
      let mut val = 0.0
      for k = 0; k < n_el; k = k + 1 {
        val = val + x_vecs[i][k] * dmu[k]
      }
      assert_true(hfs[i] >= val - 1.0e-8)
      if val > dual_e_hull {
        dual_e_hull = val
      }
    }
    // Primal-dual equality: E_hull from barycentric decomposition == max_f dot(x_i, dmu_f).
    let primal_e_hull = st.formation_energy_ev_atom -
      st.distance_to_hull_ev_atom
    assert_true(approx(primal_e_hull, dual_e_hull, 1.0e-8))
    assert_true(st.distance_to_hull_ev_atom >= -1.0e-8)

    // Exact mass conservation & decomposition energy check.
    let mut sum_w = 0.0
    let comp_acc = Array::make(n_el, 0.0)
    let mut decomp_hf = 0.0
    for prod in st.decomposition {
      assert_true(prod.atomic_fraction > 0.0)
      sum_w = sum_w + prod.atomic_fraction
      let pidx = name_to_idx.get(prod.entry_name).unwrap()
      decomp_hf = decomp_hf + prod.atomic_fraction * hfs[pidx]
      for k = 0; k < n_el; k = k + 1 {
        comp_acc[k] = comp_acc[k] + prod.atomic_fraction * x_vecs[pidx][k]
      }
    }
    assert_true(approx(sum_w, 1.0, 1.0e-9))
    for k = 0; k < n_el; k = k + 1 {
      assert_true(approx(comp_acc[k], x_vecs[i][k], 1.0e-8))
    }
    assert_true(approx(decomp_hf, primal_e_hull, 1.0e-8))
  }

  // Every stable_index must evaluate as stable with 0 e_above_hull.
  for sidx in pd.stable_indices {
    assert_true(stabilities[sidx].is_stable)
    assert_true(approx(stabilities[sidx].e_above_hull_ev_atom, 0.0, 1.0e-9))
  }
}

///|
test "stress & KKT exactness equivalence: 4D (80 entries) and 5D (60 entries) hulls + Pourbaix grid" {
  // 1. 4D 80-entry stress system (same deterministic generator as benchmark)
  let entries_4d = bench_make_entries(
    ["Li", "Ni", "Mn", "O"],
    [-1.90, -5.50, -9.00, -4.90],
    80,
    0x123456789ABCDEF0UL,
  )
  let pd4 = @thermo.PhaseDiagram::build(entries_4d)
  assert_true(pd4.simplices.length() > 10)
  assert_true(pd4.stable_indices.length() > 4)
  verify_nd_hull_kkt_exactness(pd4)

  // 2. 5D 60-entry stress system (same deterministic generator as benchmark)
  let entries_5d = bench_make_entries(
    ["Li", "Ni", "Mn", "Co", "O"],
    [-1.90, -5.50, -9.00, -7.10, -4.90],
    60,
    0xFEDCBA9876543210UL,
  )
  let pd5 = @thermo.PhaseDiagram::build(entries_5d)
  assert_true(pd5.simplices.length() > 10)
  assert_true(pd5.stable_indices.length() > 5)
  verify_nd_hull_kkt_exactness(pd5)

  // 3. Analytical 5D exactness check with duplicate polymorph and exact barycentric decomposition
  let a = @thermo.PhaseEntry::new("Li", "Li", 0.0)
  let b = @thermo.PhaseEntry::new("Ni", "Ni", 0.0)
  let c = @thermo.PhaseEntry::new("Mn", "Mn", 0.0)
  let d = @thermo.PhaseEntry::new("Co", "Co", 0.0)
  let e = @thermo.PhaseEntry::new("O", "O", 0.0)
  // Center equimolar phase LiNiMnCoO with dHf = -2.0 eV/atom (splits 5-simplex into 5 simplices)
  let center = @thermo.PhaseEntry::new("center", "LiNiMnCoO", -2.0)
  let center_dup = @thermo.PhaseEntry::new("center_dup", "LiNiMnCoO", -1.75)
  // Midpoint between Li (x=[1,0,0,0,0], dHf=0) and center (x=[0.2,0.2,0.2,0.2,0.2], dHf=-2.0):
  // Composition: 0.5*Li + 0.5*LiNiMnCoO = Li6NiMnCoO (10 atoms: 6 Li, 1 Ni, 1 Mn, 1 Co, 1 O)
  // Exact hull dHf = 0.5*0 + 0.5*(-2.0) = -1.0 eV/atom. Give dHf = -0.65 -> E_above_hull = 0.35!
  let mid = @thermo.PhaseEntry::new("mid_li", "Li6NiMnCoO", -0.65)
  let pd_exact = @thermo.PhaseDiagram::build([
    a, b, c, d, e, center, center_dup, mid,
  ])
  assert_eq(pd_exact.simplices.length(), 5)
  assert_eq(pd_exact.stable_indices.length(), 6)
  let st_exact = pd_exact.all_stabilities()
  assert_true(approx(st_exact[6].e_above_hull_ev_atom, 0.25, 1.0e-12))
  assert_true(approx(st_exact[7].e_above_hull_ev_atom, 0.35, 1.0e-12))
  assert_true(
    approx(
      find_decomp(st_exact[7].decomposition, "center").unwrap(),
      0.5,
      1.0e-10,
    ),
  )
  assert_true(
    approx(find_decomp(st_exact[7].decomposition, "Li").unwrap(), 0.5, 1.0e-10),
  )

  // 4. Pourbaix 12-species 50x50 grid matches cell-by-cell dominant_pourbaix_species
  let species = bench_pourbaix_12_species()
  let grid = @thermo.compute_pourbaix_diagram(
    species,
    ph_min=0.0,
    ph_max=14.0,
    n_ph=50,
    e_min_v=-2.0,
    e_max_v=2.0,
    n_e=50,
    temp_k=323.15,
  )
  for iy = 0; iy < grid.ny_e; iy = iy + 1 {
    for ix = 0; ix < grid.nx_ph; ix = ix + 1 {
      let got = grid.dominant_index[iy * grid.nx_ph + ix]
      let (expected, best_g) = @thermo.dominant_pourbaix_species(
        species,
        grid.ph_values[ix],
        grid.e_values[iy],
        temp_k=323.15,
      )
      if got != expected {
        // Only possible at an exact floating-point tie (< 1e-13 eV)
        let got_g = species[got].grand_potential_ev(
          grid.ph_values[ix],
          grid.e_values[iy],
          temp_k=323.15,
        )
        assert_true((got_g - best_g).abs() <= 1.0e-12)
      }
    }
  }
}

///|
test "P2-1: 5D dilute-doped (200 ppm) phase diagram preserves all corner facets without SolverFailed" {
  // 5-element system A-B-C-D-E where 4 dilute phases A_{1-eps} X_eps (eps = 2e-4)
  // form a corner simplex with det ~ eps^4 = 1.6e-15 (previously dropped by det <= 1e-12).
  let entries : Array[@thermo.PhaseEntry] = [
    @thermo.PhaseEntry::new("Fe", "Fe", 0.0),
    @thermo.PhaseEntry::new("Co", "Co", 0.0),
    @thermo.PhaseEntry::new("Ni", "Ni", 0.0),
    @thermo.PhaseEntry::new("Cr", "Cr", 0.0),
    @thermo.PhaseEntry::new("Mn", "Mn", 0.0),
    @thermo.PhaseEntry::new("Fe_Co_dil", "Fe0.9998Co0.0002", -0.01),
    @thermo.PhaseEntry::new("Fe_Ni_dil", "Fe0.9998Ni0.0002", -0.01),
    @thermo.PhaseEntry::new("Fe_Cr_dil", "Fe0.9998Cr0.0002", -0.01),
    @thermo.PhaseEntry::new("Fe_Mn_dil", "Fe0.9998Mn0.0002", -0.01),
  ]
  let pd = @thermo.PhaseDiagram::build(entries)
  // Query inside the dilute 5-simplex: 0.5*Fe + 0.125*each dilute phase ->
  // composition = Fe_{1 - 0.5*eps} Co_{0.125*eps} Ni_{0.125*eps} Cr_{0.125*eps} Mn_{0.125*eps}
  // Exact hull energy = 0.5 * 0.0 + 4 * 0.125 * (-0.01) = -0.005 eV/atom.
  let query_entry = @thermo.PhaseEntry::new(
    "query_dilute", "Fe0.9999Co0.000025Ni0.000025Cr0.000025Mn0.000025", 0.0,
  )
  let st = pd.evaluate(query_entry)
  assert_true(
    (st.formation_energy_ev_atom - st.distance_to_hull_ev_atom - -0.005).abs() <
    1.0e-9,
  )
  assert_true((st.e_above_hull_ev_atom - 0.005).abs() < 1.0e-9)
}
