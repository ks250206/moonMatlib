///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
fn find_state(states : Array[(String, Double)], sym : String) -> Double? {
  for pair in states {
    if pair.0 == sym {
      return Some(pair.1)
    }
  }
  None
}

///|
fn find_magpie(f : @composition.MagpieFeatures, name : String) -> Double? {
  for i = 0; i < f.names.length(); i = i + 1 {
    if f.names[i] == name {
      return Some(f.values[i])
    }
  }
  None
}

///|
fn find_named_value(pairs : Array[(String, Double)], name : String) -> Double? {
  for pair in pairs {
    if pair.0 == name {
      return Some(pair.1)
    }
  }
  None
}

///|
test "elemental property table covers Z=1..103 with unique Mendeleev bijection and Shannon radii" {
  let seen_mendeleev : Map[Int32, Bool] = Map([])
  for z = 1; z <= 103; z = z + 1 {
    let p = @composition.lookup_element_property_by_z(z)
    assert_eq(p.z, z)
    assert_true(p.atomic_weight > 0.0)
    assert_true(p.covalent_radius_angstrom > 0.0)
    assert_true(p.group >= 1 && p.group <= 18)
    assert_true(p.period >= 1 && p.period <= 7)
    assert_true(p.mendeleev_number >= 1 && p.mendeleev_number <= 103)
    assert_true(!seen_mendeleev.contains(p.mendeleev_number))
    seen_mendeleev.set(p.mendeleev_number, true)
    let p2 = @composition.lookup_element_property(p.symbol)
    assert_eq(p2, p)
  }
  assert_eq(seen_mendeleev.length(), 103)

  // Case-insensitive lookup
  let fe = @composition.lookup_element_property("fe")
  assert_eq(fe.symbol, "Fe")
  assert_eq(fe.z, 26)
  assert_true(approx(fe.atomic_weight, 55.845, 1.0e-9))

  // Error handling for out-of-range Z and unknown symbols
  assert_true(
    (Ok(@composition.lookup_element_property_by_z(0)) catch { e => Err(e) })
    is Err(@composition.UnknownElement(_)),
  )
  assert_true(
    (Ok(@composition.lookup_element_property_by_z(104)) catch { e => Err(e) })
    is Err(@composition.UnknownElement(_)),
  )
  assert_true(
    (Ok(@composition.lookup_element_property("Xx")) catch { e => Err(e) })
    is Err(@composition.UnknownElement(_)),
  )

  // Shannon (1976) ionic radii key benchmarks
  assert_eq(
    @composition.shannon_ionic_radius("Ba", 2, coordination=12),
    Some(1.61),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Ti", 4, coordination=6),
    Some(0.605),
  )
  assert_eq(
    @composition.shannon_ionic_radius("O", -2, coordination=6),
    Some(1.40),
  )
  assert_eq(@composition.shannon_ionic_radius("Li", 1), Some(0.76))
  assert_eq(
    @composition.shannon_ionic_radius("La", 3, coordination=12),
    Some(1.36),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Pb", 2, coordination=6),
    Some(1.19),
  )
  assert_eq(
    @composition.shannon_ionic_radius("I", -1, coordination=6),
    Some(2.20),
  )
  assert_eq(
    @composition.shannon_ionic_radius("N", -3, coordination=4),
    Some(1.46),
  )
  assert_eq(@composition.shannon_ionic_radius("He", 0, coordination=6), None)
}

///|
test "formula parser handles nested groups, hydrates, dot/asterisk adducts, decimals, and rejects invalid syntax" {
  // Nested parentheses & brackets
  let nmc = @composition.Composition::parse("Li(Ni0.8Mn0.1Co0.1)O2")
  assert_true(approx(nmc.amount("Li"), 1.0, 1.0e-12))
  assert_true(approx(nmc.amount("Ni"), 0.8, 1.0e-12))
  assert_true(approx(nmc.amount("Mn"), 0.1, 1.0e-12))
  assert_true(approx(nmc.amount("Co"), 0.1, 1.0e-12))
  assert_true(approx(nmc.amount("O"), 2.0, 1.0e-12))

  let cap = @composition.Composition::parse("Ca3(PO4)2")
  assert_true(approx(cap.amount("Ca"), 3.0, 1.0e-12))
  assert_true(approx(cap.amount("P"), 2.0, 1.0e-12))
  assert_true(approx(cap.amount("O"), 8.0, 1.0e-12))

  let hexacyano = @composition.Composition::parse("[Fe(CN)6]")
  assert_true(approx(hexacyano.amount("Fe"), 1.0, 1.0e-12))
  assert_true(approx(hexacyano.amount("C"), 6.0, 1.0e-12))
  assert_true(approx(hexacyano.amount("N"), 6.0, 1.0e-12))

  let glass = @composition.Composition::parse("((TiO2)0.8(SiO2)0.2)")
  assert_true(approx(glass.amount("Ti"), 0.8, 1.0e-12))
  assert_true(approx(glass.amount("Si"), 0.2, 1.0e-12))
  assert_true(approx(glass.amount("O"), 2.0, 1.0e-12))

  // Hydrates & adducts: middle dot, asterisk, ASCII period + decimal coefficient
  let gypsum = @composition.Composition::parse("CaSO4·2H2O")
  assert_true(approx(gypsum.amount("Ca"), 1.0, 1.0e-12))
  assert_true(approx(gypsum.amount("S"), 1.0, 1.0e-12))
  assert_true(approx(gypsum.amount("O"), 6.0, 1.0e-12))
  assert_true(approx(gypsum.amount("H"), 4.0, 1.0e-12))

  let blue_vitriol = @composition.Composition::parse("CuSO4*5H2O")
  assert_true(approx(blue_vitriol.amount("Cu"), 1.0, 1.0e-12))
  assert_true(approx(blue_vitriol.amount("S"), 1.0, 1.0e-12))
  assert_true(approx(blue_vitriol.amount("O"), 9.0, 1.0e-12))
  assert_true(approx(blue_vitriol.amount("H"), 10.0, 1.0e-12))

  let bst = @composition.Composition::parse("BaTiO3.0.5SrTiO3")
  assert_true(approx(bst.amount("Ba"), 1.0, 1.0e-12))
  assert_true(approx(bst.amount("Sr"), 0.5, 1.0e-12))
  assert_true(approx(bst.amount("Ti"), 1.5, 1.0e-12))
  assert_true(approx(bst.amount("O"), 4.5, 1.0e-12))

  let bst_def = @composition.Composition::parse("BaTiO2.95.0.5SrTiO3")
  assert_true(approx(bst_def.amount("O"), 4.45, 1.0e-12))

  let spaced_hydrate = @composition.Composition::parse(" CaSO4 . 2 H2O ")
  assert_true(spaced_hydrate.almost_equals(gypsum))

  // Decimal stoichiometries & case disambiguation (CO vs Co)
  let lsmo = @composition.Composition::parse("La0.7Sr0.3MnO3")
  assert_true(approx(lsmo.amount("La"), 0.7, 1.0e-12))
  assert_true(approx(lsmo.amount("Sr"), 0.3, 1.0e-12))
  assert_true(approx(lsmo.amount("Mn"), 1.0, 1.0e-12))
  assert_true(approx(lsmo.amount("O"), 3.0, 1.0e-12))

  let ybco = @composition.Composition::parse("YBa2Cu3O6.95")
  assert_true(approx(ybco.amount("O"), 6.95, 1.0e-12))
  assert_true(approx(ybco.total_atoms(), 12.95, 1.0e-12))

  let co_gas = @composition.Composition::parse("CO")
  assert_eq(co_gas.num_elements(), 2)
  assert_true(co_gas.contains("C") && co_gas.contains("O"))
  let cobalt = @composition.Composition::parse("Co")
  assert_eq(cobalt.num_elements(), 1)
  assert_true(cobalt.contains("Co"))

  // Invalid formulas must error
  let invalid_cases = [
    "", "   ", "()", "Fe()O", "(Fe2O3", "Fe2O3)", "[Fe2O3)", "Xx2O3", "Fe0O3", "Fe-2O3",
    "Fe2O3·", "·H2O", "Fe2..3O3", "123", "h2o",
  ]
  for bad in invalid_cases {
    assert_true(
      (Some(@composition.Composition::parse(bad)) catch { _ => None }) is None,
    )
  }
}

///|
test "molar mass, exact at.% <-> wt.% round-trip, reduction, formatters, and arithmetic" {
  // Hand-calculated IUPAC molar masses:
  // BaTiO3 = 137.327 + 47.867 + 3 * 15.999 = 233.191 g/mol
  let bto = @composition.Composition::parse("BaTiO3")
  assert_true(approx(bto.molar_mass(), 233.191, 1.0e-9))
  assert_true(approx(bto.mean_atomic_weight(), 233.191 / 5.0, 1.0e-9))

  // NMC811 = 6.94 + 0.8*58.6934 + 0.1*54.938044 + 0.1*58.933194 + 2*15.999 = 97.2798438 g/mol
  let nmc811 = @composition.Composition::parse("LiNi0.8Mn0.1Co0.1O2")
  assert_true(approx(nmc811.molar_mass(), 97.2798438, 1.0e-9))

  // Exact wt.% <-> at.% round-trip
  let wts = nmc811.weight_fractions()
  let mut wt_sum = 0.0
  for pair in wts {
    wt_sum = wt_sum + pair.1
  }
  assert_true(approx(wt_sum, 1.0, 1.0e-12))
  let from_wt = @composition.Composition::from_weight_fractions(wts)
  assert_true(from_wt.almost_equals(nmc811, tol=1.0e-12))
  assert_true(approx(from_wt.total_atoms(), 1.0, 1.0e-12))
  for pair in wts {
    assert_true(approx(from_wt.weight_fraction(pair.0), pair.1, 1.0e-12))
  }

  let ats = nmc811.atomic_fractions()
  let from_at = @composition.Composition::from_atomic_fractions(ats)
  assert_true(from_at.almost_equals(nmc811, tol=1.0e-12))

  // Reduced composition & factor
  let fe4o6 = @composition.Composition::parse("Fe4O6")
  let (fe2o3, factor) = fe4o6.reduced_composition()
  assert_true(approx(factor, 2.0, 1.0e-12))
  assert_true(approx(fe2o3.amount("Fe"), 2.0, 1.0e-12))
  assert_true(approx(fe2o3.amount("O"), 3.0, 1.0e-12))
  assert_eq(fe4o6.reduced_formula(), "Fe2O3")

  let (from_frac_red, frac_factor) = fe2o3
    .fractional_composition()
    .reduced_composition()
  assert_true(approx(frac_factor, 0.2, 1.0e-12))
  assert_eq(from_frac_red.reduced_formula(), "Fe2O3")

  // Formatters: Hill, reduced, anonymous, markup
  let acetic = @composition.Composition::parse("CH3COOH")
  assert_eq(acetic.hill_formula(), "C2H4O2")
  assert_eq(bto.hill_formula(), "BaO3Ti")
  assert_eq(bto.reduced_formula(), "BaTiO3")
  assert_eq(bto.anonymous_formula(), "ABC3")

  let spinel = @composition.Composition::parse("MgAl2O4")
  assert_eq(spinel.reduced_formula(), "MgAl2O4")
  assert_eq(spinel.anonymous_formula(), "AB2C4")

  let lfp = @composition.Composition::parse("LiFePO4")
  assert_eq(lfp.reduced_formula(), "LiFePO4")
  assert_eq(lfp.anonymous_formula(), "ABCD4")

  let tio2 = @composition.Composition::parse("TiO2")
  assert_eq(tio2.markup_formula(), "TiO_{2}")
  let sto = @composition.Composition::parse("SrTiO3")
  assert_eq(sto.markup_formula(), "SrTiO_{3}")

  // Arithmetic: add, scale, blend, substitute
  let bsto_blend = bto.blend(sto, 0.5)
  let bsto_expected = @composition.Composition::parse("Ba0.5Sr0.5TiO3")
  assert_true(bsto_blend.almost_equals(bsto_expected, tol=1.0e-12))

  let lmo = @composition.Composition::parse("LaMnO3")
  let lsmo = lmo.substitute("La", "Sr", 0.3)
  assert_true(
    lsmo.almost_equals(
      @composition.Composition::parse("La0.7Sr0.3MnO3"),
      tol=1.0e-12,
    ),
  )
  let full_sub = lmo.substitute("La", "Sr", 1.0)
  assert_true(!full_sub.contains("La"))
  assert_true(approx(full_sub.amount("Sr"), 1.0, 1.0e-12))

  let doubled = fe2o3.scale(2.0)
  assert_eq(doubled, fe4o6)
  let summed = fe2o3.add(fe2o3)
  assert_eq(summed, fe4o6)
}

///|
test "precursor stoichiometric batching matches exact hand calculations for BaTiO3 and NMC811" {
  // 1) BaTiO3 (10.0 g) from BaCO3 + TiO2 (100% purity, 0% excess)
  let bto = @composition.Composition::parse("BaTiO3")
  let bto_precursors = [
    @composition.PrecursorSpec::new("BaCO3", "BaCO3"),
    @composition.PrecursorSpec::new("TiO2", "TiO2"),
  ]
  let bto_batch = @composition.balance_precursors(bto, bto_precursors, 10.0)
  // Hand calculation:
  // M(BaTiO3) = 233.191, M(BaCO3) = 197.335, M(TiO2) = 79.865
  // target_moles = 10.0 / 233.191 = 0.04288330167116227
  // m(BaCO3) = target_moles * 197.335 = 8.462376335278807 g
  // m(TiO2)  = target_moles * 79.865  = 3.4248748879673745 g
  // volatile_loss = CO2 = 44.009 / (197.335 + 79.865) * 100 = 15.876262626262626 %
  let expected_bto_moles = 10.0 / 233.191
  let expected_m_baco3 = expected_bto_moles * 197.335
  let expected_m_tio2 = expected_bto_moles * 79.865
  let expected_bto_loss = 100.0 * 44.009 / (197.335 + 79.865)
  assert_true(approx(bto_batch.target_moles, expected_bto_moles, 1.0e-12))
  assert_true(
    approx(
      find_named_value(bto_batch.precursor_masses_g, "BaCO3").unwrap(),
      expected_m_baco3,
      1.0e-6,
    ),
  )
  assert_true(
    approx(
      find_named_value(bto_batch.precursor_masses_g, "TiO2").unwrap(),
      expected_m_tio2,
      1.0e-6,
    ),
  )
  assert_true(approx(bto_batch.volatile_loss_pct, expected_bto_loss, 1.0e-6))
  assert_true(bto_batch.residual_norm < 1.0e-12)

  // 2) NMC811 (100.0 g) from Li2CO3 (5% Li excess, 99.5% purity) + NiO (99%) + MnO2 (99.9%) + Co3O4 (99.5%)
  let nmc = @composition.Composition::parse("LiNi0.8Mn0.1Co0.1O2")
  let nmc_precursors = [
    @composition.PrecursorSpec::new(
      "Li2CO3",
      "Li2CO3",
      purity=0.995,
      excess_fraction=0.05,
    ),
    @composition.PrecursorSpec::new("NiO", "NiO", purity=0.99),
    @composition.PrecursorSpec::new("MnO2", "MnO2", purity=0.999),
    @composition.PrecursorSpec::new("Co3O4", "Co3O4", purity=0.995),
  ]
  let nmc_batch = @composition.balance_precursors(nmc, nmc_precursors, 100.0)
  // Exact hand calculations using IUPAC atomic weights:
  // M(NMC811) = 97.2798438
  // M(Li2CO3) = 2*6.94 + 12.011 + 3*15.999 = 73.888
  // M(NiO)    = 58.6934 + 15.999 = 74.6924
  // M(MnO2)   = 54.938044 + 2*15.999 = 86.936044
  // M(Co3O4)  = 3*58.933194 + 4*15.999 = 240.795582
  let n_nmc = 100.0 / 97.2798438
  let m_li2co3 = n_nmc * 0.5 * 1.05 * 73.888 / 0.995
  let m_nio = n_nmc * 0.8 * 74.6924 / 0.99
  let m_mno2 = n_nmc * 0.1 * 86.936044 / 0.999
  let m_co3o4 = n_nmc * (0.1 / 3.0) * 240.795582 / 0.995
  assert_true(
    approx(
      find_named_value(nmc_batch.precursor_masses_g, "Li2CO3").unwrap(),
      m_li2co3,
      1.0e-6,
    ),
  )
  assert_true(
    approx(
      find_named_value(nmc_batch.precursor_masses_g, "NiO").unwrap(),
      m_nio,
      1.0e-6,
    ),
  )
  assert_true(
    approx(
      find_named_value(nmc_batch.precursor_masses_g, "MnO2").unwrap(),
      m_mno2,
      1.0e-6,
    ),
  )
  assert_true(
    approx(
      find_named_value(nmc_batch.precursor_masses_g, "Co3O4").unwrap(),
      m_co3o4,
      1.0e-6,
    ),
  )
  assert_true(
    approx(
      nmc_batch.total_batch_mass_g,
      m_li2co3 + m_nio + m_mno2 + m_co3o4,
      1.0e-6,
    ),
  )
  assert_true(nmc_batch.residual_norm < 1.0e-12)

  // 3) Unbalanced batch (missing Ti source) must raise UnbalancedBatch
  let missing_ti = [@composition.PrecursorSpec::new("BaCO3", "BaCO3")]
  assert_true(
    (Ok(@composition.balance_precursors(bto, missing_ti, 10.0)) catch {
      e => Err(e)
    })
    is Err(@composition.UnbalancedBatch(_)),
  )
}

///|
test "oxidation state guessing and charge neutrality checks" {
  // Fe2O3 -> Fe(+3), O(-2)
  let fe2o3 = @composition.Composition::parse("Fe2O3")
  let fe_guesses = @composition.guess_oxidation_states(fe2o3)
  assert_true(fe_guesses.length() >= 1)
  assert_true(!fe_guesses[0].is_mixed_valence)
  assert_eq(find_state(fe_guesses[0].states, "Fe"), Some(3.0))
  assert_eq(find_state(fe_guesses[0].states, "O"), Some(-2.0))
  assert_true(
    @composition.is_charge_balanced(fe2o3, [("Fe", 3.0), ("O", -2.0)]),
  )
  assert_true(
    !@composition.is_charge_balanced(fe2o3, [("Fe", 2.0), ("O", -2.0)]),
  )
  assert_true(!@composition.is_charge_balanced(fe2o3, [("Fe", 3.0)]))

  // LiFePO4 -> Li(+1), Fe(+2), P(+5), O(-2)
  let lfp = @composition.Composition::parse("LiFePO4")
  let lfp_guesses = @composition.guess_oxidation_states(lfp)
  assert_true(lfp_guesses.length() >= 1)
  assert_true(!lfp_guesses[0].is_mixed_valence)
  assert_eq(find_state(lfp_guesses[0].states, "Li"), Some(1.0))
  assert_eq(find_state(lfp_guesses[0].states, "Fe"), Some(2.0))
  assert_eq(find_state(lfp_guesses[0].states, "P"), Some(5.0))
  assert_eq(find_state(lfp_guesses[0].states, "O"), Some(-2.0))

  // NH3 -> N(-3), H(+1) must outrank inverted N(+3), H(-1)
  let nh3 = @composition.Composition::parse("NH3")
  let nh3_guesses = @composition.guess_oxidation_states(nh3)
  assert_true(nh3_guesses.length() >= 1)
  assert_eq(find_state(nh3_guesses[0].states, "N"), Some(-3.0))
  assert_eq(find_state(nh3_guesses[0].states, "H"), Some(1.0))

  // NaH -> Na(+1), H(-1)
  let nah = @composition.Composition::parse("NaH")
  let nah_guesses = @composition.guess_oxidation_states(nah)
  assert_true(nah_guesses.length() >= 1)
  assert_eq(find_state(nah_guesses[0].states, "Na"), Some(1.0))
  assert_eq(find_state(nah_guesses[0].states, "H"), Some(-1.0))
}

///|
test "perovskite Goldschmidt t, octahedral mu, and Bartel tau tolerance factors" {
  // BaTiO3: Ba2+(XII)=1.61, Ti4+(VI)=0.605, O2-(VI)=1.40, n_A=2
  let r_ba = @composition.shannon_ionic_radius("Ba", 2, coordination=12).unwrap()
  let r_ti = @composition.shannon_ionic_radius("Ti", 4, coordination=6).unwrap()
  let r_o = @composition.shannon_ionic_radius("O", -2, coordination=6).unwrap()
  let bto_pf = @composition.perovskite_tolerance_factors(
    r_ba,
    r_ti,
    r_o,
    n_a=2.0,
  )
  // t = (1.61 + 1.40) / (sqrt(2) * (0.605 + 1.40)) = 1.0615418...
  // mu = 0.605 / 1.40 = 0.4321428...
  // tau = 3.75186... < 4.18
  assert_true(approx(bto_pf.goldschmidt_t, 1.0615418, 1.0e-5))
  assert_true(approx(bto_pf.octahedral_mu, 0.605 / 1.40, 1.0e-12))
  assert_true(approx(bto_pf.bartel_tau, 3.75186, 1.0e-4))
  assert_true(bto_pf.bartel_tau < 4.18)
  assert_true(bto_pf.is_stable_perovskite)

  // SrTiO3: ideal cubic perovskite (t ~ 1.002, tau < 4.18)
  let r_sr = @composition.shannon_ionic_radius("Sr", 2, coordination=12).unwrap()
  let sto_pf = @composition.perovskite_tolerance_factors(
    r_sr,
    r_ti,
    r_o,
    n_a=2.0,
  )
  assert_true(approx(sto_pf.goldschmidt_t, 1.0015877, 1.0e-5))
  assert_true(sto_pf.bartel_tau < 4.18)
  assert_true(sto_pf.is_stable_perovskite)

  // MgTiO3 (ilmenite, non-perovskite): r_Mg(VIII)=0.89 -> tau > 4.18
  let r_mg = @composition.shannon_ionic_radius("Mg", 2, coordination=8).unwrap()
  let mto_pf = @composition.perovskite_tolerance_factors(
    r_mg,
    r_ti,
    r_o,
    n_a=2.0,
  )
  assert_true(mto_pf.bartel_tau > 4.18)
  assert_true(!mto_pf.is_stable_perovskite)

  // Halide perovskite CsPbBr3 (n_A = 1.0)
  let r_cs = @composition.shannon_ionic_radius("Cs", 1, coordination=12).unwrap()
  let r_pb = @composition.shannon_ionic_radius("Pb", 2, coordination=6).unwrap()
  let r_br = @composition.shannon_ionic_radius("Br", -1, coordination=6).unwrap()
  let cspbbr3 = @composition.perovskite_tolerance_factors(
    r_cs,
    r_pb,
    r_br,
    n_a=1.0,
  )
  assert_true(cspbbr3.bartel_tau < 4.18)
  assert_true(cspbbr3.is_stable_perovskite)

  // Singular r_a == r_b raises InvalidParameter
  assert_true(
    (Ok(@composition.perovskite_tolerance_factors(1.0, 1.0, 1.4)) catch {
      e => Err(e)
    })
    is Err(@composition.InvalidParameter(_)),
  )
}

///|
test "HEA descriptors for Cantor alloy CoCrFeMnNi and refractory TiZrNbHfTa" {
  let cantor = @composition.Composition::parse("CoCrFeMnNi")
  let d = @composition.hea_descriptors(cantor)
  // Exact ln(5) = 1.6094379124341003
  assert_true(approx(d.delta_s_mix_over_r, 1.6094379124341003, 1.0e-12))
  assert_true(
    approx(
      d.delta_s_mix_j_mol_k,
      8.31446261815324 * 1.6094379124341003,
      1.0e-10,
    ),
  )
  // VEC = (6 + 7 + 8 + 9 + 10) / 5 = 8.0
  assert_true(approx(d.vec, 8.0, 1.0e-12))
  // Mean Goldschmidt CN12 metallic radius = (1.251 + 1.249 + 1.241 + 1.350 + 1.246) / 5 = 1.2674 A
  assert_true(approx(d.mean_radius_angstrom, 1.2674, 1.0e-12))
  // Cantor alloy CoCrFeMnNi: delta ~ 3.27% (within [3.0, 3.5]%)
  assert_true(
    d.atomic_size_mismatch_pct >= 3.0 && d.atomic_size_mismatch_pct <= 3.5,
  )
  assert_true(approx(d.atomic_size_mismatch_pct, 3.2695, 1.0e-2))
  assert_true(d.electronegativity_mismatch > 0.0)
  // Mean Tm = (2180 + 1519 + 1811 + 1768 + 1728) / 5 = 1801.2 K
  assert_true(approx(d.mean_melting_point_k, 1801.2, 1.0e-9))

  // AlCoCrFeNi: delta ~ 5.78% (within [5.5, 6.1]%, strictly > CoCrFeMnNi)
  let al_hea = @composition.Composition::parse("AlCoCrFeNi")
  let d_al = @composition.hea_descriptors(al_hea)
  assert_true(
    d_al.atomic_size_mismatch_pct >= 5.5 && d_al.atomic_size_mismatch_pct <= 6.1,
  )
  assert_true(approx(d_al.atomic_size_mismatch_pct, 5.7779, 1.0e-2))
  assert_true(d_al.atomic_size_mismatch_pct > d.atomic_size_mismatch_pct)

  // Refractory BCC HEA TiZrNbHfTa: VEC = (4 + 4 + 5 + 4 + 5) / 5 = 4.4
  let refractory = @composition.Composition::parse("TiZrNbHfTa")
  let dr = @composition.hea_descriptors(refractory)
  assert_true(approx(dr.delta_s_mix_over_r, 1.6094379124341003, 1.0e-12))
  assert_true(approx(dr.vec, 4.4, 1.0e-12))
}

///|
test "Magpie composition features are finite, accurate, and strictly invariant under formula scaling" {
  let fe2o3 = @composition.Composition::parse("Fe2O3")
  let fe4o6 = @composition.Composition::parse("Fe4O6")
  let fe_frac = fe2o3.fractional_composition()

  let f1 = @composition.magpie_features(fe2o3)
  let f2 = @composition.magpie_features(fe4o6)
  let f3 = @composition.magpie_features(fe_frac)

  assert_eq(f1.names.length(), 63)
  assert_eq(f1.values.length(), 63)
  assert_true(f1.missing_properties.is_empty())
  assert_eq(f1.names, f2.names)
  assert_eq(f1.names, f3.names)

  for i = 0; i < f1.values.length(); i = i + 1 {
    let v1 = f1.values[i]
    assert_true(!v1.is_nan() && !v1.is_inf())
    assert_true(approx(v1, f2.values[i], 1.0e-12))
    assert_true(approx(v1, f3.values[i], 1.0e-12))
  }

  // Verify exact weighted Z statistics for Fe2O3 (f_Fe = 0.4, Z=26; f_O = 0.6, Z=8):
  // z_mean = 0.4 * 26 + 0.6 * 8 = 15.2
  // z_avg_dev = 0.4 * |26 - 15.2| + 0.6 * |8 - 15.2| = 8.64
  // z_std = sqrt(0.4 * 10.8^2 + 0.6 * 7.2^2) = sqrt(77.76)
  // z_min = 8, z_max = 26, z_range = 18
  // stoich_l2_norm = sqrt(0.4^2 + 0.6^2) = sqrt(0.52) = 0.7211102550927979
  assert_eq(f1.names[0], "z_mean")
  assert_true(approx(f1.values[0], 15.2, 1.0e-12))
  assert_eq(f1.names[1], "z_avg_dev")
  assert_true(approx(f1.values[1], 8.64, 1.0e-12))
  assert_eq(f1.names[2], "z_std")
  assert_true(approx(f1.values[2], 77.76.sqrt(), 1.0e-12))
  assert_eq(f1.names[3], "z_min")
  assert_true(approx(f1.values[3], 8.0, 1.0e-12))
  assert_eq(f1.names[4], "z_max")
  assert_true(approx(f1.values[4], 26.0, 1.0e-12))
  assert_eq(f1.names[5], "z_range")
  assert_true(approx(f1.values[5], 18.0, 1.0e-12))
  assert_eq(f1.names[60], "num_elements")
  assert_true(approx(f1.values[60], 2.0, 1.0e-12))
  assert_eq(f1.names[61], "stoich_l2_norm")
  assert_true(approx(f1.values[61], 0.52.sqrt(), 1.0e-12))

  // Noble gas (missing EN & Tm for He) records missing_properties and outputs NaN
  // instead of silently zeroing or renormalizing weights.
  let he = @composition.Composition::parse("He")
  let f_he = @composition.magpie_features(he)
  assert_eq(f_he.values.length(), 63)
  assert_eq(f_he.missing_properties, ["electronegativity", "melting_point_k"])
  assert_true(find_magpie(f_he, "electronegativity_mean").unwrap().is_nan())
  assert_true(find_magpie(f_he, "melting_point_k_mean").unwrap().is_nan())
  assert_true(approx(find_magpie(f_he, "z_mean").unwrap(), 2.0, 1.0e-12))

  // Mixed composition FeHe must NOT silently renormalize Fe's EN/Tm to weight 1.0.
  let fe_he = @composition.Composition::parse("FeHe")
  let f_fe_he = @composition.magpie_features(fe_he)
  assert_eq(f_fe_he.missing_properties, ["electronegativity", "melting_point_k"])
  assert_true(find_magpie(f_fe_he, "electronegativity_mean").unwrap().is_nan())
  assert_true(find_magpie(f_fe_he, "melting_point_k_avg_dev").unwrap().is_nan())
  assert_true(approx(find_magpie(f_fe_he, "z_mean").unwrap(), 14.0, 1.0e-12))
}

///|
test "additional edge cases: LSMO batching, NMC oxidation states, Hill hydrate, pure HEA, and error guards" {
  // Hill formula for hydrate CaSO4·2H2O -> CaH4O6S
  let gypsum = @composition.Composition::parse("CaSO4·2H2O")
  assert_eq(gypsum.hill_formula(), "CaH4O6S")

  // Multi-cation carbonate/oxide batching: La0.7Sr0.3MnO3 (50 g) from La2O3 + SrCO3 + MnCO3
  let lsmo = @composition.Composition::parse("La0.7Sr0.3MnO3")
  let lsmo_precursors = [
    @composition.PrecursorSpec::new("La2O3", "La2O3"),
    @composition.PrecursorSpec::new("SrCO3", "SrCO3"),
    @composition.PrecursorSpec::new("MnCO3", "MnCO3"),
  ]
  let lsmo_batch = @composition.balance_precursors(lsmo, lsmo_precursors, 50.0)
  let n_lsmo = 50.0 / lsmo.molar_mass()
  let m_la2o3 = n_lsmo *
    0.35 *
    @composition.Composition::parse("La2O3").molar_mass()
  let m_srco3 = n_lsmo *
    0.30 *
    @composition.Composition::parse("SrCO3").molar_mass()
  let m_mnco3 = n_lsmo *
    1.00 *
    @composition.Composition::parse("MnCO3").molar_mass()
  assert_true(
    approx(
      find_named_value(lsmo_batch.precursor_masses_g, "La2O3").unwrap(),
      m_la2o3,
      1.0e-6,
    ),
  )
  assert_true(
    approx(
      find_named_value(lsmo_batch.precursor_masses_g, "SrCO3").unwrap(),
      m_srco3,
      1.0e-6,
    ),
  )
  assert_true(
    approx(
      find_named_value(lsmo_batch.precursor_masses_g, "MnCO3").unwrap(),
      m_mnco3,
      1.0e-6,
    ),
  )
  assert_true(lsmo_batch.residual_norm < 1.0e-12)

  // NMC811 oxidation state guesses are charge balanced
  let nmc811 = @composition.Composition::parse("LiNi0.8Mn0.1Co0.1O2")
  let nmc_guesses = @composition.guess_oxidation_states(nmc811)
  assert_true(nmc_guesses.length() >= 1)
  for g in nmc_guesses {
    assert_true(@composition.is_charge_balanced(nmc811, g.states))
  }

  // Pure elemental substance -> oxidation state 0, HEA mixing entropy = 0
  let fe = @composition.Composition::parse("Fe")
  let fe_ox = @composition.guess_oxidation_states(fe)
  assert_eq(fe_ox.length(), 1)
  assert_eq(fe_ox[0].states, [("Fe", 0.0)])
  assert_true(!fe_ox[0].is_mixed_valence)
  let fe_hea = @composition.hea_descriptors(fe)
  assert_true(approx(fe_hea.delta_s_mix_over_r, 0.0, 1.0e-12))
  assert_true(approx(fe_hea.atomic_size_mismatch_pct, 0.0, 1.0e-12))
  assert_true(approx(fe_hea.electronegativity_mismatch, 0.0, 1.0e-12))

  // Noble gas fails HEA descriptors cleanly
  let he = @composition.Composition::parse("He")
  assert_true(
    (Ok(@composition.hea_descriptors(he)) catch { e => Err(e) })
    is Err(@composition.InvalidParameter(_)),
  )

  // Invalid PrecursorSpec purity / excess / scale / blend / substitute guards
  assert_true(
    (Ok(@composition.PrecursorSpec::new("Bad", "TiO2", purity=1.2)) catch {
      e => Err(e)
    })
    is Err(@composition.InvalidParameter(_)),
  )
  assert_true(
    (Ok(@composition.PrecursorSpec::new("Bad", "TiO2", excess_fraction=-0.1)) catch {
      e => Err(e)
    })
    is Err(@composition.InvalidParameter(_)),
  )
  assert_true(
    (Ok(fe.scale(0.0)) catch { e => Err(e) })
    is Err(@composition.InvalidAmount(_)),
  )
  assert_true(
    (Ok(fe.blend(he, 1.5)) catch { e => Err(e) })
    is Err(@composition.InvalidParameter(_)),
  )
  assert_true(
    (Ok(fe.substitute("Cu", "Ni", 0.5)) catch { e => Err(e) })
    is Err(@composition.InvalidParameter(_)),
  )
}

///|
test "P0-1 & P3 regression: ASCII dot hydrates, exact decimal parsing, symbol backtracking, and hydrated batching" {
  // All 5 standard ASCII dot hydrates must match middle-dot equivalents exactly
  let hydrate_pairs : Array[(String, String)] = [
    ("CuSO4.5H2O", "CuSO4·5H2O"),
    ("CaSO4.2H2O", "CaSO4·2H2O"),
    ("Na2CO3.10H2O", "Na2CO3·10H2O"),
    ("MgSO4.7H2O", "MgSO4·7H2O"),
    ("CoCl2.6H2O", "CoCl2·6H2O"),
    ("CaSO4.0.5H2O", "CaSO4·0.5H2O"),
    ("CuSO4.H2O", "CuSO4·H2O"),
    ("Ni(NO3)2.6H2O", "Ni(NO3)2·6H2O"),
    ("CoCl2.6NH3", "CoCl2·6NH3"),
    ("BaO.TiO2", "BaO·TiO2"),
    ("FeO.Fe2O3", "FeO·Fe2O3"),
  ]
  for pair in hydrate_pairs {
    let a = @composition.Composition::parse(pair.0)
    let b = @composition.Composition::parse(pair.1)
    assert_eq(a, b)
  }

  // Verify explicit stoichiometry for CuSO4.5H2O and Ni(NO3)2.6H2O
  let cuso4_5 = @composition.Composition::parse("CuSO4.5H2O")
  assert_eq(cuso4_5.amount("Cu"), 1.0)
  assert_eq(cuso4_5.amount("S"), 1.0)
  assert_eq(cuso4_5.amount("O"), 9.0)
  assert_eq(cuso4_5.amount("H"), 10.0)

  let caso4_half = @composition.Composition::parse("CaSO4.0.5H2O")
  assert_eq(caso4_half.amount("Ca"), 1.0)
  assert_eq(caso4_half.amount("S"), 1.0)
  assert_eq(caso4_half.amount("O"), 4.5)
  assert_eq(caso4_half.amount("H"), 1.0)

  // Verify balance_precursors for 10 g LiNiO2 with Ni(NO3)2.6H2O vs Ni(NO3)2·6H2O (~29.78 g)
  let lno = @composition.Composition::parse("LiNiO2")
  let batch_ascii = @composition.balance_precursors(
    lno,
    [
      @composition.PrecursorSpec::new("Li2CO3", "Li2CO3"),
      @composition.PrecursorSpec::new("Ni(NO3)2.6H2O", "Ni(NO3)2.6H2O"),
    ],
    10.0,
  )
  let batch_middot = @composition.balance_precursors(
    lno,
    [
      @composition.PrecursorSpec::new("Li2CO3", "Li2CO3"),
      @composition.PrecursorSpec::new("Ni(NO3)2·6H2O", "Ni(NO3)2·6H2O"),
    ],
    10.0,
  )
  let m_ni_ascii = find_named_value(
    batch_ascii.precursor_masses_g,
    "Ni(NO3)2.6H2O",
  ).unwrap()
  let m_ni_middot = find_named_value(
    batch_middot.precursor_masses_g,
    "Ni(NO3)2·6H2O",
  ).unwrap()
  assert_true(approx(m_ni_ascii, m_ni_middot, 1.0e-12))
  assert_true(approx(m_ni_ascii, 29.7846, 1.0e-2))

  // Decimal stoichiometry: Li1.5Al0.5Ge1.5(PO4)3 and exact IEEE-754 0.3 for La0.7Sr0.3MnO3
  let lagp = @composition.Composition::parse("Li1.5Al0.5Ge1.5(PO4)3")
  assert_eq(lagp.amount("Li"), 1.5)
  assert_eq(lagp.amount("Al"), 0.5)
  assert_eq(lagp.amount("Ge"), 1.5)
  assert_eq(lagp.amount("P"), 3.0)
  assert_eq(lagp.amount("O"), 12.0)

  let lsmo = @composition.Composition::parse("La0.7Sr0.3MnO3")
  assert_eq(lsmo.amount("La"), 0.7)
  assert_eq(lsmo.amount("Sr"), 0.3)
  assert_eq(lsmo.amount("Mn"), 1.0)
  assert_eq(lsmo.amount("O"), 3.0)

  // P3 symbol backtracking: "Cx" backtracks to valid "C" and fails on unexpected 'x' (InvalidFormula),
  // whereas "Xx" fails as UnknownElement.
  assert_true(
    (Ok(@composition.Composition::parse("Cx")) catch { e => Err(e) })
    is Err(@composition.InvalidFormula(_)),
  )
  assert_true(
    (Ok(@composition.Composition::parse("Xx")) catch { e => Err(e) })
    is Err(@composition.UnknownElement(_)),
  )
}

///|
test "P2-6 regression: mixed-valence oxidation state guessing for spinels and doped perovskites" {
  // Fe3O4 -> Fe = +8/3, O = -2
  let fe3o4 = @composition.Composition::parse("Fe3O4")
  let g_fe3o4 = @composition.guess_oxidation_states(fe3o4)
  assert_true(g_fe3o4.length() >= 1)
  assert_true(g_fe3o4[0].is_mixed_valence)
  assert_true(
    approx(find_state(g_fe3o4[0].states, "Fe").unwrap(), 8.0 / 3.0, 1.0e-9),
  )
  assert_true(approx(find_state(g_fe3o4[0].states, "O").unwrap(), -2.0, 1.0e-9))
  assert_true(@composition.is_charge_balanced(fe3o4, g_fe3o4[0].states))
  // Opting out of mixed-valence yields empty result for Fe3O4
  assert_eq(
    @composition.guess_oxidation_states(fe3o4, allow_mixed_valence=false).length(),
    0,
  )

  // Mn3O4 -> Mn = +8/3, O = -2
  let mn3o4 = @composition.Composition::parse("Mn3O4")
  let g_mn3o4 = @composition.guess_oxidation_states(mn3o4)
  assert_true(g_mn3o4.length() >= 1)
  assert_true(g_mn3o4[0].is_mixed_valence)
  assert_true(
    approx(find_state(g_mn3o4[0].states, "Mn").unwrap(), 8.0 / 3.0, 1.0e-9),
  )
  assert_true(approx(find_state(g_mn3o4[0].states, "O").unwrap(), -2.0, 1.0e-9))
  assert_true(@composition.is_charge_balanced(mn3o4, g_mn3o4[0].states))

  // LiMn2O4 -> Li = +1, Mn = +3.5, O = -2
  let lmo = @composition.Composition::parse("LiMn2O4")
  let g_lmo = @composition.guess_oxidation_states(lmo)
  assert_true(g_lmo.length() >= 1)
  assert_true(g_lmo[0].is_mixed_valence)
  assert_true(approx(find_state(g_lmo[0].states, "Li").unwrap(), 1.0, 1.0e-9))
  assert_true(approx(find_state(g_lmo[0].states, "Mn").unwrap(), 3.5, 1.0e-9))
  assert_true(approx(find_state(g_lmo[0].states, "O").unwrap(), -2.0, 1.0e-9))
  assert_true(@composition.is_charge_balanced(lmo, g_lmo[0].states))

  // La0.7Sr0.3MnO3 -> La = +3, Sr = +2, Mn = +3.3, O = -2
  let lsmo = @composition.Composition::parse("La0.7Sr0.3MnO3")
  let g_lsmo = @composition.guess_oxidation_states(lsmo)
  assert_true(g_lsmo.length() >= 1)
  assert_true(g_lsmo[0].is_mixed_valence)
  assert_true(approx(find_state(g_lsmo[0].states, "La").unwrap(), 3.0, 1.0e-9))
  assert_true(approx(find_state(g_lsmo[0].states, "Sr").unwrap(), 2.0, 1.0e-9))
  assert_true(approx(find_state(g_lsmo[0].states, "Mn").unwrap(), 3.3, 1.0e-9))
  assert_true(approx(find_state(g_lsmo[0].states, "O").unwrap(), -2.0, 1.0e-9))
  assert_true(@composition.is_charge_balanced(lsmo, g_lsmo[0].states))
}

///|
test "P2-7 regression: underdetermined NNLS precursor batching (n_precursors > n_elements)" {
  // Target LiFe5O8 (2 non-volatile elements: Li=1, Fe=5) from 3 precursors:
  // Li5FeO4 (Li=5, Fe=1), FeO (Li=0, Fe=1), LiOH (Li=1, Fe=0).
  // Unconstrained minimum-norm lstsq produces negative LiOH (~ -0.852), whereas NNLS
  // finds an exact non-negative stoichiometric solution with residual ~ 0.
  let target = @composition.Composition::parse("LiFe5O8")
  let precursors = [
    @composition.PrecursorSpec::new("Li5FeO4", "Li5FeO4"),
    @composition.PrecursorSpec::new("FeO", "FeO"),
    @composition.PrecursorSpec::new("LiOH", "LiOH"),
  ]
  let batch = @composition.balance_precursors(target, precursors, 10.0)
  assert_true(batch.residual_norm < 1.0e-10)
  let mut li_moles = 0.0
  let mut fe_moles = 0.0
  for i = 0; i < precursors.length(); i = i + 1 {
    let m_g = batch.precursor_masses_g[i].1
    let n_mol = batch.precursor_moles[i].1
    assert_true(m_g >= 0.0 && n_mol >= 0.0)
    li_moles = li_moles + n_mol * precursors[i].formula.amount("Li")
    fe_moles = fe_moles + n_mol * precursors[i].formula.amount("Fe")
  }
  assert_true(approx(li_moles, batch.target_moles * 1.0, 1.0e-9))
  assert_true(approx(fe_moles, batch.target_moles * 5.0, 1.0e-9))

  // Truly infeasible system (LiFeO2 from Li5FeO4 + Li2CO3, where Li/Fe >= 5) must still fail.
  let infeasible_target = @composition.Composition::parse("LiFeO2")
  let infeasible_precursors = [
    @composition.PrecursorSpec::new("Li5FeO4", "Li5FeO4"),
    @composition.PrecursorSpec::new("Li2CO3", "Li2CO3"),
  ]
  assert_true(
    (Ok(
      @composition.balance_precursors(
        infeasible_target, infeasible_precursors, 10.0,
      ),
    ) catch {
      e => Err(e)
    })
    is Err(@composition.UnbalancedBatch(_)),
  )
}

///|
test "P1-4 & P3 regression: metallic radii, Bartel tau near-equality threshold, and expanded Shannon radii" {
  // Metallic radii populated for metals, None for non-metals/noble gases
  assert_eq(
    @composition.lookup_element_property("Al").metallic_radius_angstrom,
    Some(1.432),
  )
  assert_eq(
    @composition.lookup_element_property("Fe").metallic_radius_angstrom,
    Some(1.241),
  )
  assert_eq(
    @composition.lookup_element_property("O").metallic_radius_angstrom,
    None,
  )
  assert_eq(
    @composition.lookup_element_property("He").metallic_radius_angstrom,
    None,
  )

  // Bartel tau rejects |r_A / r_B - 1.0| < 1e-6
  assert_true(
    (Ok(@composition.perovskite_tolerance_factors(1.0, 1.0 + 1.0e-7, 1.4)) catch {
      e => Err(e)
    })
    is Err(@composition.InvalidParameter(_)),
  )

  // Expanded Shannon ionic radii (Sn2+, Ge2+, Sc3+, Mo4+, Mo6+, W6+, Sb3+, Sb5+, lanthanides)
  assert_eq(
    @composition.shannon_ionic_radius("Sn", 2, coordination=6),
    Some(1.15),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Ge", 2, coordination=6),
    Some(0.73),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Sc", 3, coordination=6),
    Some(0.745),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Mo", 4, coordination=6),
    Some(0.65),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Mo", 6, coordination=6),
    Some(0.59),
  )
  assert_eq(
    @composition.shannon_ionic_radius("W", 6, coordination=6),
    Some(0.60),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Sb", 3, coordination=6),
    Some(0.76),
  )
  assert_eq(
    @composition.shannon_ionic_radius("Sb", 5, coordination=6),
    Some(0.60),
  )
  let lanthanide_checks : Array[(String, Int32, Int32, Double)] = [
    ("La", 3, 6, 1.032),
    ("Ce", 3, 6, 1.01),
    ("Ce", 4, 6, 0.87),
    ("Pr", 3, 6, 0.99),
    ("Nd", 3, 6, 0.983),
    ("Sm", 3, 6, 0.958),
    ("Eu", 2, 6, 1.17),
    ("Eu", 3, 6, 0.947),
    ("Gd", 3, 6, 0.938),
    ("Tb", 3, 6, 0.923),
    ("Dy", 3, 6, 0.912),
    ("Ho", 3, 6, 0.901),
    ("Er", 3, 6, 0.890),
    ("Tm", 3, 6, 0.880),
    ("Yb", 3, 6, 0.868),
    ("Lu", 3, 6, 0.861),
  ]
  for chk in lanthanide_checks {
    assert_eq(
      @composition.shannon_ionic_radius(chk.0, chk.1, coordination=chk.2),
      Some(chk.3),
    )
  }
}

///|
test "O(1) element lookup table covers all Z=1..103 case-insensitively and whitespace-trimmed" {
  let comp = @composition.Composition::parse("La0.7Sr0.3MnO3")
  assert_true(approx(comp.amount("La"), 0.7, 1.0e-15))
  assert_true(approx(comp.amount("la"), 0.7, 1.0e-15))
  assert_true(approx(comp.amount("LA"), 0.7, 1.0e-15))
  assert_true(approx(comp.amount(" La "), 0.7, 1.0e-15))
  assert_true(approx(comp.amount("o"), 3.0, 1.0e-15))
  assert_true(approx(comp.amount(" O "), 3.0, 1.0e-15))
  assert_true(approx(comp.amount("Fe"), 0.0, 1.0e-15))
  assert_true(approx(comp.amount("fe"), 0.0, 1.0e-15))
  assert_true(approx(comp.amount("Xx"), 0.0, 1.0e-15))
  assert_true(approx(comp.amount(""), 0.0, 1.0e-15))
  assert_true(approx(comp.atomic_fraction("la"), 0.7 / 5.0, 1.0e-15))
  assert_true(approx(comp.atomic_fraction("O"), 3.0 / 5.0, 1.0e-15))
  assert_true(approx(comp.atomic_fraction("Fe"), 0.0, 1.0e-15))

  for z = 1; z <= 103; z = z + 1 {
    let p = @composition.lookup_element_property_by_z(z)
    let lower = p.symbol.to_lower()
    let upper = p.symbol.to_upper()
    assert_eq(@composition.lookup_element_property(lower).z, z)
    assert_eq(@composition.lookup_element_property(upper).z, z)
    assert_eq(@composition.lookup_element_property(" \{lower}\t").z, z)
  }
}

///|
test "P2-2 & P3-1: double-dot hydrate disambiguation, Unicode middle dots, and ambiguous rejection" {
  // Decimal < 1 stoichiometry followed by ASCII dot hydrate (0.x.yH2O)
  let ldh = @composition.Composition::parse("Mg3Al(OH)8(CO3)0.5.2H2O")
  let ldh_ref = @composition.Composition::parse("Mg3Al(OH)8(CO3)0.5·2H2O")
  assert_true((ldh.molar_mass() - ldh_ref.molar_mass()).abs() < 1.0e-12)
  assert_true((ldh.amount("H") - 12.0).abs() < 1.0e-12)
  assert_true((ldh.amount("O") - 11.5).abs() < 1.0e-12)

  let fe_hyd = @composition.Composition::parse("Fe(OH)0.5.3H2O")
  let fe_hyd_ref = @composition.Composition::parse("Fe(OH)0.5·3H2O")
  assert_true((fe_hyd.molar_mass() - fe_hyd_ref.molar_mass()).abs() < 1.0e-12)

  // Integer stoichiometry followed by hemihydrate (.0.5H2O) still works
  let hemi = @composition.Composition::parse("CaSO4.0.5H2O")
  let hemi_ref = @composition.Composition::parse("CaSO4·0.5H2O")
  assert_true((hemi.molar_mass() - hemi_ref.molar_mass()).abs() < 1.0e-12)

  // Unicode bullet operator U+2219 (∙) and Japanese Katakana middle dot U+30FB (・)
  let jp = @composition.Composition::parse("CuSO4・5H2O")
  let bul = @composition.Composition::parse("CuSO4∙5H2O")
  let mid = @composition.Composition::parse("CuSO4·5H2O")
  assert_true((jp.molar_mass() - mid.molar_mass()).abs() < 1.0e-12)
  assert_true((bul.molar_mass() - mid.molar_mass()).abs() < 1.0e-12)

  // Ambiguous non-zero double-dot sequence ("TiO1.5.2H2O") must raise InvalidFormula
  let mut ambig_err = false
  try {
    let _ = @composition.Composition::parse("TiO1.5.2H2O")
  } catch {
    @composition.InvalidFormula(_) => ambig_err = true
    _ => ()
  }
  assert_true(ambig_err)
}
