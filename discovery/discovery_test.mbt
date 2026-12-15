///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
fn find_feature(fv : @discovery.FeatureVector, name : String) -> Double {
  for i = 0; i < fv.names.length(); i = i + 1 {
    if fv.names[i] == name {
      return fv.values[i]
    }
  }
  abort("feature '\{name}' not found in FeatureVector")
}

///|
fn make_silicon() -> @crystal.CrystalStructure raise @crystal.CrystalError {
  let sg = @crystal.SpaceGroup::from_hm("Fd-3m")
  let lat = @crystal.Lattice::cubic(5.43095)
  let site = @crystal.Site::single(
    "Si1",
    "Si",
    @crystal.Vec3::new(0.125, 0.125, 0.125),
  )
  @crystal.CrystalStructure::new("Silicon", lat, sg, [site])
}

///|
fn make_rutile_tio2() -> @crystal.CrystalStructure raise @crystal.CrystalError {
  let sg = @crystal.SpaceGroup::from_hm("P 4_2/m n m")
  let lat = @crystal.Lattice::tetragonal(4.5937, 2.9587)
  let ti = @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero())
  let ox = @crystal.Site::single(
    "O1",
    "O2-",
    @crystal.Vec3::new(0.3048, 0.3048, 0.0),
  )
  @crystal.CrystalStructure::new("Rutile-TiO2", lat, sg, [ti, ox])
}

///|
test "featurize_composition: Rutile TiO2 & Silicon Magpie features and scale invariance" {
  let tio2 = @composition.Composition::parse("TiO2")
  let ti2o4 = @composition.Composition::parse("Ti2O4")
  let si = @composition.Composition::parse("Si")
  let fv_tio2 = @discovery.featurize_composition(tio2)
  let fv_ti2o4 = @discovery.featurize_composition(ti2o4, label="rutile-cell")
  let fv_si = @discovery.featurize_composition(si)
  assert_eq(fv_tio2.label, "TiO2")
  assert_eq(fv_ti2o4.label, "rutile-cell")
  assert_eq(fv_si.label, "Si")
  assert_eq(fv_tio2.names.length(), fv_tio2.values.length())
  assert_eq(fv_tio2.names.length(), 63)
  assert_eq(fv_tio2.names.length(), fv_si.names.length())
  // Scale invariance: TiO2 and Ti2O4 produce identical Magpie features.
  for i = 0; i < fv_tio2.values.length(); i = i + 1 {
    let v = fv_tio2.values[i]
    assert_true(!v.is_nan() && !v.is_inf())
    assert_true(approx(v, fv_ti2o4.values[i], 1.0e-12))
  }
  assert_true(approx(find_feature(fv_tio2, "num_elements"), 2.0, 1.0e-12))
  assert_true(approx(find_feature(fv_si, "num_elements"), 1.0, 1.0e-12))
  assert_true(approx(find_feature(fv_si, "z_mean"), 14.0, 1.0e-12))
  // Ti (Z=22, 1/3) + O (Z=8, 2/3) => mean Z = 38/3
  assert_true(approx(find_feature(fv_tio2, "z_mean"), 38.0 / 3.0, 1.0e-10))
}

///|
test "featurize_structure: Rutile TiO2 and Silicon exact density, packing, CN, NN, and RDF" {
  let si = make_silicon()
  let rutile = make_rutile_tio2()
  let fv_si = @discovery.featurize_structure(
    si,
    rdf_r_max=6.0,
    rdf_n_bins=12,
    bond_cutoff=2.6,
  )
  let fv_rutile = @discovery.featurize_structure(
    rutile,
    rdf_r_max=6.0,
    rdf_n_bins=12,
    bond_cutoff=2.1,
  )
  // 63 Magpie + 7 structural + 12 RDF bins = 82 features
  assert_eq(fv_si.names.length(), 82)
  assert_eq(fv_si.values.length(), 82)
  assert_eq(fv_rutile.names.length(), 82)
  assert_eq(fv_rutile.values.length(), 82)
  assert_eq(fv_si.label, "Silicon")
  assert_eq(fv_rutile.label, "Rutile-TiO2")
  // All features must be finite
  for v in fv_si.values {
    assert_true(!v.is_nan() && !v.is_inf())
  }
  for v in fv_rutile.values {
    assert_true(!v.is_nan() && !v.is_inf())
  }

  // Silicon exact crystallographic checks:
  // density ~ 2.329 g/cm^3, V/atom = 5.43095^3 / 8 ~ 20.023 A^3, CN = 4, NN = sqrt(3)/4 * a ~ 2.3517 A
  assert_true(approx(find_feature(fv_si, "density_g_cm3"), 2.329, 5.0e-3))
  assert_true(
    approx(
      find_feature(fv_si, "volume_per_atom_a3"),
      si.lattice.volume / 8.0,
      1.0e-10,
    ),
  )
  let r_si = @composition.lookup_element_property("Si").covalent_radius_angstrom
  let expected_pf_si = 8.0 *
    (4.0 / 3.0 * @math.PI * r_si * r_si * r_si) /
    si.lattice.volume
  assert_true(
    approx(find_feature(fv_si, "packing_fraction"), expected_pf_si, 1.0e-10),
  )
  assert_true(find_feature(fv_si, "packing_fraction") > 0.2)
  assert_true(find_feature(fv_si, "packing_fraction") < 0.8)
  assert_true(
    approx(find_feature(fv_si, "mean_coordination_number"), 4.0, 1.0e-10),
  )
  assert_true(
    approx(
      find_feature(fv_si, "mean_nn_distance_a"),
      5.43095 * 3.0.sqrt() / 4.0,
      1.0e-4,
    ),
  )
  assert_true(approx(find_feature(fv_si, "space_group_number"), 227.0, 1.0e-12))
  assert_true(approx(find_feature(fv_si, "is_centrosymmetric"), 1.0, 1.0e-12))
  // Si first neighbor at 2.35 A -> bin width 0.5 A -> bins 0..3 empty, bin 4 ([2.0, 2.5)) > 0
  assert_true(approx(find_feature(fv_si, "rdf_bin_0"), 0.0, 1.0e-12))
  assert_true(approx(find_feature(fv_si, "rdf_bin_3"), 0.0, 1.0e-12))
  assert_true(find_feature(fv_si, "rdf_bin_4") > 1.0)

  // Rutile TiO2 exact crystallographic checks:
  // density ~ 4.249 g/cm^3, 6 atoms (2 Ti with CN=6, 4 O with CN=3 -> mean CN = 4.0), SG #136
  assert_true(approx(find_feature(fv_rutile, "density_g_cm3"), 4.249, 1.0e-2))
  assert_true(
    approx(
      find_feature(fv_rutile, "volume_per_atom_a3"),
      rutile.lattice.volume / 6.0,
      1.0e-10,
    ),
  )
  assert_true(find_feature(fv_rutile, "packing_fraction") > 0.4)
  assert_true(find_feature(fv_rutile, "packing_fraction") < 1.0)
  assert_true(
    approx(find_feature(fv_rutile, "mean_coordination_number"), 4.0, 1.0e-10),
  )
  assert_true(
    approx(find_feature(fv_rutile, "mean_nn_distance_a"), 1.949, 1.0e-2),
  )
  assert_true(
    approx(find_feature(fv_rutile, "space_group_number"), 136.0, 1.0e-12),
  )
  assert_true(
    approx(find_feature(fv_rutile, "is_centrosymmetric"), 1.0, 1.0e-12),
  )
  // Ti-O bond at 1.95 A falls in rdf_bin_3 ([1.5, 2.0))
  assert_true(find_feature(fv_rutile, "rdf_bin_3") > 1.0)
}

///|
test "StandardScaler and fit_pca: zero mean, unit variance, constant columns, orthogonal axes" {
  // 8 samples in 4D: col 0 & col 1 strongly correlated along (1, 1), col 2 constant, col 3 orthogonal signal
  let data : Array[Array[Double]] = [
    [1.0, 1.1, 7.5, -2.0],
    [2.0, 1.9, 7.5, 2.0],
    [3.0, 3.1, 7.5, -1.5],
    [4.0, 3.9, 7.5, 1.5],
    [5.0, 5.1, 7.5, -1.0],
    [6.0, 5.9, 7.5, 1.0],
    [7.0, 7.1, 7.5, -0.5],
    [8.0, 7.9, 7.5, 0.5],
  ]
  let scaler = @discovery.StandardScaler::fit(data)
  assert_eq(scaler.means.length(), 4)
  assert_eq(scaler.stds.length(), 4)
  // Constant column 2 gets std = 1.0 cleanly
  assert_true(approx(scaler.means[2], 7.5, 1.0e-12))
  assert_true(approx(scaler.stds[2], 1.0, 1.0e-12))
  let z = scaler.transform(data)
  // Non-constant columns have zero mean and unit variance; constant column is identically 0.0
  for j = 0; j < 4; j = j + 1 {
    let mut m = 0.0
    for i = 0; i < z.length(); i = i + 1 {
      m = m + z[i][j]
    }
    m = m / z.length().to_double()
    assert_true(approx(m, 0.0, 1.0e-12))
    let mut v = 0.0
    for i = 0; i < z.length(); i = i + 1 {
      v = v + (z[i][j] - m) * (z[i][j] - m)
    }
    v = v / z.length().to_double()
    if j == 2 {
      assert_true(approx(v, 0.0, 1.0e-12))
    } else {
      assert_true(approx(v, 1.0, 1.0e-10))
    }
  }

  // Fit 2-component PCA
  let pca = @discovery.fit_pca(data, n_components=2)
  assert_eq(pca.components.length(), 2)
  assert_eq(pca.explained_variance.length(), 2)
  assert_eq(pca.explained_variance_ratio.length(), 2)
  assert_eq(pca.transformed.length(), data.length())
  assert_eq(pca.transformed[0].length(), 2)

  // Eigenvalues sorted descending & ratios sum <= 1.0
  assert_true(pca.explained_variance[0] > pca.explained_variance[1])
  let ratio_sum = pca.explained_variance_ratio[0] +
    pca.explained_variance_ratio[1]
  assert_true(ratio_sum > 0.98)
  assert_true(ratio_sum <= 1.0 + 1.0e-12)

  // Principal axes are unit-norm and mutually orthogonal
  let c0 = pca.components[0]
  let c1 = pca.components[1]
  let mut norm0 = 0.0
  let mut norm1 = 0.0
  let mut dot01 = 0.0
  for j = 0; j < 4; j = j + 1 {
    norm0 = norm0 + c0[j] * c0[j]
    norm1 = norm1 + c1[j] * c1[j]
    dot01 = dot01 + c0[j] * c1[j]
  }
  assert_true(approx(norm0, 1.0, 1.0e-12))
  assert_true(approx(norm1, 1.0, 1.0e-12))
  assert_true(approx(dot01, 0.0, 1.0e-12))
  // Dominant axis recovers equal loading on cols 0 & 1 (~1/sqrt(2)) and 0 on constant col 2
  assert_true(approx(c0[0].abs(), 1.0 / 2.0.sqrt(), 0.05))
  assert_true(approx(c0[1].abs(), 1.0 / 2.0.sqrt(), 0.05))
  assert_true(approx(c0[2], 0.0, 1.0e-12))

  // Projecting training data reproduces `transformed` identically
  let reproj = pca.project(data)
  for i = 0; i < data.length(); i = i + 1 {
    for k = 0; k < 2; k = k + 1 {
      assert_true(approx(reproj[i][k], pca.transformed[i][k], 1.0e-12))
    }
  }
}

///|
test "suggest_next_composition: La_{1-x}Sr_xMnO3 ferromagnetic Tc peak near x=0.3" {
  // Synthetic Curie temperature curve peaking at x = 0.30 (realistic LSMO dome)
  let tc = fn(x : Double) -> Double {
    let dx = x - 0.30
    370.0 * @math.exp(-dx * dx / (2.0 * 0.16 * 0.16))
  }
  let base = @composition.Composition::parse("LaMnO3")
  let make_lsmo = fn(
    x : Double,
  ) -> @composition.Composition raise @composition.CompositionError {
    if x <= 0.0 {
      base
    } else if x >= 1.0 {
      @composition.Composition::parse("SrMnO3")
    } else {
      base.substitute("La", "Sr", x)
    }
  }
  // Sparse initial observations bracketing the peak (note x=0.30 is NOT yet observed)
  let obs_xs = [0.0, 0.10, 0.20, 0.45, 0.65, 0.85, 1.0]
  let observed : Array[(@composition.Composition, Double)] = []
  for x in obs_xs {
    observed.push((make_lsmo(x), tc(x)))
  }
  // Candidate screening pool including x = 0.30 near optimum
  let cand_xs = [0.05, 0.15, 0.25, 0.30, 0.35, 0.55, 0.75, 0.95]
  let candidates : Array[@composition.Composition] = []
  for x in cand_xs {
    candidates.push(make_lsmo(x))
  }
  let sug_ei = @discovery.suggest_next_composition(
    observed,
    candidates,
    maximize=true,
    acquisition=@discovery.ExpectedImprovement(0.01),
    noise_var=1.0e-3,
  )
  assert_eq(sug_ei.predictions.length(), candidates.length())
  assert_eq(sug_ei.best_label, sug_ei.predictions[sug_ei.best_index].label)
  // Best suggested candidate should be right around the peak x in [0.25, 0.35] (indices 2, 3, 4)
  assert_true(sug_ei.best_index >= 2 && sug_ei.best_index <= 4)
  // Predicted mean at x=0.30 (index 3) should exceed endpoints x=0.05 (idx 0) and x=0.95 (idx 7)
  assert_true(sug_ei.predictions[3].mean > sug_ei.predictions[0].mean + 100.0)
  assert_true(sug_ei.predictions[3].mean > sug_ei.predictions[7].mean + 200.0)
  assert_true(sug_ei.predictions[3].std >= 0.0)
  assert_true(sug_ei.predictions[sug_ei.best_index].acquisition_score > 0.0)

  // Also test UCB and PI acquisitions + ranked_indices helper
  let sug_ucb = @discovery.suggest_next_composition(
    observed,
    candidates,
    maximize=true,
    acquisition=@discovery.UpperConfidenceBound(1.5),
  )
  assert_true(sug_ucb.best_index >= 2 && sug_ucb.best_index <= 4)
  let sug_pi = @discovery.suggest_next_composition(
    observed,
    candidates,
    maximize=true,
    acquisition=@discovery.ProbabilityOfImprovement(0.01),
  )
  assert_true(sug_pi.best_index >= 2 && sug_pi.best_index <= 4)
  let ranked = sug_ei.ranked_indices()
  assert_eq(ranked[0], sug_ei.best_index)
  for k = 0; k + 1 < ranked.length(); k = k + 1 {
    assert_true(
      sug_ei.predictions[ranked[k]].acquisition_score >=
      sug_ei.predictions[ranked[k + 1]].acquisition_score,
    )
  }
}

///|
test "optimize_composition_simplex: 3-endmember (BaTiO3, SrTiO3, CaTiO3) solid solution" {
  let bto = @composition.Composition::parse("BaTiO3")
  let sto = @composition.Composition::parse("SrTiO3")
  let cto = @composition.Composition::parse("CaTiO3")
  let endmembers = [bto, sto, cto]
  // Known target blend: 0.50 BaTiO3 + 0.30 SrTiO3 + 0.20 CaTiO3
  let objective = fn(comp : @composition.Composition) -> Double {
    let f_ba = 5.0 * comp.atomic_fraction("Ba")
    let f_sr = 5.0 * comp.atomic_fraction("Sr")
    let f_ca = 5.0 * comp.atomic_fraction("Ca")
    let err2 = (f_ba - 0.50) * (f_ba - 0.50) +
      (f_sr - 0.30) * (f_sr - 0.30) +
      (f_ca - 0.20) * (f_ca - 0.20)
    100.0 * @math.exp(-8.0 * err2)
  }
  let (res, best_comp) = @discovery.optimize_composition_simplex(
    endmembers,
    objective,
    n_init=10,
    n_iter=24,
    maximize=true,
    seed=42UL,
  )
  assert_eq(res.best_x.length(), 3)
  assert_eq(res.history_x.length(), 34)
  assert_eq(res.history_y.length(), 34)
  // Simplex weights must be non-negative and sum to 1.0
  let w_sum = res.best_x[0] + res.best_x[1] + res.best_x[2]
  assert_true(approx(w_sum, 1.0, 1.0e-12))
  assert_true(
    res.best_x[0] >= 0.0 && res.best_x[1] >= 0.0 && res.best_x[2] >= 0.0,
  )
  // Converged close to true optimum (100.0) and target blend (0.5, 0.3, 0.2)
  assert_true(res.best_y > 90.0)
  assert_true((res.best_x[0] - 0.50).abs() < 0.12)
  assert_true((res.best_x[1] - 0.30).abs() < 0.12)
  assert_true((res.best_x[2] - 0.20).abs() < 0.12)
  // Optimal composition matches best_x
  assert_true(
    approx(5.0 * best_comp.atomic_fraction("Ba"), res.best_x[0], 1.0e-9),
  )
  assert_true(
    approx(5.0 * best_comp.atomic_fraction("Sr"), res.best_x[1], 1.0e-9),
  )
  assert_true(
    approx(5.0 * best_comp.atomic_fraction("Ca"), res.best_x[2], 1.0e-9),
  )
}

///|
test "extract_pareto_front: 2-objective battery dataset (maximize capacity, minimize cost)" {
  // Objectives: [capacity_mAh_g (maximize), cost_usd_kg (minimize)]
  let objectives : Array[Array[Double]] = [
    [160.0, 18.0], // 0: LFP -> Pareto optimal (lowest cost)
    [200.0, 28.0], // 1: NMC622 -> Pareto optimal
    [220.0, 35.0], // 2: NMC811 -> Pareto optimal (highest capacity)
    [180.0, 32.0], // 3: dominated by NMC622 (200 > 180 and 28 < 32)
    [150.0, 25.0], // 4: dominated by LFP (160 > 150 and 18 < 25)
    [210.0, 42.0], // 5: dominated by NMC811 (220 > 210 and 35 < 42)
  ]
  let labels = [
    "LFP", "NMC622", "NMC811", "Dominated-A", "Dominated-B", "Dominated-C",
  ]
  let res = @discovery.extract_pareto_front(
    objectives,
    labels,
    maximize=[true, false],
    ref_point=[100.0, 50.0],
  )
  assert_eq(res.front_indices, [0, 1, 2])
  assert_eq(res.front_labels, ["LFP", "NMC622", "NMC811"])
  assert_eq(res.front_objectives.length(), 3)
  assert_true(approx(res.front_objectives[0][0], 160.0, 1.0e-12))
  assert_true(approx(res.front_objectives[0][1], 18.0, 1.0e-12))
  // Exact analytical 2D hypervolume relative to ref_point = [100, 50]:
  //   [100, 160] x [18, 50] -> 60 * 32 = 1920
  //   [160, 200] x [28, 50] -> 40 * 22 = 880
  //   [200, 220] x [35, 50] -> 20 * 15 = 300
  // Total = 3100.0
  match res.hypervolume {
    Some(hv) => {
      assert_true(hv > 0.0)
      assert_true(approx(hv, 3100.0, 1.0e-9))
    }
    None =>
      abort("expected Some(hypervolume) for 2D Pareto front with ref_point")
  }
}

///|
test "optimize_composition_pareto: multi-objective BO on binary Li-cathode blend" {
  let lfp = @composition.Composition::parse("LiFePO4")
  let lmp = @composition.Composition::parse("LiMnPO4")
  let mobo = @discovery.optimize_composition_pareto(
    [lfp, lmp],
    fn(comp) {
      let mn_frac = comp.atomic_fraction("Mn") /
        (comp.atomic_fraction("Fe") + comp.atomic_fraction("Mn"))
      let energy = 520.0 + 140.0 * mn_frac - 30.0 * mn_frac * mn_frac
      let impedance = 10.0 + 45.0 * mn_frac * mn_frac
      [energy, impedance]
    },
    2,
    maximize=[true, false],
    n_init=6,
    n_iter=10,
    ref_point=[450.0, 70.0],
    seed=7UL,
  )
  assert_true(mobo.pareto_compositions.length() >= 3)
  assert_eq(mobo.pareto_weights.length(), mobo.pareto_compositions.length())
  assert_eq(mobo.pareto_objectives.length(), mobo.pareto_compositions.length())
  assert_eq(mobo.history_weights.length(), 16)
  assert_true(mobo.hypervolume > 0.0)
}

///|
test "discovery error validation on invalid inputs" {
  let bad_pca = try {
    let _ = @discovery.fit_pca([[1.0, 2.0]], n_components=1)
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_pca)

  let bad_k = try {
    let _ = @discovery.fit_pca([[1.0, 2.0], [3.0, 4.0]], n_components=3)
    false
  } catch {
    @discovery.InvalidParameter(_) => true
    _ => false
  }
  assert_true(bad_k)

  let bad_ucb = try {
    let _ = @discovery.suggest_next_candidate(
      [[0.0], [1.0]],
      [1.0, 2.0],
      [[0.5]],
      ["c0"],
      acquisition=@discovery.UpperConfidenceBound(-1.0),
    )
    false
  } catch {
    @discovery.InvalidParameter(_) => true
    _ => false
  }
  assert_true(bad_ucb)

  let bad_pareto = try {
    let _ = @discovery.extract_pareto_front([[1.0, 2.0]], ["a"], maximize=[true])
    false
  } catch {
    @discovery.InvalidParameter(_) => true
    _ => false
  }
  assert_true(bad_pareto)
}

///|
test "minimization pool BO, non-centrosymmetric quartz structure, and 3-objective Pareto" {
  // 1. Minimization mode (maximize=false): convex bowl centered at x = 0.4
  let obs_x : Array[Array[Double]] = [[0.0], [0.2], [0.6], [0.8], [1.0]]
  let obs_y : Array[Double] = [0.16, 0.04, 0.04, 0.16, 0.36]
  let cand_x : Array[Array[Double]] = [[0.1], [0.4], [0.7], [0.9]]
  let cand_labels = ["x=0.1", "x=0.4", "x=0.7", "x=0.9"]
  let sug_min = @discovery.suggest_next_candidate(
    obs_x,
    obs_y,
    cand_x,
    cand_labels,
    maximize=false,
    acquisition=@discovery.ExpectedImprovement(0.001),
    noise_var=1.0e-5,
  )
  assert_eq(sug_min.best_index, 1)
  assert_eq(sug_min.best_label, "x=0.4")
  assert_true(sug_min.predictions[1].mean < sug_min.predictions[3].mean)
  let sug_lcb = @discovery.suggest_next_candidate(
    obs_x,
    obs_y,
    cand_x,
    cand_labels,
    maximize=false,
    acquisition=@discovery.UpperConfidenceBound(1.0),
    noise_var=1.0e-5,
  )
  assert_eq(sug_lcb.best_index, 1)

  // StandardScaler::transform_one agrees with transform
  let scaler = @discovery.StandardScaler::fit(obs_x)
  let one = scaler.transform_one([0.4])
  let batch = scaler.transform([[0.4]])
  assert_true(approx(one[0], batch[0][0], 1.0e-12))

  // 2. Non-centrosymmetric alpha-quartz SiO2 (P 3_1 2 1, No. 152) -> is_centrosymmetric == 0.0
  let sg_q = @crystal.SpaceGroup::from_number(152)
  let quartz = @crystal.CrystalStructure::new(
    "Alpha-Quartz",
    @crystal.Lattice::hexagonal(4.9134, 5.4052),
    sg_q,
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
  let fv_q = @discovery.featurize_structure(quartz, bond_cutoff=2.0)
  assert_true(approx(find_feature(fv_q, "space_group_number"), 152.0, 1.0e-12))
  assert_true(approx(find_feature(fv_q, "is_centrosymmetric"), 0.0, 1.0e-12))
  assert_true(approx(find_feature(fv_q, "density_g_cm3"), 2.648, 2.0e-2))

  // 3. 3-objective minimization Pareto front (default maximize=[], no ref_point -> hypervolume None)
  let obj3 : Array[Array[Double]] = [
    [1.0, 5.0, 5.0],
    [5.0, 1.0, 5.0],
    [5.0, 5.0, 1.0],
    [3.0, 3.0, 3.0],
    [4.0, 4.0, 4.0],
  ]
  let p3 = @discovery.extract_pareto_front(obj3, ["a", "b", "c", "d", "e"])
  assert_eq(p3.front_indices, [0, 1, 2, 3])
  assert_eq(p3.front_labels, ["a", "b", "c", "d"])
  assert_true(p3.hypervolume is None)
}

///|
test "cross_validate_gp: 5-fold and Leave-One-Out CV achieve R^2 > 0.95 on smooth LSMO composition property dataset" {
  // Smooth Curie temperature dome across La_{1-x}Sr_xMnO3 solid solution (0.05 <= x <= 0.95)
  // featurized with Magpie descriptors
  let base = @composition.Composition::parse("LaMnO3")
  let xs : Array[Array[Double]] = []
  let ys : Array[Double] = []
  let n_pts = 15
  for i = 0; i < n_pts; i = i + 1 {
    let frac = 0.05 + 0.90 * i.to_double() / (n_pts - 1).to_double()
    let comp = base.substitute("La", "Sr", frac)
    let fv = @discovery.featurize_composition(comp)
    xs.push(fv.values)
    let dx = frac - 0.32
    let tc = 120.0 + 250.0 * @math.exp(-dx * dx / (2.0 * 0.22 * 0.22))
    ys.push(tc)
  }

  // 1. 5-fold CV
  let cv5 = @discovery.cross_validate_gp(xs, ys, n_folds=5, noise_var=1.0e-3)
  assert_eq(cv5.n_folds, 5)
  assert_eq(cv5.y_true.length(), n_pts)
  assert_eq(cv5.y_pred.length(), n_pts)
  assert_eq(cv5.y_std.length(), n_pts)
  assert_true(cv5.r_squared > 0.95)
  assert_true(
    cv5.rmse >= 0.0 && cv5.mae >= 0.0 && cv5.mae <= cv5.rmse + 1.0e-12,
  )
  for i = 0; i < n_pts; i = i + 1 {
    assert_true(approx(cv5.y_true[i], ys[i], 1.0e-12))
    assert_true(cv5.y_std[i] >= 0.0 && !cv5.y_pred[i].is_nan())
  }

  // 2. Exact Leave-One-Out CV via n_folds = 0 and n_folds >= n
  let loo0 = @discovery.cross_validate_gp(xs, ys, n_folds=0, noise_var=1.0e-3)
  assert_eq(loo0.n_folds, n_pts)
  assert_true(loo0.r_squared > 0.95)
  assert_true(loo0.rmse < 15.0)
  let loo_hi = @discovery.cross_validate_gp(
    xs,
    ys,
    n_folds=100,
    noise_var=1.0e-3,
  )
  assert_eq(loo_hi.n_folds, n_pts)
  assert_true(approx(loo_hi.rmse, loo0.rmse, 1.0e-12))
  assert_true(approx(loo_hi.mae, loo0.mae, 1.0e-12))
  assert_true(approx(loo_hi.r_squared, loo0.r_squared, 1.0e-12))

  // 3. Validation error checks
  let bad_folds = try {
    let _ = @discovery.cross_validate_gp(xs, ys, n_folds=1)
    false
  } catch {
    @discovery.InvalidParameter(_) => true
    _ => false
  }
  assert_true(bad_folds)
  let bad_len = try {
    let _ = @discovery.cross_validate_gp([[0.0]], [1.0])
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_len)
  let bad_noise = try {
    let _ = @discovery.cross_validate_gp(xs, ys, noise_var=-1.0)
    false
  } catch {
    @discovery.InvalidParameter(_) => true
    _ => false
  }
  assert_true(bad_noise)
}

///|
test "P2-8, P2-9, P2-11 regression: missing Magpie props, objective length/finiteness validation, and formula-unit simplex blending" {
  // 1. Noble gas with missing Magpie elemental properties raises InvalidData in featurize_composition
  let he = @composition.Composition::parse("He")
  let bad_he = try {
    let _ = @discovery.featurize_composition(he)
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_he)

  // 2. optimize_composition_pareto raises InvalidData when objectives(comp).length() != n_objectives
  let lfp = @composition.Composition::parse("LiFePO4")
  let lmp = @composition.Composition::parse("LiMnPO4")
  let bad_obj_len = try {
    let _ = @discovery.optimize_composition_pareto(
      [lfp, lmp],
      fn(_comp) { [1.0] },
      2,
      n_init=3,
      n_iter=1,
    )
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_obj_len)

  // 3. optimize_composition_pareto raises InvalidData when objectives(comp) returns NaN
  let bad_obj_nan = try {
    let _ = @discovery.optimize_composition_pareto(
      [lfp, lmp],
      fn(_comp) { [1.0, 0.0 / 0.0] },
      2,
      n_init=3,
      n_iter=1,
    )
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_obj_nan)

  // 4. optimize_composition_simplex raises InvalidData when objective(comp) returns NaN
  let bad_simplex_nan = try {
    let _ = @discovery.optimize_composition_simplex(
      [lfp, lmp],
      fn(_comp) { 0.0 / 0.0 },
      n_init=3,
      n_iter=1,
    )
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_simplex_nan)

  // 5. Valid formula-unit mole-fraction simplex blending across endmembers with different
  // formula-unit atom counts: Fe2O3 (5 atoms) + MgO (2 atoms) -> MgFe2O4 at w = [0.5, 0.5]
  // where Fe:Mg molar ratio is (2 * w0) / (1 * w1) = 2.0.
  let fe2o3 = @composition.Composition::parse("Fe2O3")
  let mgo = @composition.Composition::parse("MgO")
  let (res, best_comp) = @discovery.optimize_composition_simplex(
    [fe2o3, mgo],
    fn(comp) {
      let fe = comp.amount("Fe")
      let mg = comp.amount("Mg")
      let frac_fe_metal = fe / (fe + mg)
      // Optimum at Fe / (Fe + Mg) = 2/3, corresponding to w = [0.5, 0.5] (MgFe2O4)
      let err = frac_fe_metal - 2.0 / 3.0
      -err * err
    },
    n_init=6,
    n_iter=12,
    maximize=true,
    seed=11UL,
  )
  assert_true(approx(res.best_x[0] + res.best_x[1], 1.0, 1.0e-12))
  assert_true(res.best_x[0] > 0.35 && res.best_x[0] < 0.65)
  // Verify exact formula-unit mole-fraction consistency between best_x and best_comp:
  // best_comp = w0 * Fe2O3 + w1 * MgO => Fe = 2*w0, Mg = w1, O = 3*w0 + w1
  assert_true(approx(best_comp.amount("Fe"), 2.0 * res.best_x[0], 1.0e-12))
  assert_true(approx(best_comp.amount("Mg"), 1.0 * res.best_x[1], 1.0e-12))
  assert_true(
    approx(best_comp.amount("O"), 3.0 * res.best_x[0] + res.best_x[1], 1.0e-12),
  )
}

///|
test "fit_pca dual Gram trick (n < d) matches primal covariance eigenvalues, projections, and reconstruction to < 1e-10" {
  // 12 diverse compositions -> 12 x 63 Magpie feature matrix (n < d triggers dual Gram path).
  let formulas = [
    "La0.7Sr0.3MnO3", "BaTiO3", "SrTiO3", "CaTiO3", "LiFePO4", "LiMnPO4", "AlCoCrFeNi",
    "TiVNbMoTa", "Li1.5Al0.5Ge1.5(PO4)3", "Na3Zr2Si2PO12", "YBa2Cu3O6.95", "MgAl2O4",
  ]
  let n = formulas.length()
  let data : Array[Array[Double]] = []
  for i = 0; i < n; i = i + 1 {
    let comp = @composition.Composition::parse(formulas[i])
    data.push(@discovery.featurize_composition(comp).values)
  }
  let d = data[0].length()
  assert_eq(d, 63)
  assert_true(n < d)

  let k_test = 6
  let pca = @discovery.fit_pca(data, n_components=k_test)
  let z = pca.scaler.transform(data)

  // Build explicit primal d x d covariance matrix C = (1/(n-1)) Z^T Z and solve via @linalg.eigh.
  let cov = @matrix.Matrix::zeros(d, d)
  let denom = (n - 1).to_double()
  for j = 0; j < d; j = j + 1 {
    for m = j; m < d; m = m + 1 {
      let mut s = 0.0
      for i = 0; i < n; i = i + 1 {
        s = s + z[i][j] * z[i][m]
      }
      let c = s / denom
      cov.unsafe_set(j, m, c)
      cov.unsafe_set(m, j, c)
    }
  }
  let eig_primal = @linalg.eigh(cov)
  let mut total_var_primal = 0.0
  for j = 0; j < d; j = j + 1 {
    if eig_primal.eigenvalues[j] > 0.0 {
      total_var_primal = total_var_primal + eig_primal.eigenvalues[j]
    }
  }

  for k = 0; k < k_test; k = k + 1 {
    let col = d - 1 - k
    let ev_primal = if eig_primal.eigenvalues[col] < 0.0 {
      0.0
    } else {
      eig_primal.eigenvalues[col]
    }
    let ev_dual = pca.explained_variance[k]
    assert_true(approx(ev_dual, ev_primal, 1.0e-10))
    assert_true(
      approx(
        pca.explained_variance_ratio[k],
        ev_primal / total_var_primal,
        1.0e-10,
      ),
    )

    // Verify exact eigen-equation ||C v_k - lambda_k v_k||_2 < 1e-10.
    let vk = pca.components[k]
    let cv = cov.mat_vec(vk)
    let mut resid_sq = 0.0
    let mut norm_sq = 0.0
    for j = 0; j < d; j = j + 1 {
      norm_sq = norm_sq + vk[j] * vk[j]
      let diff = cv[j] - ev_dual * vk[j]
      resid_sq = resid_sq + diff * diff
    }
    assert_true(approx(norm_sq, 1.0, 1.0e-12))
    assert_true(resid_sq.sqrt() < 1.0e-10)

    // Verify mutual orthogonality with prior components.
    for m = 0; m < k; m = m + 1 {
      let mut dot = 0.0
      for j = 0; j < d; j = j + 1 {
        dot = dot + vk[j] * pca.components[m][j]
      }
      assert_true(dot.abs() < 1.0e-11)
    }

    // Verify sign-invariant projection equivalence |proj_dual| == |proj_primal|.
    for i = 0; i < n; i = i + 1 {
      let mut p_primal = 0.0
      for j = 0; j < d; j = j + 1 {
        p_primal = p_primal +
          z[i][j] * eig_primal.eigenvectors.unsafe_get(j, col)
      }
      assert_true(approx(pca.transformed[i][k].abs(), p_primal.abs(), 1.0e-10))
    }
  }

  // Verify full-rank reconstruction (n_components = n - 1 = 11) and nullspace completion (n_components = 15 > n).
  let pca_full = @discovery.fit_pca(data, n_components=15)
  assert_eq(pca_full.components.length(), 15)
  // Nullspace components beyond rank (n - 1 = 11) have zero explained variance and remain orthonormal.
  for k = n - 1; k < 15; k = k + 1 {
    assert_true(pca_full.explained_variance[k] <= 1.0e-12)
  }
  for k = 0; k < 15; k = k + 1 {
    let mut norm2 = 0.0
    for j = 0; j < d; j = j + 1 {
      norm2 = norm2 + pca_full.components[k][j] * pca_full.components[k][j]
    }
    assert_true(approx(norm2, 1.0, 1.0e-11))
    for m = 0; m < k; m = m + 1 {
      let mut dot = 0.0
      for j = 0; j < d; j = j + 1 {
        dot = dot + pca_full.components[k][j] * pca_full.components[m][j]
      }
      assert_true(dot.abs() < 1.0e-11)
    }
  }
  // Reconstruction error ||Z - T * V^T||_inf < 1e-10.
  let mut max_rec_err = 0.0
  for i = 0; i < n; i = i + 1 {
    for j = 0; j < d; j = j + 1 {
      let mut rec = 0.0
      for k = 0; k < n - 1; k = k + 1 {
        rec = rec + pca_full.transformed[i][k] * pca_full.components[k][j]
      }
      let err = (rec - z[i][j]).abs()
      if err > max_rec_err {
        max_rec_err = err
      }
    }
  }
  assert_true(max_rec_err < 1.0e-10)
}

///|
test "StandardScaler and PcaResult::project edge cases: empty batch, single-row, float-roundoff constant column, error mapping" {
  // Constant column with non-binary-exact float (0.1 across 3 rows) stays std = 1.0 -> z ~ 0.0
  let x : Array[Array[Double]] = [[1.0, 0.1], [2.0, 0.1], [3.0, 0.1]]
  let scaler = @discovery.StandardScaler::fit(x)
  assert_true(approx(scaler.stds[1], 1.0, 1.0e-12))
  let z = scaler.transform(x)
  for i = 0; i < 3; i = i + 1 {
    assert_true(approx(z[i][1], 0.0, 1.0e-12))
  }
  // Empty batch returns empty
  assert_eq(scaler.transform([]).length(), 0)

  // Single-row PcaResult::project matches batch transformed[0] and empty batch returns empty
  let pca = @discovery.fit_pca(x, n_components=2)
  assert_eq(pca.project([]).length(), 0)
  let proj_one = pca.project([x[0]])
  assert_eq(proj_one.length(), 1)
  assert_eq(proj_one[0].length(), 2)
  assert_true(approx(proj_one[0][0], pca.transformed[0][0], 1.0e-12))
  assert_true(approx(proj_one[0][1], pca.transformed[0][1], 1.0e-12))

  // Dimension mismatch and NaN raise DiscoveryError::InvalidData
  let bad_dim = try {
    let _ = scaler.transform_one([1.0])
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_dim)

  let bad_nan = try {
    let _ = pca.project([[0.0 / 0.0, 0.1]])
    false
  } catch {
    @discovery.InvalidData(_) => true
    _ => false
  }
  assert_true(bad_nan)
}

///|
test "cross_validate_gp target-stratified cyclic split and constant target R2 guard" {
  // 1. Target-stratified cyclic splitting is invariant under row permutation (distinct y).
  // With n=4, n_folds=2, each fold has n_train=2 (deterministic kernel), so permutation
  // invariance is exact to machine precision; with n=10, n_folds=5, fit_auto matches closely.
  let x4 : Array[Array[Double]] = [[0.0], [1.0], [2.0], [3.0]]
  let y4 : Array[Double] = [0.0, 1.0, 4.0, 9.0]
  let perm4 : Array[Int32] = [2, 0, 3, 1]
  let x4_p = Array::makei(4, fn(i) { x4[perm4[i]] })
  let y4_p = Array::makei(4, fn(i) { y4[perm4[i]] })
  let cv4 = @discovery.cross_validate_gp(x4, y4, n_folds=2)
  let cv4_p = @discovery.cross_validate_gp(x4_p, y4_p, n_folds=2)
  assert_true(approx(cv4.rmse, cv4_p.rmse, 1.0e-12))
  assert_true(approx(cv4.r_squared, cv4_p.r_squared, 1.0e-12))
  for i = 0; i < 4; i = i + 1 {
    assert_true(approx(cv4_p.y_pred[i], cv4.y_pred[perm4[i]], 1.0e-12))
  }

  let x_ord : Array[Array[Double]] = [
    [0.0],
    [1.0],
    [2.0],
    [3.0],
    [4.0],
    [5.0],
    [6.0],
    [7.0],
    [8.0],
    [9.0],
  ]
  let y_ord : Array[Double] = [
    0.0, 1.0, 4.0, 9.0, 16.0, 25.0, 36.0, 49.0, 64.0, 81.0,
  ]
  let perm : Array[Int32] = [7, 2, 9, 0, 5, 1, 8, 3, 6, 4]
  let x_perm = Array::makei(10, fn(i) { x_ord[perm[i]] })
  let y_perm = Array::makei(10, fn(i) { y_ord[perm[i]] })
  let cv_ord = @discovery.cross_validate_gp(x_ord, y_ord, n_folds=5)
  let cv_perm = @discovery.cross_validate_gp(x_perm, y_perm, n_folds=5)
  assert_true(approx(cv_ord.rmse, cv_perm.rmse, 1.0e-4))
  assert_true(approx(cv_ord.r_squared, cv_perm.r_squared, 1.0e-5))
  for i = 0; i < 10; i = i + 1 {
    assert_true(approx(cv_perm.y_pred[i], cv_ord.y_pred[perm[i]], 1.0e-3))
  }

  // 2. Effectively constant targets (including non-dyadic 0.1) return r_squared = 0.0 cleanly.
  let x_const : Array[Array[Double]] = [[0.0], [1.0], [2.0], [3.0]]
  let y_const : Array[Double] = [0.1, 0.1, 0.1, 0.1]
  let cv_const = @discovery.cross_validate_gp(x_const, y_const, n_folds=2)
  assert_true(cv_const.r_squared == 0.0)
}
