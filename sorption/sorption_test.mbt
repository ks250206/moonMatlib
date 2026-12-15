///|
fn approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
fn rel_approx(a : Double, b : Double, rel_tol : Double) -> Bool {
  let scale = if b.abs() > 1.0e-15 { b.abs() } else { 1.0 }
  (a - b).abs() / scale <= rel_tol
}

///|
test "Constants, adsorbates, Isotherm unit conversion, sorting, and Gurvich volume" {
  assert_true(approx(@sorption.AVOGADRO, 6.02214076e23, 1.0e12))
  assert_true(approx(@sorption.STP_MOLAR_VOL_CM3, 22414.0, 1.0e-12))
  let n2 = @sorption.Nitrogen77K
  assert_true(approx(n2.cross_section_nm2(), 0.162, 1.0e-12))
  assert_true(approx(n2.liquid_molar_vol_cm3_mol(), 34.68, 1.0e-12))
  assert_true(approx(n2.surface_tension_n_m(), 0.00885, 1.0e-12))
  assert_true(approx(n2.temperature_k(), 77.35, 1.0e-12))

  let ar = @sorption.Argon87K
  assert_true(approx(ar.cross_section_nm2(), 0.142, 1.0e-12))
  assert_true(approx(ar.temperature_k(), 87.30, 1.0e-12))

  let co2 = @sorption.CarbonDioxide273K
  assert_true(approx(co2.cross_section_nm2(), 0.170, 1.0e-12))
  assert_true(approx(co2.temperature_k(), 273.15, 1.0e-12))

  let custom = @sorption.Custom(0.185, 40.0, 0.010, 90.0)
  assert_true(approx(custom.cross_section_nm2(), 0.185, 1.0e-12))
  assert_true(approx(custom.liquid_molar_vol_cm3_mol(), 40.0, 1.0e-12))
  assert_true(approx(custom.surface_tension_n_m(), 0.010, 1.0e-12))
  assert_true(approx(custom.temperature_k(), 90.0, 1.0e-12))

  // Descending desorption cm^3(STP)/g input is normalized ascending, converted accurately, and tagged Desorption
  let p_raw = [0.99, 0.95, 0.50, 0.10]
  let q_stp = [224.14, 201.726, 112.07, 22.414]
  let iso = @sorption.Isotherm::from_cm3_stp_g(p_raw, q_stp)
  assert_eq(iso.length(), 4)
  assert_eq(iso.branch, @sorption.Desorption)
  assert_true(approx(iso.rel_pressure[0], 0.10, 1.0e-12))
  assert_true(approx(iso.rel_pressure[3], 0.99, 1.0e-12))
  // 22.414 cm^3(STP)/g == 1.0 mmol/g; 224.14 cm^3(STP)/g == 10.0 mmol/g
  assert_true(approx(iso.quantity_mmol_g[0], 1.0, 1.0e-12))
  assert_true(approx(iso.quantity_mmol_g[3], 10.0, 1.0e-12))
  let roundtrip_stp = iso.quantity_cm3_stp_g()
  assert_true(approx(roundtrip_stp[0], 22.414, 1.0e-12))
  assert_true(approx(roundtrip_stp[3], 224.14, 1.0e-12))

  // Gurvich total pore volume at p/p0 = 0.99: 10.0 mmol/g * 1e-3 * 34.68 = 0.3468 cm^3/g
  let v_gurvich = @sorption.total_pore_volume_gurvich(iso, p_ref=0.99)
  assert_true(approx(v_gurvich, 0.3468, 1.0e-12))
  // Interpolated at midpoint p/p0 = 0.97: halfway between 9.0 and 10.0 mmol/g = 9.5 mmol/g
  let v_mid = @sorption.total_pore_volume_gurvich(iso, p_ref=0.97)
  assert_true(approx(v_mid, 9.5 * 1.0e-3 * 34.68, 1.0e-12))
}

///|
test "Exact BET synthetic isotherm (S_BET = 400 m^2/g, C = 120) and Rouquerol criteria" {
  let s_true = 400.0
  let c_true = 120.0
  let sigma_n2 = @sorption.Nitrogen77K.cross_section_nm2()
  let nm_true = s_true / (1.0e-3 * @sorption.AVOGADRO * sigma_n2 * 1.0e-18)

  let ps : Array[Double] = []
  let ns : Array[Double] = []
  for i = 0; i < 20; i = i + 1 {
    let x = 0.02 + 0.02 * i.to_double() // 0.02 to 0.40
    let n = nm_true * c_true * x / ((1.0 - x) * (1.0 + (c_true - 1.0) * x))
    ps.push(x)
    ns.push(n)
  }
  let iso = @sorption.Isotherm::new(ps, ns)

  // Auto Rouquerol selection
  let res_auto = @sorption.fit_bet(iso, auto_rouquerol=true)
  assert_true(res_auto.rouquerol_passed)
  assert_true(approx(res_auto.surface_area_m2_g, s_true, 1.0e-8))
  assert_true(approx(res_auto.monolayer_mmol_g, nm_true, 1.0e-10))
  assert_true(approx(res_auto.c_constant, c_true, 1.0e-8))
  assert_true(res_auto.r_squared > 0.999999999999)
  let p_nm_exact = 1.0 / (c_true.sqrt() + 1.0)
  assert_true(rel_approx(res_auto.p_nm, p_nm_exact, 0.02))
  assert_true(
    res_auto.p_nm >= res_auto.p_min && res_auto.p_nm <= res_auto.p_max,
  )
  assert_eq(res_auto.bet_x.length(), res_auto.bet_y.length())
  assert_true(res_auto.bet_x.length() >= 4)

  // Fixed classical window [0.05, 0.30]
  let res_fixed = @sorption.fit_bet(
    iso,
    p_min=0.05,
    p_max=0.30,
    auto_rouquerol=false,
  )
  assert_true(res_fixed.rouquerol_passed)
  assert_true(approx(res_fixed.surface_area_m2_g, s_true, 1.0e-8))
  assert_true(approx(res_fixed.c_constant, c_true, 1.0e-8))
  assert_true(
    res_fixed.p_min >= 0.05 - 1.0e-12 && res_fixed.p_max <= 0.30 + 1.0e-12,
  )

  // Argon 87 K exact BET recovery
  let s_ar = 250.0
  let c_ar = 80.0
  let nm_ar = s_ar /
    (
      1.0e-3 *
      @sorption.AVOGADRO *
      @sorption.Argon87K.cross_section_nm2() *
      1.0e-18
    )
  let ns_ar = Array::makei(ps.length(), fn(i) {
    let x = ps[i]
    nm_ar * c_ar * x / ((1.0 - x) * (1.0 + (c_ar - 1.0) * x))
  })
  let iso_ar = @sorption.Isotherm::new(ps, ns_ar, adsorbate=@sorption.Argon87K)
  let res_ar = @sorption.fit_bet(iso_ar)
  assert_true(res_ar.rouquerol_passed)
  assert_true(approx(res_ar.surface_area_m2_g, s_ar, 1.0e-8))
  assert_true(approx(res_ar.c_constant, c_ar, 1.0e-8))
}

///|
test "Microporous Type-I isotherm: Rouquerol auto-selects lower p/p0 window" {
  // Strong Type-I microporous isotherm (zeolite/MOF-like):
  // Langmuir micropore filling (K = 500) + small external multilayer uptake.
  // For K = 500, n*(1-x) peaks around x = 1 / (sqrt(501) + 1) ~ 0.043,
  // so the classical [0.05, 0.30] window fails Rouquerol Criterion 2 (and gives negative C)!
  let n_micro = 8.0 // mmol/g
  let k_micro = 500.0
  let n_ext = 0.25
  let c_ext = 50.0
  let ps : Array[Double] = [
    0.0005, 0.001, 0.002, 0.004, 0.006, 0.008, 0.010, 0.013, 0.016, 0.020, 0.025,
    0.030, 0.036, 0.042, 0.050, 0.070, 0.10, 0.14, 0.18, 0.22, 0.26, 0.30, 0.40,
    0.50,
  ]
  let ns = Array::makei(ps.length(), fn(i) {
    let x = ps[i]
    let micro = n_micro * k_micro * x / (1.0 + k_micro * x)
    let ext = n_ext * c_ext * x / ((1.0 - x) * (1.0 + (c_ext - 1.0) * x))
    micro + ext
  })
  let iso = @sorption.Isotherm::new(ps, ns)

  // Classical [0.05, 0.30] window fails Rouquerol consistency
  let res_classic = @sorption.fit_bet(
    iso,
    p_min=0.05,
    p_max=0.30,
    auto_rouquerol=false,
  )
  assert_true(!res_classic.rouquerol_passed)

  // Auto-Rouquerol automatically moves down to the valid low-pressure window
  let res_auto = @sorption.fit_bet(iso, auto_rouquerol=true)
  assert_true(res_auto.rouquerol_passed)
  assert_true(res_auto.c_constant > 0.0)
  assert_true(res_auto.p_min < 0.05)
  assert_true(res_auto.p_max < 0.10)
  assert_true(
    res_auto.p_nm >= res_auto.p_min && res_auto.p_nm <= res_auto.p_max,
  )
  assert_true(res_auto.r_squared > 0.999)
  assert_true(res_auto.surface_area_m2_g > 600.0)
}

///|
test "Exact Langmuir synthetic isotherm parameter recovery" {
  let s_true = 650.0
  let b_true = 45.0
  let sigma = @sorption.Nitrogen77K.cross_section_nm2()
  let nm_true = s_true / (1.0e-3 * @sorption.AVOGADRO * sigma * 1.0e-18)

  let ps : Array[Double] = []
  let ns : Array[Double] = []
  for i = 0; i < 15; i = i + 1 {
    let x = 0.05 + 0.02 * i.to_double() // 0.05 to 0.33
    let n = nm_true * b_true * x / (1.0 + b_true * x)
    ps.push(x)
    ns.push(n)
  }
  let iso = @sorption.Isotherm::new(ps, ns)
  let res = @sorption.fit_langmuir(iso, p_min=0.05, p_max=0.35)
  assert_true(approx(res.surface_area_m2_g, s_true, 1.0e-8))
  assert_true(approx(res.monolayer_mmol_g, nm_true, 1.0e-10))
  assert_true(approx(res.b_constant, b_true, 1.0e-8))
  assert_true(res.r_squared > 0.999999999999)
}

///|
test "Statistical thickness models and exact t-plot recovery (V_micro = 0.15, S_ext = 80)" {
  // Verify Harkins-Jura and Halsey analytical values at p/p0 = 0.10 and 0.50
  let t_hj_01 = @sorption.statistical_thickness_nm(
    0.10,
    model=@sorption.HarkinsJura,
  )
  let expected_hj_01 = 0.1 * (13.99 / 1.034).sqrt()
  assert_true(approx(t_hj_01, expected_hj_01, 1.0e-12))

  let t_ha_05 = @sorption.statistical_thickness_nm(0.50, model=@sorption.Halsey)
  let expected_ha_05 = 0.354 * @math.pow(-5.0 / @math.ln(0.50), 1.0 / 3.0)
  assert_true(approx(t_ha_05, expected_ha_05, 1.0e-12))
  assert_true(t_ha_05 > t_hj_01)

  // Exact synthetic t-plot isotherm: V_liq = 0.15 + 80 * 1e-3 * t_nm
  let v_micro_true = 0.15
  let s_ext_true = 80.0
  let vl = @sorption.Nitrogen77K.liquid_molar_vol_cm3_mol()
  let ps : Array[Double] = [
    0.05, 0.08, 0.10, 0.14, 0.18, 0.22, 0.26, 0.30, 0.40, 0.55,
  ]

  // Harkins-Jura exact recovery
  let ns_hj = Array::makei(ps.length(), i => {
    let t = @sorption.statistical_thickness_nm(
      ps[i],
      model=@sorption.HarkinsJura,
    )
    let v_liq = v_micro_true + s_ext_true * 1.0e-3 * t
    v_liq / (1.0e-3 * vl)
  })
  let iso_hj = @sorption.Isotherm::new(ps, ns_hj)
  let res_hj = @sorption.analyze_t_plot(
    iso_hj,
    t_min_nm=0.35,
    t_max_nm=0.50,
    model=@sorption.HarkinsJura,
  )
  assert_true(approx(res_hj.micropore_volume_cm3_g, v_micro_true, 1.0e-9))
  assert_true(approx(res_hj.external_surface_area_m2_g, s_ext_true, 1.0e-7))
  assert_true(res_hj.r_squared > 0.999999999999)
  assert_eq(res_hj.t_nm.length(), ps.length())
  assert_eq(res_hj.liquid_vol_cm3_g.length(), ps.length())

  // Halsey exact recovery
  let ns_ha = Array::makei(ps.length(), i => {
    let t = @sorption.statistical_thickness_nm(ps[i], model=@sorption.Halsey)
    let v_liq = v_micro_true + s_ext_true * 1.0e-3 * t
    v_liq / (1.0e-3 * vl)
  })
  let iso_ha = @sorption.Isotherm::new(ps, ns_ha)
  let res_ha = @sorption.analyze_t_plot(
    iso_ha,
    t_min_nm=0.40,
    t_max_nm=0.65,
    model=@sorption.Halsey,
  )
  assert_true(approx(res_ha.micropore_volume_cm3_g, v_micro_true, 1.0e-9))
  assert_true(approx(res_ha.external_surface_area_m2_g, s_ext_true, 1.0e-7))
  assert_true(res_ha.r_squared > 0.999999999999)
}

///|
test "Exact Dubinin-Radushkevich micropore volume and characteristic energy recovery" {
  let v0_true = 0.28 // cm^3/g
  let e0_true = 22.5 // kJ/mol
  let beta = 0.33
  let vl = @sorption.Nitrogen77K.liquid_molar_vol_cm3_mol()
  let temp = @sorption.Nitrogen77K.temperature_k()
  let rt_kj = @sorption.GAS_CONSTANT * temp * 1.0e-3

  let ps : Array[Double] = [
    1.0e-5, 3.0e-5, 1.0e-4, 3.0e-4, 1.0e-3, 3.0e-3, 1.0e-2, 2.0e-2, 4.0e-2,
  ]
  let ns = Array::makei(ps.length(), fn(i) {
    let ln_p0_p = -@math.ln(ps[i])
    let ratio = rt_kj * ln_p0_p / (beta * e0_true)
    let v_liq = v0_true * @math.exp(-ratio * ratio)
    v_liq / (1.0e-3 * vl)
  })
  let iso = @sorption.Isotherm::new(ps, ns)
  let res = @sorption.fit_dubinin_radushkevich(
    iso,
    p_min=1.0e-5,
    p_max=0.05,
    beta_affinity=beta,
  )
  assert_true(approx(res.micropore_volume_cm3_g, v0_true, 1.0e-9))
  assert_true(approx(res.characteristic_energy_kj_mol, e0_true, 1.0e-8))
  assert_true(res.r_squared > 0.999999999999)

  // Also test CO2 at 273.15 K with beta = 0.35
  let v0_co2 = 0.19
  let e0_co2 = 26.0
  let beta_co2 = 0.35
  let vl_co2 = @sorption.CarbonDioxide273K.liquid_molar_vol_cm3_mol()
  let t_co2 = @sorption.CarbonDioxide273K.temperature_k()
  let rt_co2 = @sorption.GAS_CONSTANT * t_co2 * 1.0e-3
  let ps_co2 : Array[Double] = [0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03]
  let ns_co2 = Array::makei(ps_co2.length(), fn(i) {
    let ln_p0_p = -@math.ln(ps_co2[i])
    let ratio = rt_co2 * ln_p0_p / (beta_co2 * e0_co2)
    let v_liq = v0_co2 * @math.exp(-ratio * ratio)
    v_liq / (1.0e-3 * vl_co2)
  })
  let iso_co2 = @sorption.Isotherm::new(
    ps_co2,
    ns_co2,
    adsorbate=@sorption.CarbonDioxide273K,
  )
  let res_co2 = @sorption.fit_dubinin_radushkevich(
    iso_co2,
    p_min=0.0005,
    p_max=0.03,
    beta_affinity=beta_co2,
  )
  assert_true(approx(res_co2.micropore_volume_cm3_g, v0_co2, 1.0e-9))
  assert_true(approx(res_co2.characteristic_energy_kj_mol, e0_co2, 1.0e-8))
  assert_true(res_co2.r_squared > 0.999999999999)
}

///|
test "BJH mesopore peak recovery at 8.0 nm and exact cylindrical film-thinning cancellation" {
  // Check Kelvin core radius formula directly for N2 at 77.35 K
  let rk_05 = @sorption.kelvin_radius_nm(0.50)
  let expected_rk_05 = -2.0 *
    0.00885 *
    34.68 *
    1000.0 /
    (@sorption.GAS_CONSTANT * 77.35 * @math.ln(0.50))
  assert_true(approx(rk_05, expected_rk_05, 1.0e-12))

  // Build an exact first-principles cylindrical mesopore isotherm:
  // Gaussian pore distribution centered at D0 = 8.0 nm (r0 = 4.0 nm), sigma_D = 0.5 nm,
  // total pore volume = 0.45 cm^3/g.
  let d0 = 8.0
  let sigma_d = 0.5
  let v_total_true = 0.45
  let n_bins = 2000
  let d_min_bin = 4.0
  let d_max_bin = 14.0
  let dd_bin = (d_max_bin - d_min_bin) / n_bins.to_double()
  let bin_r : Array[Double] = []
  let bin_v_raw : Array[Double] = []
  let mut sum_w = 0.0
  for b = 0; b < n_bins; b = b + 1 {
    let d = d_min_bin + (b.to_double() + 0.5) * dd_bin
    let z = (d - d0) / sigma_d
    let w = @math.exp(-0.5 * z * z)
    bin_r.push(0.5 * d)
    bin_v_raw.push(w)
    sum_w = sum_w + w
  }
  let bin_v = Array::makei(n_bins, fn(b) { bin_v_raw[b] * v_total_true / sum_w })
  let mut true_area = 0.0
  for b = 0; b < n_bins; b = b + 1 {
    true_area = true_area + 2000.0 * bin_v[b] / bin_r[b]
  }

  // Dense pressure grid spanning 0.35 to 0.96
  let n_p = 80
  let ps : Array[Double] = []
  let ns : Array[Double] = []
  let vl = @sorption.Nitrogen77K.liquid_molar_vol_cm3_mol()
  for i = 0; i < n_p; i = i + 1 {
    let x = 0.35 + (0.96 - 0.35) * i.to_double() / (n_p - 1).to_double()
    let rk = @sorption.kelvin_radius_nm(x)
    let t = @sorption.statistical_thickness_nm(x, model=@sorption.HarkinsJura)
    let rp_crit = rk + t
    let mut v_liq = 0.0
    for b = 0; b < n_bins; b = b + 1 {
      let r = bin_r[b]
      if r <= rp_crit {
        // Pore completely filled with liquid condensate
        v_liq = v_liq + bin_v[b]
      } else {
        // Emptied cylindrical pore retaining wall film of thickness t
        let core_ratio = (r - t) / r
        let film_frac = 1.0 - core_ratio * core_ratio
        v_liq = v_liq + bin_v[b] * film_frac
      }
    }
    ps.push(x)
    ns.push(v_liq / (1.0e-3 * vl))
  }
  let iso = @sorption.Isotherm::new(ps, ns)
  let bjh = @sorption.bjh_pore_distribution(
    iso,
    p_min=0.35,
    p_max=0.96,
    model=@sorption.HarkinsJura,
  )

  // Verify ascending pore diameter order & monotonic cumulative volume
  let m = bjh.pore_diameter_nm.length()
  assert_eq(m, n_p - 1)
  for k = 1; k < m; k = k + 1 {
    assert_true(bjh.pore_diameter_nm[k] > bjh.pore_diameter_nm[k - 1])
    assert_true(
      bjh.cumulative_volume_cm3_g[k] >=
      bjh.cumulative_volume_cm3_g[k - 1] - 1.0e-15,
    )
  }
  assert_true(
    approx(
      bjh.cumulative_volume_cm3_g[m - 1],
      bjh.total_pore_volume_cm3_g,
      1.0e-12,
    ),
  )

  // Find peak of dV/dD
  let mut best_idx = 0
  for k = 1; k < m; k = k + 1 {
    if bjh.dv_dd_cm3_g_nm[k] > bjh.dv_dd_cm3_g_nm[best_idx] {
      best_idx = k
    }
  }
  let peak_d = bjh.pore_diameter_nm[best_idx]
  assert_true((peak_d - d0).abs() < 0.25)

  // Verify total pore volume, total pore area, and mean pore diameter recovery
  assert_true(rel_approx(bjh.total_pore_volume_cm3_g, v_total_true, 0.02))
  assert_true(rel_approx(bjh.total_pore_area_m2_g, true_area, 0.02))
  let true_mean_d = 4000.0 * v_total_true / true_area
  assert_true(rel_approx(bjh.mean_pore_diameter_nm, true_mean_d, 0.02))

  // Also test Halsey thickness model on a Halsey-consistent isotherm
  let ns_ha : Array[Double] = []
  for i = 0; i < n_p; i = i + 1 {
    let x = ps[i]
    let rk = @sorption.kelvin_radius_nm(x)
    let t = @sorption.statistical_thickness_nm(x, model=@sorption.Halsey)
    let rp_crit = rk + t
    let mut v_liq = 0.0
    for b = 0; b < n_bins; b = b + 1 {
      let r = bin_r[b]
      if r <= rp_crit {
        v_liq = v_liq + bin_v[b]
      } else {
        let core_ratio = (r - t) / r
        v_liq = v_liq + bin_v[b] * (1.0 - core_ratio * core_ratio)
      }
    }
    ns_ha.push(v_liq / (1.0e-3 * vl))
  }
  let iso_ha = @sorption.Isotherm::new(ps, ns_ha)
  let bjh_ha = @sorption.bjh_pore_distribution(
    iso_ha,
    p_min=0.35,
    p_max=0.96,
    model=@sorption.Halsey,
  )
  let mut best_ha = 0
  for k = 1; k < bjh_ha.dv_dd_cm3_g_nm.length(); k = k + 1 {
    if bjh_ha.dv_dd_cm3_g_nm[k] > bjh_ha.dv_dd_cm3_g_nm[best_ha] {
      best_ha = k
    }
  }
  assert_true((bjh_ha.pore_diameter_nm[best_ha] - d0).abs() < 0.25)
  assert_true(rel_approx(bjh_ha.total_pore_volume_cm3_g, v_total_true, 0.02))
}

///|
test "BJH exact discrete bimodal film-thinning cancellation to machine precision" {
  // Construct a discrete pressure grid where pore classes sit at exact interval midpoints
  // r_p_bar = 0.5 * (r_p[i-1] + r_p[i]). Exact cylindrical condensation + film thinning
  // must be inverted by BJH to < 1e-10 with zero leakage into empty pore bins!
  let ps : Array[Double] = [0.40, 0.50, 0.60, 0.70, 0.78, 0.85, 0.90, 0.94]
  let n = ps.length()
  let vl = @sorption.Nitrogen77K.liquid_molar_vol_cm3_mol()
  let ts = Array::makei(n, i => {
    @sorption.statistical_thickness_nm(ps[i], model=@sorption.HarkinsJura)
  })
  let rps = Array::makei(n, i => @sorption.kelvin_radius_nm(ps[i]) + ts[i])
  // Assign known pore volumes to interval 2 (between ps[2]..ps[3]) and interval 5 (between ps[5]..ps[6])
  let true_vp : Array[Double] = Array::make(n - 1, 0.0)
  true_vp[2] = 0.18 // smaller mesopores (~5 nm)
  true_vp[5] = 0.27 // larger mesopores (~16 nm)
  let mid_rp = Array::makei(n - 1, k => 0.5 * (rps[k] + rps[k + 1]))

  // Forward physical model at each pressure ps[i]:
  // Pore class k (between ps[k] and ps[k+1]) is full for i >= k+1 and emptied (with film ts[i]) for i <= k.
  let ns = Array::makei(n, i => {
    let mut v_liq = 0.0
    for k = 0; k < n - 1; k = k + 1 {
      if true_vp[k] > 0.0 {
        if i >= k + 1 {
          v_liq = v_liq + true_vp[k]
        } else {
          let ratio = (mid_rp[k] - ts[i]) / mid_rp[k]
          v_liq = v_liq + true_vp[k] * (1.0 - ratio * ratio)
        }
      }
    }
    v_liq / (1.0e-3 * vl)
  })
  let iso = @sorption.Isotherm::new(ps, ns)
  let bjh = @sorption.bjh_pore_distribution(
    iso,
    p_min=0.40,
    p_max=0.94,
    model=@sorption.HarkinsJura,
  )
  assert_true(approx(bjh.total_pore_volume_cm3_g, 0.45, 1.0e-10))
  let expected_area = 2000.0 * true_vp[2] / mid_rp[2] +
    2000.0 * true_vp[5] / mid_rp[5]
  assert_true(approx(bjh.total_pore_area_m2_g, expected_area, 1.0e-8))
  // Verify exact zero volume in all empty intervals and exact volume in intervals 2 & 5
  for k = 0; k < n - 1; k = k + 1 {
    let dd = 2.0 * (rps[k + 1] - rps[k])
    let recovered_vp = bjh.dv_dd_cm3_g_nm[k] * dd
    assert_true(approx(recovered_vp, true_vp[k], 1.0e-10))
  }
}

///|
test "Error handling on invalid isotherms and parameters" {
  // Mismatched array lengths
  let err1 : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new([0.1, 0.2], [1.0]),
  ) catch {
    e => Err(e)
  }
  assert_true(err1 is Err(@sorption.InvalidIsotherm(_)))

  // Out-of-range relative pressure
  let err2 : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new([0.1, 1.2], [1.0, 2.0]),
  ) catch {
    e => Err(e)
  }
  assert_true(err2 is Err(@sorption.InvalidIsotherm(_)))

  // Negative adsorbed quantity
  let err3 : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new([0.1, 0.2], [1.0, -0.5]),
  ) catch {
    e => Err(e)
  }
  assert_true(err3 is Err(@sorption.InvalidIsotherm(_)))

  // Invalid Custom adsorbate
  let err4 : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new(
      [0.1, 0.2],
      [1.0, 2.0],
      adsorbate=@sorption.Custom(-0.1, 34.68, 0.00885, 77.35),
    ),
  ) catch {
    e => Err(e)
  }
  assert_true(err4 is Err(@sorption.InvalidParameter(_)))

  // Invalid statistical thickness & Kelvin pressure bounds
  let err5 : Result[Double, @sorption.SorptionError] = Ok(
    @sorption.statistical_thickness_nm(1.0),
  ) catch {
    e => Err(e)
  }
  assert_true(err5 is Err(@sorption.InvalidParameter(_)))
  let err6 : Result[Double, @sorption.SorptionError] = Ok(
    @sorption.kelvin_radius_nm(0.0),
  ) catch {
    e => Err(e)
  }
  assert_true(err6 is Err(@sorption.InvalidParameter(_)))

  // Invalid fit range parameters
  let iso = @sorption.Isotherm::new([0.1, 0.2, 0.3], [1.0, 1.5, 2.0])
  let err7 : Result[@sorption.BetResult, @sorption.SorptionError] = Ok(
    @sorption.fit_bet(iso, p_min=0.30, p_max=0.10),
  ) catch {
    e => Err(e)
  }
  assert_true(err7 is Err(@sorption.InvalidParameter(_)))
  let err8 : Result[@sorption.DrResult, @sorption.SorptionError] = Ok(
    @sorption.fit_dubinin_radushkevich(iso, p_min=1.0e-5, p_max=0.05),
  ) catch {
    e => Err(e)
  }
  assert_true(err8 is Err(@sorption.FitFailed(_)))
}

///|
test "parse_isotherm_xy: CSV, TSV, whitespace, comments/headers, and cm3(STP)/g unit conversion" {
  let csv =
    #|# N2 physisorption isotherm at 77 K
    #|p/p0, quantity_mmol_g
    #|0.05, 1.25
    #|; ignored comment line
    #|0.15, 2.80
    #|0.30, 4.50
    #|0.80, 9.10
    #|
  let iso_csv = @sorption.parse_isotherm_xy(csv)
  assert_eq(iso_csv.length(), 4)
  assert_eq(iso_csv.adsorbate, @sorption.Nitrogen77K)
  assert_eq(iso_csv.branch, @sorption.Adsorption)
  assert_true(approx(iso_csv.rel_pressure[0], 0.05, 1.0e-12))
  assert_true(approx(iso_csv.quantity_mmol_g[0], 1.25, 1.0e-12))
  assert_true(approx(iso_csv.rel_pressure[3], 0.80, 1.0e-12))
  assert_true(approx(iso_csv.quantity_mmol_g[3], 9.10, 1.0e-12))

  // TSV / whitespace with cm^3(STP)/g conversion and Argon 87 K adsorbate
  let tsv =
    #|! Argon 87 K isotherm
    #|// RelativePressure   Adsorbed_cm3_STP_g
    #|0.10	22.414
    #|0.50    112.07
    #|0.90;   224.14
  let iso_stp = @sorption.parse_isotherm_xy(
    tsv,
    adsorbate=@sorption.Argon87K,
    is_cm3_stp_g=true,
  )
  assert_eq(iso_stp.length(), 3)
  assert_eq(iso_stp.adsorbate, @sorption.Argon87K)
  assert_true(approx(iso_stp.quantity_mmol_g[0], 1.0, 1.0e-12))
  assert_true(approx(iso_stp.quantity_mmol_g[1], 5.0, 1.0e-12))
  assert_true(approx(iso_stp.quantity_mmol_g[2], 10.0, 1.0e-12))

  // Insufficient numeric rows raises InvalidIsotherm
  let err_empty : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.parse_isotherm_xy("# header only\np/p0, q\n0.10, 1.0\n"),
  ) catch {
    e => Err(e)
  }
  assert_true(err_empty is Err(@sorption.InvalidIsotherm(_)))
}

///|
test "Exact Freundlich isotherm parameter recovery (K_F and 1/n_F)" {
  let kf_true = 14.5
  let n_inv_true = 0.42
  let ps : Array[Double] = [
    0.01, 0.02, 0.05, 0.10, 0.18, 0.28, 0.40, 0.55, 0.70, 0.80,
  ]
  let ns = Array::makei(ps.length(), fn(i) {
    kf_true * @math.pow(ps[i], n_inv_true)
  })
  let iso = @sorption.Isotherm::new(ps, ns)
  let res = @sorption.fit_freundlich(iso, p_min=0.01, p_max=0.80)
  assert_true(approx(res.k_f, kf_true, 1.0e-9))
  assert_true(approx(res.n_inv, n_inv_true, 1.0e-10))
  assert_true(res.r_squared > 0.999999999999)

  // Invalid pressure bounds raise InvalidParameter
  let err_bounds : Result[@sorption.FreundlichResult, @sorption.SorptionError] = Ok(
    @sorption.fit_freundlich(iso, p_min=0.80, p_max=0.10),
  ) catch {
    e => Err(e)
  }
  assert_true(err_bounds is Err(@sorption.InvalidParameter(_)))
}

///|
test "Exact Sips (Langmuir-Freundlich) nonlinear parameter recovery for heterogeneous and cooperative isotherms" {
  let ps : Array[Double] = [
    0.002, 0.005, 0.01, 0.02, 0.04, 0.07, 0.12, 0.20, 0.30, 0.45, 0.60, 0.75, 0.88,
  ]

  // Case 1: Heterogeneous surface (n_s < 1, typical MOF / activated carbon)
  let qmax1 = 12.5
  let ks1 = 18.0
  let ns1 = 0.65
  let qs1 = Array::makei(ps.length(), fn(i) {
    let t = @math.pow(ks1 * ps[i], ns1)
    qmax1 * t / (1.0 + t)
  })
  let iso1 = @sorption.Isotherm::new(ps, qs1)
  let fit1 = @sorption.fit_sips(iso1, p_min=0.001, p_max=0.90)
  assert_true(fit1.converged)
  assert_true(rel_approx(fit1.q_max_mmol_g, qmax1, 1.0e-6))
  assert_true(rel_approx(fit1.k_s, ks1, 1.0e-6))
  assert_true(rel_approx(fit1.n_s, ns1, 1.0e-6))
  assert_true(fit1.r_squared > 0.999999999)

  // Case 2: Cooperative adsorption (n_s > 1, S-shaped isotherm)
  let qmax2 = 8.4
  let ks2 = 4.5
  let ns2 = 1.75
  let qs2 = Array::makei(ps.length(), fn(i) {
    let t = @math.pow(ks2 * ps[i], ns2)
    qmax2 * t / (1.0 + t)
  })
  let iso2 = @sorption.Isotherm::new(ps, qs2)
  let fit2 = @sorption.fit_sips(iso2, p_min=0.001, p_max=0.90)
  assert_true(fit2.converged)
  assert_true(rel_approx(fit2.q_max_mmol_g, qmax2, 1.0e-6))
  assert_true(rel_approx(fit2.k_s, ks2, 1.0e-6))
  assert_true(rel_approx(fit2.n_s, ns2, 1.0e-6))
  assert_true(fit2.r_squared > 0.999999999)

  // Error handling: fewer than 3 points in range raises FitFailed
  let tiny = @sorption.Isotherm::new([0.1, 0.2], [1.0, 2.0])
  let err_sips : Result[@sorption.SipsResult, @sorption.SorptionError] = Ok(
    @sorption.fit_sips(tiny),
  ) catch {
    e => Err(e)
  }
  assert_true(err_sips is Err(@sorption.FitFailed(_)))
}

///|
test "Isotherm::new rejects mixed adsorption+desorption hysteresis loops and split_isotherm_branches separates them" {
  // Full Type-IV hysteresis loop: adsorption up to p/p0 = 0.95, desorption back to 0.10
  let p_loop : Array[Double] = [
    0.10, 0.30, 0.50, 0.70, 0.85, 0.95, 0.85, 0.70, 0.50, 0.30, 0.10,
  ]
  let q_loop : Array[Double] = [
    2.0, 3.5, 5.0, 8.0, 14.0, 18.0, 16.5, 13.0, 6.2, 3.6, 2.0,
  ]

  // Passing mixed loop directly to Isotherm::new MUST raise InvalidIsotherm
  let err_mixed : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new(p_loop, q_loop),
  ) catch {
    e => Err(e)
  }
  assert_true(err_mixed is Err(@sorption.InvalidIsotherm(_)))

  // Explicit branch mismatch also raises InvalidIsotherm
  let err_ads_mismatch : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new(
      [0.95, 0.70, 0.40],
      [18.0, 13.0, 5.0],
      branch=@sorption.Adsorption,
    ),
  ) catch {
    e => Err(e)
  }
  assert_true(err_ads_mismatch is Err(@sorption.InvalidIsotherm(_)))

  let err_des_mismatch : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new(
      [0.10, 0.40, 0.95],
      [2.0, 5.0, 18.0],
      branch=@sorption.Desorption,
    ),
  ) catch {
    e => Err(e)
  }
  assert_true(err_des_mismatch is Err(@sorption.InvalidIsotherm(_)))

  // Mixed loop in parse_isotherm_xy also raises InvalidIsotherm
  let loop_csv =
    #|p/p0, q
    #|0.10, 2.0
    #|0.50, 5.0
    #|0.95, 18.0
    #|0.50, 6.2
    #|0.10, 2.0
    #|
  let err_csv : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.parse_isotherm_xy(loop_csv),
  ) catch {
    e => Err(e)
  }
  assert_true(err_csv is Err(@sorption.InvalidIsotherm(_)))

  // split_isotherm_branches cleanly separates adsorption and desorption branches
  let (ads, des) = @sorption.split_isotherm_branches(p_loop, q_loop)
  assert_eq(ads.branch, @sorption.Adsorption)
  assert_eq(des.branch, @sorption.Desorption)
  assert_eq(ads.length(), 6)
  assert_eq(des.length(), 6)
  // Both branches are normalized ascending in p/p0 and preserve hysteresis loop gap at p/p0 = 0.70
  assert_true(approx(ads.rel_pressure[0], 0.10, 1.0e-12))
  assert_true(approx(ads.rel_pressure[5], 0.95, 1.0e-12))
  assert_true(approx(des.rel_pressure[0], 0.10, 1.0e-12))
  assert_true(approx(des.rel_pressure[5], 0.95, 1.0e-12))
  // At p/p0 = 0.70 (index 3), desorption uptake (13.0) > adsorption uptake (8.0)
  assert_true(approx(ads.quantity_mmol_g[3], 8.0, 1.0e-12))
  assert_true(approx(des.quantity_mmol_g[3], 13.0, 1.0e-12))
  assert_true(des.quantity_mmol_g[3] > ads.quantity_mmol_g[3])

  // Duplicated peak point splits cleanly without duplicating the peak in either branch
  let p_dup : Array[Double] = [0.10, 0.50, 0.95, 0.95, 0.50, 0.10]
  let q_dup : Array[Double] = [2.0, 5.0, 18.0, 17.9, 6.2, 2.0]
  let (ads_d, des_d) = @sorption.split_isotherm_branches(p_dup, q_dup)
  assert_eq(ads_d.length(), 3)
  assert_eq(des_d.length(), 3)
  assert_true(approx(ads_d.quantity_mmol_g[2], 18.0, 1.0e-12))
  assert_true(approx(des_d.quantity_mmol_g[2], 17.9, 1.0e-12))
}

///|
test "BET Rouquerol O(n^2) exact equivalence on 200-point isotherm and perturbed non-ideal isotherm" {
  // 1. 200-point exact synthetic BET isotherm (S_BET = 400 m^2/g, C = 120)
  let s_true = 400.0
  let c_true = 120.0
  let sigma_n2 = @sorption.Nitrogen77K.cross_section_nm2()
  let nm_true = s_true / (1.0e-3 * @sorption.AVOGADRO * sigma_n2 * 1.0e-18)
  let ps200 : Array[Double] = Array(capacity=200)
  let ns200 : Array[Double] = Array(capacity=200)
  for i = 0; i < 200; i = i + 1 {
    let x = 0.005 + (0.40 - 0.005) * i.to_double() / 199.0
    let n = nm_true * c_true * x / ((1.0 - x) * (1.0 + (c_true - 1.0) * x))
    ps200.push(x)
    ns200.push(n)
  }
  let iso200 = @sorption.Isotherm::new(ps200, ns200)
  let res200 = @sorption.fit_bet(iso200, auto_rouquerol=true)
  assert_true(res200.rouquerol_passed)
  assert_true(rel_approx(res200.surface_area_m2_g, s_true, 1.0e-11))
  assert_true(rel_approx(res200.monolayer_mmol_g, nm_true, 1.0e-11))
  assert_true(rel_approx(res200.c_constant, c_true, 1.0e-11))
  assert_true(approx(res200.r_squared, 1.0, 1.0e-11))
  assert_true(approx(res200.p_min, ps200[0], 1.0e-12))
  assert_true(res200.p_max <= 0.30 + 1.0e-12 && res200.p_max > 0.295)

  // 2. Non-ideal perturbed 60-point isotherm: cross-check against brute-force O(n^3) reference
  let n_ref = 60
  let ps_ref : Array[Double] = Array(capacity=n_ref)
  let ns_ref : Array[Double] = Array(capacity=n_ref)
  for i = 0; i < n_ref; i = i + 1 {
    let x = 0.005 + (0.38 - 0.005) * i.to_double() / (n_ref - 1).to_double()
    // Realistic Type-II + slight micropore curvature & smooth perturbation
    let n_bet = nm_true * c_true * x / ((1.0 - x) * (1.0 + (c_true - 1.0) * x))
    let perturb = 1.0 + 0.015 * x * x - 0.002 * @math.sin(20.0 * x)
    ps_ref.push(x)
    ns_ref.push(n_bet * perturb)
  }
  let iso_ref = @sorption.Isotherm::new(ps_ref, ns_ref)
  let fast_res = @sorption.fit_bet(iso_ref, auto_rouquerol=true)

  // Independent brute-force O(n^3) reference scan over (start, end)
  let mut bf_best_score = -1.0e300
  let mut bf_s_bet = 0.0
  let mut bf_c = 0.0
  let mut bf_r2 = 0.0
  let mut bf_pmin = 0.0
  let mut bf_pmax = 0.0
  for s = 0; s < n_ref; s = s + 1 {
    if ps_ref[s] > 0.30 {
      break
    }
    for e = s + 3; e < n_ref; e = e + 1 {
      if ps_ref[e] > 0.30 + 1.0e-12 {
        break
      }
      // Criterion 2
      let mut ok2 = true
      for k = s; k < e; k = k + 1 {
        if !(ns_ref[k + 1] * (1.0 - ps_ref[k + 1]) >
          ns_ref[k] * (1.0 - ps_ref[k])) {
          ok2 = false
          break
        }
      }
      if !ok2 {
        continue
      }
      let cnt = e - s + 1
      let cntf = cnt.to_double()
      let mut sx = 0.0
      let mut sy = 0.0
      for k = s; k <= e; k = k + 1 {
        let x = ps_ref[k]
        sx += x
        sy += x / (ns_ref[k] * (1.0 - x))
      }
      let mx = sx / cntf
      let my = sy / cntf
      let mut sxx = 0.0
      let mut sxy = 0.0
      let mut syy = 0.0
      for k = s; k <= e; k = k + 1 {
        let x = ps_ref[k]
        let y = x / (ns_ref[k] * (1.0 - x))
        let dx = x - mx
        let dy = y - my
        sxx += dx * dx
        sxy += dx * dy
        syy += dy * dy
      }
      if sxx <= 1.0e-30 {
        continue
      }
      let slope = sxy / sxx
      let intercept = my - slope * mx
      let denom = intercept + slope
      if denom.abs() <= 1.0e-30 || intercept.abs() <= 1.0e-30 {
        continue
      }
      let nm = 1.0 / denom
      let c_val = 1.0 + slope / intercept
      if !(c_val > 0.0 && nm > 0.0) {
        continue
      }
      let mut ss_res = 0.0
      for k = s; k <= e; k = k + 1 {
        let x = ps_ref[k]
        let y = x / (ns_ref[k] * (1.0 - x))
        let r = y - (intercept + slope * x)
        ss_res += r * r
      }
      let r2_raw = if syy <= 1.0e-30 { 1.0 } else { 1.0 - ss_res / syy }
      let r2 = if r2_raw > 1.0 { 1.0 } else { r2_raw }
      // Criterion 3
      let mut found_p = false
      let mut p_nm = 0.0
      for k = s; k < e; k = k + 1 {
        let n0 = ns_ref[k]
        let n1 = ns_ref[k + 1]
        if (n0 <= nm && nm <= n1) || (n1 <= nm && nm <= n0) {
          p_nm = ps_ref[k] + (nm - n0) / (n1 - n0) * (ps_ref[k + 1] - ps_ref[k])
          found_p = true
          break
        }
      }
      if !found_p ||
        p_nm < ps_ref[s] - 1.0e-12 ||
        p_nm > ps_ref[e] + 1.0e-12 ||
        p_nm <= 0.0 {
        continue
      }
      // Criterion 4
      let p_calc = 1.0 / (c_val.sqrt() + 1.0)
      let eps4 = (p_calc - p_nm).abs() / p_nm
      if eps4 > 0.20 {
        continue
      }
      let score = r2 - 0.02 * eps4 + 1.0e-5 * cntf
      if score > bf_best_score {
        bf_best_score = score
        bf_s_bet = nm * 1.0e-3 * @sorption.AVOGADRO * (sigma_n2 * 1.0e-18)
        bf_c = c_val
        bf_r2 = r2
        bf_pmin = ps_ref[s]
        bf_pmax = ps_ref[e]
      }
    }
  }
  assert_true(fast_res.rouquerol_passed)
  assert_true(approx(fast_res.p_min, bf_pmin, 1.0e-15))
  assert_true(approx(fast_res.p_max, bf_pmax, 1.0e-15))
  assert_true(rel_approx(fast_res.surface_area_m2_g, bf_s_bet, 1.0e-11))
  assert_true(rel_approx(fast_res.c_constant, bf_c, 1.0e-11))
  assert_true(approx(fast_res.r_squared, bf_r2, 1.0e-11))
}

///|
test "BJH O(n) 200-point desorption isotherm: exact cumulative volume, surface area, peak radius, and O(n^2) equivalence" {
  let d0 = 8.0
  let r0 = 0.5 * d0
  let sigma_d = 0.6
  let v_total_true = 0.45
  let n_bins = 1000
  let d_min_bin = 3.0
  let d_max_bin = 16.0
  let dd_bin = (d_max_bin - d_min_bin) / n_bins.to_double()
  let bin_r : Array[Double] = Array(capacity=n_bins)
  let bin_v_raw : Array[Double] = Array(capacity=n_bins)
  let mut sum_w = 0.0
  for b = 0; b < n_bins; b = b + 1 {
    let d = d_min_bin + (b.to_double() + 0.5) * dd_bin
    let z = (d - d0) / sigma_d
    let w = @math.exp(-0.5 * z * z)
    bin_r.push(0.5 * d)
    bin_v_raw.push(w)
    sum_w += w
  }
  let bin_v = Array::makei(n_bins, fn(b) { bin_v_raw[b] * v_total_true / sum_w })
  let mut true_area = 0.0
  for b = 0; b < n_bins; b = b + 1 {
    true_area += 2000.0 * bin_v[b] / bin_r[b]
  }

  let n_p = 200
  let ps_desc : Array[Double] = Array(capacity=n_p)
  let ns_desc : Array[Double] = Array(capacity=n_p)
  let vl = @sorption.Nitrogen77K.liquid_molar_vol_cm3_mol()
  for i = 0; i < n_p; i = i + 1 {
    let x = 0.97 - (0.97 - 0.35) * i.to_double() / (n_p - 1).to_double()
    let rk = @sorption.kelvin_radius_nm(x)
    let t = @sorption.statistical_thickness_nm(x, model=@sorption.HarkinsJura)
    let rp_crit = rk + t
    let mut v_liq = 0.0
    for b = 0; b < n_bins; b = b + 1 {
      let r = bin_r[b]
      if r <= rp_crit {
        v_liq += bin_v[b]
      } else {
        let core_ratio = (r - t) / r
        v_liq += bin_v[b] * (1.0 - core_ratio * core_ratio)
      }
    }
    ps_desc.push(x)
    ns_desc.push(v_liq / (1.0e-3 * vl))
  }
  let iso = @sorption.Isotherm::new(
    ps_desc,
    ns_desc,
    branch=@sorption.Desorption,
  )
  let bjh = @sorption.bjh_pore_distribution(
    iso,
    p_min=0.35,
    p_max=0.97,
    model=@sorption.HarkinsJura,
  )
  let m = bjh.pore_diameter_nm.length()
  assert_eq(m, n_p - 1)
  assert_true(rel_approx(bjh.total_pore_volume_cm3_g, v_total_true, 0.01))
  assert_true(
    approx(
      bjh.cumulative_volume_cm3_g[m - 1],
      bjh.total_pore_volume_cm3_g,
      1.0e-12,
    ),
  )
  assert_true(rel_approx(bjh.total_pore_area_m2_g, true_area, 0.01))

  // Peak pore radius recovery
  let mut best_k = 0
  for k = 1; k < m; k = k + 1 {
    if bjh.dv_dd_cm3_g_nm[k] > bjh.dv_dd_cm3_g_nm[best_k] {
      best_k = k
    }
  }
  let peak_r = 0.5 * bjh.pore_diameter_nm[best_k]
  assert_true((peak_r - r0).abs() < 0.15)

  // Cross-check against explicit naive O(n^2) film-thinning summation to < 1e-12
  let rk_arr = Array::makei(n_p, i => @sorption.kelvin_radius_nm(ps_desc[i]))
  let t_arr = Array::makei(n_p, i => {
    @sorption.statistical_thickness_nm(ps_desc[i], model=@sorption.HarkinsJura)
  })
  let rp_arr = Array::makei(n_p, i => rk_arr[i] + t_arr[i])
  let v_arr = Array::makei(n_p, i => ns_desc[i] * 1.0e-3 * vl)
  let emp_rp : Array[Double] = []
  let emp_ap : Array[Double] = []
  let mut ref_vol = 0.0
  let mut ref_area = 0.0
  for i = 1; i < n_p; i = i + 1 {
    let dv = v_arr[i - 1] - v_arr[i]
    let dt = t_arr[i - 1] - t_arr[i]
    let t_bar = 0.5 * (t_arr[i - 1] + t_arr[i])
    let rk_bar = 0.5 * (rk_arr[i - 1] + rk_arr[i])
    let rp_bar = 0.5 * (rp_arr[i - 1] + rp_arr[i])
    let mut sum_c = 0.0
    for j = 0; j < emp_rp.length(); j = j + 1 {
      let c_ji = (emp_rp[j] - t_bar) / emp_rp[j]
      if c_ji > 0.0 {
        sum_c += c_ji * emp_ap[j]
      }
    }
    let v_thin = 1.0e-3 * dt * sum_c
    let q_ratio = rp_bar / (rk_bar + 0.5 * dt)
    let raw_vp = q_ratio * q_ratio * (dv - v_thin)
    let vp_i = if raw_vp > 0.0 { raw_vp } else { 0.0 }
    let ap_i = if rp_bar > 0.0 { 2000.0 * vp_i / rp_bar } else { 0.0 }
    emp_rp.push(rp_bar)
    emp_ap.push(ap_i)
    ref_vol += vp_i
    ref_area += ap_i
  }
  assert_true(approx(bjh.total_pore_volume_cm3_g, ref_vol, 1.0e-12))
  assert_true(approx(bjh.total_pore_area_m2_g, ref_area, 1.0e-11))
  assert_true(
    approx(bjh.mean_pore_diameter_nm, 4000.0 * ref_vol / ref_area, 1.0e-12),
  )
}

///|
test "P2-3: Isotherm::new tolerates small pressure transducer jitter (1e-5) while rejecting hysteresis loops" {
  // 1e-5 transducer jitter within default monotonic_tol = 1e-4 succeeds for both auto and explicit branch
  let p_jitter : Array[Double] = [
    0.05, 0.10, 0.15, 0.14999, 0.25, 0.40, 0.60, 0.80,
  ]
  let q_jitter : Array[Double] = [1.2, 2.0, 2.7, 2.71, 3.8, 5.2, 7.5, 11.0]
  let iso_auto = @sorption.Isotherm::new(p_jitter, q_jitter)
  assert_eq(iso_auto.branch, @sorption.Adsorption)
  assert_eq(iso_auto.length(), 8)
  let iso_explicit = @sorption.Isotherm::new(
    p_jitter,
    q_jitter,
    branch=@sorption.Adsorption,
  )
  assert_eq(iso_explicit.branch, @sorption.Adsorption)

  // Setting tighter monotonic_tol=1e-6 rejects the 1e-5 reversal cleanly
  let tight_err : Result[@sorption.Isotherm, @sorption.SorptionError] = Ok(
    @sorption.Isotherm::new(p_jitter, q_jitter, monotonic_tol=1.0e-6),
  ) catch {
    e => Err(e)
  }
  assert_true(tight_err is Err(@sorption.InvalidIsotherm(_)))
}
