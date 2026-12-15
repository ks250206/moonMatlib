///|
fn xafs_approx(a : Double, b : Double, tol : Double) -> Bool {
  (a - b).abs() <= tol
}

///|
test "Athena XAFS normalization, E0 detection, and XANES Linear Combination Fitting" {
  // 1. Synthetic Fe K-edge spectrum (E0 = 7112.0 eV, edge step = 1.25) + linear pre-edge + post-edge slope
  let e0_true = 7112.0
  let step_true = 1.25
  let energy : Array[Double] = []
  let mu : Array[Double] = []
  let shells = [
    @xafs.ExafsShell::new("Fe-O", "O", 6.0, 1.98, sigma2=0.0055, s02=0.85),
  ]
  for i = 0; i <= 260; i = i + 1 {
    let e = 6960.0 + i.to_double() * 2.5
    energy.push(e)
    let rel = e - e0_true
    let pre = 0.42 - 0.0005 * rel
    // Arctangent edge jump + white-line Lorentzian + EXAFS oscillations
    let jump = 0.5 + @math.atan(rel / 2.2) / @math.PI
    let white_line = 0.35 / (1.0 + (rel - 6.0) / 3.5 * ((rel - 6.0) / 3.5))
    let post_slope = if rel > 0.0 { -0.0003 * rel } else { 0.0 }
    let chi_val = if rel > 8.0 {
      let k = (@xafs.E_TO_K2_CONST * rel).sqrt()
      @xafs.simulate_exafs_k([k], shells)[0]
    } else {
      0.0
    }
    mu.push(pre + step_true * (jump + white_line + chi_val) + post_slope)
  }
  let spec = @xafs.XafsSpectrum::new(energy, mu)
  let e0_est = @xafs.find_e0(spec)
  assert_true(xafs_approx(e0_est, e0_true, 3.0))

  let norm = @xafs.normalize_xafs(
    spec,
    e0=Some(e0_true),
    pre_range=(-140.0, -35.0),
    norm_range=(60.0, 420.0),
    norm_order=1,
  )
  assert_true(xafs_approx(norm.edge_step, step_true, 0.05))
  // Normalized spectrum should be ~0 well below E0 and ~1 well above E0
  assert_true(xafs_approx(norm.flat[5], 0.0, 0.02))
  assert_true(xafs_approx(norm.flat[norm.flat.length() - 10], 1.0, 0.08))

  // 2. XANES Linear Combination Fitting: 65% Fe2+ + 35% Fe3+
  let xe : Array[Double] = Array::makei(121, fn(i) {
    7100.0 + i.to_double() * 0.5
  })
  let mk_xanes = fn(
    edge_e : Double,
    wl_pos : Double,
    wl_h : Double,
  ) -> Array[Double] {
    Array::makei(xe.length(), fn(i) {
      let rel = xe[i] - edge_e
      let step = 0.5 + @math.atan(rel / 1.8) / @math.PI
      let wl = wl_h / (1.0 + (xe[i] - wl_pos) / 2.6 * ((xe[i] - wl_pos) / 2.6))
      step + wl
    })
  }
  let std_fe2 = @xafs.XanesStandard::new(
    "Fe2+",
    xe,
    mk_xanes(7120.0, 7125.5, 0.55),
  )
  let std_fe3 = @xafs.XanesStandard::new(
    "Fe3+",
    xe,
    mk_xanes(7124.5, 7131.0, 0.85),
  )
  let mix_y = Array::makei(xe.length(), fn(i) {
    0.65 * std_fe2.norm_mu[i] + 0.35 * std_fe3.norm_mu[i]
  })
  let lcf = @xafs.fit_xanes_lcf(xe, mix_y, [std_fe2, std_fe3])
  assert_true(lcf.converged)
  assert_true(xafs_approx(lcf.weights[0], 0.65, 1.0e-4))
  assert_true(xafs_approx(lcf.weights[1], 0.35, 1.0e-4))
  assert_true(lcf.r_factor < 1.0e-8)
}

///|
test "EXAFS spline extraction, Fourier transform, and Artemis k-space / R-space shell fitting" {
  // Two-shell Fe oxide model: 6 O at 1.98 A + 4 Fe at 2.96 A, delta_E0 = +2.5 eV
  let true_shells = [
    @xafs.ExafsShell::new(
      "Fe-O",
      "O",
      6.0,
      1.98,
      sigma2=0.0055,
      s02=0.85,
      delta_e0=2.5,
    ),
    @xafs.ExafsShell::new(
      "Fe-Fe",
      "Fe",
      4.0,
      2.96,
      sigma2=0.0075,
      s02=0.85,
      delta_e0=2.5,
    ),
  ]
  let k_grid : Array[Double] = Array::makei(281, fn(i) { i.to_double() * 0.05 })
  let chi_true = @xafs.simulate_exafs_k(k_grid, true_shells)

  // 1. Forward Fourier transform resolves two distinct R-space peaks
  let ft = @xafs.forward_ft_exafs(
    k_grid,
    chi_true,
    k_min=2.5,
    k_max=12.5,
    k_weight=2.0,
    window=@xafs.Hanning,
  )
  let mut max_r1 = 0.0
  let mut max_m1 = 0.0
  let mut max_r2 = 0.0
  let mut max_m2 = 0.0
  for i = 0; i < ft.r.length(); i = i + 1 {
    if ft.r[i] >= 1.1 && ft.r[i] <= 2.1 && ft.chir_mag[i] > max_m1 {
      max_m1 = ft.chir_mag[i]
      max_r1 = ft.r[i]
    }
    if ft.r[i] >= 2.2 && ft.r[i] <= 3.3 && ft.chir_mag[i] > max_m2 {
      max_m2 = ft.chir_mag[i]
      max_r2 = ft.r[i]
    }
  }
  // Phase-shifted R-space peaks appear ~0.3-0.4 A below true R (standard EXAFS physics!)
  assert_true(max_r1 > 1.3 && max_r1 < 1.9)
  assert_true(max_r2 > 2.3 && max_r2 < 2.9)

  // 2. k-space multi-shell fit from perturbed starting values
  let init_shells = [
    @xafs.ExafsShell::new(
      "Fe-O",
      "O",
      5.2,
      2.05,
      sigma2=0.008,
      s02=0.85,
      delta_e0=0.0,
    ),
    @xafs.ExafsShell::new(
      "Fe-Fe",
      "Fe",
      3.2,
      2.88,
      sigma2=0.010,
      s02=0.85,
      delta_e0=0.0,
    ),
  ]
  let fit_k = @xafs.fit_exafs_kspace(
    k_grid,
    chi_true,
    init_shells,
    k_min=2.5,
    k_max=12.5,
    k_weight=2.0,
  )
  assert_true(fit_k.converged)
  assert_true(fit_k.r_factor < 1.0e-5)
  assert_true(xafs_approx(fit_k.shells[0].coord_number, 6.0, 0.05))
  assert_true(xafs_approx(fit_k.shells[0].distance_r, 1.98, 0.005))
  assert_true(xafs_approx(fit_k.shells[0].sigma2, 0.0055, 0.0005))
  assert_true(xafs_approx(fit_k.shells[1].coord_number, 4.0, 0.08))
  assert_true(xafs_approx(fit_k.shells[1].distance_r, 2.96, 0.005))
  assert_true(xafs_approx(fit_k.shells[0].delta_e0, 2.5, 0.1))

  // 3. R-space multi-shell fit (Artemis real+imag R-space residuals)
  let fit_r = @xafs.fit_exafs_rspace(
    k_grid,
    chi_true,
    init_shells,
    k_min=2.5,
    k_max=12.5,
    r_min=1.1,
    r_max=3.2,
    k_weight=2.0,
  )
  assert_true(fit_r.r_factor < 1.0e-4)
  assert_true(xafs_approx(fit_r.shells[0].distance_r, 1.98, 0.01))
  assert_true(xafs_approx(fit_r.shells[1].distance_r, 2.96, 0.01))

  // 4. End-to-end AUTOBK spline extraction from full mu(E) spectrum
  let e_full : Array[Double] = []
  let mu_full : Array[Double] = []
  let e0 = 7112.0
  for i = 0; i <= 400; i = i + 1 {
    let e = 7000.0 + i.to_double() * 2.0
    e_full.push(e)
    let rel = e - e0
    let pre = 0.2 - 0.0002 * rel
    let step = if rel >= 0.0 {
      1.0 - 0.0004 * rel + 1.0e-7 * rel * rel
    } else {
      0.0
    }
    let chi = if rel > 10.0 {
      @xafs.simulate_exafs_k([(@xafs.E_TO_K2_CONST * rel).sqrt()], true_shells)[0]
    } else {
      0.0
    }
    mu_full.push(pre + step + (if rel > 0.0 { chi } else { 0.0 }))
  }
  let norm_full = @xafs.normalize_xafs(
    @xafs.XafsSpectrum::new(e_full, mu_full),
    e0=Some(e0),
    pre_range=(-100.0, -20.0),
    norm_range=(60.0, 550.0),
  )
  let exafs = @xafs.extract_exafs(norm_full, rbkg=1.0, k_step=0.05)
  assert_true(exafs.k.length() > 200)
  // Extracted chi(k) should closely track true EXAFS oscillations at k = 5..10 A^-1
  let mut max_amp = 0.0
  for i = 0; i < exafs.k.length(); i = i + 1 {
    if exafs.k[i] >= 4.0 && exafs.k[i] <= 10.0 {
      let a = exafs.chi[i].abs()
      if a > max_amp {
        max_amp = a
      }
    }
  }
  assert_true(max_amp > 0.015)

  // Verify true AUTOBK suppresses low-R (R < rbkg) Fourier power relative to the first-shell peak
  let ft_ext = @xafs.forward_ft_exafs(
    exafs.k,
    exafs.chi,
    k_min=2.5,
    k_max=11.5,
    k_weight=2.0,
    window=@xafs.Hanning,
  )
  let mut low_r_pow = 0.0
  let mut shell_r_pow = 0.0
  for i = 0; i < ft_ext.r.length(); i = i + 1 {
    let p = ft_ext.chir_mag[i] * ft_ext.chir_mag[i]
    if ft_ext.r[i] <= 0.9 {
      low_r_pow += p
    } else if ft_ext.r[i] >= 1.2 && ft_ext.r[i] <= 3.0 {
      shell_r_pow += p
    }
  }
  assert_true(shell_r_pow > 0.0)
  assert_true(low_r_pow < 0.05 * shell_r_pow)
}

///|
test "FEFF feffNNNN.dat parser and McKale/Teo-Lee element-dependent scattering tables" {
  // 1. Parse a realistic FEFF8/9 feff0001.dat snippet
  let feff_text =
    #| FeO rock-salt crystal FEFF8 calculation
    #| -----------------------------------------------------------------------
    #|  2   6.000   2.1600   2.3450  -1.2000 nleg, deg, reff, rnrmav(bohr), edge
    #|         x         y         z   pot at#
    #|    0.0000    0.0000    0.0000  0  26 Fe        absorbing atom
    #|    2.1600    0.0000    0.0000  1   8 O         backscattering atom
    #|    k   real[2*phc]   mag[feff]  phase[feff] red factor   lambda     real[p]@#
    #|  0.000  2.1000E+00  0.0000E+00  0.0000E+00  1.0000E+00  2.0000E+01  1.0000E+00
    #|  2.000  1.3000E+00  7.5000E-01 -1.0000E-01  9.6000E-01  8.5000E+00  2.1000E+00
    #|  4.000  5.5000E-01  7.2000E-01 -9.5000E-01  9.5000E-01  6.2000E+00  4.0500E+00
    #|  6.000 -1.5000E-01  4.1000E-01 -1.7500E+00  9.4000E-01  6.8000E+00  6.0200E+00
    #|  8.000 -8.0000E-01  2.2000E-01 -2.5000E+00  9.3000E-01  8.4000E+00  8.0100E+00
    #| 10.000 -1.4000E+00  1.2000E-01 -3.2000E+00  9.2000E-01  1.0500E+01  1.0000E+01
    #|
  let tbl = @xafs.parse_feff_dat(feff_text)
  assert_eq(tbl.k.length(), 6)
  assert_true(xafs_approx(tbl.degeneracy, 6.0, 1.0e-9))
  assert_true(xafs_approx(tbl.reff, 2.16, 1.0e-9))
  // Check exact FEFF convention: F_eff = mag[feff] * red_factor, phi = real[2*phc] + phase[feff]
  let (f4, phi4, lam4) = tbl.eval_at(4.0)
  assert_true(xafs_approx(f4, 0.72 * 0.95, 1.0e-9))
  assert_true(xafs_approx(phi4, 0.55 - 0.95, 1.0e-9))
  assert_true(xafs_approx(lam4, 6.2, 1.0e-9))
  // Build ExafsShell from FEFF table and verify simulation runs cleanly
  let sh = @xafs.ExafsShell::from_feff_table("Fe-O", "O", tbl, sigma2=0.006)
  assert_true(xafs_approx(sh.coord_number, 6.0, 1.0e-9))
  assert_true(xafs_approx(sh.distance_r, 2.16, 1.0e-9))
  let chi_feff = @xafs.simulate_exafs_k([3.0, 5.0, 7.0], [sh])
  assert_true(chi_feff[0].abs() > 0.001)

  // 2. McKale/Teo-Lee element-dependent scattering tables distinguish elements & absorbers
  let (f_c, p_c, _) = @xafs.mckale_scattering_amp_phase("Fe", "C", 5.0)
  let (f_o, p_o, _) = @xafs.mckale_scattering_amp_phase("Fe", "O", 5.0)
  let (f_cu_o, p_cu_o, _) = @xafs.mckale_scattering_amp_phase("Cu", "O", 5.0)
  assert_true(f_o > f_c)
  assert_true((p_o - p_c).abs() > 0.2)
  // Same scatterer O, different central absorber (Fe vs Cu) changes central-atom phase shift
  assert_true(xafs_approx(f_o, f_cu_o, 1.0e-12))
  assert_true((p_o - p_cu_o).abs() > 0.1)
  // Heavy 5d backscatterer (Pt) displays Ramsauer-Townsend dip near k = 6 and strong lobe at k = 12
  let (f_pt_3, _, _) = @xafs.mckale_scattering_amp_phase("Pt", "Pt", 3.0)
  let (f_pt_6, _, _) = @xafs.mckale_scattering_amp_phase("Pt", "Pt", 6.0)
  let (f_pt_12, _, _) = @xafs.mckale_scattering_amp_phase("Pt", "Pt", 12.0)
  assert_true(f_pt_6 < 0.4 * f_pt_3 && f_pt_6 < 0.3 * f_pt_12)
  // Unknown absorber symbol defaults to Fe (Z = 26) central-atom phase shift
  let (f_unk, p_unk, l_unk) = @xafs.mckale_scattering_amp_phase("p1", "O", 5.0)
  let (f_fe, p_fe, l_fe) = @xafs.mckale_scattering_amp_phase("Fe", "O", 5.0)
  assert_true(xafs_approx(f_unk, f_fe, 1.0e-12))
  assert_true(xafs_approx(p_unk, p_fe, 1.0e-12))
  assert_true(xafs_approx(l_unk, l_fe, 1.0e-12))
}

///|
test "EXAFS FT Parseval normalization, Kaiser-Bessel/Tukey/Sine windows, SavGol find_e0, and 3-component softmax LCF" {
  // 1. Modified Bessel I_0 accuracy check against NIST/Abramowitz-Stegun reference values
  assert_true(xafs_approx(@xafs.bessel_i0(0.0), 1.0, 1.0e-14))
  assert_true(xafs_approx(@xafs.bessel_i0(1.0), 1.2660658777520084, 1.0e-12))
  assert_true(xafs_approx(@xafs.bessel_i0(5.0), 27.239871823604442, 1.0e-10))

  // 2. Window distinctness: Tukey != Hanning, Sine honors dk, KaiserBessel uses I_0(pi*dk*sqrt(1-u^2))/I_0(pi*dk)
  let w_han_edge = @xafs.eval_ft_window(2.5, 2.5, 12.0, 1.0, @xafs.Hanning)
  let w_tuk_edge = @xafs.eval_ft_window(2.5, 2.5, 12.0, 1.0, @xafs.Tukey)
  assert_true(xafs_approx(w_han_edge, 0.5, 1.0e-12))
  assert_true(xafs_approx(w_tuk_edge, 0.0, 1.0e-12))
  let w_tuk_mid_taper = @xafs.eval_ft_window(3.0, 2.5, 12.0, 1.0, @xafs.Tukey)
  let w_han_mid_taper = @xafs.eval_ft_window(3.0, 2.5, 12.0, 1.0, @xafs.Hanning)
  assert_true(xafs_approx(w_tuk_mid_taper, 0.5, 1.0e-12))
  assert_true(xafs_approx(w_han_mid_taper, 1.0, 1.0e-12))
  // Sine window honors dk
  let w_sin_dk0 = @xafs.eval_ft_window(2.5, 2.5, 12.0, 0.0, @xafs.Sine)
  let w_sin_dk2 = @xafs.eval_ft_window(2.5, 2.5, 12.0, 2.0, @xafs.Sine)
  assert_true(xafs_approx(w_sin_dk0, 0.0, 1.0e-12))
  assert_true(w_sin_dk2 > 0.2)
  // Kaiser-Bessel matches exact I_0 formula
  let kb_val = @xafs.eval_ft_window(7.25, 2.5, 12.0, 2.0, @xafs.KaiserBessel)
  assert_true(xafs_approx(kb_val, 1.0, 1.0e-12))
  let kb_q = @xafs.eval_ft_window(4.875, 2.5, 12.0, 2.0, @xafs.KaiserBessel)
  let beta = 2.0 * @math.PI
  let expected_kb = @xafs.bessel_i0(beta * (1.0 - 0.25).sqrt()) /
    @xafs.bessel_i0(beta)
  assert_true(xafs_approx(kb_q, expected_kb, 1.0e-12))

  // 3. Parseval identity verifies exact Athena/Larch Delta_k / sqrt(pi) FT normalization:
  // For real chi(k): 2 * int_0^{inf} |chi_tilde(R)|^2 dR == int |W(k) k^w chi(k)|^2 dk
  let dk_grid = 0.05
  let kg = Array::makei(301, fn(i) { i.to_double() * dk_grid })
  let sh_p = [@xafs.ExafsShell::new("Fe-O", "O", 6.0, 1.98, sigma2=0.005)]
  let chi_p = @xafs.simulate_exafs_k(kg, sh_p)
  let dr = 0.02
  let ft_p = @xafs.forward_ft_exafs(
    kg,
    chi_p,
    k_min=3.0,
    k_max=12.0,
    dk=1.0,
    k_weight=2.0,
    window=@xafs.Hanning,
    r_max=15.0,
    r_step=dr,
  )
  let mut energy_k = 0.0
  for i = 0; i < kg.length(); i = i + 1 {
    let f = ft_p.k_window[i] * kg[i] * kg[i] * chi_p[i]
    energy_k += f * f * dk_grid
  }
  let mut energy_r = 0.0
  for j = 0; j < ft_p.r.length(); j = j + 1 {
    let w = if j == 0 { 0.5 } else { 1.0 }
    energy_r += 2.0 * w * ft_p.chir_mag[j] * ft_p.chir_mag[j] * dr
  }
  assert_true((energy_r - energy_k).abs() / energy_k < 0.01)

  // 4. 5-point Savitzky-Golay find_e0 handles non-uniform energy grid cleanly
  let e_nonunif : Array[Double] = []
  let mu_nonunif : Array[Double] = []
  let e0_target = 8979.0 // Cu K-edge
  let mut e_cur = 8940.0
  while e_cur <= 9030.0 {
    e_nonunif.push(e_cur)
    let rel = e_cur - e0_target
    mu_nonunif.push(0.5 + @math.atan(rel / 2.0) / @math.PI)
    e_cur += if rel.abs() < 15.0 { 0.5 } else { 2.5 }
  }
  let e0_found = @xafs.find_e0(@xafs.XafsSpectrum::new(e_nonunif, mu_nonunif))
  assert_true(xafs_approx(e0_found, e0_target, 0.51))

  // 5. F-30: Smooth softmax simplex XANES LCF with 3 standards (interior & boundary zero weights)
  let xe = Array::makei(121, fn(i) { 7100.0 + i.to_double() * 0.5 })
  let mk = fn(e_edge : Double, wl_p : Double, wl_h : Double) -> Array[Double] {
    Array::makei(xe.length(), fn(i) {
      let rel = xe[i] - e_edge
      0.5 +
      @math.atan(rel / 1.8) / @math.PI +
      wl_h / (1.0 + (xe[i] - wl_p) / 2.5 * ((xe[i] - wl_p) / 2.5))
    })
  }
  let s0 = @xafs.XanesStandard::new("Fe0", xe, mk(7112.0, 7118.0, 0.35))
  let s1 = @xafs.XanesStandard::new("Fe2+", xe, mk(7120.0, 7125.5, 0.55))
  let s2 = @xafs.XanesStandard::new("Fe3+", xe, mk(7125.0, 7131.5, 0.90))
  // Interior 3-component mixture: [0.50, 0.30, 0.20]
  let mix3 = Array::makei(xe.length(), fn(i) {
    0.50 * s0.norm_mu[i] + 0.30 * s1.norm_mu[i] + 0.20 * s2.norm_mu[i]
  })
  let lcf3 = @xafs.fit_xanes_lcf(xe, mix3, [s0, s1, s2])
  assert_true(lcf3.converged)
  assert_true(xafs_approx(lcf3.weights[0], 0.50, 1.0e-4))
  assert_true(xafs_approx(lcf3.weights[1], 0.30, 1.0e-4))
  assert_true(xafs_approx(lcf3.weights[2], 0.20, 1.0e-4))
  assert_true(
    xafs_approx(
      lcf3.weights[0] + lcf3.weights[1] + lcf3.weights[2],
      1.0,
      1.0e-12,
    ),
  )
  // Boundary case where last component has weight 0.0: [0.60, 0.40, 0.00]
  let mix_bnd = Array::makei(xe.length(), fn(i) {
    0.60 * s0.norm_mu[i] + 0.40 * s1.norm_mu[i]
  })
  let lcf_bnd = @xafs.fit_xanes_lcf(xe, mix_bnd, [s0, s1, s2])
  assert_true(xafs_approx(lcf_bnd.weights[0], 0.60, 1.0e-3))
  assert_true(xafs_approx(lcf_bnd.weights[1], 0.40, 1.0e-3))
  assert_true(lcf_bnd.weights[2] >= 0.0 && lcf_bnd.weights[2] < 1.0e-3)
  assert_true(
    xafs_approx(
      lcf_bnd.weights[0] + lcf_bnd.weights[1] + lcf_bnd.weights[2],
      1.0,
      1.0e-12,
    ),
  )
}

///|
test "EXAFS forward_ft_exafs CZT matches exact composite trapezoidal FT (< 1e-11)" {
  // Non-zero starting k0 = 1.5 and non-power-of-two r_step = 0.037 exercise full CZT + phase shift
  let nk = 120
  let dk = 0.1
  let k0 = 1.5
  let kg = Array::makei(nk, fn(i) { k0 + i.to_double() * dk })
  let sh = [@xafs.ExafsShell::new("Fe-O", "O", 6.0, 1.98, sigma2=0.005)]
  let chi = @xafs.simulate_exafs_k(kg, sh)
  let r_max = 5.0
  let r_step = 0.037
  let ft = @xafs.forward_ft_exafs(
    kg,
    chi,
    k_min=2.5,
    k_max=11.0,
    dk=1.0,
    k_weight=2.0,
    window=@xafs.Hanning,
    r_max~,
    r_step~,
  )
  let norm = 1.0 / @math.PI.sqrt()
  let mut max_err = 0.0
  for j = 0; j < ft.r.length(); j = j + 1 {
    let r = ft.r[j]
    let mut s_re = 0.0
    let mut s_im = 0.0
    for i = 0; i < nk - 1; i = i + 1 {
      let step_k = kg[i + 1] - kg[i]
      let f0 = ft.k_window[i] * kg[i] * kg[i] * chi[i]
      let f1 = ft.k_window[i + 1] * kg[i + 1] * kg[i + 1] * chi[i + 1]
      let p0 = 2.0 * kg[i] * r
      let p1 = 2.0 * kg[i + 1] * r
      s_re += 0.5 * (f0 * @math.cos(p0) + f1 * @math.cos(p1)) * step_k
      s_im += -0.5 * (f0 * @math.sin(p0) + f1 * @math.sin(p1)) * step_k
    }
    let err_re = (ft.chir_re[j] - s_re * norm).abs()
    let err_im = (ft.chir_im[j] - s_im * norm).abs()
    if err_re > max_err {
      max_err = err_re
    }
    if err_im > max_err {
      max_err = err_im
    }
  }
  assert_true(max_err < 1.0e-11)
}
