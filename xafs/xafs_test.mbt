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
}
