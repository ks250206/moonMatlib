///|
test "EXAFS fits accept duplicate shell labels and wide fixed parameters" {
  let k_grid = Array::makei(281, fn(i) { i.to_double() * 0.05 })
  let shells = [
    @xafs.ExafsShell::new("Fe-O", "O", 3.0, 1.95, sigma2=0.004),
    @xafs.ExafsShell::new("Fe-O", "O", 3.0, 2.12, sigma2=0.005),
  ]
  let chi = @xafs.simulate_exafs_k(k_grid, shells)
  let rk = @xafs.fit_exafs_kspace(k_grid, chi, shells)
  assert_true(rk.r_factor < 1.0e-6)
  let rr = @xafs.fit_exafs_rspace(k_grid, chi, shells)
  assert_true(rr.r_factor < 1.0e-6)
  // Fixed N above 24 (FEFF multiple-scattering degeneracy) and fixed sigma2 below 5e-4.
  let ms = [
    @xafs.ExafsShell::new("Cu-Cu", "Cu", 12.0, 2.55, sigma2=0.008),
    @xafs.ExafsShell::new("Cu-MS", "Cu", 48.0, 3.83, sigma2=0.0003),
  ]
  let chi2 = @xafs.simulate_exafs_k(k_grid, ms)
  let fl = @xafs.ExafsFitFlags::default(
    refine_coord_number=false,
    refine_sigma2=false,
  )
  let r2 = @xafs.fit_exafs_kspace(k_grid, chi2, ms, flags=fl)
  assert_true(r2.r_factor < 1.0e-6)
}

///|
test "R-space fit reports FT and R-factor over the full r_max window" {
  let k_grid = Array::makei(341, fn(i) { i.to_double() * 0.05 })
  let obs = [
    @xafs.ExafsShell::new("A", "Cu", 12.0, 2.55, sigma2=0.008),
    @xafs.ExafsShell::new("B", "Cu", 24.0, 6.80, sigma2=0.010),
  ]
  let chi = @xafs.simulate_exafs_k(k_grid, obs)
  // Model lacks the 6.8 A shell: the misfit beyond 6 A must count in the R-factor.
  let init = [@xafs.ExafsShell::new("A", "Cu", 12.0, 2.55, sigma2=0.008)]
  let fl = @xafs.ExafsFitFlags::default(
    refine_coord_number=false,
    refine_distance_r=false,
    refine_sigma2=false,
    refine_delta_e0=false,
  )
  let r = @xafs.fit_exafs_rspace(
    k_grid,
    chi,
    init,
    k_min=3.0,
    k_max=16.0,
    r_min=1.0,
    r_max=7.5,
    flags=fl,
  )
  assert_true(r.ft_obs.r[r.ft_obs.r.length() - 1] >= 7.5)
  let fo = @xafs.forward_ft_exafs(k_grid, chi, k_min=3.0, k_max=16.0, r_max=7.5)
  let fc = @xafs.forward_ft_exafs(
    k_grid,
    r.chi_calc,
    k_min=3.0,
    k_max=16.0,
    r_max=7.5,
  )
  let mut sr = 0.0
  let mut so = 0.0
  for j = 0; j < fo.r.length(); j = j + 1 {
    if fo.r[j] >= 1.0 && fo.r[j] <= 7.5 {
      let dr = fo.chir_re[j] - fc.chir_re[j]
      let di = fo.chir_im[j] - fc.chir_im[j]
      sr += dr * dr + di * di
      so += fo.chir_re[j] * fo.chir_re[j] + fo.chir_im[j] * fo.chir_im[j]
    }
  }
  let expected = sr / so
  assert_true((r.r_factor - expected).abs() < 0.05 * expected)
}

///|
test "XANES LCF accepts standards with duplicate names" {
  let xe = Array::makei(61, fn(i) { 7100.0 + i.to_double() })
  let s1 = Array::makei(61, fn(i) {
    0.5 + @math.atan((xe[i] - 7120.0) / 2.0) / @math.PI
  })
  let s2 = Array::makei(61, fn(i) {
    0.5 + @math.atan((xe[i] - 7124.0) / 2.0) / @math.PI
  })
  let y = Array::makei(61, fn(i) { 0.4 * s1[i] + 0.6 * s2[i] })
  let r = @xafs.fit_xanes_lcf(
    xe,
    y,
    [
      @xafs.XanesStandard::new("ref", xe, s1),
      @xafs.XanesStandard::new("ref", xe, s2),
    ],
    constrain_sum_one=false,
  )
  assert_true((r.weights[0] - 0.4).abs() < 1.0e-4)
  assert_true((r.weights[1] - 0.6).abs() < 1.0e-4)
}
