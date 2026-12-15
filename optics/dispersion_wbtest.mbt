///|
test "Kramers-Kronig O(n log n) FFT matches direct O(n^2) to < 1e-11 on n=128, 512, 513" {
  let cases : Array[(Int32, Double, Double)] = [
    (128, 0.0, 20.0),
    (128, 0.5, 20.5),
    (512, 0.0, 30.0),
    (513, 0.0, 30.0),
    (513, 0.25, 25.0),
  ]
  for c = 0; c < cases.length(); c = c + 1 {
    let (n, e_min, e_max) = cases[c]
    let xs = Array::make(n, 0.0)
    let gs = Array::make(n, 0.0)
    let step = (e_max - e_min) / (n - 1).to_double()
    for i = 0; i < n; i = i + 1 {
      let e = e_min + step * i.to_double()
      xs[i] = e
      let (_, e2a) = lorentz_oscillator_epsilon(e, 2.0, 5.0, 3.0, 0.4)
      let (_, e2b) = lorentz_oscillator_epsilon(e, 0.0, 3.5, 6.2, 0.7)
      gs[i] = e2a + e2b
    }
    assert_true(is_uniform_grid(xs))
    let direct = kramers_kronig_direct_asc(xs, gs, 2.0)
    let fast = kramers_kronig_fft_asc(xs, gs, 2.0)
    let mut max_diff = 0.0
    for i = 0; i < n; i = i + 1 {
      let d = (fast[i] - direct[i]).abs()
      if d > max_diff {
        max_diff = d
      }
    }
    assert_true(max_diff < 1.0e-11)
  }
}

///|
test "Cached TMM Redheffer & Parratt match simulate_tmm_single to < 1e-14" {
  let layers : Array[OpticalLayer] = [
    OpticalLayer::new("TiO2", 65.0, 2.35, k=0.01),
    OpticalLayer::new("Au_thin", 18.0, 0.22, k=3.2),
    OpticalLayer::new("SiO2", 110.0, 1.46),
  ]
  let wls = [400.0, 550.0, 632.8, 800.0]
  let angles = [0.0, 20.0, 45.0, 70.0]
  for a = 0; a < angles.length(); a = a + 1 {
    let ang = angles[a]
    let spec = simulate_tmm_spectrum(
      wls,
      ang,
      1.0,
      layers,
      3.88,
      substrate_k=0.02,
    )
    let cache = build_tmm_stack_cache(ang, 1.0, layers, 3.88, 0.02)
    let dq_re = FixedArray::make(layers.length(), 0.0)
    let dq_im = FixedArray::make(layers.length(), 0.0)
    for j = 0; j < layers.length(); j = j + 1 {
      dq_re.unsafe_set(j, layers[j].thickness_nm * cache.q_re.unsafe_get(j))
      dq_im.unsafe_set(j, layers[j].thickness_nm * cache.q_im.unsafe_get(j))
    }
    for i = 0; i < wls.length(); i = i + 1 {
      let single = simulate_tmm_single(
        wls[i],
        ang,
        1.0,
        layers,
        3.88,
        substrate_k=0.02,
      )
      assert_true((spec[i].r_s - single.r_s).abs() < 1.0e-14)
      assert_true((spec[i].r_p - single.r_p).abs() < 1.0e-14)
      assert_true((spec[i].t_s - single.t_s).abs() < 1.0e-14)
      assert_true((spec[i].t_p - single.t_p).abs() < 1.0e-14)
      assert_true((spec[i].psi_deg - single.psi_deg).abs() < 1.0e-12)
      assert_true((spec[i].delta_deg - single.delta_deg).abs() < 1.0e-12)
      let r_parratt = eval_r_unpol_cached(
        cache,
        dq_re,
        dq_im,
        4.0 * PI / wls[i],
      )
      assert_true((r_parratt - single.r_unpol).abs() < 1.0e-14)
    }
  }
}
