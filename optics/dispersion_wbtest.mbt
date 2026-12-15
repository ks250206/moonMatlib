///|
test "Kramers-Kronig uniform-grid FFT path matches analytic two-Lorentz eps1 and descending order" {
  let cases : Array[(Int32, Double, Double, Double)] = [
    (512, 0.0, 30.0, 1.0e-2),
    (513, 0.0, 30.0, 1.0e-2),
    (513, 0.25, 30.25, 1.0e-2),
    (1025, 0.0, 30.0, 2.5e-3),
  ]
  for c = 0; c < cases.length(); c = c + 1 {
    let (n, e_min, e_max, tol) = cases[c]
    let xs = Array::make(n, 0.0)
    let gs = Array::make(n, 0.0)
    let exact = Array::make(n, 0.0)
    let step = (e_max - e_min) / (n - 1).to_double()
    for i = 0; i < n; i = i + 1 {
      let e = e_min + step * i.to_double()
      xs[i] = e
      let (e1a, e2a) = lorentz_oscillator_epsilon(e, 2.0, 5.0, 3.0, 0.4)
      let (e1b, e2b) = lorentz_oscillator_epsilon(e, 0.0, 3.5, 6.2, 0.7)
      exact[i] = e1a + e1b
      gs[i] = e2a + e2b
    }
    let eps1 = kramers_kronig_eps2_to_eps1(xs, gs, eps_inf=2.0)
    let mut max_interior_err = 0.0
    for i = 0; i < n; i = i + 1 {
      if xs[i] >= 1.0 && xs[i] <= 12.0 {
        let d = (eps1[i] - exact[i]).abs()
        if d > max_interior_err {
          max_interior_err = d
        }
      }
    }
    assert_true(max_interior_err < tol)

    // Descending input order produces reversed identical output
    let xs_desc = Array::makei(n, fn(i) { xs[n - 1 - i] })
    let gs_desc = Array::makei(n, fn(i) { gs[n - 1 - i] })
    let eps1_desc = kramers_kronig_eps2_to_eps1(xs_desc, gs_desc, eps_inf=2.0)
    for i = 0; i < n; i = i + 1 {
      assert_true((eps1_desc[i] - eps1[n - 1 - i]).abs() < 1.0e-12)
    }
  }

  // Non-finite eps_inf maps cleanly to InvalidParameter
  let mut caught_param = false
  try {
    let _ = kramers_kronig_eps2_to_eps1(
      [0.0, 1.0, 2.0],
      [0.0, 0.5, 0.0],
      eps_inf=0.0 / 0.0,
    )
  } catch {
    InvalidParameter(_) => caught_param = true
    _ => ()
  }
  assert_true(caught_param)

  // Negative energy grid maps NumericError cleanly to InvalidSpectrum
  let mut caught_spec = false
  try {
    let _ = kramers_kronig_eps2_to_eps1([-1.0, 0.0, 1.0], [0.0, 0.5, 0.0])
  } catch {
    InvalidSpectrum(_) => caught_spec = true
    _ => ()
  }
  assert_true(caught_spec)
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
