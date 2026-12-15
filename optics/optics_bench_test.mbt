///|
fn make_lorentz_grid(n : Int32) -> (Array[Double], Array[Double]) {
  let es = Array::make(n, 0.0)
  let eps2 = Array::make(n, 0.0)
  let e_min = 0.0
  let e_max = 30.0
  let step = (e_max - e_min) / (n - 1).to_double()
  for i = 0; i < n; i = i + 1 {
    let e = e_min + step * i.to_double()
    es[i] = e
    let (_, e2) = @optics.lorentz_oscillator_epsilon(e, 2.0, 5.0, 3.0, 0.4)
    eps2[i] = e2
  }
  (es, eps2)
}

///|
test "bench kramers_kronig_eps2_to_eps1 n=512" (b : @bench.T) {
  let (es, eps2) = make_lorentz_grid(512)
  b.bench(fn() {
    b.keep(
      @optics.kramers_kronig_eps2_to_eps1(es, eps2, eps_inf=2.0) catch {
        _ => abort("kk 512")
      },
    )
  })
}

///|
test "bench kramers_kronig_eps2_to_eps1 n=2048" (b : @bench.T) {
  let (es, eps2) = make_lorentz_grid(2048)
  b.bench(fn() {
    b.keep(
      @optics.kramers_kronig_eps2_to_eps1(es, eps2, eps_inf=2.0) catch {
        _ => abort("kk 2048")
      },
    )
  })
}

///|
test "bench simulate_tmm_spectrum 200wl 5-layer" (b : @bench.T) {
  let wavelengths = Array::makei(200, fn(i) {
    350.0 + 650.0 * i.to_double() / 199.0
  })
  let layers : Array[@optics.OpticalLayer] = [
    @optics.OpticalLayer::new("TiO2_1", 60.0, 2.35),
    @optics.OpticalLayer::new("SiO2_1", 95.0, 1.46),
    @optics.OpticalLayer::new("TiO2_2", 62.0, 2.35),
    @optics.OpticalLayer::new("SiO2_2", 92.0, 1.46),
    @optics.OpticalLayer::new("TiO2_3", 58.0, 2.35),
  ]
  b.bench(fn() {
    b.keep(
      @optics.simulate_tmm_spectrum(
        wavelengths,
        45.0,
        1.0,
        layers,
        3.88,
        substrate_k=0.02,
      ) catch {
        _ => abort("simulate_tmm_spectrum")
      },
    )
  })
}

///|
test "bench fit_tmm_thickness 100wl 1-layer SiO2/Si" (b : @bench.T) {
  let wavelengths = Array::makei(100, fn(i) {
    400.0 + 400.0 * i.to_double() / 99.0
  })
  let true_layers : Array[@optics.OpticalLayer] = [
    @optics.OpticalLayer::new("SiO2", 185.0, 1.46),
  ]
  let sim = @optics.simulate_tmm_spectrum(
    wavelengths,
    15.0,
    1.0,
    true_layers,
    3.88,
    substrate_k=0.02,
  )
  let r_obs = Array::makei(sim.length(), fn(i) { sim[i].r_unpol })
  let init_layers : Array[@optics.OpticalLayer] = [
    @optics.OpticalLayer::new("SiO2", 120.0, 1.46),
  ]
  b.bench(fn() {
    b.keep(
      @optics.fit_tmm_thickness(
        wavelengths,
        r_obs,
        15.0,
        1.0,
        init_layers,
        3.88,
        substrate_k=0.02,
      ) catch {
        _ => abort("fit_tmm_thickness 1-layer")
      },
    )
  })
}

///|
test "bench fit_tmm_thickness 100wl 2-layer TiO2/SiO2/Si" (b : @bench.T) {
  let wavelengths = Array::makei(100, fn(i) {
    400.0 + 400.0 * i.to_double() / 99.0
  })
  let true_layers : Array[@optics.OpticalLayer] = [
    @optics.OpticalLayer::new("TiO2", 75.0, 2.35),
    @optics.OpticalLayer::new("SiO2", 110.0, 1.46),
  ]
  let sim = @optics.simulate_tmm_spectrum(
    wavelengths,
    20.0,
    1.0,
    true_layers,
    3.88,
    substrate_k=0.02,
  )
  let r_obs = Array::makei(sim.length(), fn(i) { sim[i].r_unpol })
  let init_layers : Array[@optics.OpticalLayer] = [
    @optics.OpticalLayer::new("TiO2", 65.0, 2.35),
    @optics.OpticalLayer::new("SiO2", 95.0, 1.46),
  ]
  b.bench(fn() {
    b.keep(
      @optics.fit_tmm_thickness(
        wavelengths,
        r_obs,
        20.0,
        1.0,
        init_layers,
        3.88,
        substrate_k=0.02,
      ) catch {
        _ => abort("fit_tmm_thickness 2-layer")
      },
    )
  })
}
