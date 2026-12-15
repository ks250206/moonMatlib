///|
fn make_bet_bench_isotherm(n_pts : Int32) -> @sorption.Isotherm {
  let s_true = 400.0
  let c_true = 120.0
  let sigma_n2 = @sorption.Nitrogen77K.cross_section_nm2()
  let nm_true = s_true / (1.0e-3 * @sorption.AVOGADRO * sigma_n2 * 1.0e-18)
  let ps : Array[Double] = Array(capacity=n_pts)
  let ns : Array[Double] = Array(capacity=n_pts)
  let p_lo = 0.005
  let p_hi = 0.40
  for i = 0; i < n_pts; i = i + 1 {
    let x = p_lo + (p_hi - p_lo) * i.to_double() / (n_pts - 1).to_double()
    let n = nm_true * c_true * x / ((1.0 - x) * (1.0 + (c_true - 1.0) * x))
    ps.push(x)
    ns.push(n)
  }
  @sorption.Isotherm::new(ps, ns) catch {
    _ => abort("make_bet_bench_isotherm")
  }
}

///|
fn make_bjh_bench_isotherm(n_pts : Int32) -> @sorption.Isotherm {
  let d0 = 8.0
  let sigma_d = 0.8
  let v_total_true = 0.45
  let n_bins = 200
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
    sum_w = sum_w + w
  }
  let bin_v = Array::makei(n_bins, fn(b) { bin_v_raw[b] * v_total_true / sum_w })
  let ps : Array[Double] = Array(capacity=n_pts)
  let ns : Array[Double] = Array(capacity=n_pts)
  let vl = @sorption.Nitrogen77K.liquid_molar_vol_cm3_mol()
  for i = 0; i < n_pts; i = i + 1 {
    let x = 0.98 - (0.98 - 0.35) * i.to_double() / (n_pts - 1).to_double()
    let rk = @sorption.kelvin_radius_nm(x) catch {
      _ => abort("kelvin_radius_nm")
    }
    let t = @sorption.statistical_thickness_nm(x, model=@sorption.HarkinsJura) catch {
      _ => abort("statistical_thickness_nm")
    }
    let rp_crit = rk + t
    let mut v_liq = 0.0
    for b = 0; b < n_bins; b = b + 1 {
      let r = bin_r[b]
      if r <= rp_crit {
        v_liq = v_liq + bin_v[b]
      } else {
        let core_ratio = (r - t) / r
        let film_frac = 1.0 - core_ratio * core_ratio
        v_liq = v_liq + bin_v[b] * film_frac
      }
    }
    ps.push(x)
    ns.push(v_liq / (1.0e-3 * vl))
  }
  @sorption.Isotherm::new(ps, ns, branch=@sorption.Desorption) catch {
    _ => abort("make_bjh_bench_isotherm")
  }
}

///|
test "bench: fit_bet rouquerol 200-pt" (b : @bench.T) {
  let iso = make_bet_bench_isotherm(200)
  b.bench(fn() {
    b.keep(
      @sorption.fit_bet(iso, auto_rouquerol=true) catch {
        _ => abort("bet")
      },
    )
  })
}

///|
test "bench: fit_bet rouquerol 400-pt" (b : @bench.T) {
  let iso = make_bet_bench_isotherm(400)
  b.bench(fn() {
    b.keep(
      @sorption.fit_bet(iso, auto_rouquerol=true) catch {
        _ => abort("bet")
      },
    )
  })
}

///|
test "bench: bjh_pore_distribution 200-pt" (b : @bench.T) {
  let iso = make_bjh_bench_isotherm(200)
  b.bench(fn() {
    b.keep(
      @sorption.bjh_pore_distribution(iso, p_min=0.35, p_max=0.98) catch {
        _ => abort("bjh")
      },
    )
  })
}

///|
test "bench: bjh_pore_distribution 500-pt" (b : @bench.T) {
  let iso = make_bjh_bench_isotherm(500)
  b.bench(fn() {
    b.keep(
      @sorption.bjh_pore_distribution(iso, p_min=0.35, p_max=0.98) catch {
        _ => abort("bjh")
      },
    )
  })
}
