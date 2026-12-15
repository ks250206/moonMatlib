///|
fn make_bench_composition_features(n : Int32) -> Array[Array[Double]] {
  let endmembers_a = [
    @composition.Composition::parse("LaMnO3") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("BaTiO3") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("LiFePO4") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("AlCoCrFeNi") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("Li1.5Al0.5Ge1.5(PO4)3") catch {
      _ => abort("parse")
    },
  ]
  let endmembers_b = [
    @composition.Composition::parse("SrMnO3") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("SrZrO3") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("LiMnPO4") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("TiVNbMoTa") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("Na3Zr2Si2PO12") catch {
      _ => abort("parse")
    },
  ]
  let m = endmembers_a.length()
  let out : Array[Array[Double]] = Array::make(n, [])
  for i = 0; i < n; i = i + 1 {
    let family = i % m
    let step = i / m
    let x = ((step * 17 + 3) % 97).to_double() / 100.0 + 0.01
    let comp = endmembers_a[family].blend(endmembers_b[family], x) catch {
      _ => abort("blend")
    }
    let fv = @discovery.featurize_composition(comp) catch {
      _ => abort("featurize")
    }
    out[i] = fv.values
  }
  out
}

///|
test "bench: fit_pca (30 samples x 63 features)" (b : @bench.T) {
  let x30 = make_bench_composition_features(30)
  b.bench(fn() {
    b.keep(
      @discovery.fit_pca(x30, n_components=5) catch {
        _ => abort("pca30")
      },
    )
  })
}

///|
test "bench: fit_pca (150 samples x 63 features)" (b : @bench.T) {
  let x150 = make_bench_composition_features(150)
  b.bench(fn() {
    b.keep(
      @discovery.fit_pca(x150, n_components=5) catch {
        _ => abort("pca150")
      },
    )
  })
}

///|
test "bench: cross_validate_gp (5-fold CV on 25 compositions)" (b : @bench.T) {
  let base = @composition.Composition::parse("LaMnO3") catch {
    _ => abort("parse")
  }
  let xs : Array[Array[Double]] = []
  let ys : Array[Double] = []
  let n_pts = 25
  for i = 0; i < n_pts; i = i + 1 {
    let frac = 0.04 + 0.92 * i.to_double() / (n_pts - 1).to_double()
    let comp = base.substitute("La", "Sr", frac) catch {
      _ => abort("substitute")
    }
    let fv = @discovery.featurize_composition(comp) catch {
      _ => abort("featurize")
    }
    xs.push(fv.values)
    let dx = frac - 0.32
    let tc = 120.0 + 250.0 * @math.exp(-dx * dx / (2.0 * 0.22 * 0.22))
    ys.push(tc)
  }
  b.bench(fn() {
    b.keep(
      @discovery.cross_validate_gp(xs, ys, n_folds=5, noise_var=1.0e-3) catch {
        _ => abort("cv_gp")
      },
    )
  })
}
