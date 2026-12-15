///|
let bench_formula_templates : FixedArray[String] = [
  "La0.7Sr0.3MnO3", "Li1.5Al0.5Ge1.5(PO4)3", "CuSO4.5H2O", "AlCoCrFeNi", "Li(Ni0.8Mn0.1Co0.1)O2",
  "YBa2Cu3O6.95", "BaTiO3.0.5SrTiO3", "Ca3(PO4)2", "[Fe(CN)6]", "Ni(NO3)2.6H2O",
]

///|
fn make_bench_formulas(n : Int32) -> Array[String] {
  let k = bench_formula_templates.length()
  Array::makei(n, fn(i) { bench_formula_templates[i % k] })
}

///|
test "bench: parse 500 complex formulas" (b : @bench.T) {
  let formulas = make_bench_formulas(500)
  b.bench(fn() {
    let mut acc = 0.0
    for f in formulas {
      let c = @composition.Composition::parse(f) catch {
        _ => abort("parse failed")
      }
      acc = acc + c.total_atoms()
    }
    b.keep(acc)
  })
}

///|
test "bench: magpie_features on 500 compositions" (b : @bench.T) {
  let formulas = make_bench_formulas(500)
  let comps : Array[@composition.Composition] = Array::makei(500, fn(i) {
    @composition.Composition::parse(formulas[i]) catch {
      _ => abort("parse failed")
    }
  })
  b.bench(fn() {
    let mut acc = 0.0
    for c in comps {
      let mf = @composition.magpie_features(c) catch {
        _ => abort("magpie failed")
      }
      acc = acc + mf.values[0] + mf.values[62]
    }
    b.keep(acc)
  })
}

///|
test "bench: lookup_element_property and amount/atomic_fraction 500x" (
  b : @bench.T,
) {
  let comps : Array[@composition.Composition] = [
    @composition.Composition::parse("La0.7Sr0.3MnO3") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("Li1.5Al0.5Ge1.5(PO4)3") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("AlCoCrFeNi") catch {
      _ => abort("parse")
    },
    @composition.Composition::parse("YBa2Cu3O6.95") catch {
      _ => abort("parse")
    },
  ]
  let query_syms : FixedArray[String] = [
    "La", "Sr", "Mn", "O", "Li", "Ge", "P", "fe", "ni", "cu", "Ba", "y",
  ]
  b.bench(fn() {
    let mut acc = 0.0
    for i = 0; i < 500; i = i + 1 {
      let c = comps[i % comps.length()]
      let sym = query_syms[i % query_syms.length()]
      let prop = @composition.lookup_element_property(sym) catch {
        _ => abort("lookup")
      }
      acc = acc + prop.atomic_weight + c.amount(sym) + c.atomic_fraction(sym)
    }
    b.keep(acc)
  })
}
