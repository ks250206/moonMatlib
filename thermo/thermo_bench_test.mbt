///|
fn bench_formula(els : Array[String], counts : Array[Int32]) -> String {
  let buf = StringBuilder()
  for i = 0; i < els.length(); i = i + 1 {
    let c = counts[i]
    if c > 0 {
      buf.write_string(els[i])
      if c > 1 {
        buf.write_string(c.to_string())
      }
    }
  }
  buf.to_string()
}

///|
fn bench_lcg_next(state : Ref[UInt64]) -> Double {
  state.val = state.val * 6364136223846793005UL + 1442695040888963407UL
  let bits = (state.val >> 11) & 0x1FFFFFFFFFFFFFUL
  bits.to_double() / 9007199254740992.0
}

///|
fn bench_make_entries(
  els : Array[String],
  refs : Array[Double],
  total_entries : Int32,
  seed : UInt64,
) -> Array[@thermo.PhaseEntry] {
  let n = els.length()
  let entries : Array[@thermo.PhaseEntry] = []
  for k = 0; k < n; k = k + 1 {
    let e = @thermo.PhaseEntry::new("ref_\{els[k]}", els[k], refs[k]) catch {
      _ => abort("bench ref entry failed")
    }
    entries.push(e)
  }
  let rng : Ref[UInt64] = { val: seed, }
  // Generate deterministic compounds: binaries, ternaries, and full N-component phases
  // with a smooth convex formation-energy bowl + scatter and occasional duplicate polymorphs.
  let mut idx = 0
  while entries.length() < total_entries {
    let counts : Array[Int32] = Array::make(n, 0)
    let mode = idx % 5
    if mode == 0 && entries.length() > n + 3 {
      // Duplicate polymorph of an earlier compound with slightly higher energy
      let src = entries[n + idx % (entries.length() - n)]
      let delta = 0.02 + 0.15 * bench_lcg_next(rng)
      let dup = @thermo.PhaseEntry::new(
        "poly_\{idx}",
        src.composition.reduced_formula(),
        src.energy_per_atom_ev + delta,
      ) catch {
        _ => abort("bench dup entry failed")
      }
      entries.push(dup)
      idx += 1
      continue
    }
    let mut active = 0
    for k = 0; k < n; k = k + 1 {
      let r = bench_lcg_next(rng)
      let keep = if mode == 1 { r < 0.55 } else { r < 0.85 }
      if keep {
        counts[k] = 1 + (bench_lcg_next(rng) * 6.0).to_int()
        active += 1
      }
    }
    if active < 2 {
      let a = idx % n
      let b = (idx + 1 + (bench_lcg_next(rng) * (n - 1).to_double()).to_int()) %
        n
      counts[a] = 1 + (bench_lcg_next(rng) * 5.0).to_int()
      counts[b] = 1 + (bench_lcg_next(rng) * 5.0).to_int()
    }
    let mut sum_c = 0.0
    for k = 0; k < n; k = k + 1 {
      sum_c += counts[k].to_double()
    }
    let mut e_ref = 0.0
    let mut sum_x2 = 0.0
    for k = 0; k < n; k = k + 1 {
      let xk = counts[k].to_double() / sum_c
      e_ref += xk * refs[k]
      sum_x2 += xk * xk
    }
    // Convex bowl: dHf_ideal = -2.4 * (1 - sum x_k^2), plus scatter in [-0.08, +0.35]
    let scatter = -0.08 + 0.43 * bench_lcg_next(rng)
    let dhf = -2.4 * (1.0 - sum_x2) + scatter
    let formula = bench_formula(els, counts)
    let entry = @thermo.PhaseEntry::new("p_\{idx}", formula, e_ref + dhf) catch {
      _ => abort("bench compound entry failed")
    }
    entries.push(entry)
    idx += 1
  }
  entries
}

///|
fn bench_pourbaix_12_species() -> Array[@thermo.PourbaixSpecies] {
  let mk = fn(
    name : String,
    formula : String,
    is_solid : Bool,
    charge : Int32,
    g0 : Double,
    nm : Double,
    no : Double,
    nh : Double,
  ) -> @thermo.PourbaixSpecies {
    @thermo.PourbaixSpecies::new(
      name, formula, is_solid, charge, g0, nm, no, nh,
    ) catch {
      _ => abort("bench pourbaix species failed")
    }
  }
  [
    mk("Fe(s)", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
    mk("FeO(s)", "FeO", true, 0, -2.53, 1.0, 1.0, 0.0),
    mk("Fe3O4(s)", "Fe3O4", true, 0, -10.52, 3.0, 4.0, 0.0),
    mk("Fe2O3(s)", "Fe2O3", true, 0, -7.69, 2.0, 3.0, 0.0),
    mk("Fe(OH)2(s)", "Fe(OH)2", true, 0, -5.04, 1.0, 2.0, 2.0),
    mk("Fe(OH)3(s)", "Fe(OH)3", true, 0, -7.22, 1.0, 3.0, 3.0),
    mk("FeOOH(s)", "FeOOH", true, 0, -5.06, 1.0, 2.0, 1.0),
    mk("Fe2+", "Fe2+", false, 2, -0.88, 1.0, 0.0, 0.0),
    mk("Fe3+", "Fe3+", false, 3, -0.11, 1.0, 0.0, 0.0),
    mk("FeOH+", "FeOH+", false, 1, -2.87, 1.0, 1.0, 1.0),
    mk("HFeO2-", "HFeO2-", false, -1, -3.92, 1.0, 2.0, 1.0),
    mk("FeO42-", "FeO42-", false, -2, -4.84, 1.0, 4.0, 0.0),
  ]
}

///|
test "bench 4D phase diagram build only (80 entries)" (b : @bench.T) {
  let entries = bench_make_entries(
    ["Li", "Ni", "Mn", "O"],
    [-1.90, -5.50, -9.00, -4.90],
    80,
    0x123456789ABCDEF0UL,
  )
  b.bench(fn() {
    let pd = @thermo.PhaseDiagram::build(entries) catch {
      _ => abort("build 4D failed")
    }
    b.keep(pd)
  })
}

///|
test "bench 4D phase diagram build + all_stabilities (80 entries)" (
  b : @bench.T,
) {
  let entries = bench_make_entries(
    ["Li", "Ni", "Mn", "O"],
    [-1.90, -5.50, -9.00, -4.90],
    80,
    0x123456789ABCDEF0UL,
  )
  b.bench(fn() {
    let pd = @thermo.PhaseDiagram::build(entries) catch {
      _ => abort("build 4D failed")
    }
    let st = pd.all_stabilities() catch {
      _ => abort("all_stabilities 4D failed")
    }
    b.keep(st)
  })
}

///|
test "bench 4D phase diagram all_stabilities only (80 entries)" (b : @bench.T) {
  let entries = bench_make_entries(
    ["Li", "Ni", "Mn", "O"],
    [-1.90, -5.50, -9.00, -4.90],
    80,
    0x123456789ABCDEF0UL,
  )
  let pd = @thermo.PhaseDiagram::build(entries) catch {
    _ => abort("build 4D failed")
  }
  b.bench(fn() {
    let st = pd.all_stabilities() catch {
      _ => abort("all_stabilities 4D failed")
    }
    b.keep(st)
  })
}

///|
test "bench 5D phase diagram build only (60 entries)" (b : @bench.T) {
  let entries = bench_make_entries(
    ["Li", "Ni", "Mn", "Co", "O"],
    [-1.90, -5.50, -9.00, -7.10, -4.90],
    60,
    0xFEDCBA9876543210UL,
  )
  b.bench(fn() {
    let pd = @thermo.PhaseDiagram::build(entries) catch {
      _ => abort("build 5D failed")
    }
    b.keep(pd)
  })
}

///|
test "bench 5D phase diagram build + all_stabilities (60 entries)" (
  b : @bench.T,
) {
  let entries = bench_make_entries(
    ["Li", "Ni", "Mn", "Co", "O"],
    [-1.90, -5.50, -9.00, -7.10, -4.90],
    60,
    0xFEDCBA9876543210UL,
  )
  b.bench(fn() {
    let pd = @thermo.PhaseDiagram::build(entries) catch {
      _ => abort("build 5D failed")
    }
    let st = pd.all_stabilities() catch {
      _ => abort("all_stabilities 5D failed")
    }
    b.keep(st)
  })
}

///|
test "bench 5D phase diagram all_stabilities only (60 entries)" (b : @bench.T) {
  let entries = bench_make_entries(
    ["Li", "Ni", "Mn", "Co", "O"],
    [-1.90, -5.50, -9.00, -7.10, -4.90],
    60,
    0xFEDCBA9876543210UL,
  )
  let pd = @thermo.PhaseDiagram::build(entries) catch {
    _ => abort("build 5D failed")
  }
  b.bench(fn() {
    let st = pd.all_stabilities() catch {
      _ => abort("all_stabilities 5D failed")
    }
    b.keep(st)
  })
}

///|
test "bench compute_pourbaix_diagram 100x100 (12 species)" (b : @bench.T) {
  let species = bench_pourbaix_12_species()
  b.bench(fn() {
    let grid = @thermo.compute_pourbaix_diagram(
      species,
      ph_min=0.0,
      ph_max=14.0,
      n_ph=100,
      e_min_v=-2.0,
      e_max_v=2.0,
      n_e=100,
      temp_k=298.15,
    ) catch {
      _ => abort("compute_pourbaix_diagram failed")
    }
    b.keep(grid)
  })
}
