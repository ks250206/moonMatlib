///|
fn plot_bench_pourbaix_12_species() -> Array[@thermo.PourbaixSpecies] {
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
      _ => abort("plot bench pourbaix species failed")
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
test "bench render_pourbaix_svg 100x100 (12 species)" (b : @bench.T) {
  let species = plot_bench_pourbaix_12_species()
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
  b.bench(fn() {
    let svg = @plot.render_pourbaix_svg(
      grid,
      title="Fe–H_{2}O Pourbaix (298 K)",
      show_water_lines=true,
    ) catch {
      _ => abort("render_pourbaix_svg failed")
    }
    b.keep(svg)
  })
}
