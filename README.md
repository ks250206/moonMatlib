# moonMatlib

<p align="center">
  <strong>A pure MoonBit materials science &amp; characterization library (v0.4.0) — zero mandatory C FFI, optional WebGPU &amp; multi-threaded SIMD acceleration.</strong><br/>
  Runs identically across <strong>Native (Linux / macOS / Windows)</strong>, <strong>Wasm-GC</strong>, <strong>Wasm (linear)</strong>, and <strong>JavaScript</strong>.
</p>

<p align="center">
  <a href="https://ks250206.github.io/moonMatlib/">📖 Documentation (EN)</a> •
  <a href="https://ks250206.github.io/moonMatlib/ja/">📖 ドキュメント (日本語)</a> •
  <a href="README.ja.md">🇯🇵 日本語版 README</a>
</p>

<p align="center">
  <a href="https://github.com/ks250206/moonMatlib/actions/workflows/ci.yml">
    <img src="https://github.com/ks250206/moonMatlib/actions/workflows/ci.yml/badge.svg" alt="CI" />
  </a>
  <a href="https://github.com/ks250206/moonMatlib/actions/workflows/pages.yml">
    <img src="https://github.com/ks250206/moonMatlib/actions/workflows/pages.yml/badge.svg" alt="Docs Deploy" />
  </a>
  <a href="LICENSE">
    <img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="MIT License" />
  </a>
</p>

---

## Overview

**moonMatlib** v0.4.0 provides **19 composable Pure MoonBit packages** built on [`ks250206/moonScienceCore@0.6.0`](https://mooncakes.io/docs/ks250206/moonScienceCore) covering chemical composition & descriptors, N-D phase diagrams & Pourbaix/Ellingham thermodynamics, crystallography, diffraction & scattering, spectroscopy & optics, electrochemistry, thermal analysis, mechanics, gas sorption, microscopy, Bayesian materials discovery, and Nature/ACS publication-quality plotting.

> **What's New in v0.4.0:** Upgraded to `ks250206/moonScienceCore@0.6.0` (WebGPU compute with 42 WGSL shaders, command batching, persistent multi-threaded AVX-512/AVX2 SIMD fallback, Sparse GP, constrained & batch BO). Added `discovery::fit_sparse_gp_surrogate` (`SparseSurrogate`), `discovery::optimize_composition_constrained` (Expected Feasible Improvement), `discovery::suggest_batch_compositions` (Kriging Believer parallel synthesis), `raman::batch_fit_gaussian_map` (GPU/SIMD hyperspectral Raman map fitting), and `sem::gaussian_blur_gpu` (WebGPU/SIMD SEM denoising).
>
> **Breaking Changes (v0.2.0 → v0.3.0):**
> - `@eis.Complex` is now `pub using @complex {type Complex}`: replace `z.abs()` with `z.norm()`, `z.add/sub/mul/div(w)` with `+`/`-`/`*`/`/`, and `z.phase_deg()` with `@eis.complex_phase_deg(z)`.
> - `@crystal.Vec3` is now `pub using @vector {type Vec3}`: replace `v.wrap_unit()` with `@crystal.wrap_unit(v)`.
> - Public physical constants (`FARADAY_C_MOL`, `GAS_CONST_J_MOL_K`, `EV_TO_KJ_MOL`) now use exact CODATA 2018/2022 full `Double` precision from `moonScienceCore/units`.

<p align="center">
  <img src="site/public/figures/rietveld_xps.svg" alt="Nature Double Column 2-panel figure: multi-phase TiO2 Rietveld refinement and Ti 2p XPS doublet deconvolution" width="100%" />
  <br/>
  <sub><strong>Figure 1.</strong> <code>NatureDouble</code> (183 mm) two-panel figure generated in pure MoonBit: multi-phase P25 TiO<sub>2</sub> Rietveld quantification + Ti 2p XPS spin–orbit doublet fit.</sub>
</p>

```mermaid
flowchart LR
  comp["composition<br/>Formulas · Shannon · Magpie · Batching"]
  thermo["thermo · discovery<br/>N-D Hulls · Pourbaix · GP BO · Pareto"]
  crystal["crystal<br/>230 Space Groups · ADPs · I/O"]
  diff["xrd · xrr · tem<br/>Rietveld · RSM · PDF · Parratt · SAED"]
  spec["xps · xafs · raman · optics<br/>Spectroscopy &amp; Tauc / TMM"]
  prop["eis · electrochem · thermal · mechanics · sorption<br/>Battery · Kinetics · TGA/DSC · Elasticity · BET/BJH"]
  micro["afm · sem<br/>Surface &amp; Micrograph Analysis"]
  plot["plot<br/>Nature/ACS · 30 Panels · SVG/PDF/EPS/PNG/TIFF"]

  comp --> crystal
  comp --> thermo
  crystal --> diff
  crystal --> prop
  crystal --> thermo
  crystal --> plot
  thermo --> plot
  diff --> plot
  spec --> plot
  prop --> plot
  micro --> plot
```

## Packages

Full API guides, equations, and runnable examples are available in the **[Reference Book](https://ks250206.github.io/moonMatlib/)**.

| Package | Domain | Highlights |
| --- | --- | --- |
| [`composition`](https://ks250206.github.io/moonMatlib/reference/composition/) | Stoichiometry &amp; Descriptors | Formula parser (nested groups, hydrates), Hill/anonymous/markup strings, Shannon radii, oxidation-state inference, precursor batch balancing, Goldschmidt/Bartel perovskite factors, HEA descriptors, 132 Magpie features |
| [`thermo`](https://ks250206.github.io/moonMatlib/reference/thermo/) | Phase Diagrams &amp; Equilibria | N-D convex hulls ($E_{\text{hull}}$, decomposition reactions, chemical potentials), grand-potential hulls, battery voltage profiles, $E$–pH Pourbaix diagrams, Redlich–Kister miscibility gaps, Ellingham diagrams |
| [`discovery`](https://ks250206.github.io/moonMatlib/reference/discovery/) | Materials Informatics &amp; BO | Composition &amp; crystal-structure featurizers, scaling &amp; PCA, GP cross-validation, pool &amp; simplex Bayesian optimization (EI/UCB/PI), multi-objective Pareto fronts &amp; hypervolume |
| [`crystal`](https://ks250206.github.io/moonMatlib/reference/crystal/) | Crystallography | All 230 space groups (530 ITC settings), 3,467 Wyckoff positions, anisotropic ADPs ($U_{ij}/\beta_{ij}$), Niggli reduction &amp; P1 symmetry detection, BVS/polyhedra, `CrystalStructure::composition`, CIF / VASP POSCAR / QE `pw.x` / EXTXYZ I/O |
| [`xrd`](https://ks250206.github.io/moonMatlib/reference/xrd/) | Powder &amp; Epitaxial XRD | Single-/multi-phase Rietveld (isotropic &amp; anisotropic $U_{ij}$), Le Bail, Scherrer &amp; Williamson–Hall, 2D RSM, X-ray PDF $G(r)$, XY / XRDML parsers |
| [`xrr`](https://ks250206.github.io/moonMatlib/reference/xrr/) | XRR / NRR Reflectometry | Parratt (1954) recursion + Névot–Croce roughness, X-ray $(\delta, \beta)$ &amp; NIST neutron SLD, depth SLD profiles, multilayer fitting |
| [`tem`](https://ks250206.github.io/moonMatlib/reference/tem/) | Electron Diffraction | Relativistic $\lambda_e(V)$, Mott–Bethe scattering, zone-axis SAED simulation (ZOLZ/HOLZ), stereographic projection &amp; Wulff net |
| [`xps`](https://ks250206.github.io/moonMatlib/reference/xps/) | Photoelectron Spectroscopy | Shirley / Tougaard / Linear backgrounds, Voigt / GL / SGL / Doniach–Šunjić lineshapes, spin–orbit doublet fitting, Scofield RSF, XY / VAMAS ISO 14976 |
| [`xafs`](https://ks250206.github.io/moonMatlib/reference/xafs/) | XANES &amp; EXAFS | Athena-style normalization &amp; $E_0$, XANES LCF, AUTOBK EXAFS extraction, windowed FT, Artemis-style $k$- &amp; $R$-space multi-shell fitting |
| [`raman`](https://ks250206.github.io/moonMatlib/reference/raman/) | Vibrational Spectroscopy | Whitaker–Hayes despiking, AsLS / SNIP baselines, Lorentzian / Gaussian / PseudoVoigt / BWF-Fano fitting, thermometry, graphene $L_a/L_D$, Si stress |
| [`optics`](https://ks250206.github.io/moonMatlib/reference/optics/) | Optical Spectroscopy &amp; TMM | UV-Vis &amp; Kubelka–Munk diffuse reflectance, Tauc optical bandgap &amp; Urbach tail fitting, Drude/Lorentz/Tauc–Lorentz/Cauchy/Sellmeier dispersion, Kramers–Kronig, Abeles transfer-matrix multilayer fitting |
| [`eis`](https://ks250206.github.io/moonMatlib/reference/eis/) | Impedance Spectroscopy | Composable circuit AST (`R`, `C`, `L`, `CPE`, Warburg), Randles &amp; Dual-RC CNLS fitting, Lin-KK validation, Tikhonov DRT |
| [`electrochem`](https://ks250206.github.io/moonMatlib/reference/electrochem/) | Batteries &amp; Electrocatalysis | Galvanostatic cycling &amp; CE, Savitzky–Golay $dQ/dV$ &amp; $dV/dQ$, GITT diffusivity, CV Randles–Ševčík / Dunn / $b$-value / ECSA, $iR$/RHE conversion, Tafel &amp; Butler–Volmer kinetics |
| [`thermal`](https://ks250206.github.io/moonMatlib/reference/thermal/) | Thermal Analysis | TGA/DTG mass-loss step detection, DSC enthalpy integration, polymer $T_g$ &amp; crystallinity %, sapphire $C_p$, Kissinger &amp; FWO/KAS isoconversional kinetics |
| [`mechanics`](https://ks250206.github.io/moonMatlib/reference/mechanics/) | Elasticity &amp; Tensile | $6 \times 6$ Voigt stiffness/compliance, Born stability, VRH polycrystalline moduli, Vickers hardness, directional $E$/$G$/$\beta$, acoustic Debye temperature, tensile &amp; Hollomon plasticity |
| [`sorption`](https://ks250206.github.io/moonMatlib/reference/sorption/) | Gas Physisorption | $\text{N}_2$/Ar/$\text{CO}_2$ isotherm parsing &amp; branch splitting, Rouquerol BET area, Harkins–Jura/Halsey $t$-plot, Kelvin/BJH mesopore PSD, Langmuir/Freundlich/Sips/DR fits |
| [`afm`](https://ks250206.github.io/moonMatlib/reference/afm/) | Scanning Probe Microscopy | Plane/poly leveling, row alignment, scar removal, ISO 25178 roughness ($S_a, S_q, S_z, S_{sk}, S_{ku}$), step height, grains, $H(r)$, GSF/ASCII I/O |
| [`sem`](https://ks250206.github.io/moonMatlib/reference/sem/) | Electron Microscopy | PNG / TIFF / JPEG / BMP decoding, filtering, Otsu &amp; adaptive thresholding, morphology, particle stats (D10/D50/D90), ASTM E112 Heyn grain size |
| [`plot`](https://ks250206.github.io/moonMatlib/reference/plot/) | Publication Figures | Nature / ACS presets, VESTA-style 3D crystal renderer, **30 `FigurePanel` variants** covering every domain (including hulls, Pourbaix, dQ/dV, CV, Tafel, Tauc, TGA/DSC, stress–strain, elastic polar, BET/BJH, Pareto), pure MoonBit **SVG / PDF / EPS / PNG / TIFF / JPEG / BMP** export |

## Figure Gallery

All figures below were computed and rendered directly in pure MoonBit (zero Python/Matplotlib/ImageMagick dependencies):

<p align="center">
  <img src="site/public/figures/crystal_tem_pdf.svg" alt="4-panel structure showcase: VESTA-style 3D crystal structure, TEM SAED, stereographic projection, and X-ray PDF" width="100%" />
  <br/>
  <sub><strong>Figure 2.</strong> Crystallography &amp; diffraction suite: VESTA-style 3D crystal structure, TEM SAED [110] zone axis, stereographic projection + Wulff net, and X-ray PDF <em>G</em>(<em>r</em>).</sub>
</p>

<p align="center">
  <img src="site/public/figures/characterization_suite.svg" alt="6-panel materials characterization showcase: XAFS, Parratt XRR, 2D XRD RSM, AFM, EIS, and Raman" width="100%" />
  <br/>
  <sub><strong>Figure 3.</strong> Full characterization suite: XAFS EXAFS, Parratt XRR + SLD depth inset, 2D XRD RSM, AFM topography, EIS Nyquist / DRT, and Raman multi-peak deconvolution.</sub>
</p>

## Target & OS Support

| Package | `wasm-gc` | `wasm` (linear) | `js` (Browser / Node / Deno / Bun) | `native` (Linux / macOS / Windows) |
| --- | :---: | :---: | :---: | :---: |
| `composition`, `thermo`, `discovery`, `crystal`, `xrd`, `xrr`, `tem`, `xps`, `xafs`, `raman`, `optics`, `eis`, `electrochem`, `thermal`, `mechanics`, `sorption`, `afm` (**17 packages**) | ✅ | ✅ | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (Apple Silicon `arm64`/Intel `x86_64`), Windows (`x86_64`) |
| `sem`, `plot` (**2 packages**) | ✅ | ❌<sup>1</sup> | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (Apple Silicon `arm64`/Intel `x86_64`), Windows (`x86_64`) |
| `examples/pub_figure` | ✅<sup>2</sup> | ❌ | ✅<sup>2</sup> | ✅ Linux / macOS / Windows |

> <sup>1</sup> `sem` and `plot` depend on `riantr/moonbit_image` (`+native+js+wasm-gc`). All in-memory `String` / `Bytes` APIs work directly in browsers and Wasm-GC.<br/>
> <sup>2</sup> Writing files to disk uses `moonbitlang/x/fs` (Native / Node.js); stdout SVG output works everywhere.

## Quick Start

Add `ks250206/moonMatlib@0.4.0` to your `moon.mod` and import the packages you need:

```moonbit
// 1. Build a space-group crystal structure, inspect its typed Composition, and export PDF & PNG
let rutile = @crystal.CrystalStructure::new(
  "Rutile TiO2",
  @crystal.Lattice::tetragonal(4.5937, 2.9587),
  @crystal.SpaceGroup::from_number(136), // P4_2/mnm
  [
    @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
    @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3048, 0.3048, 0.0)),
  ],
)
let comp = rutile.composition() // @composition.Composition (Ti2O4)
let svg = @plot.render_crystal_structure_svg(
  rutile,
  config=@plot.CrystalPlotConfig::default(repeat=(2, 2, 2), view_along=Some((1, 1, 0))),
)
let pdf_bytes = @plot.export_pdf(svg)
let png_bytes = @plot.export_png(svg, dpi=300)

// 2. Phase-diagram workflow: evaluate binary convex-hull stability & render a publication hull SVG
let pd = @thermo.PhaseDiagram::build([
  @thermo.PhaseEntry::new("Li", "Li", 0.0),
  @thermo.PhaseEntry::new("O2", "O", 0.0),
  @thermo.PhaseEntry::new("Li2O", "Li2O", -2.07),
  @thermo.PhaseEntry::new("Li2O2", "Li2O2", -1.65),
])
let hull_svg = @plot.render_binary_hull_svg(pd, title="Li–O Convex Hull")
```

Run the bundled publication figure generator:

```bash
# Print SVG to stdout
moon run examples/pub_figure --target native > figure.svg

# Export all formats (figure.{svg,pdf,eps,png,tiff,jpg})
moon run examples/pub_figure --target native -- figure
```

## Documentation

- **Online Reference Book (GitHub Pages)**:
  - English: **https://ks250206.github.io/moonMatlib/**
  - Japanese: **https://ks250206.github.io/moonMatlib/ja/**
- **Local Docs Preview** (Astro Starlight + MDX + KaTeX):
  ```bash
  cd site && npm ci && npm run dev
  ```
- **Architecture Notes**: [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)

## Development

`moonMatlib` v0.4.0 depends on [`ks250206/moonScienceCore@0.6.0`](https://mooncakes.io/docs/ks250206/moonScienceCore) from mooncakes.io — no sibling checkout is required:

```bash
# Sync dependencies from mooncakes.io
moon update

# Type-check all targets with zero warnings
moon check --target wasm-gc --deny-warn
moon check --target wasm --deny-warn
moon check --target js --deny-warn
moon check --target native --deny-warn

# Run the full test suite across all 19 packages (17 packages on linear wasm)
moon test --target wasm-gc
moon test --target wasm
moon test --target js
moon test --target native
```

## License

[MIT](LICENSE)
