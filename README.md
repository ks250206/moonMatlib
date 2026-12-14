# moonMatlib

<p align="center">
  <strong>A pure MoonBit materials science &amp; characterization library — zero mandatory C FFI.</strong><br/>
  Runs identically across <strong>Native (Linux / macOS / Windows)</strong>, <strong>Wasm-GC</strong>, and <strong>JavaScript</strong>.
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

**moonMatlib** provides 11 composable Pure MoonBit packages covering crystallography, diffraction & scattering, spectroscopy, electrochemistry, microscopy, and Nature/ACS publication-quality plotting.

<p align="center">
  <img src="site/public/figures/rietveld_xps.svg" alt="Nature Double Column 2-panel figure: multi-phase TiO2 Rietveld refinement and Ti 2p XPS doublet deconvolution" width="100%" />
  <br/>
  <sub><strong>Figure 1.</strong> <code>NatureDouble</code> (183 mm) two-panel figure generated in pure MoonBit: multi-phase P25 TiO<sub>2</sub> Rietveld quantification + Ti 2p XPS spin–orbit doublet fit.</sub>
</p>

```mermaid
flowchart LR
  crystal["crystal<br/>230 Space Groups · ADPs · I/O"]
  diff["xrd · xrr · tem<br/>Rietveld · RSM · PDF · Parratt · SAED"]
  spec["xps · xafs · raman · eis<br/>Spectroscopy & Electrochemistry"]
  micro["afm · sem<br/>Surface &amp; Micrograph Analysis"]
  plot["plot<br/>Nature/ACS · Crystal 3D · SVG/PDF/EPS/PNG/TIFF"]

  crystal --> diff
  crystal --> plot
  diff --> plot
  spec --> plot
  micro --> plot
```

## Packages

Full API guides, equations, and runnable examples are available in the **[Reference Book](https://ks250206.github.io/moonMatlib/)**.

| Package | Domain | Highlights |
| --- | --- | --- |
| [`crystal`](https://ks250206.github.io/moonMatlib/reference/crystal/) | Crystallography | All 230 space groups (530 ITC settings), 3,467 Wyckoff positions, anisotropic ADPs ($U_{ij}/\beta_{ij}$), Niggli reduction & P1 symmetry detection, BVS/polyhedra, CIF / VASP POSCAR / QE `pw.x` / EXTXYZ I/O |
| [`xrd`](https://ks250206.github.io/moonMatlib/reference/xrd/) | Powder & Epitaxial XRD | Single-/multi-phase Rietveld (isotropic & anisotropic $U_{ij}$), Le Bail, Scherrer & Williamson–Hall, 2D RSM, X-ray PDF $G(r)$, XY / XRDML parsers |
| [`xrr`](https://ks250206.github.io/moonMatlib/reference/xrr/) | XRR / NRR Reflectometry | Parratt (1954) recursion + Névot–Croce roughness, X-ray $(\delta, \beta)$ & NIST neutron SLD, depth SLD profiles, multilayer fitting |
| [`tem`](https://ks250206.github.io/moonMatlib/reference/tem/) | Electron Diffraction | Relativistic $\lambda_e(V)$, Mott–Bethe scattering, zone-axis SAED simulation (ZOLZ/HOLZ), stereographic projection & Wulff net |
| [`xps`](https://ks250206.github.io/moonMatlib/reference/xps/) | Photoelectron Spectroscopy | Shirley / Tougaard / Linear backgrounds, Voigt / GL / SGL / Doniach–Šunjić lineshapes, spin–orbit doublet fitting, Scofield RSF, XY / VAMAS ISO 14976 |
| [`xafs`](https://ks250206.github.io/moonMatlib/reference/xafs/) | XANES & EXAFS | Athena-style normalization & $E_0$, XANES LCF, AUTOBK EXAFS extraction, windowed FT, Artemis-style $k$- & $R$-space multi-shell fitting |
| [`raman`](https://ks250206.github.io/moonMatlib/reference/raman/) | Vibrational Spectroscopy | Whitaker–Hayes despiking, AsLS / SNIP baselines, Lorentzian / Gaussian / PseudoVoigt / BWF-Fano fitting, thermometry, graphene $L_a/L_D$, Si stress |
| [`eis`](https://ks250206.github.io/moonMatlib/reference/eis/) | Impedance Spectroscopy | Composable circuit AST (`R`, `C`, `L`, `CPE`, Warburg), Randles & Dual-RC CNLS fitting, Lin-KK validation, Tikhonov DRT |
| [`afm`](https://ks250206.github.io/moonMatlib/reference/afm/) | Scanning Probe Microscopy | Plane/poly leveling, row alignment, scar removal, ISO 25178 roughness ($S_a, S_q, S_z, S_{sk}, S_{ku}$), step height, grains, $H(r)$, GSF/ASCII I/O |
| [`sem`](https://ks250206.github.io/moonMatlib/reference/sem/) | Electron Microscopy | PNG / TIFF / JPEG / BMP decoding, filtering, Otsu & adaptive thresholding, morphology, particle stats (D10/D50/D90), ASTM E112 Heyn grain size |
| [`plot`](https://ks250206.github.io/moonMatlib/reference/plot/) | Publication Figures | Nature / ACS presets, VESTA-style 3D crystal renderer (supercells, polyhedra, ORTEP ellipsoids), multi-panel composer, pure MoonBit **SVG / PDF / EPS / PNG / TIFF / JPEG / BMP** export |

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

| Package | `wasm-gc` | `wasm` (linear) | `js` (Browser / Node) | `native` (Linux / macOS / Windows) |
| --- | :---: | :---: | :---: | :---: |
| `crystal`, `xrd`, `xrr`, `tem`, `xps`, `xafs`, `raman`, `eis`, `afm` | ✅ | ✅ | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (`arm64`/`x86_64`), Windows (`x86_64`) |
| `sem`, `plot` | ✅ | ❌<sup>1</sup> | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (`arm64`/`x86_64`), Windows (`x86_64`) |
| `examples/pub_figure` | ✅<sup>2</sup> | ❌ | ✅<sup>2</sup> | ✅ Linux / macOS / Windows |

> <sup>1</sup> `sem` and `plot` depend on `riantr/moonbit_image` (`+native+js+wasm-gc`). All in-memory `String` / `Bytes` APIs work directly in browsers and Wasm-GC.<br/>
> <sup>2</sup> Writing files to disk uses `moonbitlang/x/fs` (Native / Node.js); stdout SVG output works everywhere.

## Quick Start

Add `moonMatlib` to your `moon.mod` and import the packages you need:

```moonbit
// Build a space-group crystal structure and export a 2x2x2 supercell figure to PDF & PNG
let rutile = @crystal.CrystalStructure::new(
  "Rutile TiO2",
  @crystal.Lattice::tetragonal(4.5937, 2.9587),
  @crystal.SpaceGroup::from_number(136), // P4_2/mnm
  [
    @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
    @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3048, 0.3048, 0.0)),
  ],
)
let svg = @plot.render_crystal_structure_svg(
  rutile,
  @plot.CrystalPlotConfig::default(repeat=(2, 2, 2), view_along=Some((1, 1, 0))),
)
let pdf_bytes = @plot.export_pdf(svg)
let png_bytes = @plot.export_png(svg, dpi=300)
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

`moonMatlib` builds on [`ks250206/moonScienceCore`](https://github.com/ks250206/moonScienceCore). Until `moonScienceCore@0.1.0` is published on mooncakes.io, `moon.work` resolves it from a sibling checkout at `../moonScienceCore`:

```bash
# Clone both repositories as siblings
git clone https://github.com/ks250206/moonScienceCore
git clone https://github.com/ks250206/moonMatlib
cd moonMatlib

# Type-check all targets with zero warnings
moon check --target wasm-gc --deny-warn
moon check --target wasm --deny-warn
moon check --target js --deny-warn
moon check --target native --deny-warn

# Run the full moonMatlib test suite (133 tests across all 11 packages; 111 on linear wasm)
moon test --target wasm-gc . crystal xrd xps xafs xrr tem afm sem eis raman plot
moon test --target wasm . crystal xrd xps xafs xrr tem afm eis raman
moon test --target js . crystal xrd xps xafs xrr tem afm sem eis raman plot
moon test --target native . crystal xrd xps xafs xrr tem afm sem eis raman plot
```

## License

[MIT](LICENSE)
