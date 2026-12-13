# moonMatlib

A pure MoonBit materials science library targeting **Native / Wasm-GC / JS** without mandatory C FFI.

## Packages

### 1. `ks250206/moonMatlib/crystal` — Crystallography, Space Groups & CIF
- **Lattices & Reciprocal Space**: `(a, b, c, alpha, beta, gamma)` ⇔ 3×3 basis matrix, real/reciprocal metric tensors ($G, G^*$), $d_{hkl}$, fractional ⇔ Cartesian transforms, exact triclinic minimum-image periodic distance, crystal-system checks.
- **Exact Symmetry Operations (`SymOp`)**: 3×3 unimodular integer rotation matrices + exact `moonbitlang/x/rational` translations modulo 1, Jones faithful `xyz` parsing/formatting, composition, inversion, group closure, reciprocal-space $\mathbf{h}W$ transforms.
- **All 230 Space Groups (530 ITC Settings)**: Complete S. R. Hall (1981) / ITC Vol. B Hall symbol parser covering origin choices, monoclinic unique axes/cell choices, and hexagonal/rhombohedral axes (530/530 bit-for-bit verified against spglib). Lookup by IT number, Hermann-Mauguin symbol, Hall symbol, Hall setting number (`1..530`), or explicit `xyz` ops.
- **Wyckoff Position Identification (3,467 Positions / 530 Settings)**: Exact Wyckoff letter & multiplicity identification (`"8a"`, `"12c"`, `"18e"`, site-symmetry symbols, representative xyz) across all 530 ITC settings, with CIF `_atom_site_Wyckoff_symbol` / `_atom_site_symmetry_multiplicity` export.
- **Anisotropic Displacement Parameters (`AnisoU`, $U_{ij}$ / $\beta_{ij}$)**: Metric-consistent isotropic conversion, Hamilton $U_{\text{eq}}$ / $B_{\text{eq}}$, principal Cartesian axes & positive-definiteness check, exact symmetry-operation tensor transform ($\beta' = W \beta W^T$) during `expanded_sites()`, site-symmetry ADP constraint derivation (`site_adp_constraint`), Reynolds symmetrization (`symmetrize_adp`), CIF `_atom_site_aniso_*` read/write, and anisotropic Debye-Waller factor integration in `xrd`.
- **Niggli Reduction & P1 Space-Group Auto-Detection**: Krivy-Gruber / Grosse-Kunstleve Niggli reduction (`niggli_reduce`), exact HNF primitive-cell extraction (`find_primitive_cell`), Bravais lattice holohedry search (`find_lattice_point_group`), crystal symmetry finder (`find_symmetry_operations`), 32 point-group classification, and exact Smith-Normal-Form origin-shift & 230 space-group detection (`detect_space_group`, `CrystalStructure::symmetrize`) from arbitrary/shifted/primitive/supercell P1 structures.
- **Exact Extinctions, Multiplicity & Wyckoff Constraints**: Exact rational systematic-absence checks, Laue-group reflection multiplicity, Wyckoff site expansion, and automatic site-symmetry coordinate refinement constraints (`site_position_constraint`).
- **Crystal Chemistry & DFT I/O**: Periodic bond/angle geometry, coordination polyhedron distortion metrics (Baur distortion index, Hoppe ECoN, Robinson angle variance), Bond Valence Sum (BVS) validation (`Brown & Altermatt / Brese & O'Keeffe`), plus **VASP `POSCAR`/`CONTCAR`**, **Quantum ESPRESSO `pw.x` input & `vc-relax` output**, and **Extended XYZ (`EXTXYZ`)** parsers/writers alongside CIF 1.1.

### 2. `ks250206/moonMatlib/xrd` — Powder XRD, Rietveld, Le Bail & PDF
- **Waasmaier & Kirfel (1995) Atomic Form Factors**: 5-Gaussian X-ray scattering table (210 neutral elements and ions) + anomalous dispersion $(f', f'')$.
- **Kinematical Diffraction Engine**: Monochromatic and $K\alpha_1 + K\alpha_2$ doublets, Laue-unique reflection generation, complex structure factors with isotropic $B_{\text{iso}}$ and anisotropic $U_{ij}$ / $\beta_{ij}$ Debye-Waller factors, Lorentz-polarization factor, March-Dollase preferred orientation.
- **Peak Profiles & Backgrounds**: Area-normalized Gaussian, Lorentzian, pseudo-Voigt, Thompson-Cox-Hastings (TCH-pV), Caglioti $(U, V, W)$, low-angle asymmetry, Chebyshev polynomial background, and SNIP background estimation (`Qjoy127/moonspectralprep`).
- **Space-Group-Constrained Rietveld & Le Bail Refinement**: Powered by `yyyt0807/curvefit` bounded weighted Levenberg-Marquardt with automatic crystal-system lattice constraints, automatic Wyckoff site-symmetry coordinate & **anisotropic $U_{ij}$ ADP constraints**, structureless **Le Bail (1988)** whole-pattern decomposition (`refine_lebail`), multi-phase Hill-Howard `wt.%` / `vol.%` quantification, parameter ESDs, and standard agreement indices ($R_p, R_{wp}, R_{\exp}, \text{GOF}, \chi^2$).
- **Microstructure, RSM & Total Scattering PDF**: **Scherrer** crystallite size, **Williamson-Hall** size/microstrain regression (`williamson_hall_analysis`), TCH-pV microstructure extraction, **XRD 2D Reciprocal Space Mapping (RSM)** (`omega_2theta_to_q`, `rsm_from_scans`, `simulate_epitaxial_rsm`, `analyze_rsm_peak`, `epitaxial_relaxation`), and **X-ray Pair Distribution Function (PDF) $G(r)$** simulation (`simulate_pdf`) with finite-$Q_{\max}$ sinc termination ripples and $Q_{\text{damp}}$.
- **Experimental Data Parsers**: Delimited XY / XYE / CSV / TSV (`parse_xrd_xy`) and Malvern PANalytical XRDML (`parse_xrdml`).

### 3. `ks250206/moonMatlib/xps` — X-ray Photoelectron Spectroscopy
- **Spectrum & Preprocessing**: Ascending/descending BE normalization, Al $K\alpha$ / Mg $K\alpha$ / Ag $L\alpha$ / Cr $K\alpha$ sources, kinetic energy conversion, C 1s charge calibration, Savitzky-Golay smoothing/derivatives.
- **Background Subtraction**: Linear, iterative Shirley (1972) with smart-clamping option, and Tougaard (1989/1997) 2-/3-parameter universal cross-section backgrounds.
- **Special Functions & Lineshapes**: High-precision Weideman (1994) 32-term Faddeeva $w(z)$ (~$10^{-14}$), `erfcx`/`erfc`/`erf`, exact area-normalized Voigt, analytically normalized CasaXPS `GL(m)` and `SGL(m)`, Gaussian-convolved Doniach-Šunjić metallic asymmetric peaks, and asymmetric GL peaks.
- **Doublet-Constrained Fitting & Quantification**: Multi-peak deconvolution with spin-orbit doublet constraints (position splitting $\Delta E_B$, area ratio, FWHM ratio for Coster-Kronig broadening), parameter ESDs, and Scofield (1976) RSF atomic-percent quantification.
- **Experimental Data Parsers**: Delimited XY / CSV / TSV (`parse_xps_xy`) and VAMAS ISO 14976 (`.vms`, `parse_vamas`) with automatic Kinetic-to-Binding Energy conversion.

### 4. `ks250206/moonMatlib/tem` — TEM Electron Diffraction & Stereographic Projection
- **Relativistic Electron Optics & Mott-Bethe Scattering**: Exact relativistic de Broglie $\lambda_e(V)$ (80–300 kV) and Mott-Bethe electron atomic scattering factors $f_e(s)$ derived from Waasmaier-Kirfel tables.
- **SAED Pattern Simulation (`simulate_saed`)**: Arbitrary direct-lattice zone axis `[u v w]`, Ewald-sphere excitation error $s_g$, thin-foil $\operatorname{sinc}^2(\pi t s_g)$ relrod modulation, ZOLZ/HOLZ reflections, and exact space-group systematic absences.
- **Stereographic Projection & Wulff Net**: Plane normals `(hkl)` and lattice directions `[uvw]` across all 7 crystal systems, exact interplanar / inter-directional angles, and customizable Wulff net meridians/parallels.

### 5. `ks250206/moonMatlib/xafs` — Athena / Artemis Style XAFS (XANES & EXAFS)
- **Athena Normalization & XANES LCF**: Transmission $\ln(I_0/I_t)$ & fluorescence $I_f/I_0$ spectra, automatic derivative $E_0$ detection, pre-edge linear / post-edge polynomial normalization & flattening, and constrained XANES Linear Combination Fitting (`fit_xanes_lcf`).
- **EXAFS Extraction, FT & Artemis Multi-Shell Fitting**: AUTOBK-style $R_{\text{bkg}}$-constrained cubic spline background extraction (`extract_exafs`), Hanning / Kaiser-Bessel / Sine / Tukey windowed $k \to R$ Fourier transform (`forward_ft_exafs`), and multi-shell EXAFS fitting in both **$k$-space** (`fit_exafs_kspace`) and **$R$-space** (`fit_exafs_rspace`) via `curvefit`.

### 6. `ks250206/moonMatlib/xrr` — Parratt XRR & NRR Multilayer Reflectometry
- **Exact Parratt (1954) + Névot-Croce (1980) Engine**: Complex wavevector recursion with Gaussian interfacial roughness, optical-constant $(\delta, \beta)$ & crystal-structure SLD calculation (including NIST coherent neutron scattering lengths $b_c$), resolution smearing $\Delta q_z/q_z$, smooth `erf` SLD depth profiles (`compute_sld_profile`), and log-/linear-residual multilayer fitting (`fit_reflectivity`).

### 7. `ks250206/moonMatlib/afm` — AFM Surface Metrology
- **Gwyddion-Style Leveling & Artifact Removal**: Global 2D plane (`level_plane`) and polynomial (`level_polynomial`) leveling, row-by-row median/polynomial alignment (`align_rows_median`, `align_rows_poly`), horizontal scar removal (`remove_scars`), and GSF/ASCII grid I/O.
- **Quantitative Surface Analysis**: ISO 25178 roughness ($S_a, S_q, S_z, S_p, S_v, S_{sk}, S_{ku}$), arbitrary line profiles & atomic step-height measurement, 4-connected grain/island segmentation, and height-height correlation function $H(r)$ ($\xi, \alpha$).

### 8. `ks250206/moonMatlib/sem` — SEM Micrograph & Particle/Grain Analysis
- **Image I/O & Filtering**: Direct PNG/JPEG/TIFF/BMP decoding via `riantr/moonbit_image`, separable Gaussian blur, median filter, percentile contrast stretching, Sobel edge magnitude, Otsu & $O(N)$ adaptive thresholding, binary morphology (erode/dilate/open/close/fill_holes).
- **Particle & ASTM Grain Size**: Connected-component particle analysis ($d_{\text{eq}}$, area, Cauchy-Crofton perimeter & circularity, ellipse major/minor axes, D10/D50/D90, log-normal size fit, area fraction) and **ASTM E112 Heyn linear intercept grain size** (`heyn_grain_size`).

### 9. `ks250206/moonMatlib/eis` — Electrochemical Impedance Spectroscopy (EIS)
- **Composable Equivalent-Circuit AST & CNLS Fitting**: `Resistor`, `Capacitor`, `Inductor`, `Cpe`, `WarburgSemiInf`, `WarburgFiniteShort`, `WarburgFiniteOpen`, `Series`, `Parallel`; Randles & Dual-RC Li-ion battery CNLS fitting (`fit_randles`, `fit_dual_rc`).
- **Lin-KK & DRT**: Linear Kramers-Kronig causality/stability validation (`kramers_kronig_check`) and Tikhonov-regularized **Distribution of Relaxation Times (DRT)** inversion (`compute_drt`).

### 10. `ks250206/moonMatlib/raman` — Raman & FTIR Vibrational Spectroscopy
- **Preprocessing & Multi-Peak Deconvolution**: Whitaker-Hayes cosmic-ray despiking (`despike_whitaker_hayes`), AsLS & SNIP baseline subtraction, Savitzky-Golay smoothing, and `Lorentzian` / `Gaussian` / `PseudoVoigt` / **Breit-Wigner-Fano (`BwfFano`)** fitting (`fit_raman`).
- **Materials Physics**: Stokes/anti-Stokes thermometry, graphene $I_D/I_G$ & Cançado crystallite size $L_a$ / defect distance $L_D$, and Silicon biaxial stress gauge.

### 11. `ks250206/moonMatlib/plot` — Publication-Quality Plotting (Nature / ACS)
- **Journal Presets**: Exact physical dimensions (`mm` → `pt`) for `NatureSingle` (89 mm), `NatureDouble` (183 mm), `AcsSingle` (84.7 mm), `AcsDouble` (177.8 mm), and `Presentation`.
- **Scientific Styling**: Colorblind-safe NPG and Okabe-Ito/ACS palettes, Viridis / Inferno / GwyddionGold / Grayscale colormaps, 4-sided closed frames with inward major/minor ticks, Heckbert nice numbers, and `<tspan>` scientific markup (`_{sub}`, `^{sup}`, `*{italic}`).
- **Domain Plotters & Multi-Panel Composer**:
  - **VESTA-style 3D→2D Crystal Renderer** (`render_crystal_structure_svg`): `repeat` & arbitrary `FractionalBounds`, `UnitCellBox` (`SingleUnitCell`/`SupercellBox`/`Both`), crystallographic `[u v w]` camera (`view_along`), 3D convex-hull coordination polyhedra, specular spheres, ORTEP 50% ADP ellipsoids, `(a, b, c)` triad.
  - **Complete Characterization Plot Suite**: Rietveld XRD, 2D **RSM** heatmaps with relaxation lines, **PDF $G(r)$**, **Williamson-Hall**, **XPS**, **TEM SAED** & **Stereograms**, **XAFS** ($\mu(E)$, $k^n\chi(k)$, $|\chi(R)|$), **Parratt XRR/NRR** with SLD inset, **AFM** topography, **SEM** micrographs & size histograms, **EIS** Nyquist & DRT, and **Raman** deconvolution — all composable via `compose_figure_svg`.
- **Multi-Format Export (Pure MoonBit, zero external tools)**: Export any figure to **SVG**, **PDF 1.4**, **EPS 3.0**, and high-DPI **PNG / TIFF / JPEG / BMP**.

## Target & OS Support

All packages are **Pure MoonBit** with zero mandatory C FFI dependencies.

| Package | `wasm-gc` | `wasm` (linear) | `js` (Browser / Node) | `native` (Linux / macOS / Windows) | Notes |
| --- | :---: | :---: | :---: | :---: | --- |
| `crystal`, `xrd`, `xps`, `tem`, `xafs`, `xrr`, `afm`, `eis`, `raman` | ✅ | ✅ | ✅ | ✅ Linux (x86_64/arm64), macOS (arm64/x86_64), Windows (x86_64) | 100% pure MoonBit |
| `sem`, `plot` | ✅ | ❌ | ✅ | ✅ Linux (x86_64/arm64), macOS (arm64/x86_64), Windows (x86_64) | Uses `riantr/moonbit_image` (`+native+js+wasm-gc`); in-memory `String`/`Bytes` APIs work in browser too |
| `examples/pub_figure` | ✅* | ❌ | ✅* | ✅ Linux / macOS / Windows | `*` File export uses `moonbitlang/x/fs` (Native / Node.js) |

## Documentation (MDX Reference Book — EN / JA)

Bilingual English & Japanese documentation built with **Astro Starlight (MDX + KaTeX)** lives in [`site/`](site/) and deploys automatically to GitHub Pages via [`.github/workflows/pages.yml`](.github/workflows/pages.yml).

```bash
cd site && npm ci && npm run dev
```

## Example

```bash
# Output SVG to stdout
moon run examples/pub_figure --target native > figure.svg

# Export all formats (figure.{svg,pdf,eps,png,tiff,jpg})
moon run examples/pub_figure --target native -- figure
```

## Architecture & Roadmap

See [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md).

## Development

```bash
moon check --target wasm-gc --deny-warn
moon check --target js --deny-warn
moon check --target native --deny-warn
moon test --target wasm-gc
moon test --target js
moon test --target native
```
