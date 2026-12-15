# moonMatlib v0.3.0 Architecture & Package Layout

## Design Principles

- **Pure MoonBit (cross-target & cross-OS)**: Zero mandatory native C FFI so the exact same codebase runs identically on **Native (Linux x86\_64/arm64, macOS Apple Silicon/Intel, Windows x86\_64)**, **Wasm-GC**, **Wasm (linear)** (17 of 19 packages), and **JavaScript**.
- **MIT-compatible dependency stack (unified on `ks250206/moonScienceCore@0.4.0`)**:
  - `ks250206/moonScienceCore@0.4.0` (MIT): unified Pure MoonBit scientific computing core — v0.3.0 delegates foundational numerical kernels directly to `moonScienceCore` (−2,500+ duplicate LOC eliminated): 3D vectors & dense linear algebra (`vector` `Vec3`, `matrix` `Mat3`/`Matrix`, `linalg`), nonlinear optimization & Lawson–Hanson NNLS (`optimize`), bounded curve fitting with covariance/ESD diagnostics (`fit`), signal & spectral preprocessing (`signal`: Savitzky-Golay, AsLS, SNIP, Shirley, Tougaard, 2D Gaussian/median filters), special functions (`special`: Faddeeva $w(z)$, `erfcx`, `erf`), B-spline & 1D interpolation (`interpolate`), flat-buffer periodic k-d tree & N-D lower convex hull (`spatial`: `LowerConvexHullND`), complex arithmetic, FFT, Chirp-Z & Kramers–Kronig (`complex`, `fft`: `czt`, `kramers_kronig`), numerical integration (`integrate`), root finding (`roots`), statistics, online OLS, dual-Gram PCA & scaling (`stats`: `OnlineLinRegress`, `StandardScaler`, `pca`), Gaussian Process Bayesian optimization (`bayes`), CODATA physical constants (`units`), floating-point utilities (`numeric`), and delimited XY parsing (`io`: `parse_xy_columns`).
  - `moonbitlang/x@0.5.10` (Apache-2.0): `rational` (exact rational arithmetic for symmetry-operation translations in `crystal`); `fs` (CLI file I/O in `examples/pub_figure`).
  - `riantr/moonbit_image@0.3.15` (MIT): Pure MoonBit PNG/TIFF/JPEG/BMP image encoding/decoding (`sem`, `plot`).

## Target & OS Compatibility Matrix

| Packages | `wasm-gc` | `wasm` (linear) | `js` | `native` (Linux / macOS / Windows) |
| :--- | :---: | :---: | :---: | :---: |
| `composition`, `thermo`, `discovery`, `crystal`, `xrd`, `xrr`, `tem`, `xps`, `xafs`, `raman`, `optics`, `eis`, `electrochem`, `thermal`, `mechanics`, `sorption`, `afm` (**17 packages**) | ✅ | ✅ | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (Apple Silicon `arm64`/Intel `x86_64`), Windows (`x86_64`) |
| `sem`, `plot` (**2 packages**, depend on `riantr/moonbit_image`) | ✅ | ❌ | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (Apple Silicon `arm64`/Intel `x86_64`), Windows (`x86_64`) |

## Layered Acyclic Package Graph (19 Packages, Layers 0–4)

- **Layer 0** (zero internal `moonMatlib` deps): `composition`, `xps`, `raman`, `optics`, `eis`, `electrochem`, `thermal`, `sorption`, `afm`, `sem`
- **Layer 1**: `crystal` (→ `composition`), `thermo` (→ `composition`), `xafs` (→ `composition`)
- **Layer 2**: `xrd` (→ `crystal`), `xrr` (→ `crystal`), `mechanics` (→ `crystal`), `discovery` (→ `composition`, `crystal`)
- **Layer 3**: `tem` (→ `crystal`, `xrd`)
- **Layer 4**: `plot` (→ all 18 domain packages + `riantr/moonbit_image`)

## Package Architecture Summary

### 1. Composition, Thermodynamics & Discovery (`composition`, `thermo`, `discovery`)
- **`composition`**: Chemical formula parser (nested groups, hydrates, fractional stoichiometries), Hill/anonymous/markup formatting, periodic elemental table, Shannon ionic radii, oxidation-state inference, solid-state synthesis precursor batch balancing, Goldschmidt & Bartel perovskite tolerance factors, HEA descriptors, and 132-feature Magpie vectors.
- **`thermo`**: Arbitrary-dimension (N-D) convex-hull phase diagrams ($E_{\text{hull}}$, decomposition reactions, chemical potentials), grand-potential open-element hulls, battery intercalation voltage profiles, aqueous $E$–pH Pourbaix diagrams with water stability lines, Redlich–Kister solution miscibility gaps, and Ellingham oxide equilibria.
- **`discovery`**: Composition & crystal-structure featurizers (Magpie + radial/bond descriptors), `StandardScaler`, PCA dimensionality reduction, Gaussian Process $k$-fold cross-validation, pool & continuous simplex Bayesian optimization (`ExpectedImprovement`, `UpperConfidenceBound`, `ProbabilityOfImprovement`), and multi-objective Pareto front extraction with hypervolume.

### 2. Diffraction & Structure (`crystal`, `xrd`, `xrr`, `tem`)
- **`crystal`**: General triclinic lattice & reciprocal-space geometry (`Vec3`, `Lattice`), exact rational `SymOp`, all 230 space groups / 530 ITC settings (exhaustively verified), 3,467 Wyckoff positions, anisotropic ADPs (`AnisoU`, `SiteAdpConstraint`), Niggli reduction & P1 space-group auto-detection, crystal chemistry (coordination polyhedra, BVS), `CrystalStructure::composition` interop, and CIF 1.1 / VASP POSCAR / Quantum ESPRESSO `pw.x` / EXTXYZ I/O.
- **`xrd`**: Waasmaier–Kirfel form factors, kinematical diffraction, single- & multi-phase space-group-constrained Rietveld refinement (isotropic & anisotropic ADPs, Hill–Howard quantification), Le Bail decomposition, Scherrer & Williamson–Hall, 2D epitaxial RSM + relaxation analysis, X-ray PDF $G(r)$, and XY/XRDML parsers.
- **`xrr`**: Exact Parratt (1954) recursion with Névot–Croce interfacial roughness, X-ray optical constants & NIST coherent neutron scattering lengths, `Layer::from_structure`, smooth SLD depth profiles, and multilayer reflectivity fitting.
- **`tem`**: Relativistic electron wavelength $\lambda_e(V)$, Mott–Bethe electron scattering factors, zone-axis SAED simulation with Ewald excitation errors and thin-foil relrods, 7-crystal-system stereographic projections, and Wulff nets.

### 3. Spectroscopy & Optics (`xps`, `xafs`, `raman`, `optics`)
- **`xps`**: Linear, iterative Shirley, and Tougaard backgrounds; Faddeeva Voigt, CasaXPS GL/SGL, and Doniach–Šunjić lineshapes; spin–orbit doublet constraints; Scofield RSF atomic-% quantification; XY & VAMAS ISO 14976 parsers.
- **`xafs`**: Transmission/fluorescence normalization & $E_0$ detection, XANES LCF, AUTOBK spline EXAFS extraction, windowed FT, `feffNNNN.dat` parsing, and Artemis-style multi-shell $k$- and $R$-space fitting.
- **`raman`**: Whitaker–Hayes cosmic-ray despiking, AsLS & SNIP baselines, Savitzky–Golay smoothing, Lorentzian/Gaussian/PseudoVoigt/BWF-Fano fitting, Stokes/anti-Stokes thermometry, graphene Cançado $L_a/L_D$, and Si biaxial/uniaxial stress.
- **`optics`**: UV-Vis & Kubelka–Munk diffuse reflectance, automated Tauc optical bandgap & Urbach tail fitting, Drude/Lorentz/Tauc–Lorentz/Cauchy/Sellmeier dispersion models, Kramers–Kronig transforms, and Abeles transfer-matrix (TMM) multilayer reflectance/transmittance simulation & thickness fitting.

### 4. Electrochemistry, Thermal, Mechanics & Sorption (`eis`, `electrochem`, `thermal`, `mechanics`, `sorption`)
- **`eis`**: Composable equivalent-circuit AST (`R`, `C`, `L`, `CPE`, Warburg), Randles & Dual-RC CNLS fitting, Boukamp/Schönleber Lin-KK validation, and Tikhonov-regularized NNLS DRT inversion.
- **`electrochem`**: Galvanostatic battery cycling & Coulombic efficiency, Savitzky–Golay $dQ/dV$ & $dV/dQ$, GITT solid-state diffusivity, CV Randles–Ševčík / Dunn capacitive separation / $b$-value / $C_{dl}$ ECSA, $iR$ compensation & RHE conversion, and Tafel / Butler–Volmer kinetics.
- **`thermal`**: TGA/DTG mass-loss step analysis, DSC peak enthalpy integration, polymer glass transition ($T_g$) & crystallinity %, sapphire-method $C_p$, Kissinger activation energy, and Flynn–Wall–Ozawa / KAS isoconversional kinetics.
- **`mechanics`**: Full $6 \times 6$ Voigt elastic stiffness & compliance tensors, Born stability diagnostics, Voigt–Reuss–Hill polycrystalline moduli, Vickers hardness correlations, directional Young's/shear/compressibility surfaces, acoustic Debye temperature (including `CrystalStructure` interop), engineering/true tensile properties, and Hollomon strain-hardening fits.
- **`sorption`**: Gas physisorption isotherm parsing & branch splitting ($\text{N}_2$ 77 K, Ar 87 K, $\text{CO}_2$ 273 K), Rouquerol-validated BET surface area, Harkins–Jura / Halsey $t$-plot micropore volume, Kelvin/BJH mesopore size distribution, and Langmuir/Freundlich/Sips/Dubinin–Radushkevich fits.

### 5. Microscopy & Publication Plots (`afm`, `sem`, `plot`)
- **`afm`**: Gwyddion GSF 1.0 binary & ASCII I/O, plane/polynomial leveling, row alignment, scar removal, ISO 25178 areal roughness, line profiles & step heights, grain segmentation, and height–height correlation $H(r)$.
- **`sem`**: Pure-MoonBit PNG/TIFF/JPEG/BMP decoding (`riantr/moonbit_image`), filtering, Otsu & adaptive thresholding, binary morphology, connected-component particle statistics (D10/D50/D90, log-normal fit), and ASTM E112 Heyn grain size.
- **`plot`**: Nature/ACS presets, NPG & Okabe–Ito palettes, VESTA-style 3D→2D crystal renderer (polyhedra & ORTEP ellipsoids), domain SVG plotters for all 18 analysis packages (including 14 v0.2.0 plotters, chemical species markup helpers `v02_species_markup` / `v02_species_markup_with_charge`, `PlotError`, and 30 `FigurePanel` variants in `compose_figure_svg`), and pure-MoonBit SVG, PDF 1.4, EPS 3.0, and high-DPI PNG/TIFF/JPEG/BMP export.
