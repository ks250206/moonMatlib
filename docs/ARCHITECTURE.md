# moonMatlib Architecture & Roadmap

## Design Principles

- **Pure MoonBit (cross-target)**: No mandatory native FFI so the same codebase runs on Native, Wasm/Wasm-GC (browser), and JS.
- **MIT-compatible dependency stack (Strategy A)**:
  - `yyyt0807/curvefit` (Apache-2.0): bounded nonlinear least squares, fixed/free parameters, analytic/numeric Jacobians, covariance & uncertainty diagnostics.
  - `qchen-fdii-cardc/nlopt4m` (Apache-2.0): QR-based Levenberg-Marquardt and global/constrained optimizers (DE/PSO/Nelder-Mead/SQP).
  - `CXREN/CBAKD` (Apache-2.0): zero-dependency dense linear algebra (LU, Cholesky, QR, SVD, symmetric eigensolver, `lstsq`).
  - `Qjoy127/moonspectralprep` (MIT): laboratory spectrum preprocessing (SNIP, AsLS/arPLS, Savitzky-Golay smoothing/derivatives).
  - `Quietcatalpa/kdtree` (MIT): exact k-d tree with periodic boundary support for neighbor/coordination analysis.
  - `moonbitlang/x/rational` (Apache-2.0): exact rational arithmetic for symmetry-operation translations.

## Package Layout & Phased Roadmap

### Phase 1: `crystal` — Crystallography, Space Groups & CIF
1. **Lattice & Geometry**: `(a, b, c, alpha, beta, gamma)` <-> 3x3 cell matrix, volume, metric tensor $G$, reciprocal lattice & $G^*$, fractional <-> Cartesian transforms, $d_{hkl}$ spacing.
2. **Exact Symmetry Operations**: `SymOp` represented by a 3x3 integer rotation matrix $W \in \mathbb{Z}^{3 \times 3}$ and exact rational translation $\mathbf{w} \in \mathbb{Q}^3$ (modulo 1), supporting composition, inversion, Jones faithful notation (`x, -y+1/2, z+1/4`), and group closure verification.
3. **Space Groups (230 groups / 530 ITC settings) & Wyckoff Positions**: Hall symbol parser & generator expansion (all 530 ITC settings verified by exhaustive group-closure, centering-coset, Laue-class, and Wyckoff-divisibility invariants), crystal system / Bravais lattice / Laue class / centrosymmetry derivation, exact 3,467-entry ITC Wyckoff letter & site-symmetry identification, and site-symmetry coordinate refinement constraints.
4. **Anisotropic Displacement Parameters (`AnisoU`)**: CIF $U_{ij}$ <-> dimensionless $\beta_{ij}$, Hamilton $U_{\text{eq}}$, Cartesian principal axes & positive-definiteness check, symmetry-operation tensor transforms $\beta' = W\beta W^T$, 6×6 nullspace site-symmetry ADP constraints, and Reynolds symmetrization.
5. **Niggli Reduction & P1 Space-Group Auto-Detection**: Krivy-Gruber / Grosse-Kunstleve Niggli reduction, integer HNF primitive cell extraction, Bravais holohedry search, P1 symmetry finder, 32 point-group classification, and exact Smith-Normal-Form origin-shift & 230 space-group identification with Wyckoff standardization.
6. **Crystal Chemistry, Periodic Neighbors & Multi-Format I/O**: Asymmetric unit -> full unit cell expansion (including $U_{ij}$ transformation), coordination polyhedra distortion metrics (Baur $D$, Hoppe ECoN, Robinson $\sigma^2$), Bond Valence Sum (BVS) validation, periodic k-d tree & triclinic neighbor search, and full parsers/writers for **CIF 1.1**, **VASP POSCAR/CONTCAR**, **Quantum ESPRESSO `pw.x` input/output**, and **Extended XYZ (`EXTXYZ`)**.

### Phase 2: `xrd` — Powder Diffraction, Rietveld, Le Bail & Total Scattering PDF
1. **Atomic & Physical Tables**: Elements/ions, Waasmaier-Kirfel / ITC $f_0(s)$ scattering coefficients, anomalous dispersion $f', f''$, characteristic wavelengths (Cu/Mo/Co/Fe $K\alpha_1, K\alpha_2$).
2. **Kinematical Diffraction Engine**: $hkl$ generation up to $2\theta_{\max}$ (respecting Laue symmetry & systematic absences), reflection multiplicity, complex structure factor $F_{hkl}$ with isotropic/anisotropic Debye-Waller factors, Lorentz-polarization factor, preferred orientation (March-Dollase).
3. **Profile & Background Functions**: Gaussian, Lorentzian, pseudo-Voigt, Thompson-Cox-Hastings (TCH-pV) with Caglioti $(U, V, W)$ + crystallite size/strain broadening, Finger-Cox-Jephcoat axial asymmetry, Chebyshev polynomial & SNIP (`moonspectralprep`) background.
4. **Rietveld & Le Bail Refinement Engine**: Space-group-constrained Rietveld refinement (lattice constraints by crystal system, special-position coordinate constraints, **symmetry-constrained anisotropic $U_{ij}$ ADP refinement**, multi-phase Hill-Howard quantification) + **Le Bail (1988)** structureless whole-pattern decomposition via `yyyt0807/curvefit`.
5. **Microstructure & Total Scattering PDF**: Scherrer crystallite size, Williamson-Hall (UDM) size/microstrain separation, TCH-pV microstructure extraction, and X-ray Pair Distribution Function $G(r)$ simulation with finite-$Q_{\max}$ sinc ripples and $Q_{\text{damp}}$.

### Phase 3: `xps` — X-ray Photoelectron Spectroscopy Analysis
1. **Spectrum Model & Preprocessing**: Binding/kinetic energy axis handling (monochromated Al $K\alpha$ / Mg $K\alpha$), smoothing & derivative helpers via `moonspectralprep`, charge referencing (e.g. C 1s shift).
2. **Background Models**: Linear, iterative Shirley, and Tougaard (universal 2/3-parameter cross-section) background subtraction.
3. **Peak Lineshapes & Special Functions**: Faddeeva $w(z)$ -> exact Voigt, GL(m) / SGL(m), Doniach-Sunjic & LA($\alpha, \beta, m$) asymmetric metal peaks.
4. **Constrained Multi-Peak Fitting & Quantification**: Spin-orbit doublet constraints (area ratio, $\Delta E$, linked FWHM), bounded nonlinear least squares via `yyyt0807/curvefit`, and atomic concentration quantification via Scofield/Wagner RSFs, plus XY/CSV/VAMAS parsers.

### Phase 4: `tem` — Electron Diffraction (SAED) & Stereographic Projection
1. **Relativistic Electron Scattering**: Exact relativistic $\lambda_e(V)$ and Mott-Bethe $f_e(s)$ from Waasmaier-Kirfel X-ray tables.
2. **SAED Simulation**: Zone-axis `[u v w]` kinematical diffraction with Ewald-sphere excitation errors $s_g$, thin-foil relrod weighting, and space-group extinctions.
3. **Stereographic Projection & Wulff Net**: All 7 crystal systems, plane normals `(hkl)` and directions `[uvw]`, interplanar/inter-directional angles, and Wulff net curves.

### Phase 5: `plot` — Publication-Quality Visualization & Multi-Format Export
1. **Domain Plotters**: VESTA-style 3D->2D crystal structure renderer (polyhedra + specular spheres + unit cell + ORTEP ellipsoids + triad), XRD Rietveld, XPS deconvolution, TEM SAED, stereographic projection, PDF $G(r)$, Williamson-Hall, and multi-panel `a, b, c, d` Nature/ACS composer.
2. **Pure-MoonBit Exporters**: SVG, PDF 1.4, EPS 3.0, and high-DPI antialiased PNG/TIFF/JPEG/BMP (`riantr/moonbit_image`).
