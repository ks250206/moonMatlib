name = "ks250206/moonMatlib"

version = "0.1.0"

readme = "README.md"

repository = "https://github.com/ks250206/moonMatlib"

license = "MIT"

keywords = [
  "materials-science",
  "crystallography",
  "space-group",
  "xrd",
  "rietveld",
  "xps",
  "xafs",
  "xrr",
  "tem",
  "afm",
  "sem",
  "eis",
  "raman",
  "scientific-plotting",
]

description = "Pure MoonBit materials science library: 230 space-group crystallography, XRD Rietveld/Le Bail/PDF/RSM, XRR/NRR, TEM, XPS, XAFS, Raman, EIS, AFM, SEM, and publication-quality plotting."

preferred_target = "wasm-gc"

import {
  "CXREN/CBAKD@0.1.0",
  "qchen-fdii-cardc/nlopt4m@0.1.0",
  "Qjoy127/moonspectralprep@0.2.0",
  "Quietcatalpa/kdtree@0.2.0",
  "yyyt0807/curvefit@0.2.1",
  "moonbitlang/x@0.5.10",
  "riantr/moonbit_image@0.3.15",
}
