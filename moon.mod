name = "ks250206/moonMatlib"

version = "0.4.0"

readme = "README.md"

repository = "https://github.com/ks250206/moonMatlib"

license = "MIT"

keywords = [
  "materials-science",
  "crystallography",
  "composition",
  "thermodynamics",
  "electrochemistry",
  "optics",
  "thermal-analysis",
  "mechanics",
  "sorption",
  "materials-discovery",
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

description = "Pure MoonBit materials science library: composition & descriptors, N-D phase diagrams/Pourbaix/Ellingham, crystallography (230 space groups), XRD/XRR/TEM/XPS/XAFS/Raman/EIS/AFM/SEM, electrochemistry, optics/TMM, TGA/DSC, elasticity/tensile, BET/BJH sorption, Bayesian materials discovery, and publication-quality plotting."

preferred_target = "wasm-gc"

import {
  "ks250206/moonScienceCore@0.6.0",
  "moonbitlang/x@0.5.10",
  "riantr/moonbit_image@0.3.15",
}
