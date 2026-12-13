///|
/// Errors raised by XRD simulation, profile evaluation, and Rietveld refinement.
#derive(Eq, Debug)
pub(all) suberror XrdError {
  UnknownScatterer(String)
  InvalidRadiation(String)
  InvalidRange(String)
  InvalidProfile(String)
  RefinementFailed(String)
}

///|
/// X-ray radiation sources (monochromatic or Ka1/Ka2 doublet).
#derive(Eq, Debug)
pub(all) enum Radiation {
  CuKa1
  CuKa2
  CuKa // Ka1 (1.540598 A, w=1.0) + Ka2 (1.544426 A, w=0.5)
  MoKa1
  MoKa // Ka1 (0.709300 A, w=1.0) + Ka2 (0.713590 A, w=0.5)
  CoKa1
  FeKa1
  Custom(Double)
  Doublet(Double, Double, Double) // (lambda1, lambda2, ratio2_over_1)
}

///|
/// Primary wavelength in Angstrom (Ka1 for doublets).
pub fn Radiation::wavelength_angstrom(self : Radiation) -> Double {
  match self {
    CuKa1 | CuKa => 1.540598
    CuKa2 => 1.544426
    MoKa1 | MoKa => 0.709300
    CoKa1 => 1.788965
    FeKa1 => 1.936042
    Custom(lambda) => lambda
    Doublet(l1, _, _) => l1
  }
}

///|
/// Returns `(wavelength_angstrom, relative_weight)` components (normalized so weights sum to 1).
pub fn Radiation::components(
  self : Radiation,
) -> Array[(Double, Double)] raise XrdError {
  match self {
    CuKa => [(1.540598, 2.0 / 3.0), (1.544426, 1.0 / 3.0)]
    MoKa => [(0.709300, 2.0 / 3.0), (0.713590, 1.0 / 3.0)]
    Doublet(l1, l2, ratio) => {
      if l1 <= 0.0 || l2 <= 0.0 || ratio < 0.0 {
        raise InvalidRadiation("invalid doublet wavelengths or ratio")
      }
      let norm = 1.0 + ratio
      [(l1, 1.0 / norm), (l2, ratio / norm)]
    }
    _ => {
      let l = self.wavelength_angstrom()
      if l <= 0.0 || l.is_nan() || l.is_inf() {
        raise InvalidRadiation("wavelength must be positive finite")
      }
      [(l, 1.0)]
    }
  }
}

///|
const DEG_TO_RAD : Double = 0.017453292519943295

///|
const RAD_TO_DEG : Double = 57.29577951308232
