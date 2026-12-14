///|
/// Errors raised by XPS spectrum processing, background subtraction, fitting, and quantification.
#derive(Eq, Debug)
pub(all) suberror XpsError {
  InvalidSpectrum(String)
  InvalidBackground(String)
  InvalidPeak(String)
  FitFailed(String)
  UnknownOrbital(String)
}

///|
/// Standard laboratory and HAXPES X-ray excitation sources.
#derive(Eq, Debug)
pub(all) enum XpsSource {
  AlKa // 1486.68 eV
  MgKa // 1253.64 eV
  AgLa // 2984.3 eV
  CrKa // 5414.7 eV
  Custom(Double)
}

///|
/// Photon energy `h * nu` in eV.
pub fn XpsSource::photon_energy_ev(self : XpsSource) -> Double {
  match self {
    AlKa => 1486.68
    MgKa => 1253.64
    AgLa => 2984.3
    CrKa => 5414.7
    Custom(e) => e
  }
}

///|
/// Supported XPS background models.
#derive(Eq, Debug)
pub(all) enum BackgroundKind {
  None
  Linear
  Shirley
  Tougaard
}

///|
/// XPS spectrum stored internally in strictly ascending binding energy (eV) order
/// for consistent numerical integration and fitting, while accepting either ascending
/// or conventional descending BE input axes.
#derive(Debug)
pub struct XpsSpectrum {
  binding_energy : Array[Double]
  intensity : Array[Double]
  source : XpsSource
}

///|
/// Creates an `XpsSpectrum` from `(binding_energy, intensity)` arrays (either ascending
/// or descending BE order). Automatically normalizes to strictly ascending BE order.
pub fn XpsSpectrum::new(
  binding_energy : Array[Double],
  intensity : Array[Double],
  source~ : XpsSource = AlKa,
) -> XpsSpectrum raise XpsError {
  let n = binding_energy.length()
  if n < 2 || n != intensity.length() {
    raise InvalidSpectrum(
      "spectrum must have at least 2 points and matching axis/intensity lengths",
    )
  }
  let descending = binding_energy[0] > binding_energy[n - 1]
  let be : Array[Double] = Array::make(n, 0.0)
  let iy : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let src_i = if descending { n - 1 - i } else { i }
    let e = binding_energy[src_i]
    let y = intensity[src_i]
    if e.is_nan() || e.is_inf() || y.is_nan() || y.is_inf() {
      raise InvalidSpectrum("non-finite energy or intensity value in spectrum")
    }
    be[i] = e
    iy[i] = y
    if i > 0 && be[i] <= be[i - 1] {
      raise InvalidSpectrum(
        "binding_energy axis must be strictly monotonic (duplicate or unsorted value at index \{i})",
      )
    }
  }
  { binding_energy: be, intensity: iy, source, }
}

///|
pub fn XpsSpectrum::length(self : XpsSpectrum) -> Int32 {
  self.binding_energy.length()
}

///|
/// Kinetic energy array `E_K = h*nu - E_B - work_function` (eV).
pub fn XpsSpectrum::kinetic_energy(
  self : XpsSpectrum,
  work_function~ : Double = 4.5,
) -> Array[Double] {
  let hv = self.source.photon_energy_ev()
  Array::makei(self.binding_energy.length(), fn(i) {
    hv - self.binding_energy[i] - work_function
  })
}

///|
/// Returns a copy of the spectrum shifted in binding energy by `delta_be` (eV)
/// (e.g. for adventitious carbon C 1s charge referencing).
pub fn XpsSpectrum::shift_energy(
  self : XpsSpectrum,
  delta_be : Double,
) -> XpsSpectrum {
  {
    binding_energy: Array::makei(self.binding_energy.length(), fn(i) {
      self.binding_energy[i] + delta_be
    }),
    intensity: self.intensity.copy(),
    source: self.source,
  }
}

///|
/// Charge-references the spectrum by shifting `measured_c1s_be` to `reference_be` (default 284.8 eV).
pub fn XpsSpectrum::calibrate_c1s(
  self : XpsSpectrum,
  measured_c1s_be : Double,
  reference_be~ : Double = 284.8,
) -> XpsSpectrum {
  self.shift_energy(reference_be - measured_c1s_be)
}

///|
/// Slices the spectrum to the inclusive binding-energy interval `[be_min, be_max]`.
pub fn XpsSpectrum::slice(
  self : XpsSpectrum,
  be_min : Double,
  be_max : Double,
) -> XpsSpectrum raise XpsError {
  let lo = if be_min < be_max { be_min } else { be_max }
  let hi = if be_min < be_max { be_max } else { be_min }
  let be : Array[Double] = []
  let iy : Array[Double] = []
  for i = 0; i < self.binding_energy.length(); i = i + 1 {
    let e = self.binding_energy[i]
    if e >= lo - 1.0e-12 && e <= hi + 1.0e-12 {
      be.push(e)
      iy.push(self.intensity[i])
    }
  }
  XpsSpectrum::new(be, iy, source=self.source)
}

///|
/// Savitzky-Golay smoothing (or physical-coordinate derivative) via `Qjoy127/moonspectralprep`.
pub fn XpsSpectrum::smooth_savgol(
  self : XpsSpectrum,
  window~ : Int32 = 7,
  degree~ : Int32 = 3,
  derivative~ : Int32 = 0,
) -> XpsSpectrum raise XpsError {
  let sp = @spectral.spectrum(self.binding_energy, self.intensity) catch {
    _ =>
      raise InvalidSpectrum(
        "failed to convert spectrum for Savitzky-Golay filter",
      )
  }
  let filtered = @spectral.local_polynomial(sp, window~, degree~, derivative~) catch {
    _ =>
      raise InvalidSpectrum(
        "Savitzky-Golay filtering failed (check window/degree)",
      )
  }
  XpsSpectrum::new(self.binding_energy, filtered.values, source=self.source)
}

///|
/// Generates a uniform binding-energy grid in ascending order from `be_min` to `be_max`.
pub fn binding_energy_grid(
  be_min : Double,
  be_max : Double,
  step : Double,
) -> Array[Double] raise XpsError {
  if step <= 0.0 || be_max <= be_min {
    raise InvalidSpectrum("invalid binding energy grid")
  }
  let n = ((be_max - be_min) / step + 1.0e-9).floor().to_int() + 1
  Array::makei(n, fn(i) { be_min + i.to_double() * step })
}
