///|
/// Pure MoonBit Raman & FTIR Vibrational Spectroscopy package:
/// - `RamanSpectrum` (Raman shift cm^-1 or wavelength nm conversion)
/// - Preprocessing: Whitaker-Hayes (2018) cosmic-ray despiking, AsLS & SNIP baselines, Savitzky-Golay smoothing
/// - Multi-peak lineshapes & deconvolution: Lorentzian, Gaussian, Pseudo-Voigt, and Breit-Wigner-Fano (BWF/Fano)
/// - Materials physics helpers: Stokes/anti-Stokes thermometry, Graphene D/G Cançado defect analysis, Si biaxial stress

///|
const FOUR_LN2 : Double = 2.772588722239781

///|
/// Exact SI 2019 second radiation constant `h * c / k_B` in `cm * K`.
const SECOND_RADIATION_CM_K : Double = 1.4387768775039338

///|
/// Errors raised by Raman spectrum construction, preprocessing, fitting, and physical analysis.
#derive(Eq, Debug)
pub(all) suberror RamanError {
  InvalidSpectrum(String)
  InvalidRange(String)
  FitFailed(String)
}

///|
/// Raman or FTIR vibrational spectrum stored in strictly ascending Raman shift (`cm^-1`) order.
#derive(Debug)
pub(all) struct RamanSpectrum {
  shift_cm1 : Array[Double]
  intensity : Array[Double]
  laser_nm : Double
}

///|
/// Constructs a `RamanSpectrum` from `(shift_cm1, intensity)` arrays (accepting either ascending
/// or descending axis order and normalizing to strictly ascending order).
pub fn RamanSpectrum::new(
  shift_cm1 : Array[Double],
  intensity : Array[Double],
  laser_nm~ : Double = 532.0,
) -> RamanSpectrum raise RamanError {
  let n = shift_cm1.length()
  if n < 2 || n != intensity.length() {
    raise InvalidSpectrum(
      "Raman spectrum requires at least 2 points with matching shift_cm1 and intensity lengths",
    )
  }
  if laser_nm <= 0.0 || laser_nm.is_nan() || laser_nm.is_inf() {
    raise InvalidSpectrum("laser_nm must be positive and finite")
  }
  let descending = shift_cm1[0] > shift_cm1[n - 1]
  let xs = Array::make(n, 0.0)
  let ys = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let src = if descending { n - 1 - i } else { i }
    let x = shift_cm1[src]
    let y = intensity[src]
    if x.is_nan() || x.is_inf() || y.is_nan() || y.is_inf() {
      raise InvalidSpectrum(
        "non-finite shift or intensity value at index \{src}",
      )
    }
    xs[i] = x
    ys[i] = y
    if i > 0 && xs[i] <= xs[i - 1] {
      raise InvalidSpectrum(
        "shift_cm1 axis must be strictly monotonic (duplicate or unsorted value at index \{i})",
      )
    }
  }
  { shift_cm1: xs, intensity: ys, laser_nm, }
}

///|
/// Constructs a `RamanSpectrum` by converting scattered wavelengths `wavelength_nm` (nm)
/// into Raman shift `Delta_nu (cm^-1) = 1e7 * (1 / laser_nm - 1 / wavelength_nm)`.
pub fn RamanSpectrum::from_wavelength_nm(
  wavelength_nm : Array[Double],
  intensity : Array[Double],
  laser_nm : Double,
) -> RamanSpectrum raise RamanError {
  let n = wavelength_nm.length()
  if n < 2 || n != intensity.length() {
    raise InvalidSpectrum(
      "wavelength_nm and intensity must have at least 2 matching points",
    )
  }
  if laser_nm <= 0.0 || laser_nm.is_nan() || laser_nm.is_inf() {
    raise InvalidSpectrum("laser_nm must be positive and finite")
  }
  let inv_laser = 1.0e7 / laser_nm
  let shifts = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let wl = wavelength_nm[i]
    if wl <= 0.0 || wl.is_nan() || wl.is_inf() {
      raise InvalidSpectrum("wavelength_nm must be positive and finite")
    }
    shifts[i] = inv_laser - 1.0e7 / wl
  }
  RamanSpectrum::new(shifts, intensity, laser_nm~)
}

///|
pub fn RamanSpectrum::length(self : RamanSpectrum) -> Int32 {
  self.shift_cm1.length()
}

///|
/// Crops the spectrum to the inclusive Raman shift window `[min_shift, max_shift]`.
pub fn RamanSpectrum::crop(
  self : RamanSpectrum,
  min_shift : Double,
  max_shift : Double,
) -> RamanSpectrum raise RamanError {
  if min_shift >= max_shift || min_shift.is_nan() || max_shift.is_nan() {
    raise InvalidRange("crop requires min_shift < max_shift")
  }
  let xs : Array[Double] = []
  let ys : Array[Double] = []
  for i = 0; i < self.length(); i = i + 1 {
    let x = self.shift_cm1[i]
    if x >= min_shift && x <= max_shift {
      xs.push(x)
      ys.push(self.intensity[i])
    }
  }
  if xs.length() < 2 {
    raise InvalidRange(
      "fewer than 2 spectral points inside requested crop range",
    )
  }
  RamanSpectrum::new(xs, ys, laser_nm=self.laser_nm)
}

///|
/// Generates a uniformly spaced Raman shift grid in ascending order from `start` to `stop`.
pub fn shift_grid(
  start : Double,
  stop : Double,
  step : Double,
) -> Array[Double] raise RamanError {
  if step <= 0.0 ||
    stop <= start ||
    step.is_nan() ||
    start.is_nan() ||
    stop.is_nan() {
    raise InvalidRange("shift_grid requires step > 0 and stop > start")
  }
  let n = ((stop - start) / step + 1.0e-9).floor().to_int() + 1
  if n < 2 {
    raise InvalidRange("shift_grid produced fewer than 2 points")
  }
  Array::makei(n, fn(i) { start + i.to_double() * step })
}

///|
fn median_of(values : Array[Double]) -> Double {
  let sorted = values.copy()
  sorted.sort()
  let n = sorted.length()
  if n == 0 {
    return 0.0
  }
  if n % 2 == 1 {
    sorted[n / 2]
  } else {
    0.5 * (sorted[n / 2 - 1] + sorted[n / 2])
  }
}

///|
/// Whitaker-Hayes (2018) modified Z-score cosmic-ray spike removal.
///
/// Computes the modified Z-score of the first-difference series
/// `z[i] = 0.6745 * (nabla_y[i] - median(nabla_y)) / MAD(nabla_y)`, detects narrow
/// cosmic-ray excursions exceeding `z_threshold` (paired opposite-sign jumps within
/// narrow spike width or isolated boundary spikes), and replaces spiked channels with
/// the local mean of clean neighbors in `[i - half_window, i + half_window]`.
pub fn despike_whitaker_hayes(
  spec : RamanSpectrum,
  z_threshold~ : Double = 6.0,
  half_window~ : Int32 = 3,
) -> RamanSpectrum raise RamanError {
  if z_threshold <= 0.0 || z_threshold.is_nan() || z_threshold.is_inf() {
    raise InvalidRange("z_threshold must be positive and finite")
  }
  if half_window < 1 {
    raise InvalidRange("half_window must be >= 1")
  }
  let n = spec.length()
  if n < 3 {
    return RamanSpectrum::new(
      spec.shift_cm1,
      spec.intensity,
      laser_nm=spec.laser_nm,
    )
  }
  let y = spec.intensity
  let m = n - 1
  let diff = Array::makei(m, fn(i) { y[i + 1] - y[i] })
  let med = median_of(diff)
  let abs_dev = Array::makei(m, fn(i) { (diff[i] - med).abs() })
  let mut mad = median_of(abs_dev)
  if mad <= 1.0e-15 {
    // Fallback for piecewise-constant synthetic spectra where >50% of diffs are identical
    let mut sum_dev = 0.0
    for v in abs_dev {
      sum_dev += v
    }
    let mean_dev = sum_dev / m.to_double()
    mad = if mean_dev > 1.0e-15 { 0.6745 * mean_dev } else { 1.0 }
  }
  let z = Array::makei(m, fn(i) { 0.6745 * (diff[i] - med) / mad })
  let is_spike = Array::make(n, false)
  // Maximum channel width for a cosmic-ray spike (typically 1-2 channels; capped by half_window)
  let max_spike_width = if half_window < 2 { half_window } else { 2 }
  for i = 0; i < m; i = i + 1 {
    let sharp_up = z[i] > z_threshold &&
      (i == 0 || z[i] - z[i - 1] > z_threshold)
    let sharp_down = z[i] < -z_threshold &&
      (i == 0 || z[i] - z[i - 1] < -z_threshold)
    if sharp_up {
      // Positive cosmic-ray spike: sharp upward discontinuity at i followed closely by sharp downward discontinuity at j
      let j_max = if i + max_spike_width < m {
        i + max_spike_width
      } else {
        m - 1
      }
      for j = i + 1; j <= j_max; j = j + 1 {
        let exit_down = z[j] < -z_threshold &&
          (j + 1 >= m || z[j + 1] - z[j] > z_threshold)
        if exit_down {
          for k = i + 1; k <= j; k = k + 1 {
            is_spike[k] = true
          }
          break
        }
      }
    } else if sharp_down {
      // Negative dropout spike: sharp downward discontinuity at i followed closely by sharp upward discontinuity at j
      let j_max = if i + max_spike_width < m {
        i + max_spike_width
      } else {
        m - 1
      }
      for j = i + 1; j <= j_max; j = j + 1 {
        let exit_up = z[j] > z_threshold &&
          (j + 1 >= m || z[j + 1] - z[j] < -z_threshold)
        if exit_up {
          for k = i + 1; k <= j; k = k + 1 {
            is_spike[k] = true
          }
          break
        }
      }
    }
  }
  // Check isolated single-channel spikes at the spectrum endpoints
  if z[0].abs() > z_threshold && (m < 2 || z[1].abs() <= z_threshold) {
    is_spike[0] = true
  }
  if z[m - 1].abs() > z_threshold && (m < 2 || z[m - 2].abs() <= z_threshold) {
    is_spike[n - 1] = true
  }
  let out = y.copy()
  for i = 0; i < n; i = i + 1 {
    if is_spike[i] {
      let lo = if i - half_window > 0 { i - half_window } else { 0 }
      let hi = if i + half_window < n - 1 { i + half_window } else { n - 1 }
      let mut sum = 0.0
      let mut count = 0
      for j = lo; j <= hi; j = j + 1 {
        if !is_spike[j] {
          sum += y[j]
          count += 1
        }
      }
      if count > 0 {
        out[i] = sum / count.to_double()
      }
    }
  }
  RamanSpectrum::new(spec.shift_cm1, out, laser_nm=spec.laser_nm)
}

///|
/// Estimates an Asymmetric Least Squares (AsLS) baseline via `Qjoy127/moonspectralprep`.
pub fn estimate_baseline_asls(
  spec : RamanSpectrum,
  lam~ : Double = 1.0e5,
  p~ : Double = 0.01,
  max_iterations~ : Int32 = 50,
  tolerance~ : Double = 1.0e-6,
) -> Array[Double] raise RamanError {
  let sp = @spectral.spectrum(spec.shift_cm1, spec.intensity) catch {
    e => raise InvalidSpectrum("AsLS spectrum conversion failed: \{e}")
  }
  let opts = @spectral.iteration_options(
    lambda=lam,
    max_iterations~,
    tolerance~,
  )
  let res = @spectral.asls(sp, asymmetry=p, options=opts) catch {
    e => raise FitFailed("AsLS baseline estimation failed: \{e}")
  }
  res.baseline
}

///|
/// Subtracts an Asymmetric Least Squares (AsLS) fluorescence/background baseline via `@spectral.asls`.
pub fn subtract_baseline_asls(
  spec : RamanSpectrum,
  lam~ : Double = 1.0e5,
  p~ : Double = 0.01,
) -> RamanSpectrum raise RamanError {
  let sp = @spectral.spectrum(spec.shift_cm1, spec.intensity) catch {
    e => raise InvalidSpectrum("AsLS spectrum conversion failed: \{e}")
  }
  let opts = @spectral.iteration_options(lambda=lam, max_iterations=50)
  let res = @spectral.asls(sp, asymmetry=p, options=opts) catch {
    e => raise FitFailed("AsLS baseline subtraction failed: \{e}")
  }
  RamanSpectrum::new(spec.shift_cm1, res.corrected, laser_nm=spec.laser_nm)
}

///|
/// Estimates a SNIP (Statistics-sensitive Non-linear Iterative Peak-clipping) baseline via `@spectral.snip`.
pub fn estimate_baseline_snip(
  spec : RamanSpectrum,
  half_window~ : Int32 = 30,
  decreasing~ : Bool = true,
  count_transform~ : Bool = false,
) -> Array[Double] raise RamanError {
  let sp = @spectral.spectrum(spec.shift_cm1, spec.intensity) catch {
    e => raise InvalidSpectrum("SNIP spectrum conversion failed: \{e}")
  }
  let res = @spectral.snip(sp, half_window~, decreasing~, count_transform~) catch {
    e => raise FitFailed("SNIP baseline estimation failed: \{e}")
  }
  res.baseline
}

///|
/// Subtracts a SNIP baseline via `@spectral.snip`.
pub fn subtract_baseline_snip(
  spec : RamanSpectrum,
  half_window~ : Int32 = 30,
) -> RamanSpectrum raise RamanError {
  let sp = @spectral.spectrum(spec.shift_cm1, spec.intensity) catch {
    e => raise InvalidSpectrum("SNIP spectrum conversion failed: \{e}")
  }
  let res = @spectral.snip(
    sp,
    half_window~,
    decreasing=true,
    count_transform=false,
  ) catch {
    e => raise FitFailed("SNIP baseline subtraction failed: \{e}")
  }
  RamanSpectrum::new(spec.shift_cm1, res.corrected, laser_nm=spec.laser_nm)
}

///|
/// Savitzky-Golay local polynomial smoothing via `@spectral.local_polynomial`.
pub fn smooth_savgol(
  spec : RamanSpectrum,
  window_length~ : Int32 = 9,
  poly_order~ : Int32 = 3,
) -> RamanSpectrum raise RamanError {
  let sp = @spectral.spectrum(spec.shift_cm1, spec.intensity) catch {
    e =>
      raise InvalidSpectrum("Savitzky-Golay spectrum conversion failed: \{e}")
  }
  let filtered = @spectral.local_polynomial(
    sp,
    window=window_length,
    degree=poly_order,
    derivative=0,
  ) catch {
    e => raise InvalidRange("Savitzky-Golay smoothing failed: \{e}")
  }
  RamanSpectrum::new(spec.shift_cm1, filtered.values, laser_nm=spec.laser_nm)
}

///|
/// Vibrational peak lineshape models.
#derive(Eq, Debug)
pub(all) enum RamanPeakShape {
  Lorentzian
  Gaussian
  PseudoVoigt
  /// Breit-Wigner-Fano (BWF / Fano) asymmetric peak for metallic / plasmon-phonon coupled modes:
  /// `I(w) = A * (1 + (w - w0) / (q * gamma))^2 / (1 + ((w - w0) / gamma)^2)` where `gamma = fwhm / 2`.
  BwfFano
}

///|
/// Specification of a single Raman peak (amplitude-parameterized with analytic area helper).
#derive(Eq, Debug)
pub(all) struct RamanPeakSpec {
  name : String
  shape : RamanPeakShape
  /// Peak center position `w0` in `cm^-1`.
  center : Double
  /// Peak amplitude `A` at `w = w0`.
  amplitude : Double
  /// Full width at half maximum `fwhm = 2 * gamma` in `cm^-1`.
  fwhm : Double
  /// Pseudo-Voigt Lorentzian fraction `eta in [0, 1]` (used for `PseudoVoigt`).
  eta : Double
  /// BWF / Fano asymmetry parameter `1 / q` (used for `BwfFano`; `0` recovers symmetric Lorentzian).
  inv_q : Double
  /// If `true`, refine `eta` (for `PseudoVoigt`) or `inv_q` (for `BwfFano`) during `fit_raman`.
  refine_shape : Bool
}

///|
pub fn RamanPeakSpec::lorentzian(
  name : String,
  center : Double,
  amplitude : Double,
  fwhm : Double,
) -> RamanPeakSpec {
  {
    name,
    shape: Lorentzian,
    center,
    amplitude,
    fwhm,
    eta: 1.0,
    inv_q: 0.0,
    refine_shape: false,
  }
}

///|
pub fn RamanPeakSpec::gaussian(
  name : String,
  center : Double,
  amplitude : Double,
  fwhm : Double,
) -> RamanPeakSpec {
  {
    name,
    shape: Gaussian,
    center,
    amplitude,
    fwhm,
    eta: 0.0,
    inv_q: 0.0,
    refine_shape: false,
  }
}

///|
pub fn RamanPeakSpec::pseudo_voigt(
  name : String,
  center : Double,
  amplitude : Double,
  fwhm : Double,
  eta~ : Double = 0.5,
  refine_eta~ : Bool = true,
) -> RamanPeakSpec {
  {
    name,
    shape: PseudoVoigt,
    center,
    amplitude,
    fwhm,
    eta,
    inv_q: 0.0,
    refine_shape: refine_eta,
  }
}

///|
pub fn RamanPeakSpec::bwf_fano(
  name : String,
  center : Double,
  amplitude : Double,
  fwhm : Double,
  inv_q~ : Double = -0.1,
  refine_inv_q~ : Bool = true,
) -> RamanPeakSpec {
  {
    name,
    shape: BwfFano,
    center,
    amplitude,
    fwhm,
    eta: 1.0,
    inv_q,
    refine_shape: refine_inv_q,
  }
}

///|
/// Evaluates a single Raman peak lineshape at Raman shift `w` (`cm^-1`).
pub fn eval_raman_peak(peak : RamanPeakSpec, w : Double) -> Double {
  eval_peak_raw(
    peak.shape,
    w,
    peak.center,
    peak.amplitude,
    peak.fwhm,
    peak.eta,
    peak.inv_q,
  )
}

///|
fn eval_peak_raw(
  shape : RamanPeakShape,
  w : Double,
  center : Double,
  amplitude : Double,
  fwhm : Double,
  eta : Double,
  inv_q : Double,
) -> Double {
  let gamma = 0.5 * fwhm
  if gamma <= 0.0 {
    return 0.0
  }
  let dx = w - center
  let u = dx / gamma
  match shape {
    Lorentzian => amplitude / (1.0 + u * u)
    Gaussian => {
      let s = dx / fwhm
      amplitude * @math.exp(-FOUR_LN2 * s * s)
    }
    PseudoVoigt => {
      let e = if eta < 0.0 { 0.0 } else if eta > 1.0 { 1.0 } else { eta }
      let lor = 1.0 / (1.0 + u * u)
      let s = dx / fwhm
      let gau = @math.exp(-FOUR_LN2 * s * s)
      amplitude * (e * lor + (1.0 - e) * gau)
    }
    BwfFano => {
      let num = 1.0 + inv_q * u
      amplitude * (num * num) / (1.0 + u * u)
    }
  }
}

///|
/// Analytic integrated area for symmetric lineshapes (`Lorentzian`, `Gaussian`, `PseudoVoigt`).
/// For `BwfFano`, returns the Lorentzian core area `A * pi * fwhm / 2` (note that the raw
/// BWF wings approach `A * (1/q)^2` as `|w| -> infinity`; use numerical integration on a finite
/// window for total BWF area).
pub fn RamanPeakSpec::analytic_area(self : RamanPeakSpec) -> Double {
  let lor_area = 0.5 * @math.PI * self.amplitude * self.fwhm
  let gau_area = self.amplitude * self.fwhm * (@math.PI / FOUR_LN2).sqrt()
  match self.shape {
    Lorentzian => lor_area
    Gaussian => gau_area
    PseudoVoigt => {
      let e = if self.eta < 0.0 {
        0.0
      } else if self.eta > 1.0 {
        1.0
      } else {
        self.eta
      }
      e * lor_area + (1.0 - e) * gau_area
    }
    BwfFano => lor_area
  }
}

///|
/// Simulates a composite Raman spectrum from `peaks` over `shift_cm1`.
pub fn simulate_raman(
  shift_cm1 : Array[Double],
  peaks : Array[RamanPeakSpec],
  laser_nm~ : Double = 532.0,
) -> RamanSpectrum raise RamanError {
  let n = shift_cm1.length()
  if n < 2 {
    raise InvalidSpectrum("simulate_raman requires at least 2 shift points")
  }
  for peak in peaks {
    if peak.fwhm <= 0.0 || peak.fwhm.is_nan() || peak.amplitude.is_nan() {
      raise InvalidRange("peak '\{peak.name}' has invalid fwhm or amplitude")
    }
  }
  let y = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let w = shift_cm1[i]
    let mut s = 0.0
    for peak in peaks {
      s += eval_raman_peak(peak, w)
    }
    y[i] = s
  }
  RamanSpectrum::new(shift_cm1, y, laser_nm~)
}

///|
/// Estimated standard deviations (1-sigma uncertainties) for a fitted Raman peak.
#derive(Eq, Debug)
pub(all) struct RamanPeakEsd {
  center : Double
  amplitude : Double
  fwhm : Double
  eta : Double
  inv_q : Double
}

///|
/// Result of multi-peak Raman spectral deconvolution via `@curvefit.solve`.
#derive(Debug)
pub(all) struct RamanFitResult {
  converged : Bool
  peaks : Array[RamanPeakSpec]
  peak_esds : Array[RamanPeakEsd]
  peak_areas : Array[Double]
  y_calc : Array[Double]
  components : Array[Array[Double]]
  residuals : Array[Double]
  r_squared : Double
  reduced_chi_sq : Double
}

///|
fn trapz(x : Array[Double], y : Array[Double]) -> Double {
  let mut area = 0.0
  for i = 0; i + 1 < x.length(); i = i + 1 {
    area += 0.5 * (y[i] + y[i + 1]) * (x[i + 1] - x[i])
  }
  area
}

///|
fn map_curvefit_err(e : @curvefit.FitError) -> String {
  match e {
    @curvefit.InvalidParameter(m) => "invalid parameter: \{m}"
    @curvefit.InvalidOptions(m) => "invalid options: \{m}"
    @curvefit.InvalidData(m) => "invalid data: \{m}"
    @curvefit.InvalidResidual(m) => "invalid residual: \{m}"
    @curvefit.InvalidJacobian(m) => "invalid jacobian: \{m}"
  }
}

///|
/// Multi-peak nonlinear least-squares Raman deconvolution via `@curvefit.solve`.
/// Optionally removes an AsLS baseline before fitting when `subtract_baseline` is `true`.
pub fn fit_raman(
  spec : RamanSpectrum,
  initial_peaks : Array[RamanPeakSpec],
  subtract_baseline~ : Bool = false,
) -> RamanFitResult raise RamanError {
  if initial_peaks.is_empty() {
    raise InvalidRange("fit_raman requires at least one initial peak")
  }
  let target_spec = if subtract_baseline {
    subtract_baseline_asls(spec)
  } else {
    spec
  }
  let x = target_spec.shift_cm1
  let y_obs = target_spec.intensity
  let n = x.length()
  let n_peaks = initial_peaks.length()
  let x_min = x[0]
  let x_max = x[n - 1]
  let x_span = x_max - x_min

  let params : Array[@curvefit.Parameter] = []
  for k = 0; k < n_peaks; k = k + 1 {
    let pk = initial_peaks[k]
    if pk.fwhm <= 0.0 || pk.amplitude < 0.0 {
      raise InvalidRange(
        "peak '\{pk.name}' requires fwhm > 0 and amplitude >= 0",
      )
    }
    let window = if 4.0 * pk.fwhm > 80.0 { 4.0 * pk.fwhm } else { 80.0 }
    let mut c_lo = pk.center - window
    let mut c_hi = pk.center + window
    if c_lo < x_min && pk.center >= x_min {
      c_lo = x_min
    }
    if c_hi > x_max && pk.center <= x_max {
      c_hi = x_max
    }
    let amp_scale = if pk.amplitude > 1.0e-3 { pk.amplitude } else { 1.0 }
    let fwhm_max = if x_span > 2.0 * pk.fwhm { x_span } else { 2.0 * pk.fwhm }
    params.push(
      @curvefit.parameter(
        "p\{k}_center",
        pk.center,
        lower=c_lo,
        upper=c_hi,
        scale=if pk.fwhm > 1.0 { pk.fwhm } else { 1.0 },
      ),
    )
    params.push(
      @curvefit.parameter("p\{k}_amp", pk.amplitude, lower=0.0, scale=amp_scale),
    )
    params.push(
      @curvefit.parameter(
        "p\{k}_fwhm",
        pk.fwhm,
        lower=1.0e-3,
        upper=fwhm_max,
        scale=pk.fwhm,
      ),
    )
    let refine_eta = match pk.shape {
      PseudoVoigt => pk.refine_shape
      _ => false
    }
    let eta0 = if pk.eta < 0.0 {
      0.0
    } else if pk.eta > 1.0 {
      1.0
    } else {
      pk.eta
    }
    params.push(
      @curvefit.parameter(
        "p\{k}_eta",
        eta0,
        lower=0.0,
        upper=1.0,
        fixed=!refine_eta,
        scale=0.1,
      ),
    )
    let refine_inv_q = match pk.shape {
      BwfFano => pk.refine_shape
      _ => false
    }
    params.push(
      @curvefit.parameter(
        "p\{k}_inv_q",
        pk.inv_q,
        lower=-2.0,
        upper=2.0,
        fixed=!refine_inv_q,
        scale=0.1,
      ),
    )
  }

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let res = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let w = x[i]
      let mut model = 0.0
      for k = 0; k < n_peaks; k = k + 1 {
        let off = 5 * k
        model += eval_peak_raw(
          initial_peaks[k].shape,
          w,
          p[off],
          p[off + 1],
          p[off + 2],
          p[off + 3],
          p[off + 4],
        )
      }
      res[i] = model - y_obs[i]
    }
    res
  }

  let base_opts = @curvefit.default_options()
  let opts : @curvefit.Options = {
    ..base_opts,
    max_iterations: 400,
    max_evaluations: 15000,
    gradient_tolerance: 1.0e-12,
    step_tolerance: 1.0e-12,
    cost_tolerance: 1.0e-14,
  }
  let fit = match @curvefit.solve(params, residual_fn, options=opts) {
    Ok(r) => r
    Err(e) => raise FitFailed("Raman peak fit failed: \{map_curvefit_err(e)}")
  }

  let fitted_peaks : Array[RamanPeakSpec] = []
  let peak_esds : Array[RamanPeakEsd] = []
  let peak_areas : Array[Double] = []
  let components : Array[Array[Double]] = []
  let y_calc = Array::make(n, 0.0)
  for k = 0; k < n_peaks; k = k + 1 {
    let off = 5 * k
    let pk : RamanPeakSpec = {
      name: initial_peaks[k].name,
      shape: initial_peaks[k].shape,
      center: fit.values[off],
      amplitude: fit.values[off + 1],
      fwhm: fit.values[off + 2],
      eta: fit.values[off + 3],
      inv_q: fit.values[off + 4],
      refine_shape: initial_peaks[k].refine_shape,
    }
    let esd : RamanPeakEsd = match fit.standard_errors {
      Some(se) =>
        {
          center: se[off],
          amplitude: se[off + 1],
          fwhm: se[off + 2],
          eta: se[off + 3],
          inv_q: se[off + 4],
        }
      None => { center: 0.0, amplitude: 0.0, fwhm: 0.0, eta: 0.0, inv_q: 0.0, }
    }
    let comp = Array::makei(n, fn(i) { eval_raman_peak(pk, x[i]) })
    for i = 0; i < n; i = i + 1 {
      y_calc[i] += comp[i]
    }
    let area = match pk.shape {
      BwfFano => trapz(x, comp)
      _ => pk.analytic_area()
    }
    fitted_peaks.push(pk)
    peak_esds.push(esd)
    peak_areas.push(area)
    components.push(comp)
  }

  let residuals = Array::makei(n, fn(i) { y_obs[i] - y_calc[i] })
  let mut sse = 0.0
  let mut sum_y = 0.0
  for i = 0; i < n; i = i + 1 {
    sse += residuals[i] * residuals[i]
    sum_y += y_obs[i]
  }
  let mean_y = sum_y / n.to_double()
  let mut sst = 0.0
  for i = 0; i < n; i = i + 1 {
    let d = y_obs[i] - mean_y
    sst += d * d
  }
  let r_squared = if sst > 0.0 { 1.0 - sse / sst } else { 1.0 }
  let active_count = @curvefit.active_indices(params).length()
  let dof = n - active_count
  let reduced_chi_sq = if dof > 0 { sse / dof.to_double() } else { sse }

  {
    converged: fit.termination.converged(),
    peaks: fitted_peaks,
    peak_esds,
    peak_areas,
    y_calc,
    components,
    residuals,
    r_squared,
    reduced_chi_sq,
  }
}

///|
/// Computes local sample temperature `T` (Kelvin) from the Stokes / anti-Stokes
/// Raman intensity ratio:
/// `I_S / I_AS = ((nu_0 - Delta_nu) / (nu_0 + Delta_nu))^p * exp(h * c * Delta_nu / (k_B * T))`,
/// where `p = 3` by default (`photon_counting = true`, standard photon-counting CCD detectors,
/// since radiated power scales as `omega^4` and dividing by photon energy `h*omega` gives photon rate `~ omega^3`)
/// or `p = 4` (`photon_counting = false`, radiometric power/energy detectors).
pub fn stokes_antistokes_temperature_k(
  shift_cm1 : Double,
  i_stokes : Double,
  i_antistokes : Double,
  laser_nm~ : Double = 532.0,
  photon_counting~ : Bool = true,
) -> Double raise RamanError {
  if shift_cm1 <= 0.0 ||
    i_stokes <= 0.0 ||
    i_antistokes <= 0.0 ||
    laser_nm <= 0.0 ||
    shift_cm1.is_nan() ||
    i_stokes.is_nan() ||
    i_antistokes.is_nan() ||
    laser_nm.is_nan() {
    raise InvalidRange(
      "stokes_antistokes_temperature_k requires positive shift_cm1, intensities, and laser_nm",
    )
  }
  let nu0 = 1.0e7 / laser_nm
  if shift_cm1 >= nu0 {
    raise InvalidRange("Raman shift cannot exceed laser wavenumber")
  }
  let ratio = i_stokes / i_antistokes
  let freq_ratio = (nu0 + shift_cm1) / (nu0 - shift_cm1)
  let freq_exp = if photon_counting { 3.0 } else { 4.0 }
  let denom = @math.ln(ratio) + freq_exp * @math.ln(freq_ratio)
  if denom <= 0.0 {
    raise InvalidRange(
      "unphysical Stokes/anti-Stokes ratio yields non-positive temperature",
    )
  }
  SECOND_RADIATION_CM_K * shift_cm1 / denom
}

///|
/// Graphene / sp2-carbon defect metrics derived from D and G band intensities.
#derive(Eq, Debug)
pub(all) struct GrapheneDefectMetrics {
  /// `I_D / I_G` intensity (or integrated area) ratio.
  id_ig_ratio : Double
  /// In-plane crystallite size `L_a` (nm) via Cançado et al., Appl. Phys. Lett. 88, 163106 (2006):
  /// `L_a (nm) = 2.4e-10 * lambda_nm^4 * (I_D / I_G)^(-1)`.
  crystallite_size_la_nm : Double
  /// Inter-defect distance `L_D` (nm) in the low-defect regime via Cançado et al., Nano Lett. 11, 3190 (2011):
  /// `L_D (nm) = sqrt(1.8e-9 * lambda_nm^4 * (I_D / I_G)^(-1))`.
  l_d_nm : Double
  /// Point defect density `n_D (cm^-2) = 1e14 / (pi * L_D^2)`.
  defect_density_cm2 : Double
}

///|
/// Computes graphene defect metrics (`I_D / I_G`, Cançado 2006 crystallite size `L_a`,
/// Cançado 2011 inter-defect distance `L_D`, and defect density `n_D`) from D and G areas.
pub fn graphene_defect_analysis(
  id_area : Double,
  ig_area : Double,
  laser_nm~ : Double = 532.0,
) -> GrapheneDefectMetrics raise RamanError {
  if id_area <= 0.0 ||
    ig_area <= 0.0 ||
    laser_nm <= 0.0 ||
    id_area.is_nan() ||
    ig_area.is_nan() ||
    laser_nm.is_nan() {
    raise InvalidRange(
      "graphene_defect_analysis requires positive id_area, ig_area, and laser_nm",
    )
  }
  let ratio = id_area / ig_area
  let lam2 = laser_nm * laser_nm
  let lam4 = lam2 * lam2
  let la_nm = 2.4e-10 * lam4 / ratio
  let ld_sq = 1.8e-9 * lam4 / ratio
  let ld_nm = ld_sq.sqrt()
  let n_d = 1.0e14 / (@math.PI * ld_sq)
  {
    id_ig_ratio: ratio,
    crystallite_size_la_nm: la_nm,
    l_d_nm: ld_nm,
    defect_density_cm2: n_d,
  }
}

///|
/// Computes silicon (001) biaxial in-plane stress (`sigma_xx = sigma_yy`) in MPa from the
/// Raman optical phonon shift (`sigma_MPa = -250.0 * (measured_shift_cm1 - ref_shift_cm1)`,
/// De Wolf, Semicond. Sci. Technol. 11, 139 (1996); unstressed Si reference `520.7 cm^-1`).
/// Positive values indicate tensile stress; negative values indicate compressive stress.
pub fn silicon_biaxial_stress_mpa(
  measured_shift_cm1 : Double,
  ref_shift_cm1~ : Double = 520.7,
) -> Double {
  -250.0 * (measured_shift_cm1 - ref_shift_cm1)
}

///|
/// Computes silicon [100] uniaxial stress in MPa from the Raman optical phonon shift
/// (`sigma_MPa = -434.0 * (measured_shift_cm1 - ref_shift_cm1)`, De Wolf 1996;
/// unstressed Si reference `520.7 cm^-1`).
/// Positive values indicate tensile stress; negative values indicate compressive stress.
pub fn silicon_uniaxial_stress_mpa(
  measured_shift_cm1 : Double,
  ref_shift_cm1~ : Double = 520.7,
) -> Double {
  -434.0 * (measured_shift_cm1 - ref_shift_cm1)
}
