///|
/// GPU / Multi-Threaded SIMD Batch Gaussian Peak Fitting for Raman Hyperspectral Maps
/// powered by `moonScienceCore/gpu::batch_fit_gaussian1d`.

///|
/// Fitted single-peak Gaussian parameters for a spatial Raman hyperspectral map:
/// `I(x) = amplitude * exp(-0.5 * ((x - center) / sigma)^2) + background`.
#derive(Debug)
pub struct GaussianMapFitResult {
  amplitudes : Array[Double]
  centers_cm1 : Array[Double]
  fwhms_cm1 : Array[Double]
  backgrounds : Array[Double]
  backend : String
}

///|
/// Fits a batch of `n_spectra` Raman spectra sharing the same Raman shift grid `shift_cm1`
/// simultaneously on WebGPU (or multi-threaded SIMD / pure CPU fallback) via `@gpu.batch_fit_gaussian1d`.
///
/// - `spectra_intensities`: array of `n_spectra` intensity arrays, each of length `shift_cm1.length()`.
/// - `initial_peaks`: per-spectrum initial `(amplitude, center_cm1, fwhm_cm1, background)`.
pub fn batch_fit_gaussian_map(
  shift_cm1 : Array[Double],
  spectra_intensities : Array[Array[Double]],
  initial_peaks : Array[(Double, Double, Double, Double)],
  max_iter? : Int = 25,
  prefer_gpu? : Bool = true,
) -> GaussianMapFitResult raise RamanError {
  let n_pts = shift_cm1.length()
  let n_spec = spectra_intensities.length()
  if n_pts < 4 {
    raise InvalidSpectrum(
      "batch_fit_gaussian_map: shift_cm1 requires at least 4 points",
    )
  }
  if n_spec == 0 || initial_peaks.length() != n_spec {
    raise InvalidSpectrum(
      "batch_fit_gaussian_map: spectra_intensities and initial_peaks must be non-empty and equal length",
    )
  }
  if max_iter <= 0 {
    raise InvalidRange("batch_fit_gaussian_map: max_iter must be > 0")
  }
  for k = 0; k < n_pts; k = k + 1 {
    if shift_cm1[k].is_nan() || shift_cm1[k].is_inf() {
      raise InvalidSpectrum(
        "batch_fit_gaussian_map: non-finite shift_cm1 at index \{k}",
      )
    }
  }
  let y_flat = Array::make(n_spec * n_pts, 0.0)
  let init_flat = Array::make(n_spec * 4, 0.0)
  let fwhm_to_sigma = 1.0 / (2.0 * (2.0 * @math.ln(2.0)).sqrt())
  for s = 0; s < n_spec; s = s + 1 {
    let ys = spectra_intensities[s]
    if ys.length() != n_pts {
      raise InvalidSpectrum(
        "batch_fit_gaussian_map: spectrum \{s} length \{ys.length()} != \{n_pts}",
      )
    }
    let off = s * n_pts
    for k = 0; k < n_pts; k = k + 1 {
      let v = ys[k]
      if v.is_nan() || v.is_inf() {
        raise InvalidSpectrum(
          "batch_fit_gaussian_map: non-finite intensity at spectrum \{s}, channel \{k}",
        )
      }
      y_flat[off + k] = v
    }
    let (amp, mu, fwhm, bg) = initial_peaks[s]
    if amp.is_nan() || amp.is_inf() ||
      mu.is_nan() || mu.is_inf() ||
      fwhm.is_nan() || fwhm.is_inf() ||
      bg.is_nan() || bg.is_inf() {
      raise InvalidRange(
        "batch_fit_gaussian_map: non-finite initial peak parameter at spectrum \{s}",
      )
    }
    if fwhm <= 0.0 {
      raise InvalidRange(
        "batch_fit_gaussian_map: initial FWHM must be > 0 at spectrum \{s}",
      )
    }
    init_flat[s * 4] = amp
    init_flat[s * 4 + 1] = mu
    init_flat[s * 4 + 2] = fwhm * fwhm_to_sigma
    init_flat[s * 4 + 3] = bg
  }
  let ctx = @gpu.GpuContext::new(prefer_gpu~)
  let x_buf = @gpu.GpuBuffer::from_doubles(ctx, shift_cm1) catch {
    _ => raise FitFailed("batch_fit_gaussian_map: failed to upload shift_cm1")
  }
  defer x_buf.destroy()
  let y_buf = @gpu.GpuBuffer::from_doubles(ctx, y_flat) catch {
    _ => raise FitFailed("batch_fit_gaussian_map: failed to upload spectra")
  }
  defer y_buf.destroy()
  let p_buf = @gpu.GpuBuffer::from_doubles(ctx, init_flat) catch {
    _ => raise FitFailed("batch_fit_gaussian_map: failed to upload initial_peaks")
  }
  defer p_buf.destroy()
  let fitted = @gpu.batch_fit_gaussian1d(
    ctx,
    x_buf,
    y_buf,
    n_spec,
    n_pts,
    p_buf,
    max_iter~,
  ) catch {
    _ => raise FitFailed("batch_fit_gaussian_map: GPU batch fitting failed")
  }
  defer fitted.destroy()
  let out = fitted.to_doubles() catch {
    _ => raise FitFailed("batch_fit_gaussian_map: failed to read back parameters")
  }
  let sigma_to_fwhm = 2.0 * (2.0 * @math.ln(2.0)).sqrt()
  let amplitudes = Array::make(n_spec, 0.0)
  let centers_cm1 = Array::make(n_spec, 0.0)
  let fwhms_cm1 = Array::make(n_spec, 0.0)
  let backgrounds = Array::make(n_spec, 0.0)
  for s = 0; s < n_spec; s = s + 1 {
    amplitudes[s] = out[s * 4]
    centers_cm1[s] = out[s * 4 + 1]
    fwhms_cm1[s] = out[s * 4 + 2].abs() * sigma_to_fwhm
    backgrounds[s] = out[s * 4 + 3]
  }
  {
    amplitudes,
    centers_cm1,
    fwhms_cm1,
    backgrounds,
    backend: ctx.device_info(),
  }
}
