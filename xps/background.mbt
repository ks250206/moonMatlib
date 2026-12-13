///|
/// XPS background subtraction models:
/// - Linear
/// - Iterative Shirley (1972) with optional smart clamping and endpoint averaging
/// - Tougaard (1989/1997) universal 2-parameter and 3-parameter cross-section integral

///|
#derive(Debug)
pub struct BackgroundResult {
  kind : BackgroundKind
  baseline : Array[Double]
  corrected : Array[Double]
  iterations : Int32
  converged : Bool
}

///|
fn endpoint_averages(y : Array[Double], avg_points : Int32) -> (Double, Double) {
  let n = y.length()
  let k = if avg_points < 1 {
    1
  } else if avg_points > n / 2 {
    n / 2
  } else {
    avg_points
  }
  let mut low_sum = 0.0
  let mut high_sum = 0.0
  for i = 0; i < k; i = i + 1 {
    low_sum += y[i]
    high_sum += y[n - 1 - i]
  }
  (low_sum / k.to_double(), high_sum / k.to_double())
}

///|
/// Linear background connecting low-BE and high-BE endpoints (with optional endpoint averaging).
pub fn linear_background(
  spectrum : XpsSpectrum,
  endpoint_avg~ : Int32 = 1,
) -> BackgroundResult {
  let be = spectrum.binding_energy
  let y = spectrum.intensity
  let n = be.length()
  let (y_low, y_high) = endpoint_averages(y, endpoint_avg)
  let e0 = be[0]
  let span = be[n - 1] - e0
  let base = Array::makei(n, fn(i) {
    let t = if span.abs() > 1.0e-12 { (be[i] - e0) / span } else { 0.0 }
    y_low + t * (y_high - y_low)
  })
  let corr = Array::makei(n, fn(i) { y[i] - base[i] })
  {
    kind: Linear,
    baseline: base,
    corrected: corr,
    iterations: 1,
    converged: true,
  }
}

///|
/// Iterative Shirley (1972) background calculation.
/// Note: `spectrum.binding_energy` is stored in ascending order, so `index 0` is low BE
/// (high kinetic energy, lower background) and `index n-1` is high BE (low kinetic energy,
/// higher inelastic background).
/// `B(E_i) = I_low + (I_high - I_low) * [int_{E_min}^{E_i} (I - B) dE] / [int_{E_min}^{E_max} (I - B) dE]`.
pub fn shirley_background(
  spectrum : XpsSpectrum,
  max_iterations~ : Int32 = 100,
  tolerance~ : Double = 1.0e-6,
  endpoint_avg~ : Int32 = 1,
  smart~ : Bool = false,
) -> BackgroundResult raise XpsError {
  if max_iterations < 1 || tolerance <= 0.0 {
    raise InvalidBackground("max_iterations must be >= 1 and tolerance > 0")
  }
  let be = spectrum.binding_energy
  let y = spectrum.intensity
  let n = be.length()
  let (y_low, y_high) = endpoint_averages(y, endpoint_avg)
  // Initialize with flat baseline at y_low (standard Proctor-Sherwood initialization)
  let base = Array::make(n, y_low)
  let next = Array::make(n, y_low)
  let cum = Array::make(n, 0.0)
  let mut converged = false
  let mut iters = 0
  for iter = 1; iter <= max_iterations; iter = iter + 1 {
    iters = iter
    cum[0] = 0.0
    for i = 1; i < n; i = i + 1 {
      let de = be[i] - be[i - 1]
      let mut d0 = y[i - 1] - base[i - 1]
      let mut d1 = y[i] - base[i]
      if smart {
        if d0 < 0.0 {
          d0 = 0.0
        }
        if d1 < 0.0 {
          d1 = 0.0
        }
      }
      cum[i] = cum[i - 1] + 0.5 * (d0 + d1) * de
    }
    let total = cum[n - 1]
    if total.abs() < 1.0e-15 {
      // Degenerate zero-area spectrum: fall back to linear
      return linear_background(spectrum, endpoint_avg~)
    }
    let mut max_diff = 0.0
    let scale = (y_high - y_low).abs() + 1.0
    for i = 0; i < n; i = i + 1 {
      let mut b_new = y_low + (y_high - y_low) * (cum[i] / total)
      if smart && b_new > y[i] {
        b_new = y[i]
      }
      next[i] = b_new
      let diff = (b_new - base[i]).abs() / scale
      if diff > max_diff {
        max_diff = diff
      }
    }
    for i = 0; i < n; i = i + 1 {
      base[i] = next[i]
    }
    if max_diff <= tolerance {
      converged = true
      break
    }
  }
  let corr = Array::makei(n, fn(i) { y[i] - base[i] })
  {
    kind: Shirley,
    baseline: base,
    corrected: corr,
    iterations: iters,
    converged,
  }
}

///|
/// Tougaard universal inelastic cross-section parameters:
/// - 2-parameter universal (`d == 0.0`, metals/oxides, Tougaard 1989):
///   `K(T) = B * T / (C + T^2)^2` (algebraically identical to 3-parameter with `D = 4*C`).
/// - 3-parameter universal (`d > 0.0`, polymers/semiconductors, Tougaard 1997):
///   `K(T) = B * T / ((C - T^2)^2 + D * T^2)`.
#derive(Eq, Debug)
pub struct TougaardParams {
  /// Scaling factor B (eV^2). Typical universal value: 2866.0 eV^2.
  b : Double
  /// Parameter C (eV^2). Typical universal value: 1643.0 eV^2 (metals/oxides) or 551.0 eV^2 (polymers).
  c : Double
  /// Optional 3rd parameter D (eV^2). 0.0 selects the 2-parameter universal form; > 0.0 selects the 3-parameter form.
  d : Double
  /// If true, rescales `B` so the Tougaard background matches the high-BE endpoint intensity.
  auto_scale_b : Bool
}

///|
/// Standard 2-parameter Tougaard universal cross-section (metals & transition metal oxides).
pub fn TougaardParams::universal(
  b~ : Double = 2866.0,
  c~ : Double = 1643.0,
  d~ : Double = 0.0,
  auto_scale_b~ : Bool = true,
) -> TougaardParams {
  { b, c, d, auto_scale_b, }
}

///|
/// 3-parameter Tougaard cross-section tuned for polymers / organic materials (Tougaard 1997).
/// Peaks near energy loss `T ≈ 21.16 eV` (`C = 551 eV^2`, `D = 436 eV^2`).
pub fn TougaardParams::polymer(auto_scale_b~ : Bool = true) -> TougaardParams {
  { b: 1000.0, c: 551.0, d: 436.0, auto_scale_b, }
}

///|
fn tougaard_unit_kernel(t : Double, c : Double, d : Double) -> Double {
  if t <= 0.0 {
    return 0.0
  }
  let t2 = t * t
  let denom = if d > 0.0 {
    let diff = c - t2
    diff * diff + d * t2
  } else {
    let sum = c + t2
    sum * sum
  }
  if denom > 1.0e-18 {
    t / denom
  } else {
    0.0
  }
}

///|
/// Evaluates the Tougaard inelastic scattering cross-section `K(T)` (in `eV^-1`)
/// at energy loss `T >= 0` (eV).
pub fn tougaard_cross_section(
  energy_loss : Double,
  params : TougaardParams,
) -> Double {
  params.b * tougaard_unit_kernel(energy_loss, params.c, params.d)
}

///|
/// Tougaard (1989/1997) inelastic background calculation.
/// For each energy `E_i` (ascending BE), integrates over lower BE `E_j < E_i` (energy loss `T = E_i - E_j > 0`):
/// `B(E_i) = I_low + int_{E_min}^{E_i} K(E_i - E') * (I(E') - I_low) dE'`.
pub fn tougaard_background(
  spectrum : XpsSpectrum,
  params~ : TougaardParams = TougaardParams::universal(),
  endpoint_avg~ : Int32 = 1,
) -> BackgroundResult raise XpsError {
  if params.c <= 0.0 || params.d < 0.0 {
    raise InvalidBackground(
      "Tougaard parameter C must be positive and D must be non-negative",
    )
  }
  let be = spectrum.binding_energy
  let y = spectrum.intensity
  let n = be.length()
  let (y_low, y_high) = endpoint_averages(y, endpoint_avg)
  let raw_int = Array::make(n, 0.0)
  for i = 1; i < n; i = i + 1 {
    let ei = be[i]
    let mut acc = 0.0
    for j = 0; j < i; j = j + 1 {
      let t0 = ei - be[j]
      let t1 = ei - be[j + 1]
      let k0 = tougaard_unit_kernel(t0, params.c, params.d)
      let k1 = tougaard_unit_kernel(t1, params.c, params.d)
      let j0 = y[j] - y_low
      let j1 = y[j + 1] - y_low
      let de = be[j + 1] - be[j]
      acc += 0.5 * (k0 * j0 + k1 * j1) * de
    }
    raw_int[i] = acc
  }
  let b_eff = if params.auto_scale_b && raw_int[n - 1].abs() > 1.0e-15 {
    (y_high - y_low) / raw_int[n - 1]
  } else {
    params.b
  }
  let base = Array::makei(n, fn(i) { y_low + b_eff * raw_int[i] })
  let corr = Array::makei(n, fn(i) { y[i] - base[i] })
  {
    kind: Tougaard,
    baseline: base,
    corrected: corr,
    iterations: 1,
    converged: true,
  }
}
