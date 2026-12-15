///|
/// Pure MoonBit Electrochemistry & Battery Analytics package (`ks250206/moonMatlib/electrochem`):
/// - Galvanostatic battery cycling metrics (capacity, CE, specific energy Wh/kg, EE, mean voltage, hysteresis)
/// - Differential capacity (`dQ/dV`) and differential voltage (`dV/dQ`) via uniform resampling & Savitzky-Golay differentiation
/// - Cyclic voltammetry (CV) peak analysis, temperature-dependent Randles-Sevcik diffusion, Dunn capacitive/diffusive separation, and power-law b-value
/// - Electrocatalysis: iR drop compensation, RHE potential conversion, Butler-Volmer Tafel analysis, overpotential at target current density, and C_dl / ECSA roughness factor
/// - GITT (Galvanostatic Intermittent Titration Technique): Weppner-Huggins chemical diffusion coefficient & E vs sqrt(t) linearity

///|
/// Faraday constant `F` in `C / mol` (SI 2019 exact CODATA value).
pub const FARADAY_C_MOL : Double = 96485.33212

///|
/// Universal molar gas constant `R` in `J / (mol * K)` (SI 2019 exact CODATA value).
pub const GAS_CONST_J_MOL_K : Double = 8.314462618

///|
const LN_10 : Double = 2.302585092994046

///|
const PI : Double = 3.141592653589793

///|
/// Errors raised by electrochemistry data validation, parameter checks, and regression/fitting routines.
#derive(Eq, Debug)
pub(all) suberror ElectrochemError {
  InvalidData(String)
  InvalidParameter(String)
  FitFailed(String)
}

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn validate_finite_array(
  arr : Array[Double],
  name : String,
) -> Unit raise ElectrochemError {
  for i = 0; i < arr.length(); i = i + 1 {
    if !is_finite(arr[i]) {
      raise InvalidData("non-finite value in \{name} at index \{i}")
    }
  }
}

///|
fn validate_positive_finite(
  value : Double,
  name : String,
) -> Unit raise ElectrochemError {
  if !is_finite(value) || value <= 0.0 {
    raise InvalidParameter("\{name} must be positive and finite")
  }
}

///|
/// Numerically stable two-pass centered Ordinary Least Squares linear regression `y = slope * x + intercept`.
/// Returns `(slope, intercept, r_squared)`.
fn ols_linear_fit(
  xs : Array[Double],
  ys : Array[Double],
) -> (Double, Double, Double) raise ElectrochemError {
  let n = xs.length()
  if n < 2 || n != ys.length() {
    raise InvalidData(
      "linear regression requires at least 2 points with matching x and y lengths",
    )
  }
  let mut sum_x = 0.0
  let mut sum_y = 0.0
  for i = 0; i < n; i = i + 1 {
    sum_x += xs[i]
    sum_y += ys[i]
  }
  let nf = n.to_double()
  let mean_x = sum_x / nf
  let mean_y = sum_y / nf
  let mut sxx = 0.0
  let mut sxy = 0.0
  let mut syy = 0.0
  for i = 0; i < n; i = i + 1 {
    let dx = xs[i] - mean_x
    let dy = ys[i] - mean_y
    sxx += dx * dx
    sxy += dx * dy
    syy += dy * dy
  }
  if sxx <= 1.0e-30 {
    raise FitFailed(
      "linear regression failed: x values have zero variance (all identical)",
    )
  }
  let slope = sxy / sxx
  let intercept = mean_y - slope * mean_x
  let mut ss_res = 0.0
  for i = 0; i < n; i = i + 1 {
    let resid = ys[i] - (slope * xs[i] + intercept)
    ss_res += resid * resid
  }
  let r_squared = if syy <= 1.0e-30 {
    if ss_res <= 1.0e-30 {
      1.0
    } else {
      0.0
    }
  } else {
    let r2 = 1.0 - ss_res / syy
    if r2 < 0.0 {
      0.0
    } else if r2 > 1.0 {
      1.0
    } else {
      r2
    }
  }
  (slope, intercept, r_squared)
}
