///|
/// Pure MoonBit Electrochemistry & Battery Analytics package (`ks250206/moonMatlib/electrochem`):
/// - Galvanostatic battery cycling metrics (capacity, CE, specific energy Wh/kg, EE, mean voltage, hysteresis)
/// - Differential capacity (`dQ/dV`) and differential voltage (`dV/dQ`) via uniform resampling & Savitzky-Golay differentiation
/// - Cyclic voltammetry (CV) peak analysis, temperature-dependent Randles-Sevcik diffusion, Dunn capacitive/diffusive separation, and power-law b-value
/// - Electrocatalysis: iR drop compensation, RHE potential conversion, Butler-Volmer Tafel analysis, overpotential at target current density, and C_dl / ECSA roughness factor
/// - GITT (Galvanostatic Intermittent Titration Technique): Weppner-Huggins chemical diffusion coefficient & E vs sqrt(t) linearity

///|
/// Faraday constant `F` in `C / mol` (SI 2019 exact CODATA value).
pub const FARADAY_C_MOL : Double = @units.FARADAY

///|
/// Universal molar gas constant `R` in `J / (mol * K)` (SI 2019 exact CODATA value).
pub const GAS_CONST_J_MOL_K : Double = @units.GAS_CONSTANT_R

///|
const LN_10 : Double = @numeric.LN_10

///|
const PI : Double = @numeric.PI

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
/// Numerically stable Ordinary Least Squares linear regression `y = slope * x + intercept`
/// via `@stats.linregress`. Returns `(slope, intercept, r_squared)`.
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
  if n == 2 {
    let dx = xs[1] - xs[0]
    if 0.5 * dx * dx <= 1.0e-30 {
      raise FitFailed(
        "linear regression failed: x values have zero variance (all identical)",
      )
    }
    let slope = (ys[1] - ys[0]) / dx
    let intercept = ys[0] - slope * xs[0]
    return (slope, intercept, 1.0)
  }
  let reg = @stats.linregress(xs, ys) catch {
    @numeric.InvalidInput(_) =>
      raise FitFailed(
        "linear regression failed: x values have zero variance (all identical)",
      )
    err => raise FitFailed("linear regression failed: \{err}")
  }
  let r_squared = if reg.r_value == 0.0 && reg.slope.abs() <= 1.0e-15 {
    let mut ss_res = 0.0
    for i = 0; i < n; i = i + 1 {
      let resid = ys[i] - (reg.slope * xs[i] + reg.intercept)
      ss_res += resid * resid
    }
    if ss_res <= 1.0e-30 {
      1.0
    } else {
      0.0
    }
  } else {
    @numeric.clamp(reg.r_value * reg.r_value, 0.0, 1.0)
  }
  (reg.slope, reg.intercept, r_squared)
}
