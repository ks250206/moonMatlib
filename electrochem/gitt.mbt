///|
/// Galvanostatic Intermittent Titration Technique (GITT) chemical diffusion analysis
/// using the exact Weppner-Huggins (1977) equation and `E` vs `sqrt(t)` linearity diagnostics.

///|
/// Single GITT current pulse with pulse duration `tau_s`, steady-state OCV change `delta_e_s_v`,
/// transient IR-corrected voltage change `delta_e_t_v`, and optional transient trace `(time_s, voltage_v)`.
#derive(Debug)
pub(all) struct GittPulse {
  tau_s : Double
  delta_e_s_v : Double
  delta_e_t_v : Double
  time_s : Array[Double]
  voltage_v : Array[Double]
}

///|
/// Constructs a validated `GittPulse`. `time_s` and `voltage_v` may be omitted (empty) if only
/// `tau_s`, `delta_e_s_v`, and `delta_e_t_v` are available.
pub fn GittPulse::new(
  tau_s : Double,
  delta_e_s_v : Double,
  delta_e_t_v : Double,
  time_s~ : Array[Double] = [],
  voltage_v~ : Array[Double] = [],
) -> GittPulse raise ElectrochemError {
  validate_positive_finite(tau_s, "tau_s")
  if !is_finite(delta_e_s_v) {
    raise InvalidData("delta_e_s_v must be finite")
  }
  if !is_finite(delta_e_t_v) || delta_e_t_v == 0.0 {
    raise InvalidData("delta_e_t_v must be finite and non-zero")
  }
  if time_s.length() != voltage_v.length() {
    raise InvalidData("time_s and voltage_v must have matching lengths")
  }
  if time_s.length() == 1 {
    raise InvalidData(
      "time_s and voltage_v must be empty or contain at least 2 points",
    )
  }
  validate_finite_array(time_s, "time_s")
  validate_finite_array(voltage_v, "voltage_v")
  for t in time_s {
    if t < 0.0 {
      raise InvalidData("time_s values must be non-negative")
    }
  }
  {
    tau_s,
    delta_e_s_v,
    delta_e_t_v,
    time_s: time_s.copy(),
    voltage_v: voltage_v.copy(),
  }
}

///|
/// Chemical diffusion coefficient and `E` vs `sqrt(t)` transient linearity diagnostics for a GITT pulse.
#derive(Eq, Debug)
pub(all) struct GittResult {
  diffusion_cm2_s : Double
  sqrt_t_slope_v_s_half : Double
  sqrt_t_r_squared : Double
}

///|
/// Computes the solid-state chemical diffusion coefficient `D` (`cm^2/s`) via the Weppner-Huggins equation:
/// `D = (4 / (pi * tau)) * ((m_B * V_M) / (M_B * S))^2 * (Delta E_s / Delta E_t)^2`.
///
/// When `pulse.time_s` and `pulse.voltage_v` are provided (`length >= 2`), also fits `E` vs `sqrt(t)`
/// to quantify semi-infinite Fickian diffusion linearity (`sqrt_t_slope_v_s_half`, `sqrt_t_r_squared`).
pub fn analyze_gitt_pulse(
  pulse : GittPulse,
  molar_volume_cm3_mol : Double,
  active_mass_g : Double,
  molar_mass_g_mol : Double,
  electrode_area_cm2 : Double,
) -> GittResult raise ElectrochemError {
  validate_positive_finite(pulse.tau_s, "tau_s")
  if !is_finite(pulse.delta_e_s_v) {
    raise InvalidData("delta_e_s_v must be finite")
  }
  if !is_finite(pulse.delta_e_t_v) || pulse.delta_e_t_v == 0.0 {
    raise InvalidData("delta_e_t_v must be finite and non-zero")
  }
  validate_positive_finite(molar_volume_cm3_mol, "molar_volume_cm3_mol")
  validate_positive_finite(active_mass_g, "active_mass_g")
  validate_positive_finite(molar_mass_g_mol, "molar_mass_g_mol")
  validate_positive_finite(electrode_area_cm2, "electrode_area_cm2")
  let n = pulse.time_s.length()
  if n != pulse.voltage_v.length() {
    raise InvalidData("time_s and voltage_v must have matching lengths")
  }
  if n == 1 {
    raise InvalidData(
      "time_s and voltage_v must be empty or contain at least 2 points",
    )
  }
  let length_cm = active_mass_g *
    molar_volume_cm3_mol /
    (molar_mass_g_mol * electrode_area_cm2)
  let voltage_ratio = pulse.delta_e_s_v / pulse.delta_e_t_v
  let diffusion_cm2_s = 4.0 /
    (PI * pulse.tau_s) *
    (length_cm * length_cm) *
    (voltage_ratio * voltage_ratio)
  let (sqrt_t_slope_v_s_half, sqrt_t_r_squared) = if n == 0 {
    (0.0, 0.0)
  } else {
    validate_finite_array(pulse.time_s, "time_s")
    validate_finite_array(pulse.voltage_v, "voltage_v")
    let sqrt_ts = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      if pulse.time_s[i] < 0.0 {
        raise InvalidData("time_s values must be non-negative")
      }
      sqrt_ts[i] = pulse.time_s[i].sqrt()
    }
    let (slope, _intercept, r_sq) = ols_linear_fit(sqrt_ts, pulse.voltage_v)
    (slope, r_sq)
  }
  { diffusion_cm2_s, sqrt_t_slope_v_s_half, sqrt_t_r_squared, }
}
