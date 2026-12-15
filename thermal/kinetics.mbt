///|
/// Non-Isothermal Activation Energy Kinetics:
/// - Kissinger (1957) peak-shift method (`kissinger_analysis`)
/// - Model-free isoconversional methods (`isoconversional_analysis`):
///   Ozawa-Flynn-Wall (OFW) and Kissinger-Akahira-Sunose (KAS) across multiple heating rates.

///|
/// Doyle's integral approximation slope factor in the Ozawa-Flynn-Wall (OFW) equation:
/// `ln(beta) = C - 1.052 * (E_a / R) * (1 / T)`.
const OFW_DOYLE_FACTOR : Double = 1.052

///|
/// Performs Kissinger (1957) non-isothermal activation energy analysis from peak temperatures
/// measured at multiple constant heating rates:
/// `ln(beta / T_p^2) = ln(A * R / E_a) - (E_a / R) * (1 / T_p)`,
/// where `beta` is in `K/min` and `T_p` is converted from `°C` to `K`.
/// Requires at least 3 distinct heating-rate / peak-temperature pairs.
pub fn kissinger_analysis(
  heating_rates_k_min : Array[Double],
  peak_temps_c : Array[Double],
) -> KissingerResult raise ThermalError {
  let n = heating_rates_k_min.length()
  if n != peak_temps_c.length() {
    raise InvalidParameter(
      "heating_rates_k_min and peak_temps_c must have matching lengths",
    )
  }
  if n < 3 {
    raise InvalidParameter(
      "Kissinger analysis requires at least 3 heating rates",
    )
  }

  let inv_t = Array::make(n, 0.0)
  let y = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let beta = heating_rates_k_min[i]
    let tc = peak_temps_c[i]
    if !is_finite(beta) || beta <= 0.0 {
      raise InvalidParameter(
        "heating rate must be positive and finite at index \{i}",
      )
    }
    if !is_finite(tc) {
      raise InvalidParameter("peak temperature must be finite at index \{i}")
    }
    let tk = @units.celsius_to_kelvin(tc)
    if tk <= 0.0 {
      raise InvalidParameter(
        "peak temperature must be above absolute zero at index \{i}",
      )
    }
    inv_t[i] = 1.0 / tk
    y[i] = @math.ln(beta / (tk * tk))
  }

  let reg = @stats.linregress(inv_t, y) catch {
    e => raise AnalysisFailed("Kissinger linear regression failed: \{e}")
  }
  if reg.slope >= 0.0 {
    raise AnalysisFailed(
      "Kissinger slope is non-negative; peak temperature must increase with heating rate",
    )
  }

  let ea_j_mol = -reg.slope * GAS_CONST_J_MOL_K
  let activation_energy_kj_mol = ea_j_mol / 1000.0
  let ea_esd_kj_mol = reg.std_err * GAS_CONST_J_MOL_K / 1000.0
  let pre_exponential_min1 = -reg.slope * @math.exp(reg.intercept)
  let r_squared = reg.r_value * reg.r_value

  {
    activation_energy_kj_mol,
    ea_esd_kj_mol,
    pre_exponential_min1,
    slope: reg.slope,
    intercept: reg.intercept,
    r_squared,
  }
}

///|
/// Computes the temperature `T_k(alpha)` in Kelvin at which fractional conversion
/// `alpha(T) = (m_0 - m(T)) / (m_0 - m_f)` crosses `target_alpha`.
fn interpolate_iso_temp_k(
  temp_c : Array[Double],
  alpha_curve : Array[Double],
  target_alpha : Double,
) -> Double raise ThermalError {
  let n = temp_c.length()
  for i = 0; i < n - 1; i = i + 1 {
    let a0 = alpha_curve[i]
    let a1 = alpha_curve[i + 1]
    if a0 <= target_alpha && a1 >= target_alpha {
      let da = a1 - a0
      let tc = if da.abs() <= 1.0e-15 {
        temp_c[i]
      } else {
        let frac = (target_alpha - a0) / da
        temp_c[i] + frac * (temp_c[i + 1] - temp_c[i])
      }
      let tk = @units.celsius_to_kelvin(tc)
      if tk <= 0.0 {
        raise AnalysisFailed(
          "interpolated isoconversional temperature is non-positive in Kelvin",
        )
      }
      return tk
    }
  }
  raise AnalysisFailed(
    "conversion alpha=\{target_alpha} was not reached in TGA curve",
  )
}

///|
/// Performs model-free isoconversional activation energy analysis across multiple TGA curves
/// recorded at distinct heating rates, running both:
/// - **Ozawa-Flynn-Wall (OFW)**: `ln(beta) = C - 1.052 * (E_a / R) * (1 / T)`
/// - **Kissinger-Akahira-Sunose (KAS)**: `ln(beta / T^2) = C - (E_a / R) * (1 / T)`
///
/// Requires at least 3 TGA curves with distinct heating rates and target conversions in `(0, 1)`.
pub fn isoconversional_analysis(
  curves : Array[TgaCurve],
  alphas~ : Array[Double] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
) -> IsoconversionalResult raise ThermalError {
  let m = curves.length()
  if m < 3 {
    raise InvalidParameter(
      "isoconversional analysis requires at least 3 TGA curves at different heating rates",
    )
  }
  let n_alpha = alphas.length()
  if n_alpha == 0 {
    raise InvalidParameter("alphas must contain at least one conversion value")
  }
  for j = 0; j < n_alpha; j = j + 1 {
    let a = alphas[j]
    if !is_finite(a) || a <= 0.0 || a >= 1.0 {
      raise InvalidParameter(
        "conversion alpha at index \{j} must lie strictly in (0, 1)",
      )
    }
  }

  // Validate and precompute normalized conversion alpha(T) for each heating-rate curve
  let clean_temps : Array[Array[Double]] = Array::make(m, [])
  let conv_curves : Array[Array[Double]] = Array::make(m, [])
  let ln_betas = Array::make(m, 0.0)
  let mut min_beta = 0.0
  let mut max_beta = 0.0
  for k = 0; k < m; k = k + 1 {
    let curve = curves[k]
    let (ts, ms) = normalize_heating_curve(
      curve.temp_c,
      curve.mass_pct,
      curve.heating_rate_k_min,
      "isoconversional_analysis curve[\{k}]",
      "mass_pct",
    )
    let beta = curve.heating_rate_k_min
    if k == 0 || beta < min_beta {
      min_beta = beta
    }
    if k == 0 || beta > max_beta {
      max_beta = beta
    }
    ln_betas[k] = @math.ln(beta)
    let n = ts.length()
    let m0 = ms[0]
    let mf = ms[n - 1]
    let dm = m0 - mf
    if dm <= 1.0e-9 {
      raise InvalidCurve(
        "TGA curve at index \{k} has no net mass loss for conversion calculation",
      )
    }
    clean_temps[k] = ts
    conv_curves[k] = Array::makei(n, fn(i) { (m0 - ms[i]) / dm })
  }
  if max_beta - min_beta <= 1.0e-12 {
    raise InvalidParameter(
      "isoconversional analysis requires curves with distinct heating rates",
    )
  }

  let alpha_out = alphas.copy()
  let ea_ofw_kj_mol = Array::make(n_alpha, 0.0)
  let ea_kas_kj_mol = Array::make(n_alpha, 0.0)
  let r2_ofw = Array::make(n_alpha, 0.0)
  let r2_kas = Array::make(n_alpha, 0.0)

  let inv_t = Array::make(m, 0.0)
  let y_kas = Array::make(m, 0.0)

  for j = 0; j < n_alpha; j = j + 1 {
    let target = alpha_out[j]
    for k = 0; k < m; k = k + 1 {
      let tk = interpolate_iso_temp_k(clean_temps[k], conv_curves[k], target)
      inv_t[k] = 1.0 / tk
      y_kas[k] = @math.ln(curves[k].heating_rate_k_min / (tk * tk))
    }

    let reg_ofw = @stats.linregress(inv_t, ln_betas) catch {
      e =>
        raise AnalysisFailed(
          "OFW linear regression failed at alpha=\{target}: \{e}",
        )
    }
    let reg_kas = @stats.linregress(inv_t, y_kas) catch {
      e =>
        raise AnalysisFailed(
          "KAS linear regression failed at alpha=\{target}: \{e}",
        )
    }
    if reg_ofw.slope >= 0.0 || reg_kas.slope >= 0.0 {
      raise AnalysisFailed(
        "non-negative isoconversional slope at alpha=\{target}; temperatures must increase with heating rate",
      )
    }

    ea_ofw_kj_mol[j] = -reg_ofw.slope *
      GAS_CONST_J_MOL_K /
      (OFW_DOYLE_FACTOR * 1000.0)
    ea_kas_kj_mol[j] = -reg_kas.slope * GAS_CONST_J_MOL_K / 1000.0
    r2_ofw[j] = reg_ofw.r_value * reg_ofw.r_value
    r2_kas[j] = reg_kas.r_value * reg_kas.r_value
  }

  { alpha: alpha_out, ea_ofw_kj_mol, ea_kas_kj_mol, r2_ofw, r2_kas, }
}
