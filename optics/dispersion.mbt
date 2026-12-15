///|
/// Complex optical constants, classical & semiconductor dispersion models,
/// and exact piecewise-linear Cauchy principal-value Kramers-Kronig transforms.

///|
/// Converts complex refractive index `(n, k)` (`N = n + i k`) into the complex
/// dielectric function `(eps1, eps2)` (`eps = N^2 = (n^2 - k^2) + i * 2 n k`).
pub fn nk_to_epsilon(n : Double, k : Double) -> (Double, Double) {
  (n * n - k * k, 2.0 * n * k)
}

///|
/// Converts the complex dielectric function `(eps1, eps2)` into the complex
/// refractive index `(n, k)` using the cancellation-free principal square root
/// (`n >= 0`, `sgn(k) = sgn(eps2)`).
pub fn epsilon_to_nk(eps1 : Double, eps2 : Double) -> (Double, Double) {
  let a = eps1.abs()
  let b = eps2.abs()
  let mag = if a == 0.0 && b == 0.0 {
    0.0
  } else if a >= b {
    let r = b / a
    a * (1.0 + r * r).sqrt()
  } else {
    let r = a / b
    b * (1.0 + r * r).sqrt()
  }
  if mag == 0.0 {
    return (0.0, 0.0)
  }
  if eps1 >= 0.0 {
    let n = (0.5 * (mag + eps1)).sqrt()
    let k = if n == 0.0 { 0.0 } else { eps2 / (2.0 * n) }
    (n, k)
  } else {
    let k_abs = (0.5 * (mag - eps1)).sqrt()
    let k = if eps2 < 0.0 { -k_abs } else { k_abs }
    let n = if k_abs == 0.0 { 0.0 } else { b / (2.0 * k_abs) }
    (n, k)
  }
}

///|
/// Evaluates the Cauchy dispersion relation for transparent dielectrics:
/// `n(lambda) = a + b_um2 / lambda_um^2 + c_um4 / lambda_um^4`
/// where `lambda_um = lambda_nm / 1000`.
pub fn cauchy_n(
  lambda_nm : Double,
  a : Double,
  b_um2 : Double,
  c_um4~ : Double = 0.0,
) -> Double raise OpticsError {
  if !is_finite(lambda_nm) || lambda_nm <= 0.0 {
    raise InvalidParameter("lambda_nm must be finite and positive")
  }
  if !is_finite(a) || !is_finite(b_um2) || !is_finite(c_um4) {
    raise InvalidParameter("Cauchy coefficients must be finite")
  }
  let lam_um = lambda_nm * 1.0e-3
  let inv_lam2 = 1.0 / (lam_um * lam_um)
  a + b_um2 * inv_lam2 + c_um4 * inv_lam2 * inv_lam2
}

///|
/// Evaluates the Sellmeier dispersion equation:
/// `n(lambda) = sqrt(1 + sum_j B_j * lambda_um^2 / (lambda_um^2 - C_j))`
/// where `lambda_um = lambda_nm / 1000` and `c_um2[j]` are squared resonance
/// wavelengths in `um^2`.
pub fn sellmeier_n(
  lambda_nm : Double,
  b_coeffs : Array[Double],
  c_um2 : Array[Double],
) -> Double raise OpticsError {
  if !is_finite(lambda_nm) || lambda_nm <= 0.0 {
    raise InvalidParameter("lambda_nm must be finite and positive")
  }
  let m = b_coeffs.length()
  if m == 0 || m != c_um2.length() {
    raise InvalidParameter(
      "Sellmeier b_coeffs and c_um2 must be non-empty arrays of equal length",
    )
  }
  let lam_um = lambda_nm * 1.0e-3
  let lam2 = lam_um * lam_um
  let mut n2 = 1.0
  for i = 0; i < m; i = i + 1 {
    let b = b_coeffs[i]
    let c = c_um2[i]
    if !is_finite(b) || !is_finite(c) {
      raise InvalidParameter("Sellmeier coefficients must be finite")
    }
    let denom = lam2 - c
    if denom.abs() <= 1.0e-15 {
      raise InvalidParameter(
        "wavelength coincides with Sellmeier resonance pole at term \{i}",
      )
    }
    n2 += b * lam2 / denom
  }
  if n2 < 0.0 {
    raise InvalidParameter(
      "Sellmeier dispersion yielded negative n^2 at lambda_nm=\{lambda_nm}",
    )
  }
  n2.sqrt()
}

///|
/// Evaluates the Drude free-electron complex dielectric function:
/// `eps(E) = eps_inf - E_p^2 / (E^2 + i * Gamma * E)`.
pub fn drude_epsilon(
  energy_ev : Double,
  eps_inf : Double,
  plasma_ev : Double,
  gamma_ev : Double,
) -> (Double, Double) {
  let ep2 = plasma_ev * plasma_ev
  let denom = energy_ev * energy_ev + gamma_ev * gamma_ev
  if denom == 0.0 {
    return (eps_inf, 0.0)
  }
  let eps1 = eps_inf - ep2 / denom
  let eps2 = if energy_ev == 0.0 {
    0.0
  } else {
    ep2 * gamma_ev / (energy_ev * denom)
  }
  (eps1, eps2)
}

///|
/// Evaluates a single damped harmonic Lorentz oscillator dielectric function:
/// `eps(E) = eps_inf + A / (E_0^2 - E^2 - i * Gamma * E)`.
pub fn lorentz_oscillator_epsilon(
  energy_ev : Double,
  eps_inf : Double,
  amp_ev2 : Double,
  e0_ev : Double,
  gamma_ev : Double,
) -> (Double, Double) {
  let d = e0_ev * e0_ev - energy_ev * energy_ev
  let g = gamma_ev * energy_ev
  let denom = d * d + g * g
  if denom == 0.0 {
    return (eps_inf, 0.0)
  }
  (eps_inf + amp_ev2 * d / denom, amp_ev2 * g / denom)
}

///|
/// Evaluates the exact Jellison & Modine (1996) Tauc-Lorentz imaginary
/// dielectric function `eps2(E)`:
/// `eps2(E) = A * E_0 * C * (E - E_g)^2 / (((E^2 - E_0^2)^2 + C^2 * E^2) * E)`
/// for `E > E_g` (and `E > 0`), and `0.0` for `E <= E_g`.
pub fn tauc_lorentz_eps2(
  energy_ev : Double,
  amp_ev : Double,
  e0_ev : Double,
  c_ev : Double,
  eg_ev : Double,
) -> Double {
  if energy_ev <= eg_ev || energy_ev <= 0.0 {
    return 0.0
  }
  let d = energy_ev - eg_ev
  let diff = energy_ev * energy_ev - e0_ev * e0_ev
  let denom = (diff * diff + c_ev * c_ev * energy_ev * energy_ev) * energy_ev
  if denom == 0.0 {
    return 0.0
  }
  amp_ev * e0_ev * c_ev * d * d / denom
}

///|
/// Computes the real dielectric function `eps1(E)` from `eps2(E)` via the
/// Cauchy principal-value Kramers-Kronig relation:
/// `eps1(E) = eps_inf + (2 / pi) * P int_0^inf E' * eps2(E') / (E'^2 - E^2) dE'`.
///
/// **Finite-window truncation bias & endpoint handling**:
/// Because the transform is evaluated numerically over the finite input spectral
/// range `[a, b] = [min(energy_ev), max(energy_ev)]` rather than `[0, inf)`,
/// omitted spectral weight outside `[a, b]` introduces systematic truncation
/// bias near the lower and upper window boundaries. At the endpoints `E = a`
/// and `E = b` (when `eps2` is non-zero), the analytic logarithmic boundary
/// term is regularized by extending the integration limit by one local grid
/// step (`a_ext = max(0, a - h_0)` at the lower edge, `b_ext = b + h_{n-1}` at
/// the upper edge), which prevents a logarithmic singularity but remains an
/// endpoint approximation. For accurate quantitative dispersion, evaluate
/// interior points well away from the window edges or extend the input
/// spectral range beyond the region of interest so that `eps2(E)` decays close
/// to zero at both endpoints.
pub fn kramers_kronig_eps2_to_eps1(
  energy_ev : Array[Double],
  eps2 : Array[Double],
  eps_inf~ : Double = 1.0,
) -> Array[Double] raise OpticsError {
  if !is_finite(eps_inf) {
    raise InvalidParameter("high-frequency limit must be finite")
  }
  @fft.kramers_kronig(energy_ev, eps2, offset=eps_inf) catch {
    err => raise InvalidSpectrum("Kramers-Kronig transform failed: \{err}")
  }
}

///|
/// Computes the refractive index `n(E)` from the extinction coefficient `k(E)`
/// via the Cauchy principal-value Kramers-Kronig relation:
/// `n(E) = n_inf + (2 / pi) * P int_0^inf E' * k(E') / (E'^2 - E^2) dE'`.
///
/// Subject to the same finite-window truncation bias and one-step endpoint
/// padding (`a_ext`, `b_ext`) near the boundaries of `energy_ev` as
/// `kramers_kronig_eps2_to_eps1`; evaluate interior points well inside the
/// measured window or extend the input spectral range beyond the region of
/// interest.
pub fn kramers_kronig_k_to_n(
  energy_ev : Array[Double],
  k : Array[Double],
  n_inf~ : Double = 1.0,
) -> Array[Double] raise OpticsError {
  if !is_finite(n_inf) {
    raise InvalidParameter("high-frequency limit must be finite")
  }
  @fft.kramers_kronig(energy_ev, k, offset=n_inf) catch {
    err => raise InvalidSpectrum("Kramers-Kronig transform failed: \{err}")
  }
}
