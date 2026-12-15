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
/// Local derivative `g'(x_i)` using a 5-point 4th-order centered stencil on
/// locally uniform interior grids, falling back to exact 3-point Lagrange
/// quadratic interpolation on non-uniform transitions and boundaries.
fn local_derivative(
  xs : Array[Double],
  gs : Array[Double],
  i : Int32,
) -> Double {
  let n = xs.length()
  if i >= 2 && i <= n - 3 {
    let h = xs[i + 1] - xs[i]
    let tol = 1.0e-7 * h
    if (xs[i] - xs[i - 1] - h).abs() <= tol &&
      (xs[i - 1] - xs[i - 2] - h).abs() <= tol &&
      (xs[i + 2] - xs[i + 1] - h).abs() <= tol {
      return (-gs[i + 2] + 8.0 * gs[i + 1] - 8.0 * gs[i - 1] + gs[i - 2]) /
        (12.0 * h)
    }
  }
  if i == 0 {
    let h0 = xs[1] - xs[0]
    let h1 = xs[2] - xs[1]
    let d0 = (gs[1] - gs[0]) / h0
    let d1 = (gs[2] - gs[1]) / h1
    d0 - h0 / (h0 + h1) * (d1 - d0)
  } else if i == n - 1 {
    let h0 = xs[n - 2] - xs[n - 3]
    let h1 = xs[n - 1] - xs[n - 2]
    let d0 = (gs[n - 2] - gs[n - 3]) / h0
    let d1 = (gs[n - 1] - gs[n - 2]) / h1
    d1 + h1 / (h0 + h1) * (d1 - d0)
  } else {
    let hl = xs[i] - xs[i - 1]
    let hr = xs[i + 1] - xs[i]
    (hl * (gs[i + 1] - gs[i]) / hr + hr * (gs[i] - gs[i - 1]) / hl) / (hl + hr)
  }
}

///|
/// Checks whether an ascending energy grid `xs` is uniform within relative
/// tolerance `1e-9` (both per-step and cumulative against `xs[0] + i * h`).
fn is_uniform_grid(xs : Array[Double]) -> Bool {
  let n = xs.length()
  if n < 2 {
    return false
  }
  let x0 = xs[0]
  let h = (xs[n - 1] - x0) / (n - 1).to_double()
  if h <= 0.0 {
    return false
  }
  let tol = 1.0e-9 * h
  for i = 1; i < n; i = i + 1 {
    if (xs[i] - xs[i - 1] - h).abs() > tol {
      return false
    }
    if (xs[i] - (x0 + i.to_double() * h)).abs() > tol {
      return false
    }
  }
  true
}

///|
/// Analytic logarithmic boundary term for the finite-window Kramers-Kronig transform.
fn kk_boundary_term(
  xs : Array[Double],
  gi : Double,
  i : Int32,
  a : Double,
  b : Double,
  a2 : Double,
  b2 : Double,
  inv_pi : Double,
) -> Double {
  if gi == 0.0 {
    return 0.0
  }
  let n = xs.length()
  let e = xs[i]
  let e2 = e * e
  if i > 0 && i < n - 1 {
    gi * inv_pi * @math.ln((b2 - e2) / (e2 - a2))
  } else if i == 0 {
    if e == 0.0 {
      0.0
    } else {
      let h0 = xs[1] - xs[0]
      let a_ext = if a > h0 { a - h0 } else { 0.0 }
      let denom = e2 - a_ext * a_ext
      if denom > 0.0 {
        gi * inv_pi * @math.ln((b2 - e2) / denom)
      } else {
        0.0
      }
    }
  } else {
    let h_last = xs[n - 1] - xs[n - 2]
    let b_ext = b + h_last
    gi * inv_pi * @math.ln((b_ext * b_ext - e2) / (e2 - a2))
  }
}

///|
/// Direct O(n^2) singularity-subtracted trapezoidal Kramers-Kronig transform
/// on an already-validated ascending grid `(xs, gs)`.
fn kramers_kronig_direct_asc(
  xs : Array[Double],
  gs : Array[Double],
  f_inf : Double,
) -> Array[Double] {
  let n = xs.length()
  let a = xs[0]
  let b = xs[n - 1]
  let a2 = a * a
  let b2 = b * b

  let weights = Array::make(n, 0.0)
  weights[0] = 0.5 * (xs[1] - xs[0])
  for j = 1; j < n - 1; j = j + 1 {
    weights[j] = 0.5 * (xs[j + 1] - xs[j - 1])
  }
  weights[n - 1] = 0.5 * (xs[n - 1] - xs[n - 2])

  let derivs = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    derivs[i] = local_derivative(xs, gs, i)
  }

  let out_asc = Array::make(n, 0.0)
  let two_over_pi = 2.0 / PI
  let inv_pi = 1.0 / PI

  for i = 0; i < n; i = i + 1 {
    let e = xs[i]
    let e2 = e * e
    let gi = gs[i]
    let mut integral = 0.0

    for j = 0; j < n; j = j + 1 {
      let val = if j == i {
        if e == 0.0 {
          derivs[i]
        } else {
          0.5 * derivs[i]
        }
      } else {
        let x = xs[j]
        x * (gs[j] - gi) / (x * x - e2)
      }
      integral += weights[j] * val
    }

    let boundary = kk_boundary_term(xs, gi, i, a, b, a2, b2, inv_pi)
    out_asc[i] = f_inf + two_over_pi * integral + boundary
  }
  out_asc
}

///|
/// Exact O(n log n) Toeplitz + Hankel FFT Kramers-Kronig transform on a
/// validated uniform ascending grid `(xs, gs)`.
///
/// Uses the exact partial-fraction identity:
/// `E_j / (E_j^2 - E_i^2) = 0.5 * (1 / (E_j - E_i) + 1 / (E_j + E_i))`
/// to evaluate `sum_{j != i} w_j * E_j * (g_j - g_i) / (E_j^2 - E_i^2)` via
/// 4 zero-padded split-array FFTs of length `m = next_pow2(2 * n)`:
/// packing `(w_j * g_j, w_j)` into one complex vector and the real Toeplitz
/// and Hankel kernels `(k_T, k_H)` into a second complex vector unpacked via
/// Hermitian symmetry.
fn kramers_kronig_fft_asc(
  xs : Array[Double],
  gs : Array[Double],
  f_inf : Double,
) -> Array[Double] {
  let n = xs.length()
  let a = xs[0]
  let b = xs[n - 1]
  let a2 = a * a
  let b2 = b * b
  let h = (b - a) / (n - 1).to_double()
  let m = @fft.next_pow2(2 * n)

  let plan = @fft.FftPlan::new(m) catch {
    _ => return kramers_kronig_direct_asc(xs, gs, f_inf)
  }

  let z_re = FixedArray::make(m, 0.0)
  let z_im = FixedArray::make(m, 0.0)
  let k_re = FixedArray::make(m, 0.0)
  let k_im = FixedArray::make(m, 0.0)

  // Scale-invariant trapezoidal weights: w_tilde = 0.5 at endpoints, 1.0 interior
  z_re.unsafe_set(0, 0.5 * gs[0])
  z_im.unsafe_set(0, 0.5)
  for j = 1; j < n - 1; j = j + 1 {
    z_re.unsafe_set(j, gs[j])
    z_im.unsafe_set(j, 1.0)
  }
  z_re.unsafe_set(n - 1, 0.5 * gs[n - 1])
  z_im.unsafe_set(n - 1, 0.5)

  // Toeplitz kernel k_T: k_T[d] = -1/d, k_T[m - d] = +1/d for d = 1..n-1, k_T[0] = 0
  for d = 1; d < n; d = d + 1 {
    let inv_d = 1.0 / d.to_double()
    k_re.unsafe_set(d, -inv_d)
    k_re.unsafe_set(m - d, inv_d)
  }

  // Hankel kernel k_H: k_H[2n - 2 - s] = 1 / (2*a/h + s) for s = 1..2n-2, k_H[2n-2] = 0
  let two_a_over_h = 2.0 * a / h
  let max_s = 2 * n - 2
  for s = 1; s <= max_s; s = s + 1 {
    k_im.unsafe_set(max_s - s, 1.0 / (two_a_over_h + s.to_double()))
  }

  try {
    plan.transform_split_in_place(z_re, z_im)
    plan.transform_split_in_place(k_re, k_im)
  } catch {
    _ => return kramers_kronig_direct_asc(xs, gs, f_inf)
  }

  // Unpack K_T and K_H from K = FFT(k_T + i * k_H) and multiply with Z in-place:
  // (z_re, z_im) <- Z * K_T,  (k_re, k_im) <- Z * K_H
  let kt0 = k_re.unsafe_get(0)
  let kh0 = k_im.unsafe_get(0)
  let z0r = z_re.unsafe_get(0)
  let z0i = z_im.unsafe_get(0)
  z_re.unsafe_set(0, z0r * kt0)
  z_im.unsafe_set(0, z0i * kt0)
  k_re.unsafe_set(0, z0r * kh0)
  k_im.unsafe_set(0, z0i * kh0)

  let half = m >> 1
  let kth = k_re.unsafe_get(half)
  let khh = k_im.unsafe_get(half)
  let zhr = z_re.unsafe_get(half)
  let zhi = z_im.unsafe_get(half)
  z_re.unsafe_set(half, zhr * kth)
  z_im.unsafe_set(half, zhi * kth)
  k_re.unsafe_set(half, zhr * khh)
  k_im.unsafe_set(half, zhi * khh)

  for u = 1; u < half; u = u + 1 {
    let u2 = m - u
    let r1 = k_re.unsafe_get(u)
    let i1 = k_im.unsafe_get(u)
    let r2 = k_re.unsafe_get(u2)
    let i2 = k_im.unsafe_get(u2)
    let kt_r = 0.5 * (r1 + r2)
    let kt_i = 0.5 * (i1 - i2)
    let kh_r = 0.5 * (i1 + i2)
    let kh_i = 0.5 * (r2 - r1)

    let z1r = z_re.unsafe_get(u)
    let z1i = z_im.unsafe_get(u)
    z_re.unsafe_set(u, z1r * kt_r - z1i * kt_i)
    z_im.unsafe_set(u, z1r * kt_i + z1i * kt_r)
    k_re.unsafe_set(u, z1r * kh_r - z1i * kh_i)
    k_im.unsafe_set(u, z1r * kh_i + z1i * kh_r)

    // By Hermitian symmetry of real kernels: K_T[m - u] = conj(K_T[u]), K_H[m - u] = conj(K_H[u])
    let z2r = z_re.unsafe_get(u2)
    let z2i = z_im.unsafe_get(u2)
    z_re.unsafe_set(u2, z2r * kt_r + z2i * kt_i)
    z_im.unsafe_set(u2, z2i * kt_r - z2r * kt_i)
    k_re.unsafe_set(u2, z2r * kh_r + z2i * kh_i)
    k_im.unsafe_set(u2, z2i * kh_r - z2r * kh_i)
  }

  try {
    plan.transform_split_in_place(z_re, z_im, inverse=true)
    plan.transform_split_in_place(k_re, k_im, inverse=true)
  } catch {
    _ => return kramers_kronig_direct_asc(xs, gs, f_inf)
  }

  let out_asc = Array::make(n, 0.0)
  let two_over_pi = 2.0 / PI
  let inv_pi = 1.0 / PI
  for i = 0; i < n; i = i + 1 {
    let e = xs[i]
    let gi = gs[i]
    let wi = if i == 0 || i == n - 1 { 0.5 * h } else { h }
    let deriv = local_derivative(xs, gs, i)
    let diag = if e == 0.0 { deriv } else { 0.5 * deriv }
    let t_sum = z_re.unsafe_get(i) - gi * z_im.unsafe_get(i)
    let h_idx = max_s - i
    let h_sum = k_re.unsafe_get(h_idx) - gi * k_im.unsafe_get(h_idx)
    let integral = wi * diag + 0.5 * (t_sum + h_sum)
    let boundary = kk_boundary_term(xs, gi, i, a, b, a2, b2, inv_pi)
    out_asc[i] = f_inf + two_over_pi * integral + boundary
  }
  out_asc
}

///|
/// Evaluates the Cauchy principal-value Kramers-Kronig transform:
/// `f(E) = f_inf + (2 / pi) * P int E' * g(E') / (E'^2 - E^2) dE'`
/// using singularity-subtracted trapezoidal quadrature:
/// `P int_a^b E' g(E') / (E'^2 - E^2) dE' = int_a^b E' (g(E') - g(E)) / (E'^2 - E^2) dE' + (g(E) / 2) * ln|(b^2 - E^2) / (a^2 - E^2)|`.
/// Because the subtracted integrand is smooth everywhere (with exact limit
/// `g'(E) / 2` at `E' = E > 0`, and `g'(0)` at `E' = E = 0`), Euler-Maclaurin
/// cancellation delivers high accuracy even across sharp Lorentz resonances.
/// Dispatches to an exact O(n log n) Toeplitz + Hankel FFT convolution on
/// uniform grids with `n >= 64`, falling back to direct O(n^2) evaluation on
/// non-uniform or small grids.
fn kramers_kronig_transform(
  energy_ev : Array[Double],
  imag_part : Array[Double],
  f_inf : Double,
) -> Array[Double] raise OpticsError {
  if !is_finite(f_inf) {
    raise InvalidParameter("high-frequency limit must be finite")
  }
  let (xs, gs, was_descending) = normalize_spectrum_ascending(
    energy_ev, imag_part, 3, false,
  )
  let n = xs.length()
  let out_asc = if n >= 64 && is_uniform_grid(xs) {
    kramers_kronig_fft_asc(xs, gs, f_inf)
  } else {
    kramers_kronig_direct_asc(xs, gs, f_inf)
  }

  if was_descending {
    let out = Array::make(n, 0.0)
    for i = 0; i < n; i = i + 1 {
      out[i] = out_asc[n - 1 - i]
    }
    out
  } else {
    out_asc
  }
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
  kramers_kronig_transform(energy_ev, eps2, eps_inf)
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
  kramers_kronig_transform(energy_ev, k, n_inf)
}
