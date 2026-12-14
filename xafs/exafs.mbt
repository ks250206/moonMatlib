///|
/// Athena / Artemis-style EXAFS background extraction (`mu_0(k) -> chi(k)`),
/// windowed Fourier transform (`k -> R` space), and multi-shell EXAFS equation fitting
/// in `k`-space and `R`-space via `yyyt0807/curvefit`.

///|
/// Window function for EXAFS forward Fourier transform `k -> R`.
#derive(Eq, Debug)
pub(all) enum FtWindow {
  Hanning
  Sine
  KaiserBessel
  Tukey
}

///|
/// Extracted EXAFS oscillation `chi(k)` on a uniform `k` grid (A^-1).
#derive(Debug)
pub struct ExafsData {
  k : Array[Double]
  chi : Array[Double]
  e0 : Double
  edge_step : Double
  rbkg : Double
  /// Background spline `mu_0(E)` evaluated on the input post-edge energy points.
  bkg_k : Array[Double]
  bkg_mu0 : Array[Double]
}

///|
/// Evaluates `k^w * chi(k)` for k-weight `kw` (`0, 1, 2, 3`).
pub fn ExafsData::weighted_chi(self : ExafsData, kw : Double) -> Array[Double] {
  Array::makei(self.k.length(), fn(i) { @math.pow(self.k[i], kw) * self.chi[i] })
}

///|
/// Evaluates the `m` clamped uniform cubic B-spline basis functions (`m >= 4`) at `u in [0, 1]`
/// using the Cox-de Boor recursion. Non-negative, C^2-smooth, partition-of-unity, and O(1)-conditioned.
fn eval_cubic_bspline_row(u : Double, m : Int32) -> Array[Double] {
  let n_knots = m + 4
  let n_int = m - 4
  let t : Array[Double] = Array::make(n_knots, 0.0)
  for j = 0; j < 4; j = j + 1 {
    t[j] = 0.0
    t[m + j] = 1.0
  }
  for j = 0; j < n_int; j = j + 1 {
    t[4 + j] = (j + 1).to_double() / (n_int + 1).to_double()
  }
  let uu = if u <= 0.0 { 0.0 } else if u >= 1.0 { 1.0 } else { u }
  // Degree 0 basis functions (length m + 3)
  let mut b = Array::make(m + 3, 0.0)
  if uu >= 1.0 {
    b[m - 1] = 1.0
  } else {
    for j = 0; j < m + 3; j = j + 1 {
      if uu >= t[j] && uu < t[j + 1] {
        b[j] = 1.0
        break
      }
    }
  }
  // Elevate degree 1 -> 2 -> 3
  for deg = 1; deg <= 3; deg = deg + 1 {
    let next_len = m + 3 - deg
    let next = Array::make(next_len, 0.0)
    for j = 0; j < next_len; j = j + 1 {
      let d1 = t[j + deg] - t[j]
      let d2 = t[j + deg + 1] - t[j + 1]
      let mut val = 0.0
      if d1 > 1.0e-15 {
        val += (uu - t[j]) / d1 * b[j]
      }
      if d2 > 1.0e-15 {
        val += (t[j + deg + 1] - uu) / d2 * b[j + 1]
      }
      next[j] = val
    }
    b = next
  }
  b
}

///|
/// Extracts `chi(k) = (mu(k) - mu_0(k)) / edge_step` from a normalized XAFS spectrum using
/// Newville's AUTOBK algorithm: solves the exact linear least-squares minimization of the
/// low-`R` (`0 <= R <= rbkg`) Fourier components `int_0^{rbkg} |chi_tilde(R)|^2 dR` with
/// respect to clamped cubic B-spline coefficients `c` (with gentle endpoint clamping matching
/// Athena/Larch), then resamples onto a uniform `k` grid (`dk = 0.05 A^-1` by default).
pub fn extract_exafs(
  norm : NormalizedXafs,
  rbkg~ : Double = 1.0,
  k_step~ : Double = 0.05,
  k_weight_bkg~ : Double = 1.0,
) -> ExafsData raise XafsError {
  if rbkg <= 0.0 || k_step <= 0.0 {
    raise InvalidRange("rbkg and k_step must be strictly positive")
  }
  // Collect post-edge (E >= E0) points in k-space
  let raw_k : Array[Double] = []
  let raw_mu : Array[Double] = []
  for i = 0; i < norm.energy.length(); i = i + 1 {
    let de = norm.energy[i] - norm.e0
    if de >= 0.0 {
      raw_k.push((E_TO_K2_CONST * de).sqrt())
      raw_mu.push(norm.mu[i] - norm.pre_edge[i])
    }
  }
  let n = raw_k.length()
  if n < 10 {
    raise InvalidRange("need at least 10 post-edge points to extract EXAFS")
  }
  let k_min = raw_k[0]
  let k_max = raw_k[n - 1]
  let dk_span = k_max - k_min
  if dk_span < 2.0 {
    raise InvalidRange(
      "k-range too narrow (\{dk_span} A^-1) for EXAFS extraction",
    )
  }
  // Uniform k-grid over [k_min, k_max] for exact Fourier-space AUTOBK objective
  let n_u = ((k_max - k_min) / k_step).floor().to_int() + 1
  let ku : Array[Double] = Array::makei(n_u, fn(i) {
    let kv = k_min + i.to_double() * k_step
    if kv > k_max {
      k_max
    } else {
      kv
    }
  })
  let mu_u : Array[Double] = Array::makei(n_u, fn(i) {
    interp_linear(raw_k, raw_mu, ku[i])
  })
  // AUTOBK Nyquist degrees of freedom: M ~ floor(2 * R_bkg * dk / pi) + 1 clamped to [4, 18]
  let n_nyq = (2.0 * rbkg * dk_span / @math.PI).floor().to_int() + 1
  let m = if n_nyq < 4 { 4 } else if n_nyq > 18 { 18 } else { n_nyq }
  // Precompute B-spline design matrix on uniform k-grid
  let basis_u : Array[Array[Double]] = Array::makei(n_u, fn(i) {
    let u = (ku[i] - k_min) / dk_span
    eval_cubic_bspline_row(u, m)
  })
  // k-weighting with smooth end taper for AUTOBK FT
  let kw_u : Array[Double] = Array::makei(n_u, fn(i) {
    let trap_w = if i == 0 || i == n_u - 1 { 0.5 } else { 1.0 }
    let kv = if ku[i] > 0.25 { ku[i] } else { 0.25 }
    trap_w * @math.pow(kv, k_weight_bkg)
  })
  // Low-R sampling grid [0, rbkg] for true AUTOBK objective min sum_{R <= rbkg} |chi_tilde(R)|^2
  let r_step_bkg = if rbkg / 24.0 < 0.05 { rbkg / 24.0 } else { 0.05 }
  let n_r = (rbkg / r_step_bkg).floor().to_int() + 1
  let n_smooth = if m > 2 { m - 2 } else { 0 }
  let n_clamp_lo = if n_u >= 3 { 3 } else { n_u }
  let n_clamp_hi = if n_u >= 3 { 3 } else { n_u }
  let n_rows = 2 * n_r + n_clamp_lo + n_clamp_hi + n_smooth
  let a_data : Array[Double] = Array::make(n_rows * m, 0.0)
  let b_data : Array[Double] = Array::make(n_rows, 0.0)
  let ft_pref = k_step / (@math.PI.sqrt() * norm.edge_step)
  // Assemble exact linear FT operator rows: F_re * c = d_re and F_im * c = d_im for R_r in [0, rbkg]
  for r_idx = 0; r_idx < n_r; r_idx = r_idx + 1 {
    let r = r_idx.to_double() * r_step_bkg
    let row_re = r_idx
    let row_im = n_r + r_idx
    let mut d_re = 0.0
    let mut d_im = 0.0
    for i = 0; i < n_u; i = i + 1 {
      let ph = 2.0 * ku[i] * r
      let wc = ft_pref * kw_u[i] * @math.cos(ph)
      let ws = -ft_pref * kw_u[i] * @math.sin(ph)
      d_re += wc * mu_u[i]
      d_im += ws * mu_u[i]
      let bi = basis_u[i]
      for j = 0; j < m; j = j + 1 {
        a_data[row_re * m + j] += wc * bi[j]
        a_data[row_im * m + j] += ws * bi[j]
      }
    }
    b_data[row_re] = d_re
    b_data[row_im] = d_im
  }
  // Gentle Athena-style low-k and high-k spline clamps (prevents edge whip where k^w -> 0)
  let clamp_w = 0.05 / norm.edge_step.abs()
  let mut row_off = 2 * n_r
  for i = 0; i < n_clamp_lo; i = i + 1 {
    let bi = basis_u[i]
    for j = 0; j < m; j = j + 1 {
      a_data[(row_off + i) * m + j] = clamp_w * bi[j]
    }
    b_data[row_off + i] = clamp_w * mu_u[i]
  }
  row_off += n_clamp_lo
  for i = 0; i < n_clamp_hi; i = i + 1 {
    let idx = n_u - 1 - i
    let bi = basis_u[idx]
    for j = 0; j < m; j = j + 1 {
      a_data[(row_off + i) * m + j] = clamp_w * bi[j]
    }
    b_data[row_off + i] = clamp_w * mu_u[idx]
  }
  row_off += n_clamp_hi
  // Tiny 2nd-difference B-spline coefficient smoothness regularization for full rank
  let reg = 1.0e-4
  for j = 0; j < n_smooth; j = j + 1 {
    let r = row_off + j
    a_data[r * m + j] = reg
    a_data[r * m + j + 1] = -2.0 * reg
    a_data[r * m + j + 2] = reg
    b_data[r] = 0.0
  }
  let a_mat = @linalg.Matrix::new(n_rows, m, a_data)
  let b_vec = @linalg.Vector::new(b_data)
  let coeffs = @linalg.lstsq(a_mat, b_vec) catch {
    _ => raise FitFailed("EXAFS AUTOBK spline background solve failed")
  }
  let bkg_mu0 : Array[Double] = Array::make(n, 0.0)
  let raw_chi : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let u = (raw_k[i] - k_min) / dk_span
    let row = eval_cubic_bspline_row(u, m)
    let mut s = 0.0
    for j = 0; j < m; j = j + 1 {
      s += coeffs.get(j) * row[j]
    }
    bkg_mu0[i] = s
    raw_chi[i] = (raw_mu[i] - s) / norm.edge_step
  }
  // Resample onto uniform k grid [0, k_max] with spacing k_step
  let n_grid = (k_max / k_step + 1.0e-9).floor().to_int() + 1
  let k_grid : Array[Double] = Array::makei(n_grid, fn(i) {
    i.to_double() * k_step
  })
  let chi_grid : Array[Double] = Array::makei(n_grid, fn(i) {
    if k_grid[i] < raw_k[0] {
      0.0
    } else {
      interp_linear(raw_k, raw_chi, k_grid[i])
    }
  })
  {
    k: k_grid,
    chi: chi_grid,
    e0: norm.e0,
    edge_step: norm.edge_step,
    rbkg,
    bkg_k: raw_k,
    bkg_mu0,
  }
}

///|
/// Modified Bessel function of the first kind `I_0(x)` accurate to ~1e-15 for all `x`.
pub fn bessel_i0(x : Double) -> Double {
  let ax = x.abs()
  if ax <= 20.0 {
    let mut sum = 1.0
    let mut term = 1.0
    let x2_4 = 0.25 * ax * ax
    for m = 1; m <= 60; m = m + 1 {
      let mf = m.to_double()
      term *= x2_4 / (mf * mf)
      sum += term
      if term <= 1.0e-16 * sum {
        break
      }
    }
    sum
  } else {
    // Hankel asymptotic expansion: I_0(x) ~ exp(x) / sqrt(2*pi*x) * sum_k ((2k-1)!!)^2 / (k! * (8x)^k)
    let inv = 1.0 / (8.0 * ax)
    let mut poly = 1.0
    let mut t = 1.0
    for k = 1; k <= 12; k = k + 1 {
      let num = (2 * k - 1).to_double()
      t *= num * num * inv / k.to_double()
      poly += t
    }
    @math.exp(ax) / (2.0 * @math.PI * ax).sqrt() * poly
  }
}

///|
/// Overflow-safe ratio `I_0(beta * arg) / I_0(beta)` for Kaiser-Bessel windows (`0 <= arg <= 1`, `beta >= 0`).
fn bessel_i0_ratio(beta : Double, arg : Double) -> Double {
  if beta <= 1.0e-12 {
    return 1.0
  }
  if beta <= 20.0 {
    bessel_i0(beta * arg) / bessel_i0(beta)
  } else {
    // Factor out exp(beta * (arg - 1)) to avoid overflow for large beta
    let ba = beta * arg
    let scaled_num = if ba <= 20.0 {
      bessel_i0(ba) * @math.exp(-beta)
    } else {
      let inv = 1.0 / (8.0 * ba)
      let mut poly = 1.0
      let mut t = 1.0
      for k = 1; k <= 12; k = k + 1 {
        let num = (2 * k - 1).to_double()
        t *= num * num * inv / k.to_double()
        poly += t
      }
      @math.exp(ba - beta) / (2.0 * @math.PI * ba).sqrt() * poly
    }
    let inv_b = 1.0 / (8.0 * beta)
    let mut poly_b = 1.0
    let mut tb = 1.0
    for k = 1; k <= 12; k = k + 1 {
      let num = (2 * k - 1).to_double()
      tb *= num * num * inv_b / k.to_double()
      poly_b += tb
    }
    let scaled_den = poly_b / (2.0 * @math.PI * beta).sqrt()
    scaled_num / scaled_den
  }
}

///|
/// Evaluates the EXAFS Fourier-transform window `W(k)` over `[k_min, k_max]` with sill/taper width `dk`:
/// - `Hanning`: Athena/Larch Hanning sill centered at `k_min` and `k_max` (`[k_min - dk/2, k_max + dk/2]`)
/// - `Tukey`: standard tapered-cosine window strictly supported on `[k_min, k_max]` with inner taper `dk`
/// - `Sine`: Athena/Larch sine window honoring `dk` over `[k_min - dk/2, k_max + dk/2]`
/// - `KaiserBessel`: exact modified-Bessel `I_0(beta * sqrt(1 - u^2)) / I_0(beta)` (`beta = pi * dk`) on `[k_min, k_max]`
pub fn eval_ft_window(
  k : Double,
  k_min : Double,
  k_max : Double,
  dk : Double,
  window : FtWindow,
) -> Double {
  let eff_dk = if dk > 0.0 { dk } else { 0.0 }
  match window {
    Hanning => {
      let half_dk = 0.5 * eff_dk
      let lo0 = k_min - half_dk
      let lo1 = k_min + half_dk
      let hi0 = k_max - half_dk
      let hi1 = k_max + half_dk
      if k <= lo0 || k >= hi1 {
        0.0
      } else if eff_dk <= 1.0e-12 {
        1.0
      } else if k < lo1 && k < hi0 {
        let s = @math.sin(0.5 * @math.PI * (k - lo0) / eff_dk)
        s * s
      } else if k > hi0 && k > lo1 {
        let s = @math.cos(0.5 * @math.PI * (k - hi0) / eff_dk)
        s * s
      } else if lo1 > hi0 {
        // Overlapping sills when dk > k_max - k_min
        let mid = 0.5 * (k_min + k_max)
        if k <= mid {
          let s = @math.sin(0.5 * @math.PI * (k - lo0) / eff_dk)
          s * s
        } else {
          let s = @math.cos(0.5 * @math.PI * (k - hi0) / eff_dk)
          s * s
        }
      } else {
        1.0
      }
    }
    Tukey => {
      // Standard tapered-cosine Tukey window strictly supported on [k_min, k_max]
      let span = k_max - k_min
      if span <= 1.0e-12 || k <= k_min || k >= k_max {
        0.0
      } else {
        let taper = if eff_dk > 0.5 * span { 0.5 * span } else { eff_dk }
        if taper <= 1.0e-12 {
          1.0
        } else if k < k_min + taper {
          0.5 * (1.0 - @math.cos(@math.PI * (k - k_min) / taper))
        } else if k > k_max - taper {
          0.5 * (1.0 - @math.cos(@math.PI * (k_max - k) / taper))
        } else {
          1.0
        }
      }
    }
    Sine => {
      // Athena/Larch sine window honoring dk taper extension [k_min - dk/2, k_max + dk/2]
      let lo = k_min - 0.5 * eff_dk
      let hi = k_max + 0.5 * eff_dk
      if hi <= lo + 1.0e-12 || k <= lo || k >= hi {
        0.0
      } else {
        @math.sin(@math.PI * (k - lo) / (hi - lo))
      }
    }
    KaiserBessel => {
      let mid = 0.5 * (k_min + k_max)
      let half = 0.5 * (k_max - k_min)
      if half <= 1.0e-12 {
        return 0.0
      }
      let u = (k - mid) / half
      if u.abs() >= 1.0 {
        0.0
      } else {
        let beta = @math.PI * (if eff_dk > 0.0 { eff_dk } else { 1.0 })
        let arg = (1.0 - u * u).sqrt()
        bessel_i0_ratio(beta, arg)
      }
    }
  }
}

///|
/// Complex EXAFS Fourier transform in R-space (`A`).
#derive(Debug)
pub struct ExafsFtResult {
  r : Array[Double]
  chir_re : Array[Double]
  chir_im : Array[Double]
  chir_mag : Array[Double]
  k : Array[Double]
  k_window : Array[Double]
  k_weight : Double
}

///|
/// Computes the forward Fourier transform `chi(k) -> chi_tilde(R)` over `[k_min, k_max]`
/// with `k_weight` (`1.0`, `2.0`, `3.0`), window `window`, and Athena/Larch unitary
/// normalization `1 / sqrt(pi)` (i.e. `Delta_k / sqrt(pi)` discrete scaling so Parseval's
/// identity `int |chi_tilde(R)|^2 dR = int |W(k) k^w chi(k)|^2 dk` holds).
pub fn forward_ft_exafs(
  k : Array[Double],
  chi : Array[Double],
  k_min~ : Double = 2.5,
  k_max~ : Double = 12.0,
  dk~ : Double = 1.0,
  k_weight~ : Double = 2.0,
  window~ : FtWindow = Hanning,
  r_max~ : Double = 6.0,
  r_step~ : Double = 0.02,
) -> ExafsFtResult raise XafsError {
  let nk = k.length()
  if nk < 2 || chi.length() != nk {
    raise InvalidRange("k and chi must have equal length >= 2")
  }
  let win : Array[Double] = Array::makei(nk, fn(i) {
    eval_ft_window(k[i], k_min, k_max, dk, window)
  })
  let wchi : Array[Double] = Array::makei(nk, fn(i) {
    win[i] * @math.pow(k[i], k_weight) * chi[i]
  })
  let nr = (r_max / r_step + 1.0e-9).floor().to_int() + 1
  let r_arr : Array[Double] = Array::makei(nr, fn(j) { j.to_double() * r_step })
  let re_arr : Array[Double] = Array::make(nr, 0.0)
  let im_arr : Array[Double] = Array::make(nr, 0.0)
  let mag_arr : Array[Double] = Array::make(nr, 0.0)
  let norm = 1.0 / @math.PI.sqrt()
  for j = 0; j < nr; j = j + 1 {
    let r = r_arr[j]
    let mut s_re = 0.0
    let mut s_im = 0.0
    for i = 0; i < nk - 1; i = i + 1 {
      let step_k = k[i + 1] - k[i]
      let k0 = k[i]
      let k1 = k[i + 1]
      let f0 = wchi[i]
      let f1 = wchi[i + 1]
      let p0 = 2.0 * k0 * r
      let p1 = 2.0 * k1 * r
      s_re += 0.5 * (f0 * @math.cos(p0) + f1 * @math.cos(p1)) * step_k
      s_im += -0.5 * (f0 * @math.sin(p0) + f1 * @math.sin(p1)) * step_k
    }
    let re = s_re * norm
    let im = s_im * norm
    re_arr[j] = re
    im_arr[j] = im
    mag_arr[j] = (re * re + im * im).sqrt()
  }
  {
    r: r_arr,
    chir_re: re_arr,
    chir_im: im_arr,
    chir_mag: mag_arr,
    k: k.copy(),
    k_window: win,
    k_weight,
  }
}

///|
/// Tabulated FEFF scattering path data parsed from a FEFF6/8/9/10 `feffNNNN.dat` file.
#derive(Debug)
pub struct ScatteringPathTable {
  /// Photoelectron wavevector grid `k` (A^-1).
  k : Array[Double]
  /// Central-atom absorber phase shift `real[2*phc]` (rad).
  real_2phc : Array[Double]
  /// Effective curved-wave scattering amplitude `mag[feff]` (A).
  mag_feff : Array[Double]
  /// Scattering phase shift `phase[feff]` (rad).
  phase_feff : Array[Double]
  /// FEFF amplitude reduction factor `red_factor`.
  red_factor : Array[Double]
  /// Photoelectron inelastic mean free path `lambda(k)` (A).
  lambda : Array[Double]
  /// Real part of complex photoelectron momentum `real[p]` (A^-1).
  real_p : Array[Double]
  /// Effective half-path length `reff` (A) from header (`0.0` if absent).
  reff : Double
  /// Path degeneracy `deg` from header (`1.0` if absent).
  degeneracy : Double
}

///|
/// Converts a parsed FEFF `ScatteringPathTable` to `(k, F_eff(k), phi_total(k), lambda(k))`
/// using the exact FEFF EXAFS convention:
/// `F_eff(k) = mag[feff] * red_factor`, `phi_total(k) = real[2*phc] + phase[feff]`.
pub fn ScatteringPathTable::to_feff_table(
  self : ScatteringPathTable,
) -> (Array[Double], Array[Double], Array[Double], Array[Double]) {
  let n = self.k.length()
  let f_eff = Array::makei(n, fn(i) { self.mag_feff[i] * self.red_factor[i] })
  let phi_tot = Array::makei(n, fn(i) { self.real_2phc[i] + self.phase_feff[i] })
  (self.k.copy(), f_eff, phi_tot, self.lambda.copy())
}

///|
/// Interpolates `(F_eff(k), phi_total(k), lambda(k))` from a parsed `ScatteringPathTable` at wavevector `k`.
pub fn ScatteringPathTable::eval_at(
  self : ScatteringPathTable,
  k : Double,
) -> (Double, Double, Double) {
  let f = interp_linear(self.k, self.mag_feff, k) *
    interp_linear(self.k, self.red_factor, k)
  let phi = interp_linear(self.k, self.real_2phc, k) +
    interp_linear(self.k, self.phase_feff, k)
  let lam = interp_linear(self.k, self.lambda, k)
  (f, phi, lam)
}

///|
fn feff_split_lines(text : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in text {
    if ch == '\n' {
      out.push(cur.to_string())
      cur.reset()
    } else if ch != '\r' {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
fn feff_split_ws(line : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in line {
    if ch == ' ' || ch == '\t' {
      if !cur.is_empty() {
        out.push(cur.to_string())
        cur.reset()
      }
    } else {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
fn feff_try_double(s : String) -> Double? {
  let v = @string.parse_double(s) catch { _ => return None }
  if v.is_nan() || v.is_inf() {
    None
  } else {
    Some(v)
  }
}

///|
/// Parses a FEFF6/8/9/10 `feffNNNN.dat` scattering path file.
/// Extracts header `deg` and `reff` (when present) and all 7 tabulated columns:
/// `k, real[2*phc], mag[feff], phase[feff], red_factor, lambda, real[p]`.
pub fn parse_feff_dat(text : String) -> ScatteringPathTable raise XafsError {
  let lines = feff_split_lines(text)
  let ks : Array[Double] = []
  let r2phc : Array[Double] = []
  let mag : Array[Double] = []
  let phase : Array[Double] = []
  let red : Array[Double] = []
  let lam : Array[Double] = []
  let rp : Array[Double] = []
  let mut reff = 0.0
  let mut degeneracy = 1.0
  let mut past_sep = false
  let mut in_table = false
  for line in lines {
    if line.contains("-----") {
      past_sep = true
      continue
    }
    if !in_table && line.contains("real[2*phc]") && line.contains("mag[feff]") {
      in_table = true
      continue
    }
    let toks = feff_split_ws(line)
    if !in_table && past_sep && line.contains("nleg") && toks.length() >= 3 {
      // Standard FEFF header line: `nleg  deg  reff  rnrmav  edge  nleg, deg, reff, ...`
      match (feff_try_double(toks[1]), feff_try_double(toks[2])) {
        (Some(d), Some(r)) => {
          degeneracy = d
          reff = r
        }
        _ => ()
      }
      continue
    }
    if in_table || (past_sep && toks.length() == 7) {
      if toks.length() < 7 {
        continue
      }
      match
        (
          feff_try_double(toks[0]),
          feff_try_double(toks[1]),
          feff_try_double(toks[2]),
          feff_try_double(toks[3]),
          feff_try_double(toks[4]),
          feff_try_double(toks[5]),
          feff_try_double(toks[6]),
        ) {
        (Some(v0), Some(v1), Some(v2), Some(v3), Some(v4), Some(v5), Some(v6)) => {
          in_table = true
          ks.push(v0)
          r2phc.push(v1)
          mag.push(v2)
          phase.push(v3)
          red.push(v4)
          lam.push(v5)
          rp.push(v6)
        }
        _ => ()
      }
    }
  }
  if ks.length() < 2 {
    raise InvalidSpectrum(
      "feffNNNN.dat contains fewer than 2 valid 7-column scattering rows",
    )
  }
  for i = 1; i < ks.length(); i = i + 1 {
    if ks[i] < ks[i - 1] {
      raise InvalidSpectrum(
        "feffNNNN.dat k-grid must be non-decreasing (at row \{i})",
      )
    }
  }
  {
    k: ks,
    real_2phc: r2phc,
    mag_feff: mag,
    phase_feff: phase,
    red_factor: red,
    lambda: lam,
    real_p: rp,
    reff,
    degeneracy,
  }
}

///|
/// Parameterized single-scattering EXAFS shell (Artemis / FEFF path representation).
#derive(Debug)
pub struct ExafsShell {
  label : String
  /// Absorbing element symbol (e.g. `"Fe"`, `"Cu"`, `"Ti"`, `"Pt"`).
  /// When empty, inferred from `label` prefix (e.g. `"Fe-O"` -> `"Fe"`) for central-atom phase shift.
  absorber : String
  /// Backscattering element symbol (e.g. `"O"`, `"Ti"`, `"Fe"`, `"Cu"`, `"Pt"`, `"Si"`).
  scatterer : String
  /// Coordination number `N`.
  coord_number : Double
  /// Interatomic path distance `R` (A).
  distance_r : Double
  /// Mean-square relative displacement Debye-Waller factor `sigma^2` (A^2).
  sigma2 : Double
  /// Passive electron amplitude reduction factor `S_0^2` (typically `0.7..1.0`).
  s02 : Double
  /// Energy origin shift `delta_E0` (eV).
  delta_e0 : Double
  /// Third cumulant anharmonicity `C_3` (A^3, usually `0.0`).
  c3 : Double
  /// Optional tabulated FEFF amplitude/phase `(k, F_eff(k), phi(k), lambda(k))`.
  feff_table : (Array[Double], Array[Double], Array[Double], Array[Double])?
}

///|
pub fn ExafsShell::new(
  label : String,
  scatterer : String,
  coord_number : Double,
  distance_r : Double,
  sigma2~ : Double = 0.005,
  s02~ : Double = 0.85,
  delta_e0~ : Double = 0.0,
  c3~ : Double = 0.0,
  absorber~ : String = "",
  feff_table~ : (Array[Double], Array[Double], Array[Double], Array[Double])? = None,
) -> ExafsShell {
  {
    label,
    absorber,
    scatterer,
    coord_number,
    distance_r,
    sigma2,
    s02,
    delta_e0,
    c3,
    feff_table,
  }
}

///|
/// Constructs an `ExafsShell` directly from a parsed FEFF `ScatteringPathTable` (`feffNNNN.dat`),
/// defaulting `coord_number` to `table.degeneracy` and `distance_r` to `table.reff` when omitted.
pub fn ExafsShell::from_feff_table(
  label : String,
  scatterer : String,
  table : ScatteringPathTable,
  coord_number~ : Double? = None,
  distance_r~ : Double? = None,
  sigma2~ : Double = 0.005,
  s02~ : Double = 0.85,
  delta_e0~ : Double = 0.0,
  c3~ : Double = 0.0,
  absorber~ : String = "",
) -> ExafsShell {
  let n_val = match coord_number {
    Some(v) => v
    None => if table.degeneracy > 0.0 { table.degeneracy } else { 1.0 }
  }
  let r_val = match distance_r {
    Some(v) => v
    None => if table.reff > 0.2 { table.reff } else { 2.0 }
  }
  ExafsShell::new(
    label,
    scatterer,
    n_val,
    r_val,
    sigma2~,
    s02~,
    delta_e0~,
    c3~,
    absorber~,
    feff_table=Some(table.to_feff_table()),
  )
}

///|
/// Standard Teo-Lee (1979) / McKale (1988) tabulation wavevector grid (A^-1).
let mckale_k_grid : FixedArray[Double] = [
  2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0, 14.0, 16.0,
]

///|
fn interp_mckale_table(vals : FixedArray[Double], k : Double) -> Double {
  let n = mckale_k_grid.length()
  if k <= mckale_k_grid[0] {
    // Smooth linear extrapolation down to k = 0
    let slope = (vals[1] - vals[0]) / (mckale_k_grid[1] - mckale_k_grid[0])
    vals[0] + slope * (k - mckale_k_grid[0])
  } else if k >= mckale_k_grid[n - 1] {
    let slope = (vals[n - 1] - vals[n - 2]) /
      (mckale_k_grid[n - 1] - mckale_k_grid[n - 2])
    vals[n - 1] + slope * (k - mckale_k_grid[n - 1])
  } else {
    let mut lo = 0
    for i = 0; i + 1 < n; i = i + 1 {
      if k >= mckale_k_grid[i] && k <= mckale_k_grid[i + 1] {
        lo = i
        break
      }
    }
    let t = (k - mckale_k_grid[lo]) /
      (mckale_k_grid[lo + 1] - mckale_k_grid[lo])
    vals[lo] + t * (vals[lo + 1] - vals[lo])
  }
}

///|
/// Atomic number lookup for common XAFS absorbers and backscatterers.
fn element_atomic_number(sym : String) -> Int32 {
  match sym {
    "C" => 6
    "N" => 7
    "O" => 8
    "F" => 9
    "Al" => 13
    "Si" => 14
    "P" => 15
    "S" => 16
    "Cl" => 17
    "Ti" => 22
    "V" => 23
    "Cr" => 24
    "Mn" => 25
    "Fe" => 26
    "Co" => 27
    "Ni" => 28
    "Cu" => 29
    "Zn" => 30
    "Zr" => 40
    "Nb" => 41
    "Mo" => 42
    "Ru" => 44
    "Rh" => 45
    "Pd" => 46
    "Ag" => 47
    "Pt" => 78
    "Au" => 79
    _ => 26
  }
}

///|
/// Infers absorber symbol from explicit `absorber` field or `label` prefix (e.g. `"Fe-O"` -> `"Fe"`).
fn resolve_absorber_symbol(absorber : String, label : String) -> String {
  if absorber.length() > 0 {
    return absorber
  }
  let buf = StringBuilder()
  for ch in label {
    if ch == '-' || ch == '_' || ch == ' ' {
      break
    }
    buf.write_char(ch)
  }
  let cand = buf.to_string()
  if cand.length() > 0 && cand.length() <= 2 {
    cand
  } else {
    "Fe"
  }
}

///|
/// Central-atom K-edge phase shift `phi_c(k, Z_abs)` (rad) after Teo & Lee (1979) Table II.
/// Captures the absorber atomic-number dependence of the photoelectron outgoing/incoming phase.
fn central_atom_phase_shift(absorber : String, k : Double) -> Double {
  let z = element_atomic_number(absorber).to_double()
  // Teo-Lee (1979) K-edge central absorber phase shift parameterization:
  // slope softens gently with Z from ~-0.52 (C/O) to ~-0.38 (3d) to ~-0.28 (5d),
  // with smooth quadratic curvature and Z-dependent offset.
  let c0 = 2.85 - 0.085 * z + 0.00045 * z * z
  let c1 = -0.52 + 0.0046 * z - 0.000018 * z * z
  let c2 = 0.011 - 0.00006 * z
  c0 + c1 * k + c2 * k * k
}

///|
/// McKale (1988) / Teo-Lee (1979) element-dependent tabulated backscattering amplitude `F_b(k)` (A)
/// and backscattering phase shift `phi_b(k)` (rad) on `mckale_k_grid` for 23 key scatterers.
/// Note: Approximate plane/curved-wave tabulation intended for rapid modeling and exploration;
/// for publication-grade quantitative EXAFS fitting, supply path-specific `feffNNNN.dat` tables
/// via `parse_feff_dat` and `ExafsShell::from_feff_table`.
fn mckale_backscatter_table(
  scatterer : String,
) -> (FixedArray[Double], FixedArray[Double])? {
  match scatterer {
    // 2p light scatterers (C, N, O, F): strong low-k amplitude peaking at k ~ 2.5-3.5 A^-1
    "C" =>
      Some(
        (
          [
            0.65, 0.72, 0.56, 0.40, 0.28, 0.20, 0.14, 0.10, 0.08, 0.05, 0.03, 0.02,
          ],
          [
            -0.25, -0.68, -1.10, -1.50, -1.88, -2.23, -2.56, -2.87, -3.16, -3.68,
            -4.14, -4.55,
          ],
        ),
      )
    "N" =>
      Some(
        (
          [
            0.71, 0.80, 0.65, 0.48, 0.34, 0.25, 0.18, 0.13, 0.10, 0.06, 0.04, 0.03,
          ],
          [
            -0.05, -0.49, -0.92, -1.33, -1.72, -2.08, -2.42, -2.74, -3.04, -3.58,
            -4.05, -4.48,
          ],
        ),
      )
    "O" =>
      Some(
        (
          [
            0.74, 0.86, 0.73, 0.56, 0.42, 0.31, 0.23, 0.17, 0.13, 0.08, 0.05, 0.04,
          ],
          [
            0.14, -0.30, -0.74, -1.16, -1.56, -1.93, -2.28, -2.61, -2.92, -3.48,
            -3.96, -4.40,
          ],
        ),
      )
    "F" =>
      Some(
        (
          [
            0.75, 0.90, 0.80, 0.64, 0.49, 0.37, 0.28, 0.21, 0.16, 0.10, 0.07, 0.05,
          ],
          [
            0.32, -0.12, -0.56, -0.99, -1.40, -1.78, -2.14, -2.48, -2.80, -3.37,
            -3.87, -4.32,
          ],
        ),
      )
    // 3p scatterers (Al, Si, P, S, Cl): mid-k maximum around k ~ 3.8-4.8 A^-1
    "Al" =>
      Some(
        (
          [
            0.48, 0.68, 0.78, 0.71, 0.58, 0.46, 0.36, 0.28, 0.22, 0.14, 0.09, 0.06,
          ],
          [
            -1.45, -1.80, -2.14, -2.48, -2.81, -3.13, -3.44, -3.74, -4.02, -4.55,
            -5.02, -5.44,
          ],
        ),
      )
    "Si" =>
      Some(
        (
          [
            0.45, 0.67, 0.82, 0.77, 0.65, 0.52, 0.41, 0.32, 0.25, 0.16, 0.11, 0.07,
          ],
          [
            -1.22, -1.56, -1.90, -2.24, -2.57, -2.90, -3.21, -3.51, -3.80, -4.34,
            -4.82, -5.25,
          ],
        ),
      )
    "P" =>
      Some(
        (
          [
            0.43, 0.66, 0.85, 0.83, 0.71, 0.58, 0.46, 0.37, 0.29, 0.19, 0.13, 0.09,
          ],
          [
            -0.98, -1.32, -1.66, -2.00, -2.33, -2.66, -2.98, -3.29, -3.58, -4.13,
            -4.62, -5.06,
          ],
        ),
      )
    "S" =>
      Some(
        (
          [
            0.41, 0.64, 0.86, 0.88, 0.77, 0.64, 0.52, 0.42, 0.34, 0.22, 0.15, 0.10,
          ],
          [
            -0.75, -1.09, -1.43, -1.77, -2.10, -2.43, -2.75, -3.06, -3.36, -3.92,
            -4.42, -4.87,
          ],
        ),
      )
    "Cl" =>
      Some(
        (
          [
            0.40, 0.62, 0.85, 0.91, 0.83, 0.70, 0.58, 0.47, 0.38, 0.26, 0.18, 0.12,
          ],
          [
            -0.52, -0.86, -1.20, -1.54, -1.88, -2.21, -2.53, -2.84, -3.14, -3.71,
            -4.22, -4.68,
          ],
        ),
      )
    // 3d transition metals (Ti..Zn): classic McKale/Teo-Lee peak shifting from k ~ 5.5 (Ti) to ~ 7.5 (Zn)
    "Ti" =>
      Some(
        (
          [
            0.42, 0.46, 0.58, 0.74, 0.80, 0.75, 0.65, 0.54, 0.44, 0.30, 0.21, 0.15,
          ],
          [
            -2.20, -2.38, -2.62, -2.90, -3.20, -3.50, -3.80, -4.09, -4.37, -4.90,
            -5.38, -5.82,
          ],
        ),
      )
    "V" =>
      Some(
        (
          [
            0.40, 0.44, 0.55, 0.72, 0.82, 0.79, 0.69, 0.58, 0.48, 0.33, 0.23, 0.16,
          ],
          [
            -1.98, -2.16, -2.40, -2.68, -2.98, -3.29, -3.59, -3.88, -4.16, -4.70,
            -5.19, -5.64,
          ],
        ),
      )
    "Cr" =>
      Some(
        (
          [
            0.39, 0.42, 0.52, 0.69, 0.82, 0.82, 0.74, 0.63, 0.52, 0.36, 0.25, 0.18,
          ],
          [
            -1.76, -1.94, -2.18, -2.46, -2.76, -3.07, -3.37, -3.67, -3.96, -4.50,
            -5.00, -5.46,
          ],
        ),
      )
    "Mn" =>
      Some(
        (
          [
            0.38, 0.40, 0.49, 0.66, 0.81, 0.85, 0.78, 0.67, 0.56, 0.39, 0.28, 0.20,
          ],
          [
            -1.54, -1.72, -1.96, -2.24, -2.54, -2.85, -3.16, -3.46, -3.75, -4.30,
            -4.81, -5.28,
          ],
        ),
      )
    "Fe" =>
      Some(
        (
          [
            0.37, 0.38, 0.47, 0.63, 0.80, 0.87, 0.82, 0.72, 0.60, 0.43, 0.30, 0.22,
          ],
          [
            -1.32, -1.50, -1.74, -2.02, -2.32, -2.63, -2.94, -3.24, -3.54, -4.10,
            -4.62, -5.10,
          ],
        ),
      )
    "Co" =>
      Some(
        (
          [
            0.36, 0.36, 0.45, 0.60, 0.78, 0.88, 0.85, 0.76, 0.64, 0.46, 0.33, 0.24,
          ],
          [
            -1.10, -1.28, -1.52, -1.80, -2.10, -2.41, -2.72, -3.03, -3.33, -3.90,
            -4.43, -4.92,
          ],
        ),
      )
    "Ni" =>
      Some(
        (
          [
            0.35, 0.35, 0.43, 0.57, 0.75, 0.88, 0.88, 0.80, 0.69, 0.50, 0.36, 0.26,
          ],
          [
            -0.88, -1.06, -1.30, -1.58, -1.88, -2.19, -2.50, -2.81, -3.12, -3.70,
            -4.24, -4.74,
          ],
        ),
      )
    "Cu" =>
      Some(
        (
          [
            0.34, 0.33, 0.41, 0.54, 0.72, 0.87, 0.90, 0.84, 0.73, 0.54, 0.39, 0.29,
          ],
          [
            -0.66, -0.84, -1.08, -1.36, -1.66, -1.97, -2.28, -2.60, -2.91, -3.50,
            -4.05, -4.56,
          ],
        ),
      )
    "Zn" =>
      Some(
        (
          [
            0.33, 0.32, 0.39, 0.51, 0.68, 0.85, 0.91, 0.87, 0.77, 0.58, 0.42, 0.31,
          ],
          [
            -0.44, -0.62, -0.86, -1.14, -1.44, -1.75, -2.07, -2.39, -2.70, -3.30,
            -3.86, -4.38,
          ],
        ),
      )
    // 4d transition metals (Mo, Pd, Ag): Ramsauer-Townsend dip near k ~ 4.5-6 A^-1 + high-k lobe ~ 8.5-10 A^-1
    "Mo" =>
      Some(
        (
          [
            0.55, 0.48, 0.30, 0.22, 0.44, 0.68, 0.83, 0.88, 0.84, 0.68, 0.52, 0.39,
          ],
          [
            -2.40, -2.85, -3.20, -1.60, -1.45, -1.72, -2.02, -2.32, -2.62, -3.20,
            -3.74, -4.24,
          ],
        ),
      )
    "Pd" =>
      Some(
        (
          [
            0.52, 0.50, 0.34, 0.18, 0.36, 0.62, 0.81, 0.90, 0.90, 0.76, 0.59, 0.45,
          ],
          [
            -1.95, -2.42, -2.85, -1.10, -0.95, -1.24, -1.55, -1.86, -2.17, -2.78,
            -3.34, -3.86,
          ],
        ),
      )
    "Ag" =>
      Some(
        (
          [
            0.51, 0.51, 0.36, 0.17, 0.33, 0.59, 0.79, 0.90, 0.92, 0.79, 0.62, 0.47,
          ],
          [
            -1.80, -2.28, -2.72, -0.95, -0.80, -1.10, -1.42, -1.74, -2.05, -2.66,
            -3.23, -3.76,
          ],
        ),
      )
    // 5d heavy metals (Pt, Au): deep Ramsauer-Townsend minimum around k ~ 6 A^-1 + strong high-k lobe ~ 10-12 A^-1
    "Pt" =>
      Some(
        (
          [
            0.62, 0.70, 0.60, 0.36, 0.18, 0.38, 0.64, 0.84, 0.96, 0.98, 0.85, 0.70,
          ],
          [
            -1.35, -1.85, -2.35, -2.80, -0.60, -0.35, -0.62, -0.92, -1.22, -1.84,
            -2.44, -3.00,
          ],
        ),
      )
    "Au" =>
      Some(
        (
          [
            0.63, 0.72, 0.62, 0.38, 0.17, 0.35, 0.62, 0.83, 0.97, 1.00, 0.88, 0.73,
          ],
          [
            -1.20, -1.70, -2.20, -2.66, -0.45, -0.20, -0.48, -0.78, -1.09, -1.72,
            -2.32, -2.89,
          ],
        ),
      )
    _ => None
  }
}

///|
/// Evaluates the approximate McKale (1988) / Teo-Lee (1979) element-dependent scattering
/// amplitude `F_b(k, Z_scat)` (A), total phase shift `phi_c(k, Z_abs) + phi_b(k, Z_scat)` (rad),
/// and universal photoelectron mean free path `lambda(k)` (A).
/// Note: This tabulated approximation is suitable for qualitative modeling and quick fits;
/// for publication-grade EXAFS analysis, parse ab-initio `feffNNNN.dat` files via `parse_feff_dat`.
pub fn mckale_scattering_amp_phase(
  absorber : String,
  scatterer : String,
  k : Double,
) -> (Double, Double, Double) {
  // Universal electron mean free path curve (minimum ~5 A around k=4 A^-1, rising at low & high k)
  let lambda = 4.5 + 0.055 * k * k + 18.0 / (k * k + 1.5)
  let phi_c = central_atom_phase_shift(absorber, k)
  match mckale_backscatter_table(scatterer) {
    Some((amp_tbl, phi_tbl)) => {
      let amp_raw = interp_mckale_table(amp_tbl, k)
      let amp = if amp_raw > 0.005 { amp_raw } else { 0.005 }
      let phi_b = interp_mckale_table(phi_tbl, k)
      (amp, phi_c + phi_b, lambda)
    }
    None => {
      // Smooth approximate parametric fallback for unlisted scatterers
      let amp = 0.70 * @math.exp(-0.15 * k) + 0.10
      let phi_b = -0.35 * k - 0.5
      (amp, phi_c + phi_b, lambda)
    }
  }
}

///|
/// Evaluates the standard multi-shell EXAFS equation `chi(k)` on grid `k_grid`.
pub fn simulate_exafs_k(
  k_grid : Array[Double],
  shells : Array[ExafsShell],
) -> Array[Double] {
  let n = k_grid.length()
  let chi : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let k0 = k_grid[i]
    if k0 < 0.2 {
      continue
    }
    let mut sum = 0.0
    for sh in shells {
      let k2_shifted = k0 * k0 - E_TO_K2_CONST * sh.delta_e0
      if k2_shifted <= 0.04 {
        continue
      }
      let kp = k2_shifted.sqrt()
      let (amp, phase, lambda) = match sh.feff_table {
        Some((tk, tf, tp, tl)) =>
          (
            interp_linear(tk, tf, kp),
            interp_linear(tk, tp, kp),
            interp_linear(tk, tl, kp),
          )
        None => {
          let abs_sym = resolve_absorber_symbol(sh.absorber, sh.label)
          mckale_scattering_amp_phase(abs_sym, sh.scatterer, kp)
        }
      }
      let r = sh.distance_r
      if r <= 0.2 {
        continue
      }
      let damp = @math.exp(-2.0 * kp * kp * sh.sigma2 - 2.0 * r / lambda)
      let arg = 2.0 * kp * r + phase - 4.0 / 3.0 * sh.c3 * kp * kp * kp
      sum += sh.s02 *
        sh.coord_number *
        amp *
        damp *
        @math.sin(arg) /
        (kp * r * r)
    }
    chi[i] = sum
  }
  chi
}

///|
/// Flags controlling which EXAFS shell parameters are refined.
#derive(Eq, Debug)
pub struct ExafsFitFlags {
  refine_coord_number : Bool
  refine_distance_r : Bool
  refine_sigma2 : Bool
  refine_delta_e0 : Bool
  refine_c3 : Bool
}

///|
pub fn ExafsFitFlags::default(
  refine_coord_number~ : Bool = true,
  refine_distance_r~ : Bool = true,
  refine_sigma2~ : Bool = true,
  refine_delta_e0~ : Bool = true,
  refine_c3~ : Bool = false,
) -> ExafsFitFlags {
  {
    refine_coord_number,
    refine_distance_r,
    refine_sigma2,
    refine_delta_e0,
    refine_c3,
  }
}

///|
/// Result of Artemis-style EXAFS shell fitting (in `k`-space or `R`-space).
#derive(Debug)
pub struct ExafsFitResult {
  converged : Bool
  shells : Array[ExafsShell]
  k : Array[Double]
  chi_obs : Array[Double]
  chi_calc : Array[Double]
  ft_obs : ExafsFtResult
  ft_calc : ExafsFtResult
  /// EXAFS R-factor (`sum |obs - calc|^2 / sum |obs|^2`).
  r_factor : Double
  reduced_chi_sq : Double
  parameter_names : Array[String]
  parameter_values : Array[Double]
  parameter_esds : Array[Double]?
}

///|
/// Fits multi-shell EXAFS parameters against observed `(k, chi_obs)` in `k`-space
/// over `[k_min, k_max]` with `k^k_weight` weighting, and computes both `k`-space and `R`-space curves.
pub fn fit_exafs_kspace(
  k : Array[Double],
  chi_obs : Array[Double],
  initial_shells : Array[ExafsShell],
  k_min~ : Double = 2.5,
  k_max~ : Double = 12.0,
  k_weight~ : Double = 2.0,
  flags~ : ExafsFitFlags = ExafsFitFlags::default(),
  share_delta_e0~ : Bool = true,
) -> ExafsFitResult raise XafsError {
  let n_sh = initial_shells.length()
  if n_sh == 0 {
    raise InvalidRange("EXAFS fitting requires at least 1 shell")
  }
  let fit_indices : Array[Int32] = []
  for i = 0; i < k.length(); i = i + 1 {
    if k[i] >= k_min && k[i] <= k_max {
      fit_indices.push(i)
    }
  }
  let n_fit = fit_indices.length()
  if n_fit < 6 {
    raise InvalidRange("too few k-space points in [k_min, k_max]")
  }
  let params : Array[@curvefit.Parameter] = []
  let idx_e0_shared = params.length()
  if share_delta_e0 {
    params.push(
      @curvefit.parameter(
        "delta_e0",
        initial_shells[0].delta_e0,
        lower=-15.0,
        upper=15.0,
        fixed=!flags.refine_delta_e0,
        scale=1.0,
      ),
    )
  }
  let sh_names = unique_names(
    Array::makei(n_sh, fn(s) { initial_shells[s].label }),
  )
  let sh_offsets : Array[Int32] = []
  for s = 0; s < n_sh; s = s + 1 {
    let sh = initial_shells[s]
    sh_offsets.push(params.length())
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_N",
        sh.coord_number,
        lower=bound_lo(0.1, sh.coord_number),
        upper=bound_hi(24.0, sh.coord_number),
        fixed=!flags.refine_coord_number,
        scale=1.0,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_R",
        sh.distance_r,
        lower=sh.distance_r - 0.6,
        upper=sh.distance_r + 0.6,
        fixed=!flags.refine_distance_r,
        scale=0.05,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_sigma2",
        sh.sigma2,
        lower=bound_lo(0.0005, sh.sigma2),
        upper=bound_hi(0.05, sh.sigma2),
        fixed=!flags.refine_sigma2,
        scale=0.002,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_C3",
        sh.c3,
        lower=bound_lo(-0.01, sh.c3),
        upper=bound_hi(0.01, sh.c3),
        fixed=!flags.refine_c3,
        scale=0.0005,
      ),
    )
    if !share_delta_e0 {
      params.push(
        @curvefit.parameter(
          "\{sh_names[s]}_dE0",
          sh.delta_e0,
          lower=bound_lo(-15.0, sh.delta_e0),
          upper=bound_hi(15.0, sh.delta_e0),
          fixed=!flags.refine_delta_e0,
          scale=1.0,
        ),
      )
    }
  }

  let unpack = fn(p : Array[Double]) -> Array[ExafsShell] {
    Array::makei(n_sh, fn(s) {
      let base = initial_shells[s]
      let off = sh_offsets[s]
      let de0 = if share_delta_e0 { p[idx_e0_shared] } else { p[off + 4] }
      {
        label: base.label,
        absorber: base.absorber,
        scatterer: base.scatterer,
        coord_number: p[off],
        distance_r: p[off + 1],
        sigma2: p[off + 2],
        s02: base.s02,
        delta_e0: de0,
        c3: p[off + 3],
        feff_table: base.feff_table,
      }
    })
  }

  let k_sub = Array::makei(n_fit, fn(j) { k[fit_indices[j]] })
  let kw_arr = Array::makei(n_fit, fn(j) { @math.pow(k_sub[j], k_weight) })
  let y_sub = Array::makei(n_fit, fn(j) { kw_arr[j] * chi_obs[fit_indices[j]] })

  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    let shs = unpack(p)
    let c_sub = simulate_exafs_k(k_sub, shs)
    Array::makei(n_fit, fn(j) { kw_arr[j] * c_sub[j] - y_sub[j] })
  }

  let fit = match @curvefit.solve(params, residual_fn) {
    Ok(r) => r
    Err(e) =>
      raise FitFailed(
        "EXAFS k-space curvefit failed: \{curvefit_error_message(e)}",
      )
  }
  let final_shells = unpack(fit.values)
  let chi_calc = simulate_exafs_k(k, final_shells)
  let mut ss_res = 0.0
  let mut ss_obs = 0.0
  for j = 0; j < n_fit; j = j + 1 {
    let idx = fit_indices[j]
    let yo = kw_arr[j] * chi_obs[idx]
    let yc = kw_arr[j] * chi_calc[idx]
    let d = yo - yc
    ss_res += d * d
    ss_obs += yo * yo
  }
  let r_factor = if ss_obs > 1.0e-15 { ss_res / ss_obs } else { 0.0 }
  let mut n_free = 0
  for par in params {
    if !par.fixed {
      n_free += 1
    }
  }
  let dof = if n_fit > n_free { n_fit - n_free } else { 1 }
  let ft_obs = forward_ft_exafs(k, chi_obs, k_min~, k_max~, k_weight~)
  let ft_calc = forward_ft_exafs(k, chi_calc, k_min~, k_max~, k_weight~)
  {
    converged: fit.termination.converged(),
    shells: final_shells,
    k: k.copy(),
    chi_obs: chi_obs.copy(),
    chi_calc,
    ft_obs,
    ft_calc,
    r_factor,
    reduced_chi_sq: ss_res / dof.to_double(),
    parameter_names: fit.names,
    parameter_values: fit.values,
    parameter_esds: fit.standard_errors,
  }
}

///|
/// Fits multi-shell EXAFS parameters in `R`-space (matching both real and imaginary parts
/// of `chi_tilde(R)` over `[r_min, r_max]`, just like Artemis/IFEFFIT!).
pub fn fit_exafs_rspace(
  k : Array[Double],
  chi_obs : Array[Double],
  initial_shells : Array[ExafsShell],
  k_min~ : Double = 2.5,
  k_max~ : Double = 12.0,
  r_min~ : Double = 1.0,
  r_max~ : Double = 3.2,
  k_weight~ : Double = 2.0,
  window~ : FtWindow = Hanning,
  flags~ : ExafsFitFlags = ExafsFitFlags::default(),
  share_delta_e0~ : Bool = true,
) -> ExafsFitResult raise XafsError {
  let n_sh = initial_shells.length()
  if n_sh == 0 {
    raise InvalidRange("EXAFS R-space fitting requires at least 1 shell")
  }
  let ft_obs = forward_ft_exafs(
    k,
    chi_obs,
    k_min~,
    k_max~,
    k_weight~,
    window~,
    r_max=r_max + 2.0,
    r_step=0.05,
  )
  let r_idx : Array[Int32] = []
  for j = 0; j < ft_obs.r.length(); j = j + 1 {
    if ft_obs.r[j] >= r_min && ft_obs.r[j] <= r_max {
      r_idx.push(j)
    }
  }
  let nr_fit = r_idx.length()
  if nr_fit < 4 {
    raise InvalidRange("too few R-space points in [r_min, r_max]")
  }
  let params : Array[@curvefit.Parameter] = []
  let idx_e0_shared = params.length()
  if share_delta_e0 {
    params.push(
      @curvefit.parameter(
        "delta_e0",
        initial_shells[0].delta_e0,
        lower=-15.0,
        upper=15.0,
        fixed=!flags.refine_delta_e0,
        scale=1.0,
      ),
    )
  }
  let sh_names = unique_names(
    Array::makei(n_sh, fn(s) { initial_shells[s].label }),
  )
  let sh_offsets : Array[Int32] = []
  for s = 0; s < n_sh; s = s + 1 {
    let sh = initial_shells[s]
    sh_offsets.push(params.length())
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_N",
        sh.coord_number,
        lower=bound_lo(0.1, sh.coord_number),
        upper=bound_hi(24.0, sh.coord_number),
        fixed=!flags.refine_coord_number,
        scale=1.0,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_R",
        sh.distance_r,
        lower=sh.distance_r - 0.6,
        upper=sh.distance_r + 0.6,
        fixed=!flags.refine_distance_r,
        scale=0.05,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_sigma2",
        sh.sigma2,
        lower=bound_lo(0.0005, sh.sigma2),
        upper=bound_hi(0.05, sh.sigma2),
        fixed=!flags.refine_sigma2,
        scale=0.002,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh_names[s]}_C3",
        sh.c3,
        lower=bound_lo(-0.01, sh.c3),
        upper=bound_hi(0.01, sh.c3),
        fixed=!flags.refine_c3,
        scale=0.0005,
      ),
    )
    if !share_delta_e0 {
      params.push(
        @curvefit.parameter(
          "\{sh_names[s]}_dE0",
          sh.delta_e0,
          lower=bound_lo(-15.0, sh.delta_e0),
          upper=bound_hi(15.0, sh.delta_e0),
          fixed=!flags.refine_delta_e0,
          scale=1.0,
        ),
      )
    }
  }
  let unpack = fn(p : Array[Double]) -> Array[ExafsShell] {
    Array::makei(n_sh, fn(s) {
      let base = initial_shells[s]
      let off = sh_offsets[s]
      let de0 = if share_delta_e0 { p[idx_e0_shared] } else { p[off + 4] }
      {
        label: base.label,
        absorber: base.absorber,
        scatterer: base.scatterer,
        coord_number: p[off],
        distance_r: p[off + 1],
        sigma2: p[off + 2],
        s02: base.s02,
        delta_e0: de0,
        c3: p[off + 3],
        feff_table: base.feff_table,
      }
    })
  }
  let residual_fn = fn(p : Array[Double]) -> Array[Double] {
    try {
      let shs = unpack(p)
      let c_k = simulate_exafs_k(k, shs)
      let ft_c = forward_ft_exafs(
        k,
        c_k,
        k_min~,
        k_max~,
        k_weight~,
        window~,
        r_max=r_max + 2.0,
        r_step=0.05,
      )
      let out : Array[Double] = Array::make(nr_fit * 2, 0.0)
      for j = 0; j < nr_fit; j = j + 1 {
        let ri = r_idx[j]
        out[2 * j] = ft_c.chir_re[ri] - ft_obs.chir_re[ri]
        out[2 * j + 1] = ft_c.chir_im[ri] - ft_obs.chir_im[ri]
      }
      out
    } catch {
      _ => Array::make(nr_fit * 2, 1.0e9)
    }
  }
  let fit = match @curvefit.solve(params, residual_fn) {
    Ok(r) => r
    Err(e) =>
      raise FitFailed(
        "EXAFS R-space curvefit failed: \{curvefit_error_message(e)}",
      )
  }
  let final_shells = unpack(fit.values)
  let chi_calc = simulate_exafs_k(k, final_shells)
  // Reported FTs must cover the whole fit window [r_min, r_max] (default FT stops at 6 A).
  let r_out = if r_max + 2.0 > 6.0 { r_max + 2.0 } else { 6.0 }
  let ft_obs_fine = forward_ft_exafs(
    k,
    chi_obs,
    k_min~,
    k_max~,
    k_weight~,
    window~,
    r_max=r_out,
  )
  let ft_calc_fine = forward_ft_exafs(
    k,
    chi_calc,
    k_min~,
    k_max~,
    k_weight~,
    window~,
    r_max=r_out,
  )
  let mut ss_res = 0.0
  let mut ss_obs = 0.0
  for j = 0; j < ft_obs_fine.r.length(); j = j + 1 {
    if ft_obs_fine.r[j] >= r_min && ft_obs_fine.r[j] <= r_max {
      let dr = ft_obs_fine.chir_re[j] - ft_calc_fine.chir_re[j]
      let di = ft_obs_fine.chir_im[j] - ft_calc_fine.chir_im[j]
      ss_res += dr * dr + di * di
      ss_obs += ft_obs_fine.chir_re[j] * ft_obs_fine.chir_re[j] +
        ft_obs_fine.chir_im[j] * ft_obs_fine.chir_im[j]
    }
  }
  let r_factor = if ss_obs > 1.0e-15 { ss_res / ss_obs } else { 0.0 }
  let mut n_free = 0
  for par in params {
    if !par.fixed {
      n_free += 1
    }
  }
  let dof = if nr_fit * 2 > n_free { nr_fit * 2 - n_free } else { 1 }
  {
    converged: fit.termination.converged(),
    shells: final_shells,
    k: k.copy(),
    chi_obs: chi_obs.copy(),
    chi_calc,
    ft_obs: ft_obs_fine,
    ft_calc: ft_calc_fine,
    r_factor,
    reduced_chi_sq: ss_res / dof.to_double(),
    parameter_names: fit.names,
    parameter_values: fit.values,
    parameter_esds: fit.standard_errors,
  }
}

///|
/// Lower parameter bound that always admits the initial value (curvefit rejects
/// out-of-bound initial values even for fixed parameters).
fn bound_lo(default : Double, initial : Double) -> Double {
  if initial < default {
    initial
  } else {
    default
  }
}

///|
/// Upper parameter bound that always admits the initial value.
fn bound_hi(default : Double, initial : Double) -> Double {
  if initial > default {
    initial
  } else {
    default
  }
}

///|
/// Makes user-supplied labels unique for curvefit parameter names: the first occurrence
/// keeps its label, later duplicates get a `#<index>` suffix.
fn unique_names(labels : Array[String]) -> Array[String] {
  let seen : Map[String, Bool] = Map([])
  let out : Array[String] = []
  for i = 0; i < labels.length(); i = i + 1 {
    let mut name = labels[i]
    if seen.contains(name) {
      name = "\{labels[i]}#\{i}"
    }
    seen[name] = true
    out.push(name)
  }
  out
}

///|
fn curvefit_error_message(e : @curvefit.FitError) -> String {
  match e {
    @curvefit.InvalidParameter(m) => "invalid parameter: \{m}"
    @curvefit.InvalidOptions(m) => "invalid options: \{m}"
    @curvefit.InvalidData(m) => "invalid data: \{m}"
    @curvefit.InvalidResidual(m) => "invalid residual: \{m}"
    @curvefit.InvalidJacobian(m) => "invalid jacobian: \{m}"
  }
}
