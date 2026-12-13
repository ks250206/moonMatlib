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
/// Evaluates a smooth cubic B-spline basis function on uniform knots using truncated power
/// + cubic polynomial basis (naturally C^2 smooth, matching AUTOBK knot spacing `2*Rbkg*dk/pi`).
fn eval_spline_basis_row(u : Double, knots : Array[Double]) -> Array[Double] {
  let n_k = knots.length()
  let m = 4 + n_k
  let row : Array[Double] = Array::make(m, 0.0)
  row[0] = 1.0
  row[1] = u
  row[2] = u * u
  row[3] = u * u * u
  for j = 0; j < n_k; j = j + 1 {
    let d = u - knots[j]
    if d > 0.0 {
      row[4 + j] = d * d * d
    }
  }
  row
}

///|
/// Extracts `chi(k) = (mu(k) - mu_0(k)) / edge_step` from a normalized XAFS spectrum using
/// an AUTOBK-style `R_bkg`-constrained smooth cubic spline background `mu_0(k)` resampled onto
/// a uniform `k` grid (`dk = 0.05 A^-1` by default).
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
  // AUTOBK rule of thumb: N_knots_interior ~ floor(2 * R_bkg * dk / pi) - 2
  let n_total = (2.0 * rbkg * dk_span / @math.PI).floor().to_int()
  let n_int = if n_total - 2 < 1 {
    1
  } else if n_total - 2 > 14 {
    14
  } else {
    n_total - 2
  }
  let knots : Array[Double] = Array::makei(n_int, fn(j) {
    (j + 1).to_double() / (n_int + 1).to_double()
  })
  let m = 4 + n_int
  // Build weighted normal design matrix with tiny ridge regularization on truncated cubic terms
  let n_rows = n + n_int
  let a_data : Array[Double] = Array::make(n_rows * m, 0.0)
  let b_data : Array[Double] = Array::make(n_rows, 0.0)
  for i = 0; i < n; i = i + 1 {
    let u = (raw_k[i] - k_min) / dk_span
    let w = @math.pow(
      if raw_k[i] > 0.5 {
        raw_k[i]
      } else {
        0.5
      },
      k_weight_bkg * 0.5,
    )
    let row = eval_spline_basis_row(u, knots)
    for j = 0; j < m; j = j + 1 {
      a_data[i * m + j] = w * row[j]
    }
    b_data[i] = w * raw_mu[i]
  }
  // Light smoothness penalty on spline jump discontinuities
  let reg = 1.0e-3
  for j = 0; j < n_int; j = j + 1 {
    a_data[(n + j) * m + (4 + j)] = reg
    b_data[n + j] = 0.0
  }
  let a_mat = @linalg.Matrix::new(n_rows, m, a_data)
  let b_vec = @linalg.Vector::new(b_data)
  let coeffs = @linalg.lstsq(a_mat, b_vec) catch {
    _ => raise FitFailed("EXAFS spline background solve failed")
  }
  let bkg_mu0 : Array[Double] = Array::make(n, 0.0)
  let raw_chi : Array[Double] = Array::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let u = (raw_k[i] - k_min) / dk_span
    let row = eval_spline_basis_row(u, knots)
    let mut s = 0.0
    for j = 0; j < m; j = j + 1 {
      s += coeffs.get(j) * row[j]
    }
    bkg_mu0[i] = s
    raw_chi[i] = (raw_mu[i] - s) / norm.edge_step
  }
  // Resample onto uniform k grid [0, k_max] with spacing k_step
  let n_grid = (k_max / k_step).floor().to_int() + 1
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
/// Evaluates the EXAFS Fourier-transform window `W(k)` over `[k_min, k_max]` with sill width `dk`.
pub fn eval_ft_window(
  k : Double,
  k_min : Double,
  k_max : Double,
  dk : Double,
  window : FtWindow,
) -> Double {
  let half_dk = 0.5 * (if dk > 0.0 { dk } else { 1.0 })
  let lo0 = k_min - half_dk
  let lo1 = k_min + half_dk
  let hi0 = k_max - half_dk
  let hi1 = k_max + half_dk
  if k <= lo0 || k >= hi1 {
    return 0.0
  }
  match window {
    Hanning | Tukey =>
      if k < lo1 {
        let s = @math.sin(0.5 * @math.PI * (k - lo0) / (lo1 - lo0))
        s * s
      } else if k > hi0 {
        let s = @math.cos(0.5 * @math.PI * (k - hi0) / (hi1 - hi0))
        s * s
      } else {
        1.0
      }
    Sine =>
      if k <= k_min || k >= k_max {
        0.0
      } else {
        @math.sin(@math.PI * (k - k_min) / (k_max - k_min))
      }
    KaiserBessel => {
      // Smooth bell approximation to Kaiser-Bessel (beta = pi * dk)
      let mid = 0.5 * (k_min + k_max)
      let half = 0.5 * (k_max - k_min)
      if half <= 1.0e-9 {
        return 0.0
      }
      let u = (k - mid) / half
      if u.abs() >= 1.0 {
        0.0
      } else {
        let beta = 2.0 + dk
        let arg = (1.0 - u * u).sqrt()
        // I_0(beta * arg) / I_0(beta) via 8-term Bessel series
        let i0 = fn(x : Double) -> Double {
          let mut sum = 1.0
          let mut term = 1.0
          let x2 = 0.25 * x * x
          for m = 1; m <= 10; m = m + 1 {
            term *= x2 / (m * m).to_double()
            sum += term
          }
          sum
        }
        i0(beta * arg) / i0(beta)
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
/// with `k_weight` (`1.0`, `2.0`, `3.0`) and window `window`.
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
  let nr = (r_max / r_step).floor().to_int() + 1
  let r_arr : Array[Double] = Array::makei(nr, fn(j) { j.to_double() * r_step })
  let re_arr : Array[Double] = Array::make(nr, 0.0)
  let im_arr : Array[Double] = Array::make(nr, 0.0)
  let mag_arr : Array[Double] = Array::make(nr, 0.0)
  let norm = 1.0 / (2.0 * @math.PI).sqrt()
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
/// Parameterized single-scattering EXAFS shell (Artemis / FEFF path representation).
#derive(Debug)
pub struct ExafsShell {
  label : String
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
  feff_table~ : (Array[Double], Array[Double], Array[Double], Array[Double])? = None,
) -> ExafsShell {
  {
    label,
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
/// Built-in Teo-Lee / McKale-style smooth backscattering amplitude `F(k)`, phase shift `phi(k)`,
/// and photoelectron mean free path `lambda(k)` (A) for common light and transition-metal scatterers.
fn default_scattering_amp_phase(
  scatterer : String,
  k : Double,
) -> (Double, Double, Double) {
  // Universal electron mean free path curve (minimum ~5 A around k=4 A^-1, rising at low & high k)
  let lambda = 4.5 + 0.055 * k * k + 18.0 / (k * k + 1.5)
  match scatterer {
    "O" | "N" | "C" | "F" => {
      // Light backscatters: peak at low k (~2-3 A^-1), monotonic decay
      let amp = 0.92 * @math.exp(-0.22 * k) / (1.0 + 0.03 * k * k) + 0.05
      let phase = -0.82 * k + 0.018 * k * k + 2.15
      (amp, phase, lambda)
    }
    "Si" | "Al" | "P" | "S" | "Cl" => {
      // 3p scatterers: moderate peak around k ~ 4 A^-1
      let amp = (0.35 + 0.55 * @math.exp(-0.14 * (k - 3.8) * (k - 3.8))) *
        @math.exp(-0.07 * k)
      let phase = -0.68 * k + 0.015 * k * k + 1.45
      (amp, phase, lambda)
    }
    "Ti" | "V" | "Cr" | "Mn" | "Fe" | "Co" | "Ni" | "Cu" | "Zn" => {
      // 3d transition metals: classic Ramsauer-Townsend peak near k ~ 6-7 A^-1
      let amp = 0.25 * @math.exp(-0.12 * k) +
        0.72 * @math.exp(-0.08 * (k - 6.4) * (k - 6.4))
      let phase = -0.58 * k + 0.012 * k * k + 0.85
      (amp, phase, lambda)
    }
    "Pt" | "Au" | "Ag" | "Pd" | "Ru" | "Rh" | "Zr" | "Nb" => {
      // Heavy 4d/5d scatterers: strong high-k amplitude envelope
      let amp = 0.30 * @math.exp(-0.08 * k) +
        0.85 * @math.exp(-0.055 * (k - 8.2) * (k - 8.2))
      let phase = -0.52 * k + 0.010 * k * k - 0.35
      (amp, phase, lambda)
    }
    _ => {
      let amp = 0.70 * @math.exp(-0.15 * k) + 0.10
      let phase = -0.65 * k + 1.2
      (amp, phase, lambda)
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
        None => default_scattering_amp_phase(sh.scatterer, kp)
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
  let sh_offsets : Array[Int32] = []
  for s = 0; s < n_sh; s = s + 1 {
    let sh = initial_shells[s]
    sh_offsets.push(params.length())
    params.push(
      @curvefit.parameter(
        "\{sh.label}_N",
        sh.coord_number,
        lower=0.1,
        upper=24.0,
        fixed=!flags.refine_coord_number,
        scale=1.0,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh.label}_R",
        sh.distance_r,
        lower=sh.distance_r - 0.6,
        upper=sh.distance_r + 0.6,
        fixed=!flags.refine_distance_r,
        scale=0.05,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh.label}_sigma2",
        sh.sigma2,
        lower=0.0005,
        upper=0.05,
        fixed=!flags.refine_sigma2,
        scale=0.002,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh.label}_C3",
        sh.c3,
        lower=-0.01,
        upper=0.01,
        fixed=!flags.refine_c3,
        scale=0.0005,
      ),
    )
    if !share_delta_e0 {
      params.push(
        @curvefit.parameter(
          "\{sh.label}_dE0",
          sh.delta_e0,
          lower=-15.0,
          upper=15.0,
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
    Err(_) => raise FitFailed("EXAFS k-space curvefit failed")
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
  let sh_offsets : Array[Int32] = []
  for s = 0; s < n_sh; s = s + 1 {
    let sh = initial_shells[s]
    sh_offsets.push(params.length())
    params.push(
      @curvefit.parameter(
        "\{sh.label}_N",
        sh.coord_number,
        lower=0.1,
        upper=24.0,
        fixed=!flags.refine_coord_number,
        scale=1.0,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh.label}_R",
        sh.distance_r,
        lower=sh.distance_r - 0.6,
        upper=sh.distance_r + 0.6,
        fixed=!flags.refine_distance_r,
        scale=0.05,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh.label}_sigma2",
        sh.sigma2,
        lower=0.0005,
        upper=0.05,
        fixed=!flags.refine_sigma2,
        scale=0.002,
      ),
    )
    params.push(
      @curvefit.parameter(
        "\{sh.label}_C3",
        sh.c3,
        lower=-0.01,
        upper=0.01,
        fixed=!flags.refine_c3,
        scale=0.0005,
      ),
    )
    if !share_delta_e0 {
      params.push(
        @curvefit.parameter(
          "\{sh.label}_dE0",
          sh.delta_e0,
          lower=-15.0,
          upper=15.0,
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
    Err(_) => raise FitFailed("EXAFS R-space curvefit failed")
  }
  let final_shells = unpack(fit.values)
  let chi_calc = simulate_exafs_k(k, final_shells)
  let ft_obs_fine = forward_ft_exafs(
    k,
    chi_obs,
    k_min~,
    k_max~,
    k_weight~,
    window~,
  )
  let ft_calc_fine = forward_ft_exafs(
    k,
    chi_calc,
    k_min~,
    k_max~,
    k_weight~,
    window~,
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
