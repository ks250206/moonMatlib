///|
/// Exact Complex Multilayer Thin-Film Transfer-Matrix / Scattering-Matrix
/// Optics and Spectroscopic Ellipsometry `(Psi, Delta)`.
///
/// Internal electromagnetic propagation uses the `exp(-i * omega * t)`
/// time-harmonic convention with `N = n + i * k` (`k >= 0`) and complex
/// vertical wavevector `q_j = N_j * cos(theta_j)` chosen on the physical branch
/// `Im(q_j) >= 0`. Ellipsometric angles `(Psi, Delta)` are reported in the
/// standard Nebraska / Azzam-Bashara instrument convention (`N = n - i * k`,
/// `exp(+i * omega * t)`, `rho = r_p / r_s = tan(Psi) * exp(i * Delta)`), where
/// bare absorbing substrates yield `Delta` in `(0 deg, 180 deg)`. The Redheffer
/// scattering-matrix product is mathematically identical to the 2x2
/// characteristic transfer matrix while remaining overflow-free for arbitrarily
/// thick absorbing/metallic layers.

///|
/// A single homogeneous thin-film layer in a stratified optical stack.
#derive(Eq, Debug)
pub(all) struct OpticalLayer {
  name : String
  thickness_nm : Double
  n : Double
  k : Double
}

///|
/// Constructs a validated `OpticalLayer` with refractive index `n` and
/// extinction coefficient `k` (default `0.0`).
pub fn OpticalLayer::new(
  name : String,
  thickness_nm : Double,
  n : Double,
  k~ : Double = 0.0,
) -> OpticalLayer raise OpticsError {
  validate_layer(name, thickness_nm, n, k)
  { name, thickness_nm, n, k, }
}

///|
/// Result of a multilayer TMM optical & ellipsometric simulation at one wavelength.
#derive(Eq, Debug)
pub(all) struct TmmPointResult {
  wavelength_nm : Double
  r_s : Double
  r_p : Double
  r_unpol : Double
  t_s : Double
  t_p : Double
  t_unpol : Double
  a_unpol : Double
  psi_deg : Double
  delta_deg : Double
}

///|
/// Result of inverse TMM multilayer thin-film thickness fitting (`fit_tmm_thickness`).
#derive(Debug)
pub(all) struct TmmFitResult {
  layers : Array[OpticalLayer]
  thickness_esds_nm : Array[Double]
  r_calc : Array[Double]
  rmse : Double
  r_squared : Double
  converged : Bool
}

///|
fn validate_layer(
  name : String,
  thickness_nm : Double,
  n : Double,
  k : Double,
) -> Unit raise OpticsError {
  if !is_finite(thickness_nm) || thickness_nm < 0.0 {
    raise InvalidParameter(
      "layer '\{name}': thickness_nm must be finite and non-negative",
    )
  }
  if !is_finite(n) ||
    !is_finite(k) ||
    n < 0.0 ||
    k < 0.0 ||
    (n == 0.0 && k == 0.0) {
    raise InvalidParameter(
      "layer '\{name}': optical constants (n, k) must be finite, non-negative, and not both zero",
    )
  }
}

///|
/// Complex vertical wavevector factor `q = N * cos(theta) = sqrt(N^2 - alpha^2)`
/// on the physical branch `Im(q) >= 0` (and `Re(q) >= 0` when `Im(q) == 0`).
fn vertical_q(
  n_complex : @complex.Complex,
  alpha_sq : Double,
) -> @complex.Complex {
  let z = n_complex * n_complex - @complex.Complex::from_real(alpha_sq)
  let q = z.sqrt()
  if q.norm_sq() < 1.0e-30 {
    return @complex.Complex::new(0.0, 1.0e-15)
  }
  if q.im < 0.0 || (q.im == 0.0 && q.re < 0.0) {
    -q
  } else {
    q
  }
}

///|
/// Precomputed wavelength- and thickness-independent optical invariants for a
/// stratified multilayer stack (vertical wavevector factors `q_j` and exact
/// interface Fresnel coefficients for both s- and p-polarizations).
priv struct TmmStackCache {
  n_layers : Int32
  is_normal : Bool
  q_re : FixedArray[Double]
  q_im : FixedArray[Double]
  lossless : FixedArray[Bool]
  is_r_re : FixedArray[Double]
  is_r_im : FixedArray[Double]
  is_tf_re : FixedArray[Double]
  is_tf_im : FixedArray[Double]
  is_tb_re : FixedArray[Double]
  is_tb_im : FixedArray[Double]
  is_tftb_re : FixedArray[Double]
  is_tftb_im : FixedArray[Double]
  ip_r_re : FixedArray[Double]
  ip_r_im : FixedArray[Double]
  ip_tf_re : FixedArray[Double]
  ip_tf_im : FixedArray[Double]
  ip_tb_re : FixedArray[Double]
  ip_tb_im : FixedArray[Double]
  ip_tftb_re : FixedArray[Double]
  ip_tftb_im : FixedArray[Double]
  ts_scale : Double
  tp_scale : Double
}

///|
fn validate_stack_globals(
  angle_inc_deg : Double,
  ambient_n : Double,
  substrate_n : Double,
  substrate_k : Double,
) -> Unit raise OpticsError {
  if !is_finite(angle_inc_deg) || angle_inc_deg < 0.0 || angle_inc_deg >= 90.0 {
    raise InvalidParameter("angle_inc_deg must be finite and in [0, 90)")
  }
  if !is_finite(ambient_n) || ambient_n <= 0.0 {
    raise InvalidParameter("ambient_n must be finite and strictly positive")
  }
  if !is_finite(substrate_n) ||
    !is_finite(substrate_k) ||
    substrate_n < 0.0 ||
    substrate_k < 0.0 ||
    (substrate_n == 0.0 && substrate_k == 0.0) {
    raise InvalidParameter(
      "substrate optical constants (n, k) must be finite, non-negative, and not both zero",
    )
  }
}

///|
/// Builds the precomputed stack cache after validating angle, ambient, layers,
/// and substrate optical constants.
fn build_tmm_stack_cache(
  angle_inc_deg : Double,
  ambient_n : Double,
  layers : Array[OpticalLayer],
  substrate_n : Double,
  substrate_k : Double,
) -> TmmStackCache raise OpticsError {
  validate_stack_globals(angle_inc_deg, ambient_n, substrate_n, substrate_k)
  let n_layers = layers.length()
  for j = 0; j < n_layers; j = j + 1 {
    let layer = layers[j]
    validate_layer(layer.name, layer.thickness_nm, layer.n, layer.k)
  }

  let is_normal = angle_inc_deg == 0.0
  let theta0 = @units.deg_to_rad(angle_inc_deg)
  let sin0 = if is_normal { 0.0 } else { @math.sin(theta0) }
  let cos0 = if is_normal { 1.0 } else { @math.cos(theta0) }
  let alpha = ambient_n * sin0
  let alpha_sq = alpha * alpha

  let m_total = n_layers + 2
  let eta_s : Array[@complex.Complex] = Array::make(
    m_total,
    @complex.Complex::zero(),
  )
  let eta_p : Array[@complex.Complex] = Array::make(
    m_total,
    @complex.Complex::zero(),
  )
  let q_re = FixedArray::make(n_layers, 0.0)
  let q_im = FixedArray::make(n_layers, 0.0)
  let lossless = FixedArray::make(n_layers, false)

  // Ambient medium (index 0)
  let q0 = @complex.Complex::from_real(ambient_n * cos0)
  eta_s[0] = q0
  eta_p[0] = @complex.Complex::from_real(ambient_n / cos0)

  // Thin-film layers (indices 1 .. n_layers)
  for j = 0; j < n_layers; j = j + 1 {
    let layer = layers[j]
    let nj = @complex.Complex::new(layer.n, layer.k)
    let qj = if is_normal { nj } else { vertical_q(nj, alpha_sq) }
    q_re.unsafe_set(j, qj.re)
    q_im.unsafe_set(j, qj.im)
    lossless.unsafe_set(j, qj.im == 0.0)
    eta_s[j + 1] = qj
    eta_p[j + 1] = if is_normal { qj } else { nj * nj / qj }
  }

  // Substrate medium (index n_layers + 1)
  let ns = @complex.Complex::new(substrate_n, substrate_k)
  let qs = if is_normal { ns } else { vertical_q(ns, alpha_sq) }
  eta_s[n_layers + 1] = qs
  eta_p[n_layers + 1] = if is_normal { qs } else { ns * ns / qs }

  let n_ifaces = n_layers + 1
  let is_r_re = FixedArray::make(n_ifaces, 0.0)
  let is_r_im = FixedArray::make(n_ifaces, 0.0)
  let is_tf_re = FixedArray::make(n_ifaces, 0.0)
  let is_tf_im = FixedArray::make(n_ifaces, 0.0)
  let is_tb_re = FixedArray::make(n_ifaces, 0.0)
  let is_tb_im = FixedArray::make(n_ifaces, 0.0)
  let is_tftb_re = FixedArray::make(n_ifaces, 0.0)
  let is_tftb_im = FixedArray::make(n_ifaces, 0.0)
  let ip_r_re = FixedArray::make(n_ifaces, 0.0)
  let ip_r_im = FixedArray::make(n_ifaces, 0.0)
  let ip_tf_re = FixedArray::make(n_ifaces, 0.0)
  let ip_tf_im = FixedArray::make(n_ifaces, 0.0)
  let ip_tb_re = FixedArray::make(n_ifaces, 0.0)
  let ip_tb_im = FixedArray::make(n_ifaces, 0.0)
  let ip_tftb_re = FixedArray::make(n_ifaces, 0.0)
  let ip_tftb_im = FixedArray::make(n_ifaces, 0.0)

  for j = 0; j < n_ifaces; j = j + 1 {
    let ea_s = eta_s[j]
    let eb_s = eta_s[j + 1]
    let sum_s = ea_s + eb_s
    let rs = (ea_s - eb_s) / sum_s
    let tfs = (ea_s + ea_s) / sum_s
    let tbs = (eb_s + eb_s) / sum_s
    let tftbs = tfs * tbs
    is_r_re.unsafe_set(j, rs.re)
    is_r_im.unsafe_set(j, rs.im)
    is_tf_re.unsafe_set(j, tfs.re)
    is_tf_im.unsafe_set(j, tfs.im)
    is_tb_re.unsafe_set(j, tbs.re)
    is_tb_im.unsafe_set(j, tbs.im)
    is_tftb_re.unsafe_set(j, tftbs.re)
    is_tftb_im.unsafe_set(j, tftbs.im)

    if is_normal {
      ip_r_re.unsafe_set(j, rs.re)
      ip_r_im.unsafe_set(j, rs.im)
      ip_tf_re.unsafe_set(j, tfs.re)
      ip_tf_im.unsafe_set(j, tfs.im)
      ip_tb_re.unsafe_set(j, tbs.re)
      ip_tb_im.unsafe_set(j, tbs.im)
      ip_tftb_re.unsafe_set(j, tftbs.re)
      ip_tftb_im.unsafe_set(j, tftbs.im)
    } else {
      let ea_p = eta_p[j]
      let eb_p = eta_p[j + 1]
      let sum_p = ea_p + eb_p
      let rp = (ea_p - eb_p) / sum_p
      let tfp = (ea_p + ea_p) / sum_p
      let tbp = (eb_p + eb_p) / sum_p
      let tftbp = tfp * tbp
      ip_r_re.unsafe_set(j, rp.re)
      ip_r_im.unsafe_set(j, rp.im)
      ip_tf_re.unsafe_set(j, tfp.re)
      ip_tf_im.unsafe_set(j, tfp.im)
      ip_tb_re.unsafe_set(j, tbp.re)
      ip_tb_im.unsafe_set(j, tbp.im)
      ip_tftb_re.unsafe_set(j, tftbp.re)
      ip_tftb_im.unsafe_set(j, tftbp.im)
    }
  }

  let ts_scale = eta_s[n_layers + 1].re / eta_s[0].re
  let tp_scale = eta_p[n_layers + 1].re / eta_p[0].re
  {
    n_layers,
    is_normal,
    q_re,
    q_im,
    lossless,
    is_r_re,
    is_r_im,
    is_tf_re,
    is_tf_im,
    is_tb_re,
    is_tb_im,
    is_tftb_re,
    is_tftb_im,
    ip_r_re,
    ip_r_im,
    ip_tf_re,
    ip_tf_im,
    ip_tb_re,
    ip_tb_im,
    ip_tftb_re,
    ip_tftb_im,
    ts_scale,
    tp_scale,
  }
}

///|
/// Computes final reflectance, transmittance, absorption, and Nebraska/Azzam-Bashara
/// ellipsometric `(Psi, Delta)` from scalar complex `(r_s, t_s, r_p_macleod, t_p)`.
fn tmm_point_from_rt(
  wavelength_nm : Double,
  rs_r : Double,
  rs_i : Double,
  ts_r : Double,
  ts_i : Double,
  rp_mac_r : Double,
  rp_mac_i : Double,
  tp_r : Double,
  tp_i : Double,
  ts_scale : Double,
  tp_scale : Double,
) -> TmmPointResult {
  // Standard Muller / Azzam-Bashara ellipsometric convention: r_p = -r_p_macleod
  let rp_r = -rp_mac_r
  let rp_i = -rp_mac_i

  let r_s = rs_r * rs_r + rs_i * rs_i
  let r_p = rp_r * rp_r + rp_i * rp_i
  let r_unpol = 0.5 * (r_s + r_p)

  let t_s_raw = ts_scale * (ts_r * ts_r + ts_i * ts_i)
  let t_p_raw = tp_scale * (tp_r * tp_r + tp_i * tp_i)
  let t_s = if t_s_raw > 0.0 { t_s_raw } else { 0.0 }
  let t_p = if t_p_raw > 0.0 { t_p_raw } else { 0.0 }
  let t_unpol = 0.5 * (t_s + t_p)

  let a_raw = 1.0 - r_unpol - t_unpol
  let a_unpol = if a_raw < 0.0 && a_raw > -1.0e-12 { 0.0 } else { a_raw }

  let rs_mag = @math.hypot(rs_r, rs_i)
  let rp_mag = @math.hypot(rp_r, rp_i)
  let (psi_deg, delta_deg) = if rs_mag <= 1.0e-30 && rp_mag <= 1.0e-30 {
    (0.0, 0.0)
  } else if rs_mag <= 1.0e-30 {
    (90.0, 0.0)
  } else {
    let (rho_r, rho_i) = if rs_r.abs() >= rs_i.abs() {
      let r = rs_i / rs_r
      let denom = rs_r + rs_i * r
      ((rp_r + rp_i * r) / denom, (rp_i - rp_r * r) / denom)
    } else {
      let r = rs_r / rs_i
      let denom = rs_i + rs_r * r
      ((rp_r * r + rp_i) / denom, (rp_i * r - rp_r) / denom)
    }
    let psi = @units.rad_to_deg(@math.atan(@math.hypot(rho_r, rho_i)))
    // Convert from N = n + i*k (exp(-i*omega*t)) to standard Nebraska /
    // Azzam-Bashara ellipsometry convention (N = n - i*k, exp(+i*omega*t)) by
    // conjugating rho, so bare absorbing substrates yield Delta in (0 deg, 180 deg).
    let im_neg = -rho_i
    let im_clean = if im_neg.abs() <= 1.0e-15 { 0.0 } else { im_neg }
    let delta = @units.rad_to_deg(@math.atan2(im_clean, rho_r))
    (psi, delta)
  }

  {
    wavelength_nm,
    r_s,
    r_p,
    r_unpol,
    t_s,
    t_p,
    t_unpol,
    a_unpol,
    psi_deg,
    delta_deg,
  }
}

///|
/// Evaluates the full Redheffer S-matrix cascade (zero heap allocations) for a
/// precomputed `TmmStackCache` and pre-multiplied `dq_re[j] = 2 * pi * d_j * q_re[j]`,
/// `dq_im[j] = 2 * pi * d_j * q_im[j]` at one wavelength `wavelength_nm`.
fn eval_tmm_point_cached(
  cache : TmmStackCache,
  dq_re : FixedArray[Double],
  dq_im : FixedArray[Double],
  wavelength_nm : Double,
) -> TmmPointResult {
  let n_layers = cache.n_layers
  let inv_wl = 1.0 / wavelength_nm

  let mut sr_r = cache.is_r_re.unsafe_get(0)
  let mut sr_i = cache.is_r_im.unsafe_get(0)
  let mut stf_r = cache.is_tf_re.unsafe_get(0)
  let mut stf_i = cache.is_tf_im.unsafe_get(0)
  let mut stb_r = cache.is_tb_re.unsafe_get(0)
  let mut stb_i = cache.is_tb_im.unsafe_get(0)
  let mut srb_r = -sr_r
  let mut srb_i = -sr_i

  let mut pr_r = cache.ip_r_re.unsafe_get(0)
  let mut pr_i = cache.ip_r_im.unsafe_get(0)
  let mut ptf_r = cache.ip_tf_re.unsafe_get(0)
  let mut ptf_i = cache.ip_tf_im.unsafe_get(0)
  let mut ptb_r = cache.ip_tb_re.unsafe_get(0)
  let mut ptb_i = cache.ip_tb_im.unsafe_get(0)
  let mut prb_r = -pr_r
  let mut prb_i = -pr_i

  let is_normal = cache.is_normal
  for j = 0; j < n_layers; j = j + 1 {
    let delta_re = dq_re.unsafe_get(j) * inv_wl
    let c = @math.cos(delta_re)
    let s = @math.sin(delta_re)
    let (p_r, p_i) = if cache.lossless.unsafe_get(j) {
      (c, s)
    } else {
      let atten = @math.exp(-dq_im.unsafe_get(j) * inv_wl)
      (atten * c, atten * s)
    }
    let p2_r = p_r * p_r - p_i * p_i
    let p2_i = 2.0 * p_r * p_i
    let idx = j + 1
    let last = idx == n_layers

    // s-polarization: append propagation + Redheffer star with interface idx
    let tf_r = stf_r * p_r - stf_i * p_i
    let tf_i = stf_r * p_i + stf_i * p_r
    let tb_r = stb_r * p_r - stb_i * p_i
    let tb_i = stb_r * p_i + stb_i * p_r
    let rb_r = srb_r * p2_r - srb_i * p2_i
    let rb_i = srb_r * p2_i + srb_i * p2_r

    let r2_r = cache.is_r_re.unsafe_get(idx)
    let r2_i = cache.is_r_im.unsafe_get(idx)
    let tf2_r = cache.is_tf_re.unsafe_get(idx)
    let tf2_i = cache.is_tf_im.unsafe_get(idx)
    let dr = 1.0 - (rb_r * r2_r - rb_i * r2_i)
    let di = -(rb_r * r2_i + rb_i * r2_r)
    let inv_d2 = 1.0 / (dr * dr + di * di)
    let id_r = dr * inv_d2
    let id_i = -di * inv_d2

    let tfid_r = tf_r * id_r - tf_i * id_i
    let tfid_i = tf_r * id_i + tf_i * id_r
    let tbr2_r = tb_r * r2_r - tb_i * r2_i
    let tbr2_i = tb_r * r2_i + tb_i * r2_r
    sr_r = sr_r + (tfid_r * tbr2_r - tfid_i * tbr2_i)
    sr_i = sr_i + (tfid_r * tbr2_i + tfid_i * tbr2_r)
    stf_r = tfid_r * tf2_r - tfid_i * tf2_i
    stf_i = tfid_r * tf2_i + tfid_i * tf2_r
    if !last {
      let tb2_r = cache.is_tb_re.unsafe_get(idx)
      let tb2_i = cache.is_tb_im.unsafe_get(idx)
      let tftb2_r = cache.is_tftb_re.unsafe_get(idx)
      let tftb2_i = cache.is_tftb_im.unsafe_get(idx)
      let tbid_r = tb_r * id_r - tb_i * id_i
      let tbid_i = tb_r * id_i + tb_i * id_r
      stb_r = tbid_r * tb2_r - tbid_i * tb2_i
      stb_i = tbid_r * tb2_i + tbid_i * tb2_r
      let rbid_r = rb_r * id_r - rb_i * id_i
      let rbid_i = rb_r * id_i + rb_i * id_r
      srb_r = -r2_r + (tftb2_r * rbid_r - tftb2_i * rbid_i)
      srb_i = -r2_i + (tftb2_r * rbid_i + tftb2_i * rbid_r)
    }

    if !is_normal {
      // p-polarization: append propagation + Redheffer star with interface idx
      let tf_r = ptf_r * p_r - ptf_i * p_i
      let tf_i = ptf_r * p_i + ptf_i * p_r
      let tb_r = ptb_r * p_r - ptb_i * p_i
      let tb_i = ptb_r * p_i + ptb_i * p_r
      let rb_r = prb_r * p2_r - prb_i * p2_i
      let rb_i = prb_r * p2_i + prb_i * p2_r

      let r2_r = cache.ip_r_re.unsafe_get(idx)
      let r2_i = cache.ip_r_im.unsafe_get(idx)
      let tf2_r = cache.ip_tf_re.unsafe_get(idx)
      let tf2_i = cache.ip_tf_im.unsafe_get(idx)
      let dr = 1.0 - (rb_r * r2_r - rb_i * r2_i)
      let di = -(rb_r * r2_i + rb_i * r2_r)
      let inv_d2 = 1.0 / (dr * dr + di * di)
      let id_r = dr * inv_d2
      let id_i = -di * inv_d2

      let tfid_r = tf_r * id_r - tf_i * id_i
      let tfid_i = tf_r * id_i + tf_i * id_r
      let tbr2_r = tb_r * r2_r - tb_i * r2_i
      let tbr2_i = tb_r * r2_i + tb_i * r2_r
      pr_r = pr_r + (tfid_r * tbr2_r - tfid_i * tbr2_i)
      pr_i = pr_i + (tfid_r * tbr2_i + tfid_i * tbr2_r)
      ptf_r = tfid_r * tf2_r - tfid_i * tf2_i
      ptf_i = tfid_r * tf2_i + tfid_i * tf2_r
      if !last {
        let tb2_r = cache.ip_tb_re.unsafe_get(idx)
        let tb2_i = cache.ip_tb_im.unsafe_get(idx)
        let tftb2_r = cache.ip_tftb_re.unsafe_get(idx)
        let tftb2_i = cache.ip_tftb_im.unsafe_get(idx)
        let tbid_r = tb_r * id_r - tb_i * id_i
        let tbid_i = tb_r * id_i + tb_i * id_r
        ptb_r = tbid_r * tb2_r - tbid_i * tb2_i
        ptb_i = tbid_r * tb2_i + tbid_i * tb2_r
        let rbid_r = rb_r * id_r - rb_i * id_i
        let rbid_i = rb_r * id_i + rb_i * id_r
        prb_r = -r2_r + (tftb2_r * rbid_r - tftb2_i * rbid_i)
        prb_i = -r2_i + (tftb2_r * rbid_i + tftb2_i * rbid_r)
      }
    }
  }

  if is_normal {
    pr_r = sr_r
    pr_i = sr_i
    ptf_r = stf_r
    ptf_i = stf_i
  }

  tmm_point_from_rt(
    wavelength_nm,
    sr_r,
    sr_i,
    stf_r,
    stf_i,
    pr_r,
    pr_i,
    ptf_r,
    ptf_i,
    cache.ts_scale,
    cache.tp_scale,
  )
}

///|
/// Overflow-free scalar complex Parratt reflection recursion (mathematically
/// identical to Redheffer S-matrix `r_unpol`) with zero heap allocations.
/// `k0_2 = 4 * pi / wavelength_nm`, `dq_re[j] = d_j * q_re[j]`, `dq_im[j] = d_j * q_im[j]`.
fn eval_r_unpol_cached(
  cache : TmmStackCache,
  dq_re : FixedArray[Double],
  dq_im : FixedArray[Double],
  k0_2 : Double,
) -> Double {
  let n_layers = cache.n_layers
  let is_normal = cache.is_normal
  let mut rs_r = cache.is_r_re.unsafe_get(n_layers)
  let mut rs_i = cache.is_r_im.unsafe_get(n_layers)
  let mut rp_r = cache.ip_r_re.unsafe_get(n_layers)
  let mut rp_i = cache.ip_r_im.unsafe_get(n_layers)

  let mut j = n_layers - 1
  while j >= 0 {
    let phase_re = k0_2 * dq_re.unsafe_get(j)
    let c = @math.cos(phase_re)
    let s = @math.sin(phase_re)
    let (p2_r, p2_i) = if cache.lossless.unsafe_get(j) {
      (c, s)
    } else {
      let atten = @math.exp(-k0_2 * dq_im.unsafe_get(j))
      (atten * c, atten * s)
    }

    // s-polarization: R_j = (r_j + R_{j+1} * p_j^2) / (1 + r_j * R_{j+1} * p_j^2)
    let xs_r = rs_r * p2_r - rs_i * p2_i
    let xs_i = rs_r * p2_i + rs_i * p2_r
    let r0s_r = cache.is_r_re.unsafe_get(j)
    let r0s_i = cache.is_r_im.unsafe_get(j)
    let ns_r = r0s_r + xs_r
    let ns_i = r0s_i + xs_i
    let ds_r = 1.0 + (r0s_r * xs_r - r0s_i * xs_i)
    let ds_i = r0s_r * xs_i + r0s_i * xs_r
    let inv_ds = 1.0 / (ds_r * ds_r + ds_i * ds_i)
    rs_r = (ns_r * ds_r + ns_i * ds_i) * inv_ds
    rs_i = (ns_i * ds_r - ns_r * ds_i) * inv_ds

    if !is_normal {
      let xp_r = rp_r * p2_r - rp_i * p2_i
      let xp_i = rp_r * p2_i + rp_i * p2_r
      let r0p_r = cache.ip_r_re.unsafe_get(j)
      let r0p_i = cache.ip_r_im.unsafe_get(j)
      let np_r = r0p_r + xp_r
      let np_i = r0p_i + xp_i
      let dp_r = 1.0 + (r0p_r * xp_r - r0p_i * xp_i)
      let dp_i = r0p_r * xp_i + r0p_i * xp_r
      let inv_dp = 1.0 / (dp_r * dp_r + dp_i * dp_i)
      rp_r = (np_r * dp_r + np_i * dp_i) * inv_dp
      rp_i = (np_i * dp_r - np_r * dp_i) * inv_dp
    }
    j -= 1
  }

  let r_s = rs_r * rs_r + rs_i * rs_i
  if is_normal {
    r_s
  } else {
    0.5 * (r_s + rp_r * rp_r + rp_i * rp_i)
  }
}

///|
/// Simulates exact multilayer thin-film reflectance (`r_s`, `r_p`, `r_unpol`),
/// transmittance (`t_s`, `t_p`, `t_unpol`), absorption (`a_unpol`), and
/// spectroscopic ellipsometric angles (`psi_deg`, `delta_deg`) at a single
/// wavelength.
///
/// Optical constants follow `N = n + i * k` with `k >= 0`. Ellipsometric `Psi`
/// and `Delta` are reported in the standard Nebraska / Azzam-Bashara instrument
/// convention (`rho = r_p / r_s = tan(Psi) * exp(i * Delta)` for `N = n - i * k`,
/// `exp(+i * omega * t)`), so bare absorbing substrates yield `Delta` in
/// `(0 deg, 180 deg)`.
pub fn simulate_tmm_single(
  wavelength_nm : Double,
  angle_inc_deg : Double,
  ambient_n : Double,
  layers : Array[OpticalLayer],
  substrate_n : Double,
  substrate_k~ : Double = 0.0,
) -> TmmPointResult raise OpticsError {
  if !is_finite(wavelength_nm) || wavelength_nm <= 0.0 {
    raise InvalidParameter("wavelength_nm must be finite and strictly positive")
  }
  validate_stack_globals(angle_inc_deg, ambient_n, substrate_n, substrate_k)
  let n_layers = layers.length()
  for j = 0; j < n_layers; j = j + 1 {
    let layer = layers[j]
    validate_layer(layer.name, layer.thickness_nm, layer.n, layer.k)
  }

  let is_normal = angle_inc_deg == 0.0
  let theta0 = @units.deg_to_rad(angle_inc_deg)
  let sin0 = if is_normal { 0.0 } else { @math.sin(theta0) }
  let cos0 = if is_normal { 1.0 } else { @math.cos(theta0) }
  let alpha = ambient_n * sin0
  let alpha_sq = alpha * alpha
  let k0 = 2.0 * PI / wavelength_nm

  let eta_s0 = @complex.Complex::from_real(ambient_n * cos0)
  let eta_p0 = @complex.Complex::from_real(ambient_n / cos0)

  let ns = @complex.Complex::new(substrate_n, substrate_k)
  let qs = if is_normal { ns } else { vertical_q(ns, alpha_sq) }
  let eta_s_sub = qs
  let eta_p_sub = if is_normal { qs } else { ns * ns / qs }
  let ts_scale = eta_s_sub.re / eta_s0.re
  let tp_scale = eta_p_sub.re / eta_p0.re

  if n_layers == 0 {
    let sum_s = eta_s0 + eta_s_sub
    let rs = (eta_s0 - eta_s_sub) / sum_s
    let ts = (eta_s0 + eta_s0) / sum_s
    if is_normal {
      return tmm_point_from_rt(
        wavelength_nm,
        rs.re,
        rs.im,
        ts.re,
        ts.im,
        rs.re,
        rs.im,
        ts.re,
        ts.im,
        ts_scale,
        tp_scale,
      )
    }
    let sum_p = eta_p0 + eta_p_sub
    let rp = (eta_p0 - eta_p_sub) / sum_p
    let tp = (eta_p0 + eta_p0) / sum_p
    return tmm_point_from_rt(
      wavelength_nm,
      rs.re,
      rs.im,
      ts.re,
      ts.im,
      rp.re,
      rp.im,
      tp.re,
      tp.im,
      ts_scale,
      tp_scale,
    )
  }

  // First layer and interface 0 -> 1
  let l0 = layers[0]
  let n1 = @complex.Complex::new(l0.n, l0.k)
  let mut q_curr = if is_normal { n1 } else { vertical_q(n1, alpha_sq) }
  let mut eta_s_curr = q_curr
  let mut eta_p_curr = if is_normal { q_curr } else { n1 * n1 / q_curr }

  let sum_s0 = eta_s0 + eta_s_curr
  let rs0 = (eta_s0 - eta_s_curr) / sum_s0
  let tfs0 = (eta_s0 + eta_s0) / sum_s0
  let tbs0 = (eta_s_curr + eta_s_curr) / sum_s0
  let mut sr_r = rs0.re
  let mut sr_i = rs0.im
  let mut stf_r = tfs0.re
  let mut stf_i = tfs0.im
  let mut stb_r = tbs0.re
  let mut stb_i = tbs0.im
  let mut srb_r = -rs0.re
  let mut srb_i = -rs0.im

  let mut pr_r = sr_r
  let mut pr_i = sr_i
  let mut ptf_r = stf_r
  let mut ptf_i = stf_i
  let mut ptb_r = stb_r
  let mut ptb_i = stb_i
  let mut prb_r = srb_r
  let mut prb_i = srb_i
  if !is_normal {
    let sum_p0 = eta_p0 + eta_p_curr
    let rp0 = (eta_p0 - eta_p_curr) / sum_p0
    let tfp0 = (eta_p0 + eta_p0) / sum_p0
    let tbp0 = (eta_p_curr + eta_p_curr) / sum_p0
    pr_r = rp0.re
    pr_i = rp0.im
    ptf_r = tfp0.re
    ptf_i = tfp0.im
    ptb_r = tbp0.re
    ptb_i = tbp0.im
    prb_r = -rp0.re
    prb_i = -rp0.im
  }

  for j = 0; j < n_layers; j = j + 1 {
    let d_j = layers[j].thickness_nm
    let delta_re = k0 * d_j * q_curr.re
    let c = @math.cos(delta_re)
    let s = @math.sin(delta_re)
    let (p_r, p_i) = if q_curr.im == 0.0 {
      (c, s)
    } else {
      let atten = @math.exp(-k0 * d_j * q_curr.im)
      (atten * c, atten * s)
    }
    let p2_r = p_r * p_r - p_i * p_i
    let p2_i = 2.0 * p_r * p_i
    let last = j + 1 == n_layers

    let (eta_s_next, eta_p_next, q_next) = if last {
      (eta_s_sub, eta_p_sub, qs)
    } else {
      let ln = layers[j + 1]
      let nn = @complex.Complex::new(ln.n, ln.k)
      let qn = if is_normal { nn } else { vertical_q(nn, alpha_sq) }
      (qn, if is_normal { qn } else { nn * nn / qn }, qn)
    }

    // s-polarization interface (curr -> next)
    let sum_s = eta_s_curr + eta_s_next
    let r2s = (eta_s_curr - eta_s_next) / sum_s
    let tf2s = (eta_s_curr + eta_s_curr) / sum_s
    let tf_r = stf_r * p_r - stf_i * p_i
    let tf_i = stf_r * p_i + stf_i * p_r
    let tb_r = stb_r * p_r - stb_i * p_i
    let tb_i = stb_r * p_i + stb_i * p_r
    let rb_r = srb_r * p2_r - srb_i * p2_i
    let rb_i = srb_r * p2_i + srb_i * p2_r
    let dr = 1.0 - (rb_r * r2s.re - rb_i * r2s.im)
    let di = -(rb_r * r2s.im + rb_i * r2s.re)
    let inv_d2 = 1.0 / (dr * dr + di * di)
    let id_r = dr * inv_d2
    let id_i = -di * inv_d2
    let tfid_r = tf_r * id_r - tf_i * id_i
    let tfid_i = tf_r * id_i + tf_i * id_r
    let tbr2_r = tb_r * r2s.re - tb_i * r2s.im
    let tbr2_i = tb_r * r2s.im + tb_i * r2s.re
    sr_r = sr_r + (tfid_r * tbr2_r - tfid_i * tbr2_i)
    sr_i = sr_i + (tfid_r * tbr2_i + tfid_i * tbr2_r)
    stf_r = tfid_r * tf2s.re - tfid_i * tf2s.im
    stf_i = tfid_r * tf2s.im + tfid_i * tf2s.re
    if !last {
      let tb2s = (eta_s_next + eta_s_next) / sum_s
      let tftb2s = tf2s * tb2s
      let tbid_r = tb_r * id_r - tb_i * id_i
      let tbid_i = tb_r * id_i + tb_i * id_r
      stb_r = tbid_r * tb2s.re - tbid_i * tb2s.im
      stb_i = tbid_r * tb2s.im + tbid_i * tb2s.re
      let rbid_r = rb_r * id_r - rb_i * id_i
      let rbid_i = rb_r * id_i + rb_i * id_r
      srb_r = -r2s.re + (tftb2s.re * rbid_r - tftb2s.im * rbid_i)
      srb_i = -r2s.im + (tftb2s.re * rbid_i + tftb2s.im * rbid_r)
    }

    if !is_normal {
      let sum_p = eta_p_curr + eta_p_next
      let r2p = (eta_p_curr - eta_p_next) / sum_p
      let tf2p = (eta_p_curr + eta_p_curr) / sum_p
      let tf_r = ptf_r * p_r - ptf_i * p_i
      let tf_i = ptf_r * p_i + ptf_i * p_r
      let tb_r = ptb_r * p_r - ptb_i * p_i
      let tb_i = ptb_r * p_i + ptb_i * p_r
      let rb_r = prb_r * p2_r - prb_i * p2_i
      let rb_i = prb_r * p2_i + prb_i * p2_r
      let dr = 1.0 - (rb_r * r2p.re - rb_i * r2p.im)
      let di = -(rb_r * r2p.im + rb_i * r2p.re)
      let inv_d2 = 1.0 / (dr * dr + di * di)
      let id_r = dr * inv_d2
      let id_i = -di * inv_d2
      let tfid_r = tf_r * id_r - tf_i * id_i
      let tfid_i = tf_r * id_i + tf_i * id_r
      let tbr2_r = tb_r * r2p.re - tb_i * r2p.im
      let tbr2_i = tb_r * r2p.im + tb_i * r2p.re
      pr_r = pr_r + (tfid_r * tbr2_r - tfid_i * tbr2_i)
      pr_i = pr_i + (tfid_r * tbr2_i + tfid_i * tbr2_r)
      ptf_r = tfid_r * tf2p.re - tfid_i * tf2p.im
      ptf_i = tfid_r * tf2p.im + tfid_i * tf2p.re
      if !last {
        let tb2p = (eta_p_next + eta_p_next) / sum_p
        let tftb2p = tf2p * tb2p
        let tbid_r = tb_r * id_r - tb_i * id_i
        let tbid_i = tb_r * id_i + tb_i * id_r
        ptb_r = tbid_r * tb2p.re - tbid_i * tb2p.im
        ptb_i = tbid_r * tb2p.im + tbid_i * tb2p.re
        let rbid_r = rb_r * id_r - rb_i * id_i
        let rbid_i = rb_r * id_i + rb_i * id_r
        prb_r = -r2p.re + (tftb2p.re * rbid_r - tftb2p.im * rbid_i)
        prb_i = -r2p.im + (tftb2p.re * rbid_i + tftb2p.im * rbid_r)
      }
    }

    eta_s_curr = eta_s_next
    eta_p_curr = eta_p_next
    q_curr = q_next
  }

  if is_normal {
    pr_r = sr_r
    pr_i = sr_i
    ptf_r = stf_r
    ptf_i = stf_i
  }

  tmm_point_from_rt(
    wavelength_nm, sr_r, sr_i, stf_r, stf_i, pr_r, pr_i, ptf_r, ptf_i, ts_scale,
    tp_scale,
  )
}

///|
/// Simulates a multilayer thin-film optical and ellipsometric spectrum across
/// `wavelengths_nm` (assuming wavelength-independent layer/substrate constants).
pub fn simulate_tmm_spectrum(
  wavelengths_nm : Array[Double],
  angle_inc_deg : Double,
  ambient_n : Double,
  layers : Array[OpticalLayer],
  substrate_n : Double,
  substrate_k~ : Double = 0.0,
) -> Array[TmmPointResult] raise OpticsError {
  let n = wavelengths_nm.length()
  if n == 0 {
    raise InvalidSpectrum("wavelengths_nm must not be empty")
  }
  let cache = build_tmm_stack_cache(
    angle_inc_deg, ambient_n, layers, substrate_n, substrate_k,
  )
  let n_layers = cache.n_layers
  let two_pi = 2.0 * PI
  let dq_re = FixedArray::make(n_layers, 0.0)
  let dq_im = FixedArray::make(n_layers, 0.0)
  for j = 0; j < n_layers; j = j + 1 {
    let scale = two_pi * layers[j].thickness_nm
    dq_re.unsafe_set(j, scale * cache.q_re.unsafe_get(j))
    dq_im.unsafe_set(j, scale * cache.q_im.unsafe_get(j))
  }
  let results : Array[TmmPointResult] = Array(capacity=n)
  for i = 0; i < n; i = i + 1 {
    let wl = wavelengths_nm[i]
    if !is_finite(wl) || wl <= 0.0 {
      raise InvalidParameter(
        "wavelength_nm must be finite and strictly positive",
      )
    }
    results.push(eval_tmm_point_cached(cache, dq_re, dq_im, wl))
  }
  results
}

///|
/// Builds a sorted, deduplicated 1D coarse thickness grid within `[min_t, max_t]`
/// that resolves interference fringes around `init_t` (fine grid up to
/// `min(max_t, max(4 * init_t, 1000 nm))`, plus coarse coverage to `max_t`).
fn build_1d_thickness_grid(
  init_t : Double,
  min_t : Double,
  max_t : Double,
) -> Array[Double] {
  let raw : Array[Double] = []
  let mid_hi = max_t.min((4.0 * init_t).max(1000.0))
  let n_fine = 41
  for i = 0; i < n_fine; i = i + 1 {
    let frac = i.to_double() / (n_fine - 1).to_double()
    raw.push(min_t + frac * (mid_hi - min_t))
  }
  if max_t > mid_hi + 1.0e-9 {
    let coarse_span = max_t - mid_hi
    let est = (coarse_span / 35.0).ceil().to_int()
    let n_coarse = if est < 24 { 24 } else if est > 160 { 160 } else { est }
    for i = 1; i <= n_coarse; i = i + 1 {
      let frac = i.to_double() / n_coarse.to_double()
      raw.push(mid_hi + frac * coarse_span)
    }
  }
  raw.push(init_t)
  raw.sort_by(fn(a, b) { a.compare(b) })
  let grid : Array[Double] = Array(capacity=raw.length())
  for v in raw {
    if grid.is_empty() || (v - grid[grid.length() - 1]).abs() > 1.0e-9 {
      grid.push(v)
    }
  }
  grid
}

///|
/// Selects up to `max_seeds` lowest-SSE local minima on a 1D thickness grid,
/// ensuring `init_t` is also included as a fallback seed if not already near
/// a selected minimum.
fn select_1d_grid_seeds(
  grid : Array[Double],
  sses : Array[Double],
  init_t : Double,
  max_seeds : Int32,
) -> Array[Double] {
  let m = grid.length()
  let local_mins : Array[(Double, Double)] = []
  for i = 0; i < m; i = i + 1 {
    let s = sses[i]
    let le_left = i == 0 || s <= sses[i - 1]
    let le_right = i == m - 1 || s <= sses[i + 1]
    if le_left && le_right {
      local_mins.push((s, grid[i]))
    }
  }
  local_mins.sort_by(fn(a, b) { a.0.compare(b.0) })
  let seeds : Array[Double] = []
  for pair in local_mins {
    if seeds.length() >= max_seeds {
      break
    }
    let cand = pair.1
    let mut distinct = true
    for prev in seeds {
      if (cand - prev).abs() < 1.0e-6 {
        distinct = false
        break
      }
    }
    if distinct {
      seeds.push(cand)
    }
  }
  let mut has_init = false
  for prev in seeds {
    if (init_t - prev).abs() < 1.0 {
      has_init = true
      break
    }
  }
  if !has_init {
    seeds.push(init_t)
  }
  seeds
}

///|
/// Inverse-fits selected multilayer thin-film thicknesses (`nm`) to measured
/// unpolarized reflectance `r_obs(wavelengths_nm)` using exact TMM forward
/// evaluations (`simulate_tmm_single`), a coarse multi-start grid search over
/// `[min_thickness_nm, max_thickness_nm]` to avoid wrong interference-fringe
/// local minima, and bounded Levenberg-Marquardt nonlinear least squares
/// (`@fit.fit_array`) from the best candidate seeds.
///
/// When `refine_mask` is empty (default), all layers in `initial_layers` are
/// refined; otherwise `refine_mask.length()` must equal `initial_layers.length()`
/// and only layers with `refine_mask[j] == true` are varied.
pub fn fit_tmm_thickness(
  wavelengths_nm : Array[Double],
  r_obs : Array[Double],
  angle_inc_deg : Double,
  ambient_n : Double,
  initial_layers : Array[OpticalLayer],
  substrate_n : Double,
  substrate_k~ : Double = 0.0,
  refine_mask~ : Array[Bool] = [],
  min_thickness_nm~ : Double = 1.0,
  max_thickness_nm~ : Double = 5000.0,
) -> TmmFitResult raise OpticsError {
  let n = wavelengths_nm.length()
  if n < 2 || n != r_obs.length() {
    raise InvalidSpectrum(
      "fit_tmm_thickness requires at least 2 matching (wavelengths_nm, r_obs) points",
    )
  }
  let four_pi = 4.0 * PI
  let k0_2 = FixedArray::make(n, 0.0)
  let r_obs_arr = FixedArray::make(n, 0.0)
  for i = 0; i < n; i = i + 1 {
    let wl = wavelengths_nm[i]
    let r = r_obs[i]
    if !is_finite(wl) || wl <= 0.0 {
      raise InvalidSpectrum(
        "wavelengths_nm must be finite and strictly positive at index \{i}",
      )
    }
    if !is_finite(r) {
      raise InvalidSpectrum("non-finite r_obs value at index \{i}")
    }
    k0_2.unsafe_set(i, four_pi / wl)
    r_obs_arr.unsafe_set(i, r)
  }
  validate_stack_globals(angle_inc_deg, ambient_n, substrate_n, substrate_k)
  let n_layers = initial_layers.length()
  if n_layers == 0 {
    raise InvalidParameter("fit_tmm_thickness requires at least one layer")
  }
  if !is_finite(min_thickness_nm) ||
    !is_finite(max_thickness_nm) ||
    min_thickness_nm < 0.0 ||
    min_thickness_nm >= max_thickness_nm {
    raise InvalidParameter(
      "min_thickness_nm and max_thickness_nm must be finite with 0 <= min_thickness_nm < max_thickness_nm",
    )
  }
  if !refine_mask.is_empty() && refine_mask.length() != n_layers {
    raise InvalidParameter(
      "refine_mask length (\{refine_mask.length()}) must match initial_layers length (\{n_layers})",
    )
  }

  let vary_flags = Array::makei(n_layers, fn(j) {
    if refine_mask.is_empty() {
      true
    } else {
      refine_mask[j]
    }
  })
  let free_indices : Array[Int32] = []
  let base_thicknesses = Array::make(n_layers, 0.0)
  for j = 0; j < n_layers; j = j + 1 {
    let layer = initial_layers[j]
    validate_layer(layer.name, layer.thickness_nm, layer.n, layer.k)
    base_thicknesses[j] = layer.thickness_nm
    if vary_flags[j] {
      free_indices.push(j)
      if layer.thickness_nm < min_thickness_nm ||
        layer.thickness_nm > max_thickness_nm {
        raise InvalidParameter(
          "initial thickness (\{layer.thickness_nm} nm) of refined layer '\{layer.name}' lies outside [\{min_thickness_nm}, \{max_thickness_nm}]",
        )
      }
    }
  }
  let n_free = free_indices.length()

  // Precompute all wavelength- and thickness-independent stack optical invariants ONCE
  let cache = build_tmm_stack_cache(
    angle_inc_deg, ambient_n, initial_layers, substrate_n, substrate_k,
  )
  let dq_re = FixedArray::make(n_layers, 0.0)
  let dq_im = FixedArray::make(n_layers, 0.0)

  let prepare_dq = fn(p : Array[Double]) -> Bool {
    for j = 0; j < n_layers; j = j + 1 {
      let d = p[j]
      if !is_finite(d) || d < 0.0 {
        return false
      }
      dq_re.unsafe_set(j, d * cache.q_re.unsafe_get(j))
      dq_im.unsafe_set(j, d * cache.q_im.unsafe_get(j))
    }
    true
  }

  let build_layers = fn(thicknesses : Array[Double]) -> Array[OpticalLayer] {
    Array::makei(n_layers, fn(j) {
      let base = initial_layers[j]
      { name: base.name, thickness_nm: thicknesses[j], n: base.n, k: base.k, }
    })
  }

  let (final_thicknesses, thickness_esds_nm, converged) = if n_free == 0 {
    (base_thicknesses.copy(), Array::make(n_layers, 0.0), true)
  } else {
    let residual_fn = fn(p : Array[Double]) -> Array[Double] {
      if !prepare_dq(p) {
        return Array::make(n, 1.0e6)
      }
      let res = Array::make(n, 0.0)
      for i = 0; i < n; i = i + 1 {
        let r_unpol = eval_r_unpol_cached(
          cache,
          dq_re,
          dq_im,
          k0_2.unsafe_get(i),
        )
        res[i] = r_unpol - r_obs_arr.unsafe_get(i)
      }
      res
    }
    let eval_sse = fn(p : Array[Double]) -> Double {
      if !prepare_dq(p) {
        return 1.0e12 * n.to_double()
      }
      let mut sse = 0.0
      for i = 0; i < n; i = i + 1 {
        let r_unpol = eval_r_unpol_cached(
          cache,
          dq_re,
          dq_im,
          k0_2.unsafe_get(i),
        )
        let diff = r_unpol - r_obs_arr.unsafe_get(i)
        sse += diff * diff
      }
      sse
    }

    // Build coarse multi-start seed vectors to escape wrong fringe minima
    let seed_vectors : Array[Array[Double]] = []
    if n_free == 1 {
      let idx = free_indices[0]
      let grid = build_1d_thickness_grid(
        base_thicknesses[idx],
        min_thickness_nm,
        max_thickness_nm,
      )
      let sses = Array::make(grid.length(), 0.0)
      let trial = base_thicknesses.copy()
      for k = 0; k < grid.length(); k = k + 1 {
        trial[idx] = grid[k]
        sses[k] = eval_sse(trial)
      }
      let best_1d = select_1d_grid_seeds(grid, sses, base_thicknesses[idx], 3)
      for d in best_1d {
        let sv = base_thicknesses.copy()
        sv[idx] = d
        seed_vectors.push(sv)
      }
    } else if n_free == 2 {
      let i0 = free_indices[0]
      let i1 = free_indices[1]
      let hi0 = max_thickness_nm.min((3.0 * base_thicknesses[i0]).max(500.0))
      let hi1 = max_thickness_nm.min((3.0 * base_thicknesses[i1]).max(500.0))
      let n_g = 6
      let scored : Array[(Double, Double, Double)] = []
      let trial = base_thicknesses.copy()
      for a = 0; a < n_g; a = a + 1 {
        let d0 = min_thickness_nm +
          a.to_double() / (n_g - 1).to_double() * (hi0 - min_thickness_nm)
        for b = 0; b < n_g; b = b + 1 {
          let d1 = min_thickness_nm +
            b.to_double() / (n_g - 1).to_double() * (hi1 - min_thickness_nm)
          trial[i0] = d0
          trial[i1] = d1
          scored.push((eval_sse(trial), d0, d1))
        }
      }
      scored.push(
        (eval_sse(base_thicknesses), base_thicknesses[i0], base_thicknesses[i1]),
      )
      scored.sort_by(fn(a, b) { a.0.compare(b.0) })
      for cand in scored {
        if seed_vectors.length() >= 3 {
          break
        }
        let mut distinct = true
        for prev in seed_vectors {
          let dx0 = cand.1 - prev[i0]
          let dx1 = cand.2 - prev[i1]
          if dx0 * dx0 + dx1 * dx1 < 100.0 {
            distinct = false
            break
          }
        }
        if distinct {
          let sv = base_thicknesses.copy()
          sv[i0] = cand.1
          sv[i1] = cand.2
          seed_vectors.push(sv)
        }
      }
      seed_vectors.push(base_thicknesses.copy())
    } else {
      let scales = [1.0, 0.5, 0.75, 1.25, 1.5, 2.0]
      let scored : Array[(Double, Array[Double])] = []
      for sc in scales {
        let trial = base_thicknesses.copy()
        for idx in free_indices {
          let v = (base_thicknesses[idx] * sc)
            .max(min_thickness_nm)
            .min(max_thickness_nm)
          trial[idx] = v
        }
        scored.push((eval_sse(trial), trial))
      }
      scored.sort_by(fn(a, b) { a.0.compare(b.0) })
      let limit = if scored.length() < 3 { scored.length() } else { 3 }
      for k = 0; k < limit; k = k + 1 {
        seed_vectors.push(scored[k].1)
      }
    }

    let make_params = fn(seed : Array[Double]) -> Array[@fit.Parameter] {
      Array::makei(n_layers, fn(j) {
        let vary = vary_flags[j]
        let val = seed[j]
        let lower = if vary {
          min_thickness_nm
        } else {
          val.min(min_thickness_nm)
        }
        let upper = if vary {
          max_thickness_nm
        } else {
          val.max(max_thickness_nm)
        }
        let step_scale = (val * 0.1).max(1.0)
        @fit.Parameter::new(
          "layer_\{j}_thickness_nm",
          val,
          min=lower,
          max=upper,
          vary~,
          scale=step_scale,
        )
      })
    }

    let mut best_fit : @fit.ArrayFitResult? = None
    let mut best_chi_sq = 1.0e300
    let mut last_err_msg = "TMM thickness fit failed"
    for seed in seed_vectors {
      let params = make_params(seed)
      let fit_opt : @fit.ArrayFitResult? = Some(
        @fit.fit_array(
          params,
          residual_fn,
          ftol=1.0e-12,
          xtol=1.0e-12,
          gtol=1.0e-12,
          max_iter=300,
        ),
      ) catch {
        e => {
          last_err_msg = "TMM thickness fit failed: \{e}"
          None
        }
      }
      match fit_opt {
        Some(fit) =>
          if is_finite(fit.chi_sq) && fit.chi_sq < best_chi_sq {
            best_chi_sq = fit.chi_sq
            best_fit = Some(fit)
            if fit.converged && fit.chi_sq <= 1.0e-22 * n.to_double() {
              break
            }
          }
        None => ()
      }
    }
    match best_fit {
      Some(fit) => (fit.values, fit.std_errors, fit.converged)
      None => raise FitFailed(last_err_msg)
    }
  }

  let layers = build_layers(final_thicknesses)
  ignore(prepare_dq(final_thicknesses))
  let r_calc = Array::make(n, 0.0)
  let mut sum_y = 0.0
  for i = 0; i < n; i = i + 1 {
    r_calc[i] = eval_r_unpol_cached(cache, dq_re, dq_im, k0_2.unsafe_get(i))
    sum_y += r_obs_arr.unsafe_get(i)
  }
  let mean_y = sum_y / n.to_double()
  let mut ss_res = 0.0
  let mut ss_tot = 0.0
  for i = 0; i < n; i = i + 1 {
    let dr = r_obs[i] - r_calc[i]
    let dt = r_obs[i] - mean_y
    ss_res += dr * dr
    ss_tot += dt * dt
  }
  let rmse = (ss_res / n.to_double()).sqrt()
  let r_squared = if ss_tot <= 1.0e-30 {
    if ss_res <= 1.0e-30 {
      1.0
    } else {
      0.0
    }
  } else {
    let r2 = 1.0 - ss_res / ss_tot
    if r2 < 0.0 {
      0.0
    } else if r2 > 1.0 {
      1.0
    } else {
      r2
    }
  }

  { layers, thickness_esds_nm, r_calc, rmse, r_squared, converged, }
}
