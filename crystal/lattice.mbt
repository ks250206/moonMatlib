///|
/// 3D crystallographic lattice with row-vector convention:
/// rows of `matrix` are the lattice basis vectors (a, b, c) in Angstrom,
/// so `r_cart = f.x * a + f.y * b + f.z * c`.
#derive(Debug)
pub struct Lattice {
  a : Double
  b : Double
  c : Double
  alpha : Double // degrees
  beta : Double // degrees
  gamma : Double // degrees
  volume : Double
  /// Row-major 3x3 basis matrix: row 0 = a_vec, row 1 = b_vec, row 2 = c_vec.
  matrix : FixedArray[Double]
  /// Inverse of `matrix` (for cart -> frac: f = r_cart * inv_matrix).
  inv_matrix : FixedArray[Double]
  /// Real-space metric tensor G = M * M^T.
  metric : FixedArray[Double]
  /// Reciprocal-space metric tensor G* = G^{-1}.
  reciprocal_metric : FixedArray[Double]
}

///|
const DEG_TO_RAD : Double = 0.017453292519943295

///|
const RAD_TO_DEG : Double = 57.29577951308232

///|
fn clamp_unit(v : Double) -> Double {
  if v > 1.0 {
    1.0
  } else if v < -1.0 {
    -1.0
  } else {
    v
  }
}

///|
fn det3(m : FixedArray[Double]) -> Double {
  m[0] * (m[4] * m[8] - m[5] * m[7]) -
  m[1] * (m[3] * m[8] - m[5] * m[6]) +
  m[2] * (m[3] * m[7] - m[4] * m[6])
}

///|
fn invert3(m : FixedArray[Double]) -> FixedArray[Double] raise CrystalError {
  let d = det3(m)
  if d.abs() < 1.0e-12 || d.is_nan() || d.is_inf() {
    raise InvalidLattice("singular or degenerate lattice matrix (det=\{d})")
  }
  let inv = FixedArray::make(9, 0.0)
  inv[0] = (m[4] * m[8] - m[5] * m[7]) / d
  inv[1] = (m[2] * m[7] - m[1] * m[8]) / d
  inv[2] = (m[1] * m[5] - m[2] * m[4]) / d
  inv[3] = (m[5] * m[6] - m[3] * m[8]) / d
  inv[4] = (m[0] * m[8] - m[2] * m[6]) / d
  inv[5] = (m[2] * m[3] - m[0] * m[5]) / d
  inv[6] = (m[3] * m[7] - m[4] * m[6]) / d
  inv[7] = (m[1] * m[6] - m[0] * m[7]) / d
  inv[8] = (m[0] * m[4] - m[1] * m[3]) / d
  inv
}

///|
fn mat3_mul_transpose(m : FixedArray[Double]) -> FixedArray[Double] {
  let g = FixedArray::make(9, 0.0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      g[i * 3 + j] = m[i * 3] * m[j * 3] +
        m[i * 3 + 1] * m[j * 3 + 1] +
        m[i * 3 + 2] * m[j * 3 + 2]
    }
  }
  g
}

///|
/// Constructs a `Lattice` from cell lengths (Angstrom) and angles (degrees)
/// using the standard crystallographic orientation:
/// `a` along +x, `b` in the xy-plane (y > 0), and `c` completing a right-handed basis.
pub fn Lattice::from_parameters(
  a : Double,
  b : Double,
  c : Double,
  alpha : Double,
  beta : Double,
  gamma : Double,
) -> Lattice raise CrystalError {
  if a <= 0.0 || b <= 0.0 || c <= 0.0 || a.is_nan() || b.is_nan() || c.is_nan() {
    raise InvalidLattice("lattice lengths must be positive finite numbers")
  }
  if alpha <= 0.0 ||
    alpha >= 180.0 ||
    beta <= 0.0 ||
    beta >= 180.0 ||
    gamma <= 0.0 ||
    gamma >= 180.0 {
    raise InvalidLattice("lattice angles must lie strictly in (0, 180) degrees")
  }
  let ar = alpha * DEG_TO_RAD
  let br = beta * DEG_TO_RAD
  let gr = gamma * DEG_TO_RAD
  let ca = @math.cos(ar)
  let cb = @math.cos(br)
  let cg = @math.cos(gr)
  let sg = @math.sin(gr)
  if sg.abs() < 1.0e-12 {
    raise InvalidLattice("gamma angle is too close to 0 or 180 degrees")
  }
  let vol_factor_sq = 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg
  if vol_factor_sq <= 1.0e-14 {
    raise InvalidLattice(
      "inconsistent lattice angles: cell volume factor is non-positive",
    )
  }
  let vol_factor = vol_factor_sq.sqrt()
  let cx = c * cb
  let cy = c * (ca - cb * cg) / sg
  let cz = c * vol_factor / sg
  let matrix : FixedArray[Double] = [
    a,
    0.0,
    0.0,
    b * cg,
    b * sg,
    0.0,
    cx,
    cy,
    cz,
  ]
  let inv_matrix = invert3(matrix)
  let metric = mat3_mul_transpose(matrix)
  let reciprocal_metric = invert3(metric)
  let volume = a * b * c * vol_factor
  {
    a,
    b,
    c,
    alpha,
    beta,
    gamma,
    volume,
    matrix,
    inv_matrix,
    metric,
    reciprocal_metric,
  }
}

///|
/// Constructs a `Lattice` from three basis vectors (a_vec, b_vec, c_vec) in Angstrom.
pub fn Lattice::from_vectors(
  a_vec : Vec3,
  b_vec : Vec3,
  c_vec : Vec3,
) -> Lattice raise CrystalError {
  let matrix : FixedArray[Double] = [
    a_vec.x,
    a_vec.y,
    a_vec.z,
    b_vec.x,
    b_vec.y,
    b_vec.z,
    c_vec.x,
    c_vec.y,
    c_vec.z,
  ]
  let d = det3(matrix)
  if d.abs() < 1.0e-12 {
    raise InvalidLattice("basis vectors are linearly dependent")
  }
  let a = a_vec.norm()
  let b = b_vec.norm()
  let c = c_vec.norm()
  let alpha = @math.acos(clamp_unit(b_vec.dot(c_vec) / (b * c))) * RAD_TO_DEG
  let beta = @math.acos(clamp_unit(a_vec.dot(c_vec) / (a * c))) * RAD_TO_DEG
  let gamma = @math.acos(clamp_unit(a_vec.dot(b_vec) / (a * b))) * RAD_TO_DEG
  let inv_matrix = invert3(matrix)
  let metric = mat3_mul_transpose(matrix)
  let reciprocal_metric = invert3(metric)
  {
    a,
    b,
    c,
    alpha,
    beta,
    gamma,
    volume: d.abs(),
    matrix,
    inv_matrix,
    metric,
    reciprocal_metric,
  }
}

///|
pub fn Lattice::cubic(a : Double) -> Lattice raise CrystalError {
  Lattice::from_parameters(a, a, a, 90.0, 90.0, 90.0)
}

///|
pub fn Lattice::tetragonal(
  a : Double,
  c : Double,
) -> Lattice raise CrystalError {
  Lattice::from_parameters(a, a, c, 90.0, 90.0, 90.0)
}

///|
pub fn Lattice::orthorhombic(
  a : Double,
  b : Double,
  c : Double,
) -> Lattice raise CrystalError {
  Lattice::from_parameters(a, b, c, 90.0, 90.0, 90.0)
}

///|
pub fn Lattice::hexagonal(a : Double, c : Double) -> Lattice raise CrystalError {
  Lattice::from_parameters(a, a, c, 90.0, 90.0, 120.0)
}

///|
pub fn Lattice::rhombohedral(
  a : Double,
  alpha : Double,
) -> Lattice raise CrystalError {
  Lattice::from_parameters(a, a, a, alpha, alpha, alpha)
}

///|
pub fn Lattice::monoclinic(
  a : Double,
  b : Double,
  c : Double,
  beta : Double,
) -> Lattice raise CrystalError {
  Lattice::from_parameters(a, b, c, 90.0, beta, 90.0)
}

///|
pub fn Lattice::a_vec(self : Lattice) -> Vec3 {
  Vec3::new(self.matrix[0], self.matrix[1], self.matrix[2])
}

///|
pub fn Lattice::b_vec(self : Lattice) -> Vec3 {
  Vec3::new(self.matrix[3], self.matrix[4], self.matrix[5])
}

///|
pub fn Lattice::c_vec(self : Lattice) -> Vec3 {
  Vec3::new(self.matrix[6], self.matrix[7], self.matrix[8])
}

///|
/// Converts fractional coordinates `(u, v, w)` to Cartesian coordinates (Angstrom).
pub fn Lattice::frac_to_cart(self : Lattice, frac : Vec3) -> Vec3 {
  let m = self.matrix
  {
    x: frac.x * m[0] + frac.y * m[3] + frac.z * m[6],
    y: frac.x * m[1] + frac.y * m[4] + frac.z * m[7],
    z: frac.x * m[2] + frac.y * m[5] + frac.z * m[8],
  }
}

///|
/// Converts Cartesian coordinates (Angstrom) to fractional coordinates.
pub fn Lattice::cart_to_frac(self : Lattice, cart : Vec3) -> Vec3 {
  let inv = self.inv_matrix
  {
    x: cart.x * inv[0] + cart.y * inv[3] + cart.z * inv[6],
    y: cart.x * inv[1] + cart.y * inv[4] + cart.z * inv[7],
    z: cart.x * inv[2] + cart.y * inv[5] + cart.z * inv[8],
  }
}

///|
/// Returns the crystallographic reciprocal lattice (convention `a_i . b_j = delta_ij`, without 2*pi).
pub fn Lattice::reciprocal(self : Lattice) -> Lattice raise CrystalError {
  let inv = self.inv_matrix
  // Rows of B = (M^{-1})^T are columns of inv_matrix
  let a_star = Vec3::new(inv[0], inv[3], inv[6])
  let b_star = Vec3::new(inv[1], inv[4], inv[7])
  let c_star = Vec3::new(inv[2], inv[5], inv[8])
  Lattice::from_vectors(a_star, b_star, c_star)
}

///|
/// Squared norm `|g_{hkl}|^2 = 1 / d_{hkl}^2` in reciprocal Angstrom^{-2} (crystallographic convention).
pub fn Lattice::reciprocal_length_sq(
  self : Lattice,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Double {
  let hd = h.to_double()
  let kd = k.to_double()
  let ld = l.to_double()
  let gs = self.reciprocal_metric
  hd * (gs[0] * hd + gs[1] * kd + gs[2] * ld) +
  kd * (gs[3] * hd + gs[4] * kd + gs[5] * ld) +
  ld * (gs[6] * hd + gs[7] * kd + gs[8] * ld)
}

///|
/// Interplanar spacing `d_{hkl}` in Angstrom. Raises `InvalidLattice` if `(h, k, l) = (0, 0, 0)`.
pub fn Lattice::d_spacing(
  self : Lattice,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Double raise CrystalError {
  let g2 = self.reciprocal_length_sq(h, k, l)
  if g2 <= 0.0 {
    raise InvalidLattice("d_spacing is undefined for (0, 0, 0)")
  }
  1.0 / g2.sqrt()
}

///|
/// Returns `sin(theta) / lambda = 1 / (2 * d_{hkl})` in Angstrom^{-1}.
pub fn Lattice::sin_theta_over_lambda(
  self : Lattice,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Double {
  let g2 = self.reciprocal_length_sq(h, k, l)
  if g2 <= 0.0 {
    0.0
  } else {
    0.5 * g2.sqrt()
  }
}

///|
/// Returns the real-space basis matrix as a `@linalg.Matrix` (3x3, rows = a, b, c).
pub fn Lattice::to_linalg_matrix(self : Lattice) -> @linalg.Matrix {
  let arr : Array[Double] = Array::make(9, 0.0)
  for i = 0; i < 9; i = i + 1 {
    arr[i] = self.matrix[i]
  }
  @linalg.Matrix::new(3, 3, arr)
}

///|
/// Squared Cartesian length of a fractional displacement vector using the metric tensor.
pub fn Lattice::frac_norm_sq(self : Lattice, df : Vec3) -> Double {
  let g = self.metric
  df.x * (g[0] * df.x + g[1] * df.y + g[2] * df.z) +
  df.y * (g[3] * df.x + g[4] * df.y + g[5] * df.z) +
  df.z * (g[6] * df.x + g[7] * df.y + g[8] * df.z)
}

///|
/// Unimodular pairwise Lagrange/Gauss basis reduction on a 3x3 metric tensor `G`.
/// Returns `(u, u_inv, g_red)` where `M_red = u * M`, `u * u_inv = I`, and
/// `g_red = u * G * u^T`.
fn reduce_metric_basis(
  g_in : FixedArray[Double],
) -> (FixedArray[Int32], FixedArray[Int32], FixedArray[Double]) {
  let u : FixedArray[Int32] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
  let u_inv : FixedArray[Int32] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
  let g : FixedArray[Double] = [
    g_in[0],
    g_in[1],
    g_in[2],
    g_in[3],
    g_in[4],
    g_in[5],
    g_in[6],
    g_in[7],
    g_in[8],
  ]
  let swap_rows = fn(i : Int32, j : Int32) -> Unit {
    for k = 0; k < 3; k = k + 1 {
      let tu = u[i * 3 + k]
      u[i * 3 + k] = u[j * 3 + k]
      u[j * 3 + k] = tu
      // Swapping rows i,j of U corresponds to swapping columns i,j of U^{-1}
      let ti = u_inv[k * 3 + i]
      u_inv[k * 3 + i] = u_inv[k * 3 + j]
      u_inv[k * 3 + j] = ti
      let tg = g[i * 3 + k]
      g[i * 3 + k] = g[j * 3 + k]
      g[j * 3 + k] = tg
    }
    for k = 0; k < 3; k = k + 1 {
      let tg = g[k * 3 + i]
      g[k * 3 + i] = g[k * 3 + j]
      g[k * 3 + j] = tg
    }
  }
  // Row_j <- Row_j - q * Row_i on U  ==>  Col_i <- Col_i + q * Col_j on U^{-1}
  // and G <- E * G * E^T.
  let reduce_pair = fn(i : Int32, j : Int32) -> Bool {
    let gii = g[i * 3 + i]
    if gii <= 1.0e-30 {
      return false
    }
    let q = (g[j * 3 + i] / gii).round().to_int()
    if q == 0 {
      return false
    }
    let qd = q.to_double()
    for k = 0; k < 3; k = k + 1 {
      u[j * 3 + k] = u[j * 3 + k] - q * u[i * 3 + k]
      u_inv[k * 3 + i] = u_inv[k * 3 + i] + q * u_inv[k * 3 + j]
    }
    // Update row j: G[j, k] -= q * G[i, k]
    for k = 0; k < 3; k = k + 1 {
      g[j * 3 + k] = g[j * 3 + k] - qd * g[i * 3 + k]
    }
    // Update col j: G[k, j] -= q * G[k, i]
    for k = 0; k < 3; k = k + 1 {
      g[k * 3 + j] = g[k * 3 + j] - qd * g[k * 3 + i]
    }
    true
  }
  for _iter = 0; _iter < 64; _iter = _iter + 1 {
    if g[0] > g[4] {
      swap_rows(0, 1)
    }
    if g[4] > g[8] {
      swap_rows(1, 2)
    }
    if g[0] > g[4] {
      swap_rows(0, 1)
    }
    let mut changed = false
    if reduce_pair(0, 1) {
      changed = true
    }
    if reduce_pair(0, 2) {
      changed = true
    }
    if reduce_pair(1, 2) {
      changed = true
    }
    if !changed {
      break
    }
  }
  (u, u_inv, g)
}

///|
/// Returns the minimum-image periodic displacement `(df_min, distance)` from `f1` to `f2`,
/// exact for arbitrary (including unreduced / strongly skewed) triclinic cells via unimodular
/// metric reduction followed by exact 3D Cholesky sphere decoding.
pub fn Lattice::minimum_image(
  self : Lattice,
  f1 : Vec3,
  f2 : Vec3,
) -> (Vec3, Double) {
  let raw = Vec3::new(f2.x - f1.x, f2.y - f1.y, f2.z - f1.z)
  let (u, u_inv, g) = reduce_metric_basis(self.metric)
  // Transform fractional displacement into reduced basis: f' = (U^{-1})^T * raw
  let fp0 = u_inv[0].to_double() * raw.x +
    u_inv[3].to_double() * raw.y +
    u_inv[6].to_double() * raw.z
  let fp1 = u_inv[1].to_double() * raw.x +
    u_inv[4].to_double() * raw.y +
    u_inv[7].to_double() * raw.z
  let fp2 = u_inv[2].to_double() * raw.x +
    u_inv[5].to_double() * raw.y +
    u_inv[8].to_double() * raw.z
  let w0 = -fp0.round().to_int()
  let w1 = -fp1.round().to_int()
  let w2 = -fp2.round().to_int()
  let b0 = fp0 + w0.to_double()
  let b1 = fp1 + w1.to_double()
  let b2 = fp2 + w2.to_double()

  // Upper-triangular Cholesky factor R of reduced metric G = R^T R
  let r00 = (if g[0] > 1.0e-30 { g[0] } else { 1.0e-30 }).sqrt()
  let r01 = g[1] / r00
  let r02 = g[2] / r00
  let s11 = g[4] - r01 * r01
  let r11 = (if s11 > 1.0e-30 { s11 } else { 1.0e-30 }).sqrt()
  let r12 = (g[5] - r01 * r02) / r11
  let s22 = g[8] - r02 * r02 - r12 * r12
  let r22 = (if s22 > 1.0e-30 { s22 } else { 1.0e-30 }).sqrt()

  let eval_red_sq = fn(v0 : Double, v1 : Double, v2 : Double) -> Double {
    let t0 = r00 * v0 + r01 * v1 + r02 * v2
    let t1 = r11 * v1 + r12 * v2
    let t2 = r22 * v2
    t0 * t0 + t1 * t1 + t2 * t2
  }

  // Tight initial upper bound via Babai nearest-plane rounding on R
  let init_n2 = -b2.round().to_int()
  let init_v2 = b2 + init_n2.to_double()
  let init_n1 = -(b1 + r12 * init_v2 / r11).round().to_int()
  let init_v1 = b1 + init_n1.to_double()
  let init_n0 = -(b0 + (r01 * init_v1 + r02 * init_v2) / r00).round().to_int()
  let init_v0 = b0 + init_n0.to_double()

  let mut best_n0 = init_n0
  let mut best_n1 = init_n1
  let mut best_n2 = init_n2
  let mut best_d2 = eval_red_sq(init_v0, init_v1, init_v2)

  let base_d2 = eval_red_sq(b0, b1, b2)
  if base_d2 < best_d2 {
    best_d2 = base_d2
    best_n0 = 0
    best_n1 = 0
    best_n2 = 0
  }

  // Exact 3D Cholesky sphere decoding over all integer translations (n0, n1, n2)
  let r_outer = best_d2.sqrt() + 1.0e-12
  let n2_min = (-b2 - r_outer / r22).ceil().to_int()
  let n2_max = (-b2 + r_outer / r22).floor().to_int()
  for n2 = n2_min; n2 <= n2_max; n2 = n2 + 1 {
    let v2 = b2 + n2.to_double()
    let t2 = r22 * v2
    let rem1 = best_d2 - t2 * t2
    if rem1 < -1.0e-12 {
      continue
    }
    let rad1 = (if rem1 > 0.0 { rem1 } else { 0.0 }).sqrt() + 1.0e-12
    let center1 = -b1 - r12 * v2 / r11
    let n1_min = (center1 - rad1 / r11).ceil().to_int()
    let n1_max = (center1 + rad1 / r11).floor().to_int()
    for n1 = n1_min; n1 <= n1_max; n1 = n1 + 1 {
      let v1 = b1 + n1.to_double()
      let t1 = r11 * v1 + r12 * v2
      let rem0 = rem1 - t1 * t1
      if rem0 < -1.0e-12 {
        continue
      }
      let center0 = -b0 - (r01 * v1 + r02 * v2) / r00
      let n0 = center0.round().to_int()
      let v0 = b0 + n0.to_double()
      let d2 = eval_red_sq(v0, v1, v2)
      if d2 < best_d2 {
        best_d2 = d2
        best_n0 = n0
        best_n1 = n1
        best_n2 = n2
      }
    }
  }

  // Map exact integer translation back to original basis: n_orig = U^T * (w + n_best)
  let s0 = w0 + best_n0
  let s1 = w1 + best_n1
  let s2 = w2 + best_n2
  let orig_nx = u[0] * s0 + u[3] * s1 + u[6] * s2
  let orig_ny = u[1] * s0 + u[4] * s1 + u[7] * s2
  let orig_nz = u[2] * s0 + u[5] * s1 + u[8] * s2
  let best_df = Vec3::new(
    raw.x + orig_nx.to_double(),
    raw.y + orig_ny.to_double(),
    raw.z + orig_nz.to_double(),
  )
  (best_df, self.frac_norm_sq(best_df).sqrt())
}

///|
/// Minimum periodic distance (Angstrom) between two fractional coordinates.
pub fn Lattice::periodic_distance(
  self : Lattice,
  f1 : Vec3,
  f2 : Vec3,
) -> Double {
  let (_, d) = self.minimum_image(f1, f2)
  d
}

///|
/// Checks whether this lattice satisfies the metric constraints of the given crystal system
/// within `length_tol` (Angstrom) and `angle_tol` (degrees).
pub fn Lattice::matches_crystal_system(
  self : Lattice,
  system : CrystalSystem,
  length_tol~ : Double = 1.0e-4,
  angle_tol~ : Double = 1.0e-3,
) -> Bool {
  let eq_len = fn(x : Double, y : Double) -> Bool {
    (x - y).abs() <= length_tol
  }
  let eq_ang = fn(x : Double, y : Double) -> Bool { (x - y).abs() <= angle_tol }
  match system {
    Triclinic => true
    Monoclinic =>
      // Supports unique axis b (alpha=gamma=90), c (alpha=beta=90), or a (beta=gamma=90)
      (eq_ang(self.alpha, 90.0) && eq_ang(self.gamma, 90.0)) ||
      (eq_ang(self.alpha, 90.0) && eq_ang(self.beta, 90.0)) ||
      (eq_ang(self.beta, 90.0) && eq_ang(self.gamma, 90.0))
    Orthorhombic =>
      eq_ang(self.alpha, 90.0) &&
      eq_ang(self.beta, 90.0) &&
      eq_ang(self.gamma, 90.0)
    Tetragonal =>
      eq_len(self.a, self.b) &&
      eq_ang(self.alpha, 90.0) &&
      eq_ang(self.beta, 90.0) &&
      eq_ang(self.gamma, 90.0)
    Trigonal =>
      // Either hexagonal axes (a=b, alpha=beta=90, gamma=120) or rhombohedral axes (a=b=c, alpha=beta=gamma)
      (
        eq_len(self.a, self.b) &&
        eq_ang(self.alpha, 90.0) &&
        eq_ang(self.beta, 90.0) &&
        eq_ang(self.gamma, 120.0)
      ) ||
      (
        eq_len(self.a, self.b) &&
        eq_len(self.b, self.c) &&
        eq_ang(self.alpha, self.beta) &&
        eq_ang(self.beta, self.gamma)
      )
    Hexagonal =>
      eq_len(self.a, self.b) &&
      eq_ang(self.alpha, 90.0) &&
      eq_ang(self.beta, 90.0) &&
      eq_ang(self.gamma, 120.0)
    Cubic =>
      eq_len(self.a, self.b) &&
      eq_len(self.b, self.c) &&
      eq_ang(self.alpha, 90.0) &&
      eq_ang(self.beta, 90.0) &&
      eq_ang(self.gamma, 90.0)
  }
}
