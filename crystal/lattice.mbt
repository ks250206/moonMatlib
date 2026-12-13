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
/// Returns the minimum-image periodic displacement `(df_min, distance)` from `f1` to `f2`,
/// exact even for general triclinic cells by searching integer lattice translations.
pub fn Lattice::minimum_image(
  self : Lattice,
  f1 : Vec3,
  f2 : Vec3,
) -> (Vec3, Double) {
  let base = Vec3::new(
    wrap_half_scalar(f2.x - f1.x),
    wrap_half_scalar(f2.y - f1.y),
    wrap_half_scalar(f2.z - f1.z),
  )
  let mut best_df = base
  let mut best_d2 = self.frac_norm_sq(base)
  for ix = -1; ix <= 1; ix = ix + 1 {
    let dx = base.x + ix.to_double()
    for iy = -1; iy <= 1; iy = iy + 1 {
      let dy = base.y + iy.to_double()
      for iz = -1; iz <= 1; iz = iz + 1 {
        if ix == 0 && iy == 0 && iz == 0 {
          continue
        }
        let cand = Vec3::new(dx, dy, base.z + iz.to_double())
        let d2 = self.frac_norm_sq(cand)
        if d2 < best_d2 {
          best_d2 = d2
          best_df = cand
        }
      }
    }
  }
  (best_df, best_d2.sqrt())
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
