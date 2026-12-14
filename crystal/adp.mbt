///|
/// Anisotropic atomic displacement parameters (ADPs) in the standard CIF `U_ij` (A^2)
/// convention, together with dimensionless crystallographic `beta_ij`, Cartesian
/// principal axes, positive-definiteness checks, symmetry-operation tensor transforms,
/// and exact site-symmetry ADP constraint derivation.

///|
const TWO_PI_SQ : Double = 19.739208802178716

///|
/// Symmetric 3x3 anisotropic displacement tensor `U_ij` (in A^2, CIF convention).
/// Related to the dimensionless Debye-Waller tensor `beta_ij` by
/// `beta_ij = 2 * pi^2 * a*_i * a*_j * U_ij`, where `a*_i = sqrt(G*_{ii})`.
#derive(Eq, Debug)
pub struct AnisoU {
  u11 : Double
  u22 : Double
  u33 : Double
  u12 : Double
  u13 : Double
  u23 : Double
}

///|
pub fn AnisoU::new(
  u11 : Double,
  u22 : Double,
  u33 : Double,
  u12 : Double,
  u13 : Double,
  u23 : Double,
) -> AnisoU {
  { u11, u22, u33, u12, u13, u23, }
}

///|
/// Reciprocal axis lengths `(a*, b*, c*)` in A^-1 (crystallographer's convention, without 2*pi).
fn reciprocal_axis_lengths(lattice : Lattice) -> (Double, Double, Double) {
  let gs = lattice.reciprocal_metric
  (gs[0].sqrt(), gs[4].sqrt(), gs[8].sqrt())
}

///|
/// Constructs the exact metric-consistent isotropic `AnisoU` tensor for `u_iso` (A^2):
/// `U_ij = u_iso * G*_{ij} / (a*_i * a*_j)`.
/// In non-orthogonal cells (e.g. hexagonal/trigonal/monoclinic/triclinic), off-diagonal
/// `U_ij` entries are non-zero so that `exp(-h^T beta h) == exp(-8 pi^2 u_iso s^2)` identically.
pub fn AnisoU::from_iso(u_iso : Double, lattice : Lattice) -> AnisoU {
  let gs = lattice.reciprocal_metric
  let (as_, bs_, cs_) = reciprocal_axis_lengths(lattice)
  {
    u11: u_iso,
    u22: u_iso,
    u33: u_iso,
    u12: u_iso * gs[1] / (as_ * bs_),
    u13: u_iso * gs[2] / (as_ * cs_),
    u23: u_iso * gs[5] / (bs_ * cs_),
  }
}

///|
/// Constructs the exact metric-consistent isotropic `AnisoU` from Debye-Waller `B_iso` (A^2).
pub fn AnisoU::from_b_iso(b_iso : Double, lattice : Lattice) -> AnisoU {
  AnisoU::from_iso(b_iso_to_u_iso(b_iso), lattice)
}

///|
/// Converts CIF `U_ij` (A^2) to dimensionless 6-component `(b11, b22, b33, b12, b13, b23)`.
pub fn AnisoU::to_beta(self : AnisoU, lattice : Lattice) -> FixedArray[Double] {
  let (as_, bs_, cs_) = reciprocal_axis_lengths(lattice)
  [
    TWO_PI_SQ * as_ * as_ * self.u11,
    TWO_PI_SQ * bs_ * bs_ * self.u22,
    TWO_PI_SQ * cs_ * cs_ * self.u33,
    TWO_PI_SQ * as_ * bs_ * self.u12,
    TWO_PI_SQ * as_ * cs_ * self.u13,
    TWO_PI_SQ * bs_ * cs_ * self.u23,
  ]
}

///|
/// Constructs CIF `AnisoU` from dimensionless 6-component `(b11, b22, b33, b12, b13, b23)`.
pub fn AnisoU::from_beta(
  beta : FixedArray[Double],
  lattice : Lattice,
) -> AnisoU {
  let (as_, bs_, cs_) = reciprocal_axis_lengths(lattice)
  {
    u11: beta[0] / (TWO_PI_SQ * as_ * as_),
    u22: beta[1] / (TWO_PI_SQ * bs_ * bs_),
    u33: beta[2] / (TWO_PI_SQ * cs_ * cs_),
    u12: beta[3] / (TWO_PI_SQ * as_ * bs_),
    u13: beta[4] / (TWO_PI_SQ * as_ * cs_),
    u23: beta[5] / (TWO_PI_SQ * bs_ * cs_),
  }
}

///|
/// Equivalent isotropic mean-square displacement `U_eq` (A^2) (Hamilton 1959 / Fischer & Tillmanns 1988):
/// `U_eq = (1/3) sum_{i,j} U_ij a*_i a*_j G_{ij} = (1 / (6 pi^2)) tr(beta * G)`.
pub fn AnisoU::u_eq(self : AnisoU, lattice : Lattice) -> Double {
  let b = self.to_beta(lattice)
  let g = lattice.metric
  let tr = b[0] * g[0] +
    b[1] * g[4] +
    b[2] * g[8] +
    2.0 * (b[3] * g[1] + b[4] * g[2] + b[5] * g[5])
  tr / (3.0 * TWO_PI_SQ)
}

///|
/// Equivalent isotropic Debye-Waller parameter `B_eq = 8 pi^2 U_eq` (A^2).
pub fn AnisoU::b_eq(self : AnisoU, lattice : Lattice) -> Double {
  u_iso_to_b_iso(self.u_eq(lattice))
}

///|
/// Evaluates the anisotropic Debye-Waller factor
/// `T(h,k,l) = exp(-(b11*h^2 + b22*k^2 + b33*l^2 + 2*b12*h*k + 2*b13*h*l + 2*b23*k*l))`.
pub fn AnisoU::debye_waller(
  self : AnisoU,
  lattice : Lattice,
  h : Int32,
  k : Int32,
  l : Int32,
) -> Double {
  let b = self.to_beta(lattice)
  let hd = h.to_double()
  let kd = k.to_double()
  let ld = l.to_double()
  let exponent = b[0] * hd * hd +
    b[1] * kd * kd +
    b[2] * ld * ld +
    2.0 * (b[3] * hd * kd + b[4] * hd * ld + b[5] * kd * ld)
  @math.exp(-exponent)
}

///|
fn beta_sym_to_mat3(b : FixedArray[Double]) -> FixedArray[Double] {
  [b[0], b[3], b[4], b[3], b[1], b[5], b[4], b[5], b[2]]
}

///|
fn mat3_to_beta_sym(m : FixedArray[Double]) -> FixedArray[Double] {
  [
    m[0],
    m[4],
    m[8],
    0.5 * (m[1] + m[3]),
    0.5 * (m[2] + m[6]),
    0.5 * (m[5] + m[7]),
  ]
}

///|
fn transform_beta_by_rot(
  beta : FixedArray[Double],
  rot : FixedArray[Int32],
) -> FixedArray[Double] {
  // beta' = W * beta * W^T
  let bm = beta_sym_to_mat3(beta)
  let tmp = FixedArray::make(9, 0.0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let mut s = 0.0
      for k = 0; k < 3; k = k + 1 {
        s += rot[i * 3 + k].to_double() * bm[k * 3 + j]
      }
      tmp[i * 3 + j] = s
    }
  }
  let out = FixedArray::make(9, 0.0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let mut s = 0.0
      for k = 0; k < 3; k = k + 1 {
        s += tmp[i * 3 + k] * rot[j * 3 + k].to_double()
      }
      out[i * 3 + j] = s
    }
  }
  mat3_to_beta_sym(out)
}

///|
/// Transforms this anisotropic displacement tensor under space-group operation `op`:
/// `beta' = W * beta * W^T`, converted back to CIF `U'_ij`.
pub fn AnisoU::transform(
  self : AnisoU,
  op : SymOp,
  lattice : Lattice,
) -> AnisoU {
  let b = self.to_beta(lattice)
  let b2 = transform_beta_by_rot(b, op.rot)
  AnisoU::from_beta(b2, lattice)
}

///|
/// Cartesian displacement tensor `U_cart = (1 / (2 pi^2)) M^T beta M` (A^2, row-major),
/// expressed in the `Lattice::frac_to_cart` frame.
fn cartesian_u_tensor(u : AnisoU, lattice : Lattice) -> Array[Double] {
  let bm = beta_sym_to_mat3(u.to_beta(lattice))
  let m = lattice.matrix // row-vector convention: r_cart = M^T * f
  let tmp = FixedArray::make(9, 0.0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let mut s = 0.0
      for k = 0; k < 3; k = k + 1 {
        s += m[k * 3 + i] * bm[k * 3 + j]
      }
      tmp[i * 3 + j] = s
    }
  }
  let u_cart : Array[Double] = Array::make(9, 0.0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let mut s = 0.0
      for k = 0; k < 3; k = k + 1 {
        s += tmp[i * 3 + k] * m[k * 3 + j]
      }
      u_cart[i * 3 + j] = s / TWO_PI_SQ
    }
  }
  u_cart
}

///|
/// Computes the 3 principal mean-square displacements (eigenvalues in A^2, ascending)
/// of the Cartesian displacement tensor `U_cart = (1 / (2 pi^2)) M^T beta M`.
pub fn AnisoU::principal_u(
  self : AnisoU,
  lattice : Lattice,
) -> (Double, Double, Double) raise CrystalError {
  let axes = self.principal_axes(lattice)
  (axes[0].0, axes[1].0, axes[2].0)
}

///|
/// Principal axes of the Cartesian displacement tensor: three `(U_i, e_i)` pairs sorted by
/// ascending mean-square displacement `U_i` (A^2), where `e_i` is the corresponding unit
/// eigenvector in the `Lattice::frac_to_cart` Cartesian frame (for ORTEP ellipsoids).
pub fn AnisoU::principal_axes(
  self : AnisoU,
  lattice : Lattice,
) -> Array[(Double, Vec3)] raise CrystalError {
  let mat = @matrix.Matrix::new(3, 3, cartesian_u_tensor(self, lattice)) catch {
    _ => raise InvalidStructure("failed to build Cartesian ADP matrix")
  }
  let eig = @linalg.eigh(mat) catch {
    _ => raise InvalidStructure("failed to diagonalize Cartesian ADP tensor")
  }
  // Eigenvectors are the columns of `eig.eigenvectors`, eigenvalues sorted ascending.
  let axes : Array[(Double, Vec3)] = Array::makei(3, fn(i) {
    (
      eig.eigenvalues[i],
      Vec3::new(
        eig.eigenvectors.unsafe_get(0, i),
        eig.eigenvectors.unsafe_get(1, i),
        eig.eigenvectors.unsafe_get(2, i),
      ),
    )
  })
  axes.sort_by(fn(a, b) { a.0.compare(b.0) })
  axes
}

///|
/// Returns `true` if the thermal ellipsoid is physically positive definite
/// (all three principal mean-square displacements are strictly positive).
pub fn AnisoU::is_positive_definite(
  self : AnisoU,
  lattice : Lattice,
) -> Bool raise CrystalError {
  let (e0, e1, e2) = self.principal_u(lattice)
  e0 > 0.0 && e1 > 0.0 && e2 > 0.0
}

///|
/// Linear symmetry constraints on the 6 independent anisotropic displacement components
/// `(beta_11, beta_22, beta_33, beta_12, beta_13, beta_23)` at a Wyckoff site.
/// Any site-symmetry-invariant `beta` tensor is a linear combination of `beta_basis`.
#derive(Debug)
pub struct SiteAdpConstraint {
  multiplicity : Int32
  site_symmetry_order : Int32
  /// Number of independent anisotropic displacement parameters (1..6).
  num_free_params : Int32
  /// Orthonormal 6-vectors `(b11, b22, b33, b12, b13, b23)` spanning allowed `beta` tensors.
  beta_basis : Array[FixedArray[Double]]
}

///|
/// Builds the 6x6 representation matrix `M(W)` for `vec(W * beta * W^T) = M(W) * vec(beta)`
/// in the symmetric ordering `(0,0), (1,1), (2,2), (0,1), (0,2), (1,2)`.
fn sym_tensor_rep6(w : FixedArray[Int32]) -> FixedArray[Double] {
  let pairs_r : FixedArray[Int32] = [0, 1, 2, 0, 0, 1]
  let pairs_c : FixedArray[Int32] = [0, 1, 2, 1, 2, 2]
  let m = FixedArray::make(36, 0.0)
  for i = 0; i < 6; i = i + 1 {
    let p = pairs_r[i]
    let q = pairs_c[i]
    for j = 0; j < 6; j = j + 1 {
      let a = pairs_r[j]
      let b = pairs_c[j]
      let wp_a = w[p * 3 + a].to_double()
      let wq_b = w[q * 3 + b].to_double()
      if a == b {
        m[i * 6 + j] = wp_a * wq_b
      } else {
        let wp_b = w[p * 3 + b].to_double()
        let wq_a = w[q * 3 + a].to_double()
        m[i * 6 + j] = wp_a * wq_b + wp_b * wq_a
      }
    }
  }
  m
}

///|
/// Derives the exact site-symmetry constraints on anisotropic displacement parameters
/// at fractional coordinate `frac` by finding the nullspace of
/// `sum_{W in G_x} (M(W) - I_6)^T (M(W) - I_6)` via 6x6 symmetric eigendecomposition.
pub fn SpaceGroup::site_adp_constraint(
  self : SpaceGroup,
  frac : Vec3,
  tol~ : Double = 1.0e-4,
) -> SiteAdpConstraint raise CrystalError {
  let stab = self.site_symmetry(frac, tol~)
  let mult = self.expand_position(frac, tol~).length()
  let stab_order = stab.length()
  if stab_order <= 1 {
    let basis : Array[FixedArray[Double]] = []
    for i = 0; i < 6; i = i + 1 {
      let v = FixedArray::make(6, 0.0)
      v[i] = 1.0
      basis.push(v)
    }
    return {
      multiplicity: mult,
      site_symmetry_order: stab_order,
      num_free_params: 6,
      beta_basis: basis,
    }
  }
  let ata : Array[Double] = Array::make(36, 0.0)
  for op in stab {
    let m = sym_tensor_rep6(op.rot)
    for d = 0; d < 6; d = d + 1 {
      m[d * 6 + d] -= 1.0
    }
    for i = 0; i < 6; i = i + 1 {
      for j = 0; j < 6; j = j + 1 {
        let mut s = 0.0
        for k = 0; k < 6; k = k + 1 {
          s += m[k * 6 + i] * m[k * 6 + j]
        }
        ata[i * 6 + j] += s
      }
    }
  }
  let mat = @matrix.Matrix::new(6, 6, ata) catch {
    _ => raise InvalidSymOp("failed to build site ADP matrix")
  }
  let eig = @linalg.eigh(mat) catch {
    _ => raise InvalidSymOp("failed to compute site ADP eigensystem")
  }
  let basis : Array[FixedArray[Double]] = []
  for col = 0; col < 6; col = col + 1 {
    if eig.eigenvalues[col].abs() < 1.0e-8 {
      let v = FixedArray::make(6, 0.0)
      for r = 0; r < 6; r = r + 1 {
        v[r] = eig.eigenvectors.unsafe_get(r, col)
      }
      basis.push(v)
    }
  }
  {
    multiplicity: mult,
    site_symmetry_order: stab_order,
    num_free_params: basis.length(),
    beta_basis: basis,
  }
}

///|
/// Projects an arbitrary `AnisoU` tensor onto the site-symmetry-invariant subspace at `frac`
/// by Reynolds averaging over the site stabilizer: `beta_sym = (1 / |G_x|) sum_{W in G_x} W beta W^T`.
pub fn SpaceGroup::symmetrize_adp(
  self : SpaceGroup,
  frac : Vec3,
  u : AnisoU,
  lattice : Lattice,
  tol~ : Double = 1.0e-4,
) -> AnisoU {
  let stab = self.site_symmetry(frac, tol~)
  if stab.length() <= 1 {
    return u
  }
  let b = u.to_beta(lattice)
  let acc = FixedArray::make(6, 0.0)
  for op in stab {
    let b_img = transform_beta_by_rot(b, op.rot)
    for i = 0; i < 6; i = i + 1 {
      acc[i] += b_img[i]
    }
  }
  let inv_n = 1.0 / stab.length().to_double()
  for i = 0; i < 6; i = i + 1 {
    acc[i] *= inv_n
  }
  AnisoU::from_beta(acc, lattice)
}
