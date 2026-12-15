///|
/// Errors raised by single-crystal elasticity and tensile mechanics calculations.
#derive(Eq, Debug)
pub(all) suberror MechanicsError {
  InvalidTensor(String)
  MechanicallyUnstable(String)
  InvalidCurve(String)
  InvalidParameter(String)
}

///|
/// Exact 2019 SI physical constants for Anderson (1963) Debye temperature calculation.
const PLANCK_H_J_S : Double = 6.62607015e-34

///|
const BOLTZMANN_KB_J_K : Double = 1.380649e-23

///|
const AVOGADRO_NA : Double = 6.02214076e23

///|
const DEG_TO_RAD : Double = 0.017453292519943295

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
/// Symmetric 6x6 Voigt elastic stiffness tensor `C_ij` in GPa.
///
/// Entries are stored in row-major order (36 elements) following standard Voigt
/// indexing: `0 -> 11, 1 -> 22, 2 -> 33, 3 -> 23, 4 -> 13, 5 -> 12`.
#derive(Eq, Debug)
pub struct ElasticTensor {
  c : FixedArray[Double]
}

///|
/// Polycrystalline Voigt-Reuss-Hill (VRH) elastic moduli and anisotropy indices.
#derive(Eq, Debug)
pub struct ElasticModuli {
  bulk_voigt_gpa : Double
  bulk_reuss_gpa : Double
  bulk_hill_gpa : Double
  shear_voigt_gpa : Double
  shear_reuss_gpa : Double
  shear_hill_gpa : Double
  young_hill_gpa : Double
  poisson_hill : Double
  pugh_ratio : Double
  is_ductile_pugh : Bool
  universal_anisotropy : Double
  zener_anisotropy : Double
  born_stable : Bool
}

///|
/// Polycrystalline acoustic sound velocities (m/s) and Anderson (1963) Debye temperature (K).
#derive(Eq, Debug)
pub struct AcousticProperties {
  v_longitudinal_m_s : Double
  v_transverse_m_s : Double
  v_mean_m_s : Double
  debye_temp_k : Double
}

///|
/// Global minimum and maximum single-crystal Young's modulus (GPa), corresponding unit
/// crystallographic directions, and elastic anisotropy ratio `E_max / E_min`.
#derive(Eq, Debug)
pub struct YoungExtrema {
  e_min_gpa : Double
  dir_min : @crystal.Vec3
  e_max_gpa : Double
  dir_max : @crystal.Vec3
  anisotropy_ratio : Double
}

///|
/// Empirical polycrystalline Vickers hardness predictions (GPa) from Voigt-Reuss-Hill
/// bulk modulus `B_H` and shear modulus `G_H` via Chen et al. (2011) and Tian et al. (2012),
/// together with Pugh's shear-to-bulk modulus ratio `k = G_H / B_H`.
#derive(Eq, Debug)
pub struct VickersHardness {
  chen_gpa : Double
  tian_gpa : Double
  pugh_k : Double
}

///|
/// Constructs an `ElasticTensor` from a 6x6 matrix in GPa.
/// Validates dimensions (6x6), finiteness, and symmetry within `1e-6` GPa.
pub fn ElasticTensor::from_matrix(
  rows : Array[Array[Double]],
) -> ElasticTensor raise MechanicsError {
  if rows.length() != 6 {
    raise InvalidTensor(
      "elastic stiffness matrix must have 6 rows, got \{rows.length()}",
    )
  }
  for i = 0; i < 6; i = i + 1 {
    if rows[i].length() != 6 {
      raise InvalidTensor(
        "elastic stiffness matrix row \{i} must have 6 columns, got \{rows[i].length()}",
      )
    }
    for j = 0; j < 6; j = j + 1 {
      if !is_finite(rows[i][j]) {
        raise InvalidTensor(
          "elastic stiffness entry (\{i}, \{j}) is not finite",
        )
      }
    }
  }
  let c = FixedArray::make(36, 0.0)
  for i = 0; i < 6; i = i + 1 {
    c[i * 6 + i] = rows[i][i]
    for j = i + 1; j < 6; j = j + 1 {
      let a = rows[i][j]
      let b = rows[j][i]
      if (a - b).abs() > 1.0e-6 {
        raise InvalidTensor(
          "elastic stiffness matrix is not symmetric at (\{i}, \{j}): \{a} vs \{b}",
        )
      }
      let avg = 0.5 * (a + b)
      c[i * 6 + j] = avg
      c[j * 6 + i] = avg
    }
  }
  { c, }
}

///|
/// Constructs an isotropic elastic stiffness tensor from bulk modulus `K` (GPa)
/// and shear modulus `G` (GPa): `C11 = K + 4G/3`, `C12 = K - 2G/3`, `C44 = G`.
pub fn ElasticTensor::isotropic(
  bulk_gpa : Double,
  shear_gpa : Double,
) -> ElasticTensor raise MechanicsError {
  if !is_finite(bulk_gpa) ||
    !is_finite(shear_gpa) ||
    bulk_gpa <= 0.0 ||
    shear_gpa <= 0.0 {
    raise InvalidParameter(
      "isotropic bulk_gpa and shear_gpa must be positive finite values",
    )
  }
  let c11 = bulk_gpa + 4.0 * shear_gpa / 3.0
  let c12 = bulk_gpa - 2.0 * shear_gpa / 3.0
  ElasticTensor::cubic(c11, c12, shear_gpa)
}

///|
/// Constructs a cubic elastic stiffness tensor from `(C11, C12, C44)` in GPa.
pub fn ElasticTensor::cubic(
  c11 : Double,
  c12 : Double,
  c44 : Double,
) -> ElasticTensor {
  ElasticTensor::orthorhombic(c11, c11, c11, c12, c12, c12, c44, c44, c44)
}

///|
/// Constructs a hexagonal elastic stiffness tensor from `(C11, C12, C13, C33, C44)` in GPa,
/// with `C66 = (C11 - C12) / 2`.
pub fn ElasticTensor::hexagonal(
  c11 : Double,
  c12 : Double,
  c13 : Double,
  c33 : Double,
  c44 : Double,
) -> ElasticTensor {
  let c66 = 0.5 * (c11 - c12)
  ElasticTensor::orthorhombic(c11, c11, c33, c12, c13, c13, c44, c44, c66)
}

///|
/// Constructs a high-symmetry tetragonal (Laue class `4/mmm`) elastic stiffness tensor
/// from `(C11, C12, C13, C33, C44, C66)` in GPa.
pub fn ElasticTensor::tetragonal_high(
  c11 : Double,
  c12 : Double,
  c13 : Double,
  c33 : Double,
  c44 : Double,
  c66 : Double,
) -> ElasticTensor {
  ElasticTensor::orthorhombic(c11, c11, c33, c12, c13, c13, c44, c44, c66)
}

///|
/// Constructs an orthorhombic elastic stiffness tensor from 9 independent constants in GPa.
pub fn ElasticTensor::orthorhombic(
  c11 : Double,
  c22 : Double,
  c33 : Double,
  c12 : Double,
  c13 : Double,
  c23 : Double,
  c44 : Double,
  c55 : Double,
  c66 : Double,
) -> ElasticTensor {
  let c = FixedArray::make(36, 0.0)
  c[0] = c11
  c[7] = c22
  c[14] = c33
  c[21] = c44
  c[28] = c55
  c[35] = c66
  c[1] = c12
  c[6] = c12
  c[2] = c13
  c[12] = c13
  c[8] = c23
  c[13] = c23
  { c, }
}

///|
/// Constructs a standard b-unique monoclinic elastic stiffness tensor from its 13 independent
/// Voigt stiffness constants in GPa (`C11, C22, C33, C12, C13, C23, C44, C55, C66, C15, C25, C35, C46`).
pub fn ElasticTensor::monoclinic(
  c11 : Double,
  c22 : Double,
  c33 : Double,
  c12 : Double,
  c13 : Double,
  c23 : Double,
  c44 : Double,
  c55 : Double,
  c66 : Double,
  c15 : Double,
  c25 : Double,
  c35 : Double,
  c46 : Double,
) -> ElasticTensor {
  let c = FixedArray::make(36, 0.0)
  c[0] = c11
  c[7] = c22
  c[14] = c33
  c[21] = c44
  c[28] = c55
  c[35] = c66
  c[1] = c12
  c[6] = c12
  c[2] = c13
  c[12] = c13
  c[8] = c23
  c[13] = c23
  c[4] = c15
  c[24] = c15
  c[10] = c25
  c[25] = c25
  c[16] = c35
  c[26] = c35
  c[23] = c46
  c[33] = c46
  { c, }
}

///|
/// Returns Voigt stiffness entry `C[i, j]` in GPa for 0-indexed `i, j` in `0..5`.
/// Returns `0.0` if indices are outside `0..5`.
pub fn ElasticTensor::get(self : ElasticTensor, i : Int32, j : Int32) -> Double {
  if i < 0 || i >= 6 || j < 0 || j >= 6 {
    0.0
  } else {
    self.c[i * 6 + j]
  }
}

///|
fn ElasticTensor::to_validated_matrix(
  self : ElasticTensor,
) -> @matrix.Matrix raise MechanicsError {
  if self.c.length() != 36 {
    raise InvalidTensor("elastic tensor storage must contain 36 entries")
  }
  let buf = FixedArray::make(36, 0.0)
  for i = 0; i < 6; i = i + 1 {
    let diag = self.c[i * 6 + i]
    if !is_finite(diag) {
      raise InvalidTensor("elastic tensor contains non-finite diagonal entry")
    }
    buf[i * 6 + i] = diag
    for j = i + 1; j < 6; j = j + 1 {
      let a = self.c[i * 6 + j]
      let b = self.c[j * 6 + i]
      if !is_finite(a) || !is_finite(b) {
        raise InvalidTensor("elastic tensor contains non-finite entry")
      }
      if (a - b).abs() > 1.0e-6 {
        raise InvalidTensor(
          "elastic tensor is not symmetric at (\{i}, \{j}): \{a} vs \{b}",
        )
      }
      let avg = 0.5 * (a + b)
      buf[i * 6 + j] = avg
      buf[j * 6 + i] = avg
    }
  }
  @matrix.Matrix::from_fixed(6, 6, buf) catch {
    _ => raise InvalidTensor("failed to construct 6x6 stiffness matrix")
  }
}

///|
/// Computes the 6 real eigenvalues of the symmetric 6x6 stiffness matrix in GPa,
/// sorted in ascending order.
pub fn ElasticTensor::eigenvalues(
  self : ElasticTensor,
) -> Array[Double] raise MechanicsError {
  let mat = self.to_validated_matrix()
  let res = @linalg.eigh(mat) catch {
    _ => raise InvalidTensor("symmetric eigendecomposition of C_ij failed")
  }
  let vals = Array::makei(res.eigenvalues.length(), fn(i) { res.eigenvalues[i] })
  vals.sort_by(fn(a, b) { a.compare(b) })
  vals
}

///|
/// Evaluates the exact universal Born mechanical stability criterion (Mouhat & Coudert 2014):
/// `true` iff all 6 eigenvalues of the symmetric 6x6 stiffness tensor `C_ij` are strictly positive.
pub fn ElasticTensor::is_born_stable(
  self : ElasticTensor,
) -> Bool raise MechanicsError {
  let vals = self.eigenvalues()
  let mut max_abs = 0.0
  for i = 0; i < 36; i = i + 1 {
    let v = self.c[i].abs()
    if v > max_abs {
      max_abs = v
    }
  }
  if max_abs == 0.0 {
    return false
  }
  let eps = 1.0e-12 * max_abs
  for v in vals {
    if !is_finite(v) || v <= eps {
      return false
    }
  }
  true
}

///|
/// Computes the exact 6x6 Voigt compliance tensor `S = C^-1` in GPa^-1 (row-major, 36 entries).
pub fn ElasticTensor::compliance(
  self : ElasticTensor,
) -> FixedArray[Double] raise MechanicsError {
  let mat = self.to_validated_matrix()
  let inv = @linalg.inv(mat) catch {
    _ =>
      raise MechanicallyUnstable(
        "elastic stiffness tensor is singular and cannot be inverted",
      )
  }
  let raw = inv.raw_data()
  let s = FixedArray::make(36, 0.0)
  for i = 0; i < 6; i = i + 1 {
    let diag = raw[i * 6 + i]
    if !is_finite(diag) {
      raise MechanicallyUnstable(
        "compliance tensor inversion produced non-finite values",
      )
    }
    s[i * 6 + i] = diag
    for j = i + 1; j < 6; j = j + 1 {
      let a = raw[i * 6 + j]
      let b = raw[j * 6 + i]
      if !is_finite(a) || !is_finite(b) {
        raise MechanicallyUnstable(
          "compliance tensor inversion produced non-finite values",
        )
      }
      let avg = 0.5 * (a + b)
      s[i * 6 + j] = avg
      s[j * 6 + i] = avg
    }
  }
  s
}

///|
/// Computes Voigt, Reuss, and Hill polycrystalline elastic moduli, Pugh ductility ratio,
/// Ranganathan-Ostoja-Starzewski universal elastic anisotropy `A^U`, Zener anisotropy `A_Z`,
/// and exact Born stability status.
pub fn ElasticTensor::polycrystalline_moduli(
  self : ElasticTensor,
) -> ElasticModuli raise MechanicsError {
  let born_stable = self.is_born_stable()
  let s = self.compliance()
  let c11 = self.c[0]
  let c22 = self.c[7]
  let c33 = self.c[14]
  let c12 = self.c[1]
  let c13 = self.c[2]
  let c23 = self.c[8]
  let c44 = self.c[21]
  let c55 = self.c[28]
  let c66 = self.c[35]

  let s11 = s[0]
  let s22 = s[7]
  let s33 = s[14]
  let s12 = s[1]
  let s13 = s[2]
  let s23 = s[8]
  let s44 = s[21]
  let s55 = s[28]
  let s66 = s[35]

  let bulk_voigt_gpa = (c11 + c22 + c33 + 2.0 * (c12 + c23 + c13)) / 9.0
  let shear_voigt_gpa = (
      c11 + c22 + c33 - (c12 + c23 + c13) + 3.0 * (c44 + c55 + c66)
    ) /
    15.0

  let inv_bulk_reuss = s11 + s22 + s33 + 2.0 * (s12 + s23 + s13)
  let fifteen_over_shear_reuss = 4.0 * (s11 + s22 + s33) -
    4.0 * (s12 + s23 + s13) +
    3.0 * (s44 + s55 + s66)
  if inv_bulk_reuss.abs() < 1.0e-18 || fifteen_over_shear_reuss.abs() < 1.0e-18 {
    raise MechanicallyUnstable(
      "Reuss compliance average is singular for this elastic tensor",
    )
  }
  let bulk_reuss_gpa = 1.0 / inv_bulk_reuss
  let shear_reuss_gpa = 15.0 / fifteen_over_shear_reuss

  let bulk_hill_gpa = 0.5 * (bulk_voigt_gpa + bulk_reuss_gpa)
  let shear_hill_gpa = 0.5 * (shear_voigt_gpa + shear_reuss_gpa)

  let denom_ey = 3.0 * bulk_hill_gpa + shear_hill_gpa
  if denom_ey.abs() < 1.0e-18 || shear_hill_gpa.abs() < 1.0e-18 {
    raise MechanicallyUnstable(
      "Hill moduli denominator is zero for this elastic tensor",
    )
  }
  let young_hill_gpa = 9.0 * bulk_hill_gpa * shear_hill_gpa / denom_ey
  let poisson_hill = (3.0 * bulk_hill_gpa - 2.0 * shear_hill_gpa) /
    (2.0 * denom_ey)
  let pugh_ratio = bulk_hill_gpa / shear_hill_gpa
  let is_ductile_pugh = pugh_ratio > 1.75
  let universal_anisotropy = 5.0 * (shear_voigt_gpa / shear_reuss_gpa) +
    bulk_voigt_gpa / bulk_reuss_gpa -
    6.0
  let zener_denom = c11 - c12
  let zener_anisotropy = if zener_denom.abs() < 1.0e-15 {
    0.0
  } else {
    2.0 * c44 / zener_denom
  }
  {
    bulk_voigt_gpa,
    bulk_reuss_gpa,
    bulk_hill_gpa,
    shear_voigt_gpa,
    shear_reuss_gpa,
    shear_hill_gpa,
    young_hill_gpa,
    poisson_hill,
    pugh_ratio,
    is_ductile_pugh,
    universal_anisotropy,
    zener_anisotropy,
    born_stable,
  }
}

///|
/// Predicts polycrystalline Vickers hardness (GPa) using the Chen et al. (2011, Intermetallics)
/// and Tian et al. (2012, IJRMHM) empirical models from Hill bulk (`B_H`) and shear (`G_H`) moduli:
/// - `k = G_H / B_H`
/// - `H_V^Chen = max(0, 2 * (k^2 * G_H)^0.585 - 3)`
/// - `H_V^Tian = 0.92 * k^1.137 * G_H^0.708`
pub fn ElasticModuli::vickers_hardness_gpa(
  self : ElasticModuli,
) -> VickersHardness {
  if !is_finite(self.bulk_hill_gpa) ||
    !is_finite(self.shear_hill_gpa) ||
    self.bulk_hill_gpa <= 0.0 ||
    self.shear_hill_gpa <= 0.0 {
    return { chen_gpa: 0.0, tian_gpa: 0.0, pugh_k: 0.0, }
  }
  let g = self.shear_hill_gpa
  let pugh_k = g / self.bulk_hill_gpa
  let chen_raw = 2.0 * @math.pow(pugh_k * pugh_k * g, 0.585) - 3.0
  let chen_gpa = if chen_raw > 0.0 { chen_raw } else { 0.0 }
  let tian_gpa = 0.92 * @math.pow(pugh_k, 1.137) * @math.pow(g, 0.708)
  { chen_gpa, tian_gpa, pugh_k, }
}

///|
/// Computes polycrystalline longitudinal, transverse, and mean acoustic velocities (m/s)
/// and the Anderson (1963) elastic Debye temperature (K) from bulk density `density_g_cm3`
/// (g/cm^3) and average atomic mass `avg_atomic_mass_g_mol` (g/mol per atom).
pub fn ElasticTensor::acoustic_debye(
  self : ElasticTensor,
  density_g_cm3 : Double,
  avg_atomic_mass_g_mol : Double,
) -> AcousticProperties raise MechanicsError {
  if !is_finite(density_g_cm3) || density_g_cm3 <= 0.0 {
    raise InvalidParameter("density_g_cm3 must be positive finite")
  }
  if !is_finite(avg_atomic_mass_g_mol) || avg_atomic_mass_g_mol <= 0.0 {
    raise InvalidParameter("avg_atomic_mass_g_mol must be positive finite")
  }
  let moduli = self.polycrystalline_moduli()
  if !moduli.born_stable ||
    moduli.bulk_hill_gpa <= 0.0 ||
    moduli.shear_hill_gpa <= 0.0 {
    raise MechanicallyUnstable(
      "crystal is mechanically unstable; real acoustic velocities do not exist",
    )
  }
  let rho_si = density_g_cm3 * 1000.0 // kg / m^3
  let b_pa = moduli.bulk_hill_gpa * 1.0e9
  let g_pa = moduli.shear_hill_gpa * 1.0e9
  let v_transverse_m_s = (g_pa / rho_si).sqrt()
  let v_longitudinal_m_s = ((b_pa + 4.0 * g_pa / 3.0) / rho_si).sqrt()
  let inv_vm3 = (
      2.0 / (v_transverse_m_s * v_transverse_m_s * v_transverse_m_s) +
      1.0 / (v_longitudinal_m_s * v_longitudinal_m_s * v_longitudinal_m_s)
    ) /
    3.0
  let v_mean_m_s = @math.pow(inv_vm3, -1.0 / 3.0)

  let m_atom_kg_mol = avg_atomic_mass_g_mol * 1.0e-3
  let n_atom_per_m3 = AVOGADRO_NA * rho_si / m_atom_kg_mol
  let k_debye = @math.pow(3.0 * n_atom_per_m3 / (4.0 * @math.PI), 1.0 / 3.0)
  let debye_temp_k = PLANCK_H_J_S / BOLTZMANN_KB_J_K * k_debye * v_mean_m_s
  { v_longitudinal_m_s, v_transverse_m_s, v_mean_m_s, debye_temp_k, }
}

///|
/// Computes polycrystalline acoustic velocities and Anderson (1963) Debye temperature
/// using theoretical density and average atomic mass derived from `structure`.
pub fn ElasticTensor::acoustic_debye_from_structure(
  self : ElasticTensor,
  structure : @crystal.CrystalStructure,
) -> AcousticProperties raise MechanicsError {
  let sites = structure.expanded_sites()
  let mut total_atoms = 0.0
  for site in sites {
    total_atoms += site.total_occupancy()
  }
  if total_atoms <= 0.0 {
    raise InvalidParameter(
      "crystal structure contains no occupied atomic sites",
    )
  }
  let cell_mass = structure.unit_cell_molar_mass()
  let density = structure.density_g_cm3()
  if !is_finite(cell_mass) ||
    cell_mass <= 0.0 ||
    !is_finite(density) ||
    density <= 0.0 {
    raise InvalidParameter(
      "crystal structure has non-positive molar mass or density",
    )
  }
  let avg_atomic_mass = cell_mass / total_atoms
  self.acoustic_debye(density, avg_atomic_mass)
}

///|
fn normalize_dir(dir : @crystal.Vec3) -> @crystal.Vec3 raise MechanicsError {
  if !is_finite(dir.x) || !is_finite(dir.y) || !is_finite(dir.z) {
    raise InvalidParameter("direction vector must have finite components")
  }
  let norm = dir.norm()
  if norm <= 1.0e-15 {
    raise InvalidParameter("direction vector must be non-zero")
  }
  dir.scale(1.0 / norm)
}

///|
/// Maps Cartesian index pair `(i, j)` in `0..2` to Voigt index `0..5`
/// (`0->11, 1->22, 2->33, 3->23, 4->13, 5->12`) and engineering-shear weight `w`
/// (`1.0` for normal components, `2.0` for shear components), so `S_ijkl = S_IJ / (w_I * w_J)`.
fn voigt_index_and_weight(i : Int32, j : Int32) -> (Int32, Double) {
  if i == j {
    (i, 1.0)
  } else if (i == 1 && j == 2) || (i == 2 && j == 1) {
    (3, 2.0)
  } else if (i == 0 && j == 2) || (i == 2 && j == 0) {
    (4, 2.0)
  } else {
    (5, 2.0)
  }
}

///|
/// Evaluates directional compliance `1/E(n) = sum_{i,j,k,l} n_i n_j n_k n_l S_{ijkl} = v(n)^T S v(n)`
/// in GPa^-1 for unit vector `(x, y, z)` using exact compact symmetric Voigt contraction
/// with zero heap allocations.
fn directional_inv_young_xyz(
  s : FixedArray[Double],
  x : Double,
  y : Double,
  z : Double,
) -> Double {
  let v0 = x * x
  let v1 = y * y
  let v2 = z * z
  let v3 = y * z
  let v4 = x * z
  let v5 = x * y
  let diag = s[0] * v0 * v0 +
    s[7] * v1 * v1 +
    s[14] * v2 * v2 +
    s[21] * v3 * v3 +
    s[28] * v4 * v4 +
    s[35] * v5 * v5
  let off = v0 * (s[1] * v1 + s[2] * v2 + s[3] * v3 + s[4] * v4 + s[5] * v5) +
    v1 * (s[8] * v2 + s[9] * v3 + s[10] * v4 + s[11] * v5) +
    v2 * (s[15] * v3 + s[16] * v4 + s[17] * v5) +
    v3 * (s[22] * v4 + s[23] * v5) +
    v4 * (s[29] * v5)
  diag + 2.0 * off
}

///|
/// Evaluates directional compliance `1/E(n) = sum_{i,j,k,l} n_i n_j n_k n_l S_{ijkl} = v(n)^T S v(n)`
/// in GPa^-1 for unit vector `n` using exact compact symmetric Voigt contraction with
/// zero heap allocations.
fn directional_inv_young_from_compliance(
  s : FixedArray[Double],
  n : @crystal.Vec3,
) -> Double {
  directional_inv_young_xyz(s, n.x, n.y, n.z)
}

///|
/// Computes the directional single-crystal Young's modulus `E(n)` in GPa along `dir`:
/// `1 / E(n) = sum_{i,j,k,l} n_i n_j n_k n_l S_{ijkl}`.
pub fn ElasticTensor::directional_young_gpa(
  self : ElasticTensor,
  dir : @crystal.Vec3,
) -> Double raise MechanicsError {
  let n = normalize_dir(dir)
  let s = self.compliance()
  let inv_e = directional_inv_young_from_compliance(s, n)
  if !is_finite(inv_e) || inv_e <= 1.0e-18 {
    raise MechanicallyUnstable(
      "directional compliance is non-positive along requested direction",
    )
  }
  1.0 / inv_e
}

///|
/// Computes the exact directional single-crystal shear modulus `G(n, m)` in GPa for
/// mutually orthogonal shear plane normal `dir_n` and shear direction `dir_m`:
/// `1 / G(n, m) = 4 * sum_{i,j,k,l} n_i m_j n_k m_l S_{ijkl}`.
///
/// Raises `InvalidParameter` if either direction is zero/non-finite or if `dir_n` and `dir_m`
/// are not perpendicular (`|n_hat . m_hat| > 1e-6`).
pub fn ElasticTensor::directional_shear_gpa(
  self : ElasticTensor,
  dir_n : @crystal.Vec3,
  dir_m : @crystal.Vec3,
) -> Double raise MechanicsError {
  let n = normalize_dir(dir_n)
  let m = normalize_dir(dir_m)
  if n.dot(m).abs() > 1.0e-6 {
    raise InvalidParameter(
      "directional_shear_gpa requires orthogonal directions dir_n and dir_m",
    )
  }
  let s = self.compliance()
  let nv : FixedArray[Double] = [n.x, n.y, n.z]
  let mv : FixedArray[Double] = [m.x, m.y, m.z]
  let mut inv_g = 0.0
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let (vi, wi) = voigt_index_and_weight(i, j)
      let nm_ij = nv[i] * mv[j]
      for k = 0; k < 3; k = k + 1 {
        for l = 0; l < 3; l = l + 1 {
          let (vj, wj) = voigt_index_and_weight(k, l)
          let s_ijkl = s[vi * 6 + vj] / (wi * wj)
          inv_g += nm_ij * nv[k] * mv[l] * s_ijkl
        }
      }
    }
  }
  inv_g = 4.0 * inv_g
  if !is_finite(inv_g) || inv_g <= 1.0e-18 {
    raise MechanicallyUnstable(
      "directional shear compliance is non-positive for requested (n, m)",
    )
  }
  1.0 / inv_g
}

///|
/// Evaluates `f(n) = sum_{i,j,k,l} S_{ijkl} n_i n_j n_k n_l = v(n)^T S v(n)` and its exact
/// Euclidean gradient `grad_p = 2 * sum_I (S v)_I * (dv_I / dn_p)` with zero heap allocations.
fn directional_inv_young_val_and_grad(
  s : FixedArray[Double],
  n : @crystal.Vec3,
) -> (Double, @crystal.Vec3) {
  let x = n.x
  let y = n.y
  let z = n.z
  let v0 = x * x
  let v1 = y * y
  let v2 = z * z
  let v3 = y * z
  let v4 = x * z
  let v5 = x * y
  let u0 = s[0] * v0 + s[1] * v1 + s[2] * v2 + s[3] * v3 + s[4] * v4 + s[5] * v5
  let u1 = s[1] * v0 +
    s[7] * v1 +
    s[8] * v2 +
    s[9] * v3 +
    s[10] * v4 +
    s[11] * v5
  let u2 = s[2] * v0 +
    s[8] * v1 +
    s[14] * v2 +
    s[15] * v3 +
    s[16] * v4 +
    s[17] * v5
  let u3 = s[3] * v0 +
    s[9] * v1 +
    s[15] * v2 +
    s[21] * v3 +
    s[22] * v4 +
    s[23] * v5
  let u4 = s[4] * v0 +
    s[10] * v1 +
    s[16] * v2 +
    s[22] * v3 +
    s[28] * v4 +
    s[29] * v5
  let u5 = s[5] * v0 +
    s[11] * v1 +
    s[17] * v2 +
    s[23] * v3 +
    s[29] * v4 +
    s[35] * v5
  let val = v0 * u0 + v1 * u1 + v2 * u2 + v3 * u3 + v4 * u4 + v5 * u5
  let gx = 2.0 * (2.0 * x * u0 + z * u4 + y * u5)
  let gy = 2.0 * (2.0 * y * u1 + z * u3 + x * u5)
  let gz = 2.0 * (2.0 * z * u2 + y * u3 + x * u4)
  (val, @crystal.Vec3::new(gx, gy, gz))
}

///|
/// Evaluates the exact 3x3 Euclidean Hessian of `f(n) = sum S_{ijkl} n_i n_j n_k n_l`:
/// `H_{pq}(n) = 4 * sum_{k,l} (S_{pqkl} + 2 * S_{pkql}) n_k n_l`.
fn directional_inv_young_hessian(
  s : FixedArray[Double],
  n : @crystal.Vec3,
) -> FixedArray[Double] {
  let nv : FixedArray[Double] = [n.x, n.y, n.z]
  let h = FixedArray::make(9, 0.0)
  for p = 0; p < 3; p = p + 1 {
    for q = p; q < 3; q = q + 1 {
      let (vpq, wpq) = voigt_index_and_weight(p, q)
      let mut hpq = 0.0
      for k = 0; k < 3; k = k + 1 {
        let (vpk, wpk) = voigt_index_and_weight(p, k)
        for l = 0; l < 3; l = l + 1 {
          let (vkl, wkl) = voigt_index_and_weight(k, l)
          let (vql, wql) = voigt_index_and_weight(q, l)
          let s_pqkl = s[vpq * 6 + vkl] / (wpq * wkl)
          let s_pkql = s[vpk * 6 + vql] / (wpk * wql)
          hpq += (s_pqkl + 2.0 * s_pkql) * nv[k] * nv[l]
        }
      }
      let val = 4.0 * hpq
      h[p * 3 + q] = val
      h[q * 3 + p] = val
    }
  }
  h
}

///|
/// Builds an orthonormal tangent basis `(e1, e2)` perpendicular to unit vector `n`.
fn sphere_tangent_basis(n : @crystal.Vec3) -> (@crystal.Vec3, @crystal.Vec3) {
  let helper = if n.x.abs() < 0.9 {
    @crystal.Vec3::new(1.0, 0.0, 0.0)
  } else {
    @crystal.Vec3::new(0.0, 1.0, 0.0)
  }
  let e1_raw = helper - n.scale(helper.dot(n))
  let e1 = e1_raw.scale(1.0 / e1_raw.norm())
  let e2_raw = @crystal.Vec3::new(
    n.y * e1.z - n.z * e1.y,
    n.z * e1.x - n.x * e1.z,
    n.x * e1.y - n.y * e1.x,
  )
  let e2 = e2_raw.scale(1.0 / e2_raw.norm())
  (e1, e2)
}

///|
/// Refines a candidate unit direction `seed` on the unit sphere to locate a
/// local extremum of `E(n)` (`find_max_e = true` maximizes `E`, `false`
/// minimizes `E`) using 2D tangent-plane Nelder-Mead simplex optimization
/// followed by exact damped Riemannian Newton polishing to `< 1e-12` rad.
fn refine_young_extremum_on_sphere(
  s : FixedArray[Double],
  seed : @crystal.Vec3,
  find_max_e : Bool,
  init_step : Double,
) -> (Double, @crystal.Vec3) {
  let n0 = seed.scale(1.0 / seed.norm())
  let (e1, e2) = sphere_tangent_basis(n0)

  let retract = fn(u : Double, v : Double) -> @crystal.Vec3 {
    let rx = n0.x + u * e1.x + v * e2.x
    let ry = n0.y + u * e1.y + v * e2.y
    let rz = n0.z + u * e1.z + v * e2.z
    let inv_norm = 1.0 / (rx * rx + ry * ry + rz * rz).sqrt()
    @crystal.Vec3::new(rx * inv_norm, ry * inv_norm, rz * inv_norm)
  }
  let eval_obj = fn(u : Double, v : Double) -> Double {
    let rx = n0.x + u * e1.x + v * e2.x
    let ry = n0.y + u * e1.y + v * e2.y
    let rz = n0.z + u * e1.z + v * e2.z
    let inv_norm = 1.0 / (rx * rx + ry * ry + rz * rz).sqrt()
    let inv_e = directional_inv_young_xyz(
      s,
      rx * inv_norm,
      ry * inv_norm,
      rz * inv_norm,
    )
    if !is_finite(inv_e) || inv_e <= 1.0e-18 {
      1.0e300
    } else if find_max_e {
      inv_e
    } else {
      -inv_e
    }
  }

  let su = FixedArray::make(3, 0.0)
  let sv = FixedArray::make(3, 0.0)
  let sf = FixedArray::make(3, 0.0)
  su[0] = 0.0
  sv[0] = 0.0
  su[1] = init_step
  sv[1] = 0.0
  su[2] = 0.5 * init_step
  sv[2] = 0.8660254037844386 * init_step
  for k = 0; k < 3; k = k + 1 {
    sf[k] = eval_obj(su[k], sv[k])
  }

  let swap = fn(i : Int32, j : Int32) {
    let tu = su[i]
    su[i] = su[j]
    su[j] = tu
    let tv = sv[i]
    sv[i] = sv[j]
    sv[j] = tv
    let tf = sf[i]
    sf[i] = sf[j]
    sf[j] = tf
  }

  for _iter = 0; _iter < 200; _iter = _iter + 1 {
    if sf[1] < sf[0] {
      swap(0, 1)
    }
    if sf[2] < sf[1] {
      swap(1, 2)
    }
    if sf[1] < sf[0] {
      swap(0, 1)
    }
    let d01 = (su[1] - su[0]) * (su[1] - su[0]) +
      (sv[1] - sv[0]) * (sv[1] - sv[0])
    let d02 = (su[2] - su[0]) * (su[2] - su[0]) +
      (sv[2] - sv[0]) * (sv[2] - sv[0])
    if d01 <= 1.0e-18 && d02 <= 1.0e-18 {
      break
    }

    let cu = 0.5 * (su[0] + su[1])
    let cv = 0.5 * (sv[0] + sv[1])
    let ru = cu + (cu - su[2])
    let rv = cv + (cv - sv[2])
    let fr = eval_obj(ru, rv)

    if fr < sf[0] {
      let eu = cu + 2.0 * (ru - cu)
      let ev = cv + 2.0 * (rv - cv)
      let fe = eval_obj(eu, ev)
      if fe < fr {
        su[2] = eu
        sv[2] = ev
        sf[2] = fe
      } else {
        su[2] = ru
        sv[2] = rv
        sf[2] = fr
      }
    } else if fr < sf[1] {
      su[2] = ru
      sv[2] = rv
      sf[2] = fr
    } else {
      let (ku, kv) = if fr < sf[2] {
        (cu + 0.5 * (ru - cu), cv + 0.5 * (rv - cv))
      } else {
        (cu + 0.5 * (su[2] - cu), cv + 0.5 * (sv[2] - cv))
      }
      let fk = eval_obj(ku, kv)
      let cmp = if fr < sf[2] { fr } else { sf[2] }
      if fk < cmp {
        su[2] = ku
        sv[2] = kv
        sf[2] = fk
      } else {
        su[1] = su[0] + 0.5 * (su[1] - su[0])
        sv[1] = sv[0] + 0.5 * (sv[1] - sv[0])
        sf[1] = eval_obj(su[1], sv[1])
        su[2] = su[0] + 0.5 * (su[2] - su[0])
        sv[2] = sv[0] + 0.5 * (sv[2] - sv[0])
        sf[2] = eval_obj(su[2], sv[2])
      }
    }
  }

  if sf[1] < sf[0] {
    swap(0, 1)
  }
  if sf[2] < sf[1] {
    swap(1, 2)
  }
  if sf[1] < sf[0] {
    swap(0, 1)
  }

  // Exact Riemannian Newton polishing on S^2 (gradient is O(Delta theta), achieving ~1e-14 rad)
  let mut cur_dir = retract(su[0], sv[0])
  let sign = if find_max_e { 1.0 } else { -1.0 }
  for _ni = 0; _ni < 15; _ni = _ni + 1 {
    let (f_val, grad_euc) = directional_inv_young_val_and_grad(s, cur_dir)
    if !is_finite(f_val) || f_val <= 1.0e-18 {
      break
    }
    let (t1, t2) = sphere_tangent_basis(cur_dir)
    let g1 = sign * grad_euc.dot(t1)
    let g2 = sign * grad_euc.dot(t2)
    let g_norm = (g1 * g1 + g2 * g2).sqrt()
    if g_norm <= 1.0e-15 * f_val {
      break
    }
    let h_euc = directional_inv_young_hessian(s, cur_dir)
    let shift = 4.0 * f_val
    let mat_vec = fn(v : @crystal.Vec3) -> @crystal.Vec3 {
      let mx = (h_euc[0] - shift) * v.x + h_euc[1] * v.y + h_euc[2] * v.z
      let my = h_euc[3] * v.x + (h_euc[4] - shift) * v.y + h_euc[5] * v.z
      let mz = h_euc[6] * v.x + h_euc[7] * v.y + (h_euc[8] - shift) * v.z
      @crystal.Vec3::new(sign * mx, sign * my, sign * mz)
    }
    let mt1 = mat_vec(t1)
    let mt2 = mat_vec(t2)
    let h11 = t1.dot(mt1)
    let h12 = t1.dot(mt2)
    let h22 = t2.dot(mt2)
    let trace = h11 + h22
    if trace <= 1.0e-14 * f_val {
      break
    }
    let det_raw = h11 * h22 - h12 * h12
    if h11 < -1.0e-10 * trace ||
      h22 < -1.0e-10 * trace ||
      det_raw < -1.0e-10 * trace * trace {
      break
    }
    // Small regularization cleanly handles cylindrical / rank-1 valleys (e.g. hexagonal)
    let reg = 1.0e-13 * trace
    let a11 = h11 + reg
    let a22 = h22 + reg
    let det = a11 * a22 - h12 * h12
    if det <= 1.0e-30 * trace * trace {
      break
    }
    let du = -(a22 * g1 - h12 * g2) / det
    let dv = -(-h12 * g1 + a11 * g2) / det
    let step_norm = (du * du + dv * dv).sqrt()
    if !is_finite(step_norm) || step_norm <= 1.0e-15 || step_norm > 0.25 {
      break
    }
    let next_raw = cur_dir + t1.scale(du) + t2.scale(dv)
    let next_dir = next_raw.scale(1.0 / next_raw.norm())
    let (next_f, next_g) = directional_inv_young_val_and_grad(s, next_dir)
    if !is_finite(next_f) || next_f <= 1.0e-18 {
      break
    }
    let (nt1, nt2) = sphere_tangent_basis(next_dir)
    let ng1 = next_g.dot(nt1)
    let ng2 = next_g.dot(nt2)
    let next_g_norm = (ng1 * ng1 + ng2 * ng2).sqrt()
    if next_g_norm < g_norm && sign * next_f <= sign * f_val + 1.0e-13 * f_val {
      cur_dir = next_dir
    } else {
      break
    }
  }

  let best_inv_e = directional_inv_young_from_compliance(s, cur_dir)
  if !is_finite(best_inv_e) || best_inv_e <= 1.0e-18 {
    let seed_inv = directional_inv_young_from_compliance(s, n0)
    (1.0 / seed_inv, n0)
  } else {
    (1.0 / best_inv_e, cur_dir)
  }
}

///|
/// Finds global minimum and maximum single-crystal Young's modulus `E(n)` (GPa) over
/// the unit sphere by evaluating exact crystallographic high-symmetry axes (`[100]`, `[010]`,
/// `[001]`, `[110]`, `[101]`, `[011]`, `[111]` and signed variants) together with `n_samples`
/// Fibonacci hemisphere points (exploiting inversion symmetry `E(-n) = E(n)`), followed by
/// 2D tangent-plane Nelder-Mead local refinement of the top min/max candidates to `< 1e-8` rad.
pub fn ElasticTensor::young_extrema_gpa(
  self : ElasticTensor,
  n_samples~ : Int32 = 1000,
) -> YoungExtrema raise MechanicsError {
  if n_samples < 1 {
    raise InvalidParameter("n_samples must be at least 1")
  }
  let s = self.compliance()
  let evals : Array[(Double, @crystal.Vec3)] = Array(capacity=13 + n_samples)
  let eval_push = fn(x : Double, y : Double, z : Double) raise MechanicsError {
    let inv_e = directional_inv_young_xyz(s, x, y, z)
    if !is_finite(inv_e) || inv_e <= 1.0e-18 {
      raise MechanicallyUnstable(
        "directional compliance is non-positive during Young's modulus extrema search",
      )
    }
    evals.push((1.0 / inv_e, @crystal.Vec3::new(x, y, z)))
  }
  let inv_s2 = 1.0 / 2.0.sqrt()
  let inv_s3 = 1.0 / 3.0.sqrt()
  // Exact high-symmetry crystallographic axes (including signed variants for low-symmetry crystals)
  eval_push(1.0, 0.0, 0.0)
  eval_push(0.0, 1.0, 0.0)
  eval_push(0.0, 0.0, 1.0)
  eval_push(inv_s2, inv_s2, 0.0)
  eval_push(inv_s2, -inv_s2, 0.0)
  eval_push(inv_s2, 0.0, inv_s2)
  eval_push(inv_s2, 0.0, -inv_s2)
  eval_push(0.0, inv_s2, inv_s2)
  eval_push(0.0, inv_s2, -inv_s2)
  eval_push(inv_s3, inv_s3, inv_s3)
  eval_push(inv_s3, inv_s3, -inv_s3)
  eval_push(inv_s3, -inv_s3, inv_s3)
  eval_push(-inv_s3, inv_s3, inv_s3)
  // Uniform Fibonacci hemisphere sampling (E(-n) == E(n))
  let golden_angle = @math.PI * (3.0 - 5.0.sqrt())
  let nf = n_samples.to_double()
  for k = 0; k < n_samples; k = k + 1 {
    let z = (k.to_double() + 0.5) / nf
    let r2 = 1.0 - z * z
    let r = if r2 > 0.0 { r2.sqrt() } else { 0.0 }
    let phi = golden_angle * k.to_double()
    eval_push(r * @math.cos(phi), r * @math.sin(phi), z)
  }
  evals.sort_by(fn(a, b) { a.0.compare(b.0) })

  let n_evals = evals.length()
  let mut e_min_gpa = evals[0].0
  let mut dir_min = evals[0].1
  let mut e_max_gpa = evals[n_evals - 1].0
  let mut dir_max = evals[n_evals - 1].1

  // Select up to 4 angularly distinct candidates (> 15 deg apart modulo inversion)
  // for both minimum and maximum and refine each on the unit sphere tangent plane.
  let cos_sep = 0.9659258262890683 // cos(15 deg)
  let min_cands : Array[@crystal.Vec3] = []
  for i = 0; i < n_evals && min_cands.length() < 4; i = i + 1 {
    let d = evals[i].1
    let mut distinct = true
    for prev in min_cands {
      if d.dot(prev).abs() > cos_sep {
        distinct = false
        break
      }
    }
    if distinct {
      min_cands.push(d)
    }
  }
  let max_cands : Array[@crystal.Vec3] = []
  for i = n_evals - 1; i >= 0 && max_cands.length() < 4; i = i - 1 {
    let d = evals[i].1
    let mut distinct = true
    for prev in max_cands {
      if d.dot(prev).abs() > cos_sep {
        distinct = false
        break
      }
    }
    if distinct {
      max_cands.push(d)
    }
  }

  let init_step = (2.5 / nf.sqrt()).max(0.05).min(0.35)
  for cand in min_cands {
    let (e_ref, d_ref) = refine_young_extremum_on_sphere(
      s, cand, false, init_step,
    )
    if e_ref < e_min_gpa {
      e_min_gpa = e_ref
      dir_min = d_ref
    }
  }
  for cand in max_cands {
    let (e_ref, d_ref) = refine_young_extremum_on_sphere(
      s, cand, true, init_step,
    )
    if e_ref > e_max_gpa {
      e_max_gpa = e_ref
      dir_max = d_ref
    }
  }

  {
    e_min_gpa,
    dir_min,
    e_max_gpa,
    dir_max,
    anisotropy_ratio: e_max_gpa / e_min_gpa,
  }
}

///|
/// Computes the directional linear compressibility `beta(n) = sum_{i,j,k} S_{ijkk} n_i n_j`
/// in TPa^-1 along `dir`.
pub fn ElasticTensor::directional_compressibility_tpa1(
  self : ElasticTensor,
  dir : @crystal.Vec3,
) -> Double raise MechanicsError {
  let n = normalize_dir(dir)
  let s = self.compliance()
  let nv : FixedArray[Double] = [n.x, n.y, n.z]
  let mut beta_gpa1 = 0.0
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      let (vi, wi) = voigt_index_and_weight(i, j)
      let s_ijkk = (s[vi * 6 + 0] + s[vi * 6 + 1] + s[vi * 6 + 2]) / wi
      beta_gpa1 += nv[i] * nv[j] * s_ijkk
    }
  }
  // 1 GPa^-1 = 1000 TPa^-1
  beta_gpa1 * 1000.0
}

///|
/// Computes a 2D polar slice of directional Young's modulus `E(theta)` (GPa) in the plane
/// spanned by `(plane_u, plane_v)` (Gram-Schmidt orthonormalized).
/// Returns `(angles_deg, young_gpa)` of length `n_angles` spanning `[0, 360)` degrees.
pub fn ElasticTensor::young_polar_slice(
  self : ElasticTensor,
  plane_u : @crystal.Vec3,
  plane_v : @crystal.Vec3,
  n_angles~ : Int32 = 180,
) -> (Array[Double], Array[Double]) raise MechanicsError {
  if n_angles < 2 {
    raise InvalidParameter("n_angles must be at least 2")
  }
  let e1 = normalize_dir(plane_u)
  if !is_finite(plane_v.x) || !is_finite(plane_v.y) || !is_finite(plane_v.z) {
    raise InvalidParameter("plane_v must have finite components")
  }
  let v_perp = plane_v - e1.scale(plane_v.dot(e1))
  let v_norm = v_perp.norm()
  if v_norm <= 1.0e-12 {
    raise InvalidParameter("plane_u and plane_v must be linearly independent")
  }
  let e2 = v_perp.scale(1.0 / v_norm)
  let s = self.compliance()
  let angles_deg : Array[Double] = []
  let young_gpa : Array[Double] = []
  let step = 360.0 / n_angles.to_double()
  for idx = 0; idx < n_angles; idx = idx + 1 {
    let deg = step * idx.to_double()
    let rad = deg * DEG_TO_RAD
    let n = e1.scale(@math.cos(rad)) + e2.scale(@math.sin(rad))
    let inv_e = directional_inv_young_from_compliance(s, n)
    if !is_finite(inv_e) || inv_e <= 1.0e-18 {
      raise MechanicallyUnstable(
        "directional compliance is non-positive at angle \{deg} deg",
      )
    }
    angles_deg.push(deg)
    young_gpa.push(1.0 / inv_e)
  }
  (angles_deg, young_gpa)
}
