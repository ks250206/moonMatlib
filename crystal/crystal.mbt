///|
/// Errors raised by crystallographic, symmetry, structure, and CIF operations.
#derive(Eq, Debug)
pub(all) suberror CrystalError {
  InvalidLattice(String)
  InvalidSymOp(String)
  InvalidHallSymbol(String)
  UnknownSpaceGroup(String)
  InvalidElement(String)
  InvalidStructure(String)
  InvalidCif(String)
}

///|
/// Seven crystal systems in 3D crystallography.
#derive(Eq, Debug)
pub(all) enum CrystalSystem {
  Triclinic
  Monoclinic
  Orthorhombic
  Tetragonal
  Trigonal
  Hexagonal
  Cubic
}

///|
/// Bravais lattice centering types.
#derive(Eq, Debug)
pub(all) enum Centering {
  Primitive // P
  AFace // A
  BFace // B
  CFace // C
  Body // I
  Face // F
  Rhombohedral // R (obverse hexagonal setting)
}

///|
/// 3D vector used for fractional coordinates, Cartesian positions, and reciprocal vectors.
#derive(Eq, Debug)
pub(all) struct Vec3 {
  x : Double
  y : Double
  z : Double
}

///|
pub fn Vec3::new(x : Double, y : Double, z : Double) -> Vec3 {
  { x, y, z, }
}

///|
pub fn Vec3::zero() -> Vec3 {
  { x: 0.0, y: 0.0, z: 0.0, }
}

///|
pub impl Add for Vec3 with fn add(self, other) {
  { x: self.x + other.x, y: self.y + other.y, z: self.z + other.z, }
}

///|
pub impl Sub for Vec3 with fn sub(self, other) {
  { x: self.x - other.x, y: self.y - other.y, z: self.z - other.z, }
}

///|
pub impl Neg for Vec3 with fn neg(self) {
  { x: -self.x, y: -self.y, z: -self.z, }
}

///|
pub fn Vec3::scale(self : Vec3, s : Double) -> Vec3 {
  { x: self.x * s, y: self.y * s, z: self.z * s, }
}

///|
pub fn Vec3::dot(self : Vec3, other : Vec3) -> Double {
  self.x * other.x + self.y * other.y + self.z * other.z
}

///|
pub fn Vec3::cross(self : Vec3, other : Vec3) -> Vec3 {
  {
    x: self.y * other.z - self.z * other.y,
    y: self.z * other.x - self.x * other.z,
    z: self.x * other.y - self.y * other.x,
  }
}

///|
pub fn Vec3::norm_sq(self : Vec3) -> Double {
  self.dot(self)
}

///|
pub fn Vec3::norm(self : Vec3) -> Double {
  self.norm_sq().sqrt()
}

///|
/// Wraps each component into the canonical unit interval `[0, 1)`.
pub fn Vec3::wrap_unit(self : Vec3) -> Vec3 {
  {
    x: wrap_unit_scalar(self.x),
    y: wrap_unit_scalar(self.y),
    z: wrap_unit_scalar(self.z),
  }
}

///|
fn wrap_unit_scalar(v : Double) -> Double {
  let w = v - v.floor()
  if w >= 1.0 - 1.0e-12 || w.abs() < 1.0e-12 {
    0.0
  } else {
    w
  }
}

///|
fn wrap_half_scalar(v : Double) -> Double {
  let mut w = v - v.floor()
  if w >= 0.5 {
    w -= 1.0
  }
  w
}
