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
/// Re-exported from `ks250206/moonScienceCore/vector`.
pub using @vector {type Vec3}

///|
/// Wraps each component into the canonical unit interval `[0, 1)`.
pub fn wrap_unit(v : Vec3) -> Vec3 {
  Vec3::new(wrap_unit_scalar(v.x), wrap_unit_scalar(v.y), wrap_unit_scalar(v.z))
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
