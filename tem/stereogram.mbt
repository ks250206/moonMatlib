///|
/// Crystallographic stereographic projection and Wulff net generator supporting all 7
/// crystal systems (cubic to triclinic), plane normals `(hkl)`, direct lattice directions `[uvw]`,
/// and exact interplanar / inter-directional angles.

///|
const TEM_RAD_TO_DEG : Double = 57.29577951308232

///|
const TEM_DEG_TO_RAD : Double = 0.017453292519943295

///|
/// Whether a stereographic pole represents a plane normal `(hkl)` or a direct direction `[uvw]`.
#derive(Eq, Debug)
pub(all) enum PoleKind {
  PlaneNormal
  Direction
}

///|
/// A single projected pole on the unit stereographic disk (`x^2 + y^2 <= 1`).
#derive(Debug)
pub struct StereogramPole {
  h : Int32
  k : Int32
  l : Int32
  kind : PoleKind
  label : String
  /// Stereographic x-coordinate in `[-1, 1]`.
  x : Double
  /// Stereographic y-coordinate in `[-1, 1]`.
  y : Double
  /// Polar angle from the center viewing pole (degrees, `0..90`).
  polar_angle_deg : Double
}

///|
/// Complete stereographic projection dataset.
#derive(Debug)
pub struct Stereogram {
  center_label : String
  center_kind : PoleKind
  poles : Array[StereogramPole]
}

///|
/// Exact interplanar angle (degrees, `0..180`) between crystallographic planes `(h1, k1, l1)`
/// and `(h2, k2, l2)` for any crystal system.
pub fn interplanar_angle_deg(
  lattice : @crystal.Lattice,
  h1 : Int32,
  k1 : Int32,
  l1 : Int32,
  h2 : Int32,
  k2 : Int32,
  l2 : Int32,
) -> Double raise TemError {
  let g1 = reciprocal_vector_cart(lattice, h1, k1, l1)
  let g2 = reciprocal_vector_cart(lattice, h2, k2, l2)
  let n1 = g1.norm()
  let n2 = g2.norm()
  if n1 < 1.0e-12 || n2 < 1.0e-12 {
    raise InvalidParameter("Miller index cannot be (0 0 0)")
  }
  let mut c = g1.dot(g2) / (n1 * n2)
  if c > 1.0 {
    c = 1.0
  } else if c < -1.0 {
    c = -1.0
  }
  @math.acos(c) * TEM_RAD_TO_DEG
}

///|
/// Exact angle (degrees, `0..180`) between direct-lattice directions `[u1 v1 w1]` and `[u2 v2 w2]`.
pub fn interdirectional_angle_deg(
  lattice : @crystal.Lattice,
  u1 : Int32,
  v1 : Int32,
  w1 : Int32,
  u2 : Int32,
  v2 : Int32,
  w2 : Int32,
) -> Double raise TemError {
  let r1 = lattice.frac_to_cart(
    @crystal.Vec3::new(u1.to_double(), v1.to_double(), w1.to_double()),
  )
  let r2 = lattice.frac_to_cart(
    @crystal.Vec3::new(u2.to_double(), v2.to_double(), w2.to_double()),
  )
  let n1 = r1.norm()
  let n2 = r2.norm()
  if n1 < 1.0e-12 || n2 < 1.0e-12 {
    raise InvalidParameter("direction index cannot be [0 0 0]")
  }
  let mut c = r1.dot(r2) / (n1 * n2)
  if c > 1.0 {
    c = 1.0
  } else if c < -1.0 {
    c = -1.0
  }
  @math.acos(c) * TEM_RAD_TO_DEG
}

///|
fn stereo_gcd(a : Int32, b : Int32) -> Int32 {
  let mut x = if a < 0 { -a } else { a }
  let mut y = if b < 0 { -b } else { b }
  while y != 0 {
    let t = x % y
    x = y
    y = t
  }
  x
}

///|
fn format_miller_index(v : Int32) -> String {
  if v < 0 {
    "-\{-v}"
  } else {
    v.to_string()
  }
}

///|
fn format_pole_label(
  h : Int32,
  k : Int32,
  l : Int32,
  kind : PoleKind,
) -> String {
  let sh = format_miller_index(h)
  let sk = format_miller_index(k)
  let sl = format_miller_index(l)
  let sep = if h < 0 || k < 0 || l < 0 || h >= 10 || k >= 10 || l >= 10 {
    " "
  } else {
    ""
  }
  match kind {
    PlaneNormal => "(\{sh}\{sep}\{sk}\{sep}\{sl})"
    Direction => "[\{sh}\{sep}\{sk}\{sep}\{sl}]"
  }
}

///|
/// Computes a stereographic projection of all primitive crystallographic planes `(hkl)` or
/// directions `[uvw]` with `|h|,|k|,|l| <= max_index` onto the upper hemisphere centered at
/// `center = (c0, c1, c2)`.
pub fn stereographic_projection(
  lattice : @crystal.Lattice,
  center : (Int32, Int32, Int32),
  center_kind~ : PoleKind = Direction,
  pole_kind~ : PoleKind = PlaneNormal,
  max_index~ : Int32 = 2,
  north_ref~ : (Int32, Int32, Int32)? = None,
) -> Stereogram raise TemError {
  let (c0, c1, c2) = center
  if c0 == 0 && c1 == 0 && c2 == 0 {
    raise InvalidParameter("center pole cannot be (0, 0, 0)")
  }
  let center_vec = match center_kind {
    PlaneNormal => reciprocal_vector_cart(lattice, c0, c1, c2)
    Direction =>
      lattice.frac_to_cart(
        @crystal.Vec3::new(c0.to_double(), c1.to_double(), c2.to_double()),
      )
  }
  let ez = match vec3_normalize(center_vec) {
    Some(v) => v
    None => raise InvalidParameter("degenerate center pole vector")
  }
  // North (+y) reference vector on the projection disk
  let north_seed = match north_ref {
    Some((n0, n1, n2)) =>
      match center_kind {
        PlaneNormal => reciprocal_vector_cart(lattice, n0, n1, n2)
        Direction =>
          lattice.frac_to_cart(
            @crystal.Vec3::new(n0.to_double(), n1.to_double(), n2.to_double()),
          )
      }
    None => {
      // Default north: try c* (001) or b* (010)
      let c_star = reciprocal_vector_cart(lattice, 0, 0, 1)
      let proj_c = c_star - ez.scale(c_star.dot(ez))
      if proj_c.norm() > 1.0e-6 {
        proj_c
      } else {
        let b_star = reciprocal_vector_cart(lattice, 0, 1, 0)
        b_star - ez.scale(b_star.dot(ez))
      }
    }
  }
  let ey = match vec3_normalize(north_seed - ez.scale(north_seed.dot(ez))) {
    Some(v) => v
    None => {
      let alt = @crystal.Vec3::new(1.0, 0.0, 0.0)
      vec3_normalize(alt - ez.scale(alt.dot(ez))).unwrap()
    }
  }
  // Right-handed: ex = ey x ez
  let ex = vec3_normalize(ey.cross(ez)).unwrap()

  let poles : Array[StereogramPole] = []
  for h = -max_index; h <= max_index; h = h + 1 {
    for k = -max_index; k <= max_index; k = k + 1 {
      for l = -max_index; l <= max_index; l = l + 1 {
        if h == 0 && k == 0 && l == 0 {
          continue
        }
        // Keep only primitive indices gcd(|h|, |k|, |l|) == 1
        let g = stereo_gcd(stereo_gcd(h, k), l)
        if g != 1 {
          continue
        }
        let raw_v = match pole_kind {
          PlaneNormal => reciprocal_vector_cart(lattice, h, k, l)
          Direction =>
            lattice.frac_to_cart(
              @crystal.Vec3::new(h.to_double(), k.to_double(), l.to_double()),
            )
        }
        let v_hat = match vec3_normalize(raw_v) {
          Some(vh) => vh
          None => continue
        }
        let vz = v_hat.dot(ez)
        if vz < -1.0e-7 {
          continue
        }
        let vz_clamped = if vz < 0.0 {
          0.0
        } else if vz > 1.0 {
          1.0
        } else {
          vz
        }
        let denom = 1.0 + vz_clamped
        let px = v_hat.dot(ex) / denom
        let py = v_hat.dot(ey) / denom
        let polar_deg = @math.acos(vz_clamped) * TEM_RAD_TO_DEG
        poles.push({
          h,
          k,
          l,
          kind: pole_kind,
          label: format_pole_label(h, k, l, pole_kind),
          x: px,
          y: py,
          polar_angle_deg: polar_deg,
        })
      }
    }
  }
  {
    center_label: format_pole_label(c0, c1, c2, center_kind),
    center_kind,
    poles,
  }
}

///|
/// Generates Wulff net great-circle meridians and small-circle parallels (as polylines of `(x, y)`
/// on the unit disk `x^2 + y^2 <= 1`) with angular spacing `step_deg` (default 15 degrees).
pub fn wulff_net_curves(
  step_deg~ : Double = 15.0,
  samples~ : Int32 = 60,
) -> Array[Array[(Double, Double)]] {
  let curves : Array[Array[(Double, Double)]] = []
  let step = if step_deg > 1.0 { step_deg } else { 15.0 }
  let n_s = if samples >= 12 { samples } else { 40 }
  // Meridians (great circles through North (0,1) and South (0,-1) poles)
  let mut lon = -90.0 + step
  while lon < 90.0 - 0.5 {
    let lon_r = lon * TEM_DEG_TO_RAD
    let sl = @math.sin(lon_r)
    let cl = @math.cos(lon_r)
    let pts : Array[(Double, Double)] = []
    for i = 0; i <= n_s; i = i + 1 {
      let lat_r = (-90.0 + 180.0 * i.to_double() / n_s.to_double()) *
        TEM_DEG_TO_RAD
      let vx = @math.cos(lat_r) * sl
      let vy = @math.sin(lat_r)
      let vz = @math.cos(lat_r) * cl
      let d = 1.0 + vz
      if d > 1.0e-6 {
        pts.push((vx / d, vy / d))
      }
    }
    curves.push(pts)
    lon += step
  }
  // Parallels (small circles of constant latitude)
  let mut lat = -90.0 + step
  while lat < 90.0 - 0.5 {
    let lat_r = lat * TEM_DEG_TO_RAD
    let sy = @math.sin(lat_r)
    let cy = @math.cos(lat_r)
    let pts : Array[(Double, Double)] = []
    for i = 0; i <= n_s; i = i + 1 {
      let lon_r = (-90.0 + 180.0 * i.to_double() / n_s.to_double()) *
        TEM_DEG_TO_RAD
      let vx = cy * @math.sin(lon_r)
      let vy = sy
      let vz = cy * @math.cos(lon_r)
      let d = 1.0 + vz
      if d > 1.0e-6 {
        pts.push((vx / d, vy / d))
      }
    }
    curves.push(pts)
    lat += step
  }
  curves
}
