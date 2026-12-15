///|
/// VESTA-style publication-quality 3D->2D vector crystal structure renderer.
/// Produces clean SVG compatible with all `moonMatlib/plot` vector & raster exporters
/// (SVG, PDF 1.4, EPS 3.0, PNG, TIFF, JPEG, BMP) and multi-panel figure composition.
///
/// Features:
/// - Orthographic camera along arbitrary crystallographic `[u v w]` or Euler `(azim, elev)` angles
/// - Unit cell wireframe (dashed back edges, crisp solid front edges)
/// - Exact 3D convex-hull coordination polyhedra (TiO6, AlO6, SiO4, etc.) with directional Lambertian shading
/// - Concentric specular-shaded 3D spheres with CPK/VESTA scientific element colors & radii
/// - Two-tone split bonds and optional ORTEP-style 50% probability ADP thermal ellipsoid rings
/// - Crystallographic `(a, b, c)` orientation triad and compact element legend

///|
/// Coordination polyhedron specification (e.g. Ti centered with O ligands within 2.2 A).
#derive(Debug)
pub struct PolyhedronSpec {
  center_element : String
  ligand_element : String
  max_bond_length : Double
  /// Base hex color (e.g. `"#3C8DBC"`). Empty string auto-uses center element color.
  color : String
  opacity : Double
}

///|
pub fn PolyhedronSpec::new(
  center_element : String,
  ligand_element : String,
  max_bond_length : Double,
  color~ : String = "",
  opacity~ : Double = 0.56,
) -> PolyhedronSpec {
  { center_element, ligand_element, max_bond_length, color, opacity, }
}

///|
/// Arbitrary fractional coordinate clipping range `[x_min, x_max] x [y_min, y_max] x [z_min, z_max]`,
/// matching VESTA's Boundary dialog (supports negative and non-integer bounds, e.g. `[-0.1, 1.1]`).
#derive(Eq, Debug)
pub struct FractionalBounds {
  x_min : Double
  x_max : Double
  y_min : Double
  y_max : Double
  z_min : Double
  z_max : Double
}

///|
pub fn FractionalBounds::new(
  x_min : Double,
  x_max : Double,
  y_min : Double,
  y_max : Double,
  z_min : Double,
  z_max : Double,
) -> FractionalBounds {
  { x_min, x_max, y_min, y_max, z_min, z_max, }
}

///|
/// Symmetric fractional bounds `[lo, hi]` along all three crystallographic axes.
pub fn FractionalBounds::uniform(lo : Double, hi : Double) -> FractionalBounds {
  { x_min: lo, x_max: hi, y_min: lo, y_max: hi, z_min: lo, z_max: hi, }
}

///|
/// Controls which cell wireframe box(es) are drawn in a supercell or bounded crystal view.
#derive(Eq, Debug)
pub(all) enum UnitCellBox {
  /// Draw only the fundamental `[0, 1] x [0, 1] x [0, 1]` unit cell (classic VESTA style inside 2x2x2 views).
  SingleUnitCell
  /// Draw only the outer supercell / fractional-bounds box.
  SupercellBox
  /// Draw the `[0, 1]^3` unit cell in solid dark lines and the outer boundary box in muted dashed lines.
  Both
  /// Do not draw any cell wireframe.
  Hidden
}

///|
/// Configuration for VESTA-style crystal structure rendering.
#derive(Debug)
pub struct CrystalPlotConfig {
  style : PlotStyle
  title : String
  /// Camera azimuth angle in degrees (rotation around z; default 22 deg for classic VESTA oblique view).
  azimuth_deg : Double
  /// Camera elevation angle in degrees (tilt above xy-plane; default 16 deg).
  elevation_deg : Double
  /// Optional crystallographic viewing direction `[u v w]` (overrides `azimuth_deg`/`elevation_deg` when set).
  view_along : (Int32, Int32, Int32)?
  /// Optional crystallographic upward direction `[u v w]` paired with `view_along`.
  up_along : (Int32, Int32, Int32)?
  /// Optional supercell expansion `(na, nb, nc)` (default `(1, 1, 1)`). Ignored when `bounds` is `Some(_)`.
  repeat : (Int32, Int32, Int32)
  /// Optional arbitrary fractional clipping range (VESTA Boundary mode, e.g. `[-0.1, 1.1]` or `[0, 2] x [0, 2] x [0, 1.5]`).
  bounds : FractionalBounds?
  /// Bond search cutoff in Angstrom (set `<= 0` to hide bonds).
  bond_cutoff : Double
  /// Only draw bonds between distinct elements (avoids O-O or metal-metal clutter in oxides).
  hetero_bonds_only : Bool
  /// Coordination polyhedra to draw around matching centers.
  polyhedra : Array[PolyhedronSpec]
  /// Atom display radius multiplier (default 0.36 for polyhedral/ball-and-stick balance).
  atom_radius_scale : Double
  show_unit_cell : Bool
  /// Which wireframe box to display when `show_unit_cell` is `true` (default `SingleUnitCell`).
  unit_cell_box : UnitCellBox
  show_axes_triad : Bool
  show_legend : Bool
  /// Draw ORTEP-style thermal ellipsoid wireframe rings for sites with `aniso_u`, oriented along
  /// the principal axes of `U_cart` and sized to `ellipsoid_probability`.
  show_ellipsoids : Bool
  /// Probability enclosed by the drawn ellipsoids (default 0.5 = the usual ORTEP 50% level,
  /// semi-axes 1.5382 * sqrt(U_i)). Atom spheres are drawn as usual, so a smaller
  /// `atom_radius_scale` keeps true-size ellipsoids visible.
  ellipsoid_probability : Double
  /// Optional custom element hex colors overriding the VESTA/CPK defaults.
  element_colors : Map[String, String]
}

///|
pub fn CrystalPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  azimuth_deg~ : Double = 22.0,
  elevation_deg~ : Double = 16.0,
  view_along~ : (Int32, Int32, Int32)? = None,
  up_along~ : (Int32, Int32, Int32)? = None,
  repeat~ : (Int32, Int32, Int32) = (1, 1, 1),
  bounds~ : FractionalBounds? = None,
  bond_cutoff~ : Double = 2.35,
  hetero_bonds_only~ : Bool = true,
  polyhedra~ : Array[PolyhedronSpec] = [],
  atom_radius_scale~ : Double = 0.36,
  show_unit_cell~ : Bool = true,
  unit_cell_box~ : UnitCellBox = SingleUnitCell,
  show_axes_triad~ : Bool = true,
  show_legend~ : Bool = true,
  show_ellipsoids~ : Bool = false,
  ellipsoid_probability~ : Double = 0.5,
) -> CrystalPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    azimuth_deg,
    elevation_deg,
    view_along,
    up_along,
    repeat,
    bounds,
    bond_cutoff,
    hetero_bonds_only,
    polyhedra,
    atom_radius_scale,
    show_unit_cell,
    unit_cell_box,
    show_axes_triad,
    show_legend,
    show_ellipsoids,
    ellipsoid_probability,
    element_colors: Map([]),
  }
}

///|
/// Scientific VESTA / Jmol / CPK element RGB colors (hex).
fn default_element_hex(sym : String) -> String {
  match sym {
    "H" => "#F0F0F0"
    "Li" => "#7CC750"
    "C" => "#4B5563"
    "N" => "#3B82F6"
    "O" => "#E03131"
    "F" => "#69DB7C"
    "Na" => "#AB5CF2"
    "Mg" => "#2FB344"
    "Al" => "#74A8D8"
    "Si" => "#D99B52"
    "P" => "#F76707"
    "S" => "#FCC419"
    "Cl" => "#2B8A3E"
    "K" => "#8F40D4"
    "Ca" => "#40C057"
    "Ti" => "#4C8EC9"
    "V" => "#868E96"
    "Cr" => "#6B86C4"
    "Mn" => "#9C7AC7"
    "Fe" => "#D96B27"
    "Co" => "#E86F9A"
    "Ni" => "#40A860"
    "Cu" => "#C87533"
    "Zn" => "#7D80B0"
    "Ga" => "#C28F8F"
    "Ge" => "#668F8F"
    "As" => "#BD80E3"
    "Sr" => "#20C997"
    "Y" => "#5CC8D7"
    "Zr" => "#56B4B8"
    "Nb" => "#4EA8C4"
    "Sn" => "#668080"
    "Ba" => "#1B9E4B"
    "La" => "#45B8D8"
    "Ce" => "#E6C77A"
    "Pb" => "#575961"
    "Bi" => "#9E4FB5"
    _ => "#6C7A89"
  }
}

///|
/// Approximate covalent/display radius (Angstrom) for balanced ball-and-stick visualization.
fn default_element_radius(sym : String) -> Double {
  match sym {
    "H" => 0.46
    "Li" => 1.15
    "C" => 0.77
    "N" => 0.75
    "O" => 0.73
    "F" => 0.71
    "Na" => 1.38
    "Mg" => 1.25
    "Al" => 1.15
    "Si" => 1.11
    "P" => 1.06
    "S" => 1.02
    "Cl" => 0.99
    "K" => 1.55
    "Ca" => 1.45
    "Ti" => 1.25
    "Fe" => 1.22
    "Mn" => 1.22
    "Co" => 1.20
    "Ni" => 1.18
    "Cu" => 1.22
    "Zn" => 1.18
    "Sr" => 1.55
    "Zr" => 1.38
    "Ba" => 1.65
    "La" => 1.58
    "Pb" => 1.45
    _ => 1.15
  }
}

///|
fn parse_hex_rgb(hex : String) -> (Int32, Int32, Int32) {
  let chars = hex.to_array()
  let off = if !chars.is_empty() && chars[0] == '#' { 1 } else { 0 }
  if chars.length() < off + 6 {
    return (110, 125, 145)
  }
  let hex_digit = fn(ch : Char) -> Int32 {
    let c = ch.to_int()
    if c >= 48 && c <= 57 {
      c - 48
    } else if c >= 65 && c <= 70 {
      c - 55
    } else if c >= 97 && c <= 102 {
      c - 87
    } else {
      0
    }
  }
  let r = hex_digit(chars[off]) * 16 + hex_digit(chars[off + 1])
  let g = hex_digit(chars[off + 2]) * 16 + hex_digit(chars[off + 3])
  let b = hex_digit(chars[off + 4]) * 16 + hex_digit(chars[off + 5])
  (r, g, b)
}

///|
fn clamp_byte(v : Double) -> Int32 {
  let i = v.round().to_int()
  if i < 0 {
    0
  } else if i > 255 {
    255
  } else {
    i
  }
}

///|
fn byte_to_hex2(v : Int32) -> String {
  let digits : FixedArray[Char] = [
    '0', '1', '2', '3', '4', '5', '6', '7', '8', '9', 'A', 'B', 'C', 'D', 'E', 'F',
  ]
  let hi = (v / 16) & 15
  let lo = v & 15
  let buf = StringBuilder()
  buf.write_char(digits[hi])
  buf.write_char(digits[lo])
  buf.to_string()
}

///|
fn rgb_to_hex(r : Int32, g : Int32, b : Int32) -> String {
  "#\{byte_to_hex2(r)}\{byte_to_hex2(g)}\{byte_to_hex2(b)}"
}

///|
fn shade_hex(hex : String, factor : Double) -> String {
  let (r, g, b) = parse_hex_rgb(hex)
  rgb_to_hex(
    clamp_byte(r.to_double() * factor),
    clamp_byte(g.to_double() * factor),
    clamp_byte(b.to_double() * factor),
  )
}

///|
fn tint_hex(hex : String, blend_white : Double) -> String {
  let (r, g, b) = parse_hex_rgb(hex)
  let t = if blend_white < 0.0 {
    0.0
  } else if blend_white > 1.0 {
    1.0
  } else {
    blend_white
  }
  rgb_to_hex(
    clamp_byte(r.to_double() * (1.0 - t) + 255.0 * t),
    clamp_byte(g.to_double() * (1.0 - t) + 255.0 * t),
    clamp_byte(b.to_double() * (1.0 - t) + 255.0 * t),
  )
}

///|
priv struct CamBasis {
  right : @crystal.Vec3
  up : @crystal.Vec3
  forward : @crystal.Vec3 // points toward viewer (+z_cam is closer to camera)
}

///|
fn build_camera(azimuth_deg : Double, elevation_deg : Double) -> CamBasis {
  let deg = @math.PI / 180.0
  let az = azimuth_deg * deg
  let el = elevation_deg * deg
  // Viewer position direction in spherical coords (c-axis up = +z_world)
  let fx = @math.cos(el) * @math.cos(az)
  let fy = @math.cos(el) * @math.sin(az)
  let fz = @math.sin(el)
  let forward = @crystal.Vec3::new(fx, fy, fz)
  let world_up = @crystal.Vec3::new(0.0, 0.0, 1.0)
  let r_raw = world_up.cross(forward)
  let right = if r_raw.norm() < 1.0e-6 {
    @crystal.Vec3::new(1.0, 0.0, 0.0)
  } else {
    r_raw.scale(1.0 / r_raw.norm())
  }
  let u_raw = forward.cross(right)
  let up = u_raw.scale(1.0 / u_raw.norm())
  { right, up, forward, }
}

///|
fn cam_project(cam : CamBasis, p : @crystal.Vec3) -> (Double, Double, Double) {
  (p.dot(cam.right), p.dot(cam.up), p.dot(cam.forward))
}

///|
priv struct VisAtom {
  elem : String
  cart : @crystal.Vec3
  radius : Double
  color : String
  aniso_u : @crystal.AnisoU?
}

///|
priv enum DrawPrim {
  CellEdge(Double, Double, Double, Double, Bool) // x1,y1,x2,y2, dashed
  BondSeg(Double, Double, Double, Double, String, Double) // x1,y1,x2,y2, color, width
  PolyTri(
    Double,
    Double,
    Double,
    Double,
    Double,
    Double,
    String,
    Double,
    String,
  ) // 3 verts, fill, opacity, stroke
  AtomSphere(Double, Double, Double, String) // cx, cy, r_pt, hex_color
  EllipsoidRing(Array[(Double, Double)], String) // 2D projected ellipse loop, stroke
}

///|
priv struct DepthPrim {
  z_depth : Double
  prim : DrawPrim
}

///|
/// Computes outward-oriented convex hull triangular faces `(i, j, k)` for a set of ligand
/// vertices around `center` via `@spatial.convex_hull_3d`, falling back to planar polygon
/// fan triangulation for coplanar coordination geometries (e.g. square-planar CuO4/PtCl4).
fn polyhedron_hull_faces(
  center : @crystal.Vec3,
  verts : Array[@crystal.Vec3],
) -> Array[(Int32, Int32, Int32, @crystal.Vec3)] {
  let n = verts.length()
  let faces : Array[(Int32, Int32, Int32, @crystal.Vec3)] = []
  if n < 4 {
    return faces
  }
  let hull = @spatial.convex_hull_3d(verts) catch {
    _ => return coplanar_polygon_faces(center, verts)
  }
  for f in hull.faces {
    let (i, j, k) = f
    let e1 = verts[j] - verts[i]
    let e2 = verts[k] - verts[i]
    let mut norm = e1.cross(e2)
    let n_len = norm.norm()
    if n_len < 1.0e-5 {
      continue
    }
    norm = norm.scale(1.0 / n_len)
    // Orient normal outward away from center
    let to_v = verts[i] - center
    if norm.dot(to_v) < 0.0 {
      norm = -norm
    }
    faces.push((i, j, k, norm))
  }
  faces
}

///|
/// Triangulates a coplanar coordination polygon (such as a square-planar ligand shell)
/// by ordering vertices cyclically around their centroid in the best-fit ligand plane.
fn coplanar_polygon_faces(
  center : @crystal.Vec3,
  verts : Array[@crystal.Vec3],
) -> Array[(Int32, Int32, Int32, @crystal.Vec3)] {
  let n = verts.length()
  let faces : Array[(Int32, Int32, Int32, @crystal.Vec3)] = []
  if n < 3 {
    return faces
  }
  let mut cx = 0.0
  let mut cy = 0.0
  let mut cz = 0.0
  for i = 0; i < n; i = i + 1 {
    cx = cx + verts[i].x
    cy = cy + verts[i].y
    cz = cz + verts[i].z
  }
  let inv_n = 1.0 / n.to_double()
  let centroid = @crystal.Vec3::new(cx * inv_n, cy * inv_n, cz * inv_n)
  let mut plane_n : @crystal.Vec3? = None
  for i = 0; i < n && plane_n is None; i = i + 1 {
    let di = verts[i] - centroid
    if di.norm() < 1.0e-5 {
      continue
    }
    for j = i + 1; j < n; j = j + 1 {
      let cr = di.cross(verts[j] - centroid)
      let clen = cr.norm()
      if clen >= 1.0e-5 {
        plane_n = Some(cr.scale(1.0 / clen))
        break
      }
    }
  }
  let n_hat = match plane_n {
    Some(v) => v
    None => return faces
  }
  // Reject non-coplanar point sets if @spatial.convex_hull_3d failed for another reason.
  for i = 0; i < n; i = i + 1 {
    let dist = (verts[i] - centroid).dot(n_hat).abs()
    if dist > 1.0e-2 {
      return faces
    }
  }
  // Build an orthonormal basis (u_hat, v_hat) in the ligand plane.
  let mut u_hat : @crystal.Vec3? = None
  for i = 0; i < n; i = i + 1 {
    let d = verts[i] - centroid
    let proj = d - n_hat.scale(d.dot(n_hat))
    let plen = proj.norm()
    if plen >= 1.0e-5 {
      u_hat = Some(proj.scale(1.0 / plen))
      break
    }
  }
  let u_vec = match u_hat {
    Some(v) => v
    None => return faces
  }
  let v_vec = n_hat.cross(u_vec)
  let indexed : Array[(Int32, Double)] = []
  for i = 0; i < n; i = i + 1 {
    let d = verts[i] - centroid
    let angle = @math.atan2(d.dot(v_vec), d.dot(u_vec))
    indexed.push((i, angle))
  }
  indexed.sort_by(fn(a, b) { a.1.compare(b.1) })
  let mut face_n = n_hat
  let to_plane = centroid - center
  if face_n.dot(to_plane) < -1.0e-6 {
    face_n = -face_n
  }
  let v0 = indexed[0].0
  for m = 1; m + 1 < n; m = m + 1 {
    let vi = indexed[m].0
    let vj = indexed[m + 1].0
    let area2 = (verts[vi] - verts[v0]).cross(verts[vj] - verts[v0]).norm()
    if area2 >= 1.0e-5 {
      faces.push((v0, vi, vj, face_n))
    }
  }
  faces
}

///|
fn build_camera_for_config(
  lat : @crystal.Lattice,
  config : CrystalPlotConfig,
) -> CamBasis {
  match config.view_along {
    Some((u, v, w)) if u != 0 || v != 0 || w != 0 => {
      let fwd_raw = lat.frac_to_cart(
        @crystal.Vec3::new(u.to_double(), v.to_double(), w.to_double()),
      )
      let fn_len = fwd_raw.norm()
      if fn_len < 1.0e-9 {
        return build_camera(config.azimuth_deg, config.elevation_deg)
      }
      let forward = fwd_raw.scale(1.0 / fn_len)
      let try_up = fn(vec : @crystal.Vec3) -> @crystal.Vec3? {
        let r_raw = vec.cross(forward)
        let rn = r_raw.norm()
        if rn < 1.0e-6 {
          None
        } else {
          Some(r_raw.scale(1.0 / rn))
        }
      }
      let right = match config.up_along {
        Some((hu, hv, hw)) if hu != 0 || hv != 0 || hw != 0 => {
          let uv = lat.frac_to_cart(
            @crystal.Vec3::new(hu.to_double(), hv.to_double(), hw.to_double()),
          )
          match try_up(uv) {
            Some(r) => r
            None =>
              match
                try_up(lat.frac_to_cart(@crystal.Vec3::new(0.0, 0.0, 1.0))) {
                Some(r) => r
                None =>
                  try_up(lat.frac_to_cart(@crystal.Vec3::new(0.0, 1.0, 0.0))).unwrap_or(
                    @crystal.Vec3::new(1.0, 0.0, 0.0),
                  )
              }
          }
        }
        _ =>
          match try_up(lat.frac_to_cart(@crystal.Vec3::new(0.0, 0.0, 1.0))) {
            Some(r) => r
            None =>
              match
                try_up(lat.frac_to_cart(@crystal.Vec3::new(0.0, 1.0, 0.0))) {
                Some(r) => r
                None =>
                  try_up(lat.frac_to_cart(@crystal.Vec3::new(1.0, 0.0, 0.0))).unwrap_or(
                    @crystal.Vec3::new(1.0, 0.0, 0.0),
                  )
              }
          }
      }
      let u_raw = forward.cross(right)
      let up = u_raw.scale(1.0 / u_raw.norm())
      { right, up, forward, }
    }
    _ => build_camera(config.azimuth_deg, config.elevation_deg)
  }
}

///|
fn make_box_corners(
  lat : @crystal.Lattice,
  x0 : Double,
  x1 : Double,
  y0 : Double,
  y1 : Double,
  z0 : Double,
  z1 : Double,
) -> Array[@crystal.Vec3] {
  let corners : Array[@crystal.Vec3] = []
  let xs : FixedArray[Double] = [x0, x1]
  let ys : FixedArray[Double] = [y0, y1]
  let zs : FixedArray[Double] = [z0, z1]
  for ix = 0; ix <= 1; ix = ix + 1 {
    for iy = 0; iy <= 1; iy = iy + 1 {
      for iz = 0; iz <= 1; iz = iz + 1 {
        corners.push(
          lat.frac_to_cart(@crystal.Vec3::new(xs[ix], ys[iy], zs[iz])),
        )
      }
    }
  }
  corners
}

///|
/// Renders a publication-quality VESTA-style 3D->2D vector SVG of `structure`.
pub fn render_crystal_structure_svg(
  structure : @crystal.CrystalStructure,
  config~ : CrystalPlotConfig = CrystalPlotConfig::default(),
) -> String {
  let style = config.style
  let lat = structure.lattice
  let cam = build_camera_for_config(lat, config)
  let (bx_min, bx_max, by_min, by_max, bz_min, bz_max) = match config.bounds {
    Some(b) => (b.x_min, b.x_max, b.y_min, b.y_max, b.z_min, b.z_max)
    None => {
      let (rep_a, rep_b, rep_c) = config.repeat
      let na = if rep_a >= 1 { rep_a } else { 1 }
      let nb = if rep_b >= 1 { rep_b } else { 1 }
      let nc = if rep_c >= 1 { rep_c } else { 1 }
      (0.0, na.to_double(), 0.0, nb.to_double(), 0.0, nc.to_double())
    }
  }
  let ia_lo = bx_min.floor().to_int() - 1
  let ia_hi = bx_max.ceil().to_int()
  let ib_lo = by_min.floor().to_int() - 1
  let ib_hi = by_max.ceil().to_int()
  let ic_lo = bz_min.floor().to_int() - 1
  let ic_hi = bz_max.ceil().to_int()

  let elem_color = fn(sym : String) -> String {
    match config.element_colors.get(sym) {
      Some(c) => c
      None => default_element_hex(sym)
    }
  }

  // 1. Expand sites across fractional bounds [bx_min..bx_max] x [by_min..by_max] x [bz_min..bz_max]
  let base_sites = structure.expanded_sites()
  let atoms : Array[VisAtom] = []
  let eps_b = 0.03
  let seen_elems : Array[String] = []
  let elem_seen_map : Map[String, Bool] = Map([])
  for s in base_sites {
    let sym = s.occupancies[0].species.element.symbol
    if !elem_seen_map.contains(sym) {
      elem_seen_map.set(sym, true)
      seen_elems.push(sym)
    }
    let rad = default_element_radius(sym) * config.atom_radius_scale
    let col = elem_color(sym)
    for ia = ia_lo; ia <= ia_hi; ia = ia + 1 {
      let fx = s.frac.x + ia.to_double()
      if fx < bx_min - eps_b || fx > bx_max + eps_b {
        continue
      }
      for ib = ib_lo; ib <= ib_hi; ib = ib + 1 {
        let fy = s.frac.y + ib.to_double()
        if fy < by_min - eps_b || fy > by_max + eps_b {
          continue
        }
        for ic = ic_lo; ic <= ic_hi; ic = ic + 1 {
          let fz = s.frac.z + ic.to_double()
          if fz < bz_min - eps_b || fz > bz_max + eps_b {
            continue
          }
          let cart = lat.frac_to_cart(@crystal.Vec3::new(fx, fy, fz))
          atoms.push({
            elem: sym,
            cart,
            radius: rad,
            color: col,
            aniso_u: s.aniso_u,
          })
        }
      }
    }
  }

  // 2. Unit cell [0,1]^3 and outer supercell/boundary corners in Cartesian space
  let unit_corners = make_box_corners(lat, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0)
  let bound_corners = make_box_corners(
    lat, bx_min, bx_max, by_min, by_max, bz_min, bz_max,
  )
  let box_edges : FixedArray[(Int32, Int32)] = [
    (0, 1),
    (0, 2),
    (0, 4),
    (1, 3),
    (1, 5),
    (2, 3),
    (2, 6),
    (3, 7),
    (4, 5),
    (4, 6),
    (5, 7),
    (6, 7),
  ]

  // 3. Gather complete polyhedron ligand vertices (including slightly outside bounds!)
  let poly_groups : Array[(PolyhedronSpec, @crystal.Vec3, Array[@crystal.Vec3])] = []
  if !config.polyhedra.is_empty() {
    let lig_pool : Array[(String, @crystal.Vec3)] = []
    for s in base_sites {
      let sym = s.occupancies[0].species.element.symbol
      let mut needed = false
      for ps in config.polyhedra {
        if ps.ligand_element == sym {
          needed = true
          break
        }
      }
      if !needed {
        continue
      }
      for ia = ia_lo; ia <= ia_hi + 1; ia = ia + 1 {
        for ib = ib_lo; ib <= ib_hi + 1; ib = ib + 1 {
          for ic = ic_lo; ic <= ic_hi + 1; ic = ic + 1 {
            let cart = lat.frac_to_cart(
              @crystal.Vec3::new(
                s.frac.x + ia.to_double(),
                s.frac.y + ib.to_double(),
                s.frac.z + ic.to_double(),
              ),
            )
            lig_pool.push((sym, cart))
          }
        }
      }
    }
    for ps in config.polyhedra {
      let r2_max = ps.max_bond_length * ps.max_bond_length
      for at in atoms {
        if at.elem != ps.center_element {
          continue
        }
        let verts : Array[@crystal.Vec3] = []
        for lp in lig_pool {
          if lp.0 != ps.ligand_element {
            continue
          }
          let d2 = (lp.1 - at.cart).norm_sq()
          if d2 > 0.04 && d2 <= r2_max {
            verts.push(lp.1)
          }
        }
        if verts.length() >= 4 {
          poly_groups.push((ps, at.cart, verts))
        }
      }
    }
  }

  // 4. Compute 2D projected bounding box across atoms, cell corners, and polyhedron vertices
  let mut min_x = 1.0e9
  let mut max_x = -1.0e9
  let mut min_y = 1.0e9
  let mut max_y = -1.0e9
  let expand_bbox = fn(p : @crystal.Vec3, pad : Double) {
    let (px, py, _) = cam_project(cam, p)
    if px - pad < min_x {
      min_x = px - pad
    }
    if px + pad > max_x {
      max_x = px + pad
    }
    if py - pad < min_y {
      min_y = py - pad
    }
    if py + pad > max_y {
      max_y = py + pad
    }
  }
  for c in bound_corners {
    expand_bbox(c, 0.35)
  }
  for at in atoms {
    expand_bbox(at.cart, at.radius * 1.15)
  }
  for pg in poly_groups {
    for v in pg.2 {
      expand_bbox(v, 0.25)
    }
  }
  let top_pad = if config.title.is_empty() { 10.0 } else { 20.0 }
  let bot_pad = if config.show_legend { 18.0 } else { 10.0 }
  let side_pad = 12.0
  let avail_w = style.width_pt - 2.0 * side_pad
  let avail_h = style.height_pt - top_pad - bot_pad
  let span_x = if max_x - min_x > 1.0e-6 { max_x - min_x } else { 1.0 }
  let span_y = if max_y - min_y > 1.0e-6 { max_y - min_y } else { 1.0 }
  let scale = {
    let sx = avail_w / span_x
    let sy = avail_h / span_y
    if sx < sy {
      sx
    } else {
      sy
    }
  }
  let mid_x = 0.5 * (min_x + max_x)
  let mid_y = 0.5 * (min_y + max_y)
  let cx_svg = 0.5 * style.width_pt
  let cy_svg = top_pad + 0.5 * avail_h
  let to_svg = fn(p : @crystal.Vec3) -> (Double, Double, Double) {
    let (px, py, pz) = cam_project(cam, p)
    (cx_svg + (px - mid_x) * scale, cy_svg - (py - mid_y) * scale, pz)
  }

  // 5. Collect depth-sorted primitives
  let prims : Array[DepthPrim] = []

  // 5a. Unit cell & boundary wireframe(s)
  let emit_wireframe = fn(corners : Array[@crystal.Vec3], force_dashed : Bool) {
    let mut back_corner = 0
    let mut min_z = 1.0e9
    for ci = 0; ci < corners.length(); ci = ci + 1 {
      let (_, _, cz) = cam_project(cam, corners[ci])
      if cz < min_z {
        min_z = cz
        back_corner = ci
      }
    }
    for e in box_edges {
      let (i0, i1) = e
      let (x0, y0, z0) = to_svg(corners[i0])
      let (x1, y1, z1) = to_svg(corners[i1])
      let is_back = force_dashed || i0 == back_corner || i1 == back_corner
      prims.push({
        z_depth: 0.5 * (z0 + z1),
        prim: CellEdge(x0, y0, x1, y1, is_back),
      })
    }
  }
  if config.show_unit_cell {
    match config.unit_cell_box {
      SingleUnitCell => emit_wireframe(unit_corners, false)
      SupercellBox => emit_wireframe(bound_corners, false)
      Both => {
        emit_wireframe(bound_corners, true)
        emit_wireframe(unit_corners, false)
      }
      Hidden => ()
    }
  }

  // 5b. Coordination polyhedra triangular faces with directional Lambertian lighting
  let light_cam = @crystal.Vec3::new(-0.42, 0.52, 0.74)
  let l_norm = light_cam.norm()
  let light_hat = light_cam.scale(1.0 / l_norm)
  for pg in poly_groups {
    let (spec, center, verts) = pg
    let base_hex = if spec.color.is_empty() {
      elem_color(spec.center_element)
    } else {
      spec.color
    }
    let stroke_hex = shade_hex(base_hex, 0.48)
    let faces = polyhedron_hull_faces(center, verts)
    for f in faces {
      let (i, j, k, n_world) = f
      let (x0, y0, z0) = to_svg(verts[i])
      let (x1, y1, z1) = to_svg(verts[j])
      let (x2, y2, z2) = to_svg(verts[k])
      let (nx, ny, nz) = cam_project(cam, n_world)
      let ndotl = (nx * light_hat.x + ny * light_hat.y + nz * light_hat.z).abs()
      let shade = 0.58 + 0.52 * ndotl
      let face_col = if shade > 1.0 {
        tint_hex(base_hex, (shade - 1.0) * 0.7)
      } else {
        shade_hex(base_hex, shade)
      }
      prims.push({
        z_depth: (z0 + z1 + z2) / 3.0,
        prim: PolyTri(
          x0,
          y0,
          x1,
          y1,
          x2,
          y2,
          face_col,
          spec.opacity,
          stroke_hex,
        ),
      })
    }
  }

  // 5c. Two-tone bonds between visible atoms
  if config.bond_cutoff > 0.0 {
    let r2_max = config.bond_cutoff * config.bond_cutoff
    let bond_w = {
      let w = 0.09 * scale
      if w < 1.1 {
        1.1
      } else if w > 2.6 {
        2.6
      } else {
        w
      }
    }
    for i = 0; i < atoms.length(); i = i + 1 {
      for j = i + 1; j < atoms.length(); j = j + 1 {
        if config.hetero_bonds_only && atoms[i].elem == atoms[j].elem {
          continue
        }
        let d2 = (atoms[j].cart - atoms[i].cart).norm_sq()
        if d2 > 0.16 && d2 <= r2_max {
          let mid = (atoms[i].cart + atoms[j].cart).scale(0.5)
          let (xi, yi, zi) = to_svg(atoms[i].cart)
          let (xm, ym, zm) = to_svg(mid)
          let (xj, yj, zj) = to_svg(atoms[j].cart)
          prims.push({
            z_depth: 0.5 * (zi + zm) - 0.02,
            prim: BondSeg(xi, yi, xm, ym, atoms[i].color, bond_w),
          })
          prims.push({
            z_depth: 0.5 * (zm + zj) - 0.02,
            prim: BondSeg(xm, ym, xj, yj, atoms[j].color, bond_w),
          })
        }
      }
    }
  }

  // 5d. Atom spheres + optional ORTEP thermal ellipsoid rings
  let ellipsoid_k = ellipsoid_scale_factor(config.ellipsoid_probability)
  for at in atoms {
    let (sx, sy, sz) = to_svg(at.cart)
    let r_pt = {
      let r = at.radius * scale
      if r < 2.2 {
        2.2
      } else {
        r
      }
    }
    prims.push({ z_depth: sz, prim: AtomSphere(sx, sy, r_pt, at.color), })
    if config.show_ellipsoids {
      match at.aniso_u {
        Some(u) => {
          let res_axes : Array[(Double, @crystal.Vec3)]? = Some(
            u.principal_axes(lat),
          ) catch {
            _ => None
          }
          match res_axes {
            Some(axes) => {
              // Probability-p ellipsoid semi-axes = k(p) * sqrt(U_i) along the Cartesian
              // eigenvectors e_i of U_cart (k = 1.5382 for p = 0.5).
              let semi = Array::makei(3, fn(i) {
                let (ui, ei) = axes[i]
                ei.scale(
                  (if ui > 0.0 { ui.sqrt() } else { 0.02 }) * ellipsoid_k,
                )
              })
              let axes_pairs : Array[(@crystal.Vec3, @crystal.Vec3)] = [
                (semi[0], semi[1]),
                (semi[0], semi[2]),
                (semi[1], semi[2]),
              ]
              for pair in axes_pairs {
                let pts : Array[(Double, Double)] = []
                for step = 0; step <= 24; step = step + 1 {
                  let ang = 2.0 * @math.PI * step.to_double() / 24.0
                  let p3 = at.cart +
                    pair.0.scale(@math.cos(ang)) +
                    pair.1.scale(@math.sin(ang))
                  let (ex, ey, _) = to_svg(p3)
                  pts.push((ex, ey))
                }
                prims.push({
                  z_depth: sz + 0.05,
                  prim: EllipsoidRing(pts, shade_hex(at.color, 0.35)),
                })
              }
            }
            None => ()
          }
        }
        None => ()
      }
    }
  }

  // Painter's algorithm: sort back-to-front (ascending z_depth)
  prims.sort_by(fn(a, b) { a.z_depth.compare(b.z_depth) })

  // 6. Emit SVG
  let buf = StringBuilder()
  svg_begin(buf, style)
  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(0.5 * style.width_pt, 2)}\" y=\"\{fmt_fixed(12.5, 2)}\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  for item in prims {
    match item.prim {
      CellEdge(x0, y0, x1, y1, dashed) =>
        if dashed {
          buf.write_string(
            "<line x1=\"\{fmt_fixed(x0, 2)}\" y1=\"\{fmt_fixed(y0, 2)}\" x2=\"\{fmt_fixed(x1, 2)}\" y2=\"\{fmt_fixed(y1, 2)}\" stroke=\"#9CA3AF\" stroke-width=\"0.60\" stroke-dasharray=\"2.4,1.8\"/>\n",
          )
        } else {
          buf.write_string(
            "<line x1=\"\{fmt_fixed(x0, 2)}\" y1=\"\{fmt_fixed(y0, 2)}\" x2=\"\{fmt_fixed(x1, 2)}\" y2=\"\{fmt_fixed(y1, 2)}\" stroke=\"#374151\" stroke-width=\"0.72\"/>\n",
          )
        }
      PolyTri(x0, y0, x1, y1, x2, y2, fill, op, stroke) => {
        let pts = "\{fmt_fixed(x0, 2)},\{fmt_fixed(y0, 2)} \{fmt_fixed(x1, 2)},\{fmt_fixed(y1, 2)} \{fmt_fixed(x2, 2)},\{fmt_fixed(y2, 2)}"
        buf.write_string(
          "<polygon points=\"\{pts}\" fill=\"\{fill}\" fill-opacity=\"\{fmt_fixed(op, 2)}\" stroke=\"\{stroke}\" stroke-width=\"0.42\" stroke-linejoin=\"round\"/>\n",
        )
      }
      BondSeg(x0, y0, x1, y1, col, bw) => {
        let dark = shade_hex(col, 0.72)
        buf.write_string(
          "<line x1=\"\{fmt_fixed(x0, 2)}\" y1=\"\{fmt_fixed(y0, 2)}\" x2=\"\{fmt_fixed(x1, 2)}\" y2=\"\{fmt_fixed(y1, 2)}\" stroke=\"\{dark}\" stroke-width=\"\{fmt_fixed(bw + 0.45, 2)}\" stroke-linecap=\"round\"/>\n",
        )
        buf.write_string(
          "<line x1=\"\{fmt_fixed(x0, 2)}\" y1=\"\{fmt_fixed(y0, 2)}\" x2=\"\{fmt_fixed(x1, 2)}\" y2=\"\{fmt_fixed(y1, 2)}\" stroke=\"\{col}\" stroke-width=\"\{fmt_fixed(bw, 2)}\" stroke-linecap=\"round\"/>\n",
        )
      }
      AtomSphere(cx, cy, r, col) => {
        let rim = shade_hex(col, 0.35)
        let mid = tint_hex(col, 0.32)
        let hi = tint_hex(col, 0.78)
        // Base shaded sphere
        buf.write_string(
          "<circle cx=\"\{fmt_fixed(cx, 2)}\" cy=\"\{fmt_fixed(cy, 2)}\" r=\"\{fmt_fixed(r, 2)}\" fill=\"\{col}\" stroke=\"\{rim}\" stroke-width=\"0.55\"/>\n",
        )
        // Offset diffuse highlight
        buf.write_string(
          "<circle cx=\"\{fmt_fixed(cx - 0.18 * r, 2)}\" cy=\"\{fmt_fixed(cy - 0.18 * r, 2)}\" r=\"\{fmt_fixed(0.68 * r, 2)}\" fill=\"\{mid}\" fill-opacity=\"0.65\"/>\n",
        )
        // Specular glint
        buf.write_string(
          "<circle cx=\"\{fmt_fixed(cx - 0.32 * r, 2)}\" cy=\"\{fmt_fixed(cy - 0.32 * r, 2)}\" r=\"\{fmt_fixed(0.28 * r, 2)}\" fill=\"\{hi}\" fill-opacity=\"0.82\"/>\n",
        )
      }
      EllipsoidRing(pts, stroke) => {
        let pb = StringBuilder()
        for k = 0; k < pts.length(); k = k + 1 {
          if k > 0 {
            pb.write_char(' ')
          }
          pb.write_string("\{fmt_fixed(pts[k].0, 2)},\{fmt_fixed(pts[k].1, 2)}")
        }
        buf.write_string(
          "<polyline points=\"\{pb.to_string()}\" fill=\"none\" stroke=\"\{stroke}\" stroke-width=\"0.55\"/>\n",
        )
      }
    }
  }

  // 7. Crystallographic orientation triad (a, b, c) in bottom-left corner
  if config.show_axes_triad {
    let ox = 22.0
    let oy = style.height_pt - (if config.show_legend { 24.0 } else { 18.0 })
    let triad_len = 14.0
    let m = lat.matrix
    let axes : FixedArray[(@crystal.Vec3, String, String)] = [
      (@crystal.Vec3::new(m[0], m[1], m[2]), "#DC2626", "a"),
      (@crystal.Vec3::new(m[3], m[4], m[5]), "#16A34A", "b"),
      (@crystal.Vec3::new(m[6], m[7], m[8]), "#2563EB", "c"),
    ]
    for ax in axes {
      let (v, col, lbl) = ax
      let vn = v.norm()
      if vn < 1.0e-9 {
        continue
      }
      let (px, py, _) = cam_project(cam, v.scale(1.0 / vn))
      let ex = ox + px * triad_len
      let ey = oy - py * triad_len
      buf.write_string(
        "<line x1=\"\{fmt_fixed(ox, 2)}\" y1=\"\{fmt_fixed(oy, 2)}\" x2=\"\{fmt_fixed(ex, 2)}\" y2=\"\{fmt_fixed(ey, 2)}\" stroke=\"\{col}\" stroke-width=\"1.1\" stroke-linecap=\"round\"/>\n",
      )
      let lx = ox + px * (triad_len + 4.8)
      let ly = oy - py * (triad_len + 4.8) + 2.2
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" fill=\"\{col}\" font-style=\"italic\" font-weight=\"700\">\{lbl}</text>\n",
      )
    }
  }

  // 8. Compact horizontal element legend along bottom center
  if config.show_legend && !seen_elems.is_empty() {
    let item_w = 26.0
    let total_w = seen_elems.length().to_double() * item_w
    let start_x = 0.5 * (style.width_pt - total_w) + 6.0
    let ly = style.height_pt - 7.5
    for idx = 0; idx < seen_elems.length(); idx = idx + 1 {
      let sym = seen_elems[idx]
      let col = elem_color(sym)
      let cx = start_x + idx.to_double() * item_w
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(cx, 2)}\" cy=\"\{fmt_fixed(ly - 2.2, 2)}\" r=\"3.2\" fill=\"\{col}\" stroke=\"\{shade_hex(col, 0.35)}\" stroke-width=\"0.45\"/>\n",
      )
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(cx - 1.0, 2)}\" cy=\"\{fmt_fixed(ly - 3.2, 2)}\" r=\"1.0\" fill=\"#FFFFFF\" fill-opacity=\"0.75\"/>\n",
      )
      buf.write_string(
        "<text class=\"legend-text\" x=\"\{fmt_fixed(cx + 5.5, 2)}\" y=\"\{fmt_fixed(ly, 2)}\">\{xml_escape(sym)}</text>\n",
      )
    }
  }

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Radius `k` (in standard deviations) of the ellipsoid that encloses probability `p` of a
/// 3-D Gaussian: solves `P(3/2, k^2/2) = p` (regularized lower incomplete gamma) by bisection.
/// `p` is clamped to `[0.01, 0.999]`; `p = 0.5` gives the ORTEP value 1.5382.
fn ellipsoid_scale_factor(p : Double) -> Double {
  let target = if p.is_nan() {
    0.5
  } else if p < 0.01 {
    0.01
  } else if p > 0.999 {
    0.999
  } else {
    p
  }
  // P(3/2, x) = e^-x x^(3/2) / Gamma(5/2) * sum_n x^n / ((5/2)(7/2)...(3/2 + n))
  let gamma_5_2 = 1.329340388179137
  let cdf = fn(k : Double) -> Double {
    let x = 0.5 * k * k
    let mut term = 1.0
    let mut sum = 1.0
    for n = 1; n < 400; n = n + 1 {
      term = term * x / (1.5 + n.to_double())
      sum = sum + term
      if term < sum * 1.0e-16 {
        break
      }
    }
    @math.exp(-x) * @math.pow(x, 1.5) / gamma_5_2 * sum
  }
  let mut lo = 0.0
  let mut hi = 10.0
  for _it = 0; _it < 100; _it = _it + 1 {
    let mid = 0.5 * (lo + hi)
    if cdf(mid) < target {
      lo = mid
    } else {
      hi = mid
    }
  }
  0.5 * (lo + hi)
}
