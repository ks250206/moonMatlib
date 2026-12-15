///|
/// Molar gas constant R in J / (mol * K) (exact SI 2019 value rounded to 10 sig figs).
pub const GAS_CONST_J_MOL_K : Double = 8.314462618

///|
/// Faraday constant F in C / mol.
pub const FARADAY_C_MOL : Double = 96485.33212

///|
/// Conversion factor from eV/atom (or eV/formula unit) to kJ/mol.
pub const EV_TO_KJ_MOL : Double = 96.48533212

///|
/// Error variants returned by thermodynamic computations.
#derive(Eq, Debug)
pub(all) suberror ThermoError {
  InvalidEntry(String)
  IncompleteSystem(String)
  InvalidParameter(String)
  SolverFailed(String)
}

///|
pub impl Show for ThermoError with fn output(self, logger) {
  match self {
    InvalidEntry(msg) => logger.write_string("InvalidEntry(\{msg})")
    IncompleteSystem(msg) => logger.write_string("IncompleteSystem(\{msg})")
    InvalidParameter(msg) => logger.write_string("InvalidParameter(\{msg})")
    SolverFailed(msg) => logger.write_string("SolverFailed(\{msg})")
  }
}

///|
/// A single thermodynamic phase entry with a display name, chemical composition,
/// and total energy per atom in eV/atom.
#derive(Eq, Debug)
pub struct PhaseEntry {
  name : String
  composition : @composition.Composition
  energy_per_atom_ev : Double
}

///|
/// Constructs a `PhaseEntry` from a display name, chemical formula string,
/// and energy per atom (eV/atom).
pub fn PhaseEntry::new(
  name : String,
  formula_str : String,
  energy_per_atom_ev : Double,
) -> PhaseEntry raise ThermoError {
  if name.is_empty() {
    raise InvalidEntry("phase entry name cannot be empty")
  }
  if energy_per_atom_ev.is_nan() || energy_per_atom_ev.is_inf() {
    raise InvalidEntry(
      "energy_per_atom_ev must be finite, got \{energy_per_atom_ev} for '\{name}'",
    )
  }
  let composition = @composition.Composition::parse(formula_str) catch {
    @composition.InvalidFormula(msg)
    | @composition.UnknownElement(msg)
    | @composition.InvalidAmount(msg)
    | @composition.UnbalancedBatch(msg)
    | @composition.InvalidParameter(msg) =>
      raise InvalidEntry(
        "invalid formula '\{formula_str}' for '\{name}': \{msg}",
      )
  }
  { name, composition, energy_per_atom_ev, }
}

///|
/// Constructs a `PhaseEntry` from a display name, chemical formula string,
/// and total energy of the formula unit (eV), automatically dividing by
/// `composition.total_atoms()`.
pub fn PhaseEntry::from_total_energy(
  name : String,
  formula_str : String,
  total_energy_ev : Double,
) -> PhaseEntry raise ThermoError {
  if name.is_empty() {
    raise InvalidEntry("phase entry name cannot be empty")
  }
  if total_energy_ev.is_nan() || total_energy_ev.is_inf() {
    raise InvalidEntry(
      "total_energy_ev must be finite, got \{total_energy_ev} for '\{name}'",
    )
  }
  let composition = @composition.Composition::parse(formula_str) catch {
    @composition.InvalidFormula(msg)
    | @composition.UnknownElement(msg)
    | @composition.InvalidAmount(msg)
    | @composition.UnbalancedBatch(msg)
    | @composition.InvalidParameter(msg) =>
      raise InvalidEntry(
        "invalid formula '\{formula_str}' for '\{name}': \{msg}",
      )
  }
  let total_atoms = composition.total_atoms()
  if total_atoms <= 0.0 || total_atoms.is_nan() || total_atoms.is_inf() {
    raise InvalidEntry("composition '\{formula_str}' has invalid atom count")
  }
  let energy_per_atom_ev = total_energy_ev / total_atoms
  { name, composition, energy_per_atom_ev, }
}

///|
/// One stable decomposition product in a convex-hull phase equilibrium.
#derive(Eq, Debug)
pub struct DecompositionProduct {
  entry_name : String
  formula : String
  atomic_fraction : Double
}

///|
/// Phase stability evaluation against a convex hull phase diagram.
///
/// - `distance_to_hull_ev_atom` is always the signed hull distance `dHf - E_hull`
///   (negative for a new candidate below the existing convex hull, `0` on the hull,
///   positive above the hull).
/// - `e_above_hull_ev_atom` is clamped to `>= 0.0` by default, or equals the signed
///   `distance_to_hull_ev_atom` when `PhaseDiagram::evaluate` is called with
///   `allow_negative=true`.
#derive(Eq, Debug)
pub struct HullStability {
  entry_name : String
  formula : String
  formation_energy_ev_atom : Double
  e_above_hull_ev_atom : Double
  distance_to_hull_ev_atom : Double
  is_stable : Bool
  decomposition : Array[DecompositionProduct]
}

///|
/// Compositional convex hull phase diagram for an N-component chemical system.
#derive(Eq, Debug)
pub struct PhaseDiagram {
  elements : Array[String]
  entries : Array[PhaseEntry]
  element_refs : Array[Double]
  stable_indices : Array[Int32]
  simplices : Array[Array[Int32]]
  priv entry_hfs : Array[Double]
  priv entry_x_vecs : Array[FixedArray[Double]]
  priv stable_formulas : Array[String]
  priv facet_min_x : FixedArray[Double]
  priv facet_max_x : FixedArray[Double]
  priv facet_inv_a : FixedArray[Double]
  priv facet_valid : FixedArray[Bool]
}

///|
priv struct HullFacet {
  verts : FixedArray[Int32]
  dmu : FixedArray[Double]
  outside : Array[Int32]
  mut furthest_pt : Int32
  mut furthest_delta : Double
}

///|
/// Zero-String-allocation general ridge key for high-dimensional convex hull horizon detection.
priv struct RidgeKey {
  verts : FixedArray[Int32]
}

///|
impl Eq for RidgeKey with fn equal(self, other) {
  let len = self.verts.length()
  if len != other.verts.length() {
    return false
  }
  for i = 0; i < len; i = i + 1 {
    if self.verts[i] != other.verts[i] {
      return false
    }
  }
  true
}

///|
impl Hash for RidgeKey with fn hash_combine(self, hasher) {
  let mut h : UInt64 = 14695981039346656037UL
  for i = 0; i < self.verts.length(); i = i + 1 {
    h = (h ^ self.verts[i].reinterpret_as_uint().to_uint64()) * 1099511628211UL
  }
  hasher.combine_uint64(h)
}

///|
/// Quantized composition hash key for O(M) duplicate composition deduplication.
priv struct CompKey {
  coords : FixedArray[Int32]
}

///|
impl Eq for CompKey with fn equal(self, other) {
  let len = self.coords.length()
  if len != other.coords.length() {
    return false
  }
  for i = 0; i < len; i = i + 1 {
    if self.coords[i] != other.coords[i] {
      return false
    }
  }
  true
}

///|
impl Hash for CompKey with fn hash_combine(self, hasher) {
  let mut h : UInt64 = 14695981039346656037UL
  for i = 0; i < self.coords.length(); i = i + 1 {
    h = (h ^ self.coords[i].reinterpret_as_uint().to_uint64()) * 1099511628211UL
  }
  hasher.combine_uint64(h)
}

///|
fn dot_fixed(a : FixedArray[Double], b : FixedArray[Double]) -> Double {
  let mut s = 0.0
  let n = a.length()
  for i = 0; i < n; i = i + 1 {
    s = s + a[i] * b[i]
  }
  s
}

///|
fn dot_fixed_arr(a : FixedArray[Double], b : Array[Double]) -> Double {
  let mut s = 0.0
  let n = a.length()
  for i = 0; i < n; i = i + 1 {
    s = s + a[i] * b[i]
  }
  s
}

///|
fn entry_frac_vec(
  comp : @composition.Composition,
  elements : Array[String],
) -> Array[Double] {
  Array::makei(elements.length(), fn(k) { comp.atomic_fraction(elements[k]) })
}

///|
fn entry_frac_fixed(
  comp : @composition.Composition,
  elements : Array[String],
) -> FixedArray[Double] {
  FixedArray::makei(elements.length(), fn(k) {
    comp.atomic_fraction(elements[k])
  })
}

///|
fn same_composition_fixed(
  a : FixedArray[Double],
  b : FixedArray[Double],
) -> Bool {
  let n = a.length()
  for i = 0; i < n; i = i + 1 {
    if (a[i] - b[i]).abs() > 1.0e-11 {
      return false
    }
  }
  true
}

///|
/// O(M) quantized hash-bucket deduplication keeping the lowest-energy index per unique composition.
/// Falls back to exact scan only if a coordinate lies near a 0.5 quantization boundary, preserving
/// 100% exact equivalence with pairwise `same_composition_fixed` checks at `1e-11`.
fn deduplicate_compositions(
  x_vecs : Array[FixedArray[Double]],
  energies : Array[Double],
) -> Array[Int32] {
  let m = x_vecs.length()
  let unique_indices : Array[Int32] = []
  if m == 0 {
    return unique_indices
  }
  let n = x_vecs[0].length()
  let buckets : Map[CompKey, Array[Int32]] = Map([], capacity=m)
  for i = 0; i < m; i = i + 1 {
    let xv = x_vecs[i]
    let coords = FixedArray::make(n, 0)
    let mut near_boundary = false
    for d = 0; d < n; d = d + 1 {
      let scaled = xv[d] * 1.0e6
      let fl = scaled.floor()
      let frac = scaled - fl
      if (frac - 0.5).abs() < 1.0e-3 {
        near_boundary = true
      }
      coords[d] = (scaled + 0.5).floor().to_int()
    }
    let key : CompKey = { coords, }
    let mut found_pos : Int32 = -1
    if !near_boundary {
      match buckets.get(key) {
        Some(pos_list) =>
          for pos in pos_list {
            if same_composition_fixed(xv, x_vecs[unique_indices[pos]]) {
              found_pos = pos
              break
            }
          }
        None => ()
      }
    } else {
      for j = 0; j < unique_indices.length(); j = j + 1 {
        if same_composition_fixed(xv, x_vecs[unique_indices[j]]) {
          found_pos = j
          break
        }
      }
    }
    if found_pos < 0 {
      let pos = unique_indices.length()
      unique_indices.push(i)
      match buckets.get(key) {
        Some(pos_list) => pos_list.push(pos)
        None => buckets.set(key, [pos])
      }
    } else {
      let prev = unique_indices[found_pos]
      if energies[i] < energies[prev] {
        unique_indices[found_pos] = i
      }
    }
  }
  unique_indices
}

///|
/// Packs sorted facet vertices `verts` skipping index `drop` into a single `UInt64`
/// (valid when `pack_mode == 16` or `pack_mode == 8`).
fn pack_ridge_u64(
  verts : FixedArray[Int32],
  drop : Int32,
  pack_mode : Int32,
) -> UInt64 {
  let n = verts.length()
  let mut packed : UInt64 = 0UL
  let mut shift = 0
  for j = 0; j < n; j = j + 1 {
    if j != drop {
      packed = packed | (verts[j].reinterpret_as_uint().to_uint64() << shift)
      shift += pack_mode
    }
  }
  packed
}

///|
/// Builds a `RidgeKey` from sorted facet vertices `verts` skipping index `drop`.
fn make_ridge_key(verts : FixedArray[Int32], drop : Int32) -> RidgeKey {
  let n = verts.length()
  let arr = FixedArray::make(n - 1, 0)
  let mut dst = 0
  for j = 0; j < n; j = j + 1 {
    if j != drop {
      arr[dst] = verts[j]
      dst += 1
    }
  }
  { verts: arr, }
}

///|
/// Creates sorted vertex array of length `n` from `verts` (skipping `drop`) with `v` inserted.
fn make_sorted_facet_verts(
  verts : FixedArray[Int32],
  drop : Int32,
  v : Int32,
) -> FixedArray[Int32] {
  let n = verts.length()
  let out = FixedArray::make(n, 0)
  let mut dst = 0
  let mut inserted = false
  for j = 0; j < n; j = j + 1 {
    if j == drop {
      continue
    }
    let cur = verts[j]
    if !inserted && v < cur {
      out[dst] = v
      dst += 1
      inserted = true
    }
    out[dst] = cur
    dst += 1
  }
  if !inserted {
    out[dst] = v
  }
  out
}

///|
/// Single-pass partial-pivoting Gaussian elimination on reusable flat scratch buffers
/// computing both `|det(A)| > 1e-12` non-degeneracy check and `dmu = A^{-1} * hfs`.
fn build_facet_if_nondegenerate(
  verts : FixedArray[Int32],
  x_vecs : Array[FixedArray[Double]],
  hfs : Array[Double],
  a_buf : FixedArray[Double],
  b_buf : FixedArray[Double],
) -> HullFacet? {
  let n = verts.length()
  for r = 0; r < n; r = r + 1 {
    let xv = x_vecs[verts[r]]
    let row_off = r * n
    for c = 0; c < n; c = c + 1 {
      a_buf[row_off + c] = xv[c]
    }
    b_buf[r] = hfs[verts[r]]
  }
  let mut det_abs = 1.0
  for k = 0; k < n; k = k + 1 {
    let mut piv_row = k
    let mut piv_val = a_buf[k * n + k].abs()
    for r = k + 1; r < n; r = r + 1 {
      let v = a_buf[r * n + k].abs()
      if v > piv_val {
        piv_val = v
        piv_row = r
      }
    }
    if piv_val.is_nan() || piv_val.is_inf() || piv_val <= 1.0e-13 {
      return None
    }
    det_abs = det_abs * piv_val
    if piv_row != k {
      let off_k = k * n
      let off_p = piv_row * n
      for c = k; c < n; c = c + 1 {
        let tmp = a_buf[off_k + c]
        a_buf[off_k + c] = a_buf[off_p + c]
        a_buf[off_p + c] = tmp
      }
      let tmp_b = b_buf[k]
      b_buf[k] = b_buf[piv_row]
      b_buf[piv_row] = tmp_b
    }
    let off_k = k * n
    let diag = a_buf[off_k + k]
    for r = k + 1; r < n; r = r + 1 {
      let off_r = r * n
      let factor = a_buf[off_r + k] / diag
      if factor != 0.0 {
        for c = k + 1; c < n; c = c + 1 {
          a_buf[off_r + c] = a_buf[off_r + c] - factor * a_buf[off_k + c]
        }
        b_buf[r] = b_buf[r] - factor * b_buf[k]
      }
    }
  }
  if det_abs.is_nan() || det_abs.is_inf() {
    return None
  }
  let dmu = FixedArray::make(n, 0.0)
  for k = n - 1; k >= 0; k = k - 1 {
    let off_k = k * n
    let mut s = b_buf[k]
    for c = k + 1; c < n; c = c + 1 {
      s = s - a_buf[off_k + c] * dmu[c]
    }
    let v = s / a_buf[off_k + k]
    if v.is_nan() || v.is_inf() {
      return None
    }
    dmu[k] = v
  }
  Some({ verts, dmu, outside: [], furthest_pt: -1, furthest_delta: 0.0, })
}

///|
/// Computes the `n x n` inverse of the simplex column matrix `A[r, c] = x_vecs[simplex[c]][r]`
/// via Gauss-Jordan elimination with partial pivoting, storing row-major into `inv_out[inv_off..]`.
fn invert_simplex_matrix(
  simplex : Array[Int32],
  x_vecs : Array[FixedArray[Double]],
  n : Int32,
  a_buf : FixedArray[Double],
  inv_buf : FixedArray[Double],
  inv_out : FixedArray[Double],
  inv_off : Int32,
) -> Bool {
  if n == 1 {
    inv_out[inv_off] = 1.0
    return true
  }
  for r = 0; r < n; r = r + 1 {
    let row_off = r * n
    for c = 0; c < n; c = c + 1 {
      a_buf[row_off + c] = x_vecs[simplex[c]][r]
      inv_buf[row_off + c] = if r == c { 1.0 } else { 0.0 }
    }
  }
  for k = 0; k < n; k = k + 1 {
    let mut piv_row = k
    let mut piv_val = a_buf[k * n + k].abs()
    for r = k + 1; r < n; r = r + 1 {
      let v = a_buf[r * n + k].abs()
      if v > piv_val {
        piv_val = v
        piv_row = r
      }
    }
    if piv_val.is_nan() || piv_val.is_inf() || piv_val <= 1.0e-14 {
      return false
    }
    if piv_row != k {
      let off_k = k * n
      let off_p = piv_row * n
      for c = k; c < n; c = c + 1 {
        let tmp = a_buf[off_k + c]
        a_buf[off_k + c] = a_buf[off_p + c]
        a_buf[off_p + c] = tmp
      }
      for c = 0; c < n; c = c + 1 {
        let tmp = inv_buf[off_k + c]
        inv_buf[off_k + c] = inv_buf[off_p + c]
        inv_buf[off_p + c] = tmp
      }
    }
    let off_k = k * n
    let inv_diag = 1.0 / a_buf[off_k + k]
    for c = k; c < n; c = c + 1 {
      a_buf[off_k + c] = a_buf[off_k + c] * inv_diag
    }
    for c = 0; c < n; c = c + 1 {
      inv_buf[off_k + c] = inv_buf[off_k + c] * inv_diag
    }
    for r = 0; r < n; r = r + 1 {
      if r == k {
        continue
      }
      let off_r = r * n
      let factor = a_buf[off_r + k]
      if factor != 0.0 {
        for c = k + 1; c < n; c = c + 1 {
          a_buf[off_r + c] = a_buf[off_r + c] - factor * a_buf[off_k + c]
        }
        for c = 0; c < n; c = c + 1 {
          inv_buf[off_r + c] = inv_buf[off_r + c] - factor * inv_buf[off_k + c]
        }
      }
    }
  }
  let nn = n * n
  for i = 0; i < nn; i = i + 1 {
    let v = inv_buf[i]
    if v.is_nan() || v.is_inf() {
      return false
    }
    inv_out[inv_off + i] = v
  }
  true
}

///|
/// Builds a binary (N=2) lower convex hull using Andrew's monotone chain in O(M log M).
fn build_binary_lower_hull(
  candidate_indices : Array[Int32],
  x_vecs : Array[FixedArray[Double]],
  hfs : Array[Double],
) -> Array[Array[Int32]] {
  // Sort by x_0 ascending, then by formation energy ascending.
  let pts : Array[(Double, Double, Int32)] = Array::makei(
    candidate_indices.length(),
    fn(i) {
      let idx = candidate_indices[i]
      (x_vecs[idx][0], hfs[idx], idx)
    },
  )
  pts.sort_by(fn(a, b) {
    if (a.0 - b.0).abs() > 1.0e-12 {
      a.0.compare(b.0)
    } else {
      a.1.compare(b.1)
    }
  })
  let hull : Array[(Double, Double, Int32)] = []
  for p in pts {
    while hull.length() >= 2 {
      let m = hull.length()
      let a = hull[m - 2]
      let b = hull[m - 1]
      let cross = (b.0 - a.0) * (p.1 - a.1) - (b.1 - a.1) * (p.0 - a.0)
      if cross <= 1.0e-12 {
        let _ = hull.pop()
      } else {
        break
      }
    }
    hull.push(p)
  }
  let simplices : Array[Array[Int32]] = []
  for i = 0; i + 1 < hull.length(); i = i + 1 {
    let v0 = hull[i].2
    let v1 = hull[i + 1].2
    if v0 < v1 {
      simplices.push([v0, v1])
    } else {
      simplices.push([v1, v0])
    }
  }
  simplices
}

///|
/// Builds an N-component (N >= 3) lower convex hull over the compositional simplex
/// via Quickhull-style Beneath-Beyond triangulation with per-facet conflict lists,
/// zero-String integer-packed ridge keys, and single-pass horizon extraction.
fn build_nd_lower_hull(
  ref_indices : Array[Int32],
  candidate_indices : Array[Int32],
  x_vecs : Array[FixedArray[Double]],
  hfs : Array[Double],
) -> Array[Array[Int32]] raise ThermoError {
  let n = ref_indices.length()
  let init_sorted = ref_indices.copy()
  init_sorted.sort()
  let init_verts = FixedArray::makei(n, fn(k) { init_sorted[k] })

  // Determine optimal ridge-key packing mode once for this system.
  let rlen = n - 1
  let max_v = x_vecs.length()
  let pack_mode : Int32 = if rlen <= 4 && max_v < 65536 {
    16
  } else if rlen <= 8 && max_v < 256 {
    8
  } else {
    0
  }

  // Filter non-reference candidates with negative formation energy and assign to initial facet.
  let is_ref = FixedArray::make(max_v, false)
  for r in ref_indices {
    is_ref[r] = true
  }
  let interior : Array[Int32] = []
  let init_outside : Array[Int32] = []
  let mut init_furthest_pt : Int32 = -1
  let mut init_furthest_delta = 0.0
  for idx in candidate_indices {
    if !is_ref[idx] && hfs[idx] < -1.0e-11 {
      interior.push(idx)
      init_outside.push(idx)
      let d = hfs[idx]
      if d < init_furthest_delta ||
        (
          d == init_furthest_delta &&
          (init_furthest_pt < 0 || idx < init_furthest_pt)
        ) {
        init_furthest_delta = d
        init_furthest_pt = idx
      }
    }
  }

  let init_facet : HullFacet = {
    verts: init_verts,
    dmu: FixedArray::make(n, 0.0),
    outside: init_outside,
    furthest_pt: init_furthest_pt,
    furthest_delta: init_furthest_delta,
  }
  let mut facets : Array[HullFacet] = [init_facet]
  let mut kept : Array[HullFacet] = []
  let visible : Array[HullFacet] = []
  let new_facets : Array[HullFacet] = []
  let packed_ridge_map : Map[UInt64, Int32] = Map([], capacity=64)
  let ridge_map : Map[RidgeKey, Int32] = Map([], capacity=16)
  let a_buf = FixedArray::make(n * n, 0.0)
  let b_buf = FixedArray::make(n, 0.0)

  let insert_point = fn(
    p_idx : Int32,
    vis_tol : Double,
    reassign_orphans : Bool,
  ) -> Bool raise ThermoError {
    let x_p = x_vecs[p_idx]
    let y_p = hfs[p_idx]
    visible.clear()
    kept.clear()
    for f in facets {
      let delta = y_p - dot_fixed(x_p, f.dmu)
      if delta < -vis_tol {
        visible.push(f)
      } else {
        kept.push(f)
      }
    }
    if visible.is_empty() {
      return false
    }
    // Single-pass horizon extraction: first occurrence stores (vi * n + drop),
    // second occurrence marks -1 (shared interior ridge).
    new_facets.clear()
    if pack_mode > 0 {
      packed_ridge_map.clear()
      for vi = 0; vi < visible.length(); vi = vi + 1 {
        let fv = visible[vi].verts
        let base = vi * n
        for drop = 0; drop < n; drop = drop + 1 {
          let key = pack_ridge_u64(fv, drop, pack_mode)
          match packed_ridge_map.get(key) {
            Some(_) => packed_ridge_map.set(key, -1)
            None => packed_ridge_map.set(key, base + drop)
          }
        }
      }
      packed_ridge_map.each(fn(_key, val) {
        if val >= 0 {
          let vi = val / n
          let drop = val % n
          let cand_verts = make_sorted_facet_verts(
            visible[vi].verts,
            drop,
            p_idx,
          )
          match
            build_facet_if_nondegenerate(cand_verts, x_vecs, hfs, a_buf, b_buf) {
            Some(nf) => new_facets.push(nf)
            None => ()
          }
        }
      })
    } else {
      ridge_map.clear()
      for vi = 0; vi < visible.length(); vi = vi + 1 {
        let fv = visible[vi].verts
        let base = vi * n
        for drop = 0; drop < n; drop = drop + 1 {
          let key = make_ridge_key(fv, drop)
          match ridge_map.get(key) {
            Some(_) => ridge_map.set(key, -1)
            None => ridge_map.set(key, base + drop)
          }
        }
      }
      ridge_map.each(fn(_key, val) {
        if val >= 0 {
          let vi = val / n
          let drop = val % n
          let cand_verts = make_sorted_facet_verts(
            visible[vi].verts,
            drop,
            p_idx,
          )
          match
            build_facet_if_nondegenerate(cand_verts, x_vecs, hfs, a_buf, b_buf) {
            Some(nf) => new_facets.push(nf)
            None => ()
          }
        }
      })
    }
    if new_facets.is_empty() {
      raise SolverFailed(
        "convex hull construction failed to create valid horizon facets for entry index \{p_idx}",
      )
    }
    // Reassign orphan outside points from removed visible facets only to new facets,
    // immediately discarding any point now above or on the lower hull.
    if reassign_orphans {
      let n_new = new_facets.length()
      for vf in visible {
        for q in vf.outside {
          if q == p_idx {
            continue
          }
          let x_q = x_vecs[q]
          let y_q = hfs[q]
          let mut best_nf : Int32 = -1
          let mut best_d = -1.0e-11
          for ni = 0; ni < n_new; ni = ni + 1 {
            let d = y_q - dot_fixed(x_q, new_facets[ni].dmu)
            if d < best_d {
              best_d = d
              best_nf = ni
            }
          }
          if best_nf >= 0 {
            let nf = new_facets[best_nf]
            nf.outside.push(q)
            if best_d < nf.furthest_delta ||
              (
                best_d == nf.furthest_delta &&
                (nf.furthest_pt < 0 || q < nf.furthest_pt)
              ) {
              nf.furthest_delta = best_d
              nf.furthest_pt = q
            }
          }
        }
      }
    }
    for nf in new_facets {
      kept.push(nf)
    }
    let tmp = facets
    facets = kept
    kept = tmp
    true
  }

  // Quickhull main loop: repeatedly insert the deepest outside point below any active facet.
  while true {
    let mut best_fi : Int32 = -1
    let mut best_delta = 0.0
    for fi = 0; fi < facets.length(); fi = fi + 1 {
      let f = facets[fi]
      if !f.outside.is_empty() && f.furthest_delta < best_delta {
        best_delta = f.furthest_delta
        best_fi = fi
      }
    }
    if best_fi < 0 {
      break
    }
    let p_idx = facets[best_fi].furthest_pt
    if !insert_point(p_idx, 1.0e-11, true) {
      // Degenerate numerical tie guard: remove p_idx from best_fi.outside and refresh furthest.
      let f = facets[best_fi]
      let next_out : Array[Int32] = []
      let mut nf_pt : Int32 = -1
      let mut nf_delta = 0.0
      for q in f.outside {
        if q != p_idx {
          let d = hfs[q] - dot_fixed(x_vecs[q], f.dmu)
          if d < -1.0e-11 {
            next_out.push(q)
            if d < nf_delta {
              nf_delta = d
              nf_pt = q
            }
          }
        }
      }
      f.outside.clear()
      for q in next_out {
        f.outside.push(q)
      }
      f.furthest_pt = nf_pt
      f.furthest_delta = nf_delta
    }
  }

  // Final verification sweep for full exactness on near-coplanar degeneracies.
  for _pass = 0; _pass < 2; _pass = _pass + 1 {
    let mut changed = false
    for p_idx in interior {
      let x_p = x_vecs[p_idx]
      let y_p = hfs[p_idx]
      let mut below = false
      for f in facets {
        if y_p - dot_fixed(x_p, f.dmu) < -1.0e-9 {
          below = true
          break
        }
      }
      if below {
        if insert_point(p_idx, 1.0e-9, false) {
          changed = true
        }
      }
    }
    if !changed {
      break
    }
  }

  Array::makei(facets.length(), fn(i) {
    let fv = facets[i].verts
    Array::makei(fv.length(), fn(j) { fv[j] })
  })
}

///|
/// Constructs a convex hull `PhaseDiagram` from a collection of `PhaseEntry` values.
///
/// Supports unary (N=1), binary (N=2 via Andrew's monotone chain), ternary (N=3),
/// quaternary (N=4), quinary (N=5), and general N-component chemical systems.
/// Raises `IncompleteSystem` if any element present lacks a pure elemental reference entry.
pub fn PhaseDiagram::build(
  entries : Array[PhaseEntry],
) -> PhaseDiagram raise ThermoError {
  if entries.is_empty() {
    raise InvalidEntry("cannot build phase diagram from empty entry list")
  }
  // Collect all unique elements and sort canonically by atomic number Z.
  let el_seen : Map[String, Bool] = Map([])
  let el_pairs : Array[(Int32, String)] = []
  for entry in entries {
    for sym in entry.composition.elements() {
      if !el_seen.contains(sym) {
        el_seen.set(sym, true)
        let z = @composition.lookup_element_property(sym).z catch { _ => 999 }
        el_pairs.push((z, sym))
      }
    }
  }
  el_pairs.sort_by(fn(a, b) {
    let cmp = a.0.compare(b.0)
    if cmp != 0 {
      cmp
    } else {
      a.1.compare(b.1)
    }
  })
  let n_el = el_pairs.length()
  let elements : Array[String] = Array::makei(n_el, fn(i) { el_pairs[i].1 })

  // Identify lowest-energy pure reference entry for each element.
  let element_refs : Array[Double] = Array::make(n_el, 0.0)
  let ref_indices : Array[Int32] = Array::make(n_el, -1)
  for k = 0; k < n_el; k = k + 1 {
    let el = elements[k]
    let mut best_idx : Int32 = -1
    let mut best_e = 0.0
    for i = 0; i < entries.length(); i = i + 1 {
      let comp = entries[i].composition
      if comp.num_elements() == 1 && comp.contains(el) {
        let e = entries[i].energy_per_atom_ev
        if best_idx < 0 || e < best_e {
          best_idx = i
          best_e = e
        }
      }
    }
    if best_idx < 0 {
      raise IncompleteSystem("missing pure reference entry for element '\{el}'")
    }
    element_refs[k] = best_e
    ref_indices[k] = best_idx
  }

  // Compute fractional compositions and formation energies for all entries.
  let m = entries.length()
  let x_vecs : Array[FixedArray[Double]] = Array::makei(m, fn(i) {
    entry_frac_fixed(entries[i].composition, elements)
  })
  let entry_energies : Array[Double] = Array::makei(m, fn(i) {
    entries[i].energy_per_atom_ev
  })
  let hfs : Array[Double] = Array::makei(m, fn(i) {
    let e_ref = dot_fixed_arr(x_vecs[i], element_refs)
    entry_energies[i] - e_ref
  })

  // O(M) quantized hash-bucket deduplication by composition, keeping lowest energy per atom.
  let unique_indices = deduplicate_compositions(x_vecs, entry_energies)

  // Keep only non-positive formation energy candidates (+ pure references).
  let candidates : Array[Int32] = []
  for idx in unique_indices {
    if hfs[idx] <= 1.0e-12 {
      candidates.push(idx)
    }
  }

  let simplices : Array[Array[Int32]] = if n_el == 1 {
    [[ref_indices[0]]]
  } else if n_el == 2 {
    build_binary_lower_hull(candidates, x_vecs, hfs)
  } else {
    build_nd_lower_hull(ref_indices, candidates, x_vecs, hfs)
  }

  // Collect sorted unique vertex indices appearing in the hull simplices.
  let is_stable_idx = FixedArray::make(m, false)
  let stable_indices : Array[Int32] = []
  for s in simplices {
    for idx in s {
      if !is_stable_idx[idx] {
        is_stable_idx[idx] = true
        stable_indices.push(idx)
      }
    }
  }
  stable_indices.sort()

  // Cache reduced formulas for stable hull vertices (avoids repeated formula formatting during evaluate).
  let stable_formulas : Array[String] = Array::make(m, "")
  for idx in stable_indices {
    stable_formulas[idx] = entries[idx].composition.reduced_formula()
  }

  // Precompute per-facet axis-aligned composition bounding boxes and N x N matrix inverses.
  let n_facets = simplices.length()
  let facet_min_x = FixedArray::make(n_facets * n_el, 0.0)
  let facet_max_x = FixedArray::make(n_facets * n_el, 0.0)
  let facet_inv_a = FixedArray::make(n_facets * n_el * n_el, 0.0)
  let facet_valid = FixedArray::make(n_facets, false)
  let a_buf = FixedArray::make(n_el * n_el, 0.0)
  let inv_buf = FixedArray::make(n_el * n_el, 0.0)
  let nn = n_el * n_el
  for fi = 0; fi < n_facets; fi = fi + 1 {
    let s = simplices[fi]
    let bbox_off = fi * n_el
    let xv0 = x_vecs[s[0]]
    for k = 0; k < n_el; k = k + 1 {
      let v = xv0[k]
      facet_min_x[bbox_off + k] = v
      facet_max_x[bbox_off + k] = v
    }
    for j = 1; j < n_el; j = j + 1 {
      let xv = x_vecs[s[j]]
      for k = 0; k < n_el; k = k + 1 {
        let v = xv[k]
        if v < facet_min_x[bbox_off + k] {
          facet_min_x[bbox_off + k] = v
        }
        if v > facet_max_x[bbox_off + k] {
          facet_max_x[bbox_off + k] = v
        }
      }
    }
    facet_valid[fi] = invert_simplex_matrix(
      s,
      x_vecs,
      n_el,
      a_buf,
      inv_buf,
      facet_inv_a,
      fi * nn,
    )
  }

  {
    elements,
    entries: entries.copy(),
    element_refs,
    stable_indices,
    simplices,
    entry_hfs: hfs,
    entry_x_vecs: x_vecs,
    stable_formulas,
    facet_min_x,
    facet_max_x,
    facet_inv_a,
    facet_valid,
  }
}

///|
/// Computes the formation energy per atom (eV/atom) of `entry` relative to the
/// elemental reference energies stored in `self`.
pub fn PhaseDiagram::formation_energy(
  self : PhaseDiagram,
  entry : PhaseEntry,
) -> Double raise ThermoError {
  let n_el = self.elements.length()
  let mut sum_frac = 0.0
  let mut e_ref = 0.0
  for k = 0; k < n_el; k = k + 1 {
    let f = entry.composition.atomic_fraction(self.elements[k])
    sum_frac = sum_frac + f
    e_ref = e_ref + f * self.element_refs[k]
  }
  if (sum_frac - 1.0).abs() > 1.0e-8 {
    // Check which element is outside the phase diagram system.
    for el in entry.composition.elements() {
      let mut present = false
      for sys_el in self.elements {
        if sys_el == el {
          present = true
          break
        }
      }
      if !present {
        raise IncompleteSystem(
          "entry '\{entry.name}' contains element '\{el}' not in phase diagram",
        )
      }
    }
    raise InvalidEntry("entry '\{entry.name}' atomic fractions do not sum to 1")
  }
  entry.energy_per_atom_ev - e_ref
}

///|
/// Fast internal stability evaluator using precomputed per-facet bounding boxes and
/// flat N x N matrix inverses with O(1) AABB early rejection and early-exit mat-vec.
fn PhaseDiagram::evaluate_fast(
  self : PhaseDiagram,
  entry : PhaseEntry,
  x_target : FixedArray[Double],
  hf : Double,
  cached_formula : String,
  tol : Double,
  allow_negative : Bool,
  w_buf : FixedArray[Double],
) -> HullStability raise ThermoError {
  let n = self.elements.length()
  let n_facets = self.simplices.length()
  let nn = n * n
  let fast_tol = 1.0e-9

  // Fast pass: AABB early rejection + early-exit O(N^2) mat-vec on precomputed inv_A.
  let mut chosen_fi : Int32 = -1
  for fi = 0; fi < n_facets; fi = fi + 1 {
    if !self.facet_valid[fi] {
      continue
    }
    let bbox_off = fi * n
    let mut in_bbox = true
    for k = 0; k < n; k = k + 1 {
      let xk = x_target[k]
      if xk < self.facet_min_x[bbox_off + k] - fast_tol ||
        xk > self.facet_max_x[bbox_off + k] + fast_tol {
        in_bbox = false
        break
      }
    }
    if !in_bbox {
      continue
    }
    let inv_off = fi * nn
    let mut valid_weights = true
    for j = 0; j < n; j = j + 1 {
      let row_off = inv_off + j * n
      let mut wj = 0.0
      for k = 0; k < n; k = k + 1 {
        wj = wj + self.facet_inv_a[row_off + k] * x_target[k]
      }
      if wj < -fast_tol || wj.is_nan() || wj.is_inf() {
        valid_weights = false
        break
      }
      w_buf[j] = wj
    }
    if valid_weights {
      chosen_fi = fi
      break
    }
  }

  // Fallback pass for points with slight numerical noise in [-1e-6, -1e-9) or outside hull.
  if chosen_fi < 0 {
    let mut best_fi : Int32 = -1
    let mut best_min_w = -1.0e300
    let cand_w = FixedArray::make(n, 0.0)
    for fi = 0; fi < n_facets; fi = fi + 1 {
      if !self.facet_valid[fi] {
        continue
      }
      let inv_off = fi * nn
      let mut ok = true
      let mut min_w = 1.0e300
      for j = 0; j < n; j = j + 1 {
        let row_off = inv_off + j * n
        let mut wj = 0.0
        for k = 0; k < n; k = k + 1 {
          wj = wj + self.facet_inv_a[row_off + k] * x_target[k]
        }
        if wj.is_nan() || wj.is_inf() {
          ok = false
          break
        }
        cand_w[j] = wj
        if wj < min_w {
          min_w = wj
        }
      }
      if ok && min_w > best_min_w {
        best_min_w = min_w
        best_fi = fi
        for j = 0; j < n; j = j + 1 {
          w_buf[j] = cand_w[j]
        }
      }
    }
    if best_fi < 0 {
      raise SolverFailed(
        "failed to find enclosing hull simplex for '\{entry.name}'",
      )
    }
    if best_min_w < -1.0e-6 {
      raise SolverFailed(
        "composition of '\{entry.name}' could not be enclosed by any hull simplex (min weight \{best_min_w})",
      )
    }
    chosen_fi = best_fi
  }

  let simplex = self.simplices[chosen_fi]

  // Clamp numerical noise near zero and renormalize weights to sum to 1.
  let mut w_sum = 0.0
  for j = 0; j < n; j = j + 1 {
    let wj = if w_buf[j] < 1.0e-9 { 0.0 } else { w_buf[j] }
    w_buf[j] = wj
    w_sum = w_sum + wj
  }
  if w_sum <= 0.0 {
    raise SolverFailed("degenerate barycentric weights for '\{entry.name}'")
  }
  let inv_w_sum = 1.0 / w_sum

  // Compute hull formation energy and assemble decomposition products using precomputed hfs/formulas.
  let mut hull_hf = 0.0
  let decomposition : Array[DecompositionProduct] = []
  for j = 0; j < n; j = j + 1 {
    let wj = w_buf[j] * inv_w_sum
    if wj > 1.0e-9 {
      let v_idx = simplex[j]
      let v = self.entries[v_idx]
      let v_hf = self.entry_hfs[v_idx]
      hull_hf = hull_hf + wj * v_hf
      let v_formula = if !self.stable_formulas[v_idx].is_empty() {
        self.stable_formulas[v_idx]
      } else {
        v.composition.reduced_formula()
      }
      decomposition.push({
        entry_name: v.name,
        formula: v_formula,
        atomic_fraction: wj,
      })
    }
  }
  if decomposition.length() > 1 {
    decomposition.sort_by(fn(a, b) {
      let diff = b.atomic_fraction - a.atomic_fraction
      if diff.abs() > 1.0e-12 {
        b.atomic_fraction.compare(a.atomic_fraction)
      } else {
        a.entry_name.compare(b.entry_name)
      }
    })
  }

  let distance_to_hull_ev_atom = hf - hull_hf
  let e_above_hull_ev_atom = if allow_negative || distance_to_hull_ev_atom > 0.0 {
    distance_to_hull_ev_atom
  } else {
    0.0
  }
  let is_stable = distance_to_hull_ev_atom <= tol
  let formula = if !cached_formula.is_empty() {
    cached_formula
  } else {
    entry.composition.reduced_formula()
  }
  {
    entry_name: entry.name,
    formula,
    formation_energy_ev_atom: hf,
    e_above_hull_ev_atom,
    distance_to_hull_ev_atom,
    is_stable,
    decomposition,
  }
}

///|
/// Evaluates the stability of `entry` against the convex hull phase diagram `self`,
/// returning its formation energy, signed hull distance (`distance_to_hull_ev_atom = dHf - E_hull`),
/// energy above hull (`max(0, dHf - E_hull)` unless `allow_negative=true`, in which case the signed
/// value is preserved), stability flag (`distance_to_hull_ev_atom <= tol`), and exact decomposition
/// products.
pub fn PhaseDiagram::evaluate(
  self : PhaseDiagram,
  entry : PhaseEntry,
  tol~ : Double = 1.0e-7,
  allow_negative~ : Bool = false,
) -> HullStability raise ThermoError {
  if tol.is_nan() || tol.is_inf() || tol < 0.0 {
    raise InvalidParameter("tol must be finite and >= 0, got \{tol}")
  }
  // Compute x_target and formation energy in a single pass over elements.
  let n_el = self.elements.length()
  let x_target = FixedArray::make(n_el, 0.0)
  let mut sum_frac = 0.0
  let mut e_ref = 0.0
  for k = 0; k < n_el; k = k + 1 {
    let f = entry.composition.atomic_fraction(self.elements[k])
    x_target[k] = f
    sum_frac = sum_frac + f
    e_ref = e_ref + f * self.element_refs[k]
  }
  if (sum_frac - 1.0).abs() > 1.0e-8 {
    for el in entry.composition.elements() {
      let mut present = false
      for sys_el in self.elements {
        if sys_el == el {
          present = true
          break
        }
      }
      if !present {
        raise IncompleteSystem(
          "entry '\{entry.name}' contains element '\{el}' not in phase diagram",
        )
      }
    }
    raise InvalidEntry("entry '\{entry.name}' atomic fractions do not sum to 1")
  }
  let hf = entry.energy_per_atom_ev - e_ref
  let w_buf = FixedArray::make(n_el, 0.0)
  self.evaluate_fast(entry, x_target, hf, "", tol, allow_negative, w_buf)
}

///|
/// Returns the array of stable ground-state `PhaseEntry` vertices on the convex hull.
pub fn PhaseDiagram::stable_entries(self : PhaseDiagram) -> Array[PhaseEntry] {
  Array::makei(self.stable_indices.length(), fn(i) {
    self.entries[self.stable_indices[i]]
  })
}

///|
/// Evaluates convex hull stability for every entry in `self.entries`.
pub fn PhaseDiagram::all_stabilities(
  self : PhaseDiagram,
  tol~ : Double = 1.0e-7,
) -> Array[HullStability] raise ThermoError {
  if tol.is_nan() || tol.is_inf() || tol < 0.0 {
    raise InvalidParameter("tol must be finite and >= 0, got \{tol}")
  }
  let m = self.entries.length()
  let out : Array[HullStability] = Array(capacity=m)
  let w_buf = FixedArray::make(self.elements.length(), 0.0)
  for i = 0; i < m; i = i + 1 {
    out.push(
      self.evaluate_fast(
        self.entries[i],
        self.entry_x_vecs[i],
        self.entry_hfs[i],
        self.stable_formulas[i],
        tol,
        false,
        w_buf,
      ),
    )
  }
  out
}

///|
/// Returns the elemental chemical potential vertices `(element, mu_ev_per_atom)`
/// for every hull simplex facet touching the stable phase named `stable_entry_name`.
///
/// Each returned facet satisfies `sum_i x_i(phase) * mu_i = energy_per_atom_ev(phase)`
/// for all vertices of that facet.
pub fn PhaseDiagram::chemical_potentials(
  self : PhaseDiagram,
  stable_entry_name : String,
) -> Array[Array[(String, Double)]] raise ThermoError {
  let mut target_idx : Int32 = -1
  for idx in self.stable_indices {
    if self.entries[idx].name == stable_entry_name {
      target_idx = idx
      break
    }
  }
  if target_idx < 0 {
    raise InvalidEntry(
      "entry '\{stable_entry_name}' is not a stable vertex on the phase diagram hull",
    )
  }
  let n_el = self.elements.length()
  let result : Array[Array[(String, Double)]] = []
  for s in self.simplices {
    let mut contains_target = false
    for v in s {
      if v == target_idx {
        contains_target = true
        break
      }
    }
    if !contains_target {
      continue
    }
    if n_el == 1 {
      result.push([(self.elements[0], self.entries[s[0]].energy_per_atom_ev)])
      continue
    }
    let rows : Array[Array[Double]] = Array::makei(n_el, fn(r) {
      entry_frac_vec(self.entries[s[r]].composition, self.elements)
    })
    let rhs : Array[Double] = Array::makei(n_el, fn(r) {
      self.entries[s[r]].energy_per_atom_ev
    })
    let mat = @matrix.Matrix::from_rows(rows) catch {
      _ => raise SolverFailed("failed to construct chemical potential matrix")
    }
    let mu = @linalg.solve(mat, rhs) catch {
      _ => raise SolverFailed("failed to solve chemical potential system")
    }
    let pairs : Array[(String, Double)] = Array::makei(n_el, fn(k) {
      (self.elements[k], mu[k])
    })
    result.push(pairs)
  }
  result
}

///|
/// Solves for barycentric weights `w` such that `sum_j w_j * vecs[simplex[j]] = target`.
fn solve_barycentric_weights_vecs(
  simplex : Array[Int32],
  vecs : Array[FixedArray[Double]],
  target : FixedArray[Double],
) -> Array[Double]? {
  let n = target.length()
  if n == 1 {
    return Some([1.0])
  }
  if n == 2 {
    let x0 = vecs[simplex[0]][0]
    let x1 = vecs[simplex[1]][0]
    let denom = x1 - x0
    if denom.abs() <= 1.0e-12 {
      return None
    }
    let w1 = (target[0] - x0) / denom
    let w0 = 1.0 - w1
    return Some([w0, w1])
  }
  let rows : Array[Array[Double]] = Array::makei(n, fn(r) {
    Array::makei(n, fn(c) { vecs[simplex[c]][r] })
  })
  let mat = @matrix.Matrix::from_rows(rows) catch { _ => return None }
  let target_arr = Array::makei(n, fn(k) { target[k] })
  let w = @linalg.solve(mat, target_arr) catch { _ => return None }
  for j = 0; j < n; j = j + 1 {
    if w[j].is_nan() || w[j].is_inf() {
      return None
    }
  }
  Some(w)
}

///|
/// A single phase projected into an open-element grand potential space at fixed `mu_open_ev`.
#derive(Eq, Debug)
pub struct GrandPotentialEntry {
  name : String
  composition : @composition.Composition
  grand_potential_ev_per_non_open : Double
  open_fraction_per_non_open : Double
}

///|
/// Result of an open-element grand potential stability analysis at fixed `mu_open_ev`.
#derive(Eq, Debug)
pub struct GrandPotentialResult {
  open_element : String
  mu_open_ev : Double
  stable_phases : Array[GrandPotentialEntry]
  entries : Array[GrandPotentialEntry]
}

///|
/// Computes open-element grand potential stability at fixed chemical potential `mu_open_ev` (eV/atom).
///
/// For every entry containing non-open elements, computes the grand potential normalized per
/// non-open atom:
/// `Phi = (E_tot - N_open * mu_open) / N_closed = (e_atom - x_open * mu_open) / (1 - x_open)`
/// and builds the lower convex hull in the `(N - 1)`-component closed-element composition space
/// to identify all thermodynamically stable phases (within `tol` eV per non-open atom).
pub fn PhaseDiagram::grand_potential(
  self : PhaseDiagram,
  open_element : String,
  mu_open_ev : Double,
  tol~ : Double = 1.0e-7,
) -> GrandPotentialResult raise ThermoError {
  if mu_open_ev.is_nan() || mu_open_ev.is_inf() {
    raise InvalidParameter("mu_open_ev must be finite, got \{mu_open_ev}")
  }
  if tol.is_nan() || tol.is_inf() || tol < 0.0 {
    raise InvalidParameter("tol must be finite and >= 0, got \{tol}")
  }
  let open_sym = @composition.lookup_element_property(open_element).symbol catch {
      _ => open_element
    }
  let mut has_open = false
  let closed_elements : Array[String] = []
  for el in self.elements {
    if el == open_sym {
      has_open = true
    } else {
      closed_elements.push(el)
    }
  }
  if !has_open {
    raise IncompleteSystem(
      "open element '\{open_element}' is not present in phase diagram",
    )
  }
  let n_closed = closed_elements.length()
  if n_closed == 0 {
    raise IncompleteSystem(
      "cannot construct grand potential diagram with no closed elements",
    )
  }

  let gp_entries : Array[GrandPotentialEntry] = []
  let y_vecs : Array[FixedArray[Double]] = []
  let phis : Array[Double] = []
  for entry in self.entries {
    let x_open = entry.composition.atomic_fraction(open_sym)
    let x_closed = 1.0 - x_open
    if x_closed <= 1.0e-12 {
      continue
    }
    let phi = (entry.energy_per_atom_ev - x_open * mu_open_ev) / x_closed
    let open_frac = x_open / x_closed
    gp_entries.push({
      name: entry.name,
      composition: entry.composition,
      grand_potential_ev_per_non_open: phi,
      open_fraction_per_non_open: open_frac,
    })
    let y = FixedArray::makei(n_closed, fn(k) {
      entry.composition.atomic_fraction(closed_elements[k]) / x_closed
    })
    y_vecs.push(y)
    phis.push(phi)
  }
  let m = gp_entries.length()
  if m == 0 {
    raise IncompleteSystem(
      "no entries containing non-open elements in phase diagram",
    )
  }

  let stable_phases : Array[GrandPotentialEntry] = []
  if n_closed == 1 {
    let mut min_phi = phis[0]
    for i = 1; i < m; i = i + 1 {
      if phis[i] < min_phi {
        min_phi = phis[i]
      }
    }
    for i = 0; i < m; i = i + 1 {
      if phis[i] - min_phi <= tol {
        stable_phases.push(gp_entries[i])
      }
    }
  } else {
    // Identify lowest grand potential at each pure closed-element corner.
    let closed_refs : Array[Double] = Array::make(n_closed, 0.0)
    let closed_ref_indices : Array[Int32] = Array::make(n_closed, -1)
    for k = 0; k < n_closed; k = k + 1 {
      let mut best_idx : Int32 = -1
      let mut best_phi = 0.0
      for i = 0; i < m; i = i + 1 {
        if y_vecs[i][k] > 1.0 - 1.0e-11 {
          if best_idx < 0 || phis[i] < best_phi {
            best_idx = i
            best_phi = phis[i]
          }
        }
      }
      if best_idx < 0 {
        raise IncompleteSystem(
          "missing reference entry for closed element '\{closed_elements[k]}'",
        )
      }
      closed_refs[k] = best_phi
      closed_ref_indices[k] = best_idx
    }

    // Shift grand potentials by the affine corner plane so corners have dphi == 0.
    let dphis : Array[Double] = Array::makei(m, fn(i) {
      phis[i] - dot_fixed_arr(y_vecs[i], closed_refs)
    })

    // O(M) deduplication of identical closed-element compositions, keeping lowest grand potential.
    let unique_indices = deduplicate_compositions(y_vecs, phis)

    let candidates : Array[Int32] = []
    for idx in unique_indices {
      if dphis[idx] <= 1.0e-12 {
        candidates.push(idx)
      }
    }

    let simplices : Array[Array[Int32]] = if n_closed == 2 {
      build_binary_lower_hull(candidates, y_vecs, dphis)
    } else {
      build_nd_lower_hull(closed_ref_indices, candidates, y_vecs, dphis)
    }

    // Evaluate every non-open entry against the closed-space grand potential hull.
    for i = 0; i < m; i = i + 1 {
      let mut best_simplex : Array[Int32]? = None
      let mut best_weights : Array[Double]? = None
      let mut best_min_w = -1.0e300
      for s in simplices {
        match solve_barycentric_weights_vecs(s, y_vecs, y_vecs[i]) {
          Some(w) => {
            let mut min_w = w[0]
            for j = 1; j < w.length(); j = j + 1 {
              if w[j] < min_w {
                min_w = w[j]
              }
            }
            if min_w > best_min_w {
              best_min_w = min_w
              best_simplex = Some(s)
              best_weights = Some(w)
            }
          }
          None => ()
        }
      }
      let (simplex, raw_weights) = match (best_simplex, best_weights) {
        (Some(s), Some(w)) =>
          if best_min_w < -1.0e-6 {
            raise SolverFailed(
              "grand potential hull failed to enclose entry '\{gp_entries[i].name}'",
            )
          } else {
            (s, w)
          }
        _ =>
          raise SolverFailed(
            "grand potential hull failed to find simplex for entry '\{gp_entries[i].name}'",
          )
      }
      let n = simplex.length()
      let mut w_sum = 0.0
      let weights : Array[Double] = Array::make(n, 0.0)
      for j = 0; j < n; j = j + 1 {
        let wj = if raw_weights[j] < 1.0e-9 { 0.0 } else { raw_weights[j] }
        weights[j] = wj
        w_sum = w_sum + wj
      }
      if w_sum <= 0.0 {
        raise SolverFailed(
          "degenerate barycentric weights for grand potential entry '\{gp_entries[i].name}'",
        )
      }
      let mut hull_dphi = 0.0
      for j = 0; j < n; j = j + 1 {
        hull_dphi = hull_dphi + weights[j] / w_sum * dphis[simplex[j]]
      }
      let above_hull = dphis[i] - hull_dphi
      if above_hull <= tol {
        stable_phases.push(gp_entries[i])
      }
    }
  }

  { open_element: open_sym, mu_open_ev, stable_phases, entries: gp_entries, }
}

///|
/// One constant-voltage two-phase intercalation plateau along `A_x Host`.
#derive(Eq, Debug)
pub struct VoltageStep {
  voltage_v : Double
  x_low : Double
  x_high : Double
  capacity_mah_g : Double
  phase_low : String
  phase_high : String
}

///|
/// Intercalation voltage profile along the pseudo-binary line `A_x Host` (`x >= 0`).
///
/// Gravimetric capacities (`capacity_mah_g`, `total_capacity_mah_g`, in mAh/g) and specific
/// energy (`total_energy_wh_kg`, in Wh/kg) are normalized per gram of the fully discharged
/// (intercalated) formula unit `A_{x_max} Host`, following the standard battery-electrode
/// convention (e.g., 169.9 mAh/g for LiFePO4), scaled by the working-ion valence `ion_charge` (`z`).
#derive(Eq, Debug)
pub struct VoltageProfile {
  working_ion : String
  ion_charge : Int32
  host_formula : String
  steps : Array[VoltageStep]
  average_voltage_v : Double
  total_capacity_mah_g : Double
  total_energy_wh_kg : Double
}

///|
fn default_working_ion_charge(ion_sym : String) -> Int32? {
  match ion_sym {
    "Li" | "Na" | "K" | "Rb" | "Cs" | "H" | "Ag" | "Cu" => Some(1)
    "Mg" | "Ca" | "Zn" | "Sr" | "Ba" => Some(2)
    "Al" | "Y" => Some(3)
    _ => None
  }
}

///|
/// Computes the exact 0 K Nernst intercalation voltage profile along the pseudo-binary line
/// `A_x Host` (`x >= 0`) from a `PhaseDiagram`.
///
/// Extracts all entries whose non-ion elemental ratios match `host_composition`, builds the
/// 1D lower convex hull of total energy `E(x)` per formula unit of `host_composition`, and
/// computes each monotonically decreasing two-phase voltage plateau for working ion charge `z`:
/// `V_i = -(E(x_{i+1}) - E(x_i) - (x_{i+1} - x_i) * mu_ion^0) / (z * (x_{i+1} - x_i))`
/// along with gravimetric capacity normalized per discharged formula unit `A_{x_max} Host`:
/// `Delta Q_i = z * (x_{i+1} - x_i) * F / (3.6 * M(A_{x_max} Host))` (mAh/g)
/// and specific energy `sum_i V_i * Delta Q_i` (Wh/kg).
///
/// If `ion_charge` is omitted, auto-resolves common monovalent (`Li`, `Na`, `K`, `Rb`, `Cs`,
/// `H`, `Ag`, `Cu` -> 1; pass `ion_charge=2` explicitly for `Cu^2+` systems), divalent (`Mg`,
/// `Ca`, `Zn`, `Sr`, `Ba` -> 2), and trivalent (`Al`, `Y` -> 3) working ions, raising
/// `InvalidParameter` for any other working ion.
/// If `ion_ref_energy_ev` is omitted, uses the pure elemental reference energy of `working_ion`
/// stored in `pd`.
pub fn compute_voltage_profile(
  pd : PhaseDiagram,
  working_ion : String,
  host_composition : @composition.Composition,
  ion_ref_energy_ev? : Double,
  ion_charge? : Int32,
) -> VoltageProfile raise ThermoError {
  let ion_prop = @composition.lookup_element_property(working_ion) catch {
    @composition.UnknownElement(msg)
    | @composition.InvalidFormula(msg)
    | @composition.InvalidAmount(msg)
    | @composition.UnbalancedBatch(msg)
    | @composition.InvalidParameter(msg) =>
      raise InvalidParameter("invalid working ion '\{working_ion}': \{msg}")
  }
  let ion_sym = ion_prop.symbol
  if host_composition.contains(ion_sym) {
    raise InvalidParameter(
      "host_composition '\{host_composition.reduced_formula()}' must not contain working ion '\{ion_sym}'",
    )
  }
  let z_charge : Int32 = match ion_charge {
    Some(z) => {
      if z <= 0 {
        raise InvalidParameter("ion_charge must be strictly positive, got \{z}")
      }
      z
    }
    None =>
      match default_working_ion_charge(ion_sym) {
        Some(z) => z
        None =>
          raise InvalidParameter(
            "unknown working ion valence for '\{ion_sym}'; specify ion_charge explicitly",
          )
      }
  }
  let z_d = z_charge.to_double()
  let mu_ion_ref = match ion_ref_energy_ev {
    Some(v) => {
      if v.is_nan() || v.is_inf() {
        raise InvalidParameter("ion_ref_energy_ev must be finite, got \{v}")
      }
      v
    }
    None => {
      let mut found_ref : Double? = None
      for k = 0; k < pd.elements.length(); k = k + 1 {
        if pd.elements[k] == ion_sym {
          found_ref = Some(pd.element_refs[k])
          break
        }
      }
      match found_ref {
        Some(r) => r
        None =>
          raise IncompleteSystem(
            "working ion '\{ion_sym}' is not in phase diagram and ion_ref_energy_ev was not provided",
          )
      }
    }
  }

  let host_entries = host_composition.entries()
  let n_host_atoms = host_composition.total_atoms()
  let host_fracs : Array[(String, Double)] = Array::makei(
    host_entries.length(),
    fn(i) { (host_entries[i].0, host_entries[i].1 / n_host_atoms) },
  )

  // Extract all entries lying on A_x Host (x >= 0).
  let raw_pts : Array[(Double, Double, String)] = []
  for entry in pd.entries {
    let comp = entry.composition
    let mut foreign = false
    for el in comp.elements() {
      if el != ion_sym && !host_composition.contains(el) {
        foreign = true
        break
      }
    }
    if foreign {
      continue
    }
    let n_ion = comp.amount(ion_sym)
    let n_tot = comp.total_atoms()
    let n_non_ion = n_tot - n_ion
    if n_non_ion <= 1.0e-12 {
      continue
    }
    let mut matches_host = true
    for pair in host_fracs {
      let f = comp.amount(pair.0) / n_non_ion
      if (f - pair.1).abs() > 1.0e-8 {
        matches_host = false
        break
      }
    }
    if !matches_host {
      continue
    }
    let x = n_ion * n_host_atoms / n_non_ion
    let e_per_host_fu = entry.energy_per_atom_ev * (n_host_atoms + x)
    raw_pts.push((x, e_per_host_fu, entry.name))
  }

  let host_formula = host_composition.reduced_formula()
  if raw_pts.length() < 2 {
    raise IncompleteSystem(
      "need at least two intercalation entries along '\{ion_sym}_x \{host_formula}'",
    )
  }

  // Sort by ascending x, then ascending E(x), and deduplicate identical x keeping lowest energy.
  raw_pts.sort_by(fn(a, b) {
    if (a.0 - b.0).abs() > 1.0e-10 {
      a.0.compare(b.0)
    } else {
      a.1.compare(b.1)
    }
  })
  let unique_pts : Array[(Double, Double, String)] = []
  for pt in raw_pts {
    if unique_pts.is_empty() {
      unique_pts.push(pt)
    } else {
      let last = unique_pts[unique_pts.length() - 1]
      if (pt.0 - last.0).abs() <= 1.0e-10 {
        if pt.1 < last.1 {
          unique_pts[unique_pts.length() - 1] = pt
        }
      } else {
        unique_pts.push(pt)
      }
    }
  }
  if unique_pts.length() < 2 {
    raise IncompleteSystem(
      "need at least two distinct intercalation compositions along '\{ion_sym}_x \{host_formula}'",
    )
  }

  // Build 1D lower convex hull of E(x) using Andrew's monotone chain.
  let hull : Array[(Double, Double, String)] = []
  for pt in unique_pts {
    while hull.length() >= 2 {
      let m = hull.length()
      let a = hull[m - 2]
      let b = hull[m - 1]
      let cross = (b.0 - a.0) * (pt.1 - a.1) - (b.1 - a.1) * (pt.0 - a.0)
      if cross <= 1.0e-12 {
        let _ = hull.pop()
      } else {
        break
      }
    }
    hull.push(pt)
  }

  let x_min = hull[0].0
  let e_min = hull[0].1
  let x_max = hull[hull.length() - 1].0
  let e_max = hull[hull.length() - 1].1
  let total_dx = x_max - x_min
  if total_dx <= 1.0e-12 {
    raise IncompleteSystem(
      "degenerate intercalation composition span along '\{ion_sym}_x \{host_formula}'",
    )
  }

  // Discharged formula unit molar mass M(A_{x_max} Host) in g/mol.
  let m_discharged = host_composition.molar_mass() +
    x_max * ion_prop.atomic_weight
  let cap_factor = z_d * FARADAY_C_MOL / (3.6 * m_discharged)

  let steps : Array[VoltageStep] = Array(capacity=hull.length() - 1)
  let mut total_energy_wh_kg = 0.0
  for i = 0; i + 1 < hull.length(); i = i + 1 {
    let x_low = hull[i].0
    let e_low = hull[i].1
    let phase_low = hull[i].2
    let x_high = hull[i + 1].0
    let e_high = hull[i + 1].1
    let phase_high = hull[i + 1].2
    let dx = x_high - x_low
    let voltage_v = -(e_high - e_low - dx * mu_ion_ref) / (z_d * dx)
    let capacity_mah_g = dx * cap_factor
    total_energy_wh_kg = total_energy_wh_kg + voltage_v * capacity_mah_g
    steps.push({
      voltage_v,
      x_low,
      x_high,
      capacity_mah_g,
      phase_low,
      phase_high,
    })
  }

  let average_voltage_v = -(e_max - e_min - total_dx * mu_ion_ref) /
    (z_d * total_dx)
  let total_capacity_mah_g = total_dx * cap_factor
  {
    working_ion: ion_sym,
    ion_charge: z_charge,
    host_formula,
    steps,
    average_voltage_v,
    total_capacity_mah_g,
    total_energy_wh_kg,
  }
}
