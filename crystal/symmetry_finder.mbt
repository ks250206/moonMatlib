///|
/// Crystallographic cell reduction (Krivy-Gruber / Grosse-Kunstleve Niggli reduction),
/// primitive cell extraction, lattice holohedry search, P1 symmetry operation detection,
/// 32 point-group classification, and exact 230 space-group / Hall setting identification.

///|
/// Result of automatic space-group detection from an arbitrary (e.g. P1) crystal structure.
#derive(Debug)
pub struct SymmetryDataset {
  space_group : SpaceGroup
  number : Int32
  hall_number : Int32
  hm_symbol : String
  hall : String
  point_group : String
  /// Full symmetry operations detected in the input structure's cell basis.
  operations : Array[SymOp]
  /// Unimodular or centering transformation `P` (column convention: `M_std = P^T * M_in`,
  /// `x_std = P^{-1} * x_in + origin_shift`). Stored row-major as 9 Doubles.
  basis_transform : FixedArray[Double]
  /// Origin shift `s` in the standardized cell fractional coordinates: `x_std = P^{-1} x_in + s`.
  origin_shift : Vec3
  /// Standardized conventional lattice matching `space_group`.
  standard_lattice : Lattice
  /// Mapping from each expanded input site index to its asymmetric-unit orbit index (`0..k-1`).
  equivalent_atoms : Array[Int32]
  /// Symmetry-averaged asymmetric unit sites in the standardized cell.
  asymmetric_sites : Array[Site]
  /// Wyckoff labels (e.g. `"8a"`, `"12c"`) for each site in `asymmetric_sites`.
  wyckoff_labels : Array[String]
}

// ---------------------------------------------------------------------------
// 3x3 integer & double matrix utilities (column convention: M_new = P^T * M)
// ---------------------------------------------------------------------------

///|
fn int_mat3_identity() -> FixedArray[Int32] {
  [1, 0, 0, 0, 1, 0, 0, 0, 1]
}

///|
fn int_mat3_mul(
  a : FixedArray[Int32],
  b : FixedArray[Int32],
) -> FixedArray[Int32] {
  let c = FixedArray::make(9, 0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      c[i * 3 + j] = a[i * 3 + 0] * b[0 * 3 + j] +
        a[i * 3 + 1] * b[1 * 3 + j] +
        a[i * 3 + 2] * b[2 * 3 + j]
    }
  }
  c
}

///|
fn int_mat3_det(m : FixedArray[Int32]) -> Int32 {
  m[0] * (m[4] * m[8] - m[5] * m[7]) -
  m[1] * (m[3] * m[8] - m[5] * m[6]) +
  m[2] * (m[3] * m[7] - m[4] * m[6])
}

///|
fn int_mat3_inv_unimodular(
  m : FixedArray[Int32],
) -> FixedArray[Int32] raise CrystalError {
  let d = int_mat3_det(m)
  if d != 1 && d != -1 {
    raise InvalidSymOp("expected unimodular 3x3 integer matrix, got det=\{d}")
  }
  let inv = FixedArray::make(9, 0)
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
fn int_mat3_to_double(m : FixedArray[Int32]) -> FixedArray[Double] {
  let out = FixedArray::make(9, 0.0)
  for i = 0; i < 9; i = i + 1 {
    out[i] = m[i].to_double()
  }
  out
}

///|
fn dbl_mat3_mul(
  a : FixedArray[Double],
  b : FixedArray[Double],
) -> FixedArray[Double] {
  let c = FixedArray::make(9, 0.0)
  for i = 0; i < 3; i = i + 1 {
    for j = 0; j < 3; j = j + 1 {
      c[i * 3 + j] = a[i * 3 + 0] * b[0 * 3 + j] +
        a[i * 3 + 1] * b[1 * 3 + j] +
        a[i * 3 + 2] * b[2 * 3 + j]
    }
  }
  c
}

///|
fn dbl_mat3_transpose(a : FixedArray[Double]) -> FixedArray[Double] {
  [a[0], a[3], a[6], a[1], a[4], a[7], a[2], a[5], a[8]]
}

///|
fn dbl_mat3_vec(m : FixedArray[Double], v : Vec3) -> Vec3 {
  Vec3::new(
    m[0] * v.x + m[1] * v.y + m[2] * v.z,
    m[3] * v.x + m[4] * v.y + m[5] * v.z,
    m[6] * v.x + m[7] * v.y + m[8] * v.z,
  )
}

///|
fn int_mat3_vec_int(
  m : FixedArray[Int32],
  v : FixedArray[Int32],
) -> FixedArray[Int32] {
  [
    m[0] * v[0] + m[1] * v[1] + m[2] * v[2],
    m[3] * v[0] + m[4] * v[1] + m[5] * v[2],
    m[6] * v[0] + m[7] * v[1] + m[8] * v[2],
  ]
}

///|
/// Computes `P^T * G * P` for metric tensor `G` and column-convention basis change `P`.
fn transform_metric(
  g : FixedArray[Double],
  p : FixedArray[Double],
) -> FixedArray[Double] {
  dbl_mat3_mul(dbl_mat3_transpose(p), dbl_mat3_mul(g, p))
}

///|
/// Transforms row-vector lattice `M` by column-convention matrix `P`: `M_new = P^T * M`.
fn transform_lattice_by_p(
  lattice : Lattice,
  p : FixedArray[Double],
) -> Lattice raise CrystalError {
  let m = dbl_mat3_mul(dbl_mat3_transpose(p), lattice.matrix)
  Lattice::from_vectors(
    Vec3::new(m[0], m[1], m[2]),
    Vec3::new(m[3], m[4], m[5]),
    Vec3::new(m[6], m[7], m[8]),
  )
}

// ---------------------------------------------------------------------------
// 1. Krivy-Gruber (1976) / Grosse-Kunstleve et al. (2004) Niggli Reduction
// ---------------------------------------------------------------------------

///|
/// Performs Krivy-Gruber / Grosse-Kunstleve Niggli reduction on `lattice`.
/// Returns `(reduced_lattice, P)` where `P` is a unimodular integer matrix (`det(P) = +1`,
/// column convention) such that `reduced_lattice.matrix = P^T * lattice.matrix` and
/// fractional coordinates transform via `x_niggli = P^{-1} * x`.
pub fn niggli_reduce(
  lattice : Lattice,
  eps_rel~ : Double = 1.0e-5,
) -> (Lattice, FixedArray[Int32]) raise CrystalError {
  let g0 = lattice.metric
  let eps = eps_rel * @math.pow(lattice.volume, 2.0 / 3.0)
  let mut p = int_mat3_identity()
  for _iter = 0; _iter < 500; _iter = _iter + 1 {
    let g = transform_metric(g0, int_mat3_to_double(p))
    let a = g[0]
    let b = g[4]
    let c = g[8]
    let xi = 2.0 * g[5]
    let eta = 2.0 * g[2]
    let zeta = 2.0 * g[1]
    // Step 1: A > B, or (A == B and |xi| > |eta|)
    if a > b + eps || ((a - b).abs() <= eps && xi.abs() > eta.abs() + eps) {
      p = int_mat3_mul(p, [0, -1, 0, -1, 0, 0, 0, 0, -1])
      continue
    }
    // Step 2: B > C, or (B == C and |eta| > |zeta|)
    if b > c + eps || ((b - c).abs() <= eps && eta.abs() > zeta.abs() + eps) {
      p = int_mat3_mul(p, [-1, 0, 0, 0, 0, -1, 0, -1, 0])
      continue
    }
    // Step 3 & 4: Normalize signs of (xi, eta, zeta)
    let mut n_pos = 0
    let mut n_neg = 0
    if xi > eps {
      n_pos += 1
    } else if xi < -eps {
      n_neg += 1
    }
    if eta > eps {
      n_pos += 1
    } else if eta < -eps {
      n_neg += 1
    }
    if zeta > eps {
      n_pos += 1
    } else if zeta < -eps {
      n_neg += 1
    }
    let is_type1 = n_pos == 3 || (n_pos == 1 && n_neg == 2)
    if is_type1 {
      // Type I: want xi > 0, eta > 0, zeta > 0
      let i = if xi < -eps { -1 } else { 1 }
      let j = if eta < -eps { -1 } else { 1 }
      let k = if zeta < -eps { -1 } else { 1 }
      if i != 1 || j != 1 || k != 1 {
        p = int_mat3_mul(p, [i, 0, 0, 0, j, 0, 0, 0, k])
        continue
      }
    } else {
      // Type II: want xi <= 0, eta <= 0, zeta <= 0
      let mut i = if xi > eps { -1 } else { 1 }
      let mut j = if eta > eps { -1 } else { 1 }
      let mut k = if zeta > eps { -1 } else { 1 }
      if i * j * k == -1 {
        if xi.abs() <= eps {
          i = -i
        } else if eta.abs() <= eps {
          j = -j
        } else {
          k = -k
        }
      }
      if i != 1 || j != 1 || k != 1 {
        p = int_mat3_mul(p, [i, 0, 0, 0, j, 0, 0, 0, k])
        continue
      }
    }
    // Step 5: |xi| > B, or (xi == B and 2*eta < zeta), or (xi == -B and zeta < 0)
    if xi.abs() > b + eps ||
      ((xi - b).abs() <= eps && 2.0 * eta < zeta - eps) ||
      ((xi + b).abs() <= eps && zeta < -eps) {
      let s = if xi > 0.0 { 1 } else { -1 }
      p = int_mat3_mul(p, [1, 0, 0, 0, 1, -s, 0, 0, 1])
      continue
    }
    // Step 6: |eta| > A, or (eta == A and 2*xi < zeta), or (eta == -A and zeta < 0)
    if eta.abs() > a + eps ||
      ((eta - a).abs() <= eps && 2.0 * xi < zeta - eps) ||
      ((eta + a).abs() <= eps && zeta < -eps) {
      let s = if eta > 0.0 { 1 } else { -1 }
      p = int_mat3_mul(p, [1, 0, -s, 0, 1, 0, 0, 0, 1])
      continue
    }
    // Step 7: |zeta| > A, or (zeta == A and 2*xi < eta), or (zeta == -A and eta < 0)
    if zeta.abs() > a + eps ||
      ((zeta - a).abs() <= eps && 2.0 * xi < eta - eps) ||
      ((zeta + a).abs() <= eps && eta < -eps) {
      let s = if zeta > 0.0 { 1 } else { -1 }
      p = int_mat3_mul(p, [1, -s, 0, 0, 1, 0, 0, 0, 1])
      continue
    }
    // Step 8: xi + eta + zeta + A + B < 0, or (== 0 and 2*(A + eta) + zeta > 0)
    let s8 = xi + eta + zeta + a + b
    if s8 < -eps || (s8.abs() <= eps && 2.0 * (a + eta) + zeta > eps) {
      p = int_mat3_mul(p, [1, 0, 1, 0, 1, 1, 0, 0, 1])
      continue
    }
    break
  }
  let reduced = transform_lattice_by_p(lattice, int_mat3_to_double(p))
  (reduced, p)
}

// ---------------------------------------------------------------------------
// 2. Lattice Point Group (Holohedry) Finder
// ---------------------------------------------------------------------------

///|
fn metric_close(
  g : FixedArray[Double],
  g2 : FixedArray[Double],
  tol_len : Double,
) -> Bool {
  let l0 = g[0].sqrt()
  let l1 = g[4].sqrt()
  let l2 = g[8].sqrt()
  let n0 = g2[0]
  let n1 = g2[4]
  let n2 = g2[8]
  if n0 <= 0.0 || n1 <= 0.0 || n2 <= 0.0 {
    return false
  }
  if (n0.sqrt() - l0).abs() > tol_len ||
    (n1.sqrt() - l1).abs() > tol_len ||
    (n2.sqrt() - l2).abs() > tol_len {
    return false
  }
  let t01 = tol_len * (l0 + l1) + tol_len * tol_len
  let t02 = tol_len * (l0 + l2) + tol_len * tol_len
  let t12 = tol_len * (l1 + l2) + tol_len * tol_len
  (g2[1] - g[1]).abs() <= t01 &&
  (g2[2] - g[2]).abs() <= t02 &&
  (g2[5] - g[5]).abs() <= t12
}

///|
/// Finds all unimodular 3x3 integer rotation/reflection matrices `W` (`det(W) = +/-1`)
/// preserving the lattice metric `W^T * G * W == G` within `symprec` (Angstrom).
/// Returns the Bravais lattice point group (holohedry: order 2, 4, 8, 12, 16, 24, or 48).
pub fn find_lattice_point_group(
  lattice : Lattice,
  symprec~ : Double = 1.0e-3,
) -> Array[FixedArray[Int32]] raise CrystalError {
  let (niggli_lat, p) = niggli_reduce(lattice)
  let p_inv = int_mat3_inv_unimodular(p)
  let gn = niggli_lat.metric
  let tol_len = if symprec * 2.5 > 1.0e-4 { symprec * 2.5 } else { 1.0e-4 }
  let target_lens : FixedArray[Double] = [
    gn[0].sqrt(),
    gn[4].sqrt(),
    gn[8].sqrt(),
  ]
  // Collect candidate column vectors in {-2..2}^3 for each basis vector j=0,1,2
  let col_cands : FixedArray[Array[FixedArray[Int32]]] = [[], [], []]
  for x = -2; x <= 2; x = x + 1 {
    for y = -2; y <= 2; y = y + 1 {
      for z = -2; z <= 2; z = z + 1 {
        if x == 0 && y == 0 && z == 0 {
          continue
        }
        let xd = x.to_double()
        let yd = y.to_double()
        let zd = z.to_double()
        let len_sq = xd * (gn[0] * xd + gn[1] * yd + gn[2] * zd) +
          yd * (gn[3] * xd + gn[4] * yd + gn[5] * zd) +
          zd * (gn[6] * xd + gn[7] * yd + gn[8] * zd)
        if len_sq <= 0.0 {
          continue
        }
        let len = len_sq.sqrt()
        for j = 0; j < 3; j = j + 1 {
          if (len - target_lens[j]).abs() <= tol_len {
            col_cands[j].push([x, y, z])
          }
        }
      }
    }
  }
  let rots : Array[FixedArray[Int32]] = []
  let seen : Map[String, Bool] = Map([])
  for c0 in col_cands[0] {
    for c1 in col_cands[1] {
      // Quick dot-product pruning between columns 0 and 1
      let d01 = c0[0].to_double() *
        (
          gn[0] * c1[0].to_double() +
          gn[1] * c1[1].to_double() +
          gn[2] * c1[2].to_double()
        ) +
        c0[1].to_double() *
        (
          gn[3] * c1[0].to_double() +
          gn[4] * c1[1].to_double() +
          gn[5] * c1[2].to_double()
        ) +
        c0[2].to_double() *
        (
          gn[6] * c1[0].to_double() +
          gn[7] * c1[1].to_double() +
          gn[8] * c1[2].to_double()
        )
      let t01 = tol_len * (target_lens[0] + target_lens[1]) + tol_len * tol_len
      if (d01 - gn[1]).abs() > t01 {
        continue
      }
      for c2 in col_cands[2] {
        let wn : FixedArray[Int32] = [
          c0[0],
          c1[0],
          c2[0],
          c0[1],
          c1[1],
          c2[1],
          c0[2],
          c1[2],
          c2[2],
        ]
        let d = int_mat3_det(wn)
        if d != 1 && d != -1 {
          continue
        }
        let g2 = transform_metric(gn, int_mat3_to_double(wn))
        if metric_close(gn, g2, tol_len) {
          // Transform back to original cell basis: W = P * W_N * P^{-1}
          let w_orig = int_mat3_mul(int_mat3_mul(p, wn), p_inv)
          let key = rot_key(w_orig)
          if !seen.contains(key) {
            seen.set(key, true)
            rots.push(w_orig)
          }
        }
      }
    }
  }
  rots
}

// ---------------------------------------------------------------------------
// 3. Raw Crystal Symmetry Operation Finder
// ---------------------------------------------------------------------------

///|
priv struct FloatSymOp {
  rot : FixedArray[Int32]
  tx : Double
  ty : Double
  tz : Double
}

///|
fn site_species_signature(site : Site) -> String {
  let parts : Array[String] = []
  for o in site.occupancies {
    let occ_rounded = (o.occupancy * 1.0e4).round().to_int()
    parts.push("\{o.species.label()}:\{occ_rounded}")
  }
  parts.sort()
  let buf = StringBuilder()
  for i = 0; i < parts.length(); i = i + 1 {
    if i > 0 {
      buf.write_char('|')
    }
    buf.write_string(parts[i])
  }
  buf.to_string()
}

///|
fn apply_rot_vec(rot : FixedArray[Int32], v : Vec3) -> Vec3 {
  Vec3::new(
    rot[0].to_double() * v.x +
    rot[1].to_double() * v.y +
    rot[2].to_double() * v.z,
    rot[3].to_double() * v.x +
    rot[4].to_double() * v.y +
    rot[5].to_double() * v.z,
    rot[6].to_double() * v.x +
    rot[7].to_double() * v.y +
    rot[8].to_double() * v.z,
  )
}

///|
/// Wraps a translation difference `b - a` into `[-0.5, 0.5)` and averages over all pairs
/// relative to an initial anchor `(t0x, t0y, t0z)` to eliminate wrapping discontinuity.
fn refine_translation(
  rot : FixedArray[Int32],
  sites : Array[Site],
  perm : Array[Int32],
  t0 : Vec3,
) -> Vec3 {
  let mut dx = 0.0
  let mut dy = 0.0
  let mut dz = 0.0
  let n = sites.length()
  for i = 0; i < n; i = i + 1 {
    let r = apply_rot_vec(rot, sites[i].frac)
    let tgt = sites[perm[i]].frac
    let tx_i = tgt.x - r.x
    let ty_i = tgt.y - r.y
    let tz_i = tgt.z - r.z
    dx += wrap_signed_unit(tx_i - t0.x)
    dy += wrap_signed_unit(ty_i - t0.y)
    dz += wrap_signed_unit(tz_i - t0.z)
  }
  let inv_n = 1.0 / n.to_double()
  Vec3::new(t0.x + dx * inv_n, t0.y + dy * inv_n, t0.z + dz * inv_n).wrap_unit()
}

///|
fn find_raw_symmetry_ops(
  lattice : Lattice,
  sites : Array[Site],
  symprec : Double,
) -> Array[FloatSymOp] raise CrystalError {
  if sites.is_empty() {
    return [{ rot: int_mat3_identity(), tx: 0.0, ty: 0.0, tz: 0.0, }]
  }
  let n = sites.length()
  let sigs : Array[String] = []
  let groups : Map[String, Array[Int32]] = Map([])
  for i = 0; i < n; i = i + 1 {
    let sig = site_species_signature(sites[i])
    sigs.push(sig)
    match groups.get(sig) {
      Some(arr) => arr.push(i)
      None => groups.set(sig, [i])
    }
  }
  // Pick rarest chemical species group as anchor
  let mut anchor_group : Array[Int32] = []
  for _, arr in groups {
    if anchor_group.is_empty() || arr.length() < anchor_group.length() {
      anchor_group = arr
    }
  }
  let i0 = anchor_group[0]
  let x0 = sites[i0].frac
  let rots = find_lattice_point_group(lattice, symprec~)
  let ops : Array[FloatSymOp] = []
  for w in rots {
    let rx0 = apply_rot_vec(w, x0)
    for j in anchor_group {
      let t_cand = Vec3::new(
        sites[j].frac.x - rx0.x,
        sites[j].frac.y - rx0.y,
        sites[j].frac.z - rx0.z,
      ).wrap_unit()
      // Check all N sites map 1-to-1 to same-species sites within symprec (A)
      let perm : Array[Int32] = Array::make(n, -1)
      let used : Array[Bool] = Array::make(n, false)
      let mut ok = true
      for a = 0; a < n; a = a + 1 {
        let ra = apply_rot_vec(w, sites[a].frac)
        let img = Vec3::new(ra.x + t_cand.x, ra.y + t_cand.y, ra.z + t_cand.z).wrap_unit()
        let cand_list = groups.get(sigs[a]).unwrap()
        let mut best_b = -1
        let mut best_d = symprec + 1.0
        for b in cand_list {
          if used[b] {
            continue
          }
          let d = lattice.periodic_distance(img, sites[b].frac)
          if d <= symprec && d < best_d {
            best_d = d
            best_b = b
          }
        }
        if best_b < 0 {
          ok = false
          break
        }
        perm[a] = best_b
        used[best_b] = true
      }
      if ok {
        let t_ref = refine_translation(w, sites, perm, t_cand)
        // Deduplicate by (W, t)
        let mut dup = false
        for ex in ops {
          let mut same_w = true
          for k = 0; k < 9; k = k + 1 {
            if ex.rot[k] != w[k] {
              same_w = false
              break
            }
          }
          if same_w {
            let dt = lattice.periodic_distance(
              Vec3::new(ex.tx, ex.ty, ex.tz),
              t_ref,
            )
            if dt <= symprec {
              dup = true
              break
            }
          }
        }
        if !dup {
          ops.push({ rot: w, tx: t_ref.x, ty: t_ref.y, tz: t_ref.z, })
        }
      }
    }
  }
  ops
}

///|
/// Snaps a floating-point fractional coordinate component to the nearest rational with
/// denominator dividing 24 (1, 2, 3, 4, 6, 8, 12, 24) if within `tol`, else uses denominator 10000.
fn snap_to_rational(
  x : Double,
  tol~ : Double = 1.0e-3,
) -> @rational.Rational[Int64] {
  let mut v = x - x.floor()
  if v < 0.0 || v >= 1.0 {
    v = 0.0
  }
  let dens : FixedArray[Int64] = [1L, 2L, 3L, 4L, 6L, 8L, 12L, 24L]
  for d in dens {
    let n = (v * d.to_double()).round().to_int64()
    let approx = n.to_double() / d.to_double()
    if (v - approx).abs() <= tol {
      return wrap_rat(rat(n, d))
    }
  }
  let n = (v * 10000.0).round().to_int64()
  wrap_rat(rat(n, 10000L))
}

///|
fn float_op_to_symop(
  op : FloatSymOp,
  tol~ : Double = 1.0e-3,
) -> SymOp raise CrystalError {
  SymOp::from_rot_trans(op.rot, [
    snap_to_rational(op.tx, tol~),
    snap_to_rational(op.ty, tol~),
    snap_to_rational(op.tz, tol~),
  ])
}

///|
/// Detects all symmetry operations `(W, w)` leaving `structure` invariant within `symprec` (Angstrom).
pub fn find_symmetry_operations(
  structure : CrystalStructure,
  symprec~ : Double = 1.0e-3,
) -> Array[SymOp] raise CrystalError {
  let sites = structure.expanded_sites()
  let raw = find_raw_symmetry_ops(structure.lattice, sites, symprec)
  let out : Array[SymOp] = []
  for op in raw {
    out.push(float_op_to_symop(op))
  }
  out
}

// ---------------------------------------------------------------------------
// 4. Primitive Cell Extraction (via exact integer Hermite Normal Form)
// ---------------------------------------------------------------------------

///|
fn is_identity_rot(r : FixedArray[Int32]) -> Bool {
  r[0] == 1 &&
  r[1] == 0 &&
  r[2] == 0 &&
  r[3] == 0 &&
  r[4] == 1 &&
  r[5] == 0 &&
  r[6] == 0 &&
  r[7] == 0 &&
  r[8] == 1
}

///|
fn igcd(a : Int32, b : Int32) -> Int32 {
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
fn ilcm(a : Int32, b : Int32) -> Int32 {
  if a == 0 || b == 0 {
    0
  } else {
    let g = igcd(a, b)
    a / g * b
  }
}

///|
/// Computes the 3x3 column Hermite Normal Form of a `3 x m` integer matrix `cols`
/// (array of length-3 column vectors spanning a full-rank sublattice of `Z^3`).
/// Returns 3 basis column vectors as a row-major 3x3 matrix with positive determinant.
fn column_hnf_3(cols : Array[FixedArray[Int32]]) -> FixedArray[Int32] {
  let m = cols.length()
  let mat : Array[FixedArray[Int32]] = []
  for i = 0; i < m; i = i + 1 {
    mat.push([cols[i][0], cols[i][1], cols[i][2]])
  }
  for row = 0; row < 3; row = row + 1 {
    // Reduce row `row` across columns `row .. m-1` using Euclidean column operations
    while true {
      let mut best_c = -1
      let mut best_v = 0
      for c = row; c < m; c = c + 1 {
        let v = mat[c][row]
        let av = if v < 0 { -v } else { v }
        if av > 0 && (best_c < 0 || av < best_v) {
          best_c = c
          best_v = av
        }
      }
      if best_c < 0 {
        break
      }
      if best_c != row {
        let tmp = mat[row]
        mat[row] = mat[best_c]
        mat[best_c] = tmp
      }
      if mat[row][row] < 0 {
        for r = 0; r < 3; r = r + 1 {
          mat[row][r] = -mat[row][r]
        }
      }
      let piv = mat[row][row]
      let mut any_rem = false
      for c = row + 1; c < m; c = c + 1 {
        let v = mat[c][row]
        if v != 0 {
          let q = v / piv
          for r = 0; r < 3; r = r + 1 {
            mat[c][r] -= q * mat[row][r]
          }
          if mat[c][row] != 0 {
            any_rem = true
          }
        }
      }
      if !any_rem {
        break
      }
    }
    // Reduce earlier columns `0 .. row-1` modulo pivot `mat[row][row]`
    let piv = mat[row][row]
    if piv > 0 {
      for c = 0; c < row; c = c + 1 {
        let v = mat[c][row]
        let mut q = v / piv
        if v - q * piv < 0 {
          q -= 1
        }
        for r = 0; r < 3; r = r + 1 {
          mat[c][r] -= q * mat[row][r]
        }
      }
    }
  }
  let res : FixedArray[Int32] = [
    mat[0][0],
    mat[1][0],
    mat[2][0],
    mat[0][1],
    mat[1][1],
    mat[2][1],
    mat[0][2],
    mat[1][2],
    mat[2][2],
  ]
  if int_mat3_det(res) < 0 {
    res[2] = -res[2]
    res[5] = -res[5]
    res[8] = -res[8]
  }
  res
}

///|
/// Extracts the Niggli-reduced primitive cell of `structure`, removing any centering or supercell
/// pure translations detected within `symprec` (Angstrom).
/// Returns `(primitive_structure, P_prim)` where `P_prim` is the column-convention basis change
/// matrix (`M_prim = P_prim^T * M_in`, `det(P_prim) = 1 / multiplicity`).
pub fn find_primitive_cell(
  structure : CrystalStructure,
  symprec~ : Double = 1.0e-3,
) -> (CrystalStructure, FixedArray[Double]) raise CrystalError {
  let sites = structure.expanded_sites()
  let raw_ops = find_raw_symmetry_ops(structure.lattice, sites, symprec)
  // Collect pure translations (W == I)
  let pure_trans : Array[Vec3] = []
  for op in raw_ops {
    if is_identity_rot(op.rot) {
      pure_trans.push(Vec3::new(op.tx, op.ty, op.tz))
    }
  }
  let p_prim_raw : FixedArray[Double] = if pure_trans.length() <= 1 {
    [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
  } else {
    // Snap each pure translation to an exact fraction with denominator <= 24 (or N)
    let m_mult = pure_trans.length()
    let dens : Array[Int32] = [1, 2, 3, 4, 6, 8, 12, 24]
    if m_mult > 1 && !dens.contains(m_mult) {
      dens.push(m_mult)
    }
    let snapped_num : Array[(Int32, Int32, Int32)] = []
    let snapped_den : Array[(Int32, Int32, Int32)] = []
    let mut common_d = 1
    for t in pure_trans {
      let comps : FixedArray[Double] = [t.x, t.y, t.z]
      let ns : FixedArray[Int32] = [0, 0, 0]
      let ds : FixedArray[Int32] = [1, 1, 1]
      for k = 0; k < 3; k = k + 1 {
        let mut best_d = 1
        let mut best_n = 0
        let mut best_err = 1.0e9
        for d in dens {
          let n = (comps[k] * d.to_double()).round().to_int()
          let err = (comps[k] - n.to_double() / d.to_double()).abs()
          if err < best_err {
            best_err = err
            best_d = d
            best_n = n
            if err < 1.0e-3 {
              break
            }
          }
        }
        let g = igcd(best_n, best_d)
        ns[k] = best_n / g
        ds[k] = best_d / g
        common_d = ilcm(common_d, ds[k])
      }
      snapped_num.push((ns[0], ns[1], ns[2]))
      snapped_den.push((ds[0], ds[1], ds[2]))
    }
    let cols : Array[FixedArray[Int32]] = [
      [common_d, 0, 0],
      [0, common_d, 0],
      [0, 0, common_d],
    ]
    for idx = 0; idx < snapped_num.length(); idx = idx + 1 {
      let (nx, ny, nz) = snapped_num[idx]
      let (dx, dy, dz) = snapped_den[idx]
      cols.push([
        nx * (common_d / dx),
        ny * (common_d / dy),
        nz * (common_d / dz),
      ])
    }
    let hnf = column_hnf_3(cols)
    let inv_d = 1.0 / common_d.to_double()
    let pf = FixedArray::make(9, 0.0)
    for k = 0; k < 9; k = k + 1 {
      pf[k] = hnf[k].to_double() * inv_d
    }
    pf
  }
  let lat_raw = transform_lattice_by_p(structure.lattice, p_prim_raw)
  let (lat_niggli, p_nig) = niggli_reduce(lat_raw)
  let p_total = dbl_mat3_mul(p_prim_raw, int_mat3_to_double(p_nig))
  let p_inv = invert3(p_total)
  // Map and deduplicate sites into primitive cell
  let prim_sites : Array[Site] = []
  for s in sites {
    let xf = dbl_mat3_vec(p_inv, s.frac).wrap_unit()
    let mut dup = false
    for ex in prim_sites {
      if lat_niggli.periodic_distance(ex.frac, xf) <= symprec {
        dup = true
        break
      }
    }
    if !dup {
      prim_sites.push({
        label: s.label,
        occupancies: s.occupancies,
        frac: xf,
        b_iso: s.b_iso,
        aniso_u: None,
      })
    }
  }
  let sg_p1 = SpaceGroup::from_hall_number(1)
  (
    CrystalStructure::new(structure.name, lat_niggli, sg_p1, prim_sites),
    p_total,
  )
}

// ---------------------------------------------------------------------------
// 5. 32 Crystallographic Point Group Classifier
// ---------------------------------------------------------------------------

///|
/// Classifies the crystallographic point group (one of the 32 Hermann-Mauguin symbols)
/// from a list of distinct rotation matrices `W` (no duplicates).
fn classify_point_group(rots : Array[FixedArray[Int32]]) -> String {
  let order = rots.length()
  let mut has_inv = false
  let mut n6 = 0
  let mut n_6 = 0
  let mut n4 = 0
  let mut n_4 = 0
  let mut n3 = 0
  let mut n2 = 0
  let mut nm = 0
  for r in rots {
    let det = int_mat3_det(r)
    let tr = r[0] + r[4] + r[8]
    if det == -1 && tr == -3 {
      has_inv = true
    } else if det == 1 && tr == 2 {
      n6 += 1
    } else if det == -1 && tr == -2 {
      n_6 += 1
    } else if det == 1 && tr == 1 {
      n4 += 1
    } else if det == -1 && tr == -1 {
      n_4 += 1
    } else if det == 1 && tr == 0 {
      n3 += 1
    } else if det == 1 && tr == -1 {
      n2 += 1
    } else if det == -1 && tr == 1 {
      nm += 1
    }
  }
  match order {
    1 => "1"
    2 => if has_inv { "-1" } else if n2 > 0 { "2" } else { "m" }
    3 => "3"
    4 =>
      if has_inv {
        "2/m"
      } else if n4 > 0 {
        "4"
      } else if n_4 > 0 {
        "-4"
      } else if n2 == 3 {
        "222"
      } else {
        "mm2"
      }
    6 =>
      if has_inv {
        "-3"
      } else if n6 > 0 {
        "6"
      } else if n_6 > 0 {
        "-6"
      } else if n2 > 0 {
        "32"
      } else {
        "3m"
      }
    8 =>
      if has_inv && n4 > 0 {
        "4/m"
      } else if has_inv {
        "mmm"
      } else if n_4 > 0 {
        "-42m"
      } else if n4 > 0 && nm > 0 {
        "4mm"
      } else {
        "422"
      }
    12 =>
      if n3 >= 8 {
        "23"
      } else if has_inv && n6 > 0 {
        "6/m"
      } else if has_inv {
        "-3m"
      } else if n_6 > 0 {
        "-6m2"
      } else if n6 > 0 && nm > 0 {
        "6mm"
      } else {
        "622"
      }
    16 => "4/mmm"
    24 =>
      if has_inv && n6 > 0 {
        "6/mmm"
      } else if has_inv {
        "m-3"
      } else if n_4 > 0 {
        "-43m"
      } else {
        "432"
      }
    48 => "m-3m"
    _ => "1"
  }
}

///|
/// Maps each of the 32 point-group symbols to its exact IT space-group number range `(lo, hi)`.
fn point_group_number_range(pg : String) -> (Int32, Int32) {
  match pg {
    "1" => (1, 1)
    "-1" => (2, 2)
    "2" => (3, 5)
    "m" => (6, 9)
    "2/m" => (10, 15)
    "222" => (16, 24)
    "mm2" => (25, 46)
    "mmm" => (47, 74)
    "4" => (75, 80)
    "-4" => (81, 82)
    "4/m" => (83, 88)
    "422" => (89, 98)
    "4mm" => (99, 110)
    "-42m" => (111, 122)
    "4/mmm" => (123, 142)
    "3" => (143, 146)
    "-3" => (147, 148)
    "32" => (149, 155)
    "3m" => (156, 161)
    "-3m" => (162, 167)
    "6" => (168, 173)
    "-6" => (174, 174)
    "6/m" => (175, 176)
    "622" => (177, 182)
    "6mm" => (183, 186)
    "-6m2" => (187, 190)
    "6/mmm" => (191, 194)
    "23" => (195, 199)
    "m-3" => (200, 206)
    "432" => (207, 214)
    "-43m" => (215, 220)
    "m-3m" => (221, 230)
    _ => (1, 230)
  }
}

// ---------------------------------------------------------------------------
// 6. Symmetry-Axis Conventional Basis Construction from Primitive Cell
// ---------------------------------------------------------------------------

///|
fn normalize_int_vec3(v : FixedArray[Int32]) -> FixedArray[Int32] {
  let g = igcd(igcd(v[0], v[1]), v[2])
  if g == 0 {
    return [0, 0, 0]
  }
  let mut x = v[0] / g
  let mut y = v[1] / g
  let mut z = v[2] / g
  if x < 0 || (x == 0 && y < 0) || (x == 0 && y == 0 && z < 0) {
    x = -x
    y = -y
    z = -z
  }
  [x, y, z]
}

///|
/// Extracts the primitive integer axis direction `u` (`W_proper * u = u`) for a proper
/// rotation of order 2, 3, 4, or 6 (or improper axis by passing `-W`).
fn rotation_axis_int(w : FixedArray[Int32]) -> FixedArray[Int32]? {
  // Compute sum S = I + W + W^2 + ... + W^(order-1); any non-zero column of S is an axis!
  let det = int_mat3_det(w)
  let wp : FixedArray[Int32] = if det == 1 {
    w
  } else {
    let neg = FixedArray::make(9, 0)
    for i = 0; i < 9; i = i + 1 {
      neg[i] = -w[i]
    }
    neg
  }
  let tr = wp[0] + wp[4] + wp[8]
  if tr == 3 {
    return None // identity
  }
  let order = if tr == -1 {
    2
  } else if tr == 0 {
    3
  } else if tr == 1 {
    4
  } else if tr == 2 {
    6
  } else {
    return None
  }
  let sum = int_mat3_identity()
  let mut cur = int_mat3_identity()
  for _k = 1; _k < order; _k = _k + 1 {
    cur = int_mat3_mul(cur, wp)
    for i = 0; i < 9; i = i + 1 {
      sum[i] += cur[i]
    }
  }
  for c = 0; c < 3; c = c + 1 {
    let col : FixedArray[Int32] = [
      sum[0 * 3 + c],
      sum[1 * 3 + c],
      sum[2 * 3 + c],
    ]
    if col[0] != 0 || col[1] != 0 || col[2] != 0 {
      return Some(normalize_int_vec3(col))
    }
  }
  None
}

///|
fn metric_dot_int(
  g : FixedArray[Double],
  u : FixedArray[Int32],
  v : FixedArray[Int32],
) -> Double {
  let u0 = u[0].to_double()
  let u1 = u[1].to_double()
  let u2 = u[2].to_double()
  let v0 = v[0].to_double()
  let v1 = v[1].to_double()
  let v2 = v[2].to_double()
  u0 * (g[0] * v0 + g[1] * v1 + g[2] * v2) +
  u1 * (g[3] * v0 + g[4] * v1 + g[5] * v2) +
  u2 * (g[6] * v0 + g[7] * v1 + g[8] * v2)
}

///|
fn vec3_int_eq(a : FixedArray[Int32], b : FixedArray[Int32]) -> Bool {
  a[0] == b[0] && a[1] == b[1] && a[2] == b[2]
}

///|
fn push_unique_axis(
  axes : Array[FixedArray[Int32]],
  u : FixedArray[Int32],
) -> Unit {
  let nu = normalize_int_vec3(u)
  if nu[0] == 0 && nu[1] == 0 && nu[2] == 0 {
    return
  }
  for ex in axes {
    if vec3_int_eq(ex, nu) {
      return
    }
  }
  axes.push(nu)
}

///|
fn cols_to_mat3(
  a : FixedArray[Int32],
  b : FixedArray[Int32],
  c : FixedArray[Int32],
) -> FixedArray[Int32] {
  let m : FixedArray[Int32] = [
    a[0],
    b[0],
    c[0],
    a[1],
    b[1],
    c[1],
    a[2],
    b[2],
    c[2],
  ]
  if int_mat3_det(m) < 0 {
    m[2] = -m[2]
    m[5] = -m[5]
    m[8] = -m[8]
  }
  m
}

///|
/// Finds all short integer lattice vectors in `[-2..2]^3` orthogonal to `axis` under metric `g`,
/// sorted ascending by squared length.
fn short_perp_vectors(
  g : FixedArray[Double],
  axis : FixedArray[Int32],
  tol_dot : Double,
) -> Array[FixedArray[Int32]] {
  let cands : Array[(Double, FixedArray[Int32])] = []
  let ax_len = metric_dot_int(g, axis, axis).sqrt()
  for x = -2; x <= 2; x = x + 1 {
    for y = -2; y <= 2; y = y + 1 {
      for z = -2; z <= 2; z = z + 1 {
        if x == 0 && y == 0 && z == 0 {
          continue
        }
        let v : FixedArray[Int32] = [x, y, z]
        let l2 = metric_dot_int(g, v, v)
        if l2 <= 1.0e-12 {
          continue
        }
        let dot = metric_dot_int(g, v, axis)
        if dot.abs() <= tol_dot * ax_len * l2.sqrt() {
          cands.push((l2, v))
        }
      }
    }
  }
  cands.sort_by(fn(a, b) { a.0.compare(b.0) })
  let out : Array[FixedArray[Int32]] = []
  for item in cands {
    out.push(item.1)
  }
  out
}

///|
/// Builds candidate conventional basis matrices `P` (integer columns in the primitive Niggli basis,
/// `det(P) > 0`) for the detected point group `pg` and primitive rotations `prim_rots`.
fn build_conventional_candidates(
  prim_lat : Lattice,
  prim_rots : Array[FixedArray[Int32]],
  pg : String,
) -> Array[FixedArray[Int32]] {
  let g = prim_lat.metric
  let cands : Array[FixedArray[Int32]] = []
  let seen : Map[String, Bool] = Map([])
  let add_cand = fn(m : FixedArray[Int32]) {
    if int_mat3_det(m) <= 0 {
      return
    }
    let key = rot_key(m)
    if !seen.contains(key) {
      seen.set(key, true)
      cands.push(m)
    }
  }
  // Helper: right-handed axis permutations
  let add_ortho_perms = fn(base : FixedArray[Int32]) {
    let perms : Array[FixedArray[Int32]] = [
      [1, 0, 0, 0, 1, 0, 0, 0, 1],
      [0, 0, 1, 1, 0, 0, 0, 1, 0],
      [0, 1, 0, 0, 0, 1, 1, 0, 0],
      [0, 1, 0, 1, 0, 0, 0, 0, -1],
      [1, 0, 0, 0, 0, 1, 0, -1, 0],
      [0, 0, 1, 0, 1, 0, -1, 0, 0],
    ]
    for q in perms {
      add_cand(int_mat3_mul(base, q))
    }
  }
  match pg {
    "1" | "-1" => add_cand(int_mat3_identity())
    "2" | "m" | "2/m" => {
      // Unique axis b along 2-fold or mirror normal
      let mut b_axis : FixedArray[Int32]? = None
      for w in prim_rots {
        let det = int_mat3_det(w)
        let tr = w[0] + w[4] + w[8]
        if (det == 1 && tr == -1) || (det == -1 && tr == 1) {
          b_axis = rotation_axis_int(w)
          break
        }
      }
      match b_axis {
        Some(b_vec) => {
          let perps = short_perp_vectors(g, b_vec, 0.05)
          if perps.length() >= 2 {
            // Find shortest linearly independent pair (a_vec, c_vec) in perp plane
            let a0 = perps[0]
            let mut c0 : FixedArray[Int32]? = None
            for i = 1; i < perps.length(); i = i + 1 {
              let m = cols_to_mat3(a0, b_vec, perps[i])
              if int_mat3_det(m) > 0 {
                c0 = Some(perps[i])
                break
              }
            }
            match c0 {
              Some(cv) => {
                let mut base = cols_to_mat3(a0, b_vec, cv)
                // Ensure det > 0 with b in middle (negate c if needed, not b)
                let m_raw : FixedArray[Int32] = [
                  a0[0],
                  b_vec[0],
                  cv[0],
                  a0[1],
                  b_vec[1],
                  cv[1],
                  a0[2],
                  b_vec[2],
                  cv[2],
                ]
                base = if int_mat3_det(m_raw) > 0 {
                  m_raw
                } else {
                  [
                    a0[0],
                    b_vec[0],
                    -cv[0],
                    a0[1],
                    b_vec[1],
                    -cv[1],
                    a0[2],
                    b_vec[2],
                    -cv[2],
                  ]
                }
                // Try standard 2D unimodular choices in the (a, c) plane + b flip
                let ac_transforms : Array[FixedArray[Int32]] = [
                  [1, 0, 0, 0, 1, 0, 0, 0, 1],
                  [0, 0, -1, 0, 1, 0, 1, 0, 0],
                  [1, 0, -1, 0, 1, 0, 0, 0, 1],
                  [1, 0, 1, 0, 1, 0, 0, 0, 1],
                  [0, 0, -1, 0, 1, 0, 1, 0, 1],
                  [0, 0, -1, 0, 1, 0, 1, 0, -1],
                  [1, 0, 0, 0, 1, 0, 1, 0, 1],
                  [1, 0, 0, 0, 1, 0, -1, 0, 1],
                  [-1, 0, 0, 0, 1, 0, 0, 0, -1],
                  [1, 0, 0, 0, -1, 0, 0, 0, -1],
                  [0, 0, 1, 0, -1, 0, 1, 0, 0],
                ]
                for q in ac_transforms {
                  add_cand(int_mat3_mul(base, q))
                }
              }
              None => ()
            }
          }
        }
        None => ()
      }
      add_cand(int_mat3_identity())
    }
    "222" | "mm2" | "mmm" => {
      let axes : Array[FixedArray[Int32]] = []
      for w in prim_rots {
        let det = int_mat3_det(w)
        let tr = w[0] + w[4] + w[8]
        if (det == 1 && tr == -1) || (det == -1 && tr == 1) {
          match rotation_axis_int(w) {
            Some(u) => push_unique_axis(axes, u)
            None => ()
          }
        }
      }
      if axes.length() >= 3 {
        let base = cols_to_mat3(axes[0], axes[1], axes[2])
        add_ortho_perms(base)
      }
      add_cand(int_mat3_identity())
    }
    "4" | "-4" | "4/m" | "422" | "4mm" | "-42m" | "4/mmm" => {
      let mut w4_opt : FixedArray[Int32]? = None
      let mut c_axis_opt : FixedArray[Int32]? = None
      for w in prim_rots {
        let det = int_mat3_det(w)
        let tr = w[0] + w[4] + w[8]
        if (det == 1 && tr == 1) || (det == -1 && tr == -1) {
          let wp : FixedArray[Int32] = if det == 1 {
            w
          } else {
            let neg = FixedArray::make(9, 0)
            for i = 0; i < 9; i = i + 1 {
              neg[i] = -w[i]
            }
            neg
          }
          w4_opt = Some(wp)
          c_axis_opt = rotation_axis_int(wp)
          break
        }
      }
      match (w4_opt, c_axis_opt) {
        (Some(w4), Some(c_vec)) => {
          let perps = short_perp_vectors(g, c_vec, 0.05)
          if !perps.is_empty() {
            let a_vec = perps[0]
            let b_vec = int_mat3_vec_int(w4, a_vec)
            let base = cols_to_mat3(a_vec, b_vec, c_vec)
            add_cand(base)
            // Also try flipping c and swapping a,b (det = +1) for non-centrosymmetric / chiral / P-4m2 vs P-42m
            add_cand(int_mat3_mul(base, [0, 1, 0, 1, 0, 0, 0, 0, -1]))
            add_cand(int_mat3_mul(base, [1, 0, 0, 0, -1, 0, 0, 0, -1]))
            add_cand(int_mat3_mul(base, [0, -1, 0, 1, 0, 0, 0, 0, 1]))
          }
        }
        _ => ()
      }
      add_cand(int_mat3_identity())
    }
    "3"
    | "-3"
    | "32"
    | "3m"
    | "-3m"
    | "6"
    | "-6"
    | "6/m"
    | "622"
    | "6mm"
    | "-6m2"
    | "6/mmm" => {
      let mut w3_opt : FixedArray[Int32]? = None
      let mut c_axis_opt : FixedArray[Int32]? = None
      for w in prim_rots {
        let det = int_mat3_det(w)
        let tr = w[0] + w[4] + w[8]
        if det == 1 && tr == 0 {
          w3_opt = Some(w)
          c_axis_opt = rotation_axis_int(w)
          break
        }
      }
      match (w3_opt, c_axis_opt) {
        (Some(w3), Some(c_vec)) => {
          let perps = short_perp_vectors(g, c_vec, 0.05)
          if !perps.is_empty() {
            let a_vec = perps[0]
            let b_vec = int_mat3_vec_int(w3, a_vec)
            // Ensure gamma = 120 deg (a.b < 0)
            let dot_ab = metric_dot_int(g, a_vec, b_vec)
            let b_use : FixedArray[Int32] = if dot_ab > 0.0 {
              [-b_vec[0], -b_vec[1], -b_vec[2]]
            } else {
              b_vec
            }
            let base = cols_to_mat3(a_vec, b_use, c_vec)
            // Metric-preserving right-handed hexagonal basis transforms (keep gamma = 120 deg):
            let hex_transforms : Array[FixedArray[Int32]] = [
              [1, 0, 0, 0, 1, 0, 0, 0, 1], // identity
              [-1, 0, 0, 0, -1, 0, 0, 0, 1], // 180° about c (switches obverse/reverse R!)
              [1, -1, 0, 1, 0, 0, 0, 0, 1], // 60° about c (a'=a+b, b'=-a)
              [-1, 1, 0, -1, 0, 0, 0, 0, 1], // 240° about c
              [0, 1, 0, 1, 0, 0, 0, 0, -1], // flip c + swap a,b (180° about a+b)
              [0, -1, 0, -1, 0, 0, 0, 0, -1], // flip c + swap -a,-b
              [1, 0, 0, 1, -1, 0, 0, 0, -1], // 180° about a (a'=a, b'=a-b? wait: a.(-b)=+0.5, a.(a-b)=+1.5 -> no; check (1,-1,0)?)
            ]
            for idx = 0; idx < 6; idx = idx + 1 {
              add_cand(int_mat3_mul(base, hex_transforms[idx]))
            }
            // Also try the rhombohedral primitive setting itself (e.g. R-3c:R) if det(base) == 3
            if int_mat3_det(base) == 3 {
              add_cand(int_mat3_identity())
            }
          }
        }
        _ => ()
      }
      add_cand(int_mat3_identity())
    }
    "23" | "m-3" | "432" | "-43m" | "m-3m" => {
      // Find 3 mutually orthogonal 4-fold (or 2-fold) axes of equal length
      let axes4 : Array[FixedArray[Int32]] = []
      let axes2 : Array[FixedArray[Int32]] = []
      for w in prim_rots {
        let det = int_mat3_det(w)
        let tr = w[0] + w[4] + w[8]
        if det == 1 && tr == 1 {
          match rotation_axis_int(w) {
            Some(u) => push_unique_axis(axes4, u)
            None => ()
          }
        } else if det == 1 && tr == -1 {
          match rotation_axis_int(w) {
            Some(u) => push_unique_axis(axes2, u)
            None => ()
          }
        }
      }
      let use_axes = if axes4.length() == 3 { axes4 } else { axes2 }
      // Pick 3 mutually orthogonal equal-length axes
      let n = use_axes.length()
      let mut found_cubic = false
      for i = 0; i < n && !found_cubic; i = i + 1 {
        let li = metric_dot_int(g, use_axes[i], use_axes[i])
        for j = i + 1; j < n && !found_cubic; j = j + 1 {
          let lj = metric_dot_int(g, use_axes[j], use_axes[j])
          if (li - lj).abs() > 0.05 * li {
            continue
          }
          if metric_dot_int(g, use_axes[i], use_axes[j]).abs() > 0.05 * li {
            continue
          }
          for k = j + 1; k < n && !found_cubic; k = k + 1 {
            let lk = metric_dot_int(g, use_axes[k], use_axes[k])
            if (li - lk).abs() > 0.05 * li {
              continue
            }
            if metric_dot_int(g, use_axes[i], use_axes[k]).abs() > 0.05 * li ||
              metric_dot_int(g, use_axes[j], use_axes[k]).abs() > 0.05 * li {
              continue
            }
            let base = cols_to_mat3(use_axes[i], use_axes[j], use_axes[k])
            add_cand(base)
            // Also try swapped handedness-preserving permutation (b, a, -c) for Pa-3 / P2_1 3
            add_cand(int_mat3_mul(base, [0, 1, 0, 1, 0, 0, 0, 0, -1]))
            found_cubic = true
          }
        }
      }
      add_cand(int_mat3_identity())
    }
    _ => add_cand(int_mat3_identity())
  }
  cands
}

// ---------------------------------------------------------------------------
// 7. Exact Integer Smith Normal Form & Origin-Shift Solver (mod centering)
// ---------------------------------------------------------------------------

///|
/// Primitive sublattice matrix `Q_prim` (column convention) whose integer column span equals
/// the centering lattice `Lambda_cent` of `centering` (`Q_prim * Z^3 = Lambda_cent`).
fn centering_prim_matrix(centering : Centering) -> FixedArray[Double] {
  match centering {
    Primitive => [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0]
    Body => [1.0, 0.0, 0.5, 0.0, 1.0, 0.5, 0.0, 0.0, 0.5]
    Face => [0.0, 0.5, 0.5, 0.5, 0.0, 0.5, 0.5, 0.5, 0.0]
    CFace => [0.5, 0.5, 0.0, -0.5, 0.5, 0.0, 0.0, 0.0, 1.0]
    AFace => [1.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.0, -0.5, 0.5]
    BFace => [0.5, 0.0, 0.5, 0.0, 1.0, 0.0, -0.5, 0.0, 0.5]
    Rhombohedral =>
      [
        2.0 / 3.0,
        -1.0 / 3.0,
        -1.0 / 3.0,
        1.0 / 3.0,
        1.0 / 3.0,
        -2.0 / 3.0,
        1.0 / 3.0,
        1.0 / 3.0,
        1.0 / 3.0,
      ]
  }
}

///|
/// Computes the integer Smith Normal Form `U * A * V = D` of an `m x 3` integer matrix `A`
/// (`m >= 3`). Returns `(U, D_diag, V)` where `U` is `m x m` unimodular, `V` is `3 x 3`
/// unimodular, and `D_diag = [d0, d1, d2]` with `d_i >= 0`.
fn smith_normal_form_m3(
  a_in : Array[FixedArray[Int32]],
) -> (Array[FixedArray[Int32]], FixedArray[Int32], FixedArray[Int32]) {
  let m = a_in.length()
  let a : Array[FixedArray[Int32]] = []
  let u : Array[FixedArray[Int32]] = []
  for i = 0; i < m; i = i + 1 {
    a.push([a_in[i][0], a_in[i][1], a_in[i][2]])
    let row = FixedArray::make(m, 0)
    row[i] = 1
    u.push(row)
  }
  let v = int_mat3_identity()
  let swap_rows = fn(r1 : Int32, r2 : Int32) {
    if r1 != r2 {
      let ta = a[r1]
      a[r1] = a[r2]
      a[r2] = ta
      let tu = u[r1]
      u[r1] = u[r2]
      u[r2] = tu
    }
  }
  let swap_cols = fn(c1 : Int32, c2 : Int32) {
    if c1 != c2 {
      for r = 0; r < m; r = r + 1 {
        let t = a[r][c1]
        a[r][c1] = a[r][c2]
        a[r][c2] = t
      }
      for r = 0; r < 3; r = r + 1 {
        let t = v[r * 3 + c1]
        v[r * 3 + c1] = v[r * 3 + c2]
        v[r * 3 + c2] = t
      }
    }
  }
  let add_row = fn(dst : Int32, src : Int32, q : Int32) {
    for c = 0; c < 3; c = c + 1 {
      a[dst][c] += q * a[src][c]
    }
    for c = 0; c < m; c = c + 1 {
      u[dst][c] += q * u[src][c]
    }
  }
  let add_col = fn(dst : Int32, src : Int32, q : Int32) {
    for r = 0; r < m; r = r + 1 {
      a[r][dst] += q * a[r][src]
    }
    for r = 0; r < 3; r = r + 1 {
      v[r * 3 + dst] += q * v[r * 3 + src]
    }
  }
  let negate_row = fn(r : Int32) {
    for c = 0; c < 3; c = c + 1 {
      a[r][c] = -a[r][c]
    }
    for c = 0; c < m; c = c + 1 {
      u[r][c] = -u[r][c]
    }
  }
  for k = 0; k < 3; k = k + 1 {
    for _step = 0; _step < 100; _step = _step + 1 {
      // Find smallest non-zero entry in submatrix a[k..m-1][k..2]
      let mut best_r = -1
      let mut best_c = -1
      let mut best_v = 0
      for r = k; r < m; r = r + 1 {
        for c = k; c < 3; c = c + 1 {
          let val = a[r][c]
          let av = if val < 0 { -val } else { val }
          if av > 0 && (best_r < 0 || av < best_v) {
            best_r = r
            best_c = c
            best_v = av
          }
        }
      }
      if best_r < 0 {
        break
      }
      swap_rows(k, best_r)
      swap_cols(k, best_c)
      if a[k][k] < 0 {
        negate_row(k)
      }
      let piv = a[k][k]
      // Eliminate column k below row k
      let mut changed = false
      for r = k + 1; r < m; r = r + 1 {
        if a[r][k] != 0 {
          let q = a[r][k] / piv
          add_row(r, k, -q)
          if a[r][k] != 0 {
            changed = true
          }
        }
      }
      if changed {
        continue
      }
      // Eliminate row k right of column k
      for c = k + 1; c < 3; c = c + 1 {
        if a[k][c] != 0 {
          let q = a[k][c] / piv
          add_col(c, k, -q)
          if a[k][c] != 0 {
            changed = true
          }
        }
      }
      if changed {
        continue
      }
      // Check divisibility of remaining submatrix entries by piv
      let mut bad_r = -1
      for r = k + 1; r < m; r = r + 1 {
        for c = k + 1; c < 3; c = c + 1 {
          if a[r][c] % piv != 0 {
            bad_r = r
            break
          }
        }
        if bad_r >= 0 {
          break
        }
      }
      if bad_r >= 0 {
        add_row(k, bad_r, 1)
        continue
      }
      break
    }
  }
  let d_diag : FixedArray[Int32] = [
    if m > 0 {
      a[0][0]
    } else {
      0
    },
    if m > 1 {
      a[1][1]
    } else {
      0
    },
    if m > 2 {
      a[2][2]
    } else {
      0
    },
  ]
  (u, d_diag, v)
}

///|
/// Transforms raw operations `prim_ops` in the primitive cell into a candidate conventional
/// cell with integer column matrix `P` (`det(P) >= 1`), expanding by the `det(P)` centering
/// translations inside the conventional cell.
fn lift_ops_to_conventional(
  prim_ops : Array[FloatSymOp],
  p : FixedArray[Int32],
) -> Array[FloatSymOp]? raise CrystalError {
  let d = int_mat3_det(p)
  if d <= 0 {
    return None
  }
  let p_dbl = int_mat3_to_double(p)
  let p_inv = invert3(p_dbl)
  // Verify every rotated matrix `P^{-1} * W * P` is an integer matrix!
  let base_ops : Array[FloatSymOp] = []
  for op in prim_ops {
    let w_dbl = dbl_mat3_mul(
      dbl_mat3_mul(p_inv, int_mat3_to_double(op.rot)),
      p_dbl,
    )
    let w_int = FixedArray::make(9, 0)
    for k = 0; k < 9; k = k + 1 {
      let r = w_dbl[k].round()
      if (w_dbl[k] - r).abs() > 1.0e-5 {
        return None
      }
      w_int[k] = r.to_int()
    }
    let t_conv = dbl_mat3_vec(p_inv, Vec3::new(op.tx, op.ty, op.tz)).wrap_unit()
    base_ops.push({ rot: w_int, tx: t_conv.x, ty: t_conv.y, tz: t_conv.z, })
  }
  if d == 1 {
    return Some(base_ops)
  }
  // Generate all `d` centering translations: images of integer vectors in `[0..d-1]^3` under `P^{-1}` mod 1
  let cent_vecs : Array[Vec3] = []
  for ix = 0; ix < d; ix = ix + 1 {
    for iy = 0; iy < d; iy = iy + 1 {
      for iz = 0; iz < d; iz = iz + 1 {
        let tc = dbl_mat3_vec(
          p_inv,
          Vec3::new(ix.to_double(), iy.to_double(), iz.to_double()),
        ).wrap_unit()
        let mut dup = false
        for ex in cent_vecs {
          if frac_periodic_close(ex, tc, 1.0e-4) {
            dup = true
            break
          }
        }
        if !dup {
          cent_vecs.push(tc)
        }
      }
    }
  }
  if cent_vecs.length() != d {
    return None
  }
  let all_ops : Array[FloatSymOp] = []
  for op in base_ops {
    for tc in cent_vecs {
      let t = Vec3::new(op.tx + tc.x, op.ty + tc.y, op.tz + tc.z).wrap_unit()
      all_ops.push({ rot: op.rot, tx: t.x, ty: t.y, tz: t.z, })
    }
  }
  Some(all_ops)
}

///|
/// Checks whether `obs_ops` matches `ref_sg` up to an exact origin shift `s` (`x_ref = x_obs + s`),
/// returning all distinct valid origin shifts (modulo centering, typically 1..8 Cheshire cosets)
/// if matched, or an empty array if not matched.
fn match_ops_with_origin_shifts(
  obs_ops : Array[FloatSymOp],
  ref_sg : SpaceGroup,
  tol_frac : Double,
) -> Array[Vec3] raise CrystalError {
  if obs_ops.length() != ref_sg.operations.length() {
    return []
  }
  // 1. Build rotation map for ref_sg and obs_ops (one representative per distinct rotation)
  let ref_by_rot : Map[String, Array[Vec3]] = Map([])
  for rop in ref_sg.operations {
    let key = rot_key(rop.rot)
    let v = Vec3::new(
      rop.trans[0].to_double(),
      rop.trans[1].to_double(),
      rop.trans[2].to_double(),
    )
    match ref_by_rot.get(key) {
      Some(arr) => arr.push(v)
      None => ref_by_rot.set(key, [v])
    }
  }
  let obs_by_rot : Map[String, Array[Vec3]] = Map([])
  let distinct_obs : Array[(FixedArray[Int32], Vec3, Vec3)] = []
  for oop in obs_ops {
    let key = rot_key(oop.rot)
    if !ref_by_rot.contains(key) {
      return []
    }
    let v = Vec3::new(oop.tx, oop.ty, oop.tz)
    match obs_by_rot.get(key) {
      Some(arr) => arr.push(v)
      None => {
        obs_by_rot.set(key, [v])
        let ref_list = ref_by_rot.get(key).unwrap()
        distinct_obs.push((oop.rot, v, ref_list[0]))
      }
    }
  }
  if obs_by_rot.length() != ref_by_rot.length() {
    return []
  }
  // 2. Verify centering translations (W == I) match exactly mod 1
  let id_key = rot_key(int_mat3_identity())
  let obs_cent = obs_by_rot.get(id_key).unwrap_or([])
  let ref_cent = ref_by_rot.get(id_key).unwrap_or([])
  if obs_cent.length() != ref_cent.length() {
    return []
  }
  for oc in obs_cent {
    let mut matched = false
    for rc in ref_cent {
      if frac_periodic_close(oc, rc, tol_frac) {
        matched = true
        break
      }
    }
    if !matched {
      return []
    }
  }
  // Trivial P1 check
  if distinct_obs.length() <= 1 {
    return [Vec3::zero()]
  }
  // 3. Transform congruences to centering-free primitive basis Q_prim:
  //    (I - W_tilde) * s_tilde === Q_prim^{-1} * (r_k - w_k)  (mod Z^3)
  let q_prim = centering_prim_matrix(ref_sg.centering)
  let q_inv = invert3(q_prim)
  // Pick a compact generating subset of distinct non-identity rotations (<= 4 generators)
  let gen_indices : Array[Int32] = []
  let gen_rots : Array[FixedArray[Int32]] = [int_mat3_identity()]
  let gen_seen : Map[String, Bool] = Map([])
  gen_seen.set(id_key, true)
  for idx = 0; idx < distinct_obs.length(); idx = idx + 1 {
    let (w, _, _) = distinct_obs[idx]
    let k = rot_key(w)
    if gen_seen.contains(k) {
      continue
    }
    gen_indices.push(idx)
    // Close subgroup
    let mut added = true
    let cur_gens : Array[FixedArray[Int32]] = []
    for gi in gen_indices {
      cur_gens.push(distinct_obs[gi].0)
    }
    while added {
      added = false
      let n_cur = gen_rots.length()
      for a = 0; a < n_cur; a = a + 1 {
        for gmat in cur_gens {
          let prod = int_mat3_mul(gen_rots[a], gmat)
          let pk = rot_key(prod)
          if !gen_seen.contains(pk) {
            gen_seen.set(pk, true)
            gen_rots.push(prod)
            added = true
          }
        }
      }
    }
    if gen_rots.length() >= distinct_obs.length() {
      break
    }
  }
  // Build stacked integer matrix A_tilde (3*g x 3) and RHS delta_tilde (3*g)
  let a_rows : Array[FixedArray[Int32]] = []
  let rhs : Array[Double] = []
  for gi in gen_indices {
    let (w, w_obs, w_ref) = distinct_obs[gi]
    let wt_dbl = dbl_mat3_mul(
      dbl_mat3_mul(q_inv, int_mat3_to_double(w)),
      q_prim,
    )
    let wt = FixedArray::make(9, 0)
    for k = 0; k < 9; k = k + 1 {
      let r = wt_dbl[k].round()
      if (wt_dbl[k] - r).abs() > 1.0e-4 {
        return []
      }
      wt[k] = r.to_int()
    }
    // Rows of (I - W_tilde)
    a_rows.push([1 - wt[0], -wt[1], -wt[2]])
    a_rows.push([-wt[3], 1 - wt[4], -wt[5]])
    a_rows.push([-wt[6], -wt[7], 1 - wt[8]])
    let diff = Vec3::new(
      w_ref.x - w_obs.x,
      w_ref.y - w_obs.y,
      w_ref.z - w_obs.z,
    )
    let dt = dbl_mat3_vec(q_inv, diff)
    rhs.push(dt.x)
    rhs.push(dt.y)
    rhs.push(dt.z)
  }
  let (u, d_diag, v) = smith_normal_form_m3(a_rows)
  let m_rows = a_rows.length()
  let b_vec : Array[Double] = Array::make(m_rows, 0.0)
  for i = 0; i < m_rows; i = i + 1 {
    let mut s = 0.0
    for j = 0; j < m_rows; j = j + 1 {
      s += u[i][j].to_double() * rhs[j]
    }
    b_vec[i] = s
  }
  // Check compatibility for zero diagonal rows and rows >= 3
  for i = 0; i < m_rows; i = i + 1 {
    let is_zero_row = i >= 3 || d_diag[i] == 0
    if is_zero_row {
      if wrap_signed_unit(b_vec[i]).abs() > tol_frac * 8.0 {
        return []
      }
    }
  }
  // Enumerate all discrete Cheshire / Euclidean-normalizer solutions:
  // D * y === b (mod 1) -> y_i = (b_i + m_i) / d_i for m_i in 0..d_i-1
  let lim0 = if d_diag[0] > 0 { d_diag[0] } else { 1 }
  let lim1 = if d_diag[1] > 0 { d_diag[1] } else { 1 }
  let lim2 = if d_diag[2] > 0 { d_diag[2] } else { 1 }
  let clean_comp = fn(c : Double) -> Double {
    let mut val = c - c.floor()
    if val < 1.0e-7 || 1.0 - val < 1.0e-7 {
      val = 0.0
    }
    val
  }
  let v_dbl = int_mat3_to_double(v)
  let valid_shifts : Array[Vec3] = []
  for m0 = 0; m0 < lim0; m0 = m0 + 1 {
    for m1 = 0; m1 < lim1; m1 = m1 + 1 {
      for m2 = 0; m2 < lim2; m2 = m2 + 1 {
        let y0 = if d_diag[0] > 0 {
          (b_vec[0] + m0.to_double()) / d_diag[0].to_double()
        } else {
          0.0
        }
        let y1 = if d_diag[1] > 0 {
          (b_vec[1] + m1.to_double()) / d_diag[1].to_double()
        } else {
          0.0
        }
        let y2 = if d_diag[2] > 0 {
          (b_vec[2] + m2.to_double()) / d_diag[2].to_double()
        } else {
          0.0
        }
        let s_tilde = dbl_mat3_vec(v_dbl, Vec3::new(y0, y1, y2))
        let s_raw = dbl_mat3_vec(q_prim, s_tilde).wrap_unit()
        let s_cand = Vec3::new(
          clean_comp(s_raw.x),
          clean_comp(s_raw.y),
          clean_comp(s_raw.z),
        )
        // Verify against ALL operations of obs_ops vs ref_sg
        let mut all_ok = true
        for (w, w_obs, _) in distinct_obs {
          let key = rot_key(w)
          let ref_list = ref_by_rot.get(key).unwrap()
          let ws = apply_rot_vec(w, s_cand)
          let shifted = Vec3::new(
            w_obs.x + s_cand.x - ws.x,
            w_obs.y + s_cand.y - ws.y,
            w_obs.z + s_cand.z - ws.z,
          ).wrap_unit()
          let mut ok = false
          for r_t in ref_list {
            if frac_periodic_close(shifted, r_t, tol_frac * 2.0) {
              ok = true
              break
            }
          }
          if !ok {
            all_ok = false
            break
          }
        }
        if all_ok {
          let mut dup = false
          for ex in valid_shifts {
            if frac_periodic_close(ex, s_cand, 1.0e-4) {
              dup = true
              break
            }
          }
          if !dup {
            valid_shifts.push(s_cand)
          }
        }
      }
    }
  }
  valid_shifts
}

///|
/// Preference rank for ITC Hall settings (lower is better):
/// prefers modern standard ITC Vol. A settings (`""`, `"2"`, `"H"`, `"b1"`, and unique
/// axis `"b"` for the monoclinic groups 3, 4, 6, 10, 11 that have no cell choice).
fn setting_preference_rank(entry : SpaceGroupEntry) -> Int32 {
  let c = entry.choice
  if c == "" || c == "2" || c == "H" || c == "b1" || c == "b" {
    0
  } else if c == "1" {
    1
  } else if c == "R" {
    2
  } else {
    3
  }
}

///|
fn is_identity_dbl_mat3(m : FixedArray[Double]) -> Bool {
  (m[0] - 1.0).abs() < 1.0e-6 &&
  m[1].abs() < 1.0e-6 &&
  m[2].abs() < 1.0e-6 &&
  m[3].abs() < 1.0e-6 &&
  (m[4] - 1.0).abs() < 1.0e-6 &&
  m[5].abs() < 1.0e-6 &&
  m[6].abs() < 1.0e-6 &&
  m[7].abs() < 1.0e-6 &&
  (m[8] - 1.0).abs() < 1.0e-6
}

///|
/// Automatically detects the crystallographic space group, Hall setting, point group,
/// origin shift, basis transformation, asymmetric unit, and Wyckoff labels from an
/// arbitrary (e.g. P1, origin-shifted, primitive, or skewed) `CrystalStructure`.
pub fn detect_space_group(
  structure : CrystalStructure,
  symprec~ : Double = 1.0e-3,
) -> SymmetryDataset raise CrystalError {
  let input_sites = structure.expanded_sites()
  let input_raw_ops = find_raw_symmetry_ops(
    structure.lattice,
    input_sites,
    symprec,
  )
  let input_sym_ops : Array[SymOp] = []
  for op in input_raw_ops {
    input_sym_ops.push(float_op_to_symop(op))
  }
  // Extract Niggli-reduced primitive cell & primitive symmetry operations
  let (prim_struct, p_in_to_prim) = find_primitive_cell(structure, symprec~)
  let prim_raw_ops = find_raw_symmetry_ops(
    prim_struct.lattice,
    prim_struct.asymmetric_sites,
    symprec,
  )
  let prim_rots : Array[FixedArray[Int32]] = []
  for op in prim_raw_ops {
    prim_rots.push(op.rot)
  }
  let pg = classify_point_group(prim_rots)
  let (num_lo, num_hi) = point_group_number_range(pg)
  // Collect candidate SpaceGroupEntries in this point group's IT number range
  let candidate_entries : Array[SpaceGroupEntry] = []
  for i = 0; i < spacegroup_table.length(); i = i + 1 {
    let e = spacegroup_table[i]
    if e.number >= num_lo && e.number <= num_hi {
      candidate_entries.push(e)
    }
  }
  // Helper to evaluate a (basis_transform P_in_to_std, ops_in_std, std_lattice) against candidate_entries
  let mut best_found = false
  let mut best_rank = 999999
  let mut best_sg : SpaceGroup = SpaceGroup::from_hall_number(1)
  let mut best_p : FixedArray[Double] = [
    1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0,
  ]
  let mut best_origin = Vec3::zero()
  let mut best_lat = structure.lattice
  let try_candidate_basis = fn(
    p_total : FixedArray[Double],
    ops_std : Array[FloatSymOp],
    lat_std : Lattice,
  ) raise CrystalError {
    let min_len = {
      let mut m = lat_std.a
      if lat_std.b < m {
        m = lat_std.b
      }
      if lat_std.c < m {
        m = lat_std.c
      }
      if m < 1.0 {
        1.0
      } else {
        m
      }
    }
    let tol_frac = {
      let t = symprec / min_len * 4.0
      if t > 1.0e-3 {
        t
      } else {
        1.0e-3
      }
    }
    let keep_input_bonus = if is_identity_dbl_mat3(p_total) { 0 } else { 10 }
    for entry in candidate_entries {
      if entry.expected_order != ops_std.length() {
        continue
      }
      let pref = setting_preference_rank(entry)
      let sg = SpaceGroup::from_hall_number(entry.hall_number)
      let shifts = match_ops_with_origin_shifts(ops_std, sg, tol_frac)
      if !shifts.is_empty() {
        // Choose canonical Cheshire/Euclidean-normalizer origin shift:
        // prefer lowest Wyckoff letter for the first input site, tie-broken by zero/smallest shift!
        let p_inv_try = invert3(p_total)
        let mut chosen_s = shifts[0]
        let mut chosen_score = 999999
        for s_cand in shifts {
          let wyck_pen = if input_sites.is_empty() {
            0
          } else {
            let x0_p = dbl_mat3_vec(p_inv_try, input_sites[0].frac)
            let x0_std = Vec3::new(
              x0_p.x + s_cand.x,
              x0_p.y + s_cand.y,
              x0_p.z + s_cand.z,
            ).wrap_unit()
            match sg.identify_wyckoff(x0_std, tol=tol_frac * 2.0) {
              Some(w) => {
                let ch = w.letter.to_array()[0]
                let code = ch.to_int()
                if code >= 97 && code <= 122 {
                  code - 97
                } else {
                  26
                }
              }
              None => 50
            }
          }
          let zero_pen = if s_cand.x.abs() < 1.0e-6 &&
            s_cand.y.abs() < 1.0e-6 &&
            s_cand.z.abs() < 1.0e-6 {
            0
          } else {
            1
          }
          let score = wyck_pen * 10 + zero_pen
          if score < chosen_score {
            chosen_score = score
            chosen_s = s_cand
          }
        }
        let zero_shift_bonus = if chosen_s.x.abs() < 1.0e-6 &&
          chosen_s.y.abs() < 1.0e-6 &&
          chosen_s.z.abs() < 1.0e-6 {
          0
        } else {
          1
        }
        let rank = pref * 100 + keep_input_bonus + zero_shift_bonus
        if !best_found || rank < best_rank {
          best_found = true
          best_rank = rank
          best_sg = sg
          best_p = p_total
          best_origin = chosen_s
          best_lat = lat_std
        }
      }
    }
  }
  // Pass 1: Try the input cell directly (P = I_3) — fast path when cell is already conventional!
  try_candidate_basis(
    [1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
    input_raw_ops,
    structure.lattice,
  )
  // Pass 2: Try symmetry-constructed conventional cells from the primitive Niggli cell
  // (Always run if Pass 1 didn't find a rank-0 standard setting, e.g. primitive/skewed/non-standard input)
  if !best_found || best_rank >= 100 {
    let conv_cands = build_conventional_candidates(
      prim_struct.lattice,
      prim_rots,
      pg,
    )
    for p_prim_to_conv in conv_cands {
      match lift_ops_to_conventional(prim_raw_ops, p_prim_to_conv) {
        Some(conv_ops) => {
          let p_total = dbl_mat3_mul(
            p_in_to_prim,
            int_mat3_to_double(p_prim_to_conv),
          )
          let lat_std = transform_lattice_by_p(structure.lattice, p_total)
          try_candidate_basis(p_total, conv_ops, lat_std)
        }
        None => ()
      }
    }
  }
  // Transform all input sites into the standardized cell & extract asymmetric unit + orbit map
  let p_inv = invert3(best_p)
  let std_sites : Array[Site] = []
  for s in input_sites {
    let x_p = dbl_mat3_vec(p_inv, s.frac)
    let x_std = Vec3::new(
      x_p.x + best_origin.x,
      x_p.y + best_origin.y,
      x_p.z + best_origin.z,
    ).wrap_unit()
    // ADPs follow the basis change: h_std = P^T h, so beta_std = P^-1 beta P^-T.
    let aniso_std = match s.aniso_u {
      Some(u) => {
        let bm = beta_sym_to_mat3(u.to_beta(structure.lattice))
        let out = dbl_mat3_mul(
          dbl_mat3_mul(p_inv, bm),
          dbl_mat3_transpose(p_inv),
        )
        Some(AnisoU::from_beta(mat3_to_beta_sym(out), best_lat))
      }
      None => None
    }
    std_sites.push({
      label: s.label,
      occupancies: s.occupancies,
      frac: x_std,
      b_iso: s.b_iso,
      aniso_u: aniso_std,
    })
  }
  // Group standardized sites into symmetry orbits of `best_sg`
  let eq_atoms : Array[Int32] = Array::make(std_sites.length(), -1)
  let asym_sites : Array[Site] = []
  let tol_site = {
    let min_l = if best_lat.a < best_lat.b {
      if best_lat.a < best_lat.c {
        best_lat.a
      } else {
        best_lat.c
      }
    } else if best_lat.b < best_lat.c {
      best_lat.b
    } else {
      best_lat.c
    }
    let t = symprec / (if min_l < 1.0 { 1.0 } else { min_l }) * 4.0
    if t > 1.0e-3 {
      t
    } else {
      1.0e-3
    }
  }
  for i = 0; i < std_sites.length(); i = i + 1 {
    if eq_atoms[i] >= 0 {
      continue
    }
    let orbit_id = asym_sites.length()
    let rep = std_sites[i]
    // Symmetrize representative coordinate onto exact Wyckoff manifold via site stabilizer average
    let stab = best_sg.site_symmetry(rep.frac, tol=tol_site)
    let mut sx = 0.0
    let mut sy = 0.0
    let mut sz = 0.0
    for op in stab {
      let img = op.apply_frac_wrapped(rep.frac)
      sx += wrap_signed_unit(img.x - rep.frac.x)
      sy += wrap_signed_unit(img.y - rep.frac.y)
      sz += wrap_signed_unit(img.z - rep.frac.z)
    }
    let inv_stab = 1.0 /
      (if stab.length() > 0 { stab.length() } else { 1 }).to_double()
    let clean_frac = Vec3::new(
      rep.frac.x + sx * inv_stab,
      rep.frac.y + sy * inv_stab,
      rep.frac.z + sz * inv_stab,
    ).wrap_unit()
    let clean_site : Site = {
      label: rep.label,
      occupancies: rep.occupancies,
      frac: clean_frac,
      b_iso: rep.b_iso,
      aniso_u: rep.aniso_u,
    }
    asym_sites.push(clean_site)
    let orbit_pts = best_sg.expand_position(clean_frac, tol=tol_site)
    let rep_sig = site_species_signature(rep)
    for j = i; j < std_sites.length(); j = j + 1 {
      if eq_atoms[j] >= 0 {
        continue
      }
      if site_species_signature(std_sites[j]) != rep_sig {
        continue
      }
      for p_img in orbit_pts {
        if best_lat.periodic_distance(std_sites[j].frac, p_img) <= symprec * 4.0 {
          eq_atoms[j] = orbit_id
          break
        }
      }
    }
    if eq_atoms[i] < 0 {
      eq_atoms[i] = orbit_id
    }
  }
  let std_struct = CrystalStructure::new(
    structure.name,
    best_lat,
    best_sg,
    asym_sites,
  )
  let wyck_labels = std_struct.wyckoff_labels(tol=tol_site)
  {
    space_group: best_sg,
    number: best_sg.number,
    hall_number: best_sg.hall_number,
    hm_symbol: best_sg.hm_symbol,
    hall: best_sg.hall,
    point_group: pg,
    operations: input_sym_ops,
    basis_transform: best_p,
    origin_shift: best_origin,
    standard_lattice: best_lat,
    equivalent_atoms: eq_atoms,
    asymmetric_sites: asym_sites,
    wyckoff_labels: wyck_labels,
  }
}

///|
/// Detects the space group of an arbitrary (e.g. P1) structure and returns a clean,
/// standardized `CrystalStructure` with the detected ITC space group and asymmetric unit.
pub fn CrystalStructure::symmetrize(
  self : CrystalStructure,
  symprec~ : Double = 1.0e-3,
) -> CrystalStructure raise CrystalError {
  let ds = detect_space_group(self, symprec~)
  CrystalStructure::new(
    self.name,
    ds.standard_lattice,
    ds.space_group,
    ds.asymmetric_sites,
  )
}
