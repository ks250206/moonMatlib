///|
/// Errors raised by materials featurization, feature scaling, PCA, and autonomous discovery routines.
#derive(Eq, Debug)
pub(all) suberror DiscoveryError {
  InvalidData(String)
  InvalidParameter(String)
  ModelFailed(String)
}

///|
/// Labeled numerical feature vector for a material composition or crystal structure.
#derive(Debug)
pub struct FeatureVector {
  label : String
  names : Array[String]
  values : Array[Double]
}

///|
fn is_finite(x : Double) -> Bool {
  !x.is_nan() && !x.is_inf()
}

///|
fn join_strings(items : Array[String], sep : String) -> String {
  let buf = StringBuilder()
  for i = 0; i < items.length(); i = i + 1 {
    if i > 0 {
      buf.write_string(sep)
    }
    buf.write_string(items[i])
  }
  buf.to_string()
}

///|
fn validate_feature_matrix(
  x : Array[Array[Double]],
  ctx : String,
) -> (Int32, Int32) raise DiscoveryError {
  let n = x.length()
  if n == 0 {
    raise InvalidData("\{ctx}: feature matrix must be non-empty")
  }
  let d = x[0].length()
  if d == 0 {
    raise InvalidData("\{ctx}: feature vectors must have at least 1 feature")
  }
  for i = 0; i < n; i = i + 1 {
    let row = x[i]
    if row.length() != d {
      raise InvalidData(
        "\{ctx}: row \{i} has length \{row.length()}, expected \{d}",
      )
    }
    for j = 0; j < d; j = j + 1 {
      if !is_finite(row[j]) {
        raise InvalidData("\{ctx}: non-finite value at row \{i}, col \{j}")
      }
    }
  }
  (n, d)
}

///|
/// Computes a deterministic, scale-invariant Magpie composition feature vector from `comp`.
///
/// Raises `InvalidData` if any constituent element lacks a required Magpie elemental
/// property (e.g. Pauling electronegativity or melting point for noble gases).
/// When `label` is empty, defaults to `comp.reduced_formula()`.
pub fn featurize_composition(
  comp : @composition.Composition,
  label~ : String = "",
) -> FeatureVector raise DiscoveryError {
  let magpie = @composition.magpie_features(comp) catch {
    _ =>
      raise InvalidData(
        "featurize_composition: failed to compute Magpie features for '\{comp.reduced_formula()}'",
      )
  }
  if !magpie.missing_properties.is_empty() {
    let missing = join_strings(magpie.missing_properties, ", ")
    raise InvalidData(
      "featurize_composition: composition '\{comp.reduced_formula()}' is missing elemental properties: \{missing}",
    )
  }
  let resolved_label = if label.is_empty() {
    comp.reduced_formula()
  } else {
    label
  }
  { label: resolved_label, names: magpie.names, values: magpie.values, }
}

///|
/// Computes a combined compositional (Magpie) and crystallographic structural feature vector
/// for `structure`:
/// - All Magpie composition descriptors extracted from `structure.expanded_sites()`
/// - Structural descriptors: `density_g_cm3`, `volume_per_atom_a3`, `packing_fraction`
///   (covalent-radius sphere volume / unit-cell volume), `mean_coordination_number` (within
///   `bond_cutoff`), `mean_nn_distance_a`, `space_group_number`, `is_centrosymmetric` (`0.0`/`1.0`)
/// - Normalized `rdf_n_bins`-bin Radial Distribution Function `g(r)` histogram over `[0, rdf_r_max]`.
pub fn featurize_structure(
  structure : @crystal.CrystalStructure,
  rdf_r_max~ : Double = 6.0,
  rdf_n_bins~ : Int32 = 12,
  bond_cutoff~ : Double = 3.0,
) -> FeatureVector raise DiscoveryError {
  if !is_finite(rdf_r_max) || rdf_r_max <= 0.0 {
    raise InvalidParameter(
      "featurize_structure: rdf_r_max must be finite and > 0, got \{rdf_r_max}",
    )
  }
  if rdf_n_bins < 1 {
    raise InvalidParameter(
      "featurize_structure: rdf_n_bins must be >= 1, got \{rdf_n_bins}",
    )
  }
  if !is_finite(bond_cutoff) || bond_cutoff <= 0.0 {
    raise InvalidParameter(
      "featurize_structure: bond_cutoff must be finite and > 0, got \{bond_cutoff}",
    )
  }
  let sites = structure.expanded_sites()
  let n_sites = sites.length()
  if n_sites == 0 {
    raise InvalidData("featurize_structure: structure has no expanded sites")
  }
  let cell_vol = structure.lattice.volume
  if !is_finite(cell_vol) || cell_vol <= 0.0 {
    raise InvalidData(
      "featurize_structure: lattice volume must be finite and > 0",
    )
  }

  // Extract unit-cell composition, total atomic count, and covalent-radius sphere volume.
  let counts : Map[String, Double] = Map([])
  let site_occs : Array[Double] = Array::make(n_sites, 0.0)
  let mut total_atoms = 0.0
  let mut sphere_vol = 0.0
  let four_thirds_pi = 4.0 / 3.0 * @math.PI
  for i = 0; i < n_sites; i = i + 1 {
    let s = sites[i]
    let mut s_occ = 0.0
    for occ in s.occupancies {
      let w = occ.occupancy
      if w > 0.0 {
        let sym = occ.species.element.symbol
        let prev = counts.get(sym).unwrap_or(0.0)
        counts.set(sym, prev + w)
        s_occ = s_occ + w
        total_atoms = total_atoms + w
        let prop = @composition.lookup_element_property(sym) catch {
          _ =>
            raise InvalidData(
              "featurize_structure: unknown element '\{sym}' in structure",
            )
        }
        let r = prop.covalent_radius_angstrom
        sphere_vol = sphere_vol + w * four_thirds_pi * r * r * r
      }
    }
    site_occs[i] = s_occ
  }
  if total_atoms <= 0.0 {
    raise InvalidData(
      "featurize_structure: structure has zero total site occupancy",
    )
  }
  let entries : Array[(String, Double)] = []
  counts.each(fn(sym, amt) { entries.push((sym, amt)) })
  let comp = @composition.Composition::from_amounts(entries) catch {
    _ =>
      raise InvalidData(
        "featurize_structure: failed to construct composition from expanded sites",
      )
  }
  let magpie = @composition.magpie_features(comp) catch {
    _ =>
      raise InvalidData(
        "featurize_structure: failed to compute Magpie features",
      )
  }
  if !magpie.missing_properties.is_empty() {
    let missing = join_strings(magpie.missing_properties, ", ")
    raise InvalidData(
      "featurize_structure: structure composition '\{comp.reduced_formula()}' is missing elemental properties: \{missing}",
    )
  }

  // Compute coordination numbers, nearest-neighbor distances, and RDF histogram in one pass.
  let max_radius = if rdf_r_max > bond_cutoff { rdf_r_max } else { bond_cutoff }
  let rdf_counts : Array[Double] = Array::make(rdf_n_bins, 0.0)
  let dr = rdf_r_max / rdf_n_bins.to_double()
  let mut weighted_cn_sum = 0.0
  let mut weighted_nn_sum = 0.0
  let mut nn_weight_sum = 0.0
  for i = 0; i < n_sites; i = i + 1 {
    let wi = site_occs[i]
    if wi <= 0.0 {
      continue
    }
    let nbs = structure.neighbors(i, max_radius) catch {
      _ =>
        raise InvalidData(
          "featurize_structure: neighbor search failed for site \{i}",
        )
    }
    let mut cn_i = 0.0
    let mut has_nn = false
    let mut nn_dist = 0.0
    for nb in nbs {
      let d = nb.distance
      if d <= 1.0e-8 {
        continue
      }
      let wj = site_occs[nb.site_index]
      if wj <= 0.0 {
        continue
      }
      if !has_nn {
        has_nn = true
        nn_dist = d
      }
      if d <= bond_cutoff + 1.0e-9 {
        cn_i = cn_i + wj
      }
      if d < rdf_r_max {
        let mut bin = (d / dr).floor().to_int()
        if bin < 0 {
          bin = 0
        } else if bin >= rdf_n_bins {
          bin = rdf_n_bins - 1
        }
        rdf_counts[bin] = rdf_counts[bin] + wi * wj
      }
    }
    weighted_cn_sum = weighted_cn_sum + wi * cn_i
    if has_nn {
      weighted_nn_sum = weighted_nn_sum + wi * nn_dist
      nn_weight_sum = nn_weight_sum + wi
    }
  }
  let mean_cn = weighted_cn_sum / total_atoms
  let mean_nn = if nn_weight_sum > 0.0 {
    weighted_nn_sum / nn_weight_sum
  } else {
    0.0
  }
  let density = structure.density_g_cm3()
  let vol_per_atom = cell_vol / total_atoms
  let packing_fraction = sphere_vol / cell_vol
  let sg_num = structure.space_group.number.to_double()
  let is_centro = if structure.space_group.centrosymmetric { 1.0 } else { 0.0 }

  // Normalize RDF histogram against ideal-gas pair density:
  // g_k = pair_count_k / (N_atoms * (N_atoms / V_cell) * (4/3 * pi * (r_{k+1}^3 - r_k^3)))
  let number_density = total_atoms / cell_vol
  let rdf_norm_prefactor = total_atoms * number_density * four_thirds_pi
  let names : Array[String] = []
  let values : Array[Double] = []
  for i = 0; i < magpie.names.length(); i = i + 1 {
    names.push(magpie.names[i])
    values.push(magpie.values[i])
  }
  names.push("density_g_cm3")
  values.push(density)
  names.push("volume_per_atom_a3")
  values.push(vol_per_atom)
  names.push("packing_fraction")
  values.push(packing_fraction)
  names.push("mean_coordination_number")
  values.push(mean_cn)
  names.push("mean_nn_distance_a")
  values.push(mean_nn)
  names.push("space_group_number")
  values.push(sg_num)
  names.push("is_centrosymmetric")
  values.push(is_centro)
  for k = 0; k < rdf_n_bins; k = k + 1 {
    let r0 = k.to_double() * dr
    let r1 = (k + 1).to_double() * dr
    let shell_factor = rdf_norm_prefactor * (r1 * r1 * r1 - r0 * r0 * r0)
    let g_k = if shell_factor > 0.0 {
      rdf_counts[k] / shell_factor
    } else {
      0.0
    }
    names.push("rdf_bin_\{k}")
    values.push(g_k)
  }
  let resolved_label = if structure.name.is_empty() {
    comp.reduced_formula()
  } else {
    structure.name
  }
  { label: resolved_label, names, values, }
}

///|
/// Zero-mean, unit-variance feature standardizer (`z = (x - mean) / std`).
/// Constant (zero-variance) columns are safely assigned `std = 1.0`.
#derive(Debug)
pub struct StandardScaler {
  means : Array[Double]
  stds : Array[Double]
}

///|
/// Fits column-wise means and standard deviations on `x` (`n_samples x n_features`).
pub fn StandardScaler::fit(
  x : Array[Array[Double]],
) -> StandardScaler raise DiscoveryError {
  let (n, d) = validate_feature_matrix(x, "StandardScaler::fit")
  let nf = n.to_double()
  let means = Array::make(d, 0.0)
  let stds = Array::make(d, 1.0)
  // Row-major passes for contiguous cache-friendly traversal of `x`.
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    for j = 0; j < d; j = j + 1 {
      means.unsafe_set(j, means.unsafe_get(j) + row.unsafe_get(j))
    }
  }
  for j = 0; j < d; j = j + 1 {
    means.unsafe_set(j, means.unsafe_get(j) / nf)
  }
  let vars = FixedArray::make(d, 0.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    for j = 0; j < d; j = j + 1 {
      let diff = row.unsafe_get(j) - means.unsafe_get(j)
      vars.unsafe_set(j, vars.unsafe_get(j) + diff * diff)
    }
  }
  for j = 0; j < d; j = j + 1 {
    let sd = (vars.unsafe_get(j) / nf).sqrt()
    stds.unsafe_set(j, if sd <= 1.0e-12 { 1.0 } else { sd })
  }
  { means, stds, }
}

///|
/// Standardizes a single feature vector `v` using the fitted means and standard deviations.
pub fn StandardScaler::transform_one(
  self : StandardScaler,
  v : Array[Double],
) -> Array[Double] raise DiscoveryError {
  let d = self.means.length()
  if v.length() != d {
    raise InvalidData(
      "StandardScaler::transform_one: expected \{d} features, got \{v.length()}",
    )
  }
  let out = Array::make(d, 0.0)
  for j = 0; j < d; j = j + 1 {
    let xj = v.unsafe_get(j)
    if !is_finite(xj) {
      raise InvalidData(
        "StandardScaler::transform_one: non-finite value at index \{j}",
      )
    }
    out.unsafe_set(j, (xj - self.means.unsafe_get(j)) / self.stds.unsafe_get(j))
  }
  out
}

///|
/// Standardizes a batch of feature vectors `x` using the fitted means and standard deviations.
pub fn StandardScaler::transform(
  self : StandardScaler,
  x : Array[Array[Double]],
) -> Array[Array[Double]] raise DiscoveryError {
  let n = x.length()
  let d = self.means.length()
  let inv_stds = FixedArray::make(d, 1.0)
  for j = 0; j < d; j = j + 1 {
    inv_stds.unsafe_set(j, 1.0 / self.stds.unsafe_get(j))
  }
  let out : Array[Array[Double]] = Array::make(n, [])
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    if row.length() != d {
      raise InvalidData(
        "StandardScaler::transform_one: expected \{d} features, got \{row.length()}",
      )
    }
    let z_row = Array::make(d, 0.0)
    for j = 0; j < d; j = j + 1 {
      let xj = row.unsafe_get(j)
      if !is_finite(xj) {
        raise InvalidData(
          "StandardScaler::transform_one: non-finite value at index \{j}",
        )
      }
      z_row.unsafe_set(
        j,
        (xj - self.means.unsafe_get(j)) * inv_stds.unsafe_get(j),
      )
    }
    out.unsafe_set(i, z_row)
  }
  out
}

///|
/// Principal Component Analysis (PCA) fit result on standardized feature vectors.
#derive(Debug)
pub struct PcaResult {
  scaler : StandardScaler
  components : Array[Array[Double]]
  explained_variance : Array[Double]
  explained_variance_ratio : Array[Double]
  transformed : Array[Array[Double]]
}

///|
/// Fits `StandardScaler` on an already-validated matrix `x` (`n x d`) and returns
/// `(scaler, z_flat)` where `z_flat` is the flat row-major standardized matrix (`n * d`).
fn fit_scaler_and_standardize_flat(
  x : Array[Array[Double]],
  n : Int32,
  d : Int32,
) -> (StandardScaler, FixedArray[Double]) {
  let nf = n.to_double()
  let means = Array::make(d, 0.0)
  let stds = Array::make(d, 1.0)
  let inv_stds = FixedArray::make(d, 1.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    for j = 0; j < d; j = j + 1 {
      means.unsafe_set(j, means.unsafe_get(j) + row.unsafe_get(j))
    }
  }
  for j = 0; j < d; j = j + 1 {
    means.unsafe_set(j, means.unsafe_get(j) / nf)
  }
  let vars = FixedArray::make(d, 0.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    for j = 0; j < d; j = j + 1 {
      let diff = row.unsafe_get(j) - means.unsafe_get(j)
      vars.unsafe_set(j, vars.unsafe_get(j) + diff * diff)
    }
  }
  for j = 0; j < d; j = j + 1 {
    let sd = (vars.unsafe_get(j) / nf).sqrt()
    if sd <= 1.0e-12 {
      stds.unsafe_set(j, 1.0)
      inv_stds.unsafe_set(j, 1.0)
    } else {
      stds.unsafe_set(j, sd)
      inv_stds.unsafe_set(j, 1.0 / sd)
    }
  }
  let z_flat = FixedArray::make(n * d, 0.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    let ri = i * d
    for j = 0; j < d; j = j + 1 {
      z_flat.unsafe_set(
        ri + j,
        (row.unsafe_get(j) - means.unsafe_get(j)) * inv_stds.unsafe_get(j),
      )
    }
  }
  ({ means, stds, }, z_flat)
}

///|
/// Applies deterministic largest-magnitude sign canonicalization to unit vector `vec`.
fn canonicalize_axis_sign(vec : Array[Double]) -> Unit {
  let d = vec.length()
  let mut max_abs = -1.0
  let mut sign = 1.0
  for r = 0; r < d; r = r + 1 {
    let v = vec.unsafe_get(r)
    let av = v.abs()
    if av > max_abs {
      max_abs = av
      sign = if v < 0.0 { -1.0 } else { 1.0 }
    }
  }
  if sign < 0.0 {
    for r = 0; r < d; r = r + 1 {
      vec.unsafe_set(r, -vec.unsafe_get(r))
    }
  }
}

///|
/// Completes an orthonormal nullspace axis in R^d orthogonal to `existing` via
/// Modified Gram-Schmidt starting from standard basis vectors.
fn complete_nullspace_axis(
  d : Int32,
  existing : Array[Array[Double]],
) -> Array[Double] {
  let k = existing.length()
  for basis = 0; basis < d; basis = basis + 1 {
    let vec = Array::make(d, 0.0)
    vec.unsafe_set(basis, 1.0)
    for m = 0; m < k; m = m + 1 {
      let em = existing.unsafe_get(m)
      let mut dot = 0.0
      for j = 0; j < d; j = j + 1 {
        dot = dot + vec.unsafe_get(j) * em.unsafe_get(j)
      }
      if dot != 0.0 {
        for j = 0; j < d; j = j + 1 {
          vec.unsafe_set(j, vec.unsafe_get(j) - dot * em.unsafe_get(j))
        }
      }
    }
    let mut norm2 = 0.0
    for j = 0; j < d; j = j + 1 {
      let vj = vec.unsafe_get(j)
      norm2 = norm2 + vj * vj
    }
    if norm2 > 1.0e-12 {
      let inv_norm = 1.0 / norm2.sqrt()
      for j = 0; j < d; j = j + 1 {
        vec.unsafe_set(j, vec.unsafe_get(j) * inv_norm)
      }
      canonicalize_axis_sign(vec)
      return vec
    }
  }
  let fallback = Array::make(d, 0.0)
  fallback.unsafe_set(0, 1.0)
  fallback
}

///|
/// Fits Principal Component Analysis (PCA) on `x` (`n_samples x n_features`):
/// standardizes features with `StandardScaler`, computes the exact symmetric covariance
/// eigendecomposition via `@linalg.eigh` (using the dual Gram matrix `G = (1/(n-1)) Z Z^T`
/// when `n_samples < n_features` and upper-triangle flat accumulation for `C = (1/(n-1)) Z^T Z`
/// when `n_samples >= n_features`), and projects onto the top `n_components` axes.
pub fn fit_pca(
  x : Array[Array[Double]],
  n_components~ : Int32 = 2,
) -> PcaResult raise DiscoveryError {
  let (n, d) = validate_feature_matrix(x, "fit_pca")
  if n < 2 {
    raise InvalidData("fit_pca: requires at least 2 samples, got \{n}")
  }
  if n_components < 1 || n_components > d {
    raise InvalidParameter(
      "fit_pca: n_components must be in [1, \{d}], got \{n_components}",
    )
  }
  let (scaler, z_flat) = fit_scaler_and_standardize_flat(x, n, d)
  let inv_denom = 1.0 / (n - 1).to_double()
  let components : Array[Array[Double]] = []
  let explained_variance : Array[Double] = []
  let explained_variance_ratio : Array[Double] = []

  if n < d {
    // Dual Gram matrix trick: G = (1/(n-1)) Z Z^T (n x n) shares all non-zero eigenvalues
    // with C = (1/(n-1)) Z^T Z (d x d), with exact principal axes v_k = Z^T u_k / ||Z^T u_k||.
    let gram_data = FixedArray::make(n * n, 0.0)
    for i = 0; i < n; i = i + 1 {
      let ri = i * d
      for j = i; j < n; j = j + 1 {
        let rj = j * d
        let mut s = 0.0
        for m = 0; m < d; m = m + 1 {
          s = s + z_flat.unsafe_get(ri + m) * z_flat.unsafe_get(rj + m)
        }
        let g_ij = s * inv_denom
        gram_data.unsafe_set(i * n + j, g_ij)
        gram_data.unsafe_set(j * n + i, g_ij)
      }
    }
    let gram = @matrix.Matrix::from_fixed(n, n, gram_data) catch {
      _ => raise ModelFailed("fit_pca: failed to construct dual Gram matrix")
    }
    let eig = @linalg.eigh(gram) catch {
      _ => raise ModelFailed("fit_pca: symmetric eigendecomposition failed")
    }
    let mut total_var = 0.0
    let mut ev_max = 0.0
    for i = 0; i < n; i = i + 1 {
      let ev = eig.eigenvalues[i]
      if ev > 0.0 {
        total_var = total_var + ev
        if ev > ev_max {
          ev_max = ev
        }
      }
    }
    let ev_tol = 1.0e-12 * ev_max
    for k = 0; k < n_components; k = k + 1 {
      if k < n {
        let col = n - 1 - k
        let raw_ev = eig.eigenvalues[col]
        let ev = if raw_ev < 0.0 { 0.0 } else { raw_ev }
        if ev_max > 0.0 && ev > ev_tol {
          let vec = Array::make(d, 0.0)
          for i = 0; i < n; i = i + 1 {
            let ui = eig.eigenvectors.unsafe_get(i, col)
            if ui != 0.0 {
              let ri = i * d
              for j = 0; j < d; j = j + 1 {
                vec.unsafe_set(
                  j,
                  vec.unsafe_get(j) + ui * z_flat.unsafe_get(ri + j),
                )
              }
            }
          }
          // Re-orthogonalize against prior components for machine-precision orthogonality.
          for m = 0; m < components.length(); m = m + 1 {
            let prev = components.unsafe_get(m)
            let mut dot = 0.0
            for j = 0; j < d; j = j + 1 {
              dot = dot + vec.unsafe_get(j) * prev.unsafe_get(j)
            }
            if dot != 0.0 {
              for j = 0; j < d; j = j + 1 {
                vec.unsafe_set(j, vec.unsafe_get(j) - dot * prev.unsafe_get(j))
              }
            }
          }
          let mut norm2 = 0.0
          for j = 0; j < d; j = j + 1 {
            let vj = vec.unsafe_get(j)
            norm2 = norm2 + vj * vj
          }
          let norm = norm2.sqrt()
          if norm > 1.0e-12 {
            let inv_norm = 1.0 / norm
            for j = 0; j < d; j = j + 1 {
              vec.unsafe_set(j, vec.unsafe_get(j) * inv_norm)
            }
            canonicalize_axis_sign(vec)
            components.push(vec)
            explained_variance.push(ev)
            explained_variance_ratio.push(
              if total_var > 0.0 {
                ev / total_var
              } else {
                0.0
              },
            )
            continue
          }
        }
      }
      // Nullspace component (zero eigenvalue).
      components.push(complete_nullspace_axis(d, components))
      explained_variance.push(0.0)
      explained_variance_ratio.push(0.0)
    }
  } else {
    // Primal covariance matrix C = (1/(n-1)) Z^T Z (d x d):
    // accumulate upper triangle in row-major rank-1 order, then mirror to lower triangle.
    let cov_data = FixedArray::make(d * d, 0.0)
    for i = 0; i < n; i = i + 1 {
      let ri = i * d
      for j = 0; j < d; j = j + 1 {
        let zij = z_flat.unsafe_get(ri + j)
        let cj = j * d
        for k = j; k < d; k = k + 1 {
          cov_data.unsafe_set(
            cj + k,
            cov_data.unsafe_get(cj + k) + zij * z_flat.unsafe_get(ri + k),
          )
        }
      }
    }
    for j = 0; j < d; j = j + 1 {
      let cj = j * d
      cov_data.unsafe_set(cj + j, cov_data.unsafe_get(cj + j) * inv_denom)
      for k = j + 1; k < d; k = k + 1 {
        let c_jk = cov_data.unsafe_get(cj + k) * inv_denom
        cov_data.unsafe_set(cj + k, c_jk)
        cov_data.unsafe_set(k * d + j, c_jk)
      }
    }
    let cov = @matrix.Matrix::from_fixed(d, d, cov_data) catch {
      _ => raise ModelFailed("fit_pca: failed to construct covariance matrix")
    }
    let eig = @linalg.eigh(cov) catch {
      _ => raise ModelFailed("fit_pca: symmetric eigendecomposition failed")
    }
    let mut total_var = 0.0
    for j = 0; j < d; j = j + 1 {
      let ev = eig.eigenvalues[j]
      if ev > 0.0 {
        total_var = total_var + ev
      }
    }
    for k = 0; k < n_components; k = k + 1 {
      // `@linalg.eigh` sorts eigenvalues ascending; top components live at `d - 1 - k`.
      let col = d - 1 - k
      let raw_ev = eig.eigenvalues[col]
      let ev = if raw_ev < 0.0 { 0.0 } else { raw_ev }
      let vec = Array::make(d, 0.0)
      for r = 0; r < d; r = r + 1 {
        vec.unsafe_set(r, eig.eigenvectors.unsafe_get(r, col))
      }
      canonicalize_axis_sign(vec)
      components.push(vec)
      explained_variance.push(ev)
      explained_variance_ratio.push(
        if total_var > 0.0 {
          ev / total_var
        } else {
          0.0
        },
      )
    }
  }

  let transformed : Array[Array[Double]] = Array::make(n, [])
  for i = 0; i < n; i = i + 1 {
    let ri = i * d
    let proj = Array::make(n_components, 0.0)
    for k = 0; k < n_components; k = k + 1 {
      let ck = components.unsafe_get(k)
      let mut dot = 0.0
      for j = 0; j < d; j = j + 1 {
        dot = dot + z_flat.unsafe_get(ri + j) * ck.unsafe_get(j)
      }
      proj.unsafe_set(k, dot)
    }
    transformed.unsafe_set(i, proj)
  }
  {
    scaler,
    components,
    explained_variance,
    explained_variance_ratio,
    transformed,
  }
}

///|
/// Projects new samples `x` into the fitted PCA subspace using the stored `StandardScaler`
/// and principal axes.
pub fn PcaResult::project(
  self : PcaResult,
  x : Array[Array[Double]],
) -> Array[Array[Double]] raise DiscoveryError {
  let n = x.length()
  let k_dim = self.components.length()
  let d = self.scaler.means.length()
  let inv_stds = FixedArray::make(d, 1.0)
  for j = 0; j < d; j = j + 1 {
    inv_stds.unsafe_set(j, 1.0 / self.scaler.stds.unsafe_get(j))
  }
  let z_buf = FixedArray::make(d, 0.0)
  let out : Array[Array[Double]] = Array::make(n, [])
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    if row.length() != d {
      raise InvalidData(
        "StandardScaler::transform_one: expected \{d} features, got \{row.length()}",
      )
    }
    for j = 0; j < d; j = j + 1 {
      let xj = row.unsafe_get(j)
      if !is_finite(xj) {
        raise InvalidData(
          "StandardScaler::transform_one: non-finite value at index \{j}",
        )
      }
      z_buf.unsafe_set(
        j,
        (xj - self.scaler.means.unsafe_get(j)) * inv_stds.unsafe_get(j),
      )
    }
    let proj = Array::make(k_dim, 0.0)
    for k = 0; k < k_dim; k = k + 1 {
      let ck = self.components.unsafe_get(k)
      let mut dot = 0.0
      for j = 0; j < d; j = j + 1 {
        dot = dot + z_buf.unsafe_get(j) * ck.unsafe_get(j)
      }
      proj.unsafe_set(k, dot)
    }
    out.unsafe_set(i, proj)
  }
  out
}
