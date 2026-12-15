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
/// Validates `x` (`n x d`, non-empty, rectangular, finite) and packs it into a
/// contiguous row-major `@matrix.Matrix`.
fn pack_feature_matrix(
  x : Array[Array[Double]],
  ctx : String,
) -> @matrix.Matrix raise DiscoveryError {
  let n = x.length()
  if n == 0 {
    raise InvalidData("\{ctx}: feature matrix must be non-empty")
  }
  let d = x.unsafe_get(0).length()
  if d == 0 {
    raise InvalidData("\{ctx}: feature vectors must have at least 1 feature")
  }
  let data = FixedArray::make(n * d, 0.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    if row.length() != d {
      raise InvalidData(
        "\{ctx}: row \{i} has length \{row.length()}, expected \{d}",
      )
    }
    let off = i * d
    for j = 0; j < d; j = j + 1 {
      let v = row.unsafe_get(j)
      if !is_finite(v) {
        raise InvalidData("\{ctx}: non-finite value at row \{i}, col \{j}")
      }
      data.unsafe_set(off + j, v)
    }
  }
  @matrix.Matrix::from_fixed(n, d, data) catch {
    _ => raise ModelFailed("\{ctx}: failed to construct feature matrix")
  }
}

///|
/// Validates non-empty `x` against expected column count `d` and finiteness, packing
/// it into a contiguous row-major `@matrix.Matrix`.
fn pack_feature_matrix_cols(
  x : Array[Array[Double]],
  d : Int32,
  ctx : String,
) -> @matrix.Matrix raise DiscoveryError {
  let n = x.length()
  let data = FixedArray::make(n * d, 0.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    if row.length() != d {
      raise InvalidData("\{ctx}: expected \{d} features, got \{row.length()}")
    }
    let off = i * d
    for j = 0; j < d; j = j + 1 {
      let v = row.unsafe_get(j)
      if !is_finite(v) {
        raise InvalidData("\{ctx}: non-finite value at index \{j}")
      }
      data.unsafe_set(off + j, v)
    }
  }
  @matrix.Matrix::from_fixed(n, d, data) catch {
    _ => raise ModelFailed("\{ctx}: failed to construct feature matrix")
  }
}

///|
/// Packs an already-validated rectangular feature matrix `x` (`n x d`) into a
/// contiguous row-major `@matrix.Matrix`.
fn pack_validated_matrix(
  x : Array[Array[Double]],
  ctx : String,
) -> @matrix.Matrix raise DiscoveryError {
  let n = x.length()
  let d = x.unsafe_get(0).length()
  let data = FixedArray::make(n * d, 0.0)
  for i = 0; i < n; i = i + 1 {
    let row = x.unsafe_get(i)
    let off = i * d
    for j = 0; j < d; j = j + 1 {
      data.unsafe_set(off + j, row.unsafe_get(j))
    }
  }
  @matrix.Matrix::from_fixed(n, d, data) catch {
    _ => raise ModelFailed("\{ctx}: failed to construct feature matrix")
  }
}

///|
/// Fits `@stats.StandardScaler` on `mat`, normalizes near-zero floating-point
/// standard deviations (`<= 1e-12`) to `1.0`, and counts non-constant columns.
fn fit_core_scaler_with_active(
  mat : @matrix.Matrix,
  ctx : String,
) -> (@stats.StandardScaler, Int32) raise DiscoveryError {
  let core = @stats.StandardScaler::fit(mat) catch {
    err => raise InvalidData("\{ctx}: \{err}")
  }
  let n = mat.rows()
  let d = mat.cols()
  let raw = mat.raw_data()
  let mut active = 0
  for j = 0; j < d; j = j + 1 {
    let sd = core.scale.unsafe_get(j)
    if sd <= 1.0e-12 {
      core.scale.unsafe_set(j, 1.0)
    } else if sd != 1.0 {
      active = active + 1
    } else {
      let v0 = raw.unsafe_get(j)
      let mut varies = false
      for i = 1; i < n; i = i + 1 {
        if raw.unsafe_get(i * d + j) != v0 {
          varies = true
          break
        }
      }
      if varies {
        active = active + 1
      }
    }
  }
  (core, active)
}

///|
/// Fits `@stats.StandardScaler` on `mat` and normalizes near-zero floating-point
/// standard deviations (`<= 1e-12`) to `1.0` for numerical stability on constant features.
fn fit_core_scaler(
  mat : @matrix.Matrix,
  ctx : String,
) -> @stats.StandardScaler raise DiscoveryError {
  let core = @stats.StandardScaler::fit(mat) catch {
    err => raise InvalidData("\{ctx}: \{err}")
  }
  let d = core.scale.length()
  for j = 0; j < d; j = j + 1 {
    if core.scale.unsafe_get(j) <= 1.0e-12 {
      core.scale.unsafe_set(j, 1.0)
    }
  }
  core
}

///|
/// Zero-mean, unit-variance feature standardizer (`z = (x - mean) / std`).
/// Constant (zero-variance) columns are safely assigned `std = 1.0`.
#derive(Debug)
pub struct StandardScaler {
  means : Array[Double]
  stds : Array[Double]
  priv core : @stats.StandardScaler
}

///|
/// Fits column-wise means and standard deviations on `x` (`n_samples x n_features`)
/// by delegating to `@stats.StandardScaler::fit`.
pub fn StandardScaler::fit(
  x : Array[Array[Double]],
) -> StandardScaler raise DiscoveryError {
  let mat = pack_feature_matrix(x, "StandardScaler::fit")
  let core = fit_core_scaler(mat, "StandardScaler::fit")
  { means: core.mean, stds: core.scale, core, }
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
  for j = 0; j < d; j = j + 1 {
    if !is_finite(v.unsafe_get(j)) {
      raise InvalidData(
        "StandardScaler::transform_one: non-finite value at index \{j}",
      )
    }
  }
  self.core.transform_row(v) catch {
    err => raise InvalidData("StandardScaler::transform_one: \{err}")
  }
}

///|
/// Standardizes a batch of feature vectors `x` using the fitted means and standard deviations.
pub fn StandardScaler::transform(
  self : StandardScaler,
  x : Array[Array[Double]],
) -> Array[Array[Double]] raise DiscoveryError {
  if x.is_empty() {
    return []
  }
  let mat = pack_feature_matrix_cols(
    x,
    self.means.length(),
    "StandardScaler::transform",
  )
  let z_mat = self.core.transform(mat) catch {
    err => raise InvalidData("StandardScaler::transform: \{err}")
  }
  z_mat.to_rows()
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
  priv core : @stats.PcaResult
}

///|
/// Fits Principal Component Analysis (PCA) on `x` (`n_samples x n_features`):
/// standardizes features with `@stats.StandardScaler`, computes exact PCA via `@stats.pca`
/// (using the dual Gram matrix `G = (1/(n-1)) Z Z^T` when `n_samples < n_features` with
/// MGS re-orthogonalization and nullspace completion, or primal covariance when
/// `n_samples >= n_features`), and projects onto the top `n_components` axes.
pub fn fit_pca(
  x : Array[Array[Double]],
  n_components~ : Int32 = 2,
) -> PcaResult raise DiscoveryError {
  let mat = pack_feature_matrix(x, "fit_pca")
  let n = mat.rows()
  let d = mat.cols()
  if n < 2 {
    raise InvalidData("fit_pca: requires at least 2 samples, got \{n}")
  }
  if n_components < 1 || n_components > d {
    raise InvalidParameter(
      "fit_pca: n_components must be in [1, \{d}], got \{n_components}",
    )
  }
  let core_scaler = fit_core_scaler(mat, "fit_pca")
  let z_mat = core_scaler.transform(mat) catch {
    err => raise ModelFailed("fit_pca: feature standardization failed: \{err}")
  }
  let core_pca = @stats.pca(z_mat, n_components~) catch {
    err => raise ModelFailed("fit_pca: PCA decomposition failed: \{err}")
  }
  {
    scaler: {
      means: core_scaler.mean,
      stds: core_scaler.scale,
      core: core_scaler,
    },
    components: core_pca.components.to_rows(),
    explained_variance: core_pca.explained_variance,
    explained_variance_ratio: core_pca.explained_variance_ratio,
    transformed: core_pca.transformed.to_rows(),
    core: core_pca,
  }
}

///|
/// Projects new samples `x` into the fitted PCA subspace using the stored `StandardScaler`
/// and principal axes.
pub fn PcaResult::project(
  self : PcaResult,
  x : Array[Array[Double]],
) -> Array[Array[Double]] raise DiscoveryError {
  if x.is_empty() {
    return []
  }
  let d = self.scaler.means.length()
  if x.length() == 1 {
    let row = x.unsafe_get(0)
    if row.length() != d {
      raise InvalidData(
        "PcaResult::project: expected \{d} features, got \{row.length()}",
      )
    }
    for j = 0; j < d; j = j + 1 {
      if !is_finite(row.unsafe_get(j)) {
        raise InvalidData("PcaResult::project: non-finite value at index \{j}")
      }
    }
    let z_row = self.scaler.core.transform_row(row) catch {
      err => raise InvalidData("PcaResult::project: \{err}")
    }
    let proj = self.core.transform_row(z_row) catch {
      err => raise ModelFailed("PcaResult::project: \{err}")
    }
    return [proj]
  }
  let mat = pack_feature_matrix_cols(x, d, "PcaResult::project")
  let z_mat = self.scaler.core.transform(mat) catch {
    err => raise InvalidData("PcaResult::project: \{err}")
  }
  let t_mat = self.core.transform(z_mat) catch {
    err => raise ModelFailed("PcaResult::project: \{err}")
  }
  t_mat.to_rows()
}
