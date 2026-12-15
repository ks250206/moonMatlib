///|
/// Exact SI (2019) molar gas constant R in J / (mol * K).
const GAS_CONSTANT_R : Double = 8.31446261815324

///|
/// Candidate oxidation-state assignment for a `Composition`, ranked by descending
/// heuristic `score`.
///
/// For uniform integer solutions (`is_mixed_valence == false`), every oxidation state
/// in `states` is an exact integer represented as `Double`. When `is_mixed_valence == true`,
/// one multivalent element carries its exact charge-neutralizing fractional average
/// oxidation state (e.g., `Fe = +8/3` in `Fe3O4`, `Mn = +3.5` in `LiMn2O4`,
/// `Mn = +3.3` in `La0.7Sr0.3MnO3`).
#derive(Eq, Debug)
pub struct OxidationGuess {
  states : Array[(String, Double)]
  score : Double
  is_mixed_valence : Bool
}

///|
/// Checks whether `comp` is electrically neutral under the supplied `(symbol, oxidation_state)`
/// assignments: `|sum_i n_i * q_i| <= tol` (default `tol = 1e-4`).
///
/// Returns `false` if any element in `comp` is missing from `states` or has a non-finite state.
pub fn is_charge_balanced(
  comp : Composition,
  states : Array[(String, Double)],
  tol~ : Double = 1.0e-4,
) -> Bool {
  if tol.is_nan() || tol.is_inf() || tol < 0.0 {
    return false
  }
  let map : Map[String, Double] = Map([])
  for pair in states {
    let (sym, q) = pair
    if q.is_nan() || q.is_inf() {
      return false
    }
    let idx = find_element_index_normalized_raw(sym)
    if idx >= 0 {
      map.set(element_records.unsafe_get(idx).symbol, q)
    } else {
      let mut has_non_ws = false
      for i = 0; i < sym.length(); i = i + 1 {
        let cu = sym.code_unit_at(i).to_int()
        if cu != 32 && cu != 9 && cu != 10 && cu != 13 {
          has_non_ws = true
          break
        }
      }
      if !has_non_ws {
        return false
      }
    }
  }
  let mut total_charge = 0.0
  for entry in comp.entries() {
    match map.get(entry.0) {
      Some(q) => total_charge = total_charge + entry.1 * q
      None => return false
    }
  }
  total_charge.abs() <= tol
}

///|
fn oxidation_rank_prior(rank : Int32) -> Double {
  match rank {
    0 => 1.0
    1 => 0.65
    2 => 0.40
    3 => 0.25
    _ => 0.15
  }
}

///|
fn compute_en_factor(ens : Array[Double?], qs : Array[Double]) -> Double {
  let k = qs.length()
  let mut en_factor = 1.0
  for i = 0; i < k; i = i + 1 {
    for j = i + 1; j < k; j = j + 1 {
      match (ens[i], ens[j]) {
        (Some(ei), Some(ej)) => {
          let qi = qs[i]
          let qj = qs[j]
          // Penalize electronegativity inversion between cation and anion.
          if (qi > 0.0 && qj < 0.0 && ei > ej + 0.05) ||
            (qi < 0.0 && qj > 0.0 && ej > ei + 0.05) {
            en_factor = en_factor * 0.05
          }
        }
        _ => ()
      }
    }
  }
  en_factor
}

///|
/// Backtracking search over common elemental oxidation states to find charge-neutral
/// oxidation-state assignments (`|sum_i n_i * q_i| <= 1e-4`).
///
/// First searches for pure integer uniform assignments (`is_mixed_valence == false`).
/// When `allow_mixed_valence` is `true` (default) and no pure integer solution exists,
/// allows one multivalent element (with at least 2 common oxidation states) to adopt
/// the exact charge-neutralizing fractional average oxidation state strictly bracketed
/// by two same-sign common oxidation states (e.g. `Fe3O4`, `Mn3O4`, `LiMn2O4`,
/// `La0.7Sr0.3MnO3`).
///
/// Results are scored by combining common-state priors and Pauling electronegativity
/// ordering consistency (penalizing cation/anion electronegativity inversions), and
/// returned in descending score order (up to `max_results`, default `5`).
pub fn guess_oxidation_states(
  comp : Composition,
  max_results~ : Int32 = 5,
  allow_mixed_valence~ : Bool = true,
) -> Array[OxidationGuess] {
  if max_results <= 0 {
    return []
  }
  let entries = comp.entries()
  let k = entries.length()
  if k == 0 {
    return []
  }
  // Pure elemental substance -> oxidation state 0.
  if k == 1 {
    return [
      { states: [(entries[0].0, 0.0)], score: 1.0, is_mixed_valence: false, },
    ]
  }
  let symbols : Array[String] = []
  let amounts : Array[Double] = []
  let ens : Array[Double?] = []
  let candidates : Array[Array[Int32]] = []
  for entry in entries {
    let (sym, amt) = entry
    match find_element_index_exact(sym) {
      Some(idx) => {
        let r = element_records[idx]
        if r.oxidation_states.is_empty() {
          return []
        }
        let ox = Array::makei(r.oxidation_states.length(), fn(i) {
          r.oxidation_states[i]
        })
        symbols.push(sym)
        amounts.push(amt)
        ens.push(r.electronegativity)
        candidates.push(ox)
      }
      None => return []
    }
  }
  // Precompute suffix min/max achievable charge bounds for branch-and-bound pruning.
  let min_rem : Array[Double] = Array::make(k + 1, 0.0)
  let max_rem : Array[Double] = Array::make(k + 1, 0.0)
  let min_ox : Array[Int32] = Array::make(k, 0)
  let max_ox : Array[Int32] = Array::make(k, 0)
  for i = k - 1; i >= 0; i = i - 1 {
    let oxs = candidates[i]
    let mut mn = oxs[0]
    let mut mx = oxs[0]
    for q in oxs {
      if q < mn {
        mn = q
      }
      if q > mx {
        mx = q
      }
    }
    min_ox[i] = mn
    max_ox[i] = mx
    min_rem[i] = min_rem[i + 1] + amounts[i] * mn.to_double()
    max_rem[i] = max_rem[i + 1] + amounts[i] * mx.to_double()
  }
  let charge_tol = 1.0e-4
  let chosen_q : Array[Int32] = Array::make(k, 0)
  let chosen_rank : Array[Int32] = Array::make(k, 0)
  let results : Array[OxidationGuess] = []
  let mut visited_nodes = 0
  let max_nodes = 200000
  fn dfs(idx : Int32, curr_charge : Double) -> Unit {
    if visited_nodes >= max_nodes {
      return
    }
    visited_nodes = visited_nodes + 1
    if curr_charge + max_rem[idx] < -charge_tol ||
      curr_charge + min_rem[idx] > charge_tol {
      return
    }
    if idx == k {
      if curr_charge.abs() <= charge_tol {
        let mut prior = 1.0
        for i = 0; i < k; i = i + 1 {
          prior = prior * oxidation_rank_prior(chosen_rank[i])
        }
        let qs = Array::makei(k, fn(i) { chosen_q[i].to_double() })
        let en_factor = compute_en_factor(ens, qs)
        let states : Array[(String, Double)] = Array::makei(k, fn(i) {
          (symbols[i], qs[i])
        })
        results.push({
          states,
          score: prior * en_factor,
          is_mixed_valence: false,
        })
      }
      return
    }
    let oxs = candidates[idx]
    for r = 0; r < oxs.length(); r = r + 1 {
      let q = oxs[r]
      chosen_q[idx] = q
      chosen_rank[idx] = r
      dfs(idx + 1, curr_charge + amounts[idx] * q.to_double())
    }
  }

  dfs(0, 0.0)

  // Mixed-valence fallback when no pure integer assignment exists:
  // allow 1 multivalent element `mv` to take the exact charge-neutralizing fractional
  // average oxidation state strictly between two of its same-sign common states.
  if allow_mixed_valence && results.is_empty() {
    for mv = 0; mv < k; mv = mv + 1 {
      let mv_oxs = candidates[mv]
      if mv_oxs.length() < 2 || min_ox[mv] == max_ox[mv] {
        continue
      }
      let q_min = min_ox[mv].to_double()
      let q_max = max_ox[mv].to_double()
      let mv_amt = amounts[mv]
      // Suffix charge bounds excluding `mv` (which spans [q_min, q_max] continuously).
      let mv_min_rem : Array[Double] = Array::make(k + 1, 0.0)
      let mv_max_rem : Array[Double] = Array::make(k + 1, 0.0)
      for i = k - 1; i >= 0; i = i - 1 {
        mv_min_rem[i] = mv_min_rem[i + 1] + amounts[i] * min_ox[i].to_double()
        mv_max_rem[i] = mv_max_rem[i + 1] + amounts[i] * max_ox[i].to_double()
      }
      let mut mv_visited = 0
      fn dfs_mv(idx : Int32, other_charge : Double) -> Unit {
        if mv_visited >= max_nodes {
          return
        }
        mv_visited = mv_visited + 1
        // Remaining charge including mv's range [mv_amt * q_min, mv_amt * q_max] if idx <= mv,
        // or already accounted via mv's range if idx > mv.
        let (rem_lo, rem_hi) = if idx <= mv {
          (mv_min_rem[idx], mv_max_rem[idx])
        } else {
          (mv_min_rem[idx] + mv_amt * q_min, mv_max_rem[idx] + mv_amt * q_max)
        }
        if other_charge + rem_hi < -charge_tol ||
          other_charge + rem_lo > charge_tol {
          return
        }
        if idx == k {
          let q_m = -other_charge / mv_amt
          if q_m <= q_min + 1.0e-5 || q_m >= q_max - 1.0e-5 {
            return
          }
          // Skip if q_m coincides with an existing integer common state of `mv`.
          for q in mv_oxs {
            if (q_m - q.to_double()).abs() <= 1.0e-4 {
              return
            }
          }
          // Find tightest bracketing common oxidation states q_lo < q_m < q_hi.
          let mut has_lo = false
          let mut q_lo : Int32 = 0
          let mut rank_lo : Int32 = 0
          let mut has_hi = false
          let mut q_hi : Int32 = 0
          let mut rank_hi : Int32 = 0
          for r = 0; r < mv_oxs.length(); r = r + 1 {
            let q = mv_oxs[r]
            let qf = q.to_double()
            if qf < q_m && (!has_lo || q > q_lo) {
              has_lo = true
              q_lo = q
              rank_lo = r
            }
            if qf > q_m && (!has_hi || q < q_hi) {
              has_hi = true
              q_hi = q
              rank_hi = r
            }
          }
          if !has_lo || !has_hi {
            return
          }
          // Disallow opposite-sign bracketing (e.g. mixing anionic and cationic states on one site).
          if q_lo < 0 && q_hi > 0 {
            return
          }
          let span = (q_hi - q_lo).to_double()
          let alpha = (q_m - q_lo.to_double()) / span
          let pair_prior = (
              (1.0 - alpha) * oxidation_rank_prior(rank_lo) +
              alpha * oxidation_rank_prior(rank_hi)
            ) /
            span
          let mut prior = 0.85 * pair_prior
          for i = 0; i < k; i = i + 1 {
            if i != mv {
              prior = prior * oxidation_rank_prior(chosen_rank[i])
            }
          }
          let qs = Array::makei(k, fn(i) {
            if i == mv {
              q_m
            } else {
              chosen_q[i].to_double()
            }
          })
          let en_factor = compute_en_factor(ens, qs)
          let states : Array[(String, Double)] = Array::makei(k, fn(i) {
            (symbols[i], qs[i])
          })
          results.push({
            states,
            score: prior * en_factor,
            is_mixed_valence: true,
          })
          return
        }
        if idx == mv {
          dfs_mv(idx + 1, other_charge)
          return
        }
        let oxs = candidates[idx]
        for r = 0; r < oxs.length(); r = r + 1 {
          let q = oxs[r]
          chosen_q[idx] = q
          chosen_rank[idx] = r
          dfs_mv(idx + 1, other_charge + amounts[idx] * q.to_double())
        }
      }

      dfs_mv(0, 0.0)
    }
  }

  results.sort_by(fn(a, b) {
    let cmp = b.score.compare(a.score)
    if cmp != 0 {
      cmp
    } else {
      // Deterministic tie-break by lexicographic oxidation states.
      let mut res = 0
      for i = 0; i < a.states.length(); i = i + 1 {
        let c = b.states[i].1.compare(a.states[i].1)
        if c != 0 {
          res = c
          break
        }
      }
      res
    }
  })
  let out_len = if results.length() < max_results {
    results.length()
  } else {
    max_results
  }
  Array::makei(out_len, fn(i) { results[i] })
}

///|
/// Geometric and ML-derived perovskite formability factors for ABX3 compounds.
#derive(Eq, Debug)
pub struct PerovskiteFactors {
  /// Goldschmidt tolerance factor `t = (r_A + r_X) / (sqrt(2) * (r_B + r_X))`.
  goldschmidt_t : Double
  /// Octahedral factor `mu = r_B / r_X`.
  octahedral_mu : Double
  /// Bartel et al. (2019, Sci. Adv.) tolerance factor `tau`.
  bartel_tau : Double
  /// Stability prediction: `r_A > r_B` and `bartel_tau < 4.18`.
  is_stable_perovskite : Bool
}

///|
/// Computes Goldschmidt `t`, octahedral factor `mu`, and Bartel et al. (2019, Sci. Adv.)
/// tolerance factor `tau` for an `ABX3` perovskite with ionic radii `r_a`, `r_b`, `r_x` (Å)
/// and A-site oxidation state `n_a` (default `2.0`, e.g. `Ba2+`, `Sr2+`, `Ca2+`).
///
/// Formulae:
/// - `t = (r_A + r_X) / (sqrt(2) * (r_B + r_X))`
/// - `mu = r_B / r_X`
/// - `tau = (r_X / r_B) - n_A * (n_A - (r_A / r_B) / ln(r_A / r_B))`
/// - `is_stable_perovskite = (r_A > r_B) && (tau < 4.18)`
pub fn perovskite_tolerance_factors(
  r_a : Double,
  r_b : Double,
  r_x : Double,
  n_a~ : Double = 2.0,
) -> PerovskiteFactors raise CompositionError {
  if r_a.is_nan() || r_a.is_inf() || r_a <= 0.0 {
    raise InvalidParameter("r_a must be finite and positive, got \{r_a}")
  }
  if r_b.is_nan() || r_b.is_inf() || r_b <= 0.0 {
    raise InvalidParameter("r_b must be finite and positive, got \{r_b}")
  }
  if r_x.is_nan() || r_x.is_inf() || r_x <= 0.0 {
    raise InvalidParameter("r_x must be finite and positive, got \{r_x}")
  }
  if n_a.is_nan() || n_a.is_inf() || n_a <= 0.0 {
    raise InvalidParameter("n_a must be finite and positive, got \{n_a}")
  }
  let ratio = r_a / r_b
  if (ratio - 1.0).abs() < 1.0e-6 {
    raise InvalidParameter(
      "r_a / r_b is too close to 1.0 when evaluating Bartel tau (|r_a / r_b - 1| < 1e-6)",
    )
  }
  let goldschmidt_t = (r_a + r_x) / (2.0.sqrt() * (r_b + r_x))
  let octahedral_mu = r_b / r_x
  let bartel_tau = r_x / r_b - n_a * (n_a - ratio / @math.ln(ratio))
  let is_stable_perovskite = r_a > r_b && bartel_tau < 4.18
  { goldschmidt_t, octahedral_mu, bartel_tau, is_stable_perovskite, }
}

///|
/// High-Entropy Alloy (HEA) empirical solid-solution descriptors.
#derive(Eq, Debug)
pub struct HeaDescriptors {
  /// Ideal configurational mixing entropy `-R * sum_i c_i * ln(c_i)` in J/(mol*K).
  delta_s_mix_j_mol_k : Double
  /// Dimensionless ideal mixing entropy `Delta S_mix / R = -sum_i c_i * ln(c_i)`.
  delta_s_mix_over_r : Double
  /// Valence electron concentration `VEC = sum_i c_i * VEC_i`.
  vec : Double
  /// Atomic-size mismatch `delta = 100 * sqrt(sum_i c_i * (1 - r_i / r_bar)^2)` (%)
  /// computed using Goldschmidt CN12 metallic radii (falling back to covalent radius
  /// only for non-metallic elements whose `metallic_radius_angstrom` is `None`).
  atomic_size_mismatch_pct : Double
  /// Pauling electronegativity mismatch `Delta chi = sqrt(sum_i c_i * (chi_i - chi_bar)^2)`.
  electronegativity_mismatch : Double
  /// Composition-weighted mean metallic radius `r_bar` (Å) (falling back to covalent
  /// radius for non-metallic elements lacking a CN12 metallic radius).
  mean_radius_angstrom : Double
  /// Rule-of-mixtures mean melting point `T_m = sum_i c_i * T_{m,i}` (K).
  mean_melting_point_k : Double
}

///|
/// Computes standard High-Entropy Alloy (HEA) descriptors for `comp`:
/// ideal mixing entropy (`Delta S_mix` and `Delta S_mix / R`), VEC, atomic-size
/// mismatch `delta` (%), Pauling electronegativity mismatch `Delta chi`, mean
/// atomic radius, and rule-of-mixtures mean melting point.
///
/// Atomic radii use Goldschmidt CN12 / Miracle & Senkov (2017) `metallic_radius_angstrom`,
/// falling back to `covalent_radius_angstrom` only if an element has `None` for its
/// metallic radius (e.g. interstitial non-metals like C, N, B, Si).
pub fn hea_descriptors(
  comp : Composition,
) -> HeaDescriptors raise CompositionError {
  let fracs = comp.atomic_fractions()
  let mut delta_s_over_r = 0.0
  let mut vec = 0.0
  let mut r_bar = 0.0
  let mut chi_bar = 0.0
  let mut tm_bar = 0.0
  let props : Array[(Double, Double, Double)] = []
  for pair in fracs {
    let (sym, c) = pair
    let idx = match find_element_index_exact(sym) {
      Some(i) => i
      None => raise UnknownElement("unknown element '\{sym}'")
    }
    let rec = element_records[idx]
    let chi = match rec.electronegativity {
      Some(v) => v
      None =>
        raise InvalidParameter(
          "element '\{sym}' has no Pauling electronegativity for HEA descriptors",
        )
    }
    let tm = match rec.melting_point_k {
      Some(v) => v
      None =>
        raise InvalidParameter(
          "element '\{sym}' has no standard melting point for HEA descriptors",
        )
    }
    let rad = rec.metallic_radius.unwrap_or(rec.covalent_radius)
    if c > 0.0 {
      delta_s_over_r = delta_s_over_r - c * @math.ln(c)
    }
    vec = vec + c * rec.valence_electrons.to_double()
    r_bar = r_bar + c * rad
    chi_bar = chi_bar + c * chi
    tm_bar = tm_bar + c * tm
    props.push((c, rad, chi))
  }
  let mut size_var = 0.0
  let mut chi_var = 0.0
  for item in props {
    let (c, rad, chi) = item
    let dr = 1.0 - rad / r_bar
    size_var = size_var + c * dr * dr
    let dchi = chi - chi_bar
    chi_var = chi_var + c * dchi * dchi
  }
  let size_var_clamped = if size_var < 0.0 { 0.0 } else { size_var }
  let chi_var_clamped = if chi_var < 0.0 { 0.0 } else { chi_var }
  let delta_s_over_r_clamped = if delta_s_over_r < 0.0 {
    0.0
  } else {
    delta_s_over_r
  }
  {
    delta_s_mix_j_mol_k: GAS_CONSTANT_R * delta_s_over_r_clamped,
    delta_s_mix_over_r: delta_s_over_r_clamped,
    vec,
    atomic_size_mismatch_pct: 100.0 * size_var_clamped.sqrt(),
    electronegativity_mismatch: chi_var_clamped.sqrt(),
    mean_radius_angstrom: r_bar,
    mean_melting_point_k: tm_bar,
  }
}

///|
/// Deterministic, scale-invariant Magpie-style composition feature vector for ML workflows.
///
/// If any constituent element lacks a tabulated property value (e.g. Pauling
/// electronegativity or melting point for noble gases), that property name is recorded in
/// `missing_properties` and its 6 summary statistics in `values` are set to `NaN` rather
/// than silently renormalizing weights over an incomplete element subset.
#derive(Debug)
pub struct MagpieFeatures {
  names : Array[String]
  values : Array[Double]
  missing_properties : Array[String]
}

///|
let magpie_prop_names : FixedArray[String] = [
  "z", "atomic_weight", "covalent_radius", "electronegativity", "valence_electrons",
  "group", "period", "mendeleev_number", "melting_point_k", "first_ionization_ev",
]

///|
let magpie_feature_names : FixedArray[String] = [
  "z_mean", "z_avg_dev", "z_std", "z_min", "z_max", "z_range", "atomic_weight_mean",
  "atomic_weight_avg_dev", "atomic_weight_std", "atomic_weight_min", "atomic_weight_max",
  "atomic_weight_range", "covalent_radius_mean", "covalent_radius_avg_dev", "covalent_radius_std",
  "covalent_radius_min", "covalent_radius_max", "covalent_radius_range", "electronegativity_mean",
  "electronegativity_avg_dev", "electronegativity_std", "electronegativity_min",
  "electronegativity_max", "electronegativity_range", "valence_electrons_mean", "valence_electrons_avg_dev",
  "valence_electrons_std", "valence_electrons_min", "valence_electrons_max", "valence_electrons_range",
  "group_mean", "group_avg_dev", "group_std", "group_min", "group_max", "group_range",
  "period_mean", "period_avg_dev", "period_std", "period_min", "period_max", "period_range",
  "mendeleev_number_mean", "mendeleev_number_avg_dev", "mendeleev_number_std", "mendeleev_number_min",
  "mendeleev_number_max", "mendeleev_number_range", "melting_point_k_mean", "melting_point_k_avg_dev",
  "melting_point_k_std", "melting_point_k_min", "melting_point_k_max", "melting_point_k_range",
  "first_ionization_ev_mean", "first_ionization_ev_avg_dev", "first_ionization_ev_std",
  "first_ionization_ev_min", "first_ionization_ev_max", "first_ionization_ev_range",
  "num_elements", "stoich_l2_norm", "stoich_l3_norm",
]

///|
/// Precomputed flat Magpie elemental property matrix of size `10 * 103 = 1030`
/// laid out as `magpie_prop_values[prop_idx * 103 + elem_idx]` for cache-friendly
/// per-property statistical aggregation without repeated option unwrapping or casting.
let magpie_prop_values : FixedArray[Double] = {
  let n_elem = element_records.length()
  let vals = FixedArray::make(10 * n_elem, 0.0)
  for idx = 0; idx < n_elem; idx = idx + 1 {
    let r = element_records[idx]
    vals[idx] = (idx + 1).to_double()
    vals[n_elem + idx] = r.atomic_weight
    vals[2 * n_elem + idx] = r.covalent_radius
    match r.electronegativity {
      Some(v) => vals[3 * n_elem + idx] = v
      None => ()
    }
    vals[4 * n_elem + idx] = r.valence_electrons.to_double()
    vals[5 * n_elem + idx] = r.group.to_double()
    vals[6 * n_elem + idx] = r.period.to_double()
    vals[7 * n_elem + idx] = r.mendeleev_number.to_double()
    match r.melting_point_k {
      Some(v) => vals[8 * n_elem + idx] = v
      None => ()
    }
    match r.first_ionization_ev {
      Some(v) => vals[9 * n_elem + idx] = v
      None => ()
    }
  }
  vals
}

///|
/// Per-element 10-bit validity bitmask (bit `p` = 1 iff element `idx` has Magpie property `p`).
let magpie_prop_valid_mask : FixedArray[UInt32] = {
  let n_elem = element_records.length()
  let masks = FixedArray::make(n_elem, 0U)
  for idx = 0; idx < n_elem; idx = idx + 1 {
    let r = element_records[idx]
    // Properties 0, 1, 2, 4, 5, 6, 7 are always tabulated for Z = 1..103.
    let mut m : UInt32 = (1U << 0) |
      (1U << 1) |
      (1U << 2) |
      (1U << 4) |
      (1U << 5) |
      (1U << 6) |
      (1U << 7)
    if r.electronegativity is Some(_) {
      m = m | (1U << 3)
    }
    if r.melting_point_k is Some(_) {
      m = m | (1U << 8)
    }
    if r.first_ionization_ev is Some(_) {
      m = m | (1U << 9)
    }
    masks[idx] = m
  }
  masks
}

///|
/// Computes a deterministic, scale-invariant Magpie composition feature vector (63 features):
/// - Composition-weighted `mean`, `avg_dev` (Magpie weighted mean absolute deviation
///   `sum_i f_i |p_i - p_bar|`), `std`, `min`, `max`, `range` for 10 elemental properties:
///   `z`, `atomic_weight`, `covalent_radius`, `electronegativity`, `valence_electrons`,
///   `group`, `period`, `mendeleev_number`, `melting_point_k`, `first_ionization_ev`
/// - `num_elements`
/// - Stoichiometric Lp norms `stoich_l2_norm = (sum f_i^2)^(1/2)` and
///   `stoich_l3_norm = (sum f_i^3)^(1/3)`.
///
/// Missing elemental properties are never silently dropped or renormalized: any property
/// absent for one or more constituent elements is listed in `missing_properties` and its
/// 6 statistics are set to `NaN`.
pub fn magpie_features(
  comp : Composition,
) -> MagpieFeatures raise CompositionError {
  let items = comp.items
  let n_elems = items.length()
  let elem_indices = FixedArray::make(n_elems, 0)
  let weights = FixedArray::make(n_elems, 0.0)
  let mut total = 0.0
  for i = 0; i < n_elems; i = i + 1 {
    total = total + items.unsafe_get(i).1
  }
  let mut valid_mask : UInt32 = if n_elems > 0 && total > 0.0 {
    0x3FFU
  } else {
    0U
  }
  let mut sum_f2 = 0.0
  let mut sum_f3 = 0.0
  let mut w_sum = 0.0
  for i = 0; i < n_elems; i = i + 1 {
    let (sym, amt) = items.unsafe_get(i)
    let idx = find_element_index_exact_raw(sym)
    if idx < 0 {
      raise UnknownElement("unknown element '\{sym}'")
    }
    elem_indices.unsafe_set(i, idx)
    valid_mask = valid_mask & magpie_prop_valid_mask.unsafe_get(idx)
    let f = amt / total
    weights.unsafe_set(i, f)
    w_sum = w_sum + f
    let f2 = f * f
    sum_f2 = sum_f2 + f2
    sum_f3 = sum_f3 + f2 * f
  }
  if w_sum > 0.0 {
    if w_sum != 1.0 {
      for i = 0; i < n_elems; i = i + 1 {
        weights.unsafe_set(i, weights.unsafe_get(i) / w_sum)
      }
    }
  } else {
    valid_mask = 0U
  }
  let names = Array::makei(63, fn(i) { magpie_feature_names.unsafe_get(i) })
  let values = Array::make(63, 0.0)
  let missing_properties : Array[String] = []
  let n_table = element_records.length()
  let nan = 0.0 / 0.0
  for p = 0; p < 10; p = p + 1 {
    let out_off = p * 6
    if ((valid_mask >> p) & 1U) == 0U {
      missing_properties.push(magpie_prop_names.unsafe_get(p))
      values.unsafe_set(out_off, nan)
      values.unsafe_set(out_off + 1, nan)
      values.unsafe_set(out_off + 2, nan)
      values.unsafe_set(out_off + 3, nan)
      values.unsafe_set(out_off + 4, nan)
      values.unsafe_set(out_off + 5, nan)
    } else {
      let base = p * n_table
      let v0 = magpie_prop_values.unsafe_get(base + elem_indices.unsafe_get(0))
      let mut mean = weights.unsafe_get(0) * v0
      let mut mn = v0
      let mut mx = v0
      for i = 1; i < n_elems; i = i + 1 {
        let v = magpie_prop_values.unsafe_get(base + elem_indices.unsafe_get(i))
        mean = mean + weights.unsafe_get(i) * v
        if v < mn {
          mn = v
        }
        if v > mx {
          mx = v
        }
      }
      let mut avg_dev = 0.0
      let mut variance = 0.0
      for i = 0; i < n_elems; i = i + 1 {
        let w = weights.unsafe_get(i)
        let d = magpie_prop_values.unsafe_get(base + elem_indices.unsafe_get(i)) -
          mean
        avg_dev = avg_dev + w * d.abs()
        variance = variance + w * d * d
      }
      let std = if variance < 0.0 { 0.0 } else { variance.sqrt() }
      values.unsafe_set(out_off, mean)
      values.unsafe_set(out_off + 1, avg_dev)
      values.unsafe_set(out_off + 2, std)
      values.unsafe_set(out_off + 3, mn)
      values.unsafe_set(out_off + 4, mx)
      values.unsafe_set(out_off + 5, mx - mn)
    }
  }
  values.unsafe_set(60, n_elems.to_double())
  values.unsafe_set(61, sum_f2.sqrt())
  values.unsafe_set(62, @math.pow(sum_f3, 1.0 / 3.0))
  { names, values, missing_properties, }
}
