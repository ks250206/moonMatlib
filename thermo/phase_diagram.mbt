///|
/// Molar gas constant R in J / (mol * K) (exact SI 2019 value).
pub const GAS_CONST_J_MOL_K : Double = @units.GAS_CONSTANT_R

///|
/// Faraday constant F in C / mol (exact SI 2019 value).
pub const FARADAY_C_MOL : Double = @units.FARADAY

///|
/// Conversion factor from eV/atom (or eV/formula unit) to kJ/mol.
pub const EV_TO_KJ_MOL : Double = @units.FARADAY / 1000.0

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
  priv hull : @spatial.LowerConvexHullND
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
  let hfs : Array[Double] = Array::makei(m, fn(i) {
    let e_ref = dot_fixed_arr(x_vecs[i], element_refs)
    entries[i].energy_per_atom_ev - e_ref
  })

  let hull = @spatial.lower_convex_hull_nd(x_vecs, hfs, ref_indices) catch {
    err => raise SolverFailed("convex hull construction failed: \{err}")
  }
  let simplices = hull.simplices()
  let stable_indices = hull.vertex_indices()

  // Cache reduced formulas for stable hull vertices (avoids repeated formula formatting during evaluate).
  let stable_formulas : Array[String] = Array::make(m, "")
  for idx in stable_indices {
    stable_formulas[idx] = entries[idx].composition.reduced_formula()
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
    hull,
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
/// Internal stability evaluator delegating lower convex hull lookup and barycentric
/// interpolation to `@spatial.LowerConvexHullND::evaluate`.
fn PhaseDiagram::evaluate_fast(
  self : PhaseDiagram,
  entry : PhaseEntry,
  x_target : FixedArray[Double],
  hf : Double,
  cached_formula : String,
  tol : Double,
  allow_negative : Bool,
) -> HullStability raise ThermoError {
  let ev = self.hull.evaluate(x_target, hf) catch {
    err =>
      raise SolverFailed(
        "failed to evaluate convex hull stability for '\{entry.name}': \{err}",
      )
  }
  let n = ev.simplex_vertices.length()
  let mut kept_sum = 0.0
  for j = 0; j < n; j = j + 1 {
    let wj = ev.barycentric_weights[j]
    if wj > 1.0e-9 {
      kept_sum = kept_sum + wj
    }
  }
  if kept_sum <= 0.0 {
    raise SolverFailed("degenerate barycentric weights for '\{entry.name}'")
  }
  let inv_kept = 1.0 / kept_sum
  let decomposition : Array[DecompositionProduct] = []
  for j = 0; j < n; j = j + 1 {
    let raw_w = ev.barycentric_weights[j]
    if raw_w > 1.0e-9 {
      let wj = raw_w * inv_kept
      let v_idx = ev.simplex_vertices[j]
      let v = self.entries[v_idx]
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

  let distance_to_hull_ev_atom = ev.signed_distance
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
  self.evaluate_fast(entry, x_target, hf, "", tol, allow_negative)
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
  for i = 0; i < m; i = i + 1 {
    out.push(
      self.evaluate_fast(
        self.entries[i],
        self.entry_x_vecs[i],
        self.entry_hfs[i],
        self.stable_formulas[i],
        tol,
        false,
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

    let gp_hull = @spatial.lower_convex_hull_nd(
      y_vecs, dphis, closed_ref_indices,
    ) catch {
      err =>
        raise SolverFailed(
          "grand potential convex hull construction failed: \{err}",
        )
    }

    // Evaluate every non-open entry against the closed-space grand potential hull.
    for i = 0; i < m; i = i + 1 {
      let ev = gp_hull.evaluate(y_vecs[i], dphis[i]) catch {
        err =>
          raise SolverFailed(
            "grand potential hull failed to evaluate entry '\{gp_entries[i].name}': \{err}",
          )
      }
      if ev.signed_distance <= tol {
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
