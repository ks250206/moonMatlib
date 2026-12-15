///|
/// Reagent specification for solid-state / wet-chemical precursor batching.
#derive(Eq, Debug)
pub struct PrecursorSpec {
  name : String
  formula : Composition
  /// Active-compound mass fraction in `(0, 1]` (e.g. `0.995` for 99.5% purity).
  purity : Double
  /// Additional molar excess fraction `>= 0.0` (e.g. `0.05` for 5% Li excess).
  excess_fraction : Double
}

///|
/// Creates a validated `PrecursorSpec` from a display name, chemical formula string,
/// reagent purity (default `1.0`), and optional molar excess fraction (default `0.0`).
pub fn PrecursorSpec::new(
  name : String,
  formula_str : String,
  purity~ : Double = 1.0,
  excess_fraction~ : Double = 0.0,
) -> PrecursorSpec raise CompositionError {
  if name.is_empty() {
    raise InvalidParameter("precursor name cannot be empty")
  }
  if purity.is_nan() || purity.is_inf() || purity <= 0.0 || purity > 1.0 {
    raise InvalidParameter(
      "precursor purity must be in (0, 1], got \{purity} for '\{name}'",
    )
  }
  if excess_fraction.is_nan() ||
    excess_fraction.is_inf() ||
    excess_fraction < 0.0 {
    raise InvalidParameter(
      "precursor excess_fraction must be finite and >= 0, got \{excess_fraction} for '\{name}'",
    )
  }
  let formula = Composition::parse(formula_str)
  { name, formula, purity, excess_fraction, }
}

///|
/// Output of stoichiometric precursor batch balancing for a target product mass.
#derive(Debug)
pub struct BatchResult {
  target_mass_g : Double
  target_moles : Double
  /// Gram weights of each precursor reagent to weigh on the balance (accounting for excess & purity).
  precursor_masses_g : Array[(String, Double)]
  /// Active moles of each precursor reagent weighed (accounting for excess).
  precursor_moles : Array[(String, Double)]
  /// Total mass (g) of all weighed precursor powders before calcination.
  total_batch_mass_g : Double
  /// Expected calcination weight loss percentage `100 * (total_batch_mass_g - target_mass_g) / total_batch_mass_g`.
  volatile_loss_pct : Double
  /// Euclidean norm `||A * n_stoich - b_stoich||_2` of the non-volatile elemental balance residual (mol).
  residual_norm : Double
}

///|
/// Balances precursor stoichiometry for synthesizing `target_mass_g` (g) of `target`
/// from `precursors`, ignoring `volatile_elements` (default `["C", "H", "N", "O"]`
/// which exchange with the atmosphere as CO2, H2O, NOx, O2 during calcination).
///
/// Solves the non-volatile elemental balance `A * x = b` subject to `x >= 0`:
/// tries exact `@linalg.solve` when square and non-negative, and uses scale-invariant
/// Lawson–Hanson Non-Negative Least Squares (`@optimize.nnls`) for underdetermined,
/// overdetermined, or singular/negative-direct systems. Verifies non-negativity and
/// zero stoichiometric residual, then applies each precursor's `excess_fraction` and `purity`.
pub fn balance_precursors(
  target : Composition,
  precursors : Array[PrecursorSpec],
  target_mass_g : Double,
  volatile_elements~ : Array[String] = ["C", "H", "N", "O"],
) -> BatchResult raise CompositionError {
  if target_mass_g.is_nan() || target_mass_g.is_inf() || target_mass_g <= 0.0 {
    raise InvalidParameter(
      "target_mass_g must be finite and positive, got \{target_mass_g}",
    )
  }
  if precursors.is_empty() {
    raise UnbalancedBatch("at least one precursor is required")
  }
  // Build volatile element set.
  let volatile_set : Map[String, Bool] = Map([])
  for v in volatile_elements {
    let prop = lookup_element_property(v)
    volatile_set.set(prop.symbol, true)
  }
  // Collect all unique non-volatile elements across target and precursors.
  let elem_set : Map[String, Bool] = Map([])
  for sym in target.elements() {
    if !volatile_set.contains(sym) {
      elem_set.set(sym, true)
    }
  }
  for p in precursors {
    for sym in p.formula.elements() {
      if !volatile_set.contains(sym) {
        elem_set.set(sym, true)
      }
    }
  }
  // If every element is marked volatile (e.g., purely organic C/H/N/O synthesis),
  // balance all elements explicitly.
  if elem_set.is_empty() {
    for sym in target.elements() {
      elem_set.set(sym, true)
    }
    for p in precursors {
      for sym in p.formula.elements() {
        elem_set.set(sym, true)
      }
    }
  }
  let balanced_elems : Array[(Int32, String)] = []
  elem_set.each(fn(sym, _) {
    match find_element_index_exact(sym) {
      Some(idx) => balanced_elems.push((idx + 1, sym))
      None => ()
    }
  })
  balanced_elems.sort_by(fn(a, b) { a.0.compare(b.0) })
  let m = balanced_elems.length()
  let n = precursors.length()
  // Build unit-mole stoichiometry matrix A (m x n) and target vector b_unit (m).
  let a_data : Array[Double] = Array::make(m * n, 0.0)
  let b_unit : Array[Double] = Array::make(m, 0.0)
  for i = 0; i < m; i = i + 1 {
    let sym = balanced_elems[i].1
    b_unit[i] = target.amount(sym)
    for j = 0; j < n; j = j + 1 {
      a_data[i * n + j] = precursors[j].formula.amount(sym)
    }
  }
  let a_mat = @matrix.Matrix::new(m, n, a_data) catch {
    _ => raise UnbalancedBatch("failed to construct stoichiometry matrix")
  }
  // Solve A * x_unit = b_unit subject to x_unit >= 0.
  // For square non-singular systems with a non-negative direct solution, use `@linalg.solve`;
  // otherwise solve via Lawson-Hanson NNLS (`@optimize.nnls`) so underdetermined systems
  // (`n_precursors > n_elements`) with valid non-negative solutions succeed cleanly.
  let direct_opt : Array[Double]? = if m == n {
    let sol_opt : Array[Double]? = Some(@linalg.solve(a_mat, b_unit)) catch {
      _ => None
    }
    match sol_opt {
      Some(sol) => {
        let mut ok = true
        for xj in sol {
          if xj.is_nan() || xj.is_inf() || xj < -1.0e-7 {
            ok = false
            break
          }
        }
        if ok {
          Some(sol)
        } else {
          None
        }
      }
      None => None
    }
  } else {
    None
  }
  let x_unit : Array[Double] = match direct_opt {
    Some(sol) => sol
    None => {
      let nnls_res = @optimize.nnls(a_mat, b_unit, tol=1.0e-12) catch {
        _ =>
          raise UnbalancedBatch(
            "failed to solve non-negative precursor stoichiometry system",
          )
      }
      nnls_res.x
    }
  }
  // Compute residual norm ||A * x_unit - b_unit||_2 and validate exact balance.
  let ax = a_mat.mat_vec(x_unit) catch {
    _ => raise UnbalancedBatch("failed to verify stoichiometry residual")
  }
  let mut res_sq = 0.0
  let mut b_sq = 0.0
  for i = 0; i < m; i = i + 1 {
    let diff = ax[i] - b_unit[i]
    res_sq = res_sq + diff * diff
    b_sq = b_sq + b_unit[i] * b_unit[i]
  }
  let unit_res_norm = res_sq.sqrt()
  let b_norm = b_sq.sqrt()
  if unit_res_norm > 1.0e-6 * (1.0 + b_norm) {
    raise UnbalancedBatch(
      "cannot balance non-volatile stoichiometry with given precursors (residual = \{unit_res_norm})",
    )
  }
  // Verify all precursor molar coefficients are finite and non-negative.
  for j = 0; j < n; j = j + 1 {
    let xj = x_unit[j]
    if xj.is_nan() || xj.is_inf() || xj < -1.0e-7 {
      raise UnbalancedBatch(
        "precursor '\{precursors[j].name}' requires negative stoichiometric amount (\{xj})",
      )
    }
  }
  let target_moles = target_mass_g / target.molar_mass()
  let precursor_masses_g : Array[(String, Double)] = []
  let precursor_moles : Array[(String, Double)] = []
  let mut total_batch_mass_g = 0.0
  for j = 0; j < n; j = j + 1 {
    let p = precursors[j]
    let stoich_unit = if x_unit[j] < 0.0 { 0.0 } else { x_unit[j] }
    let actual_moles = stoich_unit * target_moles * (1.0 + p.excess_fraction)
    let weigh_mass_g = actual_moles * p.formula.molar_mass() / p.purity
    precursor_moles.push((p.name, actual_moles))
    precursor_masses_g.push((p.name, weigh_mass_g))
    total_batch_mass_g = total_batch_mass_g + weigh_mass_g
  }
  let volatile_loss_pct = if total_batch_mass_g > 0.0 {
    100.0 * (total_batch_mass_g - target_mass_g) / total_batch_mass_g
  } else {
    0.0
  }
  {
    target_mass_g,
    target_moles,
    precursor_masses_g,
    precursor_moles,
    total_batch_mass_g,
    volatile_loss_pct,
    residual_norm: unit_res_norm * target_moles,
  }
}
