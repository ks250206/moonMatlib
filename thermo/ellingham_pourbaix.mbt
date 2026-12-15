///|
/// Natural logarithm of 10 (`ln(10)`).
const LN10 : Double = 2.302585092994046

///|
/// Standard Gibbs free energy of formation of liquid H2O at 298.15 K in eV.
const G0_H2O_EV : Double = -2.4583

///|
/// Linear Ellingham oxidation reaction line normalized per mole of O2:
/// `Delta G^0(T) = delta_h_kj_mol_o2 - T * delta_s_j_mol_o2_k / 1000.0` (kJ / mol O2).
#derive(Eq, Debug)
pub struct EllinghamLine {
  reaction : String
  delta_h_kj_mol_o2 : Double
  delta_s_j_mol_o2_k : Double
  t_min_k : Double
  t_max_k : Double
}

///|
/// Constructs a validated `EllinghamLine` for a standard oxidation reaction per mole O2.
pub fn EllinghamLine::new(
  reaction : String,
  delta_h_kj_mol_o2 : Double,
  delta_s_j_mol_o2_k : Double,
  t_min_k~ : Double = 298.15,
  t_max_k~ : Double = 3000.0,
) -> EllinghamLine raise ThermoError {
  if reaction.is_empty() {
    raise InvalidEntry("Ellingham reaction description cannot be empty")
  }
  if delta_h_kj_mol_o2.is_nan() ||
    delta_h_kj_mol_o2.is_inf() ||
    delta_s_j_mol_o2_k.is_nan() ||
    delta_s_j_mol_o2_k.is_inf() {
    raise InvalidParameter("Ellingham delta_h and delta_s must be finite")
  }
  if t_min_k.is_nan() ||
    t_min_k.is_inf() ||
    t_max_k.is_nan() ||
    t_max_k.is_inf() ||
    t_min_k <= 0.0 ||
    t_max_k <= t_min_k {
    raise InvalidParameter(
      "Ellingham temperature range must satisfy 0 < t_min_k < t_max_k, got [\{t_min_k}, \{t_max_k}]",
    )
  }
  { reaction, delta_h_kj_mol_o2, delta_s_j_mol_o2_k, t_min_k, t_max_k, }
}

///|
/// Evaluates the standard Gibbs free energy of oxidation `Delta G^0(T)` in kJ / mol O2.
pub fn EllinghamLine::delta_g_kj(
  self : EllinghamLine,
  temp_k : Double,
) -> Double {
  self.delta_h_kj_mol_o2 - temp_k * self.delta_s_j_mol_o2_k / 1000.0
}

///|
/// Evaluates the equilibrium oxygen partial pressure `log10(p_O2 / atm)` at `temp_k` (K):
/// `Delta G^0 = R * T * ln(p_O2) => log10(p_O2) = 1000 * Delta G^0 / (R * T * ln(10))`.
pub fn EllinghamLine::eq_log10_po2(
  self : EllinghamLine,
  temp_k : Double,
) -> Double raise ThermoError {
  validate_temp_k(temp_k)
  let dg_kj = self.delta_g_kj(temp_k)
  1000.0 * dg_kj / (GAS_CONST_J_MOL_K * temp_k * LN10)
}

///|
/// Computes the exact crossover temperature (K) where two Ellingham lines intersect
/// (`Delta G_a^0(T) = Delta G_b^0(T)`), returning `None` if parallel or outside
/// their overlapping temperature validity window `[max(t_min), min(t_max)]`.
pub fn ellingham_crossover_temp_k(
  a : EllinghamLine,
  b : EllinghamLine,
) -> Double? {
  let ds_diff = a.delta_s_j_mol_o2_k - b.delta_s_j_mol_o2_k
  if ds_diff.abs() <= 1.0e-12 {
    return None
  }
  let t_cross = 1000.0 * (a.delta_h_kj_mol_o2 - b.delta_h_kj_mol_o2) / ds_diff
  if t_cross.is_nan() || t_cross.is_inf() || t_cross <= 0.0 {
    return None
  }
  let lo = if a.t_min_k >= b.t_min_k { a.t_min_k } else { b.t_min_k }
  let hi = if a.t_max_k <= b.t_max_k { a.t_max_k } else { b.t_max_k }
  if t_cross >= lo && t_cross <= hi {
    Some(t_cross)
  } else {
    None
  }
}

///|
/// Nernst slope `R * T * ln(10) / F` in V (approximately `0.05916 V` at 298.15 K).
fn nernst_slope_v(temp_k : Double) -> Double {
  GAS_CONST_J_MOL_K * temp_k * LN10 / FARADAY_C_MOL
}

///|
/// Lower water stability line (Hydrogen Evolution Reaction, `2 H+ + 2 e- <-> H2`)
/// vs SHE in Volts: `E_HER(pH, T) = -(R * T * ln(10) / F) * pH`.
pub fn water_her_potential_v(ph : Double, temp_k~ : Double = 298.15) -> Double {
  -nernst_slope_v(temp_k) * ph
}

///|
/// Upper water stability line (Oxygen Evolution Reaction, `O2 + 4 H+ + 4 e- <-> 2 H2O`)
/// vs SHE in Volts with temperature-dependent standard potential (`dE^0/dT = -0.846 mV/K`):
/// `E_OER(pH, T) = 1.229 - 0.000846 * (T - 298.15) - (R * T * ln(10) / F) * pH`.
pub fn water_oer_potential_v(ph : Double, temp_k~ : Double = 298.15) -> Double {
  1.229 - 0.000846 * (temp_k - 298.15) - nernst_slope_v(temp_k) * ph
}

///|
/// Aqueous or solid chemical species `M_{n_metal} O_{n_o} H_{n_h}^{charge}`
/// participating in a single-metal Pourbaix (E-pH) diagram.
#derive(Eq, Debug)
pub struct PourbaixSpecies {
  name : String
  formula : String
  is_solid : Bool
  charge : Int32
  g0_ev : Double
  n_metal : Double
  n_o : Double
  n_h : Double
  log10_conc : Double
}

///|
/// Constructs a validated `PourbaixSpecies`.
/// `log10_conc` defaults to `-6.0` (standard `10^-6 M` corrosion reference) and
/// applies only when `is_solid == false`.
pub fn PourbaixSpecies::new(
  name : String,
  formula : String,
  is_solid : Bool,
  charge : Int32,
  g0_ev : Double,
  n_metal : Double,
  n_o : Double,
  n_h : Double,
  log10_conc~ : Double = -6.0,
) -> PourbaixSpecies raise ThermoError {
  if name.is_empty() {
    raise InvalidEntry("Pourbaix species name cannot be empty")
  }
  if formula.is_empty() {
    raise InvalidEntry("Pourbaix species formula cannot be empty")
  }
  if g0_ev.is_nan() ||
    g0_ev.is_inf() ||
    n_metal.is_nan() ||
    n_metal.is_inf() ||
    n_o.is_nan() ||
    n_o.is_inf() ||
    n_h.is_nan() ||
    n_h.is_inf() ||
    log10_conc.is_nan() ||
    log10_conc.is_inf() {
    raise InvalidParameter("Pourbaix species parameters must be finite")
  }
  if n_metal <= 0.0 {
    raise InvalidParameter(
      "Pourbaix species n_metal must be strictly positive, got \{n_metal}",
    )
  }
  if n_o < 0.0 || n_h < 0.0 {
    raise InvalidParameter(
      "Pourbaix species n_o and n_h must be non-negative, got n_o=\{n_o}, n_h=\{n_h}",
    )
  }
  { name, formula, is_solid, charge, g0_ev, n_metal, n_o, n_h, log10_conc, }
}

///|
/// Standardized Pourbaix grand potential per mole of metal atom (eV / metal atom)
/// relative to liquid H2O (`G0_H2O = -2.4583 eV`) and aqueous H+ at `(ph, e_she_v, temp_k)`:
///
/// For `M + n_O H2O -> M O_{n_O} H_{n_H}^q + (2 n_O - n_H) H+ + (2 n_O - n_H + q) e-`:
/// `G_tilde = (1 / n_M) * [G0 - n_O * G0_H2O - (2 n_O - n_H) * k_N * pH - (2 n_O - n_H + q) * E + I_aq * k_N * log10(c)]`
/// where `k_N = R * T * ln(10) / F`.
pub fn PourbaixSpecies::grand_potential_ev(
  self : PourbaixSpecies,
  ph : Double,
  e_she_v : Double,
  temp_k~ : Double = 298.15,
) -> Double {
  let kn = nernst_slope_v(temp_k)
  let n_h_plus = 2.0 * self.n_o - self.n_h
  let n_e = n_h_plus + self.charge.to_double()
  let conc_term = if self.is_solid { 0.0 } else { kn * self.log10_conc }
  (
    self.g0_ev -
    self.n_o * G0_H2O_EV -
    n_h_plus * kn * ph -
    n_e * e_she_v +
    conc_term
  ) /
  self.n_metal
}

///|
/// 2D E-pH dominance grid produced by `compute_pourbaix_diagram`.
/// `dominant_index` is stored in row-major order over `(iy_e, ix_ph)` as
/// `dominant_index[iy * nx_ph + ix]`.
#derive(Eq, Debug)
pub struct PourbaixGrid {
  ph_values : Array[Double]
  e_values : Array[Double]
  species_names : Array[String]
  species_charges : Array[Int32]
  dominant_index : Array[Int32]
  nx_ph : Int32
  ny_e : Int32
  temperature_k : Double
}

///|
/// Finds the thermodynamically dominant (lowest grand potential) species at `(ph, e_she_v)`
/// and temperature `temp_k` (K), returning `(species_index, min_grand_potential_ev)`.
pub fn dominant_pourbaix_species(
  species : Array[PourbaixSpecies],
  ph : Double,
  e_she_v : Double,
  temp_k~ : Double = 298.15,
) -> (Int32, Double) raise ThermoError {
  if species.is_empty() {
    raise InvalidEntry("Pourbaix species list cannot be empty")
  }
  validate_temp_k(temp_k)
  if ph.is_nan() || ph.is_inf() || e_she_v.is_nan() || e_she_v.is_inf() {
    raise InvalidParameter("ph and e_she_v must be finite")
  }
  let mut best_idx : Int32 = 0
  let mut best_g = species[0].grand_potential_ev(ph, e_she_v, temp_k~)
  for i = 1; i < species.length(); i = i + 1 {
    let g = species[i].grand_potential_ev(ph, e_she_v, temp_k~)
    if g < best_g {
      best_g = g
      best_idx = i
    }
  }
  (best_idx, best_g)
}

///|
/// Computes a 2D Pourbaix (E-pH) phase dominance grid over `[ph_min, ph_max] x [e_min_v, e_max_v]`.
pub fn compute_pourbaix_diagram(
  species : Array[PourbaixSpecies],
  ph_min~ : Double = 0.0,
  ph_max~ : Double = 14.0,
  n_ph~ : Int32 = 71,
  e_min_v~ : Double = -2.0,
  e_max_v~ : Double = 2.0,
  n_e~ : Int32 = 81,
  temp_k~ : Double = 298.15,
) -> PourbaixGrid raise ThermoError {
  if species.is_empty() {
    raise InvalidEntry("Pourbaix species list cannot be empty")
  }
  validate_temp_k(temp_k)
  if n_ph < 2 || n_e < 2 {
    raise InvalidParameter(
      "grid dimensions n_ph and n_e must be >= 2, got (\{n_ph}, \{n_e})",
    )
  }
  if ph_min.is_nan() ||
    ph_min.is_inf() ||
    ph_max.is_nan() ||
    ph_max.is_inf() ||
    e_min_v.is_nan() ||
    e_min_v.is_inf() ||
    e_max_v.is_nan() ||
    e_max_v.is_inf() {
    raise InvalidParameter("Pourbaix grid bounds must be finite")
  }
  if ph_max <= ph_min || e_max_v <= e_min_v {
    raise InvalidParameter(
      "Pourbaix grid bounds must satisfy ph_min < ph_max and e_min_v < e_max_v",
    )
  }
  let ph_values = Array::makei(n_ph, fn(ix) {
    ph_min + (ph_max - ph_min) * ix.to_double() / (n_ph - 1).to_double()
  })
  let e_values = Array::makei(n_e, fn(iy) {
    e_min_v + (e_max_v - e_min_v) * iy.to_double() / (n_e - 1).to_double()
  })
  let species_names = Array::makei(species.length(), fn(i) { species[i].name })
  let species_charges = Array::makei(species.length(), fn(i) {
    species[i].charge
  })
  let n_sp = species.length()
  let kn = nernst_slope_v(temp_k)
  let c0 = FixedArray::make(n_sp, 0.0)
  let c_ph = FixedArray::make(n_sp, 0.0)
  let c_e = FixedArray::make(n_sp, 0.0)
  for s = 0; s < n_sp; s = s + 1 {
    let sp = species[s]
    let n_h_plus = 2.0 * sp.n_o - sp.n_h
    let n_e_sp = n_h_plus + sp.charge.to_double()
    let conc_term = if sp.is_solid { 0.0 } else { kn * sp.log10_conc }
    let inv_nm = 1.0 / sp.n_metal
    c0[s] = (sp.g0_ev - sp.n_o * G0_H2O_EV + conc_term) * inv_nm
    c_ph[s] = -n_h_plus * kn * inv_nm
    c_e[s] = -n_e_sp * inv_nm
  }
  let base_e = FixedArray::make(n_sp, 0.0)
  let dominant_index : Array[Int32] = Array::make(n_e * n_ph, 0)
  for iy = 0; iy < n_e; iy = iy + 1 {
    let e_val = e_values[iy]
    for s = 0; s < n_sp; s = s + 1 {
      base_e[s] = c0[s] + c_e[s] * e_val
    }
    let row_off = iy * n_ph
    for ix = 0; ix < n_ph; ix = ix + 1 {
      let ph_val = ph_values[ix]
      let mut best_idx : Int32 = 0
      let mut best_g = base_e[0] + c_ph[0] * ph_val
      for s = 1; s < n_sp; s = s + 1 {
        let g = base_e[s] + c_ph[s] * ph_val
        if g < best_g {
          best_g = g
          best_idx = s
        }
      }
      dominant_index[row_off + ix] = best_idx
    }
  }
  {
    ph_values,
    e_values,
    species_names,
    species_charges,
    dominant_index,
    nx_ph: n_ph,
    ny_e: n_e,
    temperature_k: temp_k,
  }
}
