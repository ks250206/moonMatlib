///|
/// XPS reference core-level binding energies, spin-orbit splittings, and
/// Scofield (1976) relative sensitivity factors for both Al Ka (1486.68 eV) and
/// Mg Ka (1253.64 eV), normalized to C 1s = 1.000, plus atomic-percent surface
/// composition quantification with Seah-Dench/TPP-2M IMFP kinetic-energy scaling.
/// Reference: J. H. Scofield, J. Electron Spectrosc. Relat. Phenom. 8 (1976) 129-137.

///|
#derive(Eq, Debug)
pub struct OrbitalRef {
  element : String
  orbital : String
  binding_energy_ev : Double
  /// Scofield (1976) Al Ka (1486.68 eV) total subshell cross-section relative to C 1s = 1.000.
  rsf_scofield : Double
  /// Scofield (1976) Mg Ka (1253.64 eV) total subshell cross-section relative to C 1s = 1.000
  /// (`0.0` if binding energy exceeds Mg Ka photon energy).
  rsf_scofield_mg : Double
  /// Typical spin-orbit doublet splitting (eV; 0.0 for s orbitals).
  spin_orbit_split_ev : Double
}

///|
let scofield_table : FixedArray[OrbitalRef] = [
  {
    element: "Li",
    orbital: "Li 1s",
    binding_energy_ev: 54.8,
    rsf_scofield: 0.0568,
    rsf_scofield_mg: 0.0593,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Be",
    orbital: "Be 1s",
    binding_energy_ev: 111.8,
    rsf_scofield: 0.194,
    rsf_scofield_mg: 0.199,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "B",
    orbital: "B 1s",
    binding_energy_ev: 188.0,
    rsf_scofield: 0.486,
    rsf_scofield_mg: 0.489,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "C",
    orbital: "C 1s",
    binding_energy_ev: 284.8,
    rsf_scofield: 1.000,
    rsf_scofield_mg: 1.000,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "N",
    orbital: "N 1s",
    binding_energy_ev: 399.0,
    rsf_scofield: 1.800,
    rsf_scofield_mg: 1.770,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "O",
    orbital: "O 1s",
    binding_energy_ev: 531.0,
    rsf_scofield: 2.930,
    rsf_scofield_mg: 2.850,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "F",
    orbital: "F 1s",
    binding_energy_ev: 686.0,
    rsf_scofield: 4.430,
    rsf_scofield_mg: 4.260,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Na",
    orbital: "Na 1s",
    binding_energy_ev: 1071.8,
    rsf_scofield: 8.520,
    rsf_scofield_mg: 7.990,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Mg",
    orbital: "Mg 2p",
    binding_energy_ev: 49.8,
    rsf_scofield: 0.334,
    rsf_scofield_mg: 0.355,
    spin_orbit_split_ev: 0.28,
  },
  {
    element: "Mg",
    orbital: "Mg 1s",
    binding_energy_ev: 1303.5,
    rsf_scofield: 11.18,
    rsf_scofield_mg: 0.0,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Al",
    orbital: "Al 2p",
    binding_energy_ev: 74.4,
    rsf_scofield: 0.537,
    rsf_scofield_mg: 0.570,
    spin_orbit_split_ev: 0.41,
  },
  {
    element: "Si",
    orbital: "Si 2p",
    binding_energy_ev: 99.4,
    rsf_scofield: 0.817,
    rsf_scofield_mg: 0.865,
    spin_orbit_split_ev: 0.61,
  },
  {
    element: "P",
    orbital: "P 2p",
    binding_energy_ev: 130.0,
    rsf_scofield: 1.192,
    rsf_scofield_mg: 1.250,
    spin_orbit_split_ev: 0.87,
  },
  {
    element: "S",
    orbital: "S 2p",
    binding_energy_ev: 164.0,
    rsf_scofield: 1.677,
    rsf_scofield_mg: 1.740,
    spin_orbit_split_ev: 1.18,
  },
  {
    element: "Cl",
    orbital: "Cl 2p",
    binding_energy_ev: 199.0,
    rsf_scofield: 2.285,
    rsf_scofield_mg: 2.360,
    spin_orbit_split_ev: 1.60,
  },
  {
    element: "K",
    orbital: "K 2p",
    binding_energy_ev: 293.0,
    rsf_scofield: 3.970,
    rsf_scofield_mg: 4.030,
    spin_orbit_split_ev: 2.80,
  },
  {
    element: "Ca",
    orbital: "Ca 2p",
    binding_energy_ev: 347.0,
    rsf_scofield: 5.070,
    rsf_scofield_mg: 5.130,
    spin_orbit_split_ev: 3.55,
  },
  {
    element: "Ti",
    orbital: "Ti 2p",
    binding_energy_ev: 458.6,
    rsf_scofield: 7.810,
    rsf_scofield_mg: 7.900,
    spin_orbit_split_ev: 5.72,
  },
  {
    element: "V",
    orbital: "V 2p",
    binding_energy_ev: 516.0,
    rsf_scofield: 9.660,
    rsf_scofield_mg: 9.690,
    spin_orbit_split_ev: 7.60,
  },
  {
    element: "Cr",
    orbital: "Cr 2p",
    binding_energy_ev: 576.5,
    rsf_scofield: 11.67,
    rsf_scofield_mg: 11.65,
    spin_orbit_split_ev: 9.20,
  },
  {
    element: "Mn",
    orbital: "Mn 2p",
    binding_energy_ev: 641.5,
    rsf_scofield: 13.91,
    rsf_scofield_mg: 13.84,
    spin_orbit_split_ev: 11.20,
  },
  {
    element: "Fe",
    orbital: "Fe 2p",
    binding_energy_ev: 710.8,
    rsf_scofield: 16.42,
    rsf_scofield_mg: 16.27,
    spin_orbit_split_ev: 13.10,
  },
  {
    element: "Co",
    orbital: "Co 2p",
    binding_energy_ev: 780.0,
    rsf_scofield: 19.16,
    rsf_scofield_mg: 18.89,
    spin_orbit_split_ev: 15.05,
  },
  {
    element: "Ni",
    orbital: "Ni 2p",
    binding_energy_ev: 855.0,
    rsf_scofield: 22.18,
    rsf_scofield_mg: 21.74,
    spin_orbit_split_ev: 17.30,
  },
  {
    element: "Cu",
    orbital: "Cu 2p",
    binding_energy_ev: 932.6,
    rsf_scofield: 25.39,
    rsf_scofield_mg: 24.78,
    spin_orbit_split_ev: 19.75,
  },
  {
    element: "Zn",
    orbital: "Zn 2p",
    binding_energy_ev: 1021.8,
    rsf_scofield: 28.72,
    rsf_scofield_mg: 27.97,
    spin_orbit_split_ev: 23.10,
  },
  {
    element: "Ga",
    orbital: "Ga 2p",
    binding_energy_ev: 1117.5,
    rsf_scofield: 32.30,
    rsf_scofield_mg: 31.34,
    spin_orbit_split_ev: 26.85,
  },
  {
    element: "Ge",
    orbital: "Ge 3d",
    binding_energy_ev: 29.4,
    rsf_scofield: 1.420,
    rsf_scofield_mg: 1.540,
    spin_orbit_split_ev: 0.58,
  },
  {
    element: "Sr",
    orbital: "Sr 3d",
    binding_energy_ev: 133.5,
    rsf_scofield: 5.100,
    rsf_scofield_mg: 5.370,
    spin_orbit_split_ev: 1.78,
  },
  {
    element: "Y",
    orbital: "Y 3d",
    binding_energy_ev: 156.8,
    rsf_scofield: 5.980,
    rsf_scofield_mg: 6.290,
    spin_orbit_split_ev: 2.05,
  },
  {
    element: "Zr",
    orbital: "Zr 3d",
    binding_energy_ev: 182.2,
    rsf_scofield: 7.040,
    rsf_scofield_mg: 7.360,
    spin_orbit_split_ev: 2.43,
  },
  {
    element: "Nb",
    orbital: "Nb 3d",
    binding_energy_ev: 207.0,
    rsf_scofield: 8.210,
    rsf_scofield_mg: 8.530,
    spin_orbit_split_ev: 2.75,
  },
  {
    element: "Mo",
    orbital: "Mo 3d",
    binding_energy_ev: 232.5,
    rsf_scofield: 9.500,
    rsf_scofield_mg: 9.810,
    spin_orbit_split_ev: 3.13,
  },
  {
    element: "Ag",
    orbital: "Ag 3d",
    binding_energy_ev: 368.2,
    rsf_scofield: 18.04,
    rsf_scofield_mg: 18.29,
    spin_orbit_split_ev: 6.00,
  },
  {
    element: "In",
    orbital: "In 3d",
    binding_energy_ev: 444.5,
    rsf_scofield: 22.23,
    rsf_scofield_mg: 22.24,
    spin_orbit_split_ev: 7.54,
  },
  {
    element: "Sn",
    orbital: "Sn 3d",
    binding_energy_ev: 486.6,
    rsf_scofield: 24.53,
    rsf_scofield_mg: 24.36,
    spin_orbit_split_ev: 8.41,
  },
  {
    element: "Ba",
    orbital: "Ba 3d",
    binding_energy_ev: 780.0,
    rsf_scofield: 40.91,
    rsf_scofield_mg: 39.20,
    spin_orbit_split_ev: 15.30,
  },
  {
    element: "La",
    orbital: "La 3d",
    binding_energy_ev: 834.5,
    rsf_scofield: 43.99,
    rsf_scofield_mg: 41.80,
    spin_orbit_split_ev: 16.80,
  },
  {
    element: "Ce",
    orbital: "Ce 3d",
    binding_energy_ev: 882.4,
    rsf_scofield: 47.08,
    rsf_scofield_mg: 44.30,
    spin_orbit_split_ev: 18.60,
  },
  {
    element: "W",
    orbital: "W 4f",
    binding_energy_ev: 31.4,
    rsf_scofield: 9.800,
    rsf_scofield_mg: 10.65,
    spin_orbit_split_ev: 2.18,
  },
  {
    element: "Pt",
    orbital: "Pt 4f",
    binding_energy_ev: 71.1,
    rsf_scofield: 15.46,
    rsf_scofield_mg: 16.65,
    spin_orbit_split_ev: 3.33,
  },
  {
    element: "Au",
    orbital: "Au 4f",
    binding_energy_ev: 84.0,
    rsf_scofield: 17.12,
    rsf_scofield_mg: 18.39,
    spin_orbit_split_ev: 3.67,
  },
  {
    element: "Pb",
    orbital: "Pb 4f",
    binding_energy_ev: 138.0,
    rsf_scofield: 22.74,
    rsf_scofield_mg: 24.06,
    spin_orbit_split_ev: 4.87,
  },
  {
    element: "Bi",
    orbital: "Bi 4f",
    binding_energy_ev: 159.0,
    rsf_scofield: 24.85,
    rsf_scofield_mg: 26.14,
    spin_orbit_split_ev: 5.31,
  },
]

///|
fn norm_orbital_name(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    if ch == ' ' || ch == '\t' || ch == '_' || ch == '-' {
      continue
    }
    if ch >= 'A' && ch <= 'Z' {
      buf.write_char(Int32::unsafe_to_char(ch.to_int() + 32))
    } else {
      buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
/// Looks up a Scofield (1976) reference orbital entry (e.g. `"C 1s"`, `"O 1s"`, `"Ti 2p"`, `"Au 4f"`).
pub fn lookup_orbital(orbital : String) -> OrbitalRef raise XpsError {
  let key = norm_orbital_name(orbital)
  for i = 0; i < scofield_table.length(); i = i + 1 {
    if norm_orbital_name(scofield_table[i].orbital) == key {
      return scofield_table[i]
    }
  }
  raise UnknownOrbital("orbital '\{orbital}' is not in the Scofield RSF table")
}

///|
/// Returns the Scofield (1976) RSF appropriate for `source`:
/// uses true Mg Ka (1253.64 eV) RSFs for `MgKa` and Al Ka (1486.68 eV) RSFs for `AlKa`
/// (and as fallback for higher-energy sources when no custom override is provided).
pub fn OrbitalRef::rsf_for_source(
  self : OrbitalRef,
  source : XpsSource,
) -> Double raise XpsError {
  match source {
    MgKa =>
      if self.rsf_scofield_mg > 0.0 {
        self.rsf_scofield_mg
      } else {
        raise InvalidSpectrum(
          "orbital '\{self.orbital}' (BE=\{self.binding_energy_ev} eV) cannot be excited by Mg Ka (1253.64 eV)",
        )
      }
    _ => self.rsf_scofield
  }
}

///|
/// Looks up the Scofield (1976) RSF for `orbital` under excitation source `source`.
pub fn lookup_orbital_rsf(
  orbital : String,
  source~ : XpsSource = AlKa,
) -> Double raise XpsError {
  lookup_orbital(orbital).rsf_for_source(source)
}

///|
/// Input peak area entry for XPS atomic-percent quantification.
#derive(Debug)
pub struct QuantificationInput {
  label : String
  orbital : String
  area : Double
  /// Optional custom RSF (overrides tabulated Scofield RSF when provided).
  rsf_override : Double?
  /// Optional measured binding energy (eV) used for IMFP kinetic-energy correction.
  binding_energy_ev : Double?
  /// Spectrometer transmission function value `T(E_K)` (default 1.0).
  transmission : Double
}

///|
pub fn QuantificationInput::new(
  label : String,
  orbital : String,
  area : Double,
  rsf_override~ : Double? = None,
  binding_energy_ev~ : Double? = None,
  transmission~ : Double = 1.0,
) -> QuantificationInput {
  { label, orbital, area, rsf_override, binding_energy_ev, transmission, }
}

///|
/// Quantified atomic concentration entry.
#derive(Debug)
pub struct QuantificationResult {
  label : String
  orbital : String
  rsf : Double
  normalized_intensity : Double
  atomic_percent : Double
}

///|
/// Quantifies surface atomic composition (at.%) from integrated XPS core-level peak areas:
/// `I_norm = Area / (RSF * T(E_K) * E_K^{imfp_exponent})`.
/// Defaults to `imfp_exponent = 0.7` (standard Seah-Dench / TPP-2M IMFP scaling `lambda ~ E_K^0.7`)
/// and selects source-matched Scofield (1976) RSFs for `AlKa` and `MgKa`.
/// Pass `imfp_exponent = 0.0` for raw cross-section `Area / (RSF * T)` normalization.
pub fn quantify_atomic_percent(
  inputs : Array[QuantificationInput],
  source~ : XpsSource = AlKa,
  work_function~ : Double = 4.5,
  imfp_exponent~ : Double = 0.7,
) -> Array[QuantificationResult] raise XpsError {
  if inputs.is_empty() {
    raise InvalidSpectrum("quantification requires at least one region")
  }
  let hv = source.photon_energy_ev()
  let rsfs : Array[Double] = []
  let norms : Array[Double] = []
  let mut total_norm = 0.0
  for inp in inputs {
    if inp.area < 0.0 || inp.transmission <= 0.0 {
      raise InvalidSpectrum(
        "area must be non-negative and transmission must be positive for '\{inp.label}'",
      )
    }
    let (rsf, be_ev) = match inp.rsf_override {
      Some(r) =>
        if r <= 0.0 {
          raise InvalidSpectrum("custom RSF must be positive")
        } else {
          // The IMFP correction needs the real binding energy even with a custom RSF:
          // fall back to the tabulated orbital BE (raises UnknownOrbital if absent).
          let be = match inp.binding_energy_ev {
            Some(e) => e
            None =>
              if imfp_exponent.abs() > 1.0e-12 {
                lookup_orbital(inp.orbital).binding_energy_ev
              } else {
                0.0
              }
          }
          (r, be)
        }
      None => {
        let info = lookup_orbital(inp.orbital)
        let rsf_val = info.rsf_for_source(source)
        let be = match inp.binding_energy_ev {
          Some(e) => e
          None => info.binding_energy_ev
        }
        (rsf_val, be)
      }
    }
    let imfp_factor = if imfp_exponent.abs() > 1.0e-12 {
      let ke = hv - be_ev - work_function
      if ke <= 1.0 {
        raise InvalidSpectrum(
          "non-positive kinetic energy (\{ke} eV) for '\{inp.label}'",
        )
      }
      @math.pow(ke, imfp_exponent)
    } else {
      1.0
    }
    let norm = inp.area / (rsf * inp.transmission * imfp_factor)
    rsfs.push(rsf)
    norms.push(norm)
    total_norm += norm
  }
  let out : Array[QuantificationResult] = []
  for i = 0; i < inputs.length(); i = i + 1 {
    let pct = if total_norm > 0.0 { 100.0 * norms[i] / total_norm } else { 0.0 }
    out.push({
      label: inputs[i].label,
      orbital: inputs[i].orbital,
      rsf: rsfs[i],
      normalized_intensity: norms[i],
      atomic_percent: pct,
    })
  }
  out
}
