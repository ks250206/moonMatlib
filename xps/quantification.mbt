///|
/// XPS reference core-level binding energies, spin-orbit splittings, and
/// Scofield (1976) relative sensitivity factors (Al Ka, normalized to C 1s = 1.000),
/// plus atomic-percent surface composition quantification.
/// Reference: J. H. Scofield, J. Electron Spectrosc. Relat. Phenom. 8 (1976) 129-137.

///|
#derive(Eq, Debug)
pub struct OrbitalRef {
  element : String
  orbital : String
  binding_energy_ev : Double
  /// Scofield Al Ka total subshell cross-section relative to C 1s = 1.000.
  rsf_scofield : Double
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
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Be",
    orbital: "Be 1s",
    binding_energy_ev: 111.8,
    rsf_scofield: 0.194,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "B",
    orbital: "B 1s",
    binding_energy_ev: 188.0,
    rsf_scofield: 0.486,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "C",
    orbital: "C 1s",
    binding_energy_ev: 284.8,
    rsf_scofield: 1.000,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "N",
    orbital: "N 1s",
    binding_energy_ev: 399.0,
    rsf_scofield: 1.800,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "O",
    orbital: "O 1s",
    binding_energy_ev: 531.0,
    rsf_scofield: 2.930,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "F",
    orbital: "F 1s",
    binding_energy_ev: 686.0,
    rsf_scofield: 4.430,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Na",
    orbital: "Na 1s",
    binding_energy_ev: 1071.8,
    rsf_scofield: 8.520,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Mg",
    orbital: "Mg 2p",
    binding_energy_ev: 49.8,
    rsf_scofield: 0.334,
    spin_orbit_split_ev: 0.28,
  },
  {
    element: "Mg",
    orbital: "Mg 1s",
    binding_energy_ev: 1303.5,
    rsf_scofield: 11.18,
    spin_orbit_split_ev: 0.0,
  },
  {
    element: "Al",
    orbital: "Al 2p",
    binding_energy_ev: 74.4,
    rsf_scofield: 0.537,
    spin_orbit_split_ev: 0.41,
  },
  {
    element: "Si",
    orbital: "Si 2p",
    binding_energy_ev: 99.4,
    rsf_scofield: 0.817,
    spin_orbit_split_ev: 0.61,
  },
  {
    element: "P",
    orbital: "P 2p",
    binding_energy_ev: 130.0,
    rsf_scofield: 1.192,
    spin_orbit_split_ev: 0.87,
  },
  {
    element: "S",
    orbital: "S 2p",
    binding_energy_ev: 164.0,
    rsf_scofield: 1.677,
    spin_orbit_split_ev: 1.18,
  },
  {
    element: "Cl",
    orbital: "Cl 2p",
    binding_energy_ev: 199.0,
    rsf_scofield: 2.285,
    spin_orbit_split_ev: 1.60,
  },
  {
    element: "K",
    orbital: "K 2p",
    binding_energy_ev: 293.0,
    rsf_scofield: 3.970,
    spin_orbit_split_ev: 2.80,
  },
  {
    element: "Ca",
    orbital: "Ca 2p",
    binding_energy_ev: 347.0,
    rsf_scofield: 5.070,
    spin_orbit_split_ev: 3.55,
  },
  {
    element: "Ti",
    orbital: "Ti 2p",
    binding_energy_ev: 458.6,
    rsf_scofield: 7.810,
    spin_orbit_split_ev: 5.72,
  },
  {
    element: "V",
    orbital: "V 2p",
    binding_energy_ev: 516.0,
    rsf_scofield: 9.660,
    spin_orbit_split_ev: 7.60,
  },
  {
    element: "Cr",
    orbital: "Cr 2p",
    binding_energy_ev: 576.5,
    rsf_scofield: 11.67,
    spin_orbit_split_ev: 9.20,
  },
  {
    element: "Mn",
    orbital: "Mn 2p",
    binding_energy_ev: 641.5,
    rsf_scofield: 13.91,
    spin_orbit_split_ev: 11.20,
  },
  {
    element: "Fe",
    orbital: "Fe 2p",
    binding_energy_ev: 710.8,
    rsf_scofield: 16.42,
    spin_orbit_split_ev: 13.10,
  },
  {
    element: "Co",
    orbital: "Co 2p",
    binding_energy_ev: 780.0,
    rsf_scofield: 19.16,
    spin_orbit_split_ev: 15.05,
  },
  {
    element: "Ni",
    orbital: "Ni 2p",
    binding_energy_ev: 855.0,
    rsf_scofield: 22.18,
    spin_orbit_split_ev: 17.30,
  },
  {
    element: "Cu",
    orbital: "Cu 2p",
    binding_energy_ev: 932.6,
    rsf_scofield: 25.39,
    spin_orbit_split_ev: 19.75,
  },
  {
    element: "Zn",
    orbital: "Zn 2p",
    binding_energy_ev: 1021.8,
    rsf_scofield: 28.72,
    spin_orbit_split_ev: 23.10,
  },
  {
    element: "Ga",
    orbital: "Ga 2p",
    binding_energy_ev: 1117.5,
    rsf_scofield: 32.30,
    spin_orbit_split_ev: 26.85,
  },
  {
    element: "Ge",
    orbital: "Ge 3d",
    binding_energy_ev: 29.4,
    rsf_scofield: 1.420,
    spin_orbit_split_ev: 0.58,
  },
  {
    element: "Sr",
    orbital: "Sr 3d",
    binding_energy_ev: 133.5,
    rsf_scofield: 5.100,
    spin_orbit_split_ev: 1.78,
  },
  {
    element: "Y",
    orbital: "Y 3d",
    binding_energy_ev: 156.8,
    rsf_scofield: 5.980,
    spin_orbit_split_ev: 2.05,
  },
  {
    element: "Zr",
    orbital: "Zr 3d",
    binding_energy_ev: 182.2,
    rsf_scofield: 7.040,
    spin_orbit_split_ev: 2.43,
  },
  {
    element: "Nb",
    orbital: "Nb 3d",
    binding_energy_ev: 207.0,
    rsf_scofield: 8.210,
    spin_orbit_split_ev: 2.75,
  },
  {
    element: "Mo",
    orbital: "Mo 3d",
    binding_energy_ev: 232.5,
    rsf_scofield: 9.500,
    spin_orbit_split_ev: 3.13,
  },
  {
    element: "Ag",
    orbital: "Ag 3d",
    binding_energy_ev: 368.2,
    rsf_scofield: 18.04,
    spin_orbit_split_ev: 6.00,
  },
  {
    element: "In",
    orbital: "In 3d",
    binding_energy_ev: 444.5,
    rsf_scofield: 22.23,
    spin_orbit_split_ev: 7.54,
  },
  {
    element: "Sn",
    orbital: "Sn 3d",
    binding_energy_ev: 486.6,
    rsf_scofield: 24.53,
    spin_orbit_split_ev: 8.41,
  },
  {
    element: "Ba",
    orbital: "Ba 3d",
    binding_energy_ev: 780.0,
    rsf_scofield: 40.91,
    spin_orbit_split_ev: 15.30,
  },
  {
    element: "La",
    orbital: "La 3d",
    binding_energy_ev: 834.5,
    rsf_scofield: 43.99,
    spin_orbit_split_ev: 16.80,
  },
  {
    element: "Ce",
    orbital: "Ce 3d",
    binding_energy_ev: 882.4,
    rsf_scofield: 47.08,
    spin_orbit_split_ev: 18.60,
  },
  {
    element: "W",
    orbital: "W 4f",
    binding_energy_ev: 31.4,
    rsf_scofield: 9.800,
    spin_orbit_split_ev: 2.18,
  },
  {
    element: "Pt",
    orbital: "Pt 4f",
    binding_energy_ev: 71.1,
    rsf_scofield: 15.46,
    spin_orbit_split_ev: 3.33,
  },
  {
    element: "Au",
    orbital: "Au 4f",
    binding_energy_ev: 84.0,
    rsf_scofield: 17.12,
    spin_orbit_split_ev: 3.67,
  },
  {
    element: "Pb",
    orbital: "Pb 4f",
    binding_energy_ev: 138.0,
    rsf_scofield: 22.74,
    spin_orbit_split_ev: 4.87,
  },
  {
    element: "Bi",
    orbital: "Bi 4f",
    binding_energy_ev: 159.0,
    rsf_scofield: 24.85,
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
/// Use `imfp_exponent = 0.0` for pure Scofield `Area / RSF` normalization, or `~0.6-0.7`
/// for kinetic-energy IMFP attenuation correction.
pub fn quantify_atomic_percent(
  inputs : Array[QuantificationInput],
  source~ : XpsSource = AlKa,
  work_function~ : Double = 4.5,
  imfp_exponent~ : Double = 0.0,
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
          let be = match inp.binding_energy_ev {
            Some(e) => e
            None => 0.0
          }
          (r, be)
        }
      None => {
        let info = lookup_orbital(inp.orbital)
        let be = match inp.binding_energy_ev {
          Some(e) => e
          None => info.binding_energy_ev
        }
        (info.rsf_scofield, be)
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
