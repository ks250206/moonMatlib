///|
/// Errors raised by chemical formula parsing, elemental lookup, stoichiometric batching,
/// and composition-descriptor calculations.
#derive(Eq, Debug)
pub(all) suberror CompositionError {
  InvalidFormula(String)
  UnknownElement(String)
  InvalidAmount(String)
  UnbalancedBatch(String)
  InvalidParameter(String)
}

///|
/// Rich elemental property metadata for elements Z = 1..103 (H through Lr).
///
/// Sources:
/// - Atomic weights: IUPAC standard atomic weights (2021)
/// - Covalent radii: Cordero et al. (Dalton Trans. 2008, 2832–2838) / Pyykko & Atsumi (2009)
/// - Metallic radii: Goldschmidt CN12 / Miracle & Senkov (Acta Mater. 122, 2017, 448–511)
/// - Electronegativity: Pauling scale
/// - Valence electrons: Guo et al. (2011) s+p+d VEC convention for alloys & inorganic solids
/// - Mendeleev number: Pettifor (1984) chemical scale (1..103)
/// - First ionization energies: NIST Atomic Spectra Database
/// - Melting points: CRC Handbook of Chemistry and Physics
/// - 6-coordinate ionic radii: Shannon (Acta Cryst. A32, 1976, 751–767)
#derive(Eq, Debug)
pub struct ElementProperty {
  z : Int32
  symbol : String
  atomic_weight : Double
  covalent_radius_angstrom : Double
  metallic_radius_angstrom : Double?
  pauling_electronegativity : Double?
  valence_electrons : Int32
  group : Int32
  period : Int32
  mendeleev_number : Int32
  melting_point_k : Double?
  first_ionization_ev : Double?
  common_oxidation_states : Array[Int32]
  ionic_radius_6coord_angstrom : Double?
}

///|
priv struct ElementRecord {
  symbol : String
  atomic_weight : Double
  covalent_radius : Double
  metallic_radius : Double?
  electronegativity : Double?
  valence_electrons : Int32
  group : Int32
  period : Int32
  mendeleev_number : Int32
  melting_point_k : Double?
  first_ionization_ev : Double?
  oxidation_states : FixedArray[Int32]
  ionic_radius_6coord : Double?
}

///|
fn rec(
  symbol : String,
  atomic_weight : Double,
  covalent_radius : Double,
  metallic_radius : Double?,
  electronegativity : Double?,
  valence_electrons : Int32,
  group : Int32,
  period : Int32,
  mendeleev_number : Int32,
  melting_point_k : Double?,
  first_ionization_ev : Double?,
  oxidation_states : FixedArray[Int32],
  ionic_radius_6coord : Double?,
) -> ElementRecord {
  {
    symbol,
    atomic_weight,
    covalent_radius,
    metallic_radius,
    electronegativity,
    valence_electrons,
    group,
    period,
    mendeleev_number,
    melting_point_k,
    first_ionization_ev,
    oxidation_states,
    ionic_radius_6coord,
  }
}

///|
/// Elemental property table indexed by `Z - 1` for Z = 1..103.
let element_records : FixedArray[ElementRecord] = [
  // Z=1..10
  rec(
    "H",
    1.008,
    0.31,
    None,
    Some(2.20),
    1,
    1,
    1,
    103,
    Some(13.99),
    Some(13.5984),
    [1, -1],
    None,
  ),
  rec(
    "He",
    4.002602,
    0.28,
    None,
    None,
    2,
    18,
    1,
    1,
    None,
    Some(24.5874),
    [],
    None,
  ),
  rec(
    "Li",
    6.94,
    1.28,
    Some(1.520),
    Some(0.98),
    1,
    1,
    2,
    12,
    Some(453.65),
    Some(5.3917),
    [1],
    Some(0.76),
  ),
  rec(
    "Be",
    9.0121831,
    0.96,
    Some(1.128),
    Some(1.57),
    2,
    2,
    2,
    77,
    Some(1560.0),
    Some(9.3227),
    [2],
    Some(0.45),
  ),
  rec(
    "B",
    10.81,
    0.84,
    None,
    Some(2.04),
    3,
    13,
    2,
    86,
    Some(2349.0),
    Some(8.2980),
    [3],
    Some(0.27),
  ),
  rec(
    "C",
    12.011,
    0.76,
    None,
    Some(2.55),
    4,
    14,
    2,
    95,
    Some(3823.0),
    Some(11.2603),
    [4, -4, 2],
    Some(0.16),
  ),
  rec(
    "N",
    14.007,
    0.71,
    None,
    Some(3.04),
    5,
    15,
    2,
    100,
    Some(63.15),
    Some(14.5341),
    [-3, 5, 3],
    Some(0.16),
  ),
  rec(
    "O",
    15.999,
    0.66,
    None,
    Some(3.44),
    6,
    16,
    2,
    101,
    Some(54.36),
    Some(13.6181),
    [-2],
    Some(1.40),
  ),
  rec(
    "F",
    18.998403163,
    0.57,
    None,
    Some(3.98),
    7,
    17,
    2,
    102,
    Some(53.48),
    Some(17.4228),
    [-1],
    Some(1.33),
  ),
  rec(
    "Ne",
    20.1797,
    0.58,
    None,
    None,
    8,
    18,
    2,
    2,
    Some(24.56),
    Some(21.5645),
    [],
    None,
  ),
  // Z=11..20
  rec(
    "Na",
    22.98976928,
    1.66,
    Some(1.858),
    Some(0.93),
    1,
    1,
    3,
    11,
    Some(370.94),
    Some(5.1391),
    [1],
    Some(1.02),
  ),
  rec(
    "Mg",
    24.305,
    1.41,
    Some(1.602),
    Some(1.31),
    2,
    2,
    3,
    73,
    Some(923.0),
    Some(7.6462),
    [2],
    Some(0.72),
  ),
  rec(
    "Al",
    26.9815385,
    1.21,
    Some(1.432),
    Some(1.61),
    3,
    13,
    3,
    80,
    Some(933.47),
    Some(5.9858),
    [3],
    Some(0.535),
  ),
  rec(
    "Si",
    28.085,
    1.11,
    None,
    Some(1.90),
    4,
    14,
    3,
    85,
    Some(1687.0),
    Some(8.1517),
    [4, -4],
    Some(0.40),
  ),
  rec(
    "P",
    30.973761998,
    1.07,
    None,
    Some(2.19),
    5,
    15,
    3,
    90,
    Some(317.3),
    Some(10.4867),
    [5, 3, -3],
    Some(0.38),
  ),
  rec(
    "S",
    32.06,
    1.05,
    None,
    Some(2.58),
    6,
    16,
    3,
    94,
    Some(388.36),
    Some(10.3600),
    [-2, 6, 4],
    Some(1.84),
  ),
  rec(
    "Cl",
    35.45,
    1.02,
    None,
    Some(3.16),
    7,
    17,
    3,
    99,
    Some(171.6),
    Some(12.9676),
    [-1, 1, 5, 7],
    Some(1.81),
  ),
  rec(
    "Ar",
    39.948,
    1.06,
    None,
    None,
    8,
    18,
    3,
    3,
    Some(83.81),
    Some(15.7596),
    [],
    None,
  ),
  rec(
    "K",
    39.0983,
    2.03,
    Some(2.272),
    Some(0.82),
    1,
    1,
    4,
    10,
    Some(336.7),
    Some(4.3407),
    [1],
    Some(1.38),
  ),
  rec(
    "Ca",
    40.078,
    1.76,
    Some(1.974),
    Some(1.00),
    2,
    2,
    4,
    16,
    Some(1115.0),
    Some(6.1132),
    [2],
    Some(1.00),
  ),
  // Z=21..30 (3d transition metals)
  rec(
    "Sc",
    44.955908,
    1.70,
    Some(1.641),
    Some(1.36),
    3,
    3,
    4,
    20,
    Some(1814.0),
    Some(6.5615),
    [3],
    Some(0.745),
  ),
  rec(
    "Ti",
    47.867,
    1.60,
    Some(1.462),
    Some(1.54),
    4,
    4,
    4,
    51,
    Some(1941.0),
    Some(6.8281),
    [4, 3],
    Some(0.605),
  ),
  rec(
    "V",
    50.9415,
    1.53,
    Some(1.316),
    Some(1.63),
    5,
    5,
    4,
    54,
    Some(2183.0),
    Some(6.7462),
    [5, 4, 3, 2],
    Some(0.54),
  ),
  rec(
    "Cr",
    51.9961,
    1.39,
    Some(1.249),
    Some(1.66),
    6,
    6,
    4,
    57,
    Some(2180.0),
    Some(6.7665),
    [3, 6, 2],
    Some(0.615),
  ),
  rec(
    "Mn",
    54.938044,
    1.39,
    Some(1.350),
    Some(1.55),
    7,
    7,
    4,
    60,
    Some(1519.0),
    Some(7.4340),
    [2, 4, 3, 7],
    Some(0.83),
  ),
  rec(
    "Fe",
    55.845,
    1.32,
    Some(1.241),
    Some(1.83),
    8,
    8,
    4,
    61,
    Some(1811.0),
    Some(7.9024),
    [3, 2],
    Some(0.645),
  ),
  rec(
    "Co",
    58.933194,
    1.26,
    Some(1.251),
    Some(1.88),
    9,
    9,
    4,
    64,
    Some(1768.0),
    Some(7.8810),
    [2, 3],
    Some(0.745),
  ),
  rec(
    "Ni",
    58.6934,
    1.24,
    Some(1.246),
    Some(1.91),
    10,
    10,
    4,
    67,
    Some(1728.0),
    Some(7.6398),
    [2, 3],
    Some(0.69),
  ),
  rec(
    "Cu",
    63.546,
    1.32,
    Some(1.278),
    Some(1.90),
    11,
    11,
    4,
    72,
    Some(1357.77),
    Some(7.7264),
    [2, 1],
    Some(0.73),
  ),
  rec(
    "Zn",
    65.38,
    1.22,
    Some(1.335),
    Some(1.65),
    12,
    12,
    4,
    76,
    Some(692.68),
    Some(9.3942),
    [2],
    Some(0.74),
  ),
  // Z=31..40
  rec(
    "Ga",
    69.723,
    1.22,
    Some(1.353),
    Some(1.81),
    3,
    13,
    4,
    81,
    Some(302.91),
    Some(5.9993),
    [3],
    Some(0.62),
  ),
  rec(
    "Ge",
    72.63,
    1.20,
    None,
    Some(2.01),
    4,
    14,
    4,
    84,
    Some(1211.4),
    Some(7.8994),
    [4, 2],
    Some(0.53),
  ),
  rec(
    "As",
    74.921595,
    1.19,
    None,
    Some(2.18),
    5,
    15,
    4,
    89,
    Some(1090.0),
    Some(9.7886),
    [3, 5, -3],
    Some(0.58),
  ),
  rec(
    "Se",
    78.971,
    1.20,
    None,
    Some(2.55),
    6,
    16,
    4,
    93,
    Some(494.0),
    Some(9.7524),
    [-2, 4, 6],
    Some(1.98),
  ),
  rec(
    "Br",
    79.904,
    1.20,
    None,
    Some(2.96),
    7,
    17,
    4,
    98,
    Some(265.8),
    Some(11.8138),
    [-1, 1, 5],
    Some(1.96),
  ),
  rec(
    "Kr",
    83.798,
    1.16,
    None,
    Some(3.00),
    8,
    18,
    4,
    4,
    Some(115.78),
    Some(13.9996),
    [],
    None,
  ),
  rec(
    "Rb",
    85.4678,
    2.20,
    Some(2.475),
    Some(0.82),
    1,
    1,
    5,
    9,
    Some(312.45),
    Some(4.1771),
    [1],
    Some(1.52),
  ),
  rec(
    "Sr",
    87.62,
    1.95,
    Some(2.151),
    Some(0.95),
    2,
    2,
    5,
    15,
    Some(1050.0),
    Some(5.6949),
    [2],
    Some(1.18),
  ),
  rec(
    "Y",
    88.90584,
    1.90,
    Some(1.801),
    Some(1.22),
    3,
    3,
    5,
    19,
    Some(1799.0),
    Some(6.2173),
    [3],
    Some(0.90),
  ),
  rec(
    "Zr",
    91.224,
    1.75,
    Some(1.603),
    Some(1.33),
    4,
    4,
    5,
    49,
    Some(2128.0),
    Some(6.6339),
    [4],
    Some(0.72),
  ),
  // Z=41..50
  rec(
    "Nb",
    92.90637,
    1.64,
    Some(1.429),
    Some(1.60),
    5,
    5,
    5,
    52,
    Some(2750.0),
    Some(6.7589),
    [5, 4, 3],
    Some(0.64),
  ),
  rec(
    "Mo",
    95.95,
    1.54,
    Some(1.363),
    Some(2.16),
    6,
    6,
    5,
    55,
    Some(2896.0),
    Some(7.0924),
    [6, 4, 5],
    Some(0.59),
  ),
  rec(
    "Tc",
    98.0,
    1.47,
    Some(1.360),
    Some(1.90),
    7,
    7,
    5,
    58,
    Some(2430.0),
    Some(7.28),
    [4, 7],
    Some(0.645),
  ),
  rec(
    "Ru",
    101.07,
    1.46,
    Some(1.339),
    Some(2.20),
    8,
    8,
    5,
    63,
    Some(2607.0),
    Some(7.3605),
    [3, 4],
    Some(0.68),
  ),
  rec(
    "Rh",
    102.9055,
    1.42,
    Some(1.345),
    Some(2.28),
    9,
    9,
    5,
    66,
    Some(2237.0),
    Some(7.4589),
    [3, 4],
    Some(0.665),
  ),
  rec(
    "Pd",
    106.42,
    1.39,
    Some(1.376),
    Some(2.20),
    10,
    10,
    5,
    69,
    Some(1828.05),
    Some(8.3369),
    [2, 4],
    Some(0.86),
  ),
  rec(
    "Ag",
    107.8682,
    1.45,
    Some(1.445),
    Some(1.93),
    11,
    11,
    5,
    71,
    Some(1234.93),
    Some(7.5762),
    [1],
    Some(1.15),
  ),
  rec(
    "Cd",
    112.414,
    1.44,
    Some(1.508),
    Some(1.69),
    12,
    12,
    5,
    75,
    Some(594.22),
    Some(8.9938),
    [2],
    Some(0.95),
  ),
  rec(
    "In",
    114.818,
    1.42,
    Some(1.626),
    Some(1.78),
    3,
    13,
    5,
    79,
    Some(429.75),
    Some(5.7864),
    [3],
    Some(0.80),
  ),
  rec(
    "Sn",
    118.71,
    1.39,
    Some(1.545),
    Some(1.96),
    4,
    14,
    5,
    83,
    Some(505.08),
    Some(7.3439),
    [4, 2],
    Some(0.69),
  ),
  // Z=51..60
  rec(
    "Sb",
    121.76,
    1.39,
    None,
    Some(2.05),
    5,
    15,
    5,
    88,
    Some(903.78),
    Some(8.6084),
    [3, 5, -3],
    Some(0.76),
  ),
  rec(
    "Te",
    127.6,
    1.38,
    None,
    Some(2.10),
    6,
    16,
    5,
    92,
    Some(722.66),
    Some(9.0096),
    [-2, 4, 6],
    Some(2.21),
  ),
  rec(
    "I",
    126.90447,
    1.39,
    None,
    Some(2.66),
    7,
    17,
    5,
    97,
    Some(386.85),
    Some(10.4513),
    [-1, 5, 7],
    Some(2.20),
  ),
  rec(
    "Xe",
    131.293,
    1.40,
    None,
    Some(2.60),
    8,
    18,
    5,
    5,
    Some(161.4),
    Some(12.1298),
    [],
    None,
  ),
  rec(
    "Cs",
    132.90545196,
    2.44,
    Some(2.655),
    Some(0.79),
    1,
    1,
    6,
    8,
    Some(301.7),
    Some(3.8939),
    [1],
    Some(1.67),
  ),
  rec(
    "Ba",
    137.327,
    2.15,
    Some(2.215),
    Some(0.89),
    2,
    2,
    6,
    14,
    Some(1000.0),
    Some(5.2117),
    [2],
    Some(1.35),
  ),
  rec(
    "La",
    138.90547,
    2.07,
    Some(1.877),
    Some(1.10),
    3,
    3,
    6,
    33,
    Some(1193.0),
    Some(5.5769),
    [3],
    Some(1.032),
  ),
  rec(
    "Ce",
    140.116,
    2.04,
    Some(1.825),
    Some(1.12),
    3,
    3,
    6,
    32,
    Some(1068.0),
    Some(5.5387),
    [3, 4],
    Some(1.01),
  ),
  rec(
    "Pr",
    140.90766,
    2.03,
    Some(1.828),
    Some(1.13),
    3,
    3,
    6,
    31,
    Some(1208.0),
    Some(5.473),
    [3, 4],
    Some(0.99),
  ),
  rec(
    "Nd",
    144.242,
    2.01,
    Some(1.821),
    Some(1.14),
    3,
    3,
    6,
    30,
    Some(1297.0),
    Some(5.5250),
    [3],
    Some(0.983),
  ),
  // Z=61..70 (lanthanides)
  rec(
    "Pm",
    145.0,
    1.99,
    Some(1.810),
    Some(1.13),
    3,
    3,
    6,
    29,
    Some(1315.0),
    Some(5.582),
    [3],
    Some(0.97),
  ),
  rec(
    "Sm",
    150.36,
    1.98,
    Some(1.802),
    Some(1.17),
    3,
    3,
    6,
    28,
    Some(1345.0),
    Some(5.6437),
    [3, 2],
    Some(0.958),
  ),
  rec(
    "Eu",
    151.964,
    1.98,
    Some(2.042),
    Some(1.20),
    3,
    3,
    6,
    18,
    Some(1099.0),
    Some(5.6704),
    [3, 2],
    Some(0.947),
  ),
  rec(
    "Gd",
    157.25,
    1.96,
    Some(1.802),
    Some(1.20),
    3,
    3,
    6,
    27,
    Some(1585.0),
    Some(6.1498),
    [3],
    Some(0.938),
  ),
  rec(
    "Tb",
    158.92535,
    1.94,
    Some(1.782),
    Some(1.10),
    3,
    3,
    6,
    26,
    Some(1629.0),
    Some(5.8638),
    [3, 4],
    Some(0.923),
  ),
  rec(
    "Dy",
    162.5,
    1.92,
    Some(1.773),
    Some(1.22),
    3,
    3,
    6,
    25,
    Some(1680.0),
    Some(5.9389),
    [3],
    Some(0.912),
  ),
  rec(
    "Ho",
    164.93033,
    1.92,
    Some(1.766),
    Some(1.23),
    3,
    3,
    6,
    24,
    Some(1734.0),
    Some(6.0215),
    [3],
    Some(0.901),
  ),
  rec(
    "Er",
    167.259,
    1.89,
    Some(1.757),
    Some(1.24),
    3,
    3,
    6,
    23,
    Some(1802.0),
    Some(6.1077),
    [3],
    Some(0.89),
  ),
  rec(
    "Tm",
    168.93422,
    1.90,
    Some(1.746),
    Some(1.25),
    3,
    3,
    6,
    22,
    Some(1818.0),
    Some(6.1843),
    [3],
    Some(0.88),
  ),
  rec(
    "Yb",
    173.045,
    1.87,
    Some(1.940),
    Some(1.10),
    3,
    3,
    6,
    17,
    Some(1097.0),
    Some(6.2542),
    [3, 2],
    Some(0.868),
  ),
  // Z=71..80
  rec(
    "Lu",
    174.9668,
    1.87,
    Some(1.734),
    Some(1.27),
    3,
    3,
    6,
    21,
    Some(1925.0),
    Some(5.4259),
    [3],
    Some(0.861),
  ),
  rec(
    "Hf",
    178.49,
    1.75,
    Some(1.578),
    Some(1.30),
    4,
    4,
    6,
    50,
    Some(2506.0),
    Some(6.8251),
    [4],
    Some(0.71),
  ),
  rec(
    "Ta",
    180.94788,
    1.70,
    Some(1.430),
    Some(1.50),
    5,
    5,
    6,
    53,
    Some(3290.0),
    Some(7.5496),
    [5],
    Some(0.64),
  ),
  rec(
    "W",
    183.84,
    1.62,
    Some(1.367),
    Some(2.36),
    6,
    6,
    6,
    56,
    Some(3695.0),
    Some(7.8640),
    [6, 4],
    Some(0.60),
  ),
  rec(
    "Re",
    186.207,
    1.51,
    Some(1.375),
    Some(1.90),
    7,
    7,
    6,
    59,
    Some(3459.0),
    Some(7.8335),
    [4, 7, 6],
    Some(0.63),
  ),
  rec(
    "Os",
    190.23,
    1.44,
    Some(1.353),
    Some(2.20),
    8,
    8,
    6,
    62,
    Some(3306.0),
    Some(8.4382),
    [4, 3],
    Some(0.63),
  ),
  rec(
    "Ir",
    192.217,
    1.41,
    Some(1.357),
    Some(2.20),
    9,
    9,
    6,
    65,
    Some(2719.0),
    Some(8.9670),
    [3, 4],
    Some(0.68),
  ),
  rec(
    "Pt",
    195.084,
    1.36,
    Some(1.387),
    Some(2.28),
    10,
    10,
    6,
    68,
    Some(2041.4),
    Some(8.9588),
    [2, 4],
    Some(0.80),
  ),
  rec(
    "Au",
    196.966569,
    1.36,
    Some(1.442),
    Some(2.54),
    11,
    11,
    6,
    70,
    Some(1337.33),
    Some(9.2255),
    [3, 1],
    Some(0.85),
  ),
  rec(
    "Hg",
    200.592,
    1.32,
    Some(1.512),
    Some(2.00),
    12,
    12,
    6,
    74,
    Some(234.32),
    Some(10.4375),
    [2, 1],
    Some(1.02),
  ),
  // Z=81..90
  rec(
    "Tl",
    204.38,
    1.45,
    Some(1.716),
    Some(1.62),
    3,
    13,
    6,
    78,
    Some(577.0),
    Some(6.1082),
    [1, 3],
    Some(1.50),
  ),
  rec(
    "Pb",
    207.2,
    1.46,
    Some(1.750),
    Some(2.33),
    4,
    14,
    6,
    82,
    Some(600.61),
    Some(7.4167),
    [2, 4],
    Some(1.19),
  ),
  rec(
    "Bi",
    208.9804,
    1.48,
    Some(1.547),
    Some(2.02),
    5,
    15,
    6,
    87,
    Some(544.7),
    Some(7.2855),
    [3, 5],
    Some(1.03),
  ),
  rec(
    "Po",
    209.0,
    1.40,
    Some(1.673),
    Some(2.00),
    6,
    16,
    6,
    91,
    Some(527.0),
    Some(8.414),
    [4, 2],
    Some(0.94),
  ),
  rec(
    "At",
    210.0,
    1.50,
    None,
    Some(2.20),
    7,
    17,
    6,
    96,
    Some(575.0),
    Some(9.3175),
    [-1, 1],
    None,
  ),
  rec(
    "Rn",
    222.0,
    1.50,
    None,
    Some(2.20),
    8,
    18,
    6,
    6,
    Some(202.0),
    Some(10.7485),
    [],
    None,
  ),
  rec(
    "Fr",
    223.0,
    2.60,
    Some(2.700),
    Some(0.70),
    1,
    1,
    7,
    7,
    Some(300.0),
    Some(4.0727),
    [1],
    Some(1.80),
  ),
  rec(
    "Ra",
    226.0,
    2.21,
    Some(2.280),
    Some(0.90),
    2,
    2,
    7,
    13,
    Some(973.0),
    Some(5.2784),
    [2],
    Some(1.48),
  ),
  rec(
    "Ac",
    227.0,
    2.15,
    Some(1.878),
    Some(1.10),
    3,
    3,
    7,
    34,
    Some(1323.0),
    Some(5.3802),
    [3],
    Some(1.12),
  ),
  rec(
    "Th",
    232.0377,
    2.06,
    Some(1.798),
    Some(1.30),
    3,
    3,
    7,
    35,
    Some(2023.0),
    Some(6.3067),
    [4],
    Some(0.94),
  ),
  // Z=91..103 (actinides)
  rec(
    "Pa",
    231.03588,
    2.00,
    Some(1.630),
    Some(1.50),
    3,
    3,
    7,
    36,
    Some(1841.0),
    Some(5.89),
    [5, 4],
    Some(0.78),
  ),
  rec(
    "U",
    238.02891,
    1.96,
    Some(1.542),
    Some(1.38),
    3,
    3,
    7,
    37,
    Some(1405.3),
    Some(6.1941),
    [6, 4, 5],
    Some(0.73),
  ),
  rec(
    "Np",
    237.0,
    1.90,
    Some(1.550),
    Some(1.36),
    3,
    3,
    7,
    38,
    Some(917.0),
    Some(6.2657),
    [5, 4, 3],
    Some(0.75),
  ),
  rec(
    "Pu",
    244.0,
    1.87,
    Some(1.592),
    Some(1.28),
    3,
    3,
    7,
    39,
    Some(912.5),
    Some(6.0260),
    [4, 3],
    Some(0.86),
  ),
  rec(
    "Am",
    243.0,
    1.80,
    Some(1.730),
    Some(1.30),
    3,
    3,
    7,
    40,
    Some(1449.0),
    Some(5.9738),
    [3, 4],
    Some(0.975),
  ),
  rec(
    "Cm",
    247.0,
    1.69,
    Some(1.743),
    Some(1.30),
    3,
    3,
    7,
    41,
    Some(1613.0),
    Some(5.9914),
    [3],
    Some(0.97),
  ),
  rec(
    "Bk",
    247.0,
    1.68,
    Some(1.704),
    Some(1.30),
    3,
    3,
    7,
    42,
    Some(1259.0),
    Some(6.1979),
    [3, 4],
    Some(0.96),
  ),
  rec(
    "Cf",
    251.0,
    1.68,
    Some(1.694),
    Some(1.30),
    3,
    3,
    7,
    43,
    Some(1173.0),
    Some(6.2817),
    [3],
    Some(0.95),
  ),
  rec(
    "Es",
    252.0,
    1.65,
    Some(1.860),
    Some(1.30),
    3,
    3,
    7,
    44,
    Some(1133.0),
    Some(6.3676),
    [3],
    None,
  ),
  rec(
    "Fm",
    257.0,
    1.67,
    None,
    Some(1.30),
    3,
    3,
    7,
    45,
    Some(1800.0),
    Some(6.50),
    [3],
    None,
  ),
  rec(
    "Md",
    258.0,
    1.73,
    None,
    Some(1.30),
    3,
    3,
    7,
    46,
    Some(1100.0),
    Some(6.58),
    [3, 2],
    None,
  ),
  rec(
    "No",
    259.0,
    1.76,
    None,
    Some(1.30),
    3,
    3,
    7,
    47,
    Some(1100.0),
    Some(6.65),
    [2, 3],
    None,
  ),
  rec(
    "Lr",
    266.0,
    1.61,
    None,
    Some(1.30),
    3,
    3,
    7,
    48,
    Some(1900.0),
    Some(4.96),
    [3],
    None,
  ),
]

///|
fn record_to_property(z : Int32, r : ElementRecord) -> ElementProperty {
  let ox : Array[Int32] = Array::makei(r.oxidation_states.length(), fn(i) {
    r.oxidation_states[i]
  })
  {
    z,
    symbol: r.symbol,
    atomic_weight: r.atomic_weight,
    covalent_radius_angstrom: r.covalent_radius,
    metallic_radius_angstrom: r.metallic_radius,
    pauling_electronegativity: r.electronegativity,
    valence_electrons: r.valence_electrons,
    group: r.group,
    period: r.period,
    mendeleev_number: r.mendeleev_number,
    melting_point_k: r.melting_point_k,
    first_ionization_ev: r.first_ionization_ev,
    common_oxidation_states: ox,
    ionic_radius_6coord_angstrom: r.ionic_radius_6coord,
  }
}

///|
/// Static O(1) 2-character ASCII lookup table of size `26 * 27 = 702` mapping
/// canonical element symbols (`"H"`..`"Lr"`) directly to their `element_records` index
/// `0..102` (or `-1` if invalid).
///
/// Slot formula: `(c0 - 'A') * 27 + (0 if len == 1 else (c1 - 'a' + 1))`.
let symbol_lookup_table : FixedArray[Int32] = {
  let table = FixedArray::make(26 * 27, -1)
  for i = 0; i < element_records.length(); i = i + 1 {
    let sym = element_records[i].symbol
    let c0 = sym.code_unit_at(0).to_int() - 65
    let slot = if sym.length() == 1 {
      c0 * 27
    } else {
      c0 * 27 + (sym.code_unit_at(1).to_int() - 97 + 1)
    }
    table[slot] = i
  }
  table
}

///|
fn find_element_index_ascii1(c0 : Int32) -> Int32 {
  let i0 = c0 - 65
  if i0 >= 0 && i0 < 26 {
    symbol_lookup_table.unsafe_get(i0 * 27)
  } else {
    -1
  }
}

///|
fn find_element_index_ascii2(c0 : Int32, c1 : Int32) -> Int32 {
  let i0 = c0 - 65
  let i1 = c1 - 97
  if i0 >= 0 && i0 < 26 && i1 >= 0 && i1 < 26 {
    symbol_lookup_table.unsafe_get(i0 * 27 + i1 + 1)
  } else {
    -1
  }
}

///|
fn find_element_index_exact_raw(symbol : String) -> Int32 {
  let len = symbol.length()
  if len == 1 {
    find_element_index_ascii1(symbol.code_unit_at(0).to_int())
  } else if len == 2 {
    find_element_index_ascii2(
      symbol.code_unit_at(0).to_int(),
      symbol.code_unit_at(1).to_int(),
    )
  } else {
    -1
  }
}

///|
fn find_element_index_exact(symbol : String) -> Int32? {
  let idx = find_element_index_exact_raw(symbol)
  if idx >= 0 {
    Some(idx)
  } else {
    None
  }
}

///|
fn is_canonical_symbol_shape(symbol : String) -> Bool {
  let len = symbol.length()
  if len == 1 {
    let c0 = symbol.code_unit_at(0).to_int()
    c0 >= 65 && c0 <= 90
  } else if len == 2 {
    let c0 = symbol.code_unit_at(0).to_int()
    let c1 = symbol.code_unit_at(1).to_int()
    c0 >= 65 && c0 <= 90 && c1 >= 97 && c1 <= 122
  } else {
    false
  }
}

///|
/// Zero-allocation case-insensitive (and whitespace-trimmed) element index lookup.
/// Normalizes the 1 or 2 ASCII letters directly in registers and indexes `symbol_lookup_table`.
fn find_element_index_normalized_raw(symbol : String) -> Int32 {
  let len = symbol.length()
  if len == 1 {
    let c0 = symbol.code_unit_at(0).to_int()
    if c0 >= 65 && c0 <= 90 {
      return symbol_lookup_table.unsafe_get((c0 - 65) * 27)
    } else if c0 >= 97 && c0 <= 122 {
      return symbol_lookup_table.unsafe_get((c0 - 97) * 27)
    } else {
      return -1
    }
  }
  if len == 2 {
    let c0 = symbol.code_unit_at(0).to_int()
    let c1 = symbol.code_unit_at(1).to_int()
    let u0 = if c0 >= 65 && c0 <= 90 {
      c0 - 65
    } else if c0 >= 97 && c0 <= 122 {
      c0 - 97
    } else {
      -1
    }
    let l1 = if c1 >= 97 && c1 <= 122 {
      c1 - 97
    } else if c1 >= 65 && c1 <= 90 {
      c1 - 65
    } else {
      -1
    }
    if u0 >= 0 && l1 >= 0 {
      return symbol_lookup_table.unsafe_get(u0 * 27 + l1 + 1)
    }
  }
  // General path: strip ASCII whitespace in registers without allocating.
  let mut count = 0
  let mut ch0 = 0
  let mut ch1 = 0
  for i = 0; i < len; i = i + 1 {
    let cu = symbol.code_unit_at(i).to_int()
    if cu != 32 && cu != 9 && cu != 10 && cu != 13 {
      if count == 0 {
        ch0 = cu
        count = 1
      } else if count == 1 {
        ch1 = cu
        count = 2
      } else {
        return -1
      }
    }
  }
  if count == 1 {
    let u0 = if ch0 >= 65 && ch0 <= 90 {
      ch0 - 65
    } else if ch0 >= 97 && ch0 <= 122 {
      ch0 - 97
    } else {
      return -1
    }
    symbol_lookup_table.unsafe_get(u0 * 27)
  } else if count == 2 {
    let u0 = if ch0 >= 65 && ch0 <= 90 {
      ch0 - 65
    } else if ch0 >= 97 && ch0 <= 122 {
      ch0 - 97
    } else {
      return -1
    }
    let l1 = if ch1 >= 97 && ch1 <= 122 {
      ch1 - 97
    } else if ch1 >= 65 && ch1 <= 90 {
      ch1 - 65
    } else {
      return -1
    }
    symbol_lookup_table.unsafe_get(u0 * 27 + l1 + 1)
  } else {
    -1
  }
}

///|
/// Looks up elemental properties by chemical symbol (case-insensitive, e.g. `"Fe"`, `"fe"`, `"O"`).
/// Supports elements Z = 1..103 (`H` through `Lr`).
pub fn lookup_element_property(
  symbol : String,
) -> ElementProperty raise CompositionError {
  let idx = find_element_index_normalized_raw(symbol)
  if idx >= 0 {
    record_to_property(idx + 1, element_records.unsafe_get(idx))
  } else {
    raise UnknownElement("unknown element symbol '\{symbol}'")
  }
}

///|
/// Looks up elemental properties by atomic number `z` in `1..103`.
pub fn lookup_element_property_by_z(
  z : Int32,
) -> ElementProperty raise CompositionError {
  if z < 1 || z > element_records.length() {
    raise UnknownElement("atomic number must be in 1..103, got \{z}")
  }
  record_to_property(z, element_records.unsafe_get(z - 1))
}

///|
/// Shannon (1976, Acta Cryst. A32, 751–767) effective ionic radii (IR scale, Å)
/// for key cations and anions in oxides, perovskites, halides, and battery materials
/// (with `Sn2+` CN=6 = 1.15 Å from Travis et al. 2016 / Bartel et al. 2019 for halide perovskites).
///
/// Spin-state conventions for 3d transition metals:
/// - `Mn2+`, `Mn3+`, `Fe2+`, `Fe3+`, `Co2+`: high-spin (HS) radii
/// - `Co3+`, `Ni3+`: low-spin (LS) radii (standard in layered cathodes such as LiCoO2 / NMC)
///
/// Returns `None` if the `(symbol, charge, coordination)` combination is not tabulated.
pub fn shannon_ionic_radius(
  symbol : String,
  charge : Int32,
  coordination~ : Int32 = 6,
) -> Double? {
  let idx = find_element_index_normalized_raw(symbol)
  if idx < 0 {
    return None
  }
  let norm = element_records.unsafe_get(idx).symbol
  match (norm, charge, coordination) {
    // Alkali metals (+1)
    ("Li", 1, 4) => Some(0.59)
    ("Li", 1, 6) => Some(0.76)
    ("Li", 1, 8) => Some(0.92)
    ("Na", 1, 4) => Some(0.99)
    ("Na", 1, 5) => Some(1.00)
    ("Na", 1, 6) => Some(1.02)
    ("Na", 1, 7) => Some(1.12)
    ("Na", 1, 8) => Some(1.18)
    ("Na", 1, 9) => Some(1.24)
    ("Na", 1, 12) => Some(1.39)
    ("K", 1, 4) => Some(1.37)
    ("K", 1, 6) => Some(1.38)
    ("K", 1, 7) => Some(1.46)
    ("K", 1, 8) => Some(1.51)
    ("K", 1, 9) => Some(1.55)
    ("K", 1, 10) => Some(1.59)
    ("K", 1, 12) => Some(1.64)
    ("Rb", 1, 6) => Some(1.52)
    ("Rb", 1, 7) => Some(1.56)
    ("Rb", 1, 8) => Some(1.61)
    ("Rb", 1, 9) => Some(1.63)
    ("Rb", 1, 10) => Some(1.66)
    ("Rb", 1, 12) => Some(1.72)
    ("Cs", 1, 6) => Some(1.67)
    ("Cs", 1, 8) => Some(1.74)
    ("Cs", 1, 9) => Some(1.78)
    ("Cs", 1, 10) => Some(1.81)
    ("Cs", 1, 12) => Some(1.88)
    // Alkaline earths (+2)
    ("Mg", 2, 4) => Some(0.57)
    ("Mg", 2, 5) => Some(0.66)
    ("Mg", 2, 6) => Some(0.72)
    ("Mg", 2, 8) => Some(0.89)
    ("Ca", 2, 6) => Some(1.00)
    ("Ca", 2, 7) => Some(1.06)
    ("Ca", 2, 8) => Some(1.12)
    ("Ca", 2, 9) => Some(1.18)
    ("Ca", 2, 10) => Some(1.23)
    ("Ca", 2, 12) => Some(1.34)
    ("Sr", 2, 6) => Some(1.18)
    ("Sr", 2, 7) => Some(1.21)
    ("Sr", 2, 8) => Some(1.26)
    ("Sr", 2, 9) => Some(1.31)
    ("Sr", 2, 10) => Some(1.36)
    ("Sr", 2, 12) => Some(1.44)
    ("Ba", 2, 6) => Some(1.35)
    ("Ba", 2, 7) => Some(1.38)
    ("Ba", 2, 8) => Some(1.42)
    ("Ba", 2, 9) => Some(1.47)
    ("Ba", 2, 10) => Some(1.52)
    ("Ba", 2, 12) => Some(1.61)
    // Rare earths / Group 3 & Lanthanides
    ("Sc", 3, 6) => Some(0.745)
    ("Sc", 3, 8) => Some(0.870)
    ("Y", 3, 6) => Some(0.90)
    ("Y", 3, 7) => Some(0.96)
    ("Y", 3, 8) => Some(1.019)
    ("Y", 3, 9) => Some(1.075)
    ("La", 3, 6) => Some(1.032)
    ("La", 3, 7) => Some(1.10)
    ("La", 3, 8) => Some(1.16)
    ("La", 3, 9) => Some(1.216)
    ("La", 3, 10) => Some(1.27)
    ("La", 3, 12) => Some(1.36)
    ("Ce", 3, 6) => Some(1.01)
    ("Ce", 3, 7) => Some(1.07)
    ("Ce", 3, 8) => Some(1.143)
    ("Ce", 3, 9) => Some(1.196)
    ("Ce", 3, 10) => Some(1.25)
    ("Ce", 3, 12) => Some(1.34)
    ("Ce", 4, 6) => Some(0.87)
    ("Ce", 4, 8) => Some(0.97)
    ("Ce", 4, 10) => Some(1.07)
    ("Ce", 4, 12) => Some(1.14)
    ("Pr", 3, 6) => Some(0.99)
    ("Pr", 3, 8) => Some(1.126)
    ("Pr", 3, 9) => Some(1.179)
    ("Nd", 3, 6) => Some(0.983)
    ("Nd", 3, 8) => Some(1.109)
    ("Nd", 3, 9) => Some(1.163)
    ("Nd", 3, 12) => Some(1.27)
    ("Sm", 3, 6) => Some(0.958)
    ("Sm", 3, 7) => Some(1.02)
    ("Sm", 3, 8) => Some(1.079)
    ("Sm", 3, 9) => Some(1.132)
    ("Sm", 3, 12) => Some(1.24)
    ("Eu", 2, 6) => Some(1.17)
    ("Eu", 2, 7) => Some(1.20)
    ("Eu", 2, 8) => Some(1.25)
    ("Eu", 2, 9) => Some(1.30)
    ("Eu", 2, 10) => Some(1.35)
    ("Eu", 3, 6) => Some(0.947)
    ("Eu", 3, 7) => Some(1.01)
    ("Eu", 3, 8) => Some(1.066)
    ("Eu", 3, 9) => Some(1.120)
    ("Gd", 3, 6) => Some(0.938)
    ("Gd", 3, 7) => Some(1.00)
    ("Gd", 3, 8) => Some(1.053)
    ("Gd", 3, 9) => Some(1.107)
    ("Tb", 3, 6) => Some(0.923)
    ("Tb", 3, 7) => Some(0.98)
    ("Tb", 3, 8) => Some(1.040)
    ("Tb", 3, 9) => Some(1.095)
    ("Dy", 3, 6) => Some(0.912)
    ("Dy", 3, 7) => Some(0.97)
    ("Dy", 3, 8) => Some(1.027)
    ("Dy", 3, 9) => Some(1.083)
    ("Ho", 3, 6) => Some(0.901)
    ("Ho", 3, 8) => Some(1.015)
    ("Ho", 3, 9) => Some(1.072)
    ("Ho", 3, 10) => Some(1.12)
    ("Er", 3, 6) => Some(0.890)
    ("Er", 3, 7) => Some(0.945)
    ("Er", 3, 8) => Some(1.004)
    ("Er", 3, 9) => Some(1.062)
    ("Tm", 3, 6) => Some(0.880)
    ("Tm", 3, 8) => Some(0.994)
    ("Tm", 3, 9) => Some(1.052)
    ("Yb", 3, 6) => Some(0.868)
    ("Yb", 3, 7) => Some(0.925)
    ("Yb", 3, 8) => Some(0.985)
    ("Yb", 3, 9) => Some(1.042)
    ("Lu", 3, 6) => Some(0.861)
    ("Lu", 3, 8) => Some(0.977)
    ("Lu", 3, 9) => Some(1.032)
    // Early transition metals (Ti, Zr, Hf, V, Nb, Ta, Mo, W)
    ("Ti", 3, 6) => Some(0.67)
    ("Ti", 4, 4) => Some(0.42)
    ("Ti", 4, 5) => Some(0.51)
    ("Ti", 4, 6) => Some(0.605)
    ("Ti", 4, 8) => Some(0.74)
    ("Zr", 4, 4) => Some(0.59)
    ("Zr", 4, 5) => Some(0.66)
    ("Zr", 4, 6) => Some(0.72)
    ("Zr", 4, 7) => Some(0.78)
    ("Zr", 4, 8) => Some(0.84)
    ("Hf", 4, 4) => Some(0.58)
    ("Hf", 4, 6) => Some(0.71)
    ("Hf", 4, 7) => Some(0.76)
    ("Hf", 4, 8) => Some(0.83)
    ("V", 3, 6) => Some(0.64)
    ("V", 4, 5) => Some(0.53)
    ("V", 4, 6) => Some(0.58)
    ("V", 4, 8) => Some(0.72)
    ("V", 5, 4) => Some(0.355)
    ("V", 5, 5) => Some(0.46)
    ("V", 5, 6) => Some(0.54)
    ("Nb", 5, 4) => Some(0.48)
    ("Nb", 5, 6) => Some(0.64)
    ("Nb", 5, 7) => Some(0.69)
    ("Nb", 5, 8) => Some(0.74)
    ("Ta", 5, 6) => Some(0.64)
    ("Ta", 5, 7) => Some(0.69)
    ("Ta", 5, 8) => Some(0.74)
    ("Mo", 4, 6) => Some(0.65)
    ("Mo", 6, 4) => Some(0.41)
    ("Mo", 6, 5) => Some(0.50)
    ("Mo", 6, 6) => Some(0.59)
    ("Mo", 6, 7) => Some(0.73)
    ("W", 6, 4) => Some(0.42)
    ("W", 6, 5) => Some(0.51)
    ("W", 6, 6) => Some(0.60)
    // 3d transition metals (Cr, Mn, Fe, Co, Ni, Cu, Zn)
    ("Cr", 3, 6) => Some(0.615)
    ("Mn", 2, 4) => Some(0.66)
    ("Mn", 2, 5) => Some(0.75)
    ("Mn", 2, 6) => Some(0.83)
    ("Mn", 2, 8) => Some(0.96)
    ("Mn", 3, 5) => Some(0.58)
    ("Mn", 3, 6) => Some(0.645)
    ("Mn", 4, 4) => Some(0.39)
    ("Mn", 4, 6) => Some(0.53)
    ("Fe", 2, 4) => Some(0.63)
    ("Fe", 2, 6) => Some(0.78)
    ("Fe", 2, 8) => Some(0.92)
    ("Fe", 3, 4) => Some(0.49)
    ("Fe", 3, 5) => Some(0.58)
    ("Fe", 3, 6) => Some(0.645)
    ("Fe", 3, 8) => Some(0.78)
    ("Co", 2, 4) => Some(0.58)
    ("Co", 2, 5) => Some(0.67)
    ("Co", 2, 6) => Some(0.745)
    ("Co", 2, 8) => Some(0.90)
    ("Co", 3, 6) => Some(0.545)
    ("Ni", 2, 4) => Some(0.55)
    ("Ni", 2, 5) => Some(0.63)
    ("Ni", 2, 6) => Some(0.69)
    ("Ni", 3, 6) => Some(0.56)
    ("Cu", 1, 2) => Some(0.46)
    ("Cu", 1, 4) => Some(0.60)
    ("Cu", 1, 6) => Some(0.77)
    ("Cu", 2, 4) => Some(0.57)
    ("Cu", 2, 5) => Some(0.65)
    ("Cu", 2, 6) => Some(0.73)
    ("Zn", 2, 4) => Some(0.60)
    ("Zn", 2, 5) => Some(0.68)
    ("Zn", 2, 6) => Some(0.74)
    ("Zn", 2, 8) => Some(0.90)
    // p-block cations (Al, Ga, In, Si, Ge, Sn, Sb, Pb, Bi)
    ("Al", 3, 4) => Some(0.39)
    ("Al", 3, 5) => Some(0.48)
    ("Al", 3, 6) => Some(0.535)
    ("Ga", 3, 4) => Some(0.47)
    ("Ga", 3, 5) => Some(0.55)
    ("Ga", 3, 6) => Some(0.62)
    ("In", 3, 4) => Some(0.62)
    ("In", 3, 6) => Some(0.80)
    ("In", 3, 8) => Some(0.92)
    ("Si", 4, 4) => Some(0.26)
    ("Si", 4, 6) => Some(0.40)
    ("Ge", 2, 6) => Some(0.73)
    ("Ge", 4, 4) => Some(0.39)
    ("Ge", 4, 6) => Some(0.53)
    ("Sn", 2, 6) => Some(1.15)
    ("Sn", 4, 4) => Some(0.55)
    ("Sn", 4, 5) => Some(0.62)
    ("Sn", 4, 6) => Some(0.69)
    ("Sn", 4, 8) => Some(0.81)
    ("Sb", 3, 4) => Some(0.76)
    ("Sb", 3, 5) => Some(0.80)
    ("Sb", 3, 6) => Some(0.76)
    ("Sb", 5, 6) => Some(0.60)
    ("Pb", 2, 4) => Some(0.98)
    ("Pb", 2, 6) => Some(1.19)
    ("Pb", 2, 8) => Some(1.29)
    ("Pb", 2, 10) => Some(1.40)
    ("Pb", 2, 12) => Some(1.49)
    ("Pb", 4, 4) => Some(0.65)
    ("Pb", 4, 6) => Some(0.775)
    ("Pb", 4, 8) => Some(0.94)
    ("Bi", 3, 5) => Some(0.96)
    ("Bi", 3, 6) => Some(1.03)
    ("Bi", 3, 8) => Some(1.17)
    // Anions (O, F, Cl, Br, I, S, N)
    ("O", -2, 2) => Some(1.35)
    ("O", -2, 3) => Some(1.36)
    ("O", -2, 4) => Some(1.38)
    ("O", -2, 6) => Some(1.40)
    ("O", -2, 8) => Some(1.42)
    ("F", -1, 2) => Some(1.285)
    ("F", -1, 3) => Some(1.30)
    ("F", -1, 4) => Some(1.31)
    ("F", -1, 6) => Some(1.33)
    ("Cl", -1, 6) => Some(1.81)
    ("Br", -1, 6) => Some(1.96)
    ("I", -1, 6) => Some(2.20)
    ("S", -2, 6) => Some(1.84)
    ("N", -3, 4) => Some(1.46)
    _ => None
  }
}
