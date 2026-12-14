///|
test "custom RSF without binding energy still applies the IMFP correction" {
  let a = @xps.quantify_atomic_percent([
    @xps.QuantificationInput::new("C", "C 1s", 1000.0),
    @xps.QuantificationInput::new("O", "O 1s", 2930.0),
  ])
  let b = @xps.quantify_atomic_percent([
    @xps.QuantificationInput::new("C", "C 1s", 1000.0),
    @xps.QuantificationInput::new(
      "O",
      "O 1s",
      2930.0,
      rsf_override=Some(a[1].rsf),
    ),
  ])
  assert_true((a[0].atomic_percent - b[0].atomic_percent).abs() < 1.0e-9)
  assert_true((a[1].atomic_percent - b[1].atomic_percent).abs() < 1.0e-9)
}

///|
test "binding energy grid includes the stop value" {
  let g = @xps.binding_energy_grid(280.0, 280.7, 0.1)
  assert_eq(g.length(), 8)
  assert_true((g[7] - 280.7).abs() < 1.0e-9)
}

///|
test "VAMAS depth-profile (SDP) blocks read the sputtering-ion lines" {
  let vms =
    #|VAMAS Surface Chemical Analysis Standard Data Transfer Format 1988 May 4
    #|Lab
    #|Inst
    #|Op
    #|DepthProfile
    #|0
    #|SDP
    #|REGULAR
    #|1
    #|1
    #|Etch Time
    #|s
    #|0
    #|0
    #|0
    #|0
    #|1
    #|Si 2p
    #|Sample
    #|2026
    #|12
    #|13
    #|11
    #|0
    #|0
    #|9
    #|0
    #|XPS
    #|30.0
    #|Al Ka
    #|18
    #|1
    #|1
    #|1486.6
    #|100.0
    #|0.1
    #|0.1
    #|54.7
    #|0.0
    #|FAT
    #|20.0
    #|1.0
    #|4.5
    #|0.0
    #|0.1
    #|0.1
    #|0.0
    #|0.0
    #|Si
    #|2p
    #|-1
    #|Kinetic Energy
    #|eV
    #|1382.2
    #|0.5
    #|1
    #|Intensity
    #|c/s
    #|pulse counting
    #|0.1
    #|2
    #|0.0
    #|3000.0
    #|1.0
    #|1.0
    #|1.0
    #|45.0
    #|0.0
    #|1
    #|0.0
    #|0.0
    #|0.0
    #|0
    #|3
    #|150.0
    #|620.0
    #|150.0
    #|620.0
    #|180.0
    #|
  let bs = @xps.parse_vamas(vms)
  assert_eq(bs.length(), 1)
  assert_eq(bs[0].spectrum.binding_energy.length(), 3)
  assert_eq(bs[0].species, "Si")
}

///|
/// Block lines for params 1..30 of an XPS block (NORM/MAPSV layout, no experimental variables),
/// with `extra_after_16` inserted after the beam width (params 17/18 for mapping modes).
fn reg_vamas_block_head(
  id : String,
  species : String,
  extra_after_16 : Array[String],
) -> Array[String] {
  let out = [
    id, "Sample", "2026", "12", "14", "10", "0", "0", "9", "0", "XPS", "Al Ka", "1486.6",
    "100.0", "0.1", "0.1",
  ]
  for l in extra_after_16 {
    out.push(l)
  }
  for
    l in [
      "54.7", "0.0", "FAT", "20.0", "1.0", "4.5", "0.0", "0.1", "0.1", "0.0", "0.0",
      species, "1s", "-1",
    ] {
    out.push(l)
  }
  out
}

///|
fn reg_join_lines(parts : Array[Array[String]]) -> String {
  let sb = StringBuilder()
  for p in parts {
    for l in p {
      sb.write_string(l)
      sb.write_char('\n')
    }
  }
  sb.to_string()
}

///|
test "VAMAS exclusion list uses ISO 14976 numbering for params 30-39" {
  // Params 31 (abscissa) and 38 (sample tilt) are omitted from block 2.
  let header = [
    "VAMAS Surface Chemical Analysis Standard Data Transfer Format 1988 May 4", "Lab",
    "Inst", "Op", "Exp", "0", "NORM", "REGULAR", "2", "0", "-2", "31", "38", "0",
    "0", "0", "2",
  ]
  let abscissa = ["Binding Energy", "eV", "290.0", "-0.5"]
  let vars_and_signal = [
    "1", "Intensity", "c/s", "pulse counting", "0.1", "2", "0.0",
  ]
  let b1_tail = [
    "0.0", "0.0", "0.0", "0", "3", "100.0", "300.0", "100.0", "200.0", "300.0",
  ]
  let b2_tail = ["0.0", "0", "3", "10.0", "30.0", "10.0", "20.0", "30.0"]
  let text = reg_join_lines([
    header,
    reg_vamas_block_head("C 1s", "C", []),
    abscissa,
    vars_and_signal,
    b1_tail,
    reg_vamas_block_head("O 1s", "O", []),
    vars_and_signal,
    b2_tail,
  ])
  let bs = @xps.parse_vamas(text)
  assert_eq(bs.length(), 2)
  assert_eq(bs[1].species, "O")
  assert_eq(bs[1].spectrum.binding_energy, [289.0, 289.5, 290.0])
  assert_eq(bs[1].spectrum.intensity, [30.0, 20.0, 10.0])
  assert_eq(bs[0].spectrum.intensity, [300.0, 200.0, 100.0])
}

///|
test "VAMAS MAPSV blocks skip all six linescan coordinate lines" {
  let header = [
    "VAMAS Surface Chemical Analysis Standard Data Transfer Format 1988 May 4", "Lab",
    "Inst", "Op", "Exp", "0", "MAPSV", "REGULAR", "0", "0", "0", "0", "0", "1",
  ]
  let fov_and_linescan = ["500.0", "500.0", "0", "0", "100", "0", "100", "100"]
  let text = reg_join_lines([
    header,
    reg_vamas_block_head("C 1s", "C", fov_and_linescan),
    ["Binding Energy", "eV", "290.0", "-0.5"],
    ["1", "Intensity", "c/s", "pulse counting", "0.1", "2", "0.0"],
    ["0.0", "0.0", "0.0", "0", "3", "1.0", "3.0", "1.0", "2.0", "3.0"],
  ])
  let bs = @xps.parse_vamas(text)
  assert_eq(bs.length(), 1)
  assert_eq(bs[0].work_function, 4.5)
  assert_eq(bs[0].species, "C")
  assert_eq(bs[0].spectrum.intensity, [3.0, 2.0, 1.0])
}
