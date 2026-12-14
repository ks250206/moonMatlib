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
