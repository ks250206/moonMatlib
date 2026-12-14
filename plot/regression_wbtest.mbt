///|
test "nice ticks terminate when the step is below floating-point resolution" {
  let t = compute_nice_ticks(1.0e6, 1.0e6 + 1.2e-10)
  assert_true(t.major.length() >= 1)
}

///|
test "tick labels resolve steps below 0.001" {
  let t = compute_nice_ticks(0.0, 0.0004)
  let labels = t.major.map(fn(v) { fmt_tick(v, t.step) })
  for i = 1; i < labels.length(); i = i + 1 {
    assert_true(labels[i] != labels[i - 1])
  }
}

///|
test "default text color does not override explicit fill attributes" {
  let buf = StringBuilder()
  let style = PlotStyle::from_preset(NatureSingle)
  svg_begin(buf, style)
  let css = buf.to_string()
  assert_true(css.contains("text:not([fill]) { fill: \{style.palette.text}; }"))
  assert_true(!css.contains("font-family: \{style.font_family}; fill"))
}

///|
test "PDF/EPS Symbol font covers common Greek letters" {
  for ch in ['β', 'γ', 'ε', 'μ', 'τ', 'Δ', 'Ω', 'λ', 'σ'] {
    assert_true(symbol_font_code(ch) is Some(_))
  }
}

///|
test "fill_rect covers exactly the requested pixels" {
  let c = RasterCanvas::new(40, 40)
  c.fill_rect(5.0, 5.0, 10.0, 10.0, { r: 0, g: 0, b: 0, a: 1.0, })
  let mut painted = 0
  for i = 0; i < 40 * 40; i = i + 1 {
    if c.buf[i * 3] != b'\xFF' {
      painted += 1
    }
  }
  assert_eq(painted, 100)
}
