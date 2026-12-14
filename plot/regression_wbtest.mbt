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

///|
test "ORTEP ellipsoids enclose the requested probability (50% -> 1.5382 sigma)" {
  assert_true((ellipsoid_scale_factor(0.5) - 1.5382).abs() < 1.0e-4)
  // 3-D Gaussian: P(k = 1) = erf(1/sqrt 2) - sqrt(2/pi) e^-1/2 = 0.198748
  assert_true((ellipsoid_scale_factor(0.198748) - 1.0).abs() < 1.0e-4)
  assert_true(ellipsoid_scale_factor(0.9) > ellipsoid_scale_factor(0.5))
}

///|
test "scene parser applies element opacity and stroke-opacity" {
  let svg =
    #|<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 50">
    #|<line x1="0" y1="0" x2="10" y2="10" stroke="#FF0000" opacity="0.7"/>
    #|<rect x="0" y="0" width="5" height="5" fill="#00FF00" stroke="#0000FF" stroke-opacity="0.4" opacity="0.5"/>
    #|<polyline points="0,0 5,5 9,1" fill="none" stroke="#000000" stroke-opacity="0.25"/>
    #|<circle cx="5" cy="5" r="2" fill="#000000" opacity="0.5" fill-opacity="0.5"/>
    #|</svg>
  let scene = parse_svg_scene(svg)
  let alphas : Array[Double] = []
  for cmd in scene.cmds {
    match cmd {
      Line(_, _, _, _, c, _, _) => alphas.push(c.a)
      FillRect(_, _, _, _, c) => alphas.push(c.a)
      StrokeRect(_, _, _, _, c, _) => alphas.push(c.a)
      Path(_, _, _, Some(c), _, _) => alphas.push(c.a)
      Circle(_, _, _, Some(c), _, _) => alphas.push(c.a)
      _ => ()
    }
  }
  assert_eq(alphas, [0.7, 0.5, 0.2, 0.25, 0.25])
}

///|
test "PDF keeps exact fill and stroke alpha in separate graphics states" {
  let svg =
    #|<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 50">
    #|<rect x="0" y="0" width="5" height="5" fill="#00FF00" fill-opacity="0.6"/>
    #|<line x1="0" y1="0" x2="10" y2="10" stroke="#FF0000" stroke-opacity="0.4"/>
    #|</svg>
  let pdf = export_pdf(svg)
  let text = StringBuilder()
  for i = 0; i < pdf.length(); i = i + 1 {
    text.write_char(pdf[i].to_int().unsafe_to_char())
  }
  let s = text.to_string()
  assert_true(s.contains("/ca 0.600 /CA 1.000"))
  assert_true(s.contains("/ca 1.000 /CA 0.400"))
}

///|
test "EPS and PDF encode Latin-1 text as WinAnsi octal escapes" {
  let svg =
    #|<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 100 50">
    #|<text x="10" y="20">d (Å) · 5 µm – x</text>
    #|</svg>
  let eps = export_eps(svg)
  assert_true(eps.contains("/Helvetica-WinAnsi /Helvetica ReEncodeWinAnsi"))
  assert_true(eps.contains("(\\305) show"))
  assert_true(eps.contains("(\\267) show"))
  assert_true(eps.contains("(\\265) show"))
  assert_true(eps.contains("(\\226) show"))
  for ch in eps {
    assert_true(ch.to_int() < 0x80)
  }
  let pdf = export_pdf(svg)
  let text = StringBuilder()
  for i = 0; i < pdf.length(); i = i + 1 {
    assert_true(pdf[i].to_int() < 0x80)
    text.write_char(pdf[i].to_int().unsafe_to_char())
  }
  assert_true(text.to_string().contains("(\\305) Tj"))
}

///|
fn reg_u32_be(b : Bytes, p : Int32) -> Int32 {
  (b[p].to_int() << 24) |
  (b[p + 1].to_int() << 16) |
  (b[p + 2].to_int() << 8) |
  b[p + 3].to_int()
}

///|
fn reg_le(b : Bytes, p : Int32, n : Int32) -> Int32 {
  let mut v = 0
  for k = n - 1; k >= 0; k = k - 1 {
    v = (v << 8) | b[p + k].to_int()
  }
  v
}

///|
test "raster exports record their DPI" {
  let svg =
    #|<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 20 10">
    #|<rect x="0" y="0" width="20" height="10" fill="#FFFFFF"/>
    #|<line x1="0" y1="0" x2="20" y2="10" stroke="#000000"/>
    #|</svg>
  // 300 dpi = 11811 px/m
  let png = export_png(svg, dpi=300)
  assert_eq(reg_u32_be(png, 33), 9)
  assert_true(
    png[37] == b'p' && png[38] == b'H' && png[39] == b'Y' && png[40] == b's',
  )
  assert_eq(reg_u32_be(png, 41), 11811)
  assert_eq(reg_u32_be(png, 45), 11811)
  assert_true(png[49] == b'\x01')
  let png_img = @img.decode(png)
  assert_eq((png_img.width, png_img.height), (83, 42))
  let jpg = export_jpeg(svg, dpi=150)
  assert_true(jpg[13] == b'\x01')
  assert_eq((jpg[14].to_int() << 8) | jpg[15].to_int(), 150)
  assert_eq((jpg[16].to_int() << 8) | jpg[17].to_int(), 150)
  let bmp = export_bmp(svg, dpi=300)
  assert_eq(reg_le(bmp, 38, 4), 11811)
  assert_eq(reg_le(bmp, 42, 4), 11811)
  let tif = export_tiff(svg, dpi=600)
  assert_true(tif[0] == b'I' && tif[1] == b'I')
  let ifd = reg_le(tif, 4, 4)
  let n = reg_le(tif, ifd, 2)
  let tags : Map[Int32, (Int32, Int32)] = Map([])
  let mut prev = -1
  for k = 0; k < n; k = k + 1 {
    let p = ifd + 2 + 12 * k
    let tag = reg_le(tif, p, 2)
    assert_true(tag > prev)
    prev = tag
    tags.set(tag, (reg_le(tif, p + 2, 2), reg_le(tif, p + 8, 4)))
  }
  match tags.get(282) {
    Some((5, off)) => {
      assert_eq(reg_le(tif, off, 4), 600)
      assert_eq(reg_le(tif, off + 4, 4), 1)
    }
    _ => assert_true(false)
  }
  assert_true(tags.get(283) is Some((5, _)))
  assert_eq(tags.get(296), Some((3, 2)))
  let tif_img = @img.decode(tif)
  assert_eq((tif_img.width, tif_img.height), (167, 83))
}
