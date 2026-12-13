///|
/// Publication-quality SVG plotters for:
/// - X-ray Total Scattering Pair Distribution Function `G(r)`
/// - Williamson-Hall crystallite size & microstrain regression plots
/// - Le Bail structureless whole-pattern decomposition plots

///|
/// Optional vertical bond-length marker on a PDF `G(r)` plot.
#derive(Debug)
pub struct PdfBondMarker {
  r_angstrom : Double
  label : String
}

///|
pub fn PdfBondMarker::new(r_angstrom : Double, label : String) -> PdfBondMarker {
  { r_angstrom, label, }
}

///|
/// Configuration for Pair Distribution Function `G(r)` plotting.
#derive(Debug)
pub struct PdfPlotConfig {
  style : PlotStyle
  title : String
  q_max_label : String
  bond_markers : Array[PdfBondMarker]
}

///|
pub fn PdfPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  q_max_label~ : String = "",
  bond_markers~ : Array[PdfBondMarker] = [],
) -> PdfPlotConfig {
  { style: PlotStyle::from_preset(preset), title, q_max_label, bond_markers, }
}

///|
/// Renders a publication-quality X-ray Pair Distribution Function `G(r)` SVG.
pub fn render_pdf_svg(
  pdf : @xrd.PdfPattern,
  config~ : PdfPlotConfig = PdfPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)

  let n = pdf.r.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let x_min = pdf.r[0]
  let x_max = pdf.r[n - 1]
  let mut y_min = pdf.g_of_r[0]
  let mut y_max = pdf.g_of_r[0]
  for y in pdf.g_of_r {
    if y < y_min {
      y_min = y
    }
    if y > y_max {
      y_max = y
    }
  }
  let y_span = if y_max - y_min > 1.0e-6 { y_max - y_min } else { 1.0 }
  let y_lo = y_min - 0.12 * y_span
  let y_hi = y_max + 0.16 * y_span

  let top_m = if config.title.is_empty() { 10.0 } else { 18.0 }
  let rect : PlotRect = {
    x: 36.0,
    y: top_m,
    w: style.width_pt - 46.0,
    h: style.height_pt - top_m - 26.0,
  }
  let amap : AxisMap = {
    rect,
    x_min,
    x_max,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  let x_ticks = compute_nice_ticks(
    x_min,
    x_max,
    target_count=6,
    minor_subdivisions=2,
  )
  let y_ticks = compute_nice_ticks(
    y_lo,
    y_hi,
    target_count=5,
    minor_subdivisions=2,
  )

  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(12.0, 2)}\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  // Zero reference line
  if y_lo < 0.0 && y_hi > 0.0 {
    let y0_s = fmt_fixed(amap.sy(0.0), 2)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(rect.x, 2)}\" y1=\"\{y0_s}\" x2=\"\{fmt_fixed(rect.x + rect.w, 2)}\" y2=\"\{y0_s}\" stroke=\"#CBD5E1\" stroke-width=\"0.60\" stroke-dasharray=\"2.5,2.0\"/>\n",
    )
  }

  // Optional bond-length markers
  for mk in config.bond_markers {
    if mk.r_angstrom >= x_min && mk.r_angstrom <= x_max {
      let sx = fmt_fixed(amap.sx(mk.r_angstrom), 2)
      buf.write_string(
        "<line x1=\"\{sx}\" y1=\"\{fmt_fixed(rect.y + 4.0, 2)}\" x2=\"\{sx}\" y2=\"\{fmt_fixed(rect.y + rect.h, 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"0.55\" stroke-dasharray=\"2,2\" opacity=\"0.7\"/>\n",
      )
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(amap.sx(mk.r_angstrom) + 2.0, 2)}\" y=\"\{fmt_fixed(rect.y + 11.0, 2)}\" fill=\"\{style.palette.calc}\">\{render_sci_text(mk.label)}</text>\n",
      )
    }
  }

  // G(r) polyline
  let pb = StringBuilder()
  for i = 0; i < n; i = i + 1 {
    if i > 0 {
      pb.write_char(' ')
    }
    pb.write_string(
      "\{fmt_fixed(amap.sx(pdf.r[i]), 2)},\{fmt_fixed(amap.sy(pdf.g_of_r[i]), 2)}",
    )
  }
  buf.write_string(
    "<polyline points=\"\{pb.to_string()}\" fill=\"none\" stroke=\"\{style.palette.residual}\" stroke-width=\"\{fmt_fixed(style.data_stroke_pt, 2)}\" stroke-linejoin=\"round\"/>\n",
  )

  draw_frame_and_ticks(buf, amap, style, x_ticks, y_ticks)

  // Axis labels
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("*{r} (Å)")}</text>\n",
  )
  let yl_x = 11.0
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(yl_x, 2)}\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 \{fmt_fixed(yl_x, 2)} \{fmt_fixed(yl_y, 2)})\">\{render_sci_text("*{G}(*{r}) (Å^{-2})")}</text>\n",
  )

  if !config.q_max_label.is_empty() {
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(rect.x + rect.w - 4.0, 2)}\" y=\"\{fmt_fixed(rect.y + 11.0, 2)}\" text-anchor=\"end\" fill=\"\{style.palette.muted}\">\{render_sci_text(config.q_max_label)}</text>\n",
    )
  }

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Configuration for Williamson-Hall linear regression plotting.
#derive(Debug)
pub struct WilliamsonHallPlotConfig {
  style : PlotStyle
  title : String
  show_hkl_labels : Bool
  show_stats_box : Bool
}

///|
pub fn WilliamsonHallPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  show_hkl_labels~ : Bool = true,
  show_stats_box~ : Bool = true,
) -> WilliamsonHallPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    show_hkl_labels,
    show_stats_box,
  }
}

///|
/// Renders a publication-quality Williamson-Hall plot (`beta * cos(theta)` vs `4 * sin(theta)`).
pub fn render_williamson_hall_svg(
  wh : @xrd.WilliamsonHallResult,
  config~ : WilliamsonHallPlotConfig = WilliamsonHallPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)

  let n = wh.points.length()
  if n == 0 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut x_min = wh.points[0].x_4sin_theta
  let mut x_max = x_min
  let mut y_min = wh.points[0].y_beta_cos_theta * 1000.0
  let mut y_max = y_min
  for i = 0; i < n; i = i + 1 {
    let x = wh.points[i].x_4sin_theta
    let y = wh.points[i].y_beta_cos_theta * 1000.0
    let fy = wh.fit_y[i] * 1000.0
    if x < x_min {
      x_min = x
    }
    if x > x_max {
      x_max = x
    }
    if y < y_min {
      y_min = y
    }
    if y > y_max {
      y_max = y
    }
    if fy < y_min {
      y_min = fy
    }
    if fy > y_max {
      y_max = fy
    }
  }
  let x_pad = 0.12 * (if x_max - x_min > 1.0e-6 { x_max - x_min } else { 1.0 })
  let y_pad = 0.22 * (if y_max - y_min > 1.0e-6 { y_max - y_min } else { 1.0 })
  let x_lo = if x_min - x_pad > 0.0 { x_min - x_pad } else { 0.0 }
  let x_hi = x_max + x_pad
  let y_lo = if y_min - y_pad > 0.0 { y_min - y_pad } else { 0.0 }
  let y_hi = y_max + y_pad

  let top_m = if config.title.is_empty() { 10.0 } else { 18.0 }
  let rect : PlotRect = {
    x: 38.0,
    y: top_m,
    w: style.width_pt - 48.0,
    h: style.height_pt - top_m - 26.0,
  }
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  let x_ticks = compute_nice_ticks(
    x_lo,
    x_hi,
    target_count=5,
    minor_subdivisions=2,
  )
  let y_ticks = compute_nice_ticks(
    y_lo,
    y_hi,
    target_count=5,
    minor_subdivisions=2,
  )

  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(12.0, 2)}\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  // Linear regression line spanning [x_lo + 0.04*(x_hi-x_lo), x_hi - 0.04*(x_hi-x_lo)]
  let rx1 = x_lo + 0.04 * (x_hi - x_lo)
  let rx2 = x_hi - 0.04 * (x_hi - x_lo)
  let ry1 = (wh.intercept + wh.slope * rx1) * 1000.0
  let ry2 = (wh.intercept + wh.slope * rx2) * 1000.0
  buf.write_string(
    "<line x1=\"\{fmt_fixed(amap.sx(rx1), 2)}\" y1=\"\{fmt_fixed(amap.sy(ry1), 2)}\" x2=\"\{fmt_fixed(amap.sx(rx2), 2)}\" y2=\"\{fmt_fixed(amap.sy(ry2), 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.15\"/>\n",
  )

  // Scatter points & optional (hkl) labels
  for p in wh.points {
    let sx = amap.sx(p.x_4sin_theta)
    let sy = amap.sy(p.y_beta_cos_theta * 1000.0)
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(sx, 2)}\" cy=\"\{fmt_fixed(sy, 2)}\" r=\"2.4\" fill=\"\{style.palette.residual}\" stroke=\"#FFFFFF\" stroke-width=\"0.5\"/>\n",
    )
    if config.show_hkl_labels && !p.hkl_label.is_empty() {
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(sx, 2)}\" y=\"\{fmt_fixed(sy - 4.2, 2)}\" text-anchor=\"middle\">\{xml_escape(p.hkl_label)}</text>\n",
      )
    }
  }

  // Stats inset box (top-left)
  if config.show_stats_box {
    let bx = rect.x + 6.0
    let by = rect.y + 6.0
    buf.write_string(
      "<rect x=\"\{fmt_fixed(bx, 2)}\" y=\"\{fmt_fixed(by, 2)}\" width=\"74\" height=\"30\" rx=\"2\" fill=\"#FFFFFF\" fill-opacity=\"0.92\" stroke=\"#CBD5E1\" stroke-width=\"0.55\"/>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(bx + 4.0, 2)}\" y=\"\{fmt_fixed(by + 9.5, 2)}\">\{render_sci_text("*{D} = \{fmt_fixed(wh.crystallite_size_nm, 1)} nm")}</text>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(bx + 4.0, 2)}\" y=\"\{fmt_fixed(by + 18.5, 2)}\">\{render_sci_text("ε = \{fmt_fixed(wh.microstrain_pct, 3)}%")}</text>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(bx + 4.0, 2)}\" y=\"\{fmt_fixed(by + 27.0, 2)}\">\{render_sci_text("*{R}^{2} = \{fmt_fixed(wh.r_squared, 4)}")}</text>\n",
    )
  }

  draw_frame_and_ticks(buf, amap, style, x_ticks, y_ticks)

  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("4 sin θ")}</text>\n",
  )
  let yl_x = 11.0
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(yl_x, 2)}\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 \{fmt_fixed(yl_x, 2)} \{fmt_fixed(yl_y, 2)})\">\{render_sci_text("β cos θ (×10^{-3} rad)")}</text>\n",
  )

  buf.write_string("</svg>\n")
  buf.to_string()
}
