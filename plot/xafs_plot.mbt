///|
/// Publication-quality Nature/ACS SVG plotters for Athena/Artemis XAFS:
/// - Normalized XANES/XAFS `mu(E)` with `E0` marker
/// - EXAFS `k^w * chi(k)` (observed vs. fit + FT window)
/// - EXAFS R-space `|chi(R)|` magnitude & real part (observed vs. fit + R-factor badge)

///|
#derive(Debug)
pub struct XafsPlotConfig {
  style : PlotStyle
  title : String
  k_weight : Double
  show_window : Bool
  show_real_part : Bool
}

///|
pub fn XafsPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  k_weight~ : Double = 2.0,
  show_window~ : Bool = true,
  show_real_part~ : Bool = true,
) -> XafsPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    k_weight,
    show_window,
    show_real_part,
  }
}

///|
fn polyline_str(
  amap : AxisMap,
  xs : Array[Double],
  ys : Array[Double],
) -> String {
  let pb = StringBuilder()
  let n = if xs.length() < ys.length() { xs.length() } else { ys.length() }
  for i = 0; i < n; i = i + 1 {
    if i > 0 {
      pb.write_char(' ')
    }
    pb.write_string(
      "\{fmt_fixed(amap.sx(xs[i]), 2)},\{fmt_fixed(amap.sy(ys[i]), 2)}",
    )
  }
  pb.to_string()
}

///|
/// Renders normalized XAFS / XANES `mu(E)` SVG with edge energy `E0` indicator.
pub fn render_xafs_norm_svg(
  norm : @xafs.NormalizedXafs,
  config~ : XafsPlotConfig = XafsPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = norm.energy.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let x_min = norm.energy[0]
  let x_max = norm.energy[n - 1]
  let mut y_min = norm.flat[0]
  let mut y_max = norm.flat[0]
  for y in norm.flat {
    if y < y_min {
      y_min = y
    }
    if y > y_max {
      y_max = y
    }
  }
  let y_span = if y_max - y_min > 1.0e-6 { y_max - y_min } else { 1.0 }
  let y_lo = y_min - 0.1 * y_span
  let y_hi = y_max + 0.15 * y_span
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
  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }
  // E0 marker line
  if norm.e0 >= x_min && norm.e0 <= x_max {
    let sx = fmt_fixed(amap.sx(norm.e0), 2)
    buf.write_string(
      "<line x1=\"\{sx}\" y1=\"\{fmt_fixed(rect.y, 2)}\" x2=\"\{sx}\" y2=\"\{fmt_fixed(rect.y + rect.h, 2)}\" stroke=\"\{style.palette.muted}\" stroke-width=\"0.6\" stroke-dasharray=\"2.5,2\"/>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(amap.sx(norm.e0) + 2.5, 2)}\" y=\"\{fmt_fixed(rect.y + 10.0, 2)}\" fill=\"\{style.palette.muted}\">\{render_sci_text("*{E}_{0} = \{fmt_fixed(norm.e0, 1)} eV")}</text>\n",
    )
  }
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, norm.energy, norm.flat)}\" fill=\"none\" stroke=\"\{style.palette.residual}\" stroke-width=\"\{fmt_fixed(style.data_stroke_pt, 2)}\"/>\n",
  )
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">Energy (eV)</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">Normalized μ(E)</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders EXAFS `k^w * chi(k)` (observed vs. Artemis fit) with optional FT window overlay.
pub fn render_exafs_k_svg(
  fit : @xafs.ExafsFitResult,
  config~ : XafsPlotConfig = XafsPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = fit.k.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let kw = config.k_weight
  let y_obs = Array::makei(n, fn(i) { @math.pow(fit.k[i], kw) * fit.chi_obs[i] })
  let y_calc = Array::makei(n, fn(i) {
    @math.pow(fit.k[i], kw) * fit.chi_calc[i]
  })
  let x_min = fit.k[0]
  let x_max = fit.k[n - 1]
  let mut y_min = 0.0
  let mut y_max = 0.0
  for i = 0; i < n; i = i + 1 {
    if y_obs[i] < y_min {
      y_min = y_obs[i]
    }
    if y_obs[i] > y_max {
      y_max = y_obs[i]
    }
    if y_calc[i] < y_min {
      y_min = y_calc[i]
    }
    if y_calc[i] > y_max {
      y_max = y_calc[i]
    }
  }
  let amp = if y_max.abs() > y_min.abs() { y_max.abs() } else { y_min.abs() }
  let pad = if amp > 1.0e-6 { 1.25 * amp } else { 1.0 }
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
    y_min: -pad,
    y_max: pad,
    invert_x: false,
  }
  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }
  let y0_s = fmt_fixed(amap.sy(0.0), 2)
  buf.write_string(
    "<line x1=\"\{fmt_fixed(rect.x, 2)}\" y1=\"\{y0_s}\" x2=\"\{fmt_fixed(rect.x + rect.w, 2)}\" y2=\"\{y0_s}\" stroke=\"#CBD5E1\" stroke-width=\"0.55\" stroke-dasharray=\"2,2\"/>\n",
  )
  if config.show_window && fit.ft_obs.k_window.length() == n {
    let wy = Array::makei(n, fn(i) { fit.ft_obs.k_window[i] * amp * 0.95 })
    buf.write_string(
      "<polyline points=\"\{polyline_str(amap, fit.k, wy)}\" fill=\"none\" stroke=\"#94A3B8\" stroke-width=\"0.65\" stroke-dasharray=\"3,2\"/>\n",
    )
  }
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, fit.k, y_obs)}\" fill=\"none\" stroke=\"\{style.palette.residual}\" stroke-width=\"1.05\"/>\n",
  )
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, fit.k, y_calc)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"0.95\" stroke-dasharray=\"3,1.5\"/>\n",
  )
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=6, minor_subdivisions=2),
    compute_nice_ticks(-pad, pad, target_count=5, minor_subdivisions=2),
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("*{k} (Å^{-1})")}</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">\{render_sci_text("*{k}^{\{fmt_fixed(kw, 0)}} χ(*{k}) (Å^{-\{fmt_fixed(kw, 0)}})")}</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders EXAFS R-space `|chi(R)|` magnitude (observed vs. fit) and optional real part.
pub fn render_exafs_r_svg(
  fit : @xafs.ExafsFitResult,
  config~ : XafsPlotConfig = XafsPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let ft_o = fit.ft_obs
  let ft_c = fit.ft_calc
  let n = ft_o.r.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let x_min = ft_o.r[0]
  let x_max = ft_o.r[n - 1]
  let mut y_max = 0.0
  let mut y_min = 0.0
  for i = 0; i < n; i = i + 1 {
    if ft_o.chir_mag[i] > y_max {
      y_max = ft_o.chir_mag[i]
    }
    if ft_c.chir_mag[i] > y_max {
      y_max = ft_c.chir_mag[i]
    }
    if config.show_real_part {
      if ft_o.chir_re[i] < y_min {
        y_min = ft_o.chir_re[i]
      }
    }
  }
  let y_hi = if y_max > 1.0e-6 { y_max * 1.18 } else { 1.0 }
  let y_lo = if config.show_real_part { y_min * 1.15 } else { -0.05 * y_hi }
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
  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }
  if y_lo < 0.0 {
    let y0_s = fmt_fixed(amap.sy(0.0), 2)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(rect.x, 2)}\" y1=\"\{y0_s}\" x2=\"\{fmt_fixed(rect.x + rect.w, 2)}\" y2=\"\{y0_s}\" stroke=\"#CBD5E1\" stroke-width=\"0.55\" stroke-dasharray=\"2,2\"/>\n",
    )
  }
  if config.show_real_part {
    buf.write_string(
      "<polyline points=\"\{polyline_str(amap, ft_o.r, ft_o.chir_re)}\" fill=\"none\" stroke=\"#94A3B8\" stroke-width=\"0.65\"/>\n",
    )
  }
  draw_open_circles(
    buf,
    amap,
    ft_o.r,
    ft_o.chir_mag,
    style.palette.obs,
    radius=1.0,
    stroke_width=0.5,
    max_markers=140,
  )
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, ft_c.r, ft_c.chir_mag)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.15\"/>\n",
  )
  // R-factor badge
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(rect.x + rect.w - 4.0, 2)}\" y=\"\{fmt_fixed(rect.y + 10.5, 2)}\" text-anchor=\"end\">\{render_sci_text("*{R}-factor = \{fmt_fixed(fit.r_factor, 5)}")}</text>\n",
  )
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=6, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("*{R} + Δ*{R} (Å)")}</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">\{render_sci_text("|χ(*{R})| (Å^{-3})")}</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}
