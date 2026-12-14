///|
/// Publication-quality Nature/ACS SVG plotters for:
/// - EIS Nyquist plot (`-Z''` vs `Z'`, 1:1 equal aspect ratio) and DRT `gamma(ln tau)`
/// - Raman spectroscopy multi-peak deconvolution (with translucent component fills & residuals)

///|
#derive(Debug)
pub struct EisPlotConfig {
  style : PlotStyle
  title : String
  equal_aspect : Bool
}

///|
pub fn EisPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  equal_aspect~ : Bool = true,
) -> EisPlotConfig {
  { style: PlotStyle::from_preset(preset), title, equal_aspect, }
}

///|
/// Renders an EIS Nyquist plot (`-Z''` vs `Z'` in Ohm) with optional model fit overlay.
pub fn render_eis_nyquist_svg(
  obs : @eis.EisSpectrum,
  calc~ : @eis.EisSpectrum? = None,
  config~ : EisPlotConfig = EisPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = obs.length()
  if n == 0 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let y_obs = obs.neg_z_im()
  let mut x_min = obs.z_re[0]
  let mut x_max = obs.z_re[0]
  let mut y_min = y_obs[0]
  let mut y_max = y_obs[0]
  for i = 0; i < n; i = i + 1 {
    if obs.z_re[i] < x_min {
      x_min = obs.z_re[i]
    }
    if obs.z_re[i] > x_max {
      x_max = obs.z_re[i]
    }
    if y_obs[i] < y_min {
      y_min = y_obs[i]
    }
    if y_obs[i] > y_max {
      y_max = y_obs[i]
    }
  }
  let x_lo = if x_min > 0.0 { 0.0 } else { x_min * 1.05 }
  let y_lo = if y_min > 0.0 { 0.0 } else { y_min * 1.05 }
  let mut x_hi = x_max * 1.12
  let mut y_hi = y_max * 1.15
  let top_m = if config.title.is_empty() { 10.0 } else { 18.0 }
  let rect : PlotRect = {
    x: 36.0,
    y: top_m,
    w: style.width_pt - 46.0,
    h: style.height_pt - top_m - 26.0,
  }
  // Enforce 1:1 physical impedance aspect ratio so semicircles look circular!
  if config.equal_aspect {
    let x_span = x_hi - x_lo
    let target_y_span = x_span * (rect.h / rect.w)
    if y_lo + target_y_span > y_hi {
      y_hi = y_lo + target_y_span
    } else {
      // Y range dominates: widen X instead so both axes keep the same Ohm/pt scale.
      x_hi = x_lo + (y_hi - y_lo) * (rect.w / rect.h)
    }
  }
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }
  draw_open_circles(
    buf,
    amap,
    obs.z_re,
    y_obs,
    style.palette.residual,
    radius=1.55,
    stroke_width=0.65,
    max_markers=140,
  )
  match calc {
    Some(c) => {
      let y_c = c.neg_z_im()
      buf.write_string(
        "<polyline points=\"\{polyline_str(amap, c.z_re, y_c)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.15\"/>\n",
      )
    }
    None => ()
  }
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_lo, x_hi, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("*{Z}' (Ω)")}</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">\{render_sci_text("-*{Z}'' (Ω)")}</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders an EIS Distribution of Relaxation Times (DRT) plot `gamma(ln tau)` vs `log10(tau / s)`.
pub fn render_eis_drt_svg(
  drt : @eis.DrtResult,
  config~ : EisPlotConfig = EisPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = drt.tau_s.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let log_tau = Array::makei(n, fn(i) { @math.log10(drt.tau_s[i]) })
  let x_min = if log_tau[0] < log_tau[n - 1] {
    log_tau[0]
  } else {
    log_tau[n - 1]
  }
  let x_max = if log_tau[0] > log_tau[n - 1] {
    log_tau[0]
  } else {
    log_tau[n - 1]
  }
  let mut y_max = 0.0
  let mut y_min = 0.0
  for g in drt.gamma {
    if g > y_max {
      y_max = g
    }
    if g < y_min {
      y_min = g
    }
  }
  let y_hi = if y_max > 1.0e-6 { y_max * 1.18 } else { 1.0 }
  let y_lo = if y_min < 0.0 { y_min * 1.1 } else { -0.04 * y_hi }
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
  // Shaded area under DRT curve
  let poly = StringBuilder()
  poly.write_string(
    "\{fmt_fixed(amap.sx(log_tau[0]), 2)},\{fmt_fixed(amap.sy(0.0), 2)} ",
  )
  for i = 0; i < n; i = i + 1 {
    poly.write_string(
      "\{fmt_fixed(amap.sx(log_tau[i]), 2)},\{fmt_fixed(amap.sy(drt.gamma[i]), 2)} ",
    )
  }
  poly.write_string(
    "\{fmt_fixed(amap.sx(log_tau[n - 1]), 2)},\{fmt_fixed(amap.sy(0.0), 2)}",
  )
  buf.write_string(
    "<polygon points=\"\{poly.to_string()}\" fill=\"\{style.palette.series_color(0)}\" fill-opacity=\"0.22\"/>\n",
  )
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, log_tau, drt.gamma)}\" fill=\"none\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"1.2\"/>\n",
  )
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("log_{10}(τ / s)")}</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">\{render_sci_text("γ(ln τ) (Ω)")}</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
#derive(Debug)
pub struct RamanPlotConfig {
  style : PlotStyle
  title : String
  show_peak_labels : Bool
  show_components : Bool
}

///|
pub fn RamanPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  show_peak_labels~ : Bool = true,
  show_components~ : Bool = true,
) -> RamanPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    show_peak_labels,
    show_components,
  }
}

///|
/// Renders a publication-quality Raman spectroscopy deconvolution plot (observed data,
/// translucent peak component fills, total fit envelope, and peak labels).
pub fn render_raman_svg(
  spec : @raman.RamanSpectrum,
  fit : @raman.RamanFitResult,
  config~ : RamanPlotConfig = RamanPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = spec.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let x_min = spec.shift_cm1[0]
  let x_max = spec.shift_cm1[n - 1]
  let mut y_min = 0.0
  let mut y_max = 1.0
  for i = 0; i < n; i = i + 1 {
    if spec.intensity[i] < y_min {
      y_min = spec.intensity[i]
    }
    if spec.intensity[i] > y_max {
      y_max = spec.intensity[i]
    }
    if fit.y_calc[i] > y_max {
      y_max = fit.y_calc[i]
    }
  }
  let y_hi = y_max * 1.22
  let y_lo = y_min - 0.05 * y_max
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

  // Translucent filled individual Raman peak components
  if config.show_components {
    for c_idx = 0; c_idx < fit.components.length(); c_idx = c_idx + 1 {
      let comp = fit.components[c_idx]
      let col = style.palette.series_color(c_idx)
      let poly = StringBuilder()
      poly.write_string(
        "\{fmt_fixed(amap.sx(spec.shift_cm1[0]), 2)},\{fmt_fixed(amap.sy(0.0), 2)} ",
      )
      for i = 0; i < n; i = i + 1 {
        poly.write_string(
          "\{fmt_fixed(amap.sx(spec.shift_cm1[i]), 2)},\{fmt_fixed(amap.sy(comp[i]), 2)} ",
        )
      }
      poly.write_string(
        "\{fmt_fixed(amap.sx(spec.shift_cm1[n - 1]), 2)},\{fmt_fixed(amap.sy(0.0), 2)}",
      )
      buf.write_string(
        "<polygon points=\"\{poly.to_string()}\" fill=\"\{col}\" fill-opacity=\"0.28\" stroke=\"\{col}\" stroke-width=\"0.7\"/>\n",
      )
    }
  }
  draw_open_circles(
    buf,
    amap,
    spec.shift_cm1,
    spec.intensity,
    style.palette.obs,
    radius=1.0,
    stroke_width=0.48,
    max_markers=200,
  )
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, spec.shift_cm1, fit.y_calc)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.15\"/>\n",
  )

  if config.show_peak_labels {
    for pk in fit.peaks {
      if pk.center >= x_min && pk.center <= x_max {
        let sx = amap.sx(pk.center)
        let sy = amap.sy(pk.amplitude) - 5.0
        buf.write_string(
          "<text class=\"ann-text\" x=\"\{fmt_fixed(sx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" text-anchor=\"middle\" font-weight=\"600\">\{xml_escape(pk.name)} (\{fmt_fixed(pk.center, 0)})</text>\n",
        )
      }
    }
  }

  let (y_div, y_exp) = choose_y_multiplier(y_hi)
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
    y_scale_divisor=y_div,
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("Raman Shift (cm^{-1})")}</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  let y_lbl = if y_exp > 0 {
    "Intensity (×10^{\{y_exp}} a.u.)"
  } else {
    "Intensity (a.u.)"
  }
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">\{render_sci_text(y_lbl)}</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}
