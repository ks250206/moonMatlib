///|
/// Publication-quality XPS spectral deconvolution SVG plotter:
/// - Conventional inverted binding-energy x-axis (high BE left -> low BE right)
/// - Translucent peak component fills anchored directly to the Shirley/Tougaard baseline
/// - Open-circle experimental data, envelope curve, background line, peak annotations, and residual panel

///|
/// Configuration for XPS deconvolution SVG plots.
#derive(Debug)
pub struct XpsPlotConfig {
  preset : JournalPreset
  palette : Palette?
  /// Region title displayed in the upper corner (e.g. `"C 1s"`, `"Ti 2p"`, `"Au 4f"`).
  title : String
  x_label : String
  y_label : String
  /// Standard XPS convention: `true` puts higher binding energy on the left.
  invert_x : Bool
  show_peak_labels : Bool
  show_legend : Bool
  show_area_percent : Bool
  show_stats : Bool
  max_obs_markers : Int32
}

///|
pub fn XpsPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  palette~ : Palette? = None,
  title~ : String = "",
  x_label~ : String = "Binding Energy (eV)",
  y_label~ : String = "Intensity",
  invert_x~ : Bool = true,
  show_peak_labels~ : Bool = true,
  show_legend~ : Bool = true,
  show_area_percent~ : Bool = true,
  show_stats~ : Bool = true,
  max_obs_markers~ : Int32 = 220,
) -> XpsPlotConfig {
  {
    preset,
    palette,
    title,
    x_label,
    y_label,
    invert_x,
    show_peak_labels,
    show_legend,
    show_area_percent,
    show_stats,
    max_obs_markers,
  }
}

///|
fn render_xps_into(
  buf : StringBuilder,
  style : PlotStyle,
  spectrum : @xps.XpsSpectrum,
  fit : @xps.XpsFitResult,
  cfg : XpsPlotConfig,
  clip_id : String,
) -> Unit {
  let be = spectrum.binding_energy
  let y_obs = spectrum.intensity
  let n = be.length()
  if n < 2 {
    return
  }
  let pal = style.palette
  let x_lo = be[0]
  let x_hi = be[n - 1]

  let mut y_min = y_obs[0]
  let mut y_max = y_obs[0]
  let mut res_abs_max = 0.0
  for i = 0; i < n; i = i + 1 {
    let o = y_obs[i]
    let c = fit.y_calc[i]
    let b = fit.background.baseline[i]
    if o < y_min {
      y_min = o
    }
    if c < y_min {
      y_min = c
    }
    if b < y_min {
      y_min = b
    }
    if o > y_max {
      y_max = o
    }
    if c > y_max {
      y_max = c
    }
    let ar = fit.residuals[i].abs()
    if ar > res_abs_max {
      res_abs_max = ar
    }
  }
  let y_span = if y_max > y_min { y_max - y_min } else { 1.0 }
  let y_bot_val = y_min - y_span * 0.05
  let y_top_val = y_max + y_span * 0.25
  let min_res = y_span * 0.04
  let res_lim = if res_abs_max * 1.4 > min_res {
    res_abs_max * 1.4
  } else {
    min_res
  }

  let pad_left = style.tick_font_pt * 4.2 + 8.0
  let pad_right = 9.0
  let pad_top = 8.0
  let pad_bot = style.tick_font_pt + style.label_font_pt + 12.0
  let plot_w = style.width_pt - pad_left - pad_right
  let total_h = style.height_pt - pad_top - pad_bot
  let res_h = total_h * 0.22
  let main_h = total_h - res_h

  let main_rect : PlotRect = { x: pad_left, y: pad_top, w: plot_w, h: main_h, }
  let res_rect : PlotRect = {
    x: pad_left,
    y: pad_top + main_h,
    w: plot_w,
    h: res_h,
  }
  let main_map : AxisMap = {
    rect: main_rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: y_bot_val,
    y_max: y_top_val,
    invert_x: cfg.invert_x,
  }
  let res_map : AxisMap = {
    rect: res_rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: -res_lim,
    y_max: res_lim,
    invert_x: cfg.invert_x,
  }

  let (y_div, y_exp) = choose_y_multiplier(y_top_val)
  let x_ticks = compute_nice_ticks(
    x_lo,
    x_hi,
    target_count=6,
    minor_subdivisions=4,
  )
  let y_ticks = compute_nice_ticks(
    y_min,
    y_max * 1.02,
    target_count=5,
    minor_subdivisions=2,
  )
  let res_ticks = compute_nice_ticks(
    -res_lim * 0.85,
    res_lim * 0.85,
    target_count=3,
    minor_subdivisions=0,
  )

  buf.write_string("<defs>\n")
  buf.write_string(
    "  <clipPath id=\"\{clip_id}_main\"><rect x=\"\{fmt_fixed(main_rect.x, 2)}\" y=\"\{fmt_fixed(main_rect.y, 2)}\" width=\"\{fmt_fixed(main_rect.w, 2)}\" height=\"\{fmt_fixed(main_rect.h, 2)}\"/></clipPath>\n",
  )
  buf.write_string(
    "  <clipPath id=\"\{clip_id}_res\"><rect x=\"\{fmt_fixed(res_rect.x, 2)}\" y=\"\{fmt_fixed(res_rect.y, 2)}\" width=\"\{fmt_fixed(res_rect.w, 2)}\" height=\"\{fmt_fixed(res_rect.h, 2)}\"/></clipPath>\n",
  )
  buf.write_string("</defs>\n")

  // Main panel curves (clipped)
  buf.write_string("<g clip-path=\"url(#\{clip_id}_main)\">\n")
  let base = fit.background.baseline
  // 1. Deconvolved peak component bands anchored to the Shirley/Tougaard baseline
  for k = 0; k < fit.peaks.length(); k = k + 1 {
    let pk = fit.peaks[k]
    let col = pal.series_color(k)
    let y_comp = Array::makei(n, fn(i) { base[i] + pk.curve[i] })
    let band = build_band_path(main_map, be, y_comp, base)
    buf.write_string(
      "  <path d=\"\{band}\" fill=\"\{col}\" fill-opacity=\"0.24\" stroke=\"none\"/>\n",
    )
    let outline = build_polyline_path(main_map, be, y_comp)
    buf.write_string(
      "  <path d=\"\{outline}\" fill=\"none\" stroke=\"\{col}\" stroke-width=\"0.9\" stroke-linejoin=\"round\"/>\n",
    )
  }
  // 2. Background baseline
  let bg_path = build_polyline_path(main_map, be, base)
  buf.write_string(
    "  <path d=\"\{bg_path}\" fill=\"none\" stroke=\"\{pal.baseline}\" stroke-width=\"0.8\" stroke-dasharray=\"3.2,2.0\"/>\n",
  )
  // 3. Experimental data markers
  draw_open_circles(
    buf,
    main_map,
    be,
    y_obs,
    pal.obs,
    radius=1.1,
    stroke_width=0.52,
    max_markers=cfg.max_obs_markers,
  )
  // 4. Total fitted envelope
  let env_path = build_polyline_path(main_map, be, fit.y_calc)
  buf.write_string(
    "  <path d=\"\{env_path}\" fill=\"none\" stroke=\"\{pal.calc}\" stroke-width=\"\{fmt_fixed(style.data_stroke_pt * 1.1, 2)}\" stroke-linejoin=\"round\"/>\n",
  )

  // Choose legend side automatically: place legend on the side (left vs right) with lower peak height!
  let x_mid = 0.5 * (x_lo + x_hi)
  let mut left_max_y = y_min
  let mut right_max_y = y_min
  for i = 0; i < n; i = i + 1 {
    let sx = main_map.sx(be[i])
    let is_left_half = sx < main_rect.x + 0.5 * main_rect.w
    if is_left_half {
      if fit.y_calc[i] > left_max_y {
        left_max_y = fit.y_calc[i]
      }
    } else if fit.y_calc[i] > right_max_y {
      right_max_y = fit.y_calc[i]
    }
  }
  ignore(x_mid)
  let legend_on_left = left_max_y < right_max_y

  // Peak apex chemical-state annotations (collision-avoided & avoiding legend box)
  if cfg.show_peak_labels {
    let placed_x : Array[Double] = []
    let placed_y : Array[Double] = []
    for k = 0; k < fit.peaks.length(); k = k + 1 {
      let pk = fit.peaks[k]
      let sx = main_map.sx(pk.center_be)
      let mut apex_y = base[0]
      let mut best_dist = 1.0e9
      for i = 0; i < n; i = i + 1 {
        let d = (be[i] - pk.center_be).abs()
        if d < best_dist {
          best_dist = d
          apex_y = base[i] + pk.curve[i]
        }
      }
      let mut sy = main_map.sy(apex_y) - 4.0
      if sy < main_rect.y + style.annotation_font_pt + 2.5 {
        sy = main_rect.y + style.annotation_font_pt + 2.5
      }
      for p = 0; p < placed_x.length(); p = p + 1 {
        if (sx - placed_x[p]).abs() < 22.0 &&
          (sy - placed_y[p]).abs() < style.annotation_font_pt + 3.0 {
          sy -= style.annotation_font_pt + 2.5
        }
      }
      placed_x.push(sx)
      placed_y.push(sy)
      let col = pal.series_color(k)
      buf.write_string(
        "  <text class=\"ann-text\" x=\"\{fmt_fixed(sx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" text-anchor=\"middle\" style=\"fill:\{col}; font-weight:600; paint-order:stroke; stroke:#FFFFFF; stroke-width:2.2px;\">\{render_sci_text(pk.name)}</text>\n",
      )
    }
  }
  buf.write_string("</g>\n")

  // Residual panel (clipped)
  buf.write_string("<g clip-path=\"url(#\{clip_id}_res)\">\n")
  let y_zero = fmt_fixed(res_map.sy(0.0), 2)
  buf.write_string(
    "  <line x1=\"\{fmt_fixed(res_rect.x, 2)}\" y1=\"\{y_zero}\" x2=\"\{fmt_fixed(res_rect.x + res_rect.w, 2)}\" y2=\"\{y_zero}\" stroke=\"#B0B5BA\" stroke-width=\"0.55\" stroke-dasharray=\"2.0,2.0\"/>\n",
  )
  let res_path = build_polyline_path(res_map, be, fit.residuals)
  buf.write_string(
    "  <path d=\"\{res_path}\" fill=\"none\" stroke=\"\{pal.residual}\" stroke-width=\"0.78\" stroke-linejoin=\"round\"/>\n",
  )
  buf.write_string("</g>\n")
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(res_rect.x + 4.0, 2)}\" y=\"\{fmt_fixed(res_rect.y + style.annotation_font_pt + 2.2, 2)}\" style=\"fill:\{pal.residual};\">Residual</text>\n",
  )

  // Frames and inward ticks
  draw_frame_and_ticks(
    buf,
    main_map,
    style,
    x_ticks,
    y_ticks,
    show_x_labels=false,
    show_y_labels=true,
    show_top_ticks=true,
    show_right_ticks=true,
    y_scale_divisor=y_div,
  )
  draw_frame_and_ticks(
    buf,
    res_map,
    style,
    x_ticks,
    res_ticks,
    show_x_labels=true,
    show_y_labels=false,
    show_top_ticks=false,
    show_right_ticks=false,
  )

  // Axis labels
  let x_lbl_x = fmt_fixed(res_rect.x + 0.5 * res_rect.w, 2)
  let x_lbl_y = fmt_fixed(style.height_pt - 3.0, 2)
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{x_lbl_x}\" y=\"\{x_lbl_y}\" text-anchor=\"middle\">\{xml_escape(cfg.x_label)}</text>\n",
  )
  let y_lbl_x = fmt_fixed(style.label_font_pt + 2.5, 2)
  let y_lbl_y = fmt_fixed(main_rect.y + 0.5 * main_rect.h, 2)
  let y_label_xml = if y_exp > 0 {
    "\{xml_escape(cfg.y_label)} (&#215;10<tspan dy=\"-2.0\" font-size=\"72%\">\{y_exp}</tspan><tspan dy=\"2.0\"> cps)</tspan>"
  } else {
    "\{xml_escape(cfg.y_label)} (cps)"
  }
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{y_lbl_x}\" y=\"\{y_lbl_y}\" text-anchor=\"middle\" transform=\"rotate(-90 \{y_lbl_x} \{y_lbl_y})\">\{y_label_xml}</text>\n",
  )

  // Title + stats + component legend placed on the open side (auto-avoiding main peak!)
  let mut total_area = 0.0
  for pk in fit.peaks {
    total_area += pk.area
  }
  let lh = style.legend_font_pt + 2.2
  if legend_on_left {
    let lx = main_rect.x + 5.5
    let mut ly = main_rect.y + style.title_font_pt + 4.5
    if !cfg.title.is_empty() {
      buf.write_string(
        "<text class=\"plot-title\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\">\{render_sci_text(cfg.title)}</text>\n",
      )
      ly += style.annotation_font_pt + 3.0
    }
    if cfg.show_stats {
      let r2_s = fmt_fixed(fit.r_squared, 4)
      let bg_name = match fit.background.kind {
        @xps.Shirley => "Shirley"
        @xps.Tougaard => "Tougaard"
        @xps.Linear => "Linear"
        @xps.None => "None"
      }
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" style=\"fill:\{pal.muted};\"><tspan font-style=\"italic\">R</tspan><tspan dy=\"-1.6\" font-size=\"72%\">2</tspan><tspan dy=\"1.6\"> = \{r2_s} (\{bg_name})</tspan></text>\n",
      )
      ly += lh + 1.2
    }
    if cfg.show_legend {
      for k = 0; k < fit.peaks.length(); k = k + 1 {
        let pk = fit.peaks[k]
        let col = pal.series_color(k)
        let be_s = fmt_fixed(pk.center_be, 1)
        let lbl = if cfg.show_area_percent && total_area > 0.0 {
          let pct = fmt_fixed(100.0 * pk.area / total_area, 1)
          "\{pk.name} (\{be_s} eV, \{pct}%)"
        } else {
          "\{pk.name} (\{be_s} eV)"
        }
        buf.write_string(
          "<rect x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly - 4.6, 2)}\" width=\"5.6\" height=\"4.6\" rx=\"0.6\" fill=\"\{col}\" fill-opacity=\"0.35\" stroke=\"\{col}\" stroke-width=\"0.7\"/>\n",
        )
        buf.write_string(
          "<text class=\"legend-text\" x=\"\{fmt_fixed(lx + 8.0, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"start\">\{render_sci_text(lbl)}</text>\n",
        )
        ly += lh
      }
    }
  } else {
    let lx = main_rect.x + 5.5
    let mut ly = main_rect.y + style.title_font_pt + 4.5
    if !cfg.title.is_empty() {
      buf.write_string(
        "<text class=\"plot-title\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\">\{render_sci_text(cfg.title)}</text>\n",
      )
      ly += style.annotation_font_pt + 3.0
    }
    if cfg.show_stats {
      let r2_s = fmt_fixed(fit.r_squared, 4)
      let bg_name = match fit.background.kind {
        @xps.Shirley => "Shirley"
        @xps.Tougaard => "Tougaard"
        @xps.Linear => "Linear"
        @xps.None => "None"
      }
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" style=\"fill:\{pal.muted};\"><tspan font-style=\"italic\">R</tspan><tspan dy=\"-1.6\" font-size=\"72%\">2</tspan><tspan dy=\"1.6\"> = \{r2_s} (\{bg_name})</tspan></text>\n",
      )
    }
    if cfg.show_legend {
      let rx = main_rect.x + main_rect.w - 5.0
      let mut ry = main_rect.y + style.legend_font_pt + 4.0
      for k = 0; k < fit.peaks.length(); k = k + 1 {
        let pk = fit.peaks[k]
        let col = pal.series_color(k)
        let be_s = fmt_fixed(pk.center_be, 1)
        let lbl = if cfg.show_area_percent && total_area > 0.0 {
          let pct = fmt_fixed(100.0 * pk.area / total_area, 1)
          "\{pk.name} (\{be_s} eV, \{pct}%)"
        } else {
          "\{pk.name} (\{be_s} eV)"
        }
        buf.write_string(
          "<text class=\"legend-text\" x=\"\{fmt_fixed(rx - 8.5, 2)}\" y=\"\{fmt_fixed(ry, 2)}\" text-anchor=\"end\">\{render_sci_text(lbl)}</text>\n",
        )
        buf.write_string(
          "<rect x=\"\{fmt_fixed(rx - 6.0, 2)}\" y=\"\{fmt_fixed(ry - 4.6, 2)}\" width=\"5.6\" height=\"4.6\" rx=\"0.6\" fill=\"\{col}\" fill-opacity=\"0.35\" stroke=\"\{col}\" stroke-width=\"0.7\"/>\n",
        )
        ry += lh
      }
    }
  }
}

///|
/// Generates a publication-quality XPS deconvolution SVG.
pub fn plot_xps_svg(
  spectrum : @xps.XpsSpectrum,
  fit : @xps.XpsFitResult,
  config~ : XpsPlotConfig = XpsPlotConfig::default(),
) -> String {
  let style = PlotStyle::from_preset(config.preset, palette=config.palette)
  let buf = StringBuilder()
  svg_begin(buf, style)
  render_xps_into(buf, style, spectrum, fit, config, "xps")
  buf.write_string("</svg>\n")
  buf.to_string()
}
