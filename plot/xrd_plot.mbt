///|
/// Publication-quality XRD Rietveld (single-phase & multi-phase) and powder XRD stack SVG plotters.

///|
/// Configuration for XRD Rietveld plots.
#derive(Debug)
pub struct XrdPlotConfig {
  preset : JournalPreset
  palette : Palette?
  title : String
  x_label : String
  y_label : String
  show_hkl_labels : Bool
  max_hkl_labels : Int32
  show_phase_shading : Bool
  show_legend : Bool
  show_stats : Bool
  max_obs_markers : Int32
  x_min : Double?
  x_max : Double?
}

///|
pub fn XrdPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  palette~ : Palette? = None,
  title~ : String = "",
  x_label~ : String = "2θ (degrees)",
  y_label~ : String = "Intensity",
  show_hkl_labels~ : Bool = true,
  max_hkl_labels~ : Int32 = 6,
  show_phase_shading~ : Bool = true,
  show_legend~ : Bool = true,
  show_stats~ : Bool = true,
  max_obs_markers~ : Int32 = 280,
  x_min~ : Double? = None,
  x_max~ : Double? = None,
) -> XrdPlotConfig {
  {
    preset,
    palette,
    title,
    x_label,
    y_label,
    show_hkl_labels,
    max_hkl_labels,
    show_phase_shading,
    show_legend,
    show_stats,
    max_obs_markers,
    x_min,
    x_max,
  }
}

///|
priv struct BraggLane {
  label : String
  color : String
  reflections : Array[@xrd.Reflection]
  bragg_curve : Array[Double]?
}

///|
fn format_hkl_label(r : @xrd.Reflection) -> String {
  let fmt_idx = fn(v : Int32) -> String {
    // Negative indices as "-n" (same as the TEM labels): a combining overline (U+0304)
    // is dropped by the PDF/EPS/raster text renderers, silently losing the sign.
    if v < 0 {
      "-\{-v}"
    } else {
      v.to_string()
    }
  }
  "(\{fmt_idx(r.h)}\{fmt_idx(r.k)}\{fmt_idx(r.l)})"
}

///|
fn render_rietveld_into(
  buf : StringBuilder,
  style : PlotStyle,
  two_theta : Array[Double],
  y_obs : Array[Double],
  y_calc : Array[Double],
  y_bg : Array[Double],
  residuals : Array[Double],
  metrics : @xrd.RietveldMetrics,
  lanes : Array[BraggLane],
  zero_shift : Double,
  cfg : XrdPlotConfig,
  clip_id : String,
) -> Unit {
  let n = two_theta.length()
  if n < 2 {
    return
  }
  let pal = style.palette
  let x_lo = cfg.x_min.unwrap_or(two_theta[0])
  let x_hi = cfg.x_max.unwrap_or(two_theta[n - 1])

  // Determine y-bounds for main panel and residual panel
  let mut y_min = y_obs[0]
  let mut y_max = y_obs[0]
  let mut res_abs_max = 0.0
  for i = 0; i < n; i = i + 1 {
    if two_theta[i] < x_lo || two_theta[i] > x_hi {
      continue
    }
    let o = y_obs[i]
    let c = y_calc[i]
    let b = y_bg[i]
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
    let ar = residuals[i].abs()
    if ar > res_abs_max {
      res_abs_max = ar
    }
  }
  if y_min > 0.0 {
    y_min = 0.0
  }
  let y_span = if y_max > y_min { y_max - y_min } else { 1.0 }
  let y_top = y_max + y_span * 0.17
  // Ensure residual panel has sensible symmetric range even on near-exact synthetic fits
  let min_res_span = y_span * 0.04
  let res_lim = if res_abs_max * 1.35 > min_res_span {
    res_abs_max * 1.35
  } else {
    min_res_span
  }

  // Layout margins (in pt) — uniform top padding so multi-panel figures align crisply
  let pad_left = style.tick_font_pt * 4.2 + 8.0
  let pad_right = 9.0
  let pad_top = 8.0
  let pad_bot = style.tick_font_pt + style.label_font_pt + 12.0
  let plot_w = style.width_pt - pad_left - pad_right
  let total_h = style.height_pt - pad_top - pad_bot
  let n_lanes = if lanes.is_empty() { 1 } else { lanes.length() }
  let tick_lane_h = 6.8
  let bragg_h = n_lanes.to_double() * tick_lane_h + 4.0
  let res_h = (total_h - bragg_h) * 0.22
  let main_h = total_h - bragg_h - res_h

  let main_rect : PlotRect = { x: pad_left, y: pad_top, w: plot_w, h: main_h, }
  let bragg_rect : PlotRect = {
    x: pad_left,
    y: pad_top + main_h,
    w: plot_w,
    h: bragg_h,
  }
  let res_rect : PlotRect = {
    x: pad_left,
    y: pad_top + main_h + bragg_h,
    w: plot_w,
    h: res_h,
  }

  let main_map : AxisMap = {
    rect: main_rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min,
    y_max: y_top,
    invert_x: false,
  }
  let res_map : AxisMap = {
    rect: res_rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: -res_lim,
    y_max: res_lim,
    invert_x: false,
  }

  let (y_div, y_exp) = choose_y_multiplier(y_top)
  let x_ticks = compute_nice_ticks(
    x_lo,
    x_hi,
    target_count=6,
    minor_subdivisions=5,
  )
  let y_ticks = compute_nice_ticks(
    y_min,
    y_max * 1.05,
    target_count=5,
    minor_subdivisions=2,
  )
  let res_ticks = compute_nice_ticks(
    -res_lim * 0.85,
    res_lim * 0.85,
    target_count=3,
    minor_subdivisions=0,
  )

  // Clip paths
  buf.write_string("<defs>\n")
  buf.write_string(
    "  <clipPath id=\"\{clip_id}_main\"><rect x=\"\{fmt_fixed(main_rect.x, 2)}\" y=\"\{fmt_fixed(main_rect.y, 2)}\" width=\"\{fmt_fixed(main_rect.w, 2)}\" height=\"\{fmt_fixed(main_rect.h, 2)}\"/></clipPath>\n",
  )
  buf.write_string(
    "  <clipPath id=\"\{clip_id}_res\"><rect x=\"\{fmt_fixed(res_rect.x, 2)}\" y=\"\{fmt_fixed(res_rect.y, 2)}\" width=\"\{fmt_fixed(res_rect.w, 2)}\" height=\"\{fmt_fixed(res_rect.h, 2)}\"/></clipPath>\n",
  )
  buf.write_string("</defs>\n")

  // Optional title placed cleanly inside upper-left corner of plot frame (aligned with XPS panels)
  // (Rendered after curves so it sits cleanly above shading)

  // Main panel data (clipped)
  buf.write_string("<g clip-path=\"url(#\{clip_id}_main)\">\n")
  // Optional multi-phase translucent shading above background
  if cfg.show_phase_shading && lanes.length() > 1 {
    for lane in lanes {
      match lane.bragg_curve {
        Some(curve) => {
          let y_phase_top = Array::makei(n, fn(i) { y_bg[i] + curve[i] })
          let band = build_band_path(main_map, two_theta, y_phase_top, y_bg)
          buf.write_string(
            "  <path d=\"\{band}\" fill=\"\{lane.color}\" fill-opacity=\"0.18\" stroke=\"none\"/>\n",
          )
        }
        None => ()
      }
    }
  }
  // Background dashed line
  let bg_path = build_polyline_path(main_map, two_theta, y_bg)
  buf.write_string(
    "  <path d=\"\{bg_path}\" fill=\"none\" stroke=\"\{pal.baseline}\" stroke-width=\"0.75\" stroke-dasharray=\"3.0,2.0\"/>\n",
  )
  // Observed open-circle markers
  draw_open_circles(
    buf,
    main_map,
    two_theta,
    y_obs,
    pal.obs,
    radius=1.05,
    stroke_width=0.52,
    max_markers=cfg.max_obs_markers,
  )
  // Calculated curve
  let calc_path = build_polyline_path(main_map, two_theta, y_calc)
  buf.write_string(
    "  <path d=\"\{calc_path}\" fill=\"none\" stroke=\"\{pal.calc}\" stroke-width=\"\{fmt_fixed(style.data_stroke_pt, 2)}\" stroke-linejoin=\"round\" stroke-linecap=\"round\"/>\n",
  )

  // Automatic collision-free (hkl) peak annotations for top reflections
  if cfg.show_hkl_labels && cfg.max_hkl_labels > 0 {
    let candidates : Array[(Double, Double, String, String)] = []
    for lane in lanes {
      for r in lane.reflections {
        let pos = r.two_theta + zero_shift
        if pos < x_lo + 1.0 || pos > x_hi - 1.0 {
          continue
        }
        // Sample calculated intensity near peak position for accurate vertical placement
        let mut best_y = 0.0
        for i = 0; i < n; i = i + 1 {
          if (two_theta[i] - pos).abs() <= 0.25 {
            if y_calc[i] > best_y {
              best_y = y_calc[i]
            }
          }
        }
        candidates.push((r.intensity, pos, format_hkl_label(r), lane.color))
      }
    }
    candidates.sort_by(fn(a, b) {
      if a.0 > b.0 {
        -1
      } else if a.0 < b.0 {
        1
      } else {
        0
      }
    })
    let placed_x : Array[Double] = []
    let mut placed_count = 0
    let legend_guard_x = main_rect.x + main_rect.w * 0.62
    let legend_guard_y = main_rect.y + main_rect.h * 0.42
    for cand in candidates {
      if placed_count >= cfg.max_hkl_labels {
        break
      }
      let (_, pos, lbl, col) = cand
      let sx = main_map.sx(pos)
      let mut best_y = y_min
      for i = 0; i < n; i = i + 1 {
        if (two_theta[i] - pos).abs() <= 0.25 && y_calc[i] > best_y {
          best_y = y_calc[i]
        }
      }
      let mut lx = sx
      let mut sy = main_map.sy(best_y) - 3.5
      let mut anchor = "middle"
      // Avoid plot side borders, title region, legend region, and x-crowding
      if sx < main_rect.x + 15.0 || sx > main_rect.x + main_rect.w - 15.0 {
        continue
      }
      if !cfg.title.is_empty() &&
        sx < main_rect.x + main_rect.w * 0.45 &&
        sy < main_rect.y + style.title_font_pt + 10.0 {
        // Place prominent left-side peak label cleanly to the right of the peak apex below title
        lx = sx + 3.5
        sy = main_map.sy(best_y) + style.annotation_font_pt + 4.0
        anchor = "start"
      }
      if cfg.show_legend && sx > legend_guard_x && sy < legend_guard_y {
        continue
      }
      let mut too_close = false
      for px in placed_x {
        if (lx - px).abs() < 15.0 {
          too_close = true
          break
        }
      }
      if too_close || sy < main_rect.y + style.annotation_font_pt + 2.5 {
        continue
      }
      placed_x.push(lx)
      placed_count += 1
      let col_use = if lanes.length() > 1 { col } else { pal.text }
      buf.write_string(
        "  <text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" text-anchor=\"\{anchor}\" style=\"fill:\{col_use}; font-weight:500; paint-order:stroke; stroke:#FFFFFF; stroke-width:2.0px;\">\{xml_escape(lbl)}</text>\n",
      )
    }
  }
  buf.write_string("</g>\n")

  // Bragg reflection tick band (middle strip — clean color-coded lanes without overlapping text)
  buf.write_string(
    "<rect x=\"\{fmt_fixed(bragg_rect.x, 2)}\" y=\"\{fmt_fixed(bragg_rect.y, 2)}\" width=\"\{fmt_fixed(bragg_rect.w, 2)}\" height=\"\{fmt_fixed(bragg_rect.h, 2)}\" fill=\"#F9FAFB\" stroke=\"none\"/>\n",
  )
  for l_idx = 0; l_idx < lanes.length(); l_idx = l_idx + 1 {
    let lane = lanes[l_idx]
    let cy = bragg_rect.y + 2.0 + (l_idx.to_double() + 0.5) * tick_lane_h
    let y1 = fmt_fixed(cy - 2.3, 2)
    let y2 = fmt_fixed(cy + 2.3, 2)
    buf.write_string("<g stroke=\"\{lane.color}\" stroke-width=\"0.7\">\n")
    for r in lane.reflections {
      let pos = r.two_theta + zero_shift
      if pos < x_lo || pos > x_hi {
        continue
      }
      let sx = fmt_fixed(main_map.sx(pos), 2)
      buf.write_string(
        "  <line x1=\"\{sx}\" y1=\"\{y1}\" x2=\"\{sx}\" y2=\"\{y2}\"/>\n",
      )
    }
    buf.write_string("</g>\n")
  }
  // Thin vertical side borders of Bragg strip
  buf.write_string(
    "<line class=\"axis-frame\" x1=\"\{fmt_fixed(bragg_rect.x, 2)}\" y1=\"\{fmt_fixed(bragg_rect.y, 2)}\" x2=\"\{fmt_fixed(bragg_rect.x, 2)}\" y2=\"\{fmt_fixed(bragg_rect.y + bragg_rect.h, 2)}\"/>\n",
  )
  buf.write_string(
    "<line class=\"axis-frame\" x1=\"\{fmt_fixed(bragg_rect.x + bragg_rect.w, 2)}\" y1=\"\{fmt_fixed(bragg_rect.y, 2)}\" x2=\"\{fmt_fixed(bragg_rect.x + bragg_rect.w, 2)}\" y2=\"\{fmt_fixed(bragg_rect.y + bragg_rect.h, 2)}\"/>\n",
  )

  // Residual panel (bottom)
  buf.write_string("<g clip-path=\"url(#\{clip_id}_res)\">\n")
  let y_zero = fmt_fixed(res_map.sy(0.0), 2)
  buf.write_string(
    "  <line x1=\"\{fmt_fixed(res_rect.x, 2)}\" y1=\"\{y_zero}\" x2=\"\{fmt_fixed(res_rect.x + res_rect.w, 2)}\" y2=\"\{y_zero}\" stroke=\"#B0B5BA\" stroke-width=\"0.55\" stroke-dasharray=\"2.0,2.0\"/>\n",
  )
  let res_path = build_polyline_path(res_map, two_theta, residuals)
  buf.write_string(
    "  <path d=\"\{res_path}\" fill=\"none\" stroke=\"\{pal.residual}\" stroke-width=\"0.78\" stroke-linejoin=\"round\"/>\n",
  )
  buf.write_string("</g>\n")
  // Subtle "Y_obs - Y_calc" tag inside residual panel
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(res_rect.x + 4.0, 2)}\" y=\"\{fmt_fixed(res_rect.y + style.annotation_font_pt + 2.2, 2)}\" style=\"fill:\{pal.residual};\"><tspan font-style=\"italic\">Y</tspan><tspan dy=\"1.3\" font-size=\"72%\">obs</tspan><tspan dy=\"-1.3\"> &#8722; </tspan><tspan font-style=\"italic\">Y</tspan><tspan dy=\"1.3\" font-size=\"72%\">calc</tspan></text>\n",
  )

  // Frames & inward ticks (main panel hides x labels; residual panel draws bottom x labels)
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
    "\{xml_escape(cfg.y_label)} (&#215;10<tspan dy=\"-2.0\" font-size=\"72%\">\{y_exp}</tspan><tspan dy=\"2.0\"> counts)</tspan>"
  } else {
    "\{xml_escape(cfg.y_label)} (counts)"
  }
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{y_lbl_x}\" y=\"\{y_lbl_y}\" text-anchor=\"middle\" transform=\"rotate(-90 \{y_lbl_x} \{y_lbl_y})\">\{y_label_xml}</text>\n",
  )

  // In-frame upper-left title (matching XPS panels for crisp horizontal alignment)
  if !cfg.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(main_rect.x + 5.5, 2)}\" y=\"\{fmt_fixed(main_rect.y + style.title_font_pt + 4.5, 2)}\" style=\"paint-order:stroke; stroke:#FFFFFF; stroke-width:2.4px;\">\{render_sci_text(cfg.title)}</text>\n",
    )
  }

  // Top-right clean legend (including color-coded phase fractions) + Rietveld R-factor block
  if cfg.show_legend || cfg.show_stats {
    let lx = main_rect.x + main_rect.w - 5.0
    let mut ly = main_rect.y + style.legend_font_pt + 4.5
    let line_h = style.legend_font_pt + 2.4
    if cfg.show_legend {
      // Right-aligned text with symbol swatches on the right edge (clean, compact, never overflows left)
      // Y_obs
      buf.write_string(
        "<text class=\"legend-text\" x=\"\{fmt_fixed(lx - 13.0, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"end\"><tspan font-style=\"italic\">Y</tspan><tspan dy=\"1.3\" font-size=\"72%\">obs</tspan></text>\n",
      )
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(lx - 5.5, 2)}\" cy=\"\{fmt_fixed(ly - 2.0, 2)}\" r=\"1.3\" fill=\"none\" stroke=\"\{pal.obs}\" stroke-width=\"0.65\"/>\n",
      )
      ly += line_h
      // Y_calc
      buf.write_string(
        "<text class=\"legend-text\" x=\"\{fmt_fixed(lx - 13.0, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"end\"><tspan font-style=\"italic\">Y</tspan><tspan dy=\"1.3\" font-size=\"72%\">calc</tspan></text>\n",
      )
      buf.write_string(
        "<line x1=\"\{fmt_fixed(lx - 10.5, 2)}\" y1=\"\{fmt_fixed(ly - 2.0, 2)}\" x2=\"\{fmt_fixed(lx - 0.5, 2)}\" y2=\"\{fmt_fixed(ly - 2.0, 2)}\" stroke=\"\{pal.calc}\" stroke-width=\"1.1\"/>\n",
      )
      ly += line_h
      // Background
      buf.write_string(
        "<text class=\"legend-text\" x=\"\{fmt_fixed(lx - 13.0, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"end\">Background</text>\n",
      )
      buf.write_string(
        "<line x1=\"\{fmt_fixed(lx - 10.5, 2)}\" y1=\"\{fmt_fixed(ly - 2.0, 2)}\" x2=\"\{fmt_fixed(lx - 0.5, 2)}\" y2=\"\{fmt_fixed(ly - 2.0, 2)}\" stroke=\"\{pal.baseline}\" stroke-width=\"0.85\" stroke-dasharray=\"2.8,1.8\"/>\n",
      )
      ly += line_h
      // Phase Bragg tick + wt.% legend entries
      for lane in lanes {
        if !lane.label.is_empty() {
          buf.write_string(
            "<text class=\"legend-text\" x=\"\{fmt_fixed(lx - 13.0, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"end\" style=\"fill:\{lane.color}; font-weight:600;\">\{render_sci_text(lane.label)}</text>\n",
          )
          buf.write_string(
            "<line x1=\"\{fmt_fixed(lx - 7.5, 2)}\" y1=\"\{fmt_fixed(ly - 4.8, 2)}\" x2=\"\{fmt_fixed(lx - 7.5, 2)}\" y2=\"\{fmt_fixed(ly + 0.5, 2)}\" stroke=\"\{lane.color}\" stroke-width=\"1.0\"/>\n",
          )
          buf.write_string(
            "<line x1=\"\{fmt_fixed(lx - 3.5, 2)}\" y1=\"\{fmt_fixed(ly - 4.8, 2)}\" x2=\"\{fmt_fixed(lx - 3.5, 2)}\" y2=\"\{fmt_fixed(ly + 0.5, 2)}\" stroke=\"\{lane.color}\" stroke-width=\"1.0\"/>\n",
          )
          ly += line_h
        }
      }
      ly += 1.0
    }
    if cfg.show_stats {
      let rwp_s = fmt_fixed(metrics.r_wp, 2)
      let rp_s = fmt_fixed(metrics.r_p, 2)
      let chi_s = fmt_fixed(metrics.chi_sq, 2)
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"end\" style=\"fill:\{pal.muted};\"><tspan font-style=\"italic\">R</tspan><tspan dy=\"1.3\" font-size=\"72%\">wp</tspan><tspan dy=\"-1.3\"> = \{rwp_s}%, </tspan><tspan font-style=\"italic\">R</tspan><tspan dy=\"1.3\" font-size=\"72%\">p</tspan><tspan dy=\"-1.3\"> = \{rp_s}%</tspan></text>\n",
      )
      ly += line_h - 0.6
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"end\" style=\"fill:\{pal.muted};\"><tspan font-style=\"italic\">&#967;</tspan><tspan dy=\"-1.8\" font-size=\"72%\">2</tspan><tspan dy=\"1.8\"> = \{chi_s}</tspan></text>\n",
      )
    }
  }
}

///|
/// Generates a publication-quality single-phase Rietveld refinement SVG
/// (observed points, calculated fit, background, Bragg ticks, optional `(hkl)` labels,
/// and shared-axis residual panel).
pub fn plot_rietveld_svg(
  two_theta : Array[Double],
  y_obs : Array[Double],
  result : @xrd.RietveldResult,
  config~ : XrdPlotConfig = XrdPlotConfig::default(),
) -> String {
  let style = PlotStyle::from_preset(config.preset, palette=config.palette)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let lane : BraggLane = {
    label: result.structure.name,
    color: style.palette.series_color(0),
    reflections: result.pattern.reflections,
    bragg_curve: None,
  }
  render_rietveld_into(
    buf,
    style,
    two_theta,
    y_obs,
    result.pattern.intensity,
    result.pattern.background,
    result.residuals,
    result.metrics,
    [lane],
    result.zero_shift,
    config,
    "rietveld",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Generates a publication-quality multi-phase Rietveld refinement SVG with
/// color-coded per-phase shading, stacked Bragg reflection lanes, and Hill-Howard wt.% labels.
pub fn plot_multiphase_rietveld_svg(
  two_theta : Array[Double],
  y_obs : Array[Double],
  result : @xrd.MultiPhaseRietveldResult,
  config~ : XrdPlotConfig = XrdPlotConfig::default(),
) -> String {
  let style = PlotStyle::from_preset(config.preset, palette=config.palette)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let lanes : Array[BraggLane] = []
  for i = 0; i < result.phases.length(); i = i + 1 {
    let ph = result.phases[i]
    let wt_s = fmt_fixed(ph.weight_percent, 1)
    lanes.push({
      label: "\{ph.name} (\{wt_s} wt.%)",
      color: style.palette.series_color(i),
      reflections: ph.reflections,
      bragg_curve: Some(ph.bragg_intensity),
    })
  }
  render_rietveld_into(
    buf,
    style,
    two_theta,
    y_obs,
    result.y_calc,
    result.y_background,
    result.residuals,
    result.metrics,
    lanes,
    result.zero_shift,
    config,
    "mrietveld",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Entry for a vertically stacked XRD pattern comparison plot.
#derive(Debug)
pub struct XrdStackSeries {
  label : String
  two_theta : Array[Double]
  intensity : Array[Double]
}

///|
pub fn XrdStackSeries::new(
  label : String,
  two_theta : Array[Double],
  intensity : Array[Double],
) -> XrdStackSeries {
  { label, two_theta, intensity, }
}

///|
/// Generates a clean vertically stacked powder XRD comparison SVG (normalized per series).
pub fn plot_xrd_stack_svg(
  series : Array[XrdStackSeries],
  preset~ : JournalPreset = NatureSingle,
  palette~ : Palette? = None,
  title~ : String = "",
  x_label~ : String = "2θ (degrees)",
) -> String {
  let style = PlotStyle::from_preset(preset, palette~)
  let buf = StringBuilder()
  svg_begin(buf, style)
  if series.is_empty() {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut x_lo = series[0].two_theta[0]
  let mut x_hi = series[0].two_theta[series[0].two_theta.length() - 1]
  for s in series {
    if !s.two_theta.is_empty() {
      let a = s.two_theta[0]
      let b = s.two_theta[s.two_theta.length() - 1]
      if a < x_lo {
        x_lo = a
      }
      if b > x_hi {
        x_hi = b
      }
    }
  }
  let ns = series.length()
  let pad_left = style.label_font_pt + 12.0
  let pad_right = 10.0
  let pad_top = if title.is_empty() { 8.0 } else { style.title_font_pt + 10.0 }
  let pad_bot = style.tick_font_pt + style.label_font_pt + 12.0
  let rect : PlotRect = {
    x: pad_left,
    y: pad_top,
    w: style.width_pt - pad_left - pad_right,
    h: style.height_pt - pad_top - pad_bot,
  }
  let y_max = ns.to_double() * 1.15 + 0.15
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: -0.08,
    y_max,
    invert_x: false,
  }
  let x_ticks = compute_nice_ticks(
    x_lo,
    x_hi,
    target_count=6,
    minor_subdivisions=5,
  )
  let y_ticks : AxisTicks = { major: [], minor: [], step: 1.0, }
  buf.write_string(
    "<defs><clipPath id=\"xrd_stack\"><rect x=\"\{fmt_fixed(rect.x, 2)}\" y=\"\{fmt_fixed(rect.y, 2)}\" width=\"\{fmt_fixed(rect.w, 2)}\" height=\"\{fmt_fixed(rect.h, 2)}\"/></clipPath></defs>\n",
  )
  if !title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 1.0, 2)}\" y=\"\{fmt_fixed(pad_top - 4.0, 2)}\">\{xml_escape(title)}</text>\n",
    )
  }
  buf.write_string("<g clip-path=\"url(#xrd_stack)\">\n")
  for idx = 0; idx < ns; idx = idx + 1 {
    let s = series[idx]
    let mut mn = s.intensity[0]
    let mut mx = s.intensity[0]
    for v in s.intensity {
      if v < mn {
        mn = v
      }
      if v > mx {
        mx = v
      }
    }
    let span = if mx > mn { mx - mn } else { 1.0 }
    let offset = idx.to_double() * 1.15
    let norm_y = Array::makei(s.intensity.length(), fn(i) {
      offset + (s.intensity[i] - mn) / span
    })
    let col = style.palette.series_color(idx)
    let p = build_polyline_path(amap, s.two_theta, norm_y)
    buf.write_string(
      "  <path d=\"\{p}\" fill=\"none\" stroke=\"\{col}\" stroke-width=\"\{fmt_fixed(style.data_stroke_pt, 2)}\" stroke-linejoin=\"round\"/>\n",
    )
    let lbl_y = fmt_fixed(amap.sy(offset + 0.55), 2)
    let lbl_x = fmt_fixed(rect.x + rect.w - 4.0, 2)
    buf.write_string(
      "  <text class=\"legend-text\" x=\"\{lbl_x}\" y=\"\{lbl_y}\" text-anchor=\"end\" style=\"fill:\{col}; font-weight:600;\">\{xml_escape(s.label)}</text>\n",
    )
  }
  buf.write_string("</g>\n")
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    x_ticks,
    y_ticks,
    show_x_labels=true,
    show_y_labels=false,
    show_top_ticks=true,
    show_right_ticks=false,
  )
  let xlx = fmt_fixed(rect.x + 0.5 * rect.w, 2)
  let xly = fmt_fixed(style.height_pt - 3.0, 2)
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{xlx}\" y=\"\{xly}\" text-anchor=\"middle\">\{xml_escape(x_label)}</text>\n",
  )
  let ylx = fmt_fixed(style.label_font_pt + 2.5, 2)
  let yly = fmt_fixed(rect.y + 0.5 * rect.h, 2)
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{ylx}\" y=\"\{yly}\" text-anchor=\"middle\" transform=\"rotate(-90 \{ylx} \{yly})\">Intensity (a.u.)</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}
