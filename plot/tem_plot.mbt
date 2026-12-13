///|
/// Publication-quality TEM Selected-Area Electron Diffraction (SAED) pattern
/// and crystallographic stereographic projection (with Wulff net) SVG plotters.

///|
/// Configuration for SAED diffraction pattern rendering.
#derive(Debug)
pub struct SaedPlotConfig {
  style : PlotStyle
  title : String
  /// `true` = authentic dark-field TEM plate (`#0B0F17`), `false` = bright-field print mode (`#FFFFFF`).
  dark_field : Bool
  /// Label the strongest non-zero reflections up to this count.
  max_labeled_spots : Int32
  /// Show calibrated reciprocal-space scale bar in `nm^-1`.
  show_scale_bar : Bool
}

///|
pub fn SaedPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  dark_field~ : Bool = true,
  max_labeled_spots~ : Int32 = 8,
  show_scale_bar~ : Bool = true,
) -> SaedPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    dark_field,
    max_labeled_spots,
    show_scale_bar,
  }
}

///|
fn fmt_hkl_compact(h : Int32, k : Int32, l : Int32) -> String {
  let f = fn(v : Int32) -> String {
    if v < 0 {
      "-\{-v}"
    } else {
      v.to_string()
    }
  }
  let sep = if h < 0 || k < 0 || l < 0 { " " } else { "" }
  "(\{f(h)}\{sep}\{f(k)}\{sep}\{f(l)})"
}

///|
/// Renders a publication-quality TEM Selected-Area Electron Diffraction (SAED) pattern SVG.
pub fn render_saed_svg(
  saed : @tem.SaedPattern,
  config~ : SaedPlotConfig = SaedPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)

  let bg_col = if config.dark_field { "#0B0F17" } else { "#FFFFFF" }
  let fg_col = if config.dark_field { "#F8FAFC" } else { "#111827" }
  let halo_col = if config.dark_field { "#38BDF8" } else { "#3C5488" }
  let lbl_col = if config.dark_field { "#FCD34D" } else { "#1F2937" }
  let frame_col = if config.dark_field {
    "#334155"
  } else {
    style.palette.frame
  }

  let top_m = if config.title.is_empty() { 8.0 } else { 18.0 }
  let bot_m = 8.0
  let side_m = 10.0
  let avail_w = style.width_pt - 2.0 * side_m
  let avail_h = style.height_pt - top_m - bot_m
  let box_size = if avail_w < avail_h { avail_w } else { avail_h }
  let bx = 0.5 * (style.width_pt - box_size)
  let by = top_m + 0.5 * (avail_h - box_size)
  let cx = bx + 0.5 * box_size
  let cy = by + 0.5 * box_size
  let radius_pt = 0.45 * box_size
  let scale = radius_pt / (if saed.g_max > 0.0 { saed.g_max } else { 1.0 })

  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(0.5 * style.width_pt, 2)}\" y=\"\{fmt_fixed(12.0, 2)}\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  // Diffraction plate background & border
  buf.write_string(
    "<rect x=\"\{fmt_fixed(bx, 2)}\" y=\"\{fmt_fixed(by, 2)}\" width=\"\{fmt_fixed(box_size, 2)}\" height=\"\{fmt_fixed(box_size, 2)}\" fill=\"\{bg_col}\" stroke=\"\{frame_col}\" stroke-width=\"0.8\"/>\n",
  )
  // Subtle reciprocal-space ring at 0.5 * g_max and g_max
  let ring_col = if config.dark_field { "#1E293B" } else { "#E5E7EB" }
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(cx, 2)}\" cy=\"\{fmt_fixed(cy, 2)}\" r=\"\{fmt_fixed(radius_pt, 2)}\" fill=\"none\" stroke=\"\{ring_col}\" stroke-width=\"0.45\" stroke-dasharray=\"2,2\"/>\n",
  )

  // Identify top-N positive-hemisphere spots to label cleanly
  let label_candidates : Array[(Double, Int32)] = []
  for i = 0; i < saed.spots.length(); i = i + 1 {
    let sp = saed.spots[i]
    if sp.h == 0 && sp.k == 0 && sp.l == 0 {
      continue
    }
    if sp.gx >= -1.0e-5 && (sp.gy >= -1.0e-5 || sp.gx > 0.15) {
      let score = sp.rel_intensity / (0.3 + sp.g_norm)
      label_candidates.push((score, i))
    }
  }
  label_candidates.sort_by(fn(a, b) { b.0.compare(a.0) })
  let labeled : Map[Int32, Bool] = Map([])
  let mut n_lbl = 0
  for cand in label_candidates {
    if n_lbl >= config.max_labeled_spots {
      break
    }
    labeled.set(cand.1, true)
    n_lbl += 1
  }

  // Draw diffraction spots
  for i = 0; i < saed.spots.length(); i = i + 1 {
    let sp = saed.spots[i]
    let sx = cx + sp.gx * scale
    let sy = cy - sp.gy * scale
    let is_origin = sp.h == 0 && sp.k == 0 && sp.l == 0
    let r_spot = if is_origin {
      3.8
    } else {
      let f = @math.pow(sp.rel_intensity / 100.0, 0.28)
      0.85 + 2.4 * f
    }
    if config.dark_field {
      // Soft bloom halo + crisp core
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(sx, 2)}\" cy=\"\{fmt_fixed(sy, 2)}\" r=\"\{fmt_fixed(r_spot * 1.9, 2)}\" fill=\"\{halo_col}\" fill-opacity=\"0.24\"/>\n",
      )
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(sx, 2)}\" cy=\"\{fmt_fixed(sy, 2)}\" r=\"\{fmt_fixed(r_spot, 2)}\" fill=\"\{fg_col}\"/>\n",
      )
    } else {
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(sx, 2)}\" cy=\"\{fmt_fixed(sy, 2)}\" r=\"\{fmt_fixed(r_spot, 2)}\" fill=\"\{if is_origin { "#111827" } else { halo_col }}\"/>\n",
      )
    }
    if labeled.contains(i) {
      let hkl_str = fmt_hkl_compact(sp.h, sp.k, sp.l)
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(sx + r_spot + 2.0, 2)}\" y=\"\{fmt_fixed(sy - r_spot - 1.0, 2)}\" fill=\"\{lbl_col}\">\{xml_escape(hkl_str)}</text>\n",
      )
    }
  }

  // Zone axis & voltage badge (top-left inside plate)
  let (zu, zv, zw) = saed.zone_axis
  let zone_txt = "B = [\{zu} \{zv} \{zw}]  (\{fmt_fixed(saed.voltage_kv, 0)} kV)"
  buf.write_string(
    "<text class=\"legend-text\" x=\"\{fmt_fixed(bx + 5.0, 2)}\" y=\"\{fmt_fixed(by + 10.5, 2)}\" fill=\"\{fg_col}\" font-weight=\"600\">\{xml_escape(zone_txt)}</text>\n",
  )

  // Calibrated scale bar in nm^-1 (1 A^-1 = 10 nm^-1) at bottom-right inside plate
  if config.show_scale_bar {
    let g_max_nm = saed.g_max * 10.0
    let bar_nm = if g_max_nm >= 10.0 {
      5.0
    } else if g_max_nm >= 4.0 {
      2.0
    } else {
      1.0
    }
    let bar_pt = bar_nm * 0.1 * scale
    let x2 = bx + box_size - 7.0
    let x1 = x2 - bar_pt
    let y_bar = by + box_size - 8.0
    buf.write_string(
      "<line x1=\"\{fmt_fixed(x1, 2)}\" y1=\"\{fmt_fixed(y_bar, 2)}\" x2=\"\{fmt_fixed(x2, 2)}\" y2=\"\{fmt_fixed(y_bar, 2)}\" stroke=\"\{fg_col}\" stroke-width=\"1.6\"/>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(0.5 * (x1 + x2), 2)}\" y=\"\{fmt_fixed(y_bar - 3.2, 2)}\" text-anchor=\"middle\" fill=\"\{fg_col}\">\{fmt_fixed(bar_nm, 0)} nm<tspan dy=\"-2.0\" font-size=\"75%\">-1</tspan><tspan dy=\"2.0\"></tspan></text>\n",
    )
  }

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Configuration for crystallographic stereographic projection rendering.
#derive(Debug)
pub struct StereogramPlotConfig {
  style : PlotStyle
  title : String
  show_wulff_net : Bool
  wulff_step_deg : Double
  /// Maximum sum `|h|+|k|+|l|` for which pole text labels are printed (prevents crowding).
  max_label_index_sum : Int32
}

///|
pub fn StereogramPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  show_wulff_net~ : Bool = true,
  wulff_step_deg~ : Double = 15.0,
  max_label_index_sum~ : Int32 = 3,
) -> StereogramPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    show_wulff_net,
    wulff_step_deg,
    max_label_index_sum,
  }
}

///|
/// Renders a publication-quality crystallographic stereographic projection SVG (with optional Wulff net).
pub fn render_stereogram_svg(
  stereo : @tem.Stereogram,
  config~ : StereogramPlotConfig = StereogramPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)

  let top_m = if config.title.is_empty() { 14.0 } else { 22.0 }
  let bot_m = 16.0
  let avail_w = style.width_pt - 40.0
  let avail_h = style.height_pt - top_m - bot_m
  let radius = 0.44 * (if avail_w < avail_h { avail_w } else { avail_h })
  let cx = 0.5 * style.width_pt
  let cy = top_m + 0.5 * avail_h

  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(cx, 2)}\" y=\"\{fmt_fixed(12.5, 2)}\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  // Wulff net curves inside the primitive circle
  if config.show_wulff_net {
    let curves = @tem.wulff_net_curves(step_deg=config.wulff_step_deg)
    for curve in curves {
      let pb = StringBuilder()
      for k = 0; k < curve.length(); k = k + 1 {
        if k > 0 {
          pb.write_char(' ')
        }
        let px = cx + curve[k].0 * radius
        let py = cy - curve[k].1 * radius
        pb.write_string("\{fmt_fixed(px, 2)},\{fmt_fixed(py, 2)}")
      }
      buf.write_string(
        "<polyline points=\"\{pb.to_string()}\" fill=\"none\" stroke=\"#DCE3EC\" stroke-width=\"0.42\"/>\n",
      )
    }
  }
  // Crosshair diameters & crisp primitive circle
  buf.write_string(
    "<line x1=\"\{fmt_fixed(cx - radius, 2)}\" y1=\"\{fmt_fixed(cy, 2)}\" x2=\"\{fmt_fixed(cx + radius, 2)}\" y2=\"\{fmt_fixed(cy, 2)}\" stroke=\"#CBD5E1\" stroke-width=\"0.55\"/>\n",
  )
  buf.write_string(
    "<line x1=\"\{fmt_fixed(cx, 2)}\" y1=\"\{fmt_fixed(cy - radius, 2)}\" x2=\"\{fmt_fixed(cx, 2)}\" y2=\"\{fmt_fixed(cy + radius, 2)}\" stroke=\"#CBD5E1\" stroke-width=\"0.55\"/>\n",
  )
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(cx, 2)}\" cy=\"\{fmt_fixed(cy, 2)}\" r=\"\{fmt_fixed(radius, 2)}\" fill=\"none\" stroke=\"\{style.palette.frame}\" stroke-width=\"0.95\"/>\n",
  )

  // Draw projected poles (deduplicating overlapping label positions)
  let placed_labels : Array[(Double, Double)] = []
  for pole in stereo.poles {
    let px = cx + pole.x * radius
    let py = cy - pole.y * radius
    let idx_sum = pole.h.abs() + pole.k.abs() + pole.l.abs()
    let is_major = idx_sum <= 2
    let r_pt = if idx_sum == 1 {
      2.5
    } else if idx_sum == 2 {
      1.85
    } else {
      1.25
    }
    let fill = if idx_sum == 1 {
      style.palette.calc
    } else if idx_sum == 2 {
      style.palette.residual
    } else {
      style.palette.muted
    }
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(px, 2)}\" cy=\"\{fmt_fixed(py, 2)}\" r=\"\{fmt_fixed(r_pt, 2)}\" fill=\"\{fill}\" stroke=\"#FFFFFF\" stroke-width=\"0.35\"/>\n",
    )
    if idx_sum <= config.max_label_index_sum {
      let lx = px + (if pole.x >= 0.0 { 3.2 } else { -3.2 })
      let ly = py - 2.6
      let mut clash = false
      for prev in placed_labels {
        if (prev.0 - lx).abs() < 15.0 && (prev.1 - ly).abs() < 7.0 {
          clash = true
          break
        }
      }
      if !clash {
        placed_labels.push((lx, ly))
        let anchor = if pole.x >= 0.0 { "start" } else { "end" }
        let fw = if is_major { " font-weight=\"600\"" } else { "" }
        buf.write_string(
          "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"\{anchor}\"\{fw}>\{xml_escape(pole.label)}</text>\n",
        )
      }
    }
  }

  // Center pole footer note
  buf.write_string(
    "<text class=\"legend-text\" x=\"\{fmt_fixed(cx, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">Center: \{xml_escape(stereo.center_label)}</text>\n",
  )

  buf.write_string("</svg>\n")
  buf.to_string()
}
