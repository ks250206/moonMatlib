///|
/// Publication-quality Nature/ACS SVG plotters for Microscopy:
/// - AFM 2D topography map (Gwyddion-gold / Viridis) with calibrated height colorbar, scale bar & Sq/Sa badge
/// - SEM grayscale micrograph with calibrated scale bar & detected particle overlays
/// - SEM particle-size distribution histogram with log-normal fit curve & D50 / mean +/- std badge

///|
#derive(Debug)
pub struct AfmPlotConfig {
  style : PlotStyle
  title : String
  colormap : ColorMap
  show_scale_bar : Bool
  show_roughness_badge : Bool
}

///|
pub fn AfmPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  colormap~ : ColorMap = GwyddionGold,
  show_scale_bar~ : Bool = true,
  show_roughness_badge~ : Bool = true,
) -> AfmPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    colormap,
    show_scale_bar,
    show_roughness_badge,
  }
}

///|
fn pick_nice_scale_bar(width_nm : Double) -> (Double, String) {
  let target = width_nm * 0.25
  let cands : FixedArray[Double] = [
    1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0,
    10000.0,
  ]
  let mut best = cands[0]
  let mut best_d = (cands[0] - target).abs()
  for c in cands {
    let d = (c - target).abs()
    if d < best_d && c <= width_nm * 0.45 {
      best_d = d
      best = c
    }
  }
  let label = if best >= 1000.0 {
    "\{fmt_fixed(best / 1000.0, 0)} μm"
  } else {
    "\{fmt_fixed(best, 0)} nm"
  }
  (best, label)
}

///|
/// Renders a publication-quality AFM 2D height topography map SVG.
pub fn render_afm_svg(
  img : @afm.AfmImage,
  config~ : AfmPlotConfig = AfmPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let nx = img.nx
  let ny = img.ny
  if nx <= 0 || ny <= 0 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut z_min = img.z_nm[0]
  let mut z_max = img.z_nm[0]
  for v in img.z_nm {
    if v < z_min {
      z_min = v
    }
    if v > z_max {
      z_max = v
    }
  }
  let z_span = if z_max - z_min > 1.0e-9 { z_max - z_min } else { 1.0 }
  let top_m = if config.title.is_empty() { 10.0 } else { 18.0 }
  let bot_m = 10.0
  let cb_space = 32.0
  let avail_w = style.width_pt - 18.0 - cb_space
  let avail_h = style.height_pt - top_m - bot_m
  let aspect = img.width_nm /
    (if img.height_nm > 0.0 { img.height_nm } else { 1.0 })
  let (box_w, box_h) = if avail_w / avail_h > aspect {
    (avail_h * aspect, avail_h)
  } else {
    (avail_w, avail_w / aspect)
  }
  let bx = 9.0 + 0.5 * (avail_w - box_w)
  let by = top_m + 0.5 * (avail_h - box_h)

  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(bx + 0.5 * box_w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  let step_x = if nx > 72 { nx / 72 } else { 1 }
  let step_y = if ny > 72 { ny / 72 } else { 1 }
  let cw = box_w * step_x.to_double() / nx.to_double() + 0.35
  let ch = box_h * step_y.to_double() / ny.to_double() + 0.35
  let mut iy = 0
  while iy < ny {
    let mut ix = 0
    while ix < nx {
      let t = (img.z_nm[iy * nx + ix] - z_min) / z_span
      let col = sample_colormap_hex(config.colormap, t)
      let sx = bx + ix.to_double() / nx.to_double() * box_w
      let sy = by + iy.to_double() / ny.to_double() * box_h
      buf.write_string(
        "<rect x=\"\{fmt_fixed(sx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" width=\"\{fmt_fixed(cw, 2)}\" height=\"\{fmt_fixed(ch, 2)}\" fill=\"\{col}\"/>\n",
      )
      ix += step_x
    }
    iy += step_y
  }
  buf.write_string(
    "<rect x=\"\{fmt_fixed(bx, 2)}\" y=\"\{fmt_fixed(by, 2)}\" width=\"\{fmt_fixed(box_w, 2)}\" height=\"\{fmt_fixed(box_h, 2)}\" fill=\"none\" stroke=\"\{style.palette.frame}\" stroke-width=\"0.75\"/>\n",
  )

  if config.show_roughness_badge {
    let rough = @afm.surface_roughness(img)
    buf.write_string(
      "<rect x=\"\{fmt_fixed(bx + 3.5, 2)}\" y=\"\{fmt_fixed(by + 3.5, 2)}\" width=\"54\" height=\"12\" rx=\"1.5\" fill=\"#000000\" fill-opacity=\"0.55\"/>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(bx + 6.0, 2)}\" y=\"\{fmt_fixed(by + 11.5, 2)}\" fill=\"#FFFFFF\">\{render_sci_text("*{S}_{q} = \{fmt_fixed(rough.sq_nm, 2)} nm")}</text>\n",
    )
  }

  if config.show_scale_bar {
    let (bar_nm, bar_lbl) = pick_nice_scale_bar(img.width_nm)
    let bar_pt = bar_nm / img.width_nm * box_w
    let x2 = bx + box_w - 6.0
    let x1 = x2 - bar_pt
    let yb = by + box_h - 6.5
    buf.write_string(
      "<line x1=\"\{fmt_fixed(x1, 2)}\" y1=\"\{fmt_fixed(yb, 2)}\" x2=\"\{fmt_fixed(x2, 2)}\" y2=\"\{fmt_fixed(yb, 2)}\" stroke=\"#FFFFFF\" stroke-width=\"1.8\"/>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(0.5 * (x1 + x2), 2)}\" y=\"\{fmt_fixed(yb - 2.8, 2)}\" text-anchor=\"middle\" fill=\"#FFFFFF\">\{xml_escape(bar_lbl)}</text>\n",
    )
  }

  // Height colorbar on right
  let cbx = bx + box_w + 5.0
  let cbw = 7.0
  let n_cb = 36
  let sh = box_h / n_cb.to_double() + 0.25
  for k = 0; k < n_cb; k = k + 1 {
    let t = k.to_double() / (n_cb - 1).to_double()
    let sy = by + box_h - (k + 1).to_double() / n_cb.to_double() * box_h
    buf.write_string(
      "<rect x=\"\{fmt_fixed(cbx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" width=\"\{fmt_fixed(cbw, 2)}\" height=\"\{fmt_fixed(sh, 2)}\" fill=\"\{sample_colormap_hex(config.colormap, t)}\"/>\n",
    )
  }
  buf.write_string(
    "<rect x=\"\{fmt_fixed(cbx, 2)}\" y=\"\{fmt_fixed(by, 2)}\" width=\"\{fmt_fixed(cbw, 2)}\" height=\"\{fmt_fixed(box_h, 2)}\" fill=\"none\" stroke=\"\{style.palette.frame}\" stroke-width=\"0.55\"/>\n",
  )
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(cbx + cbw + 2.0, 2)}\" y=\"\{fmt_fixed(by + 5.5, 2)}\">\{fmt_fixed(z_max - z_min, 1)} nm</text>\n",
  )
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(cbx + cbw + 2.0, 2)}\" y=\"\{fmt_fixed(by + box_h, 2)}\">0.0</text>\n",
  )

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
#derive(Debug)
pub struct SemPlotConfig {
  style : PlotStyle
  title : String
  show_scale_bar : Bool
  /// Optional detected particles overlaid as colored circles on the SEM micrograph.
  particles_overlay : @sem.SemParticleStats?
}

///|
pub fn SemPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  show_scale_bar~ : Bool = true,
  particles_overlay~ : @sem.SemParticleStats? = None,
) -> SemPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    show_scale_bar,
    particles_overlay,
  }
}

///|
/// Renders a publication-quality SEM grayscale micrograph SVG with calibrated scale bar
/// and optional particle detection overlays.
pub fn render_sem_svg(
  img : @sem.SemImage,
  config~ : SemPlotConfig = SemPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let nx = img.nx
  let ny = img.ny
  if nx <= 0 || ny <= 0 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let width_nm = nx.to_double() * img.pixel_size_nm
  let height_nm = ny.to_double() * img.pixel_size_nm
  let top_m = if config.title.is_empty() { 10.0 } else { 18.0 }
  let bot_m = 10.0
  let avail_w = style.width_pt - 20.0
  let avail_h = style.height_pt - top_m - bot_m
  let aspect = width_nm / (if height_nm > 0.0 { height_nm } else { 1.0 })
  let (box_w, box_h) = if avail_w / avail_h > aspect {
    (avail_h * aspect, avail_h)
  } else {
    (avail_w, avail_w / aspect)
  }
  let bx = 0.5 * (style.width_pt - box_w)
  let by = top_m + 0.5 * (avail_h - box_h)

  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(bx + 0.5 * box_w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  let step_x = if nx > 80 { nx / 80 } else { 1 }
  let step_y = if ny > 80 { ny / 80 } else { 1 }
  let cw = box_w * step_x.to_double() / nx.to_double() + 0.35
  let ch = box_h * step_y.to_double() / ny.to_double() + 0.35
  let mut iy = 0
  while iy < ny {
    let mut ix = 0
    while ix < nx {
      let col = sample_colormap_hex(Grayscale, img.data[iy * nx + ix])
      let sx = bx + ix.to_double() / nx.to_double() * box_w
      let sy = by + iy.to_double() / ny.to_double() * box_h
      buf.write_string(
        "<rect x=\"\{fmt_fixed(sx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" width=\"\{fmt_fixed(cw, 2)}\" height=\"\{fmt_fixed(ch, 2)}\" fill=\"\{col}\"/>\n",
      )
      ix += step_x
    }
    iy += step_y
  }

  // Optional particle detection overlays (equivalent-diameter circles)
  match config.particles_overlay {
    Some(stats) => {
      let px_to_pt = box_w / nx.to_double()
      for p in stats.particles {
        let cx = bx + p.centroid_x_px * px_to_pt
        let cy = by + p.centroid_y_px * (box_h / ny.to_double())
        let r_pt = 0.5 * (p.equiv_diameter_nm / img.pixel_size_nm) * px_to_pt
        buf.write_string(
          "<circle cx=\"\{fmt_fixed(cx, 2)}\" cy=\"\{fmt_fixed(cy, 2)}\" r=\"\{fmt_fixed(r_pt, 2)}\" fill=\"none\" stroke=\"#38BDF8\" stroke-width=\"0.75\"/>\n",
        )
      }
      buf.write_string(
        "<rect x=\"\{fmt_fixed(bx + 3.5, 2)}\" y=\"\{fmt_fixed(by + 3.5, 2)}\" width=\"66\" height=\"12\" rx=\"1.5\" fill=\"#000000\" fill-opacity=\"0.60\"/>\n",
      )
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(bx + 6.0, 2)}\" y=\"\{fmt_fixed(by + 11.5, 2)}\" fill=\"#FFFFFF\">N=\{stats.count}, D=\{fmt_fixed(stats.mean_diameter_nm, 1)} nm</text>\n",
      )
    }
    None => ()
  }

  buf.write_string(
    "<rect x=\"\{fmt_fixed(bx, 2)}\" y=\"\{fmt_fixed(by, 2)}\" width=\"\{fmt_fixed(box_w, 2)}\" height=\"\{fmt_fixed(box_h, 2)}\" fill=\"none\" stroke=\"\{style.palette.frame}\" stroke-width=\"0.75\"/>\n",
  )

  if config.show_scale_bar {
    let (bar_nm, bar_lbl) = pick_nice_scale_bar(width_nm)
    let bar_pt = bar_nm / width_nm * box_w
    let x2 = bx + box_w - 6.0
    let x1 = x2 - bar_pt
    let yb = by + box_h - 6.5
    buf.write_string(
      "<line x1=\"\{fmt_fixed(x1, 2)}\" y1=\"\{fmt_fixed(yb, 2)}\" x2=\"\{fmt_fixed(x2, 2)}\" y2=\"\{fmt_fixed(yb, 2)}\" stroke=\"#FFFFFF\" stroke-width=\"2.0\"/>\n",
    )
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(0.5 * (x1 + x2), 2)}\" y=\"\{fmt_fixed(yb - 3.0, 2)}\" text-anchor=\"middle\" fill=\"#FFFFFF\">\{xml_escape(bar_lbl)}</text>\n",
    )
  }

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders an SEM particle-size distribution histogram with log-normal PDF curve overlay.
pub fn render_sem_histogram_svg(
  stats : @sem.SemParticleStats,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "Particle Size Distribution",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let hist = stats.histogram
  let nb = hist.bin_centers_nm.length()
  if nb == 0 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let bw = if nb > 1 {
    hist.bin_centers_nm[1] - hist.bin_centers_nm[0]
  } else {
    10.0
  }
  let x_min = hist.bin_centers_nm[0] - 0.6 * bw
  let x_max = hist.bin_centers_nm[nb - 1] + 0.6 * bw
  let mut y_max = 1.0
  let total_area = stats.count.to_double() * bw
  for i = 0; i < nb; i = i + 1 {
    let c = hist.counts[i].to_double()
    let pdf_c = hist.lognorm_pdf[i] * total_area
    if c > y_max {
      y_max = c
    }
    if pdf_c > y_max {
      y_max = pdf_c
    }
  }
  let y_hi = y_max * 1.22
  let top_m = if title.is_empty() { 10.0 } else { 18.0 }
  let rect : PlotRect = {
    x: 34.0,
    y: top_m,
    w: style.width_pt - 44.0,
    h: style.height_pt - top_m - 26.0,
  }
  let amap : AxisMap = {
    rect,
    x_min,
    x_max,
    y_min: 0.0,
    y_max: y_hi,
    invert_x: false,
  }
  if !title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(title)}</text>\n",
    )
  }
  for i = 0; i < nb; i = i + 1 {
    let x0 = amap.sx(hist.bin_centers_nm[i] - 0.42 * bw)
    let x1 = amap.sx(hist.bin_centers_nm[i] + 0.42 * bw)
    let y1 = amap.sy(hist.counts[i].to_double())
    let y0 = amap.sy(0.0)
    buf.write_string(
      "<rect x=\"\{fmt_fixed(x0, 2)}\" y=\"\{fmt_fixed(y1, 2)}\" width=\"\{fmt_fixed(x1 - x0, 2)}\" height=\"\{fmt_fixed(y0 - y1, 2)}\" fill=\"\{style.palette.residual}\" fill-opacity=\"0.65\" stroke=\"\{style.palette.residual}\" stroke-width=\"0.55\"/>\n",
    )
  }
  // Log-normal PDF fit curve
  let pdf_ys = Array::makei(nb, fn(i) { hist.lognorm_pdf[i] * total_area })
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, hist.bin_centers_nm, pdf_ys)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.2\"/>\n",
  )
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(rect.x + rect.w - 4.0, 2)}\" y=\"\{fmt_fixed(rect.y + 10.5, 2)}\" text-anchor=\"end\">\{render_sci_text("*{D}_{50} = \{fmt_fixed(stats.d50_nm, 1)} nm (N=\{stats.count})")}</text>\n",
  )
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(0.0, y_hi, target_count=5, minor_subdivisions=2),
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">Equivalent Diameter (nm)</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">Count</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}
