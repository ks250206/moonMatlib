///|
/// Publication-quality Nature/ACS SVG plotters for:
/// - Parratt XRR / NRR log-reflectivity `log10(R)` vs `q_z` + SLD depth profile `SLD(z)`
/// - XRD 2D Reciprocal Space Mapping (RSM) false-color heatmap with epitaxial relaxation lines

///|
#derive(Eq, Debug)
pub(all) enum ColorMap {
  Viridis
  Inferno
  GwyddionGold
  Grayscale
}

///|
fn lerp_d(a : Double, b : Double, t : Double) -> Double {
  a + (b - a) * t
}

///|
/// Samples a perceptually uniform scientific colormap at normalized value `t in [0, 1]`.
pub fn sample_colormap_hex(cmap : ColorMap, t_in : Double) -> String {
  let t = if t_in < 0.0 { 0.0 } else if t_in > 1.0 { 1.0 } else { t_in }
  let stops : Array[(Double, Int32, Int32, Int32)] = match cmap {
    Viridis =>
      [
        (0.0, 68, 1, 84),
        (0.25, 59, 82, 139),
        (0.5, 33, 145, 140),
        (0.75, 94, 201, 98),
        (1.0, 253, 231, 37),
      ]
    Inferno =>
      [
        (0.0, 0, 0, 4),
        (0.25, 87, 16, 110),
        (0.5, 188, 55, 84),
        (0.75, 249, 142, 9),
        (1.0, 252, 255, 164),
      ]
    GwyddionGold =>
      [
        (0.0, 20, 8, 2),
        (0.30, 112, 42, 8),
        (0.62, 206, 118, 24),
        (0.85, 248, 200, 88),
        (1.0, 255, 252, 224),
      ]
    Grayscale => [(0.0, 10, 10, 10), (1.0, 248, 248, 248)]
  }
  for i = 0; i + 1 < stops.length(); i = i + 1 {
    let (t0, r0, g0, b0) = stops[i]
    let (t1, r1, g1, b1) = stops[i + 1]
    if t >= t0 && t <= t1 {
      let u = if t1 > t0 { (t - t0) / (t1 - t0) } else { 0.0 }
      return rgb_to_hex(
        clamp_byte(lerp_d(r0.to_double(), r1.to_double(), u)),
        clamp_byte(lerp_d(g0.to_double(), g1.to_double(), u)),
        clamp_byte(lerp_d(b0.to_double(), b1.to_double(), u)),
      )
    }
  }
  let (_, rl, gl, bl) = stops[stops.length() - 1]
  rgb_to_hex(rl, gl, bl)
}

///|
/// Configuration for XRR/NRR reflectometry plotting.
#derive(Debug)
pub struct XrrPlotConfig {
  style : PlotStyle
  title : String
  /// Plot `R * q_z^4` (Porod representation) instead of `log10(R)`.
  porod_q4 : Bool
  /// Optional SLD depth profile drawn as a clean inset box in the top-right corner!
  sld_inset : @xrr.SldProfile?
}

///|
pub fn XrrPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  porod_q4~ : Bool = false,
  sld_inset~ : @xrr.SldProfile? = None,
) -> XrrPlotConfig {
  { style: PlotStyle::from_preset(preset), title, porod_q4, sld_inset, }
}

///|
/// Renders a publication-quality XRR / NRR reflectometry fit plot (`log10(R)` vs `q_z`)
/// with an optional embedded SLD depth profile inset.
pub fn render_xrr_svg(
  fit : @xrr.ReflectivityFitResult,
  config~ : XrrPlotConfig = XrrPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = fit.qz.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let x_min = fit.qz[0]
  let x_max = fit.qz[n - 1]
  let y_obs : Array[Double] = Array::make(n, 0.0)
  let y_calc : Array[Double] = Array::make(n, 0.0)
  let mut y_min = 1.0e9
  let mut y_max = -1.0e9
  for i = 0; i < n; i = i + 1 {
    let ro = if fit.r_obs[i] > 1.0e-12 { fit.r_obs[i] } else { 1.0e-12 }
    let rc = if fit.r_calc[i] > 1.0e-12 { fit.r_calc[i] } else { 1.0e-12 }
    let q = fit.qz[i]
    let q4 = q * q * q * q
    let yo = if config.porod_q4 {
      @math.log10(ro * q4 + 1.0e-16)
    } else {
      @math.log10(ro)
    }
    let yc = if config.porod_q4 {
      @math.log10(rc * q4 + 1.0e-16)
    } else {
      @math.log10(rc)
    }
    y_obs[i] = yo
    y_calc[i] = yc
    if yo < y_min {
      y_min = yo
    }
    if yo > y_max {
      y_max = yo
    }
    if yc < y_min {
      y_min = yc
    }
    if yc > y_max {
      y_max = yc
    }
  }
  let y_lo = y_min.floor() - 0.3
  let y_hi = y_max.ceil() + 0.4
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
  draw_open_circles(
    buf,
    amap,
    fit.qz,
    y_obs,
    style.palette.obs,
    radius=1.05,
    stroke_width=0.5,
    max_markers=180,
  )
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, fit.qz, y_calc)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.15\"/>\n",
  )
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )

  // Optional embedded SLD(z) depth-profile inset (top-right inside plot!)
  match config.sld_inset {
    Some(sld) if sld.z_angstrom.length() >= 2 => {
      let iw = rect.w * 0.40
      let ih = rect.h * 0.36
      let ix = rect.x + rect.w - iw - 6.0
      let iy = rect.y + 6.0
      buf.write_string(
        "<rect x=\"\{fmt_fixed(ix, 2)}\" y=\"\{fmt_fixed(iy, 2)}\" width=\"\{fmt_fixed(iw, 2)}\" height=\"\{fmt_fixed(ih, 2)}\" fill=\"#FFFFFF\" fill-opacity=\"0.94\" stroke=\"#64748B\" stroke-width=\"0.55\"/>\n",
      )
      let z_min = sld.z_angstrom[0]
      let z_max = sld.z_angstrom[sld.z_angstrom.length() - 1]
      let mut s_min = sld.sld_real[0]
      let mut s_max = sld.sld_real[0]
      for v in sld.sld_real {
        if v < s_min {
          s_min = v
        }
        if v > s_max {
          s_max = v
        }
      }
      let sp = if s_max - s_min > 1.0e-6 { s_max - s_min } else { 1.0 }
      let ir : PlotRect = {
        x: ix + 4.0,
        y: iy + 9.0,
        w: iw - 8.0,
        h: ih - 14.0,
      }
      let imap : AxisMap = {
        rect: ir,
        x_min: z_min,
        x_max: z_max,
        y_min: s_min - 0.1 * sp,
        y_max: s_max + 0.12 * sp,
        invert_x: false,
      }
      buf.write_string(
        "<polyline points=\"\{polyline_str(imap, sld.z_angstrom, sld.sld_real)}\" fill=\"none\" stroke=\"\{style.palette.residual}\" stroke-width=\"0.9\"/>\n",
      )
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(ix + 0.5 * iw, 2)}\" y=\"\{fmt_fixed(iy + 7.2, 2)}\" text-anchor=\"middle\">\{render_sci_text("SLD(*{z}) (10^{-6} Å^{-2})")}</text>\n",
      )
    }
    _ => ()
  }

  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("*{q}_{z} (Å^{-1})")}</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  let y_lbl = if config.porod_q4 {
    "log_{10}(*{R}·*{q}_{z}^{4})"
  } else {
    "log_{10} *{R}"
  }
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">\{render_sci_text(y_lbl)}</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Configuration for 2D XRD Reciprocal Space Mapping (RSM) plotting.
#derive(Debug)
pub struct RsmPlotConfig {
  style : PlotStyle
  title : String
  colormap : ColorMap
  log_scale : Bool
  /// Optional epitaxial relaxation overlay (draws pseudomorphic & fully-relaxed reference lines).
  strain_overlay : @xrd.EpitaxialStrainResult?
}

///|
pub fn RsmPlotConfig::default(
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  colormap~ : ColorMap = Inferno,
  log_scale~ : Bool = true,
  strain_overlay~ : @xrd.EpitaxialStrainResult? = None,
) -> RsmPlotConfig {
  {
    style: PlotStyle::from_preset(preset),
    title,
    colormap,
    log_scale,
    strain_overlay,
  }
}

///|
/// Renders a publication-quality 2D XRD Reciprocal Space Map (RSM) heatmap with colorbar
/// and optional epitaxial pseudomorphic / relaxed reference lines.
pub fn render_rsm_svg(
  rsm : @xrd.RsmMap,
  config~ : RsmPlotConfig = RsmPlotConfig::default(),
) -> String {
  let style = config.style
  let buf = StringBuilder()
  svg_begin(buf, style)
  let nx = rsm.nx()
  let nz = rsm.nz()
  if nx < 2 || nz < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let qx_min = rsm.qx[0]
  let qx_max = rsm.qx[nx - 1]
  let qz_min = rsm.qz[0]
  let qz_max = rsm.qz[nz - 1]

  let mut v_min = 1.0e30
  let mut v_max = -1.0e30
  let vals : Array[Double] = Array::make(nx * nz, 0.0)
  for idx = 0; idx < nx * nz; idx = idx + 1 {
    let raw = rsm.intensity[idx]
    let v = if config.log_scale {
      @math.log10(if raw > 1.0e-3 { raw } else { 1.0e-3 })
    } else {
      raw
    }
    vals[idx] = v
    if v < v_min {
      v_min = v
    }
    if v > v_max {
      v_max = v
    }
  }
  let v_span = if v_max - v_min > 1.0e-9 { v_max - v_min } else { 1.0 }

  let top_m = if config.title.is_empty() { 10.0 } else { 18.0 }
  let cb_w = 24.0
  let rect : PlotRect = {
    x: 38.0,
    y: top_m,
    w: style.width_pt - 46.0 - cb_w,
    h: style.height_pt - top_m - 26.0,
  }
  let amap : AxisMap = {
    rect,
    x_min: qx_min,
    x_max: qx_max,
    y_min: qz_min,
    y_max: qz_max,
    invert_x: false,
  }
  if !config.title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(config.title)}</text>\n",
    )
  }

  // Render 2D heatmap cells (downsample cleanly if > 80x80 to keep SVG compact)
  let step_x = if nx > 72 { nx / 72 } else { 1 }
  let step_z = if nz > 72 { nz / 72 } else { 1 }
  let cell_w = rect.w * step_x.to_double() / nx.to_double() + 0.35
  let cell_h = rect.h * step_z.to_double() / nz.to_double() + 0.35
  let mut iz = 0
  while iz < nz {
    let mut ix = 0
    while ix < nx {
      let t = (vals[iz * nx + ix] - v_min) / v_span
      let col = sample_colormap_hex(config.colormap, t)
      let sx = rect.x + ix.to_double() / nx.to_double() * rect.w
      let sy = rect.y +
        rect.h -
        (iz + step_z).to_double() / nz.to_double() * rect.h
      buf.write_string(
        "<rect x=\"\{fmt_fixed(sx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" width=\"\{fmt_fixed(cell_w, 2)}\" height=\"\{fmt_fixed(cell_h, 2)}\" fill=\"\{col}\"/>\n",
      )
      ix += step_x
    }
    iz += step_z
  }

  // Optional pseudomorphic & fully-relaxed reference lines
  match config.strain_overlay {
    Some(st) => {
      let ((px0, pz0), (px1, pz1)) = st.pseudomorphic_line
      let ((rx0, rz0), (rx1, rz1)) = st.relaxed_line
      buf.write_string(
        "<line x1=\"\{fmt_fixed(amap.sx(px0), 2)}\" y1=\"\{fmt_fixed(amap.sy(pz0), 2)}\" x2=\"\{fmt_fixed(amap.sx(px1), 2)}\" y2=\"\{fmt_fixed(amap.sy(pz1), 2)}\" stroke=\"#FFFFFF\" stroke-width=\"0.75\" stroke-dasharray=\"2.5,2\"/>\n",
      )
      buf.write_string(
        "<line x1=\"\{fmt_fixed(amap.sx(rx0), 2)}\" y1=\"\{fmt_fixed(amap.sy(rz0), 2)}\" x2=\"\{fmt_fixed(amap.sx(rx1), 2)}\" y2=\"\{fmt_fixed(amap.sy(rz1), 2)}\" stroke=\"#38BDF8\" stroke-width=\"0.75\" stroke-dasharray=\"3,1.5\"/>\n",
      )
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(rect.x + 4.0, 2)}\" y=\"\{fmt_fixed(rect.y + 10.0, 2)}\" fill=\"#FFFFFF\">R = \{fmt_fixed(st.relaxation_pct, 1)}%</text>\n",
      )
    }
    None => ()
  }

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(qx_min, qx_max, target_count=4, minor_subdivisions=2),
    compute_nice_ticks(qz_min, qz_max, target_count=5, minor_subdivisions=2),
  )

  // Colorbar on right
  let cbx = rect.x + rect.w + 5.0
  let cb_bar_w = 6.5
  let n_cb = 36
  let seg_h = rect.h / n_cb.to_double() + 0.25
  for k = 0; k < n_cb; k = k + 1 {
    let t = k.to_double() / (n_cb - 1).to_double()
    let sy = rect.y + rect.h - (k + 1).to_double() / n_cb.to_double() * rect.h
    buf.write_string(
      "<rect x=\"\{fmt_fixed(cbx, 2)}\" y=\"\{fmt_fixed(sy, 2)}\" width=\"\{fmt_fixed(cb_bar_w, 2)}\" height=\"\{fmt_fixed(seg_h, 2)}\" fill=\"\{sample_colormap_hex(config.colormap, t)}\"/>\n",
    )
  }
  buf.write_string(
    "<rect x=\"\{fmt_fixed(cbx, 2)}\" y=\"\{fmt_fixed(rect.y, 2)}\" width=\"\{fmt_fixed(cb_bar_w, 2)}\" height=\"\{fmt_fixed(rect.h, 2)}\" fill=\"none\" stroke=\"\{style.palette.frame}\" stroke-width=\"0.55\"/>\n",
  )
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(cbx + cb_bar_w + 2.0, 2)}\" y=\"\{fmt_fixed(rect.y + 5.5, 2)}\">\{fmt_fixed(v_max, 1)}</text>\n",
  )
  buf.write_string(
    "<text class=\"ann-text\" x=\"\{fmt_fixed(cbx + cb_bar_w + 2.0, 2)}\" y=\"\{fmt_fixed(rect.y + rect.h, 2)}\">\{fmt_fixed(v_min, 1)}</text>\n",
  )

  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text("*{Q}_{x} (Å^{-1})")}</text>\n",
  )
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"11.0\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 11.0 \{fmt_fixed(yl_y, 2)})\">\{render_sci_text("*{Q}_{z} (Å^{-1})")}</text>\n",
  )
  buf.write_string("</svg>\n")
  buf.to_string()
}
