///|
/// Publication-quality SVG plotting foundation designed for Nature, ACS, Science,
/// and Physical Review journal specifications (exact physical mm -> pt dimensions,
/// colorblind-safe NPG/Okabe-Ito palettes, inward major/minor ticks, Heckbert nice
/// numbers, and scientific `<tspan>` typography).

///|
/// Exact PostScript point conversion: `1 mm = 72 / 25.4 pt`.
pub const MM_TO_PT : Double = 2.834645669291339

///|
/// Error variants raised when plotting inputs fail structural or domain validation.
#derive(Eq, Debug)
pub(all) suberror PlotError {
  InvalidInput(String)
}

///|
pub impl Show for PlotError with fn output(self, logger) {
  match self {
    InvalidInput(msg) => logger.write_string("InvalidInput(\{msg})")
  }
}

///|
/// Journal layout presets matching official publisher single- and double-column widths.
#derive(Eq, Debug)
pub(all) enum JournalPreset {
  NatureSingle // 89 mm x 72 mm
  NatureDouble // 183 mm x 88 mm
  AcsSingle // 84.7 mm (3.33 in) x 68 mm
  AcsDouble // 177.8 mm (7.0 in) x 86 mm
  Presentation // 160 mm x 105 mm
  Custom(Double, Double) // (width_mm, height_mm)
}

///|
/// Colorblind-safe scientific color palette.
#derive(Eq, Debug)
pub struct Palette {
  background : String
  frame : String
  text : String
  muted : String
  obs : String
  calc : String
  residual : String
  baseline : String
  series : Array[String]
}

///|
/// Nature Publishing Group (NPG) inspired colorblind-safe palette.
pub fn Palette::nature() -> Palette {
  {
    background: "#FFFFFF",
    frame: "#1A1A1A",
    text: "#1A1A1A",
    muted: "#6B7280",
    obs: "#2B2D42",
    calc: "#E64B35",
    residual: "#3C5488",
    baseline: "#7A8288",
    series: [
      "#00A087", // NPG Teal
       "#3C5488", // NPG Steel Blue
       "#F39B7F", // NPG Coral
       "#8491B4", // NPG Periwinkle
       "#4DBBD5", // NPG Cyan
       "#7E6148", // NPG Umber
       "#91D1C2", // NPG Mint
       "#DC0000", // NPG Crimson
    ],
  }
}

///|
/// Okabe-Ito universal colorblind-safe palette (popular in ACS & Physical Review).
pub fn Palette::acs() -> Palette {
  {
    background: "#FFFFFF",
    frame: "#111111",
    text: "#111111",
    muted: "#595959",
    obs: "#222222",
    calc: "#D55E00",
    residual: "#0072B2",
    baseline: "#7F7F7F",
    series: [
      "#0072B2", // Blue
       "#009E73", // Bluish Green
       "#E69F00", // Orange
       "#CC79A7", // Reddish Purple
       "#56B4E9", // Sky Blue
       "#D55E00", // Vermilion
       "#8C564B", // Brown
       "#332288", // Indigo
    ],
  }
}

///|
pub fn Palette::series_color(self : Palette, idx : Int32) -> String {
  if self.series.is_empty() {
    self.calc
  } else {
    self.series[idx % self.series.length()]
  }
}

///|
/// Complete visual style configuration derived from a `JournalPreset`.
#derive(Debug)
pub struct PlotStyle {
  width_mm : Double
  height_mm : Double
  width_pt : Double
  height_pt : Double
  font_family : String
  tick_font_pt : Double
  label_font_pt : Double
  title_font_pt : Double
  legend_font_pt : Double
  annotation_font_pt : Double
  panel_label_pt : Double
  frame_stroke_pt : Double
  tick_major_len_pt : Double
  tick_minor_len_pt : Double
  data_stroke_pt : Double
  palette : Palette
  acs_panel_parens : Bool
}

///|
pub fn PlotStyle::from_preset(
  preset : JournalPreset,
  palette~ : Palette? = None,
) -> PlotStyle {
  let (
    w_mm,
    h_mm,
    tick_pt,
    label_pt,
    title_pt,
    leg_pt,
    ann_pt,
    pnl_pt,
    pal,
    parens,
  ) = match preset {
    NatureSingle =>
      (89.0, 72.0, 6.8, 7.8, 8.2, 6.4, 6.0, 9.5, Palette::nature(), false)
    NatureDouble =>
      (183.0, 88.0, 7.5, 8.5, 9.0, 7.0, 6.5, 10.5, Palette::nature(), false)
    AcsSingle =>
      (84.7, 68.0, 6.6, 7.6, 8.0, 6.2, 5.8, 9.0, Palette::acs(), true)
    AcsDouble =>
      (177.8, 86.0, 7.4, 8.4, 8.8, 6.9, 6.4, 10.0, Palette::acs(), true)
    Presentation =>
      (160.0, 105.0, 9.0, 10.5, 11.5, 8.5, 8.0, 12.0, Palette::nature(), false)
    Custom(w, h) =>
      (w, h, 7.2, 8.2, 8.8, 6.8, 6.2, 10.0, Palette::nature(), false)
  }
  let eff_pal = match palette {
    Some(p) => p
    None => pal
  }
  {
    width_mm: w_mm,
    height_mm: h_mm,
    width_pt: w_mm * MM_TO_PT,
    height_pt: h_mm * MM_TO_PT,
    font_family: "'Helvetica Neue', Arial, Helvetica, sans-serif",
    tick_font_pt: tick_pt,
    label_font_pt: label_pt,
    title_font_pt: title_pt,
    legend_font_pt: leg_pt,
    annotation_font_pt: ann_pt,
    panel_label_pt: pnl_pt,
    frame_stroke_pt: 0.75,
    tick_major_len_pt: 3.4,
    tick_minor_len_pt: 1.8,
    data_stroke_pt: 1.0,
    palette: eff_pal,
    acs_panel_parens: parens,
  }
}

///|
/// XML-escapes text for safe inclusion in SVG `<text>` and attributes.
pub fn xml_escape(s : String) -> String {
  let buf = StringBuilder()
  for ch in s {
    match ch {
      '&' => buf.write_string("&amp;")
      '<' => buf.write_string("&lt;")
      '>' => buf.write_string("&gt;")
      '"' => buf.write_string("&quot;")
      '\'' => buf.write_string("&#39;")
      _ => buf.write_char(ch)
    }
  }
  buf.to_string()
}

///|
/// Converts compact scientific markup into SVG `<tspan>` elements:
/// - `_{sub}` -> subscript
/// - `^{sup}` -> superscript
/// - `*{ital}` -> italic
/// Plain text without markup is XML-escaped verbatim.
pub fn render_sci_text(s : String) -> String {
  let chars = s.to_array()
  let n = chars.length()
  let buf = StringBuilder()
  let mut i = 0
  while i < n {
    if i + 2 < n &&
      (chars[i] == '_' || chars[i] == '^' || chars[i] == '*') &&
      chars[i + 1] == '{' {
      let kind = chars[i]
      let mut j = i + 2
      let inner = StringBuilder()
      while j < n && chars[j] != '}' {
        inner.write_char(chars[j])
        j += 1
      }
      if j < n && chars[j] == '}' {
        let esc = xml_escape(inner.to_string())
        if kind == '_' {
          buf.write_string(
            "<tspan dy=\"1.5\" font-size=\"72%\">\{esc}</tspan><tspan dy=\"-1.5\">&#8203;</tspan>",
          )
        } else if kind == '^' {
          buf.write_string(
            "<tspan dy=\"-2.0\" font-size=\"72%\">\{esc}</tspan><tspan dy=\"2.0\">&#8203;</tspan>",
          )
        } else {
          buf.write_string("<tspan font-style=\"italic\">\{esc}</tspan>")
        }
        i = j + 1
        continue
      }
    }
    let ch = chars[i]
    match ch {
      '&' => buf.write_string("&amp;")
      '<' => buf.write_string("&lt;")
      '>' => buf.write_string("&gt;")
      '"' => buf.write_string("&quot;")
      '\'' => buf.write_string("&#39;")
      _ => buf.write_char(ch)
    }
    i += 1
  }
  buf.to_string()
}

///|
/// Formats a floating-point number with exactly `decimals` fractional digits (for compact SVG coords & stats).
pub fn fmt_fixed(v : Double, decimals : Int32) -> String {
  if v.is_nan() {
    return "0"
  }
  let d = if decimals < 0 { 0 } else if decimals > 6 { 6 } else { decimals }
  let neg = v < 0.0
  let av = if neg { -v } else { v }
  let mut factor = 1.0
  for _i = 0; _i < d; _i = _i + 1 {
    factor *= 10.0
  }
  let scaled = (av * factor + 0.5).floor().to_int64()
  if scaled == 0L {
    if d == 0 {
      return "0"
    }
    let z = StringBuilder()
    z.write_string("0.")
    for _i = 0; _i < d; _i = _i + 1 {
      z.write_char('0')
    }
    return z.to_string()
  }
  let f_int = factor.to_int64()
  let int_part = scaled / f_int
  let frac_part = scaled % f_int
  let buf = StringBuilder()
  if neg {
    buf.write_char('-')
  }
  buf.write_string(int_part.to_string())
  if d > 0 {
    buf.write_char('.')
    let fs = frac_part.to_string()
    for _i = fs.length(); _i < d; _i = _i + 1 {
      buf.write_char('0')
    }
    buf.write_string(fs)
  }
  buf.to_string()
}

///|
/// Formats an axis tick value cleanly (stripping redundant trailing zeros and avoiding `-0`).
pub fn fmt_tick(v : Double, step : Double) -> String {
  let clean = if v.abs() < step * 1.0e-6 { 0.0 } else { v }
  let abs_step = step.abs()
  let decimals = if abs_step >= 1.0 - 1.0e-9 {
    0
  } else {
    // Enough decimals to resolve the step (0.1 -> 1, 0.02 -> 2, 2e-4 -> 4), capped at
    // fmt_fixed's maximum of 6.
    let d = (-@math.log10(abs_step) - 1.0e-9).ceil().to_int()
    if d > 6 {
      6
    } else if d < 1 {
      1
    } else {
      d
    }
  }
  let s = fmt_fixed(clean, decimals)
  if decimals == 0 {
    return s
  }
  // Trim trailing zeros after decimal point
  let chars = s.to_array()
  let mut end = chars.length()
  while end > 0 && chars[end - 1] == '0' {
    end -= 1
  }
  if end > 0 && chars[end - 1] == '.' {
    end -= 1
  }
  let buf = StringBuilder()
  for i = 0; i < end; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
fn nice_number(range : Double, round_val : Bool) -> Double {
  if range <= 0.0 || range.is_nan() || range.is_inf() {
    return 1.0
  }
  let exp = @math.log10(range).floor()
  let pow10 = @math.pow(10.0, exp)
  let frac = range / pow10
  let nice_frac = if round_val {
    if frac < 1.5 {
      1.0
    } else if frac < 3.0 {
      2.0
    } else if frac < 7.0 {
      5.0
    } else {
      10.0
    }
  } else if frac <= 1.0 {
    1.0
  } else if frac <= 2.0 {
    2.0
  } else if frac <= 5.0 {
    5.0
  } else {
    10.0
  }
  nice_frac * pow10
}

///|
/// Computed axis tick layout using Heckbert's "Nice Numbers" algorithm.
#derive(Debug)
pub struct AxisTicks {
  major : Array[Double]
  minor : Array[Double]
  step : Double
}

///|
/// Generates publication-grade major and minor tick positions inside `[min_val, max_val]`.
pub fn compute_nice_ticks(
  min_val : Double,
  max_val : Double,
  target_count~ : Int32 = 6,
  minor_subdivisions~ : Int32 = 4,
) -> AxisTicks {
  let lo = if min_val < max_val { min_val } else { max_val }
  let hi = if min_val < max_val { max_val } else { min_val }
  let span = hi - lo
  let mag = if lo.abs() > hi.abs() { lo.abs() } else { hi.abs() }
  if span <= 0.0 || span <= mag * 1.0e-15 {
    return { major: [lo], minor: [], step: 1.0, }
  }
  let cnt = if target_count < 2 { 2 } else { target_count }
  let range = nice_number(span, false)
  let step = nice_number(range / (cnt - 1).to_double(), true)
  // A step below the floating-point resolution of the values cannot advance `t += step`.
  if step <= mag * 1.0e-13 {
    return { major: [lo], minor: [], step, }
  }
  let first = (lo / step).ceil() * step
  let major : Array[Double] = []
  let mut t = first
  let eps = step * 1.0e-6
  while t <= hi + eps && major.length() < 32 {
    if t >= lo - eps {
      major.push(if t.abs() < eps { 0.0 } else { t })
    }
    t += step
  }
  // Minor ticks
  let minor : Array[Double] = []
  if minor_subdivisions >= 2 {
    let sub = step / minor_subdivisions.to_double()
    let m_first = (lo / sub).ceil() * sub
    let mut mt = m_first
    let m_eps = sub * 1.0e-4
    let mut n_iter = 0
    while mt <= hi + m_eps && minor.length() < 160 && n_iter < 1024 {
      n_iter += 1
      let mut is_maj = false
      for mj in major {
        if (mt - mj).abs() < m_eps {
          is_maj = true
          break
        }
      }
      if !is_maj && mt >= lo - m_eps {
        minor.push(mt)
      }
      mt += sub
    }
  }
  { major, minor, step, }
}

///|
/// Rectangular plotting region in SVG point coordinates.
#derive(Debug)
pub struct PlotRect {
  x : Double
  y : Double
  w : Double
  h : Double
}

///|
/// Linear coordinate mapper for a `PlotRect`, supporting inverted x-axis (for XPS binding energy).
#derive(Debug)
pub struct AxisMap {
  rect : PlotRect
  x_min : Double
  x_max : Double
  y_min : Double
  y_max : Double
  invert_x : Bool
}

///|
pub fn AxisMap::sx(self : AxisMap, x : Double) -> Double {
  let span = self.x_max - self.x_min
  let mag = if self.x_min.abs() > self.x_max.abs() {
    self.x_min.abs()
  } else {
    self.x_max.abs()
  }
  let t = if span.abs() > 0.0 && span.abs() > 1.0e-15 * mag {
    (x - self.x_min) / span
  } else {
    0.5
  }
  let u = if self.invert_x { 1.0 - t } else { t }
  self.rect.x + u * self.rect.w
}

///|
pub fn AxisMap::sy(self : AxisMap, y : Double) -> Double {
  let span = self.y_max - self.y_min
  let mag = if self.y_min.abs() > self.y_max.abs() {
    self.y_min.abs()
  } else {
    self.y_max.abs()
  }
  let t = if span.abs() > 0.0 && span.abs() > 1.0e-15 * mag {
    (y - self.y_min) / span
  } else {
    0.5
  }
  self.rect.y + (1.0 - t) * self.rect.h
}

///|
/// Builds a compact SVG polyline path string `M x0 y0 L x1 y1 ...`.
pub fn build_polyline_path(
  amap : AxisMap,
  xs : Array[Double],
  ys : Array[Double],
) -> String {
  let buf = StringBuilder()
  let n = xs.length()
  for i = 0; i < n; i = i + 1 {
    let px = fmt_fixed(amap.sx(xs[i]), 2)
    let py = fmt_fixed(amap.sy(ys[i]), 2)
    if i == 0 {
      buf.write_string("M\{px} \{py}")
    } else {
      buf.write_string("L\{px} \{py}")
    }
  }
  buf.to_string()
}

///|
/// Builds a closed SVG polygon path between an upper curve `y_top` and a lower curve `y_bot`
/// (used to shade XPS deconvolved peaks directly atop a Shirley/Tougaard baseline, or XRD phase areas).
pub fn build_band_path(
  amap : AxisMap,
  xs : Array[Double],
  y_top : Array[Double],
  y_bot : Array[Double],
) -> String {
  let buf = StringBuilder()
  let n = xs.length()
  if n == 0 {
    return ""
  }
  for i = 0; i < n; i = i + 1 {
    let px = fmt_fixed(amap.sx(xs[i]), 2)
    let py = fmt_fixed(amap.sy(y_top[i]), 2)
    if i == 0 {
      buf.write_string("M\{px} \{py}")
    } else {
      buf.write_string("L\{px} \{py}")
    }
  }
  for i = n - 1; i >= 0; i = i - 1 {
    let px = fmt_fixed(amap.sx(xs[i]), 2)
    let py = fmt_fixed(amap.sy(y_bot[i]), 2)
    buf.write_string("L\{px} \{py}")
  }
  buf.write_char('Z')
  buf.to_string()
}

///|
/// Writes the opening `<svg ...>` header, embedded publication CSS, and white canvas background.
pub fn svg_begin(buf : StringBuilder, style : PlotStyle) -> Unit {
  let w_mm = fmt_fixed(style.width_mm, 2)
  let h_mm = fmt_fixed(style.height_mm, 2)
  let w_pt = fmt_fixed(style.width_pt, 2)
  let h_pt = fmt_fixed(style.height_pt, 2)
  buf.write_string(
    "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"\{w_mm}mm\" height=\"\{h_mm}mm\" viewBox=\"0 0 \{w_pt} \{h_pt}\">\n",
  )
  buf.write_string("<style>\n")
  buf.write_string("  text { font-family: \{style.font_family}; }\n")
  // Default text color only for <text> without an explicit `fill` attribute: a plain
  // `text { fill }` rule would override per-element presentation attributes in browsers
  // (e.g. white SAED/AFM annotations would render dark).
  buf.write_string("  text:not([fill]) { fill: \{style.palette.text}; }\n")
  buf.write_string(
    "  .axis-frame { fill: none; stroke: \{style.palette.frame}; stroke-width: \{fmt_fixed(style.frame_stroke_pt, 2)}; shape-rendering: crispEdges; }\n",
  )
  buf.write_string(
    "  .tick-major { stroke: \{style.palette.frame}; stroke-width: 0.65; shape-rendering: crispEdges; }\n",
  )
  buf.write_string(
    "  .tick-minor { stroke: \{style.palette.frame}; stroke-width: 0.45; shape-rendering: crispEdges; }\n",
  )
  buf.write_string(
    "  .tick-label { font-size: \{fmt_fixed(style.tick_font_pt, 2)}px; }\n",
  )
  buf.write_string(
    "  .axis-label { font-size: \{fmt_fixed(style.label_font_pt, 2)}px; font-weight: 500; }\n",
  )
  buf.write_string(
    "  .plot-title { font-size: \{fmt_fixed(style.title_font_pt, 2)}px; font-weight: 700; }\n",
  )
  buf.write_string(
    "  .legend-text { font-size: \{fmt_fixed(style.legend_font_pt, 2)}px; }\n",
  )
  buf.write_string(
    "  .ann-text { font-size: \{fmt_fixed(style.annotation_font_pt, 2)}px; }\n",
  )
  buf.write_string(
    "  .panel-label { font-size: \{fmt_fixed(style.panel_label_pt, 2)}px; font-weight: 700; }\n",
  )
  buf.write_string("</style>\n")
  buf.write_string(
    "<rect x=\"0\" y=\"0\" width=\"\{w_pt}\" height=\"\{h_pt}\" fill=\"\{style.palette.background}\"/>\n",
  )
}

///|
/// Draws a 4-sided closed publication frame with inward major/minor ticks on all 4 sides,
/// optional bottom x-tick labels, and optional left y-tick labels.
pub fn draw_frame_and_ticks(
  buf : StringBuilder,
  amap : AxisMap,
  style : PlotStyle,
  x_ticks : AxisTicks,
  y_ticks : AxisTicks,
  show_x_labels~ : Bool = true,
  show_y_labels~ : Bool = true,
  show_top_ticks~ : Bool = true,
  show_right_ticks~ : Bool = true,
  y_scale_divisor~ : Double = 1.0,
) -> Unit {
  let r = amap.rect
  let x0 = fmt_fixed(r.x, 2)
  let y0 = fmt_fixed(r.y, 2)
  let w = fmt_fixed(r.w, 2)
  let h = fmt_fixed(r.h, 2)
  let y_bot = r.y + r.h
  let x_right = r.x + r.w
  let maj = style.tick_major_len_pt
  let min_l = style.tick_minor_len_pt
  // X major ticks (bottom & top, inward)
  for xv in x_ticks.major {
    let sx = amap.sx(xv)
    if sx < r.x - 0.5 || sx > x_right + 0.5 {
      continue
    }
    let sxs = fmt_fixed(sx, 2)
    buf.write_string(
      "<line class=\"tick-major\" x1=\"\{sxs}\" y1=\"\{fmt_fixed(y_bot, 2)}\" x2=\"\{sxs}\" y2=\"\{fmt_fixed(y_bot - maj, 2)}\"/>\n",
    )
    if show_top_ticks {
      buf.write_string(
        "<line class=\"tick-major\" x1=\"\{sxs}\" y1=\"\{y0}\" x2=\"\{sxs}\" y2=\"\{fmt_fixed(r.y + maj, 2)}\"/>\n",
      )
    }
    if show_x_labels {
      let lbl = fmt_tick(xv, x_ticks.step)
      let ty = fmt_fixed(y_bot + style.tick_font_pt + 2.2, 2)
      buf.write_string(
        "<text class=\"tick-label\" x=\"\{sxs}\" y=\"\{ty}\" text-anchor=\"middle\">\{xml_escape(lbl)}</text>\n",
      )
    }
  }
  // X minor ticks (bottom & top, inward)
  for xv in x_ticks.minor {
    let sx = amap.sx(xv)
    if sx < r.x + 0.2 || sx > x_right - 0.2 {
      continue
    }
    let sxs = fmt_fixed(sx, 2)
    buf.write_string(
      "<line class=\"tick-minor\" x1=\"\{sxs}\" y1=\"\{fmt_fixed(y_bot, 2)}\" x2=\"\{sxs}\" y2=\"\{fmt_fixed(y_bot - min_l, 2)}\"/>\n",
    )
    if show_top_ticks {
      buf.write_string(
        "<line class=\"tick-minor\" x1=\"\{sxs}\" y1=\"\{y0}\" x2=\"\{sxs}\" y2=\"\{fmt_fixed(r.y + min_l, 2)}\"/>\n",
      )
    }
  }
  // Y major ticks (left & right, inward)
  let div = if y_scale_divisor > 0.0 { y_scale_divisor } else { 1.0 }
  for yv in y_ticks.major {
    let sy = amap.sy(yv)
    if sy < r.y - 0.5 || sy > y_bot + 0.5 {
      continue
    }
    let sys = fmt_fixed(sy, 2)
    buf.write_string(
      "<line class=\"tick-major\" x1=\"\{x0}\" y1=\"\{sys}\" x2=\"\{fmt_fixed(r.x + maj, 2)}\" y2=\"\{sys}\"/>\n",
    )
    if show_right_ticks {
      buf.write_string(
        "<line class=\"tick-major\" x1=\"\{fmt_fixed(x_right, 2)}\" y1=\"\{sys}\" x2=\"\{fmt_fixed(x_right - maj, 2)}\" y2=\"\{sys}\"/>\n",
      )
    }
    if show_y_labels {
      let lbl = fmt_tick(yv / div, y_ticks.step / div)
      let tx = fmt_fixed(r.x - 3.2, 2)
      let ty = fmt_fixed(sy + style.tick_font_pt * 0.34, 2)
      buf.write_string(
        "<text class=\"tick-label\" x=\"\{tx}\" y=\"\{ty}\" text-anchor=\"end\">\{xml_escape(lbl)}</text>\n",
      )
    }
  }
  // Y minor ticks
  for yv in y_ticks.minor {
    let sy = amap.sy(yv)
    if sy < r.y + 0.2 || sy > y_bot - 0.2 {
      continue
    }
    let sys = fmt_fixed(sy, 2)
    buf.write_string(
      "<line class=\"tick-minor\" x1=\"\{x0}\" y1=\"\{sys}\" x2=\"\{fmt_fixed(r.x + min_l, 2)}\" y2=\"\{sys}\"/>\n",
    )
    if show_right_ticks {
      buf.write_string(
        "<line class=\"tick-minor\" x1=\"\{fmt_fixed(x_right, 2)}\" y1=\"\{sys}\" x2=\"\{fmt_fixed(x_right - min_l, 2)}\" y2=\"\{sys}\"/>\n",
      )
    }
  }
  // Crisp outer box border drawn last
  buf.write_string(
    "<rect class=\"axis-frame\" x=\"\{x0}\" y=\"\{y0}\" width=\"\{w}\" height=\"\{h}\"/>\n",
  )
}

///|
/// Draws small open-circle observation markers (classic Rietveld / XPS publication style),
/// automatically thinning dense arrays to `max_markers` evenly spaced points for crisp rendering.
pub fn draw_open_circles(
  buf : StringBuilder,
  amap : AxisMap,
  xs : Array[Double],
  ys : Array[Double],
  color : String,
  radius~ : Double = 1.05,
  stroke_width~ : Double = 0.55,
  max_markers~ : Int32 = 260,
) -> Unit {
  let n = xs.length()
  if n == 0 {
    return
  }
  let step = if n > max_markers && max_markers > 0 {
    n / max_markers
  } else {
    1
  }
  let eff_step = if step < 1 { 1 } else { step }
  let rs = fmt_fixed(radius, 2)
  let sw = fmt_fixed(stroke_width, 2)
  buf.write_string(
    "<g fill=\"none\" stroke=\"\{color}\" stroke-width=\"\{sw}\" opacity=\"0.85\">\n",
  )
  let mut i = 0
  while i < n {
    let cx = fmt_fixed(amap.sx(xs[i]), 2)
    let cy = fmt_fixed(amap.sy(ys[i]), 2)
    buf.write_string("  <circle cx=\"\{cx}\" cy=\"\{cy}\" r=\"\{rs}\"/>\n")
    i += eff_step
  }
  buf.write_string("</g>\n")
}

///|
/// Computes a clean power-of-10 divisor `(divisor, exponent)` when `max_abs >= 10000`,
/// e.g. `12500 -> (1000.0, 3)` so the Y-axis reads `0, 2, 4, ..., 12` with `×10³` in the label.
pub fn choose_y_multiplier(max_abs : Double) -> (Double, Int32) {
  if max_abs < 5000.0 {
    return (1.0, 0)
  }
  let exp = @math.log10(max_abs).floor().to_int()
  // Prefer engineering exponents (multiples of 3) when clean
  let e3 = exp / 3 * 3
  let eff_e = if e3 >= 3 { e3 } else { exp }
  (@math.pow(10.0, eff_e.to_double()), eff_e)
}
