///|
/// Publication-quality Nature/ACS SVG plotters for v0.2.0 materials science modules:
/// - Thermodynamics: binary convex hull, equilateral Gibbs ternary phase diagram, 2D E-pH Pourbaix diagram
/// - Electrochemistry: differential capacity dQ/dV, multi-scan cyclic voltammetry, Tafel kinetics
/// - Optics: Tauc bandgap plot with linear tangent extrapolation
/// - Thermal analysis: dual-axis TGA/DTG with step annotations, DSC with enthalpy shading & Tg
/// - Mechanics: engineering stress-strain with 0.2% offset & UTS, 2D directional Young's modulus polar plot
/// - Sorption: gas physisorption isotherm with BET window/badge, BJH mesopore size distribution
/// - Discovery: 2D multi-objective Pareto frontier scatter plot with hypervolume readout

///|
fn v02_plot_rect(
  style : PlotStyle,
  title : String,
  left_m~ : Double = 36.0,
  right_m~ : Double = 10.0,
  bot_m~ : Double = 26.0,
) -> PlotRect {
  let top_m = if title.is_empty() { 10.0 } else { 18.0 }
  {
    x: left_m,
    y: top_m,
    w: style.width_pt - left_m - right_m,
    h: style.height_pt - top_m - bot_m,
  }
}

///|
fn v02_draw_title(buf : StringBuilder, rect : PlotRect, title : String) -> Unit {
  if !title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(title)}</text>\n",
    )
  }
}

///|
fn v02_draw_x_label(
  buf : StringBuilder,
  rect : PlotRect,
  style : PlotStyle,
  label : String,
) -> Unit {
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(rect.x + 0.5 * rect.w, 2)}\" y=\"\{fmt_fixed(style.height_pt - 4.0, 2)}\" text-anchor=\"middle\">\{render_sci_text(label)}</text>\n",
  )
}

///|
fn v02_draw_y_label(
  buf : StringBuilder,
  rect : PlotRect,
  label : String,
  x_pos~ : Double = 11.0,
) -> Unit {
  let yl_y = rect.y + 0.5 * rect.h
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(x_pos, 2)}\" y=\"\{fmt_fixed(yl_y, 2)}\" text-anchor=\"middle\" transform=\"rotate(-90 \{fmt_fixed(x_pos, 2)} \{fmt_fixed(yl_y, 2)})\">\{render_sci_text(label)}</text>\n",
  )
}

///|
/// Strips compact scientific markup tokens (`_{`, `^{`, `*{`, `}`) to estimate visible text width.
fn v02_visible_len(s : String) -> Int32 {
  let cs = s.to_array()
  let n = cs.length()
  let mut count : Int32 = 0
  let mut i = 0
  while i < n {
    if i + 1 < n &&
      (cs[i] == '_' || cs[i] == '^' || cs[i] == '*') &&
      cs[i + 1] == '{' {
      i += 2
      continue
    }
    if cs[i] == '}' {
      i += 1
      continue
    }
    count += 1
    i += 1
  }
  count
}

///|
fn v02_fmt_sci_compact(v : Double) -> String {
  let av = v.abs()
  if av == 0.0 || v.is_nan() || v.is_inf() {
    return "0"
  }
  if av < 0.01 || av >= 10000.0 {
    let exp = @math.log10(av).floor().to_int()
    let mant = v / @math.pow(10.0, exp.to_double())
    "\{fmt_fixed(mant, 2)}×10^{\{exp}}"
  } else if av < 1.0 {
    fmt_fixed(v, 3)
  } else {
    fmt_fixed(v, 2)
  }
}

///|
/// Draws a crisp translucent callout badge with multi-line scientific text.
fn v02_draw_badge(
  buf : StringBuilder,
  rect : PlotRect,
  lines : Array[String],
  style : PlotStyle,
  anchor_right~ : Bool = true,
  anchor_bottom~ : Bool = false,
) -> Unit {
  if lines.is_empty() {
    return
  }
  let mut max_chars : Int32 = 0
  for ln in lines {
    let vl = v02_visible_len(ln)
    if vl > max_chars {
      max_chars = vl
    }
  }
  let char_w = style.annotation_font_pt * 0.54
  let pad_x = 4.0
  let pad_y = 3.2
  let line_h = style.annotation_font_pt * 1.32
  let bw = max_chars.to_double() * char_w + 2.0 * pad_x
  let bh = lines.length().to_double() * line_h + 2.0 * pad_y - 1.5
  let bx = if anchor_right {
    let x = rect.x + rect.w - bw - 4.0
    if x < rect.x + 2.5 {
      rect.x + 2.5
    } else {
      x
    }
  } else {
    rect.x + 4.0
  }
  let by = if anchor_bottom {
    let y = rect.y + rect.h - bh - 4.0
    if y < rect.y + 2.5 {
      rect.y + 2.5
    } else {
      y
    }
  } else {
    rect.y + 4.0
  }
  buf.write_string(
    "<rect x=\"\{fmt_fixed(bx, 2)}\" y=\"\{fmt_fixed(by, 2)}\" width=\"\{fmt_fixed(bw, 2)}\" height=\"\{fmt_fixed(bh, 2)}\" rx=\"1.8\" fill=\"#FFFFFF\" fill-opacity=\"0.88\" stroke=\"#CBD5E1\" stroke-width=\"0.45\"/>\n",
  )
  for k = 0; k < lines.length(); k = k + 1 {
    let ty = by + pad_y + (k + 1).to_double() * line_h - 2.2
    buf.write_string(
      "<text class=\"ann-text\" x=\"\{fmt_fixed(bx + pad_x, 2)}\" y=\"\{fmt_fixed(ty, 2)}\">\{render_sci_text(lines[k])}</text>\n",
    )
  }
}

///|
/// Liang-Barsky line segment clipper against `PlotRect` so reference/fit lines stay cleanly inside the frame.
fn v02_clip_segment_to_rect(
  x1 : Double,
  y1 : Double,
  x2 : Double,
  y2 : Double,
  r : PlotRect,
) -> (Double, Double, Double, Double)? {
  let dx = x2 - x1
  let dy = y2 - y1
  let mut t0 = 0.0
  let mut t1 = 1.0
  let p_arr : FixedArray[Double] = [-dx, dx, -dy, dy]
  let q_arr : FixedArray[Double] = [
    x1 - r.x,
    r.x + r.w - x1,
    y1 - r.y,
    r.y + r.h - y1,
  ]
  for k = 0; k < 4; k = k + 1 {
    let p = p_arr[k]
    let q = q_arr[k]
    if p.abs() < 1.0e-12 {
      if q < 0.0 {
        return None
      }
    } else {
      let t = q / p
      if p < 0.0 {
        if t > t1 {
          return None
        }
        if t > t0 {
          t0 = t
        }
      } else {
        if t < t0 {
          return None
        }
        if t < t1 {
          t1 = t
        }
      }
    }
  }
  if t0 > t1 {
    None
  } else {
    Some((x1 + t0 * dx, y1 + t0 * dy, x1 + t1 * dx, y1 + t1 * dy))
  }
}

///|
fn v02_draw_diamond(
  buf : StringBuilder,
  cx : Double,
  cy : Double,
  r : Double,
  fill : String,
  stroke : String,
  stroke_width : Double,
) -> Unit {
  let pts = "\{fmt_fixed(cx, 2)},\{fmt_fixed(cy - r, 2)} \{fmt_fixed(cx + r, 2)},\{fmt_fixed(cy, 2)} \{fmt_fixed(cx, 2)},\{fmt_fixed(cy + r, 2)} \{fmt_fixed(cx - r, 2)},\{fmt_fixed(cy, 2)}"
  buf.write_string(
    "<polygon points=\"\{pts}\" fill=\"\{fill}\" stroke=\"\{stroke}\" stroke-width=\"\{fmt_fixed(stroke_width, 2)}\"/>\n",
  )
}

///|
/// Greedy bounding-box label placement avoiding overlap with already placed labels and keeping inside `bounds`.
fn v02_place_label(
  placed : Array[(Double, Double, Double, Double)],
  anchor_x : Double,
  anchor_y : Double,
  w : Double,
  h : Double,
  bounds : PlotRect,
  offsets : Array[(Double, Double)],
) -> (Double, Double)? {
  for off in offsets {
    let cx = anchor_x + off.0
    let cy = anchor_y + off.1
    let x0 = cx - 0.5 * w
    let x1 = cx + 0.5 * w
    let y0 = cy - h
    let y1 = cy + 1.0
    if x0 < bounds.x + 1.5 ||
      x1 > bounds.x + bounds.w - 1.5 ||
      y0 < bounds.y + 1.5 ||
      y1 > bounds.y + bounds.h - 1.5 {
      continue
    }
    let mut overlaps = false
    for b in placed {
      if !(x1 + 1.5 < b.0 || x0 - 1.5 > b.2 || y1 + 1.0 < b.1 || y0 - 1.0 > b.3) {
        overlaps = true
        break
      }
    }
    if !overlaps {
      placed.push((x0, y0, x1, y1))
      return Some((cx, cy))
    }
  }
  None
}

///|
/// Returns `hi - lo` when the span is strictly positive and exceeds floating-point
/// cancellation (`1e-15 * max(|lo|, |hi|)`), otherwise returns `fallback`.
fn v02_safe_span(lo : Double, hi : Double, fallback : Double) -> Double {
  let span = hi - lo
  let scale = if lo.abs() > hi.abs() { lo.abs() } else { hi.abs() }
  if span <= 0.0 || span <= 1.0e-15 * scale {
    fallback
  } else {
    span
  }
}

///|
/// Returns `max_val * factor` when `max_val` is finite and strictly positive, otherwise `fallback`.
fn v02_safe_upper(
  max_val : Double,
  factor : Double,
  fallback : Double,
) -> Double {
  if max_val > 0.0 && !max_val.is_nan() && !max_val.is_inf() {
    max_val * factor
  } else {
    fallback
  }
}

///|
fn v02_slice_chars(cs : Array[Char], start : Int32, end : Int32) -> String {
  let buf = StringBuilder()
  for i = start; i < end; i = i + 1 {
    buf.write_char(cs[i])
  }
  buf.to_string()
}

///|
fn v02_strip_suffix(s : String, suffix : String) -> String? {
  if !s.has_suffix(suffix) {
    return None
  }
  let cs = s.to_array()
  let suf_len = suffix.to_array().length()
  if suf_len > cs.length() {
    return None
  }
  Some(v02_slice_chars(cs, 0, cs.length() - suf_len))
}

///|
/// Subscripts chemical stoichiometry digits following an element symbol or closing group
/// delimiter (`)` / `]`) without altering mid-string hyphens or leading coefficients.
fn v02_subscript_formula(formula : String) -> String {
  let cs = formula.to_array()
  let n = cs.length()
  let buf = StringBuilder()
  let mut i = 0
  while i < n {
    let ch = cs[i]
    if ch >= '0' && ch <= '9' {
      let mut j = i
      while j < n && cs[j] >= '0' && cs[j] <= '9' {
        j += 1
      }
      let num = v02_slice_chars(cs, i, j)
      let prev_is_chem = if i > 0 {
        let p = cs[i - 1]
        (p >= 'A' && p <= 'Z') || (p >= 'a' && p <= 'z') || p == ')' || p == ']'
      } else {
        false
      }
      if prev_is_chem {
        buf.write_string("_{\{num}}")
      } else {
        buf.write_string(num)
      }
      i = j
      continue
    }
    buf.write_char(ch)
    i += 1
  }
  buf.to_string()
}

///|
fn v02_format_charge_sup(charge : Int32) -> String {
  if charge == 0 {
    ""
  } else if charge == 1 {
    "^{+}"
  } else if charge == -1 {
    "^{-}"
  } else if charge > 1 {
    "^{\{charge}+}"
  } else {
    "^{\{-charge}-}"
  }
}

///|
/// Formats a chemical species name using its known integer ionic `charge`.
///
/// Strips any trailing charge suffix matching `charge` (e.g. `2-`, `-`, `3+`, `+`, `^2-`,
/// or repeated signs `++`/`--`) before subscripting formula digits, then appends `^{...}`
/// from `charge`. Mid-string hyphens (e.g. `Fe-oxide`) are preserved verbatim.
pub fn v02_species_markup_with_charge(name : String, charge : Int32) -> String {
  if name.contains("_{") || name.contains("^{") {
    return name
  }
  if charge == 0 {
    return v02_subscript_formula(name)
  }
  let suffixes : Array[String] = if charge == 1 {
    ["^1+", "^+", "1+", "+"]
  } else if charge == -1 {
    ["^1-", "^-", "1-", "-"]
  } else if charge > 1 {
    let rep = StringBuilder()
    for _k = 0; _k < charge; _k = _k + 1 {
      rep.write_char('+')
    }
    ["^\{charge}+", "\{charge}+", rep.to_string()]
  } else {
    let m = -charge
    let rep = StringBuilder()
    for _k = 0; _k < m; _k = _k + 1 {
      rep.write_char('-')
    }
    ["^\{m}-", "\{m}-", rep.to_string()]
  }
  let mut base = name
  for suf in suffixes {
    match v02_strip_suffix(name, suf) {
      Some(stripped) => {
        base = stripped
        break
      }
      None => ()
    }
  }
  v02_subscript_formula(base) + v02_format_charge_sup(charge)
}

///|
/// Converts a plain chemical species string (e.g. `Fe2+`, `Fe2O3`, `HFeO2-`, `SO42-`, `Fe-oxide`)
/// into compact scientific markup (`Fe^{2+}`, `Fe_{2}O_{3}`, `HFeO_{2}^{-}`, `SO_{4}^{2-}`,
/// `Fe-oxide`) for `render_sci_text`.
///
/// Disambiguation rules when charge metadata is unavailable:
/// - Existing `_{`/`^{` markup is preserved verbatim.
/// - Only trailing `+` or `-` at the end of the string is treated as an ionic charge
///   (mid-string hyphens like `Fe-oxide` are preserved).
/// - Explicit caret charges (e.g. `VO^2+`, `HFeO2^-`) and repeated signs (`++`, `--`)
///   are parsed directly.
/// - For trailing `<digits><sign>`:
///   - 2+ trailing digits (e.g. `SO42-`, `FeO42-`, `Cr2O72-`): last digit is the ionic
///     charge magnitude (`2-`), preceding digits are the formula subscript (`4`, `7`).
///   - 1 trailing digit: if the prefix is a single element symbol with no digits/parentheses
///     (e.g. `Fe2+`, `Fe3+`, `O2-`), the digit is the ionic charge; for multi-element/grouped
///     ions (e.g. `HFeO2-`, `NO3-`, `Fe(OH)2+`), the digit is a formula subscript with unit charge.
pub fn v02_species_markup(name : String) -> String {
  if name.contains("_{") || name.contains("^{") {
    return name
  }
  let cs = name.to_array()
  let n = cs.length()
  if n == 0 {
    return ""
  }
  let last = cs[n - 1]
  if last != '+' && last != '-' {
    return v02_subscript_formula(name)
  }
  // Count repeated trailing signs (e.g. Fe++, SO4--)
  let mut sign_start = n - 1
  while sign_start > 0 && cs[sign_start - 1] == last {
    sign_start -= 1
  }
  let k_sign = n - sign_start
  if k_sign >= 2 {
    let base_end = if sign_start > 0 && cs[sign_start - 1] == '^' {
      sign_start - 1
    } else {
      sign_start
    }
    let base = v02_slice_chars(cs, 0, base_end)
    return v02_subscript_formula(base) + "^{\{k_sign}\{last}}"
  }
  // Single trailing '+' or '-': inspect contiguous digits right before it.
  let mut d_start = n - 1
  while d_start > 0 && cs[d_start - 1] >= '0' && cs[d_start - 1] <= '9' {
    d_start -= 1
  }
  // Explicit caret notation: e.g. Fe^2+, SO4^2-, HFeO2^-
  if d_start > 0 && cs[d_start - 1] == '^' {
    let base = v02_slice_chars(cs, 0, d_start - 1)
    let sup = v02_slice_chars(cs, d_start, n)
    return v02_subscript_formula(base) + "^{\{sup}}"
  }
  let n_digits = n - 1 - d_start
  if n_digits == 0 {
    let base = v02_slice_chars(cs, 0, n - 1)
    return v02_subscript_formula(base) + "^{\{last}}"
  }
  if n_digits >= 2 {
    let q_ch = cs[n - 2]
    if q_ch >= '1' && q_ch <= '9' {
      let base = v02_slice_chars(cs, 0, n - 2)
      let sup = if q_ch == '1' { "\{last}" } else { "\{q_ch}\{last}" }
      return v02_subscript_formula(base) + "^{\{sup}}"
    }
    let base = v02_slice_chars(cs, 0, n - 1)
    return v02_subscript_formula(base) + "^{\{last}}"
  }
  // n_digits == 1: single digit before trailing sign.
  let d = cs[n - 2]
  let mut n_upper : Int32 = 0
  let mut has_paren_or_digit = false
  for i = 0; i < d_start; i = i + 1 {
    let c = cs[i]
    if c >= 'A' && c <= 'Z' {
      n_upper += 1
    } else if (c >= '0' && c <= '9') ||
      c == '(' ||
      c == ')' ||
      c == '[' ||
      c == ']' {
      has_paren_or_digit = true
    }
  }
  if n_upper == 1 && !has_paren_or_digit {
    let base = v02_slice_chars(cs, 0, d_start)
    let sup = if d == '1' { "\{last}" } else { "\{d}\{last}" }
    v02_subscript_formula(base) + "^{\{sup}}"
  } else {
    let base = v02_slice_chars(cs, 0, n - 1)
    v02_subscript_formula(base) + "^{\{last}}"
  }
}

///|
let v02_pourbaix_palette : FixedArray[String] = [
  "#D9EFEA", // soft NPG teal
   "#DCE6F5", // soft steel blue
   "#FDE4D8", // soft coral
   "#E7E3F6", // soft lavender
   "#D8F1F8", // soft cyan
   "#F7ECCE", // soft amber
   "#E3F2D8", // soft sage
   "#F6DCE6", // soft rose
   "#E5E7EB", // soft slate
   "#E8DEC8", // soft sand
   "#D6F0E0", // soft mint
   "#F4E0CC", // soft apricot
]

///|
fn v02_pourbaix_domain_color(idx : Int32) -> String {
  let k = if idx < 0 { 0 } else { idx % v02_pourbaix_palette.length() }
  v02_pourbaix_palette[k]
}

///|
/// Computes formation energy per atom directly from `PhaseDiagram` element references.
fn v02_phase_formation_energy(
  pd : @thermo.PhaseDiagram,
  entry : @thermo.PhaseEntry,
) -> Double {
  let comp : @composition.Composition = entry.composition
  let mut e_ref = 0.0
  for k = 0; k < pd.elements.length(); k = k + 1 {
    if k < pd.element_refs.length() {
      e_ref += comp.atomic_fraction(pd.elements[k]) * pd.element_refs[k]
    }
  }
  entry.energy_per_atom_ev - e_ref
}

///|
/// Renders a publication-quality binary convex hull (`Delta H_f` vs `x_B`) SVG with
/// solid tie-lines connecting stable ground states, filled circles for stable phases,
/// open diamonds for metastable phases above the hull, and collision-free formula labels.
/// Raises `PlotError::InvalidInput` if `pd` is not strictly a 2-element binary system.
pub fn render_binary_hull_svg(
  pd : @thermo.PhaseDiagram,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String raise PlotError {
  if pd.elements.length() != 2 {
    raise PlotError::InvalidInput(
      "render_binary_hull_svg requires a binary (2-element) phase diagram, got \{pd.elements.length()} elements",
    )
  }
  if pd.entries.is_empty() {
    raise PlotError::InvalidInput(
      "render_binary_hull_svg requires non-empty phase entries",
    )
  }
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let el_a = pd.elements[0]
  let el_b = pd.elements[1]
  let stable_set : Map[Int32, Bool] = Map([])
  for idx in pd.stable_indices {
    stable_set.set(idx, true)
  }

  let pts_x : Array[Double] = []
  let pts_y : Array[Double] = []
  let pts_stable : Array[Bool] = []
  let pts_label : Array[String] = []
  let mut y_min = 0.0
  let mut y_max = 0.0
  for i = 0; i < pd.entries.length(); i = i + 1 {
    let e = pd.entries[i]
    let xb = e.composition.atomic_fraction(el_b)
    let hf = v02_phase_formation_energy(pd, e)
    pts_x.push(xb)
    pts_y.push(hf)
    pts_stable.push(stable_set.contains(i))
    pts_label.push(e.composition.markup_formula())
    if hf < y_min {
      y_min = hf
    }
    if hf > y_max {
      y_max = hf
    }
  }
  let span = v02_safe_span(y_min, y_max, 0.5)
  let y_lo = y_min - 0.22 * span
  let y_hi = y_max + 0.18 * span
  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: -0.05,
    x_max: 1.05,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Dashed zero formation-energy reference line
  if y_lo < 0.0 && y_hi > 0.0 {
    let y0s = fmt_fixed(amap.sy(0.0), 2)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(rect.x, 2)}\" y1=\"\{y0s}\" x2=\"\{fmt_fixed(rect.x + rect.w, 2)}\" y2=\"\{y0s}\" stroke=\"\{style.palette.baseline}\" stroke-width=\"0.60\" stroke-dasharray=\"3.0,2.0\"/>\n",
    )
  }

  // Sort stable hull vertices by x_B
  let hull_pts : Array[(Double, Double, String)] = []
  for i = 0; i < pts_x.length(); i = i + 1 {
    if pts_stable[i] {
      hull_pts.push((pts_x[i], pts_y[i], pts_label[i]))
    }
  }
  hull_pts.sort_by(fn(a, b) { a.0.compare(b.0) })
  if hull_pts.length() >= 2 {
    let hx = Array::makei(hull_pts.length(), fn(k) { hull_pts[k].0 })
    let hy = Array::makei(hull_pts.length(), fn(k) { hull_pts[k].1 })
    // Subtle shaded convex hull basin between hull and y = 0
    let poly = StringBuilder()
    poly.write_string(
      "\{fmt_fixed(amap.sx(hx[0]), 2)},\{fmt_fixed(amap.sy(0.0), 2)} ",
    )
    for k = 0; k < hx.length(); k = k + 1 {
      poly.write_string(
        "\{fmt_fixed(amap.sx(hx[k]), 2)},\{fmt_fixed(amap.sy(hy[k]), 2)} ",
      )
    }
    poly.write_string(
      "\{fmt_fixed(amap.sx(hx[hx.length() - 1]), 2)},\{fmt_fixed(amap.sy(0.0), 2)}",
    )
    buf.write_string(
      "<polygon points=\"\{poly.to_string()}\" fill=\"\{style.palette.series_color(0)}\" fill-opacity=\"0.10\"/>\n",
    )
    buf.write_string(
      "<polyline points=\"\{polyline_str(amap, hx, hy)}\" fill=\"none\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"1.35\"/>\n",
    )
  }

  // Metastable phases above hull: open diamonds
  for i = 0; i < pts_x.length(); i = i + 1 {
    if !pts_stable[i] {
      v02_draw_diamond(
        buf,
        amap.sx(pts_x[i]),
        amap.sy(pts_y[i]),
        2.5,
        "#FFFFFF",
        style.palette.calc,
        0.9,
      )
    }
  }
  // Stable ground-state phases: filled circles
  for i = 0; i < pts_x.length(); i = i + 1 {
    if pts_stable[i] {
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(amap.sx(pts_x[i]), 2)}\" cy=\"\{fmt_fixed(amap.sy(pts_y[i]), 2)}\" r=\"2.5\" fill=\"\{style.palette.series_color(0)}\" stroke=\"#FFFFFF\" stroke-width=\"0.6\"/>\n",
      )
    }
  }

  // Collision-free formula annotations (prioritize stable phases first)
  let placed : Array[(Double, Double, Double, Double)] = []
  let lbl_h = style.annotation_font_pt * 1.15
  // Reserve legend area in top-right
  let leg_w = 54.0
  let leg_h = 20.0
  let leg_x = rect.x + rect.w - leg_w - 3.5
  let leg_y = rect.y + 3.5
  placed.push(
    (leg_x - 2.0, leg_y - 2.0, leg_x + leg_w + 2.0, leg_y + leg_h + 2.0),
  )

  for pass = 0; pass < 2; pass = pass + 1 {
    for i = 0; i < pts_x.length(); i = i + 1 {
      let is_st = pts_stable[i]
      if (pass == 0 && !is_st) || (pass == 1 && is_st) {
        continue
      }
      let sx = amap.sx(pts_x[i])
      let sy = amap.sy(pts_y[i])
      let lbl = pts_label[i]
      let lw = v02_visible_len(lbl).to_double() *
        style.annotation_font_pt *
        0.56 +
        2.0
      let cands : Array[(Double, Double)] = if is_st {
        [
          (0.0, 9.5),
          (0.0, -5.0),
          (12.0, 8.5),
          (-12.0, 8.5),
          (14.0, -4.5),
          (-14.0, -4.5),
          (0.0, 15.0),
        ]
      } else {
        [(0.0, -5.0), (12.0, -4.0), (-12.0, -4.0), (0.0, 9.5)]
      }
      match v02_place_label(placed, sx, sy, lw, lbl_h, rect, cands) {
        Some((lx, ly)) => {
          let fill_col = if is_st {
            style.palette.text
          } else {
            style.palette.muted
          }
          let fw = if is_st { " font-weight=\"600\"" } else { "" }
          buf.write_string(
            "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" fill=\"\{fill_col}\"\{fw}>\{render_sci_text(lbl)}</text>\n",
          )
        }
        None => ()
      }
    }
  }

  // Compact legend box
  buf.write_string(
    "<rect x=\"\{fmt_fixed(leg_x, 2)}\" y=\"\{fmt_fixed(leg_y, 2)}\" width=\"\{fmt_fixed(leg_w, 2)}\" height=\"\{fmt_fixed(leg_h, 2)}\" rx=\"1.6\" fill=\"#FFFFFF\" fill-opacity=\"0.88\" stroke=\"#CBD5E1\" stroke-width=\"0.45\"/>\n",
  )
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(leg_x + 7.0, 2)}\" cy=\"\{fmt_fixed(leg_y + 6.0, 2)}\" r=\"2.1\" fill=\"\{style.palette.series_color(0)}\"/>\n",
  )
  buf.write_string(
    "<text class=\"legend-text\" x=\"\{fmt_fixed(leg_x + 12.5, 2)}\" y=\"\{fmt_fixed(leg_y + 8.0, 2)}\">Stable</text>\n",
  )
  v02_draw_diamond(
    buf,
    leg_x + 7.0,
    leg_y + 14.5,
    2.1,
    "#FFFFFF",
    style.palette.calc,
    0.85,
  )
  buf.write_string(
    "<text class=\"legend-text\" x=\"\{fmt_fixed(leg_x + 12.5, 2)}\" y=\"\{fmt_fixed(leg_y + 16.5, 2)}\">Metastable</text>\n",
  )

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(0.0, 1.0, target_count=6, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "*{x}_{\{el_b}} in \{el_a}–\{el_b}")
  v02_draw_y_label(buf, rect, "Δ*{H}_{f} (eV atom^{-1})")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders an equilateral Gibbs ternary phase diagram SVG with 3 vertex element labels,
/// compositional gridlines, dashed tie-lines from `pd.simplices`, and stable/metastable phase markers.
/// Raises `PlotError::InvalidInput` if `pd` is not strictly a 3-element ternary system.
pub fn render_ternary_phase_svg(
  pd : @thermo.PhaseDiagram,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String raise PlotError {
  if pd.elements.length() != 3 {
    raise PlotError::InvalidInput(
      "render_ternary_phase_svg requires a ternary (3-element) phase diagram, got \{pd.elements.length()} elements",
    )
  }
  if pd.entries.is_empty() {
    raise PlotError::InvalidInput(
      "render_ternary_phase_svg requires non-empty phase entries",
    )
  }
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let el_a = pd.elements[0]
  let el_b = pd.elements[1]
  let el_c = pd.elements[2]
  let stable_set : Map[Int32, Bool] = Map([])
  for idx in pd.stable_indices {
    stable_set.set(idx, true)
  }

  let top_m = if title.is_empty() { 18.0 } else { 26.0 }
  let bot_m = 18.0
  let side_m = 22.0
  let avail_w = style.width_pt - 2.0 * side_m
  let avail_h = style.height_pt - top_m - bot_m
  let sqrt3_2 = 0.8660254037844386
  let s_by_h = avail_h / sqrt3_2
  let side = if avail_w < s_by_h { avail_w } else { s_by_h }
  let tri_h = side * sqrt3_2
  let cx = 0.5 * style.width_pt
  let y_top = top_m + 0.5 * (avail_h - tri_h)
  let y_bot = y_top + tri_h
  let ax = cx - 0.5 * side
  let ay = y_bot
  let bx = cx + 0.5 * side
  let by = y_bot
  let vx_c = cx
  let vy_c = y_top

  let to_xy = fn(xa : Double, xb : Double, xc : Double) -> (Double, Double) {
    (xa * ax + xb * bx + xc * vx_c, xa * ay + xb * by + xc * vy_c)
  }

  if !title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(cx, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(title)}</text>\n",
    )
  }

  // Subtle tinted equilateral triangle canvas
  let tri_pts = "\{fmt_fixed(ax, 2)},\{fmt_fixed(ay, 2)} \{fmt_fixed(bx, 2)},\{fmt_fixed(by, 2)} \{fmt_fixed(vx_c, 2)},\{fmt_fixed(vy_c, 2)}"
  buf.write_string("<polygon points=\"\{tri_pts}\" fill=\"#F8FAFC\"/>\n")

  // Compositional gridlines at 20%, 40%, 60%, 80%
  for step = 1; step <= 4; step = step + 1 {
    let f = step.to_double() * 0.2
    let (p1x, p1y) = to_xy(1.0 - f, 0.0, f)
    let (p2x, p2y) = to_xy(0.0, 1.0 - f, f)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(p1x, 2)}\" y1=\"\{fmt_fixed(p1y, 2)}\" x2=\"\{fmt_fixed(p2x, 2)}\" y2=\"\{fmt_fixed(p2y, 2)}\" stroke=\"#E2E8F0\" stroke-width=\"0.42\"/>\n",
    )
    let (q1x, q1y) = to_xy(f, 1.0 - f, 0.0)
    let (q2x, q2y) = to_xy(f, 0.0, 1.0 - f)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(q1x, 2)}\" y1=\"\{fmt_fixed(q1y, 2)}\" x2=\"\{fmt_fixed(q2x, 2)}\" y2=\"\{fmt_fixed(q2y, 2)}\" stroke=\"#E2E8F0\" stroke-width=\"0.42\"/>\n",
    )
    let (r1x, r1y) = to_xy(1.0 - f, f, 0.0)
    let (r2x, r2y) = to_xy(0.0, f, 1.0 - f)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(r1x, 2)}\" y1=\"\{fmt_fixed(r1y, 2)}\" x2=\"\{fmt_fixed(r2x, 2)}\" y2=\"\{fmt_fixed(r2y, 2)}\" stroke=\"#E2E8F0\" stroke-width=\"0.42\"/>\n",
    )
  }

  // Precompute entry screen positions
  let ex : Array[Double] = []
  let ey : Array[Double] = []
  for entry in pd.entries {
    let xa = entry.composition.atomic_fraction(el_a)
    let xb = entry.composition.atomic_fraction(el_b)
    let xc = entry.composition.atomic_fraction(el_c)
    let (px, py) = to_xy(xa, xb, xc)
    ex.push(px)
    ey.push(py)
  }

  // Deduplicated dashed tie-lines from simplices
  let edge_seen : Map[String, Bool] = Map([])
  for simp in pd.simplices {
    let k_len = simp.length()
    for a = 0; a < k_len; a = a + 1 {
      for b = a + 1; b < k_len; b = b + 1 {
        let i0 = simp[a]
        let i1 = simp[b]
        if i0 < 0 ||
          i1 < 0 ||
          i0 >= pd.entries.length() ||
          i1 >= pd.entries.length() {
          continue
        }
        let u = if i0 < i1 { i0 } else { i1 }
        let v = if i0 < i1 { i1 } else { i0 }
        let key = "\{u}_\{v}"
        if !edge_seen.contains(key) {
          edge_seen.set(key, true)
          buf.write_string(
            "<line x1=\"\{fmt_fixed(ex[u], 2)}\" y1=\"\{fmt_fixed(ey[u], 2)}\" x2=\"\{fmt_fixed(ex[v], 2)}\" y2=\"\{fmt_fixed(ey[v], 2)}\" stroke=\"\{style.palette.series_color(1)}\" stroke-width=\"0.80\" stroke-dasharray=\"2.6,1.8\"/>\n",
          )
        }
      }
    }
  }

  // Crisp outer equilateral border
  buf.write_string(
    "<polygon points=\"\{tri_pts}\" fill=\"none\" stroke=\"\{style.palette.frame}\" stroke-width=\"0.95\"/>\n",
  )

  // Metastable open diamonds first, then stable filled circles on top
  for i = 0; i < pd.entries.length(); i = i + 1 {
    if !stable_set.contains(i) {
      v02_draw_diamond(
        buf,
        ex[i],
        ey[i],
        2.1,
        "#FFFFFF",
        style.palette.calc,
        0.85,
      )
    }
  }
  for i = 0; i < pd.entries.length(); i = i + 1 {
    if stable_set.contains(i) {
      buf.write_string(
        "<circle cx=\"\{fmt_fixed(ex[i], 2)}\" cy=\"\{fmt_fixed(ey[i], 2)}\" r=\"2.45\" fill=\"\{style.palette.series_color(0)}\" stroke=\"#FFFFFF\" stroke-width=\"0.6\"/>\n",
      )
    }
  }

  // Vertex element labels
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(vx_c, 2)}\" y=\"\{fmt_fixed(vy_c - 4.5, 2)}\" text-anchor=\"middle\" font-weight=\"700\">\{xml_escape(el_c)}</text>\n",
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(ax - 3.5, 2)}\" y=\"\{fmt_fixed(ay + 9.0, 2)}\" text-anchor=\"end\" font-weight=\"700\">\{xml_escape(el_a)}</text>\n",
  )
  buf.write_string(
    "<text class=\"axis-label\" x=\"\{fmt_fixed(bx + 3.5, 2)}\" y=\"\{fmt_fixed(by + 9.0, 2)}\" text-anchor=\"start\" font-weight=\"700\">\{xml_escape(el_b)}</text>\n",
  )

  // Non-overlapping labels for non-elemental stable compounds
  let canvas_bounds : PlotRect = {
    x: 4.0,
    y: top_m - 6.0,
    w: style.width_pt - 8.0,
    h: style.height_pt - top_m + 2.0,
  }
  let placed : Array[(Double, Double, Double, Double)] = []
  let lbl_h = style.annotation_font_pt * 1.12
  for i = 0; i < pd.entries.length(); i = i + 1 {
    if !stable_set.contains(i) || pd.entries[i].composition.num_elements() <= 1 {
      continue
    }
    let lbl = pd.entries[i].composition.markup_formula()
    let lw = v02_visible_len(lbl).to_double() * style.annotation_font_pt * 0.56 +
      3.0
    let cands : Array[(Double, Double)] = [
      (0.0, -5.0),
      (0.0, 9.5),
      (14.0, 2.0),
      (-14.0, 2.0),
      (12.0, -6.5),
      (-12.0, -6.5),
      (12.0, 10.0),
      (-12.0, 10.0),
    ]
    match
      v02_place_label(placed, ex[i], ey[i], lw, lbl_h, canvas_bounds, cands) {
      Some((lx, ly)) => {
        buf.write_string(
          "<rect x=\"\{fmt_fixed(lx - 0.5 * lw, 2)}\" y=\"\{fmt_fixed(ly - lbl_h + 1.2, 2)}\" width=\"\{fmt_fixed(lw, 2)}\" height=\"\{fmt_fixed(lbl_h, 2)}\" rx=\"1.2\" fill=\"#FFFFFF\" fill-opacity=\"0.82\"/>\n",
        )
        buf.write_string(
          "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" font-weight=\"600\">\{render_sci_text(lbl)}</text>\n",
        )
      }
      None => ()
    }
  }

  // Subtle corner legend
  let leg_x = style.width_pt - 54.0
  let leg_y = top_m - 2.0
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(leg_x + 4.0, 2)}\" cy=\"\{fmt_fixed(leg_y + 4.0, 2)}\" r=\"2.0\" fill=\"\{style.palette.series_color(0)}\"/>\n",
  )
  buf.write_string(
    "<text class=\"legend-text\" x=\"\{fmt_fixed(leg_x + 9.0, 2)}\" y=\"\{fmt_fixed(leg_y + 6.0, 2)}\">Stable</text>\n",
  )
  v02_draw_diamond(
    buf,
    leg_x + 4.0,
    leg_y + 12.0,
    2.0,
    "#FFFFFF",
    style.palette.calc,
    0.85,
  )
  buf.write_string(
    "<text class=\"legend-text\" x=\"\{fmt_fixed(leg_x + 9.0, 2)}\" y=\"\{fmt_fixed(leg_y + 14.0, 2)}\">Metastable</text>\n",
  )

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality 2D E-pH Pourbaix stability diagram SVG with
/// half-cell-aligned run-length-encoded domain fills, crisp phase boundaries,
/// domain-centroid species labels formatted with ionic charge, and optional
/// temperature-dependent dashed HER / OER water stability lines.
/// Raises `PlotError::InvalidInput` if the grid has fewer than 2x2 samples or non-increasing bounds.
pub fn render_pourbaix_svg(
  grid : @thermo.PourbaixGrid,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
  show_water_lines~ : Bool = true,
) -> String raise PlotError {
  let nx = grid.nx_ph
  let ny = grid.ny_e
  if nx < 2 || ny < 2 {
    raise PlotError::InvalidInput(
      "render_pourbaix_svg requires nx_ph >= 2 and ny_e >= 2, got (\{nx}, \{ny})",
    )
  }
  if grid.ph_values.length() < nx ||
    grid.e_values.length() < ny ||
    grid.dominant_index.length() < nx * ny {
    raise PlotError::InvalidInput(
      "Pourbaix grid data arrays are shorter than declared dimensions (\{nx}x\{ny})",
    )
  }
  let ph_min = grid.ph_values[0]
  let ph_max = grid.ph_values[nx - 1]
  let e_min = grid.e_values[0]
  let e_max = grid.e_values[ny - 1]
  if ph_min.is_nan() ||
    ph_min.is_inf() ||
    ph_max.is_nan() ||
    ph_max.is_inf() ||
    e_min.is_nan() ||
    e_min.is_inf() ||
    e_max.is_nan() ||
    e_max.is_inf() ||
    ph_max <= ph_min ||
    e_max <= e_min {
    raise PlotError::InvalidInput(
      "Pourbaix grid bounds must be finite with ph_max > ph_min and e_max > e_min",
    )
  }
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: ph_min,
    x_max: ph_max,
    y_min: e_min,
    y_max: e_max,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Half-cell-aligned coordinate tables: sample `ix` covers `[ix - 0.5, ix + 0.5]` clamped
  // to `[0, nx - 1]` so rectangles center symmetrically on `ph_min + ix * (ph_max - ph_min) / (nx - 1)`.
  let dx_step = rect.w / (nx - 1).to_double()
  let dy_step = rect.h / (ny - 1).to_double()
  let cell_x0_v = FixedArray::makei(nx, fn(ix) {
    if ix <= 0 {
      rect.x
    } else {
      rect.x + (ix.to_double() - 0.5) * dx_step
    }
  })
  let cell_x1_v = FixedArray::makei(nx, fn(ix) {
    if ix >= nx - 1 {
      rect.x + rect.w
    } else {
      rect.x + (ix.to_double() + 0.5) * dx_step
    }
  })
  let cell_x0_s = FixedArray::makei(nx, fn(ix) { fmt_fixed(cell_x0_v[ix], 2) })
  let cell_x1_s = FixedArray::makei(nx, fn(ix) { fmt_fixed(cell_x1_v[ix], 2) })
  let cell_y_top = fn(iy : Int32) -> Double {
    if iy >= ny - 1 {
      rect.y
    } else {
      rect.y + rect.h - (iy.to_double() + 0.5) * dy_step
    }
  }
  let cell_y_bot = fn(iy : Int32) -> Double {
    if iy <= 0 {
      rect.y + rect.h
    } else {
      rect.y + rect.h - (iy.to_double() - 0.5) * dy_step
    }
  }

  let dom = grid.dominant_index
  let cell_y_top_v = FixedArray::makei(ny, fn(iy) { cell_y_top(iy) })
  let cell_y_bot_v = FixedArray::makei(ny, fn(iy) { cell_y_bot(iy) })
  let cell_y_top_s = FixedArray::makei(ny, fn(iy) {
    fmt_fixed(cell_y_top_v[iy], 2)
  })
  let cell_y_bot_s = FixedArray::makei(ny, fn(iy) {
    fmt_fixed(cell_y_bot_v[iy], 2)
  })

  // Run-length-encoded row fills for compact, ultra-crisp full-resolution domains
  for iy = 0; iy < ny; iy = iy + 1 {
    let sy = cell_y_top_v[iy]
    let base_rh = cell_y_bot_v[iy] - sy
    let rh = base_rh + (if iy > 0 { 0.25 } else { 0.0 })
    let sy_s = cell_y_top_s[iy]
    let rh_s = fmt_fixed(rh, 2)
    let row_off = iy * nx
    let mut ix = 0
    while ix < nx {
      let sp_idx = dom[row_off + ix]
      let mut ix_end = ix + 1
      while ix_end < nx && dom[row_off + ix_end] == sp_idx {
        ix_end += 1
      }
      let sx = cell_x0_v[ix]
      let rw = cell_x1_v[ix_end - 1] -
        sx +
        (if ix_end < nx { 0.25 } else { 0.0 })
      buf.write_string("<rect x=\"")
      buf.write_string(cell_x0_s[ix])
      buf.write_string("\" y=\"")
      buf.write_string(sy_s)
      buf.write_string("\" width=\"")
      buf.write_string(fmt_fixed(rw, 2))
      buf.write_string("\" height=\"")
      buf.write_string(rh_s)
      buf.write_string("\" fill=\"")
      buf.write_string(v02_pourbaix_domain_color(sp_idx))
      buf.write_string("\"/>\n")
      ix = ix_end
    }
  }

  // Crisp phase boundary segments + single-pass centroid sum accumulation across all species
  let n_sp = grid.species_names.length()
  let sum_ph = FixedArray::make(n_sp, 0.0)
  let sum_e = FixedArray::make(n_sp, 0.0)
  let counts : FixedArray[Int32] = FixedArray::make(n_sp, 0)
  let ph_vals = grid.ph_values
  let e_vals = grid.e_values
  for iy = 0; iy < ny; iy = iy + 1 {
    let sy_top_s = cell_y_top_s[iy]
    let sy_bot_s = cell_y_bot_s[iy]
    let row_off = iy * nx
    let next_row_off = (iy + 1) * nx
    let has_next_y = iy + 1 < ny
    let ey = e_vals[iy]
    for ix = 0; ix < nx; ix = ix + 1 {
      let cur = dom[row_off + ix]
      if cur >= 0 && cur < n_sp {
        sum_ph[cur] = sum_ph[cur] + ph_vals[ix]
        sum_e[cur] = sum_e[cur] + ey
        counts[cur] = counts[cur] + 1
      }
      if ix + 1 < nx && dom[row_off + ix + 1] != cur {
        let bx_s = cell_x1_s[ix]
        buf.write_string("<line x1=\"")
        buf.write_string(bx_s)
        buf.write_string("\" y1=\"")
        buf.write_string(sy_top_s)
        buf.write_string("\" x2=\"")
        buf.write_string(bx_s)
        buf.write_string("\" y2=\"")
        buf.write_string(sy_bot_s)
        buf.write_string("\" stroke=\"#475569\" stroke-width=\"0.55\"/>\n")
      }
      if has_next_y && dom[next_row_off + ix] != cur {
        buf.write_string("<line x1=\"")
        buf.write_string(cell_x0_s[ix])
        buf.write_string("\" y1=\"")
        buf.write_string(sy_top_s)
        buf.write_string("\" x2=\"")
        buf.write_string(cell_x1_s[ix])
        buf.write_string("\" y2=\"")
        buf.write_string(sy_top_s)
        buf.write_string("\" stroke=\"#475569\" stroke-width=\"0.55\"/>\n")
      }
    }
  }

  // Optional dashed temperature-dependent HER / OER water stability lines
  if show_water_lines {
    let temp_k = if grid.temperature_k.is_nan() ||
      grid.temperature_k.is_inf() ||
      grid.temperature_k <= 0.0 {
      298.15
    } else {
      grid.temperature_k
    }
    let her_x1 = amap.sx(ph_min)
    let her_y1 = amap.sy(@thermo.water_her_potential_v(ph_min, temp_k~))
    let her_x2 = amap.sx(ph_max)
    let her_y2 = amap.sy(@thermo.water_her_potential_v(ph_max, temp_k~))
    match v02_clip_segment_to_rect(her_x1, her_y1, her_x2, her_y2, rect) {
      Some((cx1, cy1, cx2, cy2)) => {
        buf.write_string(
          "<line x1=\"\{fmt_fixed(cx1, 2)}\" y1=\"\{fmt_fixed(cy1, 2)}\" x2=\"\{fmt_fixed(cx2, 2)}\" y2=\"\{fmt_fixed(cy2, 2)}\" stroke=\"#1D4ED8\" stroke-width=\"0.85\" stroke-dasharray=\"3.0,2.0\"/>\n",
        )
        let lx = cx1 + 0.14 * (cx2 - cx1)
        let ly = cy1 + 0.14 * (cy2 - cy1) + 7.5
        if ly < rect.y + rect.h - 2.0 {
          buf.write_string(
            "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" fill=\"#1D4ED8\">\{render_sci_text("H^{+}/H_{2}")}</text>\n",
          )
        }
      }
      None => ()
    }
    let oer_x1 = amap.sx(ph_min)
    let oer_y1 = amap.sy(@thermo.water_oer_potential_v(ph_min, temp_k~))
    let oer_x2 = amap.sx(ph_max)
    let oer_y2 = amap.sy(@thermo.water_oer_potential_v(ph_max, temp_k~))
    match v02_clip_segment_to_rect(oer_x1, oer_y1, oer_x2, oer_y2, rect) {
      Some((cx1, cy1, cx2, cy2)) => {
        buf.write_string(
          "<line x1=\"\{fmt_fixed(cx1, 2)}\" y1=\"\{fmt_fixed(cy1, 2)}\" x2=\"\{fmt_fixed(cx2, 2)}\" y2=\"\{fmt_fixed(cy2, 2)}\" stroke=\"#1D4ED8\" stroke-width=\"0.85\" stroke-dasharray=\"3.0,2.0\"/>\n",
        )
        let lx = cx1 + 0.12 * (cx2 - cx1)
        let ly = cy1 + 0.12 * (cy2 - cy1) - 3.0
        if ly > rect.y + 8.0 {
          buf.write_string(
            "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" fill=\"#1D4ED8\">\{render_sci_text("O_{2}/H_{2}O")}</text>\n",
          )
        }
      }
      None => ()
    }
  }

  // Exact O(1) uniform-grid centroid snap with single-pass O(nx * ny) fallback for non-convex/non-uniform domains
  let inv_ph_span = 1.0 / v02_safe_span(ph_min, ph_max, 1.0)
  let inv_e_span = 1.0 / v02_safe_span(e_min, e_max, 1.0)
  let dph_u = (ph_max - ph_min) / (nx - 1).to_double()
  let de_u = (e_max - e_min) / (ny - 1).to_double()
  let mut is_uniform = true
  for ix = 0; ix < nx; ix = ix + 1 {
    if (ph_vals[ix] - (ph_min + ix.to_double() * dph_u)).abs() > 1.0e-10 {
      is_uniform = false
      break
    }
  }
  if is_uniform {
    for iy = 0; iy < ny; iy = iy + 1 {
      if (e_vals[iy] - (e_min + iy.to_double() * de_u)).abs() > 1.0e-10 {
        is_uniform = false
        break
      }
    }
  }
  let c_ph = FixedArray::make(n_sp, 0.0)
  let c_e = FixedArray::make(n_sp, 0.0)
  let best_ph = FixedArray::make(n_sp, 0.0)
  let best_e = FixedArray::make(n_sp, 0.0)
  let best_d2 = FixedArray::make(n_sp, 1.0e18)
  let needs_scan = FixedArray::make(n_sp, false)
  let mut any_needs_scan = false
  for s = 0; s < n_sp; s = s + 1 {
    if counts[s] >= 4 {
      let inv_cnt = 1.0 / counts[s].to_double()
      let cp = sum_ph[s] * inv_cnt
      let ce = sum_e[s] * inv_cnt
      c_ph[s] = cp
      c_e[s] = ce
      best_ph[s] = cp
      best_e[s] = ce
      if is_uniform {
        let mut ix0 = ((cp - ph_min) / dph_u + 0.5).floor().to_int()
        if ix0 < 0 {
          ix0 = 0
        } else if ix0 >= nx {
          ix0 = nx - 1
        }
        let mut iy0 = ((ce - e_min) / de_u + 0.5).floor().to_int()
        if iy0 < 0 {
          iy0 = 0
        } else if iy0 >= ny {
          iy0 = ny - 1
        }
        if dom[iy0 * nx + ix0] == s {
          best_ph[s] = ph_vals[ix0]
          best_e[s] = e_vals[iy0]
        } else {
          needs_scan[s] = true
          any_needs_scan = true
        }
      } else {
        needs_scan[s] = true
        any_needs_scan = true
      }
    }
  }
  if any_needs_scan {
    for iy = 0; iy < ny; iy = iy + 1 {
      let row_off = iy * nx
      let ey = e_vals[iy]
      for ix = 0; ix < nx; ix = ix + 1 {
        let s = dom[row_off + ix]
        if s >= 0 && s < n_sp && needs_scan[s] {
          let dph = (ph_vals[ix] - c_ph[s]) * inv_ph_span
          let de = (ey - c_e[s]) * inv_e_span
          let d2 = dph * dph + de * de
          if d2 < best_d2[s] {
            best_d2[s] = d2
            best_ph[s] = ph_vals[ix]
            best_e[s] = ey
          }
        }
      }
    }
  }
  let placed : Array[(Double, Double, Double, Double)] = []
  let lbl_h = style.annotation_font_pt * 1.2
  for s = 0; s < n_sp; s = s + 1 {
    if counts[s] < 4 {
      continue
    }
    let sx = amap.sx(best_ph[s])
    let sy = amap.sy(best_e[s])
    let markup = if s < grid.species_charges.length() {
      v02_species_markup_with_charge(
        grid.species_names[s],
        grid.species_charges[s],
      )
    } else {
      v02_species_markup(grid.species_names[s])
    }
    let lw = v02_visible_len(markup).to_double() *
      style.annotation_font_pt *
      0.56 +
      4.0
    let cands : Array[(Double, Double)] = [
      (0.0, 2.0),
      (0.0, -6.0),
      (0.0, 10.0),
      (12.0, 2.0),
      (-12.0, 2.0),
    ]
    match v02_place_label(placed, sx, sy, lw, lbl_h, rect, cands) {
      Some((lx, ly)) => {
        buf.write_string(
          "<rect x=\"\{fmt_fixed(lx - 0.5 * lw, 2)}\" y=\"\{fmt_fixed(ly - lbl_h + 1.5, 2)}\" width=\"\{fmt_fixed(lw, 2)}\" height=\"\{fmt_fixed(lbl_h, 2)}\" rx=\"1.5\" fill=\"#FFFFFF\" fill-opacity=\"0.78\"/>\n",
        )
        buf.write_string(
          "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" font-weight=\"600\">\{render_sci_text(markup)}</text>\n",
        )
      }
      None => ()
    }
  }

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(ph_min, ph_max, target_count=7, minor_subdivisions=2),
    compute_nice_ticks(e_min, e_max, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "pH")
  v02_draw_y_label(buf, rect, "*{E} (V vs. SHE)")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality differential capacity (`dQ/dV` vs `V`) SVG with
/// translucent curve shading and annotated voltage plateau peaks.
pub fn render_dqdv_svg(
  dqdv : @electrochem.DifferentialCapacity,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = dqdv.voltage_v.length()
  if n < 2 || dqdv.dq_dv.length() < n {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut x_min = dqdv.voltage_v[0]
  let mut x_max = dqdv.voltage_v[0]
  let mut y_min = dqdv.dq_dv[0]
  let mut y_max = dqdv.dq_dv[0]
  for i = 0; i < n; i = i + 1 {
    if dqdv.voltage_v[i] < x_min {
      x_min = dqdv.voltage_v[i]
    }
    if dqdv.voltage_v[i] > x_max {
      x_max = dqdv.voltage_v[i]
    }
    if dqdv.dq_dv[i] < y_min {
      y_min = dqdv.dq_dv[i]
    }
    if dqdv.dq_dv[i] > y_max {
      y_max = dqdv.dq_dv[i]
    }
  }
  if y_min > 0.0 {
    y_min = 0.0
  }
  if y_max < 0.0 {
    y_max = 0.0
  }
  let y_span = v02_safe_span(y_min, y_max, 1.0)
  let y_lo = y_min - 0.08 * y_span
  let y_hi = y_max + 0.22 * y_span
  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min,
    x_max,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Baseline y = 0
  let y0_s = fmt_fixed(amap.sy(0.0), 2)
  buf.write_string(
    "<line x1=\"\{fmt_fixed(rect.x, 2)}\" y1=\"\{y0_s}\" x2=\"\{fmt_fixed(rect.x + rect.w, 2)}\" y2=\"\{y0_s}\" stroke=\"\{style.palette.baseline}\" stroke-width=\"0.55\" stroke-dasharray=\"2.5,2.0\"/>\n",
  )

  // Translucent area fill to y = 0
  let poly = StringBuilder()
  poly.write_string("\{fmt_fixed(amap.sx(dqdv.voltage_v[0]), 2)},\{y0_s} ")
  for i = 0; i < n; i = i + 1 {
    poly.write_string(
      "\{fmt_fixed(amap.sx(dqdv.voltage_v[i]), 2)},\{fmt_fixed(amap.sy(dqdv.dq_dv[i]), 2)} ",
    )
  }
  poly.write_string("\{fmt_fixed(amap.sx(dqdv.voltage_v[n - 1]), 2)},\{y0_s}")
  buf.write_string(
    "<polygon points=\"\{poly.to_string()}\" fill=\"\{style.palette.series_color(0)}\" fill-opacity=\"0.20\"/>\n",
  )
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, dqdv.voltage_v, dqdv.dq_dv)}\" fill=\"none\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"1.2\"/>\n",
  )

  // Annotate plateau peaks (sorted by magnitude so strongest peaks get priority)
  let n_pk = if dqdv.peak_voltages_v.length() < dqdv.peak_values.length() {
    dqdv.peak_voltages_v.length()
  } else {
    dqdv.peak_values.length()
  }
  let pks : Array[(Double, Double)] = Array::makei(n_pk, fn(i) {
    (dqdv.peak_voltages_v[i], dqdv.peak_values[i])
  })
  pks.sort_by(fn(a, b) { b.1.abs().compare(a.1.abs()) })
  let placed : Array[(Double, Double, Double, Double)] = []
  let lbl_h = style.annotation_font_pt * 1.15
  let max_pks = if pks.length() > 6 { 6 } else { pks.length() }
  for k = 0; k < max_pks; k = k + 1 {
    let pv = pks[k].0
    let py = pks[k].1
    let sx = amap.sx(pv)
    let sy = amap.sy(py)
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(sx, 2)}\" cy=\"\{fmt_fixed(sy, 2)}\" r=\"2.0\" fill=\"\{style.palette.calc}\" stroke=\"#FFFFFF\" stroke-width=\"0.55\"/>\n",
    )
    let lbl = "\{fmt_fixed(pv, 2)} V"
    let lw = lbl.length().to_double() * style.annotation_font_pt * 0.54 + 2.0
    let cands : Array[(Double, Double)] = if py >= 0.0 {
      [(0.0, -5.5), (12.0, -4.0), (-12.0, -4.0), (0.0, -13.0)]
    } else {
      [(0.0, 9.5), (12.0, 8.0), (-12.0, 8.0), (0.0, 16.0)]
    }
    match v02_place_label(placed, sx, sy, lw, lbl_h, rect, cands) {
      Some((lx, ly)) =>
        buf.write_string(
          "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" font-weight=\"600\" fill=\"\{style.palette.calc}\">\{xml_escape(lbl)}</text>\n",
        )
      None => ()
    }
  }

  let max_abs_y = if y_hi.abs() > y_lo.abs() { y_hi.abs() } else { y_lo.abs() }
  let (y_div, y_exp) = choose_y_multiplier(max_abs_y)
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
    y_scale_divisor=y_div,
  )
  v02_draw_x_label(buf, rect, style, "Voltage (V)")
  let y_lbl = if y_exp > 0 {
    "d*{Q}/d*{V} (×10^{\{y_exp}} mAh g^{-1} V^{-1})"
  } else {
    "d*{Q}/d*{V} (mAh g^{-1} V^{-1})"
  }
  v02_draw_y_label(buf, rect, y_lbl)
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a multi-scan-rate Cyclic Voltammogram (`I` vs `E`) SVG with NPG/Okabe-Ito curves and legend.
pub fn render_cv_svg(
  scans : Array[(String, @electrochem.CvScan)],
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  if scans.is_empty() {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut has_pts = false
  let mut x_min = 0.0
  let mut x_max = 0.0
  let mut y_min = 0.0
  let mut y_max = 0.0
  for item in scans {
    let sc = item.1
    let n = if sc.potential_v.length() < sc.current_a.length() {
      sc.potential_v.length()
    } else {
      sc.current_a.length()
    }
    for i = 0; i < n; i = i + 1 {
      let xv = sc.potential_v[i]
      let yv = sc.current_a[i]
      if !has_pts {
        has_pts = true
        x_min = xv
        x_max = xv
        y_min = yv
        y_max = yv
      } else {
        if xv < x_min {
          x_min = xv
        }
        if xv > x_max {
          x_max = xv
        }
        if yv < y_min {
          y_min = yv
        }
        if yv > y_max {
          y_max = yv
        }
      }
    }
  }
  if !has_pts {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let max_abs_i = if y_max.abs() > y_min.abs() {
    y_max.abs()
  } else {
    y_min.abs()
  }
  let (i_scale, i_unit) = if max_abs_i > 0.0 && max_abs_i < 1.0e-9 {
    (1.0e12, "pA")
  } else if max_abs_i > 0.0 && max_abs_i < 1.0e-6 {
    (1.0e9, "nA")
  } else if max_abs_i > 0.0 && max_abs_i < 1.0e-3 {
    (1.0e6, "μA")
  } else if max_abs_i > 0.0 && max_abs_i < 0.25 {
    (1.0e3, "mA")
  } else {
    (1.0, "A")
  }
  let x_span = v02_safe_span(x_min, x_max, 1.0)
  let y_smin = y_min * i_scale
  let y_smax = y_max * i_scale
  let y_span = v02_safe_span(y_smin, y_smax, 1.0)
  let x_lo = x_min - 0.05 * x_span
  let x_hi = x_max + 0.05 * x_span
  let y_lo = y_smin - 0.14 * y_span
  let y_hi = y_smax + 0.18 * y_span

  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  if y_lo < 0.0 && y_hi > 0.0 {
    let y0s = fmt_fixed(amap.sy(0.0), 2)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(rect.x, 2)}\" y1=\"\{y0s}\" x2=\"\{fmt_fixed(rect.x + rect.w, 2)}\" y2=\"\{y0s}\" stroke=\"\{style.palette.baseline}\" stroke-width=\"0.55\" stroke-dasharray=\"2.5,2.0\"/>\n",
    )
  }

  for k = 0; k < scans.length(); k = k + 1 {
    let sc = scans[k].1
    let n = if sc.potential_v.length() < sc.current_a.length() {
      sc.potential_v.length()
    } else {
      sc.current_a.length()
    }
    if n < 2 {
      continue
    }
    let ys = Array::makei(n, fn(i) { sc.current_a[i] * i_scale })
    let col = style.palette.series_color(k)
    buf.write_string(
      "<polyline points=\"\{polyline_str(amap, sc.potential_v, ys)}\" fill=\"none\" stroke=\"\{col}\" stroke-width=\"1.1\"/>\n",
    )
  }

  // Legend box in top-left corner
  let mut max_lbl : Int32 = 4
  for item in scans {
    let vl = v02_visible_len(item.0)
    if vl > max_lbl {
      max_lbl = vl
    }
  }
  let line_h = style.legend_font_pt * 1.32
  let leg_w = 18.0 + max_lbl.to_double() * style.legend_font_pt * 0.54
  let leg_h = scans.length().to_double() * line_h + 5.0
  let lx = rect.x + 4.0
  let ly = rect.y + 4.0
  buf.write_string(
    "<rect x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" width=\"\{fmt_fixed(leg_w, 2)}\" height=\"\{fmt_fixed(leg_h, 2)}\" rx=\"1.6\" fill=\"#FFFFFF\" fill-opacity=\"0.88\" stroke=\"#CBD5E1\" stroke-width=\"0.45\"/>\n",
  )
  for k = 0; k < scans.length(); k = k + 1 {
    let row_y = ly + 3.0 + (k.to_double() + 0.5) * line_h
    let col = style.palette.series_color(k)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(lx + 3.5, 2)}\" y1=\"\{fmt_fixed(row_y, 2)}\" x2=\"\{fmt_fixed(lx + 11.5, 2)}\" y2=\"\{fmt_fixed(row_y, 2)}\" stroke=\"\{col}\" stroke-width=\"1.3\"/>\n",
    )
    buf.write_string(
      "<text class=\"legend-text\" x=\"\{fmt_fixed(lx + 14.0, 2)}\" y=\"\{fmt_fixed(row_y + 2.0, 2)}\">\{render_sci_text(scans[k].0)}</text>\n",
    )
  }

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_lo, x_hi, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "Potential *{E} (V)")
  v02_draw_y_label(buf, rect, "Current *{I} (\{i_unit})")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality Tafel kinetics plot (`eta` vs `log10|j|`) with
/// dashed linear Tafel fit and `b` (mV/dec) / `j_0` readout badge.
pub fn render_tafel_svg(
  overpotential_v : Array[Double],
  current_density_ma_cm2 : Array[Double],
  fit : @electrochem.TafelResult,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n_raw = if overpotential_v.length() < current_density_ma_cm2.length() {
    overpotential_v.length()
  } else {
    current_density_ma_cm2.length()
  }
  let xs : Array[Double] = []
  let ys_v : Array[Double] = []
  let mut max_abs_v = 0.0
  for i = 0; i < n_raw; i = i + 1 {
    let aj = current_density_ma_cm2[i].abs()
    if aj > 1.0e-18 {
      xs.push(@math.log10(aj))
      ys_v.push(overpotential_v[i])
      if overpotential_v[i].abs() > max_abs_v {
        max_abs_v = overpotential_v[i].abs()
      }
    }
  }
  if xs.length() < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let use_mv = max_abs_v <= 5.0
  let y_scale = if use_mv { 1000.0 } else { 1.0 }
  let ys = Array::makei(ys_v.length(), fn(i) { ys_v[i] * y_scale })
  let mut x_min = xs[0]
  let mut x_max = xs[0]
  let mut y_min = ys[0]
  let mut y_max = ys[0]
  for i = 0; i < xs.length(); i = i + 1 {
    if xs[i] < x_min {
      x_min = xs[i]
    }
    if xs[i] > x_max {
      x_max = xs[i]
    }
    if ys[i] < y_min {
      y_min = ys[i]
    }
    if ys[i] > y_max {
      y_max = ys[i]
    }
  }
  let x_span = v02_safe_span(x_min, x_max, 1.0)
  let y_span = v02_safe_span(y_min, y_max, 1.0)
  let x_lo = x_min - 0.08 * x_span
  let x_hi = x_max + 0.08 * x_span
  let y_lo = y_min - 0.12 * y_span
  let y_hi = y_max + 0.18 * y_span

  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  draw_open_circles(
    buf,
    amap,
    xs,
    ys,
    style.palette.obs,
    radius=1.7,
    stroke_width=0.72,
    max_markers=180,
  )

  // Dashed linear Tafel regression line clipped to plot rect
  let slope_scaled = fit.tafel_slope_mv_dec / 1000.0 * y_scale
  let intercept_scaled = fit.intercept_v * y_scale
  let fy1 = intercept_scaled + slope_scaled * x_lo
  let fy2 = intercept_scaled + slope_scaled * x_hi
  match
    v02_clip_segment_to_rect(
      amap.sx(x_lo),
      amap.sy(fy1),
      amap.sx(x_hi),
      amap.sy(fy2),
      rect,
    ) {
    Some((cx1, cy1, cx2, cy2)) =>
      buf.write_string(
        "<line x1=\"\{fmt_fixed(cx1, 2)}\" y1=\"\{fmt_fixed(cy1, 2)}\" x2=\"\{fmt_fixed(cx2, 2)}\" y2=\"\{fmt_fixed(cy2, 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.25\" stroke-dasharray=\"3.5,2.0\"/>\n",
      )
    None => ()
  }

  let badge_right = fit.tafel_slope_mv_dec < 0.0
  v02_draw_badge(
    buf,
    rect,
    [
      "*{b} = \{fmt_fixed(fit.tafel_slope_mv_dec, 1)} mV dec^{-1}",
      "*{j}_{0} = \{v02_fmt_sci_compact(fit.exchange_current_density)} mA cm^{-2}",
      "*{R}^{2} = \{fmt_fixed(fit.r_squared, 4)}",
    ],
    style,
    anchor_right=badge_right,
  )

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_lo, x_hi, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "log_{10}(|*{j}| / mA cm^{-2})")
  let y_unit = if use_mv { "mV" } else { "V" }
  v02_draw_y_label(buf, rect, "Overpotential η (\{y_unit})")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality Tauc bandgap plot (`(alpha * h * nu)^(1/gamma)` vs `h * nu`)
/// with extrapolated linear tangent to `y = 0` and `E_g +/- sigma` callout badge.
pub fn render_tauc_svg(
  res : @optics.TaucResult,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = if res.energy_ev.length() < res.tauc_y.length() {
    res.energy_ev.length()
  } else {
    res.tauc_y.length()
  }
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut x_min = res.energy_ev[0]
  let mut x_max = res.energy_ev[0]
  let mut y_max = 0.0
  for i = 0; i < n; i = i + 1 {
    if res.energy_ev[i] < x_min {
      x_min = res.energy_ev[i]
    }
    if res.energy_ev[i] > x_max {
      x_max = res.energy_ev[i]
    }
    if res.tauc_y[i] > y_max {
      y_max = res.tauc_y[i]
    }
  }
  if res.bandgap_ev < x_min {
    x_min = res.bandgap_ev
  }
  let x_span = v02_safe_span(x_min, x_max, 1.0)
  let x_lo = x_min - 0.04 * x_span
  let x_hi = x_max + 0.04 * x_span
  let y_hi = v02_safe_upper(y_max, 1.18, 1.0)
  let y_lo = -0.06 * y_hi

  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Zero baseline
  let y0s = fmt_fixed(amap.sy(0.0), 2)
  buf.write_string(
    "<line x1=\"\{fmt_fixed(rect.x, 2)}\" y1=\"\{y0s}\" x2=\"\{fmt_fixed(rect.x + rect.w, 2)}\" y2=\"\{y0s}\" stroke=\"\{style.palette.baseline}\" stroke-width=\"0.55\" stroke-dasharray=\"2.0,2.0\"/>\n",
  )

  // Full Tauc spectrum curve
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, res.energy_ev, res.tauc_y)}\" fill=\"none\" stroke=\"\{style.palette.series_color(1)}\" stroke-width=\"1.15\"/>\n",
  )

  // Highlight linear fitting region along the Tauc curve
  let fit_xs : Array[Double] = []
  let fit_ys : Array[Double] = []
  for i = 0; i < n; i = i + 1 {
    if res.energy_ev[i] >= res.fit_e_min_ev &&
      res.energy_ev[i] <= res.fit_e_max_ev {
      fit_xs.push(res.energy_ev[i])
      fit_ys.push(res.tauc_y[i])
    }
  }
  if fit_xs.length() >= 2 {
    buf.write_string(
      "<polyline points=\"\{polyline_str(amap, fit_xs, fit_ys)}\" fill=\"none\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"1.65\"/>\n",
    )
  }

  // Extrapolated tangent line y = slope * E + intercept from (E_g, 0) through fit_e_max_ev
  let e_end = if res.fit_e_max_ev > res.bandgap_ev {
    res.fit_e_max_ev + 0.08 * (res.fit_e_max_ev - res.bandgap_ev)
  } else {
    x_hi
  }
  let y_end = res.slope * e_end + res.intercept
  match
    v02_clip_segment_to_rect(
      amap.sx(res.bandgap_ev),
      amap.sy(0.0),
      amap.sx(e_end),
      amap.sy(y_end),
      rect,
    ) {
    Some((cx1, cy1, cx2, cy2)) =>
      buf.write_string(
        "<line x1=\"\{fmt_fixed(cx1, 2)}\" y1=\"\{fmt_fixed(cy1, 2)}\" x2=\"\{fmt_fixed(cx2, 2)}\" y2=\"\{fmt_fixed(cy2, 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.2\" stroke-dasharray=\"3.2,2.0\"/>\n",
      )
    None => ()
  }

  // Intercept marker at (E_g, 0)
  let eg_sx = amap.sx(res.bandgap_ev)
  let eg_sy = amap.sy(0.0)
  if eg_sx >= rect.x && eg_sx <= rect.x + rect.w {
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(eg_sx, 2)}\" cy=\"\{fmt_fixed(eg_sy, 2)}\" r=\"2.4\" fill=\"\{style.palette.calc}\" stroke=\"#FFFFFF\" stroke-width=\"0.6\"/>\n",
    )
  }

  let trans_name = match res.transition {
    @optics.DirectAllowed => "Direct allowed"
    @optics.IndirectAllowed => "Indirect allowed"
    @optics.DirectForbidden => "Direct forbidden"
    @optics.IndirectForbidden => "Indirect forbidden"
  }
  v02_draw_badge(
    buf,
    rect,
    [
      "*{E}_{g} = \{fmt_fixed(res.bandgap_ev, 2)} ± \{fmt_fixed(res.bandgap_esd_ev, 2)} eV",
      "\{trans_name} (*{R}^{2} = \{fmt_fixed(res.r_squared, 4)})",
    ],
    style,
    anchor_right=false,
  )

  let (y_div, y_exp) = choose_y_multiplier(y_hi)
  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_lo, x_hi, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(0.0, y_hi, target_count=5, minor_subdivisions=2),
    y_scale_divisor=y_div,
  )
  v02_draw_x_label(buf, rect, style, "Photon Energy *{h}ν (eV)")
  let exp_str = match res.transition {
    @optics.DirectAllowed => "2"
    @optics.IndirectAllowed => "1/2"
    @optics.DirectForbidden => "2/3"
    @optics.IndirectForbidden => "1/3"
  }
  let y_lbl = if y_exp > 0 {
    "(α*{h}ν)^{\{exp_str}} (×10^{\{y_exp}})"
  } else {
    "(α*{h}ν)^{\{exp_str}} (a.u.)"
  }
  v02_draw_y_label(buf, rect, y_lbl)
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Linear interpolation helper for marking peak/midpoint positions along thermal curves
/// via `@interpolate.interp1d_linear` with endpoint clamping.
fn v02_interp_xy(xs : Array[Double], ys : Array[Double], x : Double) -> Double {
  let n = if xs.length() < ys.length() { xs.length() } else { ys.length() }
  if n == 0 {
    return 0.0
  }
  if n == 1 || x <= xs[0] {
    return ys[0]
  }
  if x >= xs[n - 1] {
    return ys[n - 1]
  }
  let (x_arr, y_arr) = if xs.length() == n && ys.length() == n {
    (xs, ys)
  } else {
    (Array::makei(n, fn(i) { xs[i] }), Array::makei(n, fn(i) { ys[i] }))
  }
  @interpolate.interp1d_linear(x_arr, y_arr, x) catch {
    _ => {
      for i = 0; i + 1 < n; i = i + 1 {
        let x0 = xs[i]
        let x1 = xs[i + 1]
        if (x0 <= x && x <= x1) || (x1 <= x && x <= x0) {
          let dx = x1 - x0
          if dx.abs() < 1.0e-12 {
            return ys[i]
          }
          return if x0 < x1 {
            @interpolate.interp1d_linear([x0, x1], [ys[i], ys[i + 1]], x) catch {
              _ => ys[i]
            }
          } else {
            @interpolate.interp1d_linear([x1, x0], [ys[i + 1], ys[i]], x) catch {
              _ => ys[i]
            }
          }
        }
      }
      ys[n - 1]
    }
  }
}

///|
/// Renders a publication-quality dual-axis TGA mass (%) + DTG (%/°C) curve SVG
/// with annotated thermal decomposition step mass losses.
pub fn render_tga_svg(
  curve : @thermal.TgaCurve,
  analysis : @thermal.TgaAnalysis,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = if curve.temp_c.length() < curve.mass_pct.length() {
    curve.temp_c.length()
  } else {
    curve.mass_pct.length()
  }
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let has_dtg = analysis.dtg_pct_per_c.length() >= n
  let x_min = curve.temp_c[0]
  let x_max = curve.temp_c[n - 1]
  let mut m_min = curve.mass_pct[0]
  let mut m_max = curve.mass_pct[0]
  for i = 0; i < n; i = i + 1 {
    if curve.mass_pct[i] < m_min {
      m_min = curve.mass_pct[i]
    }
    if curve.mass_pct[i] > m_max {
      m_max = curve.mass_pct[i]
    }
  }
  let m_span = if m_max - m_min > 1.0 { m_max - m_min } else { 10.0 }
  let y_lo = if m_min - 0.12 * m_span < 0.0 {
    0.0
  } else {
    m_min - 0.12 * m_span
  }
  let y_hi = m_max + 0.12 * m_span

  let right_m = if has_dtg { 34.0 } else { 10.0 }
  let rect = v02_plot_rect(style, title, right_m~)
  let amap : AxisMap = {
    rect,
    x_min,
    x_max,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Optional secondary-axis DTG overlay
  if has_dtg {
    let mut d_min = analysis.dtg_pct_per_c[0]
    let mut d_max = analysis.dtg_pct_per_c[0]
    for i = 0; i < n; i = i + 1 {
      let v = analysis.dtg_pct_per_c[i]
      if v < d_min {
        d_min = v
      }
      if v > d_max {
        d_max = v
      }
    }
    let d_span = v02_safe_span(d_min, d_max, 1.0)
    let d_lo = d_min - 0.18 * d_span
    let d_hi = d_max + 0.18 * d_span
    let dtg_map : AxisMap = {
      rect,
      x_min,
      x_max,
      y_min: d_lo,
      y_max: d_hi,
      invert_x: false,
    }
    buf.write_string(
      "<polyline points=\"\{polyline_str(dtg_map, curve.temp_c, analysis.dtg_pct_per_c)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"0.95\" stroke-dasharray=\"2.6,1.6\" opacity=\"0.88\"/>\n",
    )
    // Right Y-axis ticks & labels for DTG
    let dtg_ticks = compute_nice_ticks(
      d_lo,
      d_hi,
      target_count=4,
      minor_subdivisions=2,
    )
    let x_right = rect.x + rect.w
    for yv in dtg_ticks.major {
      let sy = dtg_map.sy(yv)
      if sy < rect.y - 0.5 || sy > rect.y + rect.h + 0.5 {
        continue
      }
      buf.write_string(
        "<line x1=\"\{fmt_fixed(x_right, 2)}\" y1=\"\{fmt_fixed(sy, 2)}\" x2=\"\{fmt_fixed(x_right - style.tick_major_len_pt, 2)}\" y2=\"\{fmt_fixed(sy, 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"0.65\"/>\n",
      )
      buf.write_string(
        "<text class=\"tick-label\" x=\"\{fmt_fixed(x_right + 3.0, 2)}\" y=\"\{fmt_fixed(sy + style.tick_font_pt * 0.34, 2)}\" fill=\"\{style.palette.calc}\">\{xml_escape(fmt_tick(yv, dtg_ticks.step))}</text>\n",
      )
    }
    let ry_x = style.width_pt - 7.5
    let ry_y = rect.y + 0.5 * rect.h
    buf.write_string(
      "<text class=\"axis-label\" x=\"\{fmt_fixed(ry_x, 2)}\" y=\"\{fmt_fixed(ry_y, 2)}\" text-anchor=\"middle\" fill=\"\{style.palette.calc}\" transform=\"rotate(-90 \{fmt_fixed(ry_x, 2)} \{fmt_fixed(ry_y, 2)})\">\{render_sci_text("DTG (% °C^{-1})")}</text>\n",
    )
  }

  // Primary TGA mass curve
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, curve.temp_c, curve.mass_pct)}\" fill=\"none\" stroke=\"\{style.palette.series_color(1)}\" stroke-width=\"1.25\"/>\n",
  )

  // Step mass-loss annotations
  let placed : Array[(Double, Double, Double, Double)] = []
  let lbl_h = style.annotation_font_pt * 1.15
  for step in analysis.steps {
    let tp = step.peak_dtg_c
    if tp < x_min || tp > x_max {
      continue
    }
    let sx = amap.sx(tp)
    let my = v02_interp_xy(curve.temp_c, curve.mass_pct, tp)
    let sy = amap.sy(my)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(sx, 2)}\" y1=\"\{fmt_fixed(rect.y + 2.0, 2)}\" x2=\"\{fmt_fixed(sx, 2)}\" y2=\"\{fmt_fixed(rect.y + rect.h - 2.0, 2)}\" stroke=\"\{style.palette.muted}\" stroke-width=\"0.45\" stroke-dasharray=\"1.8,1.8\" opacity=\"0.65\"/>\n",
    )
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(sx, 2)}\" cy=\"\{fmt_fixed(sy, 2)}\" r=\"2.0\" fill=\"\{style.palette.series_color(1)}\" stroke=\"#FFFFFF\" stroke-width=\"0.55\"/>\n",
    )
    let lbl = "-\{fmt_fixed(step.mass_loss_pct, 1)}%"
    let lw = lbl.length().to_double() * style.annotation_font_pt * 0.56 + 3.0
    let cands : Array[(Double, Double)] = [
      (14.0, -3.5),
      (-14.0, 8.5),
      (0.0, -7.0),
      (0.0, 11.0),
    ]
    match v02_place_label(placed, sx, sy, lw, lbl_h, rect, cands) {
      Some((lx, ly)) =>
        buf.write_string(
          "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" font-weight=\"600\">\{xml_escape(lbl)}</text>\n",
        )
      None => ()
    }
  }

  v02_draw_badge(
    buf,
    rect,
    [
      "Δ*{m} = \{fmt_fixed(analysis.total_mass_loss_pct, 1)}%",
      "Residue = \{fmt_fixed(analysis.residual_mass_pct, 1)}%",
    ],
    style,
    anchor_right=false,
    anchor_bottom=true,
  )

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
    show_right_ticks=!has_dtg,
  )
  v02_draw_x_label(buf, rect, style, "Temperature (°C)")
  v02_draw_y_label(buf, rect, "Mass (%)")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality DSC heat-flow curve SVG with optional shaded
/// enthalpy peak (`Delta H` J/g) and/or glass transition (`T_g`) midpoint marker.
pub fn render_dsc_svg(
  curve : @thermal.DscCurve,
  peak? : @thermal.DscPeakResult,
  tg? : @thermal.GlassTransitionResult,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = if curve.temp_c.length() < curve.heat_flow_mw_mg.length() {
    curve.temp_c.length()
  } else {
    curve.heat_flow_mw_mg.length()
  }
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let x_min = curve.temp_c[0]
  let x_max = curve.temp_c[n - 1]
  let mut y_min = curve.heat_flow_mw_mg[0]
  let mut y_max = curve.heat_flow_mw_mg[0]
  for i = 0; i < n; i = i + 1 {
    if curve.heat_flow_mw_mg[i] < y_min {
      y_min = curve.heat_flow_mw_mg[i]
    }
    if curve.heat_flow_mw_mg[i] > y_max {
      y_max = curve.heat_flow_mw_mg[i]
    }
  }
  let y_span = v02_safe_span(y_min, y_max, 1.0)
  let y_lo = y_min - 0.16 * y_span
  let y_hi = y_max + 0.22 * y_span
  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min,
    x_max,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  let badge_lines : Array[String] = []

  // Optional shaded enthalpy peak + baseline
  match peak {
    Some(pk) => {
      if pk.baseline.length() >= n {
        let mut i0 : Int32 = -1
        let mut i1 : Int32 = -1
        for i = 0; i < n; i = i + 1 {
          if (curve.heat_flow_mw_mg[i] - pk.baseline[i]).abs() > 1.0e-9 {
            if i0 < 0 {
              i0 = i
            }
            i1 = i
          }
        }
        if i0 >= 0 && i1 > i0 {
          let s_idx = if i0 > 0 { i0 - 1 } else { i0 }
          let e_idx = if i1 + 1 < n { i1 + 1 } else { i1 }
          let m = e_idx - s_idx + 1
          let p_xs = Array::makei(m, fn(k) { curve.temp_c[s_idx + k] })
          let p_top = Array::makei(m, fn(k) { curve.heat_flow_mw_mg[s_idx + k] })
          let p_bot = Array::makei(m, fn(k) { pk.baseline[s_idx + k] })
          let shade_col = if pk.is_endothermic {
            style.palette.calc
          } else {
            style.palette.series_color(0)
          }
          buf.write_string(
            "<path d=\"\{build_band_path(amap, p_xs, p_top, p_bot)}\" fill=\"\{shade_col}\" fill-opacity=\"0.26\"/>\n",
          )
          buf.write_string(
            "<polyline points=\"\{polyline_str(amap, p_xs, p_bot)}\" fill=\"none\" stroke=\"\{style.palette.baseline}\" stroke-width=\"0.85\" stroke-dasharray=\"2.5,1.8\"/>\n",
          )
        }
      }
      if pk.peak_c >= x_min && pk.peak_c <= x_max {
        let px = amap.sx(pk.peak_c)
        let py = amap.sy(
          v02_interp_xy(curve.temp_c, curve.heat_flow_mw_mg, pk.peak_c),
        )
        buf.write_string(
          "<line x1=\"\{fmt_fixed(px, 2)}\" y1=\"\{fmt_fixed(py, 2)}\" x2=\"\{fmt_fixed(px, 2)}\" y2=\"\{fmt_fixed(rect.y + rect.h, 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"0.55\" stroke-dasharray=\"2.0,2.0\" opacity=\"0.75\"/>\n",
        )
        buf.write_string(
          "<circle cx=\"\{fmt_fixed(px, 2)}\" cy=\"\{fmt_fixed(py, 2)}\" r=\"2.1\" fill=\"\{style.palette.calc}\" stroke=\"#FFFFFF\" stroke-width=\"0.55\"/>\n",
        )
      }
      badge_lines.push("*{T}_{p} = \{fmt_fixed(pk.peak_c, 1)} °C")
      badge_lines.push("Δ*{H} = \{fmt_fixed(pk.enthalpy_j_g, 1)} J g^{-1}")
    }
    None => ()
  }

  // Optional glass transition midpoint marker
  match tg {
    Some(g) => {
      if g.tg_midpoint_c >= x_min && g.tg_midpoint_c <= x_max {
        let gx = amap.sx(g.tg_midpoint_c)
        let gy = amap.sy(
          v02_interp_xy(curve.temp_c, curve.heat_flow_mw_mg, g.tg_midpoint_c),
        )
        buf.write_string(
          "<line x1=\"\{fmt_fixed(gx, 2)}\" y1=\"\{fmt_fixed(rect.y + 3.0, 2)}\" x2=\"\{fmt_fixed(gx, 2)}\" y2=\"\{fmt_fixed(rect.y + rect.h - 2.0, 2)}\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"0.8\" stroke-dasharray=\"2.5,2.0\"/>\n",
        )
        buf.write_string(
          "<circle cx=\"\{fmt_fixed(gx, 2)}\" cy=\"\{fmt_fixed(gy, 2)}\" r=\"2.2\" fill=\"\{style.palette.series_color(0)}\" stroke=\"#FFFFFF\" stroke-width=\"0.55\"/>\n",
        )
      }
      badge_lines.push("*{T}_{g} = \{fmt_fixed(g.tg_midpoint_c, 1)} °C")
      badge_lines.push(
        "Δ*{C}_{p} = \{fmt_fixed(g.delta_cp_j_g_k, 2)} J g^{-1} K^{-1}",
      )
    }
    None => ()
  }

  // Main DSC curve
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, curve.temp_c, curve.heat_flow_mw_mg)}\" fill=\"none\" stroke=\"\{style.palette.series_color(1)}\" stroke-width=\"1.2\"/>\n",
  )

  v02_draw_badge(buf, rect, badge_lines, style, anchor_right=true)

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_min, x_max, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "Temperature (°C)")
  let dir_tag = if curve.endo_up { "endo ↑" } else { "exo ↑" }
  v02_draw_y_label(buf, rect, "Heat Flow (mW mg^{-1}, \{dir_tag})")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality engineering stress-strain curve SVG with
/// 0.2% yield offset dashed line, yield (`sigma_0.2`) & UTS markers, and modulus/toughness badge.
pub fn render_stress_strain_svg(
  curve : @mechanics.StressStrainCurve,
  props : @mechanics.TensileProperties,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = if curve.strain.length() < curve.stress_mpa.length() {
    curve.strain.length()
  } else {
    curve.stress_mpa.length()
  }
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let eps_pct = Array::makei(n, fn(i) { curve.strain[i] * 100.0 })
  let mut x_max = eps_pct[0]
  let mut y_max = curve.stress_mpa[0]
  for i = 0; i < n; i = i + 1 {
    if eps_pct[i] > x_max {
      x_max = eps_pct[i]
    }
    if curve.stress_mpa[i] > y_max {
      y_max = curve.stress_mpa[i]
    }
  }
  let x_hi = v02_safe_upper(x_max, 1.08, 1.0)
  let y_hi = v02_safe_upper(y_max, 1.18, 100.0)
  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: 0.0,
    x_max: x_hi,
    y_min: 0.0,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Translucent toughness shading under stress-strain curve
  let poly = StringBuilder()
  poly.write_string(
    "\{fmt_fixed(amap.sx(eps_pct[0]), 2)},\{fmt_fixed(amap.sy(0.0), 2)} ",
  )
  for i = 0; i < n; i = i + 1 {
    poly.write_string(
      "\{fmt_fixed(amap.sx(eps_pct[i]), 2)},\{fmt_fixed(amap.sy(curve.stress_mpa[i]), 2)} ",
    )
  }
  poly.write_string(
    "\{fmt_fixed(amap.sx(eps_pct[n - 1]), 2)},\{fmt_fixed(amap.sy(0.0), 2)}",
  )
  buf.write_string(
    "<polygon points=\"\{poly.to_string()}\" fill=\"\{style.palette.series_color(0)}\" fill-opacity=\"0.14\"/>\n",
  )

  // 0.2% offset line: sigma(eps_%) = (E_GPa * 10) * (eps_% - 0.2)
  if props.young_modulus_gpa > 0.0 &&
    !props.young_modulus_gpa.is_nan() &&
    !props.young_modulus_gpa.is_inf() {
    let slope_mpa_per_pct = props.young_modulus_gpa * 10.0
    let target_y = if props.yield_strength_02_mpa * 1.25 < y_hi {
      props.yield_strength_02_mpa * 1.25
    } else {
      y_hi
    }
    let eps_top = 0.2 + target_y / slope_mpa_per_pct
    match
      v02_clip_segment_to_rect(
        amap.sx(0.2),
        amap.sy(0.0),
        amap.sx(eps_top),
        amap.sy(target_y),
        rect,
      ) {
      Some((cx1, cy1, cx2, cy2)) =>
        buf.write_string(
          "<line x1=\"\{fmt_fixed(cx1, 2)}\" y1=\"\{fmt_fixed(cy1, 2)}\" x2=\"\{fmt_fixed(cx2, 2)}\" y2=\"\{fmt_fixed(cy2, 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"0.9\" stroke-dasharray=\"2.8,1.8\"/>\n",
        )
      None => ()
    }
  }

  // Main engineering stress-strain curve
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, eps_pct, curve.stress_mpa)}\" fill=\"none\" stroke=\"\{style.palette.series_color(1)}\" stroke-width=\"1.25\"/>\n",
  )

  // Yield (sigma_0.2) and UTS markers with collision-free labels
  let placed : Array[(Double, Double, Double, Double)] = []
  let lbl_h = style.annotation_font_pt * 1.15
  let y_sx = amap.sx(props.yield_strain * 100.0)
  let y_sy = amap.sy(props.yield_strength_02_mpa)
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(y_sx, 2)}\" cy=\"\{fmt_fixed(y_sy, 2)}\" r=\"2.3\" fill=\"\{style.palette.calc}\" stroke=\"#FFFFFF\" stroke-width=\"0.6\"/>\n",
  )
  match
    v02_place_label(placed, y_sx, y_sy, 18.0, lbl_h, rect, [
      (12.0, -3.5),
      (-12.0, -3.5),
      (12.0, 9.5),
    ]) {
    Some((lx, ly)) =>
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" font-weight=\"600\" fill=\"\{style.palette.calc}\">\{render_sci_text("σ_{0.2}")}</text>\n",
      )
    None => ()
  }
  let u_sx = amap.sx(props.uniform_elongation * 100.0)
  let u_sy = amap.sy(props.uts_mpa)
  buf.write_string(
    "<circle cx=\"\{fmt_fixed(u_sx, 2)}\" cy=\"\{fmt_fixed(u_sy, 2)}\" r=\"2.3\" fill=\"\{style.palette.series_color(0)}\" stroke=\"#FFFFFF\" stroke-width=\"0.6\"/>\n",
  )
  match
    v02_place_label(placed, u_sx, u_sy, 18.0, lbl_h, rect, [
      (0.0, -5.5),
      (12.0, -4.0),
      (-12.0, -4.0),
    ]) {
    Some((lx, ly)) =>
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" font-weight=\"600\" fill=\"\{style.palette.series_color(0)}\">UTS</text>\n",
      )
    None => ()
  }

  v02_draw_badge(
    buf,
    rect,
    [
      "*{E} = \{fmt_fixed(props.young_modulus_gpa, 1)} GPa",
      "σ_{0.2} = \{fmt_fixed(props.yield_strength_02_mpa, 0)} MPa",
      "UTS = \{fmt_fixed(props.uts_mpa, 0)} MPa",
      "*{U}_{T} = \{fmt_fixed(props.toughness_mj_m3, 1)} MJ m^{-3}",
    ],
    style,
    anchor_right=true,
    anchor_bottom=true,
  )

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(0.0, x_hi, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(0.0, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "Engineering Strain (%)")
  v02_draw_y_label(buf, rect, "Engineering Stress (MPa)")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality 2D polar plot of directional Young's modulus `E(theta)` (GPa)
/// with concentric radial grid circles, angular spokes, and min/max GPa readout badge.
pub fn render_elastic_polar_svg(
  angles_deg : Array[Double],
  young_gpa : Array[Double],
  plane_label~ : String = "(001)",
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = if angles_deg.length() < young_gpa.length() {
    angles_deg.length()
  } else {
    young_gpa.length()
  }
  if n < 3 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut e_min = young_gpa[0]
  let mut e_max = young_gpa[0]
  for i = 0; i < n; i = i + 1 {
    if young_gpa[i] < e_min {
      e_min = young_gpa[i]
    }
    if young_gpa[i] > e_max {
      e_max = young_gpa[i]
    }
  }
  let r_ticks = compute_nice_ticks(
    0.0,
    v02_safe_upper(e_max, 1.12, 100.0),
    target_count=4,
    minor_subdivisions=1,
  )
  let r_max_val = if !r_ticks.major.is_empty() &&
    r_ticks.major[r_ticks.major.length() - 1] >= e_max {
    r_ticks.major[r_ticks.major.length() - 1]
  } else {
    e_max * 1.12
  }

  let top_m = if title.is_empty() { 14.0 } else { 22.0 }
  let bot_m = 14.0
  let right_panel_w = 58.0
  let avail_w = style.width_pt - right_panel_w - 20.0
  let avail_h = style.height_pt - top_m - bot_m
  let radius_pt = 0.44 * (if avail_w < avail_h { avail_w } else { avail_h })
  let cx = 14.0 + 0.5 * avail_w
  let cy = top_m + 0.5 * avail_h

  if !title.is_empty() {
    buf.write_string(
      "<text class=\"plot-title\" x=\"\{fmt_fixed(0.5 * style.width_pt, 2)}\" y=\"12.0\" text-anchor=\"middle\">\{render_sci_text(title)}</text>\n",
    )
  }

  // Concentric radial grid circles + GPa labels along 45 deg
  let pi = 3.141592653589793
  let deg2rad = pi / 180.0
  let n_rings = 4
  for k = 1; k <= n_rings; k = k + 1 {
    let frac = k.to_double() / n_rings.to_double()
    let rr = radius_pt * frac
    let is_outer = k == n_rings
    let stroke_col = if is_outer { style.palette.frame } else { "#CBD5E1" }
    let sw = if is_outer { "0.75" } else { "0.45" }
    let dash = if is_outer { "" } else { " stroke-dasharray=\"2.0,2.0\"" }
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(cx, 2)}\" cy=\"\{fmt_fixed(cy, 2)}\" r=\"\{fmt_fixed(rr, 2)}\" fill=\"none\" stroke=\"\{stroke_col}\" stroke-width=\"\{sw}\"\{dash}/>\n",
    )
    if k == 2 || k == n_rings {
      let rv = r_max_val * frac
      let lx = cx + rr * 0.7071 + 1.5
      let ly = cy - rr * 0.7071 - 1.5
      buf.write_string(
        "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" fill=\"\{style.palette.muted}\">\{fmt_fixed(rv, 0)}</text>\n",
      )
    }
  }

  // Angular spokes every 45 deg
  for k = 0; k < 8; k = k + 1 {
    let ang = k.to_double() * 45.0 * deg2rad
    let x2 = cx + radius_pt * @math.cos(ang)
    let y2 = cy - radius_pt * @math.sin(ang)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(cx, 2)}\" y1=\"\{fmt_fixed(cy, 2)}\" x2=\"\{fmt_fixed(x2, 2)}\" y2=\"\{fmt_fixed(y2, 2)}\" stroke=\"#E2E8F0\" stroke-width=\"0.42\"/>\n",
    )
  }

  // Cardinal angle labels
  buf.write_string(
    "<text class=\"tick-label\" x=\"\{fmt_fixed(cx + radius_pt + 4.0, 2)}\" y=\"\{fmt_fixed(cy + 2.2, 2)}\">0°</text>\n",
  )
  buf.write_string(
    "<text class=\"tick-label\" x=\"\{fmt_fixed(cx, 2)}\" y=\"\{fmt_fixed(cy - radius_pt - 3.5, 2)}\" text-anchor=\"middle\">90°</text>\n",
  )
  buf.write_string(
    "<text class=\"tick-label\" x=\"\{fmt_fixed(cx - radius_pt - 3.5, 2)}\" y=\"\{fmt_fixed(cy + 2.2, 2)}\" text-anchor=\"end\">180°</text>\n",
  )
  buf.write_string(
    "<text class=\"tick-label\" x=\"\{fmt_fixed(cx, 2)}\" y=\"\{fmt_fixed(cy + radius_pt + 8.5, 2)}\" text-anchor=\"middle\">270°</text>\n",
  )

  // Directional Young's modulus polygon
  let poly = StringBuilder()
  for i = 0; i < n; i = i + 1 {
    let rad = angles_deg[i] * deg2rad
    let r_pt = young_gpa[i] / r_max_val * radius_pt
    let px = cx + r_pt * @math.cos(rad)
    let py = cy - r_pt * @math.sin(rad)
    if i > 0 {
      poly.write_char(' ')
    }
    poly.write_string("\{fmt_fixed(px, 2)},\{fmt_fixed(py, 2)}")
  }
  buf.write_string(
    "<polygon points=\"\{poly.to_string()}\" fill=\"\{style.palette.series_color(0)}\" fill-opacity=\"0.24\" stroke=\"\{style.palette.series_color(1)}\" stroke-width=\"1.25\"/>\n",
  )

  // Min/Max GPa & plane readout badge on the right side
  let aniso = if e_min > 0.0 && !e_min.is_nan() && !e_min.is_inf() {
    e_max / e_min
  } else {
    1.0
  }
  let badge_rect : PlotRect = {
    x: style.width_pt - right_panel_w - 4.0,
    y: top_m + 6.0,
    w: right_panel_w,
    h: avail_h,
  }
  v02_draw_badge(
    buf,
    badge_rect,
    [
      "Plane \{plane_label}",
      "*{E}_{max} = \{fmt_fixed(e_max, 1)} GPa",
      "*{E}_{min} = \{fmt_fixed(e_min, 1)} GPa",
      "*{E}_{max}/*{E}_{min} = \{fmt_fixed(aniso, 2)}",
    ],
    style,
    anchor_right=true,
  )

  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality gas physisorption isotherm (`n` vs `p/p_0`) SVG
/// with optional highlighted BET linear window and `S_BET` / `C` readout badge.
pub fn render_isotherm_svg(
  iso : @sorption.Isotherm,
  bet? : @sorption.BetResult,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = iso.length()
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let mut y_max = 0.0
  for q in iso.quantity_mmol_g {
    if q > y_max {
      y_max = q
    }
  }
  let y_hi = v02_safe_upper(y_max, 1.18, 1.0)
  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: 0.0,
    x_max: 1.02,
    y_min: 0.0,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Highlight BET fitting window if provided
  match bet {
    Some(b) => {
      let x0 = amap.sx(b.p_min)
      let x1 = amap.sx(b.p_max)
      buf.write_string(
        "<rect x=\"\{fmt_fixed(x0, 2)}\" y=\"\{fmt_fixed(rect.y, 2)}\" width=\"\{fmt_fixed(x1 - x0, 2)}\" height=\"\{fmt_fixed(rect.h, 2)}\" fill=\"\{style.palette.series_color(0)}\" fill-opacity=\"0.12\"/>\n",
      )
      buf.write_string(
        "<line x1=\"\{fmt_fixed(x0, 2)}\" y1=\"\{fmt_fixed(rect.y, 2)}\" x2=\"\{fmt_fixed(x0, 2)}\" y2=\"\{fmt_fixed(rect.y + rect.h, 2)}\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"0.55\" stroke-dasharray=\"2.0,2.0\"/>\n",
      )
      buf.write_string(
        "<line x1=\"\{fmt_fixed(x1, 2)}\" y1=\"\{fmt_fixed(rect.y, 2)}\" x2=\"\{fmt_fixed(x1, 2)}\" y2=\"\{fmt_fixed(rect.y + rect.h, 2)}\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"0.55\" stroke-dasharray=\"2.0,2.0\"/>\n",
      )
    }
    None => ()
  }

  // Isotherm curve + markers
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, iso.rel_pressure, iso.quantity_mmol_g)}\" fill=\"none\" stroke=\"\{style.palette.series_color(1)}\" stroke-width=\"1.15\"/>\n",
  )
  draw_open_circles(
    buf,
    amap,
    iso.rel_pressure,
    iso.quantity_mmol_g,
    style.palette.series_color(1),
    radius=1.6,
    stroke_width=0.75,
    max_markers=80,
  )

  // Auto-select clear corner for BET badge (top-left for Type II/IV, bottom-right for Type I)
  match bet {
    Some(b) => {
      let mid_y = v02_interp_xy(iso.rel_pressure, iso.quantity_mmol_g, 0.25)
      let use_bot_right = mid_y > 0.55 * y_hi
      v02_draw_badge(
        buf,
        rect,
        [
          "*{S}_{BET} = \{fmt_fixed(b.surface_area_m2_g, 1)} m^{2} g^{-1}",
          "*{C} = \{fmt_fixed(b.c_constant, 1)}, *{R}^{2} = \{fmt_fixed(b.r_squared, 4)}",
        ],
        style,
        anchor_right=use_bot_right,
        anchor_bottom=use_bot_right,
      )
    }
    None => ()
  }

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(0.0, 1.0, target_count=6, minor_subdivisions=2),
    compute_nice_ticks(0.0, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "Relative Pressure *{p}/*{p}_{0}")
  v02_draw_y_label(buf, rect, "Amount Adsorbed *{n} (mmol g^{-1})")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality BJH mesopore size distribution (`dV/dlogD` vs `D` nm) SVG
/// with mean pore diameter indicator and total pore volume readout badge.
pub fn render_bjh_svg(
  bjh : @sorption.BjhResult,
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let n = if bjh.pore_diameter_nm.length() < bjh.dv_dlogd_cm3_g.length() {
    bjh.pore_diameter_nm.length()
  } else {
    bjh.dv_dlogd_cm3_g.length()
  }
  if n < 2 {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  // Sort ascending by pore diameter
  let pairs : Array[(Double, Double)] = Array::makei(n, fn(i) {
    (bjh.pore_diameter_nm[i], bjh.dv_dlogd_cm3_g[i])
  })
  pairs.sort_by(fn(a, b) { a.0.compare(b.0) })
  let xs = Array::makei(n, fn(i) { pairs[i].0 })
  let ys = Array::makei(n, fn(i) { pairs[i].1 })
  let x_min = xs[0]
  let x_max = xs[n - 1]
  let mut y_max = 0.0
  for y in ys {
    if y > y_max {
      y_max = y
    }
  }
  let x_span = v02_safe_span(x_min, x_max, 1.0)
  let x_lo = if x_min - 0.04 * x_span < 0.0 {
    0.0
  } else {
    x_min - 0.04 * x_span
  }
  let x_hi = x_max + 0.05 * x_span
  let y_hi = v02_safe_upper(y_max, 1.22, 1.0)

  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: 0.0,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // Shaded mesopore distribution area
  let poly = StringBuilder()
  poly.write_string(
    "\{fmt_fixed(amap.sx(xs[0]), 2)},\{fmt_fixed(amap.sy(0.0), 2)} ",
  )
  for i = 0; i < n; i = i + 1 {
    poly.write_string(
      "\{fmt_fixed(amap.sx(xs[i]), 2)},\{fmt_fixed(amap.sy(ys[i]), 2)} ",
    )
  }
  poly.write_string(
    "\{fmt_fixed(amap.sx(xs[n - 1]), 2)},\{fmt_fixed(amap.sy(0.0), 2)}",
  )
  buf.write_string(
    "<polygon points=\"\{poly.to_string()}\" fill=\"\{style.palette.series_color(0)}\" fill-opacity=\"0.24\"/>\n",
  )
  buf.write_string(
    "<polyline points=\"\{polyline_str(amap, xs, ys)}\" fill=\"none\" stroke=\"\{style.palette.series_color(0)}\" stroke-width=\"1.2\"/>\n",
  )

  // Mean pore diameter vertical indicator
  if bjh.mean_pore_diameter_nm >= x_lo && bjh.mean_pore_diameter_nm <= x_hi {
    let mx = amap.sx(bjh.mean_pore_diameter_nm)
    buf.write_string(
      "<line x1=\"\{fmt_fixed(mx, 2)}\" y1=\"\{fmt_fixed(rect.y + 2.0, 2)}\" x2=\"\{fmt_fixed(mx, 2)}\" y2=\"\{fmt_fixed(rect.y + rect.h, 2)}\" stroke=\"\{style.palette.calc}\" stroke-width=\"0.85\" stroke-dasharray=\"2.8,2.0\"/>\n",
    )
  }

  v02_draw_badge(
    buf,
    rect,
    [
      "*{D}_{mean} = \{fmt_fixed(bjh.mean_pore_diameter_nm, 2)} nm",
      "*{V}_{pore} = \{fmt_fixed(bjh.total_pore_volume_cm3_g, 3)} cm^{3} g^{-1}",
    ],
    style,
    anchor_right=true,
  )

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_lo, x_hi, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(0.0, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, "Pore Diameter *{D} (nm)")
  v02_draw_y_label(buf, rect, "d*{V}/dlog*{D} (cm^{3} g^{-1})")
  buf.write_string("</svg>\n")
  buf.to_string()
}

///|
/// Renders a publication-quality 2D multi-objective Pareto frontier scatter plot SVG
/// showing all candidates, highlighted non-dominated frontier line & markers, and hypervolume badge.
pub fn render_pareto_svg(
  objectives : Array[Array[Double]],
  pareto : @discovery.ParetoResult,
  x_label~ : String = "Objective 1",
  y_label~ : String = "Objective 2",
  preset~ : JournalPreset = NatureSingle,
  title~ : String = "",
) -> String {
  let style = PlotStyle::from_preset(preset)
  let buf = StringBuilder()
  svg_begin(buf, style)
  let all_x : Array[Double] = []
  let all_y : Array[Double] = []
  let mut has_pts = false
  let mut x_min = 0.0
  let mut x_max = 0.0
  let mut y_min = 0.0
  let mut y_max = 0.0
  for row in objectives {
    if row.length() >= 2 {
      let xv = row[0]
      let yv = row[1]
      all_x.push(xv)
      all_y.push(yv)
      if !has_pts {
        has_pts = true
        x_min = xv
        x_max = xv
        y_min = yv
        y_max = yv
      } else {
        if xv < x_min {
          x_min = xv
        }
        if xv > x_max {
          x_max = xv
        }
        if yv < y_min {
          y_min = yv
        }
        if yv > y_max {
          y_max = yv
        }
      }
    }
  }
  let front_pts : Array[(Double, Double, String)] = []
  for i = 0; i < pareto.front_objectives.length(); i = i + 1 {
    let row = pareto.front_objectives[i]
    if row.length() >= 2 {
      let xv = row[0]
      let yv = row[1]
      let lbl = if i < pareto.front_labels.length() {
        pareto.front_labels[i]
      } else {
        ""
      }
      front_pts.push((xv, yv, lbl))
      if !has_pts {
        has_pts = true
        x_min = xv
        x_max = xv
        y_min = yv
        y_max = yv
      } else {
        if xv < x_min {
          x_min = xv
        }
        if xv > x_max {
          x_max = xv
        }
        if yv < y_min {
          y_min = yv
        }
        if yv > y_max {
          y_max = yv
        }
      }
    }
  }
  if !has_pts {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let x_span = v02_safe_span(x_min, x_max, 1.0)
  let y_span = v02_safe_span(y_min, y_max, 1.0)
  let x_lo = x_min - 0.10 * x_span
  let x_hi = x_max + 0.12 * x_span
  let y_lo = y_min - 0.12 * y_span
  let y_hi = y_max + 0.18 * y_span

  let rect = v02_plot_rect(style, title)
  let amap : AxisMap = {
    rect,
    x_min: x_lo,
    x_max: x_hi,
    y_min: y_lo,
    y_max: y_hi,
    invert_x: false,
  }
  v02_draw_title(buf, rect, title)

  // All candidate scatter points
  let front_idx_set : Map[Int32, Bool] = Map([])
  for idx in pareto.front_indices {
    front_idx_set.set(idx, true)
  }
  for i = 0; i < all_x.length(); i = i + 1 {
    if front_idx_set.contains(i) {
      continue
    }
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(amap.sx(all_x[i]), 2)}\" cy=\"\{fmt_fixed(amap.sy(all_y[i]), 2)}\" r=\"2.0\" fill=\"\{style.palette.muted}\" fill-opacity=\"0.48\" stroke=\"#FFFFFF\" stroke-width=\"0.35\"/>\n",
    )
  }

  // Sort Pareto front points by x and draw connecting frontier polyline + highlighted markers
  front_pts.sort_by(fn(a, b) { a.0.compare(b.0) })
  if front_pts.length() >= 2 {
    let fx = Array::makei(front_pts.length(), fn(k) { front_pts[k].0 })
    let fy = Array::makei(front_pts.length(), fn(k) { front_pts[k].1 })
    buf.write_string(
      "<polyline points=\"\{polyline_str(amap, fx, fy)}\" fill=\"none\" stroke=\"\{style.palette.calc}\" stroke-width=\"1.25\" stroke-dasharray=\"3.0,1.6\"/>\n",
    )
  }
  let placed : Array[(Double, Double, Double, Double)] = []
  let lbl_h = style.annotation_font_pt * 1.15
  // Reserve badge area in bottom-left
  let badge_lines : Array[String] = ["Pareto front: \{front_pts.length()}"]
  match pareto.hypervolume {
    Some(hv) => badge_lines.push("HV = \{fmt_fixed(hv, 3)}")
    None => ()
  }
  placed.push(
    (rect.x + 2.0, rect.y + rect.h - 24.0, rect.x + 62.0, rect.y + rect.h - 2.0),
  )

  for k = 0; k < front_pts.length(); k = k + 1 {
    let sx = amap.sx(front_pts[k].0)
    let sy = amap.sy(front_pts[k].1)
    buf.write_string(
      "<circle cx=\"\{fmt_fixed(sx, 2)}\" cy=\"\{fmt_fixed(sy, 2)}\" r=\"2.7\" fill=\"\{style.palette.calc}\" stroke=\"#FFFFFF\" stroke-width=\"0.65\"/>\n",
    )
    let lbl = front_pts[k].2
    if !lbl.is_empty() && k < 6 {
      let lw = v02_visible_len(lbl).to_double() *
        style.annotation_font_pt *
        0.54 +
        2.0
      match
        v02_place_label(placed, sx, sy, lw, lbl_h, rect, [
          (0.0, -5.5),
          (12.0, -3.5),
          (-12.0, -3.5),
          (0.0, 10.0),
        ]) {
        Some((lx, ly)) =>
          buf.write_string(
            "<text class=\"ann-text\" x=\"\{fmt_fixed(lx, 2)}\" y=\"\{fmt_fixed(ly, 2)}\" text-anchor=\"middle\" font-weight=\"600\">\{render_sci_text(lbl)}</text>\n",
          )
        None => ()
      }
    }
  }

  v02_draw_badge(
    buf,
    rect,
    badge_lines,
    style,
    anchor_right=false,
    anchor_bottom=true,
  )

  draw_frame_and_ticks(
    buf,
    amap,
    style,
    compute_nice_ticks(x_lo, x_hi, target_count=5, minor_subdivisions=2),
    compute_nice_ticks(y_lo, y_hi, target_count=5, minor_subdivisions=2),
  )
  v02_draw_x_label(buf, rect, style, x_label)
  v02_draw_y_label(buf, rect, y_label)
  buf.write_string("</svg>\n")
  buf.to_string()
}
