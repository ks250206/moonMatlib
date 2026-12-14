///|
/// Lightweight SVG scene parser converting `plot`-generated SVGs into a clean vector
/// `Scene` intermediate representation consumed by PDF, EPS, and high-DPI raster backends.

///|
#derive(Eq, Debug)
pub(all) suberror ExportError {
  InvalidSvg(String)
  EncodeFailed(String)
}

///|
/// Supported output formats for publication figures.
#derive(Eq, Debug)
pub(all) enum ExportFormat {
  Svg
  Pdf
  Eps
  Png
  Tiff
  Jpeg
  Bmp
}

///|
priv struct Rgba {
  r : Int32
  g : Int32
  b : Int32
  a : Double
}

///|
priv struct TextRun {
  text : String
  dy : Double
  font_scale : Double
  italic : Bool
  bold : Bool
}

///|
priv enum DrawCmd {
  FillRect(Double, Double, Double, Double, Rgba)
  StrokeRect(Double, Double, Double, Double, Rgba, Double)
  Line(Double, Double, Double, Double, Rgba, Double, Array[Double])
  Circle(Double, Double, Double, Rgba?, Rgba?, Double)
  Path(Array[(Double, Double)], Bool, Rgba?, Rgba?, Double, Array[Double])
  Text(
    Double,
    Double,
    Array[TextRun],
    Double,
    Rgba,
    String, // anchor: start / middle / end
    Double, // rotate_deg (-90 or 0)
    Double, // rot_cx
    Double, // rot_cy
  )
  PushClip(Double, Double, Double, Double)
  PopClip
}

///|
priv struct Scene {
  width_pt : Double
  height_pt : Double
  cmds : Array[DrawCmd]
}

///|
fn parse_hex_nibble(c : Char) -> Int32 {
  if c >= '0' && c <= '9' {
    c.to_int() - '0'.to_int()
  } else if c >= 'a' && c <= 'f' {
    10 + c.to_int() - 'a'.to_int()
  } else if c >= 'A' && c <= 'F' {
    10 + c.to_int() - 'A'.to_int()
  } else {
    0
  }
}

///|
fn parse_hex_color(s : String, alpha : Double) -> Rgba? {
  let t = trim_ws(s)
  if t.is_empty() || t == "none" {
    return None
  }
  let cs = t.to_array()
  if cs.length() == 7 && cs[0] == '#' {
    let r = parse_hex_nibble(cs[1]) * 16 + parse_hex_nibble(cs[2])
    let g = parse_hex_nibble(cs[3]) * 16 + parse_hex_nibble(cs[4])
    let b = parse_hex_nibble(cs[5]) * 16 + parse_hex_nibble(cs[6])
    Some({ r, g, b, a: alpha, })
  } else if cs.length() == 4 && cs[0] == '#' {
    let r = parse_hex_nibble(cs[1]) * 17
    let g = parse_hex_nibble(cs[2]) * 17
    let b = parse_hex_nibble(cs[3]) * 17
    Some({ r, g, b, a: alpha, })
  } else {
    Some({ r: 26, g: 26, b: 26, a: alpha, })
  }
}

///|
fn trim_ws(s : String) -> String {
  let cs = s.to_array()
  let mut lo = 0
  let mut hi = cs.length()
  while lo < hi &&
        (cs[lo] == ' ' || cs[lo] == '\t' || cs[lo] == '\n' || cs[lo] == '\r') {
    lo += 1
  }
  while hi > lo &&
        (
          cs[hi - 1] == ' ' ||
          cs[hi - 1] == '\t' ||
          cs[hi - 1] == '\n' ||
          cs[hi - 1] == '\r'
        ) {
    hi -= 1
  }
  let buf = StringBuilder()
  for i = lo; i < hi; i = i + 1 {
    buf.write_char(cs[i])
  }
  buf.to_string()
}

///|
fn parse_f64_opt(s : String) -> Double? {
  let t = trim_ws(s)
  if t.is_empty() {
    return None
  }
  // Strip trailing unit like "px", "pt", "mm", "%"
  let cs = t.to_array()
  let mut end = cs.length()
  while end > 0 &&
        !((cs[end - 1] >= '0' && cs[end - 1] <= '9') ||
        cs[end - 1] == '.' ||
        cs[end - 1] == '-' ||
        cs[end - 1] == '+') {
    end -= 1
  }
  if end == 0 {
    return None
  }
  let buf = StringBuilder()
  for i = 0; i < end; i = i + 1 {
    buf.write_char(cs[i])
  }
  let v = @string.parse_double(buf.to_string()) catch { _ => return None }
  if v.is_nan() || v.is_inf() {
    None
  } else {
    Some(v)
  }
}

///|
fn parse_attr_map(tag_body : String) -> Map[String, String] {
  let map : Map[String, String] = Map([])
  let cs = tag_body.to_array()
  let n = cs.length()
  let mut i = 0
  // Skip tag name
  while i < n &&
        cs[i] != ' ' &&
        cs[i] != '\t' &&
        cs[i] != '\n' &&
        cs[i] != '\r' &&
        cs[i] != '/' {
    i += 1
  }
  while i < n {
    while i < n &&
          (
            cs[i] == ' ' ||
            cs[i] == '\t' ||
            cs[i] == '\n' ||
            cs[i] == '\r' ||
            cs[i] == '/'
          ) {
      i += 1
    }
    if i >= n {
      break
    }
    let kbuf = StringBuilder()
    while i < n && cs[i] != '=' && cs[i] != ' ' && cs[i] != '/' {
      kbuf.write_char(cs[i])
      i += 1
    }
    let key = kbuf.to_string()
    while i < n && (cs[i] == ' ' || cs[i] == '=') {
      i += 1
    }
    if i >= n {
      break
    }
    let vbuf = StringBuilder()
    if cs[i] == '"' || cs[i] == '\'' {
      let q = cs[i]
      i += 1
      while i < n && cs[i] != q {
        vbuf.write_char(cs[i])
        i += 1
      }
      if i < n {
        i += 1
      }
    } else {
      while i < n && cs[i] != ' ' && cs[i] != '/' {
        vbuf.write_char(cs[i])
        i += 1
      }
    }
    if !key.is_empty() {
      map.set(key, vbuf.to_string())
    }
  }
  map
}

///|
fn parse_inline_style(style_str : String) -> Map[String, String] {
  let map : Map[String, String] = Map([])
  let cs = style_str.to_array()
  let n = cs.length()
  let mut i = 0
  while i < n {
    let kbuf = StringBuilder()
    while i < n && cs[i] != ':' && cs[i] != ';' {
      kbuf.write_char(cs[i])
      i += 1
    }
    if i >= n || cs[i] == ';' {
      i += 1
      continue
    }
    i += 1 // skip ':'
    let vbuf = StringBuilder()
    while i < n && cs[i] != ';' {
      vbuf.write_char(cs[i])
      i += 1
    }
    if i < n && cs[i] == ';' {
      i += 1
    }
    let k = trim_ws(kbuf.to_string())
    let v = trim_ws(vbuf.to_string())
    if !k.is_empty() {
      map.set(k, v)
    }
  }
  map
}

///|
fn parse_number_list(s : String) -> Array[Double] {
  let out : Array[Double] = []
  let cs = s.to_array()
  let buf = StringBuilder()
  for ch in cs {
    if ch == ',' || ch == ' ' || ch == '\t' {
      match parse_f64_opt(buf.to_string()) {
        Some(v) => out.push(v)
        None => ()
      }
      buf.reset()
    } else {
      buf.write_char(ch)
    }
  }
  match parse_f64_opt(buf.to_string()) {
    Some(v) => out.push(v)
    None => ()
  }
  out
}

///|
fn parse_dash_array(s : String) -> Array[Double] {
  let out : Array[Double] = []
  for v in parse_number_list(s) {
    if v > 0.0 {
      out.push(v)
    }
  }
  out
}

///|
fn parse_path_points(d : String) -> (Array[(Double, Double)], Bool) {
  let pts : Array[(Double, Double)] = []
  let mut closed = false
  let cs = d.to_array()
  let n = cs.length()
  let mut i = 0
  let nums : Array[Double] = []
  while i < n {
    let c = cs[i]
    if c == 'Z' || c == 'z' {
      closed = true
      i += 1
    } else if (c >= '0' && c <= '9') || c == '-' || c == '.' || c == '+' {
      let nb = StringBuilder()
      nb.write_char(c)
      i += 1
      while i < n &&
            (
              (cs[i] >= '0' && cs[i] <= '9') ||
              cs[i] == '.' ||
              cs[i] == 'e' ||
              cs[i] == 'E'
            ) {
        nb.write_char(cs[i])
        i += 1
      }
      match parse_f64_opt(nb.to_string()) {
        Some(v) => nums.push(v)
        None => ()
      }
    } else {
      i += 1
    }
  }
  let mut k = 0
  while k + 1 < nums.length() {
    pts.push((nums[k], nums[k + 1]))
    k += 2
  }
  (pts, closed)
}

///|
fn decode_xml_entities(s : String) -> String {
  let cs = s.to_array()
  let n = cs.length()
  let buf = StringBuilder()
  let mut i = 0
  while i < n {
    if cs[i] == '&' {
      let mut j = i + 1
      let eb = StringBuilder()
      while j < n && cs[j] != ';' && j - i < 12 {
        eb.write_char(cs[j])
        j += 1
      }
      if j < n && cs[j] == ';' {
        let ent = eb.to_string()
        if ent == "amp" {
          buf.write_char('&')
        } else if ent == "lt" {
          buf.write_char('<')
        } else if ent == "gt" {
          buf.write_char('>')
        } else if ent == "quot" {
          buf.write_char('"')
        } else if ent == "#39" {
          buf.write_char('\'')
        } else if ent == "#8203" {
          // Zero-width space used only for SVG dy reset: omit
          ()
        } else if ent.has_prefix("#") {
          let ecs = ent.to_array()
          let nb = StringBuilder()
          for m = 1; m < ecs.length(); m = m + 1 {
            nb.write_char(ecs[m])
          }
          let code = @string.parse_int(nb.to_string()) catch { _ => 32 }
          buf.write_char(Int32::unsafe_to_char(code))
        }
        i = j + 1
        continue
      }
    }
    buf.write_char(cs[i])
    i += 1
  }
  buf.to_string()
}

///|
fn parse_text_runs(inner_xml : String, base_bold : Bool) -> Array[TextRun] {
  let runs : Array[TextRun] = []
  let cs = inner_xml.to_array()
  let n = cs.length()
  let mut i = 0
  let mut cur_dy = 0.0
  let plain = StringBuilder()
  let flush_plain = fn() {
    let txt = decode_xml_entities(plain.to_string())
    plain.reset()
    if !txt.is_empty() {
      runs.push({
        text: txt,
        dy: cur_dy,
        font_scale: 1.0,
        italic: false,
        bold: base_bold,
      })
    }
  }
  while i < n {
    if cs[i] == '<' {
      flush_plain()
      let tb = StringBuilder()
      i += 1
      while i < n && cs[i] != '>' {
        tb.write_char(cs[i])
        i += 1
      }
      if i < n {
        i += 1
      }
      let tag = trim_ws(tb.to_string())
      if tag.has_prefix("tspan") {
        let attrs = parse_attr_map(tag)
        let dy_delta = match attrs.get("dy") {
          Some(s) => parse_f64_opt(s).unwrap_or(0.0)
          None => 0.0
        }
        cur_dy += dy_delta
        let fscale = match attrs.get("font-size") {
          Some(s) if s.contains("%") =>
            parse_f64_opt(s).unwrap_or(100.0) / 100.0
          _ => 1.0
        }
        let ital = attrs.get("font-style").unwrap_or("") == "italic"
        let cbuf = StringBuilder()
        while i < n && cs[i] != '<' {
          cbuf.write_char(cs[i])
          i += 1
        }
        // Skip </tspan>
        if i < n && cs[i] == '<' {
          while i < n && cs[i] != '>' {
            i += 1
          }
          if i < n {
            i += 1
          }
        }
        let txt = decode_xml_entities(cbuf.to_string())
        if !txt.is_empty() {
          runs.push({
            text: txt,
            dy: cur_dy,
            font_scale: fscale,
            italic: ital,
            bold: base_bold,
          })
        }
      }
    } else {
      plain.write_char(cs[i])
      i += 1
    }
  }
  flush_plain()
  runs
}

///|
priv struct CssRules {
  frame_color : String
  frame_sw : Double
  text_color : String
  tick_font : Double
  label_font : Double
  title_font : Double
  legend_font : Double
  ann_font : Double
  panel_font : Double
}

///|
fn extract_css_value(css : String, selector : String, prop : String) -> String? {
  let s_idx = find_str(css, selector, 0)
  if s_idx < 0 {
    return None
  }
  let brace_open = find_str(css, "{", s_idx)
  let brace_close = find_str(css, "}", brace_open + 1)
  if brace_open < 0 || brace_close < 0 {
    return None
  }
  let body = sub_str(css, brace_open + 1, brace_close)
  let map = parse_inline_style(body)
  map.get(prop)
}

///|
fn find_str(hay : String, needle : String, start : Int32) -> Int32 {
  let h = hay.to_array()
  let nd = needle.to_array()
  if nd.length() == 0 || start + nd.length() > h.length() {
    return -1
  }
  for i = start; i <= h.length() - nd.length(); i = i + 1 {
    let mut ok = true
    for j = 0; j < nd.length(); j = j + 1 {
      if h[i + j] != nd[j] {
        ok = false
        break
      }
    }
    if ok {
      return i
    }
  }
  -1
}

///|
fn sub_str(s : String, start : Int32, end_idx : Int32) -> String {
  let cs = s.to_array()
  let hi = if end_idx < cs.length() { end_idx } else { cs.length() }
  let buf = StringBuilder()
  for i = start; i < hi; i = i + 1 {
    buf.write_char(cs[i])
  }
  buf.to_string()
}

///|
fn parse_css_rules(css : String) -> CssRules {
  {
    frame_color: extract_css_value(css, ".axis-frame", "stroke").unwrap_or(
      "#1A1A1A",
    ),
    frame_sw: extract_css_value(css, ".axis-frame", "stroke-width")
    .bind(parse_f64_opt)
    .unwrap_or(0.75),
    text_color: match extract_css_value(css, "text:not([fill]) {", "fill") {
      Some(c) => c
      None => extract_css_value(css, "text {", "fill").unwrap_or("#1A1A1A")
    },
    tick_font: extract_css_value(css, ".tick-label", "font-size")
    .bind(parse_f64_opt)
    .unwrap_or(7.0),
    label_font: extract_css_value(css, ".axis-label", "font-size")
    .bind(parse_f64_opt)
    .unwrap_or(8.0),
    title_font: extract_css_value(css, ".plot-title", "font-size")
    .bind(parse_f64_opt)
    .unwrap_or(8.5),
    legend_font: extract_css_value(css, ".legend-text", "font-size")
    .bind(parse_f64_opt)
    .unwrap_or(6.8),
    ann_font: extract_css_value(css, ".ann-text", "font-size")
    .bind(parse_f64_opt)
    .unwrap_or(6.2),
    panel_font: extract_css_value(css, ".panel-label", "font-size")
    .bind(parse_f64_opt)
    .unwrap_or(10.0),
  }
}

///|
priv struct GState {
  tx : Double
  ty : Double
  stroke : String?
  stroke_width : Double?
  fill : String?
  opacity : Double
  has_clip : Bool
}

///|
/// Opacity of one element: its own `opacity` attribute times the enclosing groups' opacity.
fn element_opacity(
  attrs : Map[String, String],
  group_opacity : Double,
) -> Double {
  clamp_unit(attrs.get("opacity").bind(parse_f64_opt).unwrap_or(1.0)) *
  group_opacity
}

///|
/// `fill-opacity` / `stroke-opacity` (`key`) of an element times its overall opacity `base`.
fn channel_opacity(
  attrs : Map[String, String],
  key : String,
  base : Double,
) -> Double {
  clamp_unit(attrs.get(key).bind(parse_f64_opt).unwrap_or(1.0)) * base
}

///|
fn clamp_unit(v : Double) -> Double {
  if v.is_nan() || v < 0.0 {
    0.0
  } else if v > 1.0 {
    1.0
  } else {
    v
  }
}

///|
fn parse_svg_scene(svg : String) -> Scene raise ExportError {
  let svg_open = find_str(svg, "<svg", 0)
  if svg_open < 0 {
    raise InvalidSvg("missing <svg> root element")
  }
  let svg_gt = find_str(svg, ">", svg_open)
  let root_attrs = parse_attr_map(sub_str(svg, svg_open + 1, svg_gt))
  let mut w_pt = 252.28
  let mut h_pt = 204.09
  match root_attrs.get("viewBox") {
    Some(vb) => {
      let nums = parse_number_list(vb)
      if nums.length() >= 4 {
        w_pt = nums[2]
        h_pt = nums[3]
      }
    }
    None => ()
  }
  // Parse <style>
  let css = {
    let s0 = find_str(svg, "<style>", 0)
    let s1 = find_str(svg, "</style>", 0)
    if s0 >= 0 && s1 > s0 {
      sub_str(svg, s0 + 7, s1)
    } else {
      ""
    }
  }
  let rules = parse_css_rules(css)

  // First pass: collect clipPath definitions (id -> (x, y, w, h))
  let clips : Map[String, (Double, Double, Double, Double)] = Map([])
  let mut cp_cursor = 0
  while true {
    let c0 = find_str(svg, "<clipPath", cp_cursor)
    if c0 < 0 {
      break
    }
    let cgt = find_str(svg, ">", c0)
    let cend = find_str(svg, "</clipPath>", cgt + 1)
    if cgt < 0 || cend < 0 {
      break
    }
    let cattrs = parse_attr_map(sub_str(svg, c0 + 1, cgt))
    let r0 = find_str(svg, "<rect", cgt + 1)
    if r0 >= 0 && r0 < cend {
      let rgt = find_str(svg, ">", r0)
      let rattrs = parse_attr_map(sub_str(svg, r0 + 1, rgt))
      match cattrs.get("id") {
        Some(id) =>
          clips.set(
            id,
            (
              rattrs.get("x").bind(parse_f64_opt).unwrap_or(0.0),
              rattrs.get("y").bind(parse_f64_opt).unwrap_or(0.0),
              rattrs.get("width").bind(parse_f64_opt).unwrap_or(0.0),
              rattrs.get("height").bind(parse_f64_opt).unwrap_or(0.0),
            ),
          )
        None => ()
      }
    }
    cp_cursor = cend + 11
  }

  // Second pass: walk elements and emit DrawCmds
  let cmds : Array[DrawCmd] = []
  let stack : Array[GState] = [
    {
      tx: 0.0,
      ty: 0.0,
      stroke: None,
      stroke_width: None,
      fill: None,
      opacity: 1.0,
      has_clip: false,
    },
  ]
  let cs = svg.to_array()
  let n = cs.length()
  let mut i = svg_gt + 1
  let mut in_defs = false
  let mut in_style = false
  while i < n {
    if cs[i] != '<' {
      i += 1
      continue
    }
    let gt = find_str(svg, ">", i + 1)
    if gt < 0 {
      break
    }
    let raw_tag = trim_ws(sub_str(svg, i + 1, gt))
    i = gt + 1
    if raw_tag.has_prefix("style") {
      in_style = true
      continue
    }
    if raw_tag == "/style" {
      in_style = false
      continue
    }
    if raw_tag.has_prefix("defs") {
      if !raw_tag.has_suffix("/") {
        in_defs = true
      }
      continue
    }
    if raw_tag == "/defs" {
      in_defs = false
      continue
    }
    if in_style || in_defs {
      continue
    }
    let cur = stack[stack.length() - 1]
    if raw_tag.has_prefix("g ") || raw_tag == "g" {
      let attrs = parse_attr_map(raw_tag)
      let mut ntx = cur.tx
      let mut nty = cur.ty
      match attrs.get("transform") {
        Some(tr) if tr.has_prefix("translate(") => {
          let p0 = find_str(tr, "(", 0)
          let p1 = find_str(tr, ")", p0 + 1)
          if p0 >= 0 && p1 > p0 {
            let vals = parse_number_list(sub_str(tr, p0 + 1, p1))
            if vals.length() >= 2 {
              ntx += vals[0]
              nty += vals[1]
            }
          }
        }
        _ => ()
      }
      let mut has_clip = false
      match attrs.get("clip-path") {
        Some(cp) => {
          let h = find_str(cp, "#", 0)
          let p1 = find_str(cp, ")", h + 1)
          if h >= 0 && p1 > h {
            let cid = sub_str(cp, h + 1, p1)
            match clips.get(cid) {
              Some((cx, cy, cw, ch)) => {
                cmds.push(PushClip(cx + ntx, cy + nty, cw, ch))
                has_clip = true
              }
              None => ()
            }
          }
        }
        None => ()
      }
      let op = element_opacity(attrs, cur.opacity)
      let st = match attrs.get("stroke") {
        Some(s) => Some(s)
        None => cur.stroke
      }
      let sw = match attrs.get("stroke-width").bind(parse_f64_opt) {
        Some(v) => Some(v)
        None => cur.stroke_width
      }
      let fl = match attrs.get("fill") {
        Some(f) => Some(f)
        None => cur.fill
      }
      stack.push({
        tx: ntx,
        ty: nty,
        stroke: st,
        stroke_width: sw,
        fill: fl,
        opacity: op,
        has_clip,
      })
      continue
    }
    if raw_tag == "/g" {
      if stack.length() > 1 {
        let popped = stack.pop().unwrap()
        if popped.has_clip {
          cmds.push(PopClip)
        }
      }
      continue
    }
    if raw_tag.has_prefix("rect") {
      let attrs = parse_attr_map(raw_tag)
      let cls = attrs.get("class").unwrap_or("")
      let rx = attrs.get("x").bind(parse_f64_opt).unwrap_or(0.0) + cur.tx
      let ry = attrs.get("y").bind(parse_f64_opt).unwrap_or(0.0) + cur.ty
      let rw = attrs.get("width").bind(parse_f64_opt).unwrap_or(0.0)
      let rh = attrs.get("height").bind(parse_f64_opt).unwrap_or(0.0)
      let el_op = element_opacity(attrs, cur.opacity)
      let fop = channel_opacity(attrs, "fill-opacity", el_op)
      let sop = channel_opacity(attrs, "stroke-opacity", el_op)
      if cls == "axis-frame" {
        match parse_hex_color(rules.frame_color, el_op) {
          Some(c) => cmds.push(StrokeRect(rx, ry, rw, rh, c, rules.frame_sw))
          None => ()
        }
      } else {
        match attrs.get("fill") {
          Some(fs) =>
            match parse_hex_color(fs, fop) {
              Some(c) => cmds.push(FillRect(rx, ry, rw, rh, c))
              None => ()
            }
          None => ()
        }
        match attrs.get("stroke") {
          Some(ss) =>
            match parse_hex_color(ss, sop) {
              Some(c) => {
                let sw = attrs
                  .get("stroke-width")
                  .bind(parse_f64_opt)
                  .unwrap_or(0.7)
                cmds.push(StrokeRect(rx, ry, rw, rh, c, sw))
              }
              None => ()
            }
          None => ()
        }
      }
      continue
    }
    if raw_tag.has_prefix("line") {
      let attrs = parse_attr_map(raw_tag)
      let cls = attrs.get("class").unwrap_or("")
      let x1 = attrs.get("x1").bind(parse_f64_opt).unwrap_or(0.0) + cur.tx
      let y1 = attrs.get("y1").bind(parse_f64_opt).unwrap_or(0.0) + cur.ty
      let x2 = attrs.get("x2").bind(parse_f64_opt).unwrap_or(0.0) + cur.tx
      let y2 = attrs.get("y2").bind(parse_f64_opt).unwrap_or(0.0) + cur.ty
      let (col_str, sw) = if cls == "tick-major" {
        (rules.frame_color, 0.65)
      } else if cls == "tick-minor" {
        (rules.frame_color, 0.45)
      } else if cls == "axis-frame" {
        (rules.frame_color, rules.frame_sw)
      } else {
        (
          attrs.get("stroke").unwrap_or(cur.stroke.unwrap_or(rules.frame_color)),
          attrs
          .get("stroke-width")
          .bind(parse_f64_opt)
          .unwrap_or(cur.stroke_width.unwrap_or(0.75)),
        )
      }
      let dash = match attrs.get("stroke-dasharray") {
        Some(ds) => parse_dash_array(ds)
        None => []
      }
      let sop = channel_opacity(
        attrs,
        "stroke-opacity",
        element_opacity(attrs, cur.opacity),
      )
      match parse_hex_color(col_str, sop) {
        Some(c) => cmds.push(Line(x1, y1, x2, y2, c, sw, dash))
        None => ()
      }
      continue
    }
    if raw_tag.has_prefix("circle") {
      let attrs = parse_attr_map(raw_tag)
      let cx = attrs.get("cx").bind(parse_f64_opt).unwrap_or(0.0) + cur.tx
      let cy = attrs.get("cy").bind(parse_f64_opt).unwrap_or(0.0) + cur.ty
      let r = attrs.get("r").bind(parse_f64_opt).unwrap_or(1.0)
      let f_str = attrs.get("fill").unwrap_or(cur.fill.unwrap_or("none"))
      let s_str = attrs.get("stroke").unwrap_or(cur.stroke.unwrap_or("none"))
      let sw = attrs
        .get("stroke-width")
        .bind(parse_f64_opt)
        .unwrap_or(cur.stroke_width.unwrap_or(0.6))
      let el_op = element_opacity(attrs, cur.opacity)
      let fop = channel_opacity(attrs, "fill-opacity", el_op)
      let sop = channel_opacity(attrs, "stroke-opacity", el_op)
      let fill_c = parse_hex_color(f_str, fop)
      let stroke_c = parse_hex_color(s_str, sop)
      cmds.push(Circle(cx, cy, r, fill_c, stroke_c, sw))
      continue
    }
    if raw_tag.has_prefix("polygon") || raw_tag.has_prefix("polyline") {
      let attrs = parse_attr_map(raw_tag)
      let closed = raw_tag.has_prefix("polygon")
      let vals = parse_number_list(attrs.get("points").unwrap_or(""))
      let n_pts = vals.length() / 2
      if n_pts >= 2 {
        let pts = Array::makei(n_pts, fn(k) {
          (vals[k * 2] + cur.tx, vals[k * 2 + 1] + cur.ty)
        })
        let el_op = element_opacity(attrs, cur.opacity)
        let fop = channel_opacity(attrs, "fill-opacity", el_op)
        let sop = channel_opacity(attrs, "stroke-opacity", el_op)
        let fill_c = parse_hex_color(attrs.get("fill").unwrap_or("none"), fop)
        let stroke_c = parse_hex_color(
          attrs.get("stroke").unwrap_or("none"),
          sop,
        )
        let sw = attrs.get("stroke-width").bind(parse_f64_opt).unwrap_or(1.0)
        let dash = match attrs.get("stroke-dasharray") {
          Some(ds) => parse_dash_array(ds)
          None => []
        }
        cmds.push(Path(pts, closed, fill_c, stroke_c, sw, dash))
      }
      continue
    }
    if raw_tag.has_prefix("path") {
      let attrs = parse_attr_map(raw_tag)
      let d = attrs.get("d").unwrap_or("")
      let (pts_raw, closed) = parse_path_points(d)
      if pts_raw.length() >= 2 {
        let pts = Array::makei(pts_raw.length(), fn(k) {
          (pts_raw[k].0 + cur.tx, pts_raw[k].1 + cur.ty)
        })
        let el_op = element_opacity(attrs, cur.opacity)
        let fop = channel_opacity(attrs, "fill-opacity", el_op)
        let sop = channel_opacity(attrs, "stroke-opacity", el_op)
        let fill_c = parse_hex_color(attrs.get("fill").unwrap_or("none"), fop)
        let stroke_c = parse_hex_color(
          attrs.get("stroke").unwrap_or("none"),
          sop,
        )
        let sw = attrs.get("stroke-width").bind(parse_f64_opt).unwrap_or(1.0)
        let dash = match attrs.get("stroke-dasharray") {
          Some(ds) => parse_dash_array(ds)
          None => []
        }
        cmds.push(Path(pts, closed, fill_c, stroke_c, sw, dash))
      }
      continue
    }
    if raw_tag.has_prefix("text") {
      let end_text = find_str(svg, "</text>", i)
      if end_text < 0 {
        continue
      }
      let inner = sub_str(svg, i, end_text)
      i = end_text + 7
      let attrs = parse_attr_map(raw_tag)
      let inline_st = parse_inline_style(attrs.get("style").unwrap_or(""))
      let cls = attrs.get("class").unwrap_or("")
      let tx = attrs.get("x").bind(parse_f64_opt).unwrap_or(0.0) + cur.tx
      let ty = attrs.get("y").bind(parse_f64_opt).unwrap_or(0.0) + cur.ty
      let (fsize, base_bold) = if cls == "tick-label" {
        (rules.tick_font, false)
      } else if cls == "axis-label" {
        (rules.label_font, false)
      } else if cls == "plot-title" {
        (rules.title_font, true)
      } else if cls == "legend-text" {
        (rules.legend_font, false)
      } else if cls == "ann-text" {
        (rules.ann_font, false)
      } else if cls == "panel-label" {
        (rules.panel_font, true)
      } else {
        (7.5, false)
      }
      let fw = inline_st
        .get("font-weight")
        .unwrap_or(attrs.get("font-weight").unwrap_or(""))
      let is_bold = base_bold || fw == "600" || fw == "700" || fw == "bold"
      let col_str = inline_st
        .get("fill")
        .unwrap_or(attrs.get("fill").unwrap_or(rules.text_color))
      let text_op = {
        let el_op = clamp_unit(
            inline_st
            .get("opacity")
            .bind(parse_f64_opt)
            .unwrap_or(attrs.get("opacity").bind(parse_f64_opt).unwrap_or(1.0)),
          ) *
          cur.opacity
        clamp_unit(
          inline_st
          .get("fill-opacity")
          .bind(parse_f64_opt)
          .unwrap_or(
            attrs.get("fill-opacity").bind(parse_f64_opt).unwrap_or(1.0),
          ),
        ) *
        el_op
      }
      let col = parse_hex_color(col_str, text_op).unwrap_or({
        r: 26,
        g: 26,
        b: 26,
        a: 1.0,
      })
      let anchor = attrs.get("text-anchor").unwrap_or("start")
      let mut rot = 0.0
      let mut rcx = tx
      let mut rcy = ty
      match attrs.get("transform") {
        Some(tr) if tr.has_prefix("rotate(") => {
          let p0 = find_str(tr, "(", 0)
          let p1 = find_str(tr, ")", p0 + 1)
          if p0 >= 0 && p1 > p0 {
            let vals = parse_number_list(sub_str(tr, p0 + 1, p1))
            if vals.length() >= 3 {
              rot = vals[0]
              rcx = vals[1] + cur.tx
              rcy = vals[2] + cur.ty
            }
          }
        }
        _ => ()
      }
      let runs = parse_text_runs(inner, is_bold)
      if !runs.is_empty() {
        cmds.push(Text(tx, ty, runs, fsize, col, anchor, rot, rcx, rcy))
      }
      continue
    }
  }
  { width_pt: w_pt, height_pt: h_pt, cmds, }
}
