///|
/// Pure-MoonBit publication-grade vector exporters:
/// - PDF 1.4 (`export_pdf`): exact physical `MediaBox` in pt, standard Type1 Helvetica/Symbol fonts,
///   true alpha transparency via ExtGState, clipping, dashes, Bezier circles, and exact xref table.
/// - EPS 3.0 (`export_eps`): Encapsulated PostScript with `%%HiResBoundingBox` for LaTeX / ACS / APS.

///|
/// Approximate proportional advance width (in units of font size) for Helvetica characters,
/// used for accurate `middle` and `end` text-anchor alignment in PDF/EPS/raster output.
fn char_advance_em(ch : Char) -> Double {
  match ch {
    ' ' | 'i' | 'l' | 'I' | '!' | '|' | '.' | ',' | ':' | ';' | '\'' => 0.28
    'f' | 'j' | 'r' | 't' | '(' | ')' | '[' | ']' | '/' | '-' | '\u2212' => 0.34
    '1' | 's' | 'c' | 'k' | 'v' | 'x' | 'y' | 'z' | 'a' | 'e' | 'o' | 'u' =>
      0.54
    '0' | '2' | '3' | '4' | '5' | '6' | '7' | '8' | '9' => 0.56
    'b' | 'd' | 'g' | 'h' | 'n' | 'p' | 'q' | '+' | '=' | '\u00d7' | '\u00b0' =>
      0.58
    'A'
    | 'B'
    | 'C'
    | 'D'
    | 'E'
    | 'F'
    | 'G'
    | 'H'
    | 'K'
    | 'L'
    | 'N'
    | 'O'
    | 'P'
    | 'Q'
    | 'R'
    | 'S'
    | 'T'
    | 'U'
    | 'V'
    | 'X'
    | 'Y'
    | 'Z' => 0.68
    'm' | 'w' | 'M' | 'W' | '%' => 0.86
    '\u03b8' | '\u03b1' | '\u03c7' => 0.56
    _ => 0.56
  }
}

///|
fn measure_runs_width(runs : Array[TextRun], base_font_pt : Double) -> Double {
  let mut w = 0.0
  for run in runs {
    let fs = base_font_pt * run.font_scale
    let bold_mul = if run.bold { 1.04 } else { 1.0 }
    for ch in run.text {
      w += char_advance_em(ch) * fs * bold_mul
    }
  }
  w
}

///|
fn pdf_rgb(c : Rgba) -> String {
  "\{fmt_fixed(c.r.to_double() / 255.0, 3)} \{fmt_fixed(c.g.to_double() / 255.0, 3)} \{fmt_fixed(c.b.to_double() / 255.0, 3)}"
}

///|
fn pdf_escape_char(ch : Char) -> String {
  match ch {
    '(' => "\\("
    ')' => "\\)"
    '\\' => "\\\\"
    _ => {
      let b = StringBuilder()
      b.write_char(ch)
      b.to_string()
    }
  }
}

///|
/// Maps special Greek / math Unicode characters to PostScript/PDF Type1 Symbol encoding.
fn symbol_font_code(ch : Char) -> String? {
  match ch {
    '\u03b8' => Some("q") // theta
    '\u03b1' => Some("a") // alpha
    '\u03c7' => Some("c") // chi
    '\u03b2' => Some("b") // beta
    '\u03b3' => Some("g") // gamma
    '\u03b4' => Some("d") // delta
    '\u03b5' => Some("e") // epsilon
    '\u03b7' => Some("h") // eta
    '\u03bb' => Some("l") // lambda
    '\u03bc' => Some("m") // mu
    '\u03bd' => Some("n") // nu
    '\u03c0' => Some("p") // pi
    '\u03c1' => Some("r") // rho
    '\u03c3' => Some("s") // sigma
    '\u03c4' => Some("t") // tau
    '\u03c6' => Some("f") // phi
    '\u03c8' => Some("y") // psi
    '\u03c9' => Some("w") // omega
    '\u0394' => Some("D") // Delta
    '\u03a3' => Some("S") // Sigma
    '\u03a6' => Some("F") // Phi
    '\u03a9' | '\u2126' => Some("W") // Omega / Ohm sign
    '\u00d7' => Some("\\264") // multiplication sign ×
    '\u2212' => Some("-") // minus sign −
    '\u00b0' => Some("\\260") // degree sign °
    _ => None
  }
}

///|
fn pdf_gs_name(alpha : Double) -> String {
  if alpha >= 0.95 {
    "/GS100"
  } else if alpha >= 0.70 {
    "/GS85"
  } else if alpha >= 0.30 {
    "/GS35"
  } else if alpha >= 0.21 {
    "/GS24"
  } else {
    "/GS18"
  }
}

///|
fn pdf_emit_circle_path(
  out : StringBuilder,
  cx : Double,
  cy : Double,
  r : Double,
) -> Unit {
  // Cubic Bezier circle approximation (k = 0.55228475 * r)
  let k = 0.55228475 * r
  let x_r = fmt_fixed(cx + r, 2)
  let x_l = fmt_fixed(cx - r, 2)
  let y_t = fmt_fixed(cy + r, 2)
  let y_b = fmt_fixed(cy - r, 2)
  let cxs = fmt_fixed(cx, 2)
  let cys = fmt_fixed(cy, 2)
  out.write_string("\{x_r} \{cys} m\n")
  out.write_string(
    "\{x_r} \{fmt_fixed(cy + k, 2)} \{fmt_fixed(cx + k, 2)} \{y_t} \{cxs} \{y_t} c\n",
  )
  out.write_string(
    "\{fmt_fixed(cx - k, 2)} \{y_t} \{x_l} \{fmt_fixed(cy + k, 2)} \{x_l} \{cys} c\n",
  )
  out.write_string(
    "\{x_l} \{fmt_fixed(cy - k, 2)} \{fmt_fixed(cx - k, 2)} \{y_b} \{cxs} \{y_b} c\n",
  )
  out.write_string(
    "\{fmt_fixed(cx + k, 2)} \{y_b} \{x_r} \{fmt_fixed(cy - k, 2)} \{x_r} \{cys} c\n",
  )
}

///|
fn pdf_emit_text(
  out : StringBuilder,
  tx : Double,
  ty : Double,
  h_pt : Double,
  runs : Array[TextRun],
  base_font_pt : Double,
  col : Rgba,
  anchor : String,
  rot_deg : Double,
  rot_cx : Double,
  rot_cy : Double,
) -> Unit {
  let total_w = measure_runs_width(runs, base_font_pt)
  let dx_anchor = if anchor == "middle" {
    -0.5 * total_w
  } else if anchor == "end" {
    -total_w
  } else {
    0.0
  }
  out.write_string("q /GS100 gs \{pdf_rgb(col)} rg\n")
  // Convert SVG (top-down) to PDF (bottom-up)
  if rot_deg.abs() > 1.0e-3 {
    // Rotate around (rot_cx, h_pt - rot_cy) by -rot_deg in PDF coords (SVG -90 deg CW -> PDF +90 deg CCW)
    let rad = -rot_deg * 0.017453292519943295
    let ca = fmt_fixed(@math.cos(rad), 4)
    let sa = fmt_fixed(@math.sin(rad), 4)
    let nsa = fmt_fixed(-@math.sin(rad), 4)
    let pcx = fmt_fixed(rot_cx, 2)
    let pcy = fmt_fixed(h_pt - rot_cy, 2)
    out.write_string(
      "1 0 0 1 \{pcx} \{pcy} cm \{ca} \{sa} \{nsa} \{ca} 0 0 cm\n",
    )
    let mut cur_x = tx - rot_cx + dx_anchor
    let base_y = -(ty - rot_cy)
    for run in runs {
      let fs = base_font_pt * run.font_scale
      let font_id = if run.italic {
        "/F3"
      } else if run.bold {
        "/F2"
      } else {
        "/F1"
      }
      let py = base_y - run.dy
      let bold_mul = if run.bold { 1.04 } else { 1.0 }
      for ch in run.text {
        let (fid, tok) = match symbol_font_code(ch) {
          Some(sym) => ("/F4", sym)
          None => (font_id, pdf_escape_char(ch))
        }
        out.write_string(
          "BT \{fid} \{fmt_fixed(fs, 2)} Tf 1 0 0 1 \{fmt_fixed(cur_x, 2)} \{fmt_fixed(py, 2)} Tm (\{tok}) Tj ET\n",
        )
        cur_x += char_advance_em(ch) * fs * bold_mul
      }
    }
  } else {
    let mut cur_x = tx + dx_anchor
    let base_y = h_pt - ty
    for run in runs {
      let fs = base_font_pt * run.font_scale
      let font_id = if run.italic {
        "/F3"
      } else if run.bold {
        "/F2"
      } else {
        "/F1"
      }
      let py = base_y - run.dy
      let bold_mul = if run.bold { 1.04 } else { 1.0 }
      for ch in run.text {
        let (fid, tok) = match symbol_font_code(ch) {
          Some(sym) => ("/F4", sym)
          None => (font_id, pdf_escape_char(ch))
        }
        out.write_string(
          "BT \{fid} \{fmt_fixed(fs, 2)} Tf 1 0 0 1 \{fmt_fixed(cur_x, 2)} \{fmt_fixed(py, 2)} Tm (\{tok}) Tj ET\n",
        )
        cur_x += char_advance_em(ch) * fs * bold_mul
      }
    }
  }
  out.write_string("Q\n")
}

///|
fn ascii_bytes(s : String) -> Bytes {
  let cs = s.to_array()
  let arr : FixedArray[Byte] = FixedArray::make(cs.length(), b'\x00')
  for i = 0; i < cs.length(); i = i + 1 {
    let code = cs[i].to_int()
    arr[i] = (if code >= 0 && code <= 255 { code } else { 63 }).to_byte()
  }
  Bytes::from_array(arr)
}

///|
/// Exports any `plot`-generated SVG into a standalone, publication-ready **PDF 1.4** vector document
/// with exact physical dimensions (`MediaBox` in pt), Type1 Helvetica & Symbol fonts, and true transparency.
pub fn export_pdf(svg : String) -> Bytes raise ExportError {
  let scene = parse_svg_scene(svg)
  let w = scene.width_pt
  let h = scene.height_pt
  let stream = StringBuilder()
  stream.write_string("1 J 1 j\n") // round cap & join
  for cmd in scene.cmds {
    match cmd {
      PushClip(cx, cy, cw, ch) => {
        let py = h - (cy + ch)
        stream.write_string(
          "q \{fmt_fixed(cx, 2)} \{fmt_fixed(py, 2)} \{fmt_fixed(cw, 2)} \{fmt_fixed(ch, 2)} re W n\n",
        )
      }
      PopClip => stream.write_string("Q\n")
      FillRect(rx, ry, rw, rh, col) => {
        let py = h - (ry + rh)
        stream.write_string(
          "q \{pdf_gs_name(col.a)} gs \{pdf_rgb(col)} rg \{fmt_fixed(rx, 2)} \{fmt_fixed(py, 2)} \{fmt_fixed(rw, 2)} \{fmt_fixed(rh, 2)} re f Q\n",
        )
      }
      StrokeRect(rx, ry, rw, rh, col, sw) => {
        let py = h - (ry + rh)
        stream.write_string(
          "q \{pdf_gs_name(col.a)} gs \{pdf_rgb(col)} RG \{fmt_fixed(sw, 2)} w \{fmt_fixed(rx, 2)} \{fmt_fixed(py, 2)} \{fmt_fixed(rw, 2)} \{fmt_fixed(rh, 2)} re S Q\n",
        )
      }
      Line(x1, y1, x2, y2, col, sw, dash) => {
        stream.write_string(
          "q \{pdf_gs_name(col.a)} gs \{pdf_rgb(col)} RG \{fmt_fixed(sw, 2)} w ",
        )
        if !dash.is_empty() {
          stream.write_char('[')
          for d in dash {
            stream.write_string("\{fmt_fixed(d, 2)} ")
          }
          stream.write_string("] 0 d ")
        }
        stream.write_string(
          "\{fmt_fixed(x1, 2)} \{fmt_fixed(h - y1, 2)} m \{fmt_fixed(x2, 2)} \{fmt_fixed(h - y2, 2)} l S Q\n",
        )
      }
      Circle(cx, cy, r, fill_c, stroke_c, sw) => {
        let py = h - cy
        match fill_c {
          Some(fc) => {
            stream.write_string("q \{pdf_gs_name(fc.a)} gs \{pdf_rgb(fc)} rg\n")
            pdf_emit_circle_path(stream, cx, py, r)
            stream.write_string("f Q\n")
          }
          None => ()
        }
        match stroke_c {
          Some(sc) => {
            stream.write_string(
              "q \{pdf_gs_name(sc.a)} gs \{pdf_rgb(sc)} RG \{fmt_fixed(sw, 2)} w\n",
            )
            pdf_emit_circle_path(stream, cx, py, r)
            stream.write_string("S Q\n")
          }
          None => ()
        }
      }
      Path(pts, closed, fill_c, stroke_c, sw, dash) =>
        if pts.length() >= 2 {
          match fill_c {
            Some(fc) => {
              stream.write_string(
                "q \{pdf_gs_name(fc.a)} gs \{pdf_rgb(fc)} rg\n",
              )
              for i = 0; i < pts.length(); i = i + 1 {
                let op = if i == 0 { "m" } else { "l" }
                stream.write_string(
                  "\{fmt_fixed(pts[i].0, 2)} \{fmt_fixed(h - pts[i].1, 2)} \{op}\n",
                )
              }
              if closed {
                stream.write_string("h ")
              }
              stream.write_string("f Q\n")
            }
            None => ()
          }
          match stroke_c {
            Some(sc) => {
              stream.write_string(
                "q \{pdf_gs_name(sc.a)} gs \{pdf_rgb(sc)} RG \{fmt_fixed(sw, 2)} w ",
              )
              if !dash.is_empty() {
                stream.write_char('[')
                for d in dash {
                  stream.write_string("\{fmt_fixed(d, 2)} ")
                }
                stream.write_string("] 0 d ")
              }
              stream.write_char('\n')
              for i = 0; i < pts.length(); i = i + 1 {
                let op = if i == 0 { "m" } else { "l" }
                stream.write_string(
                  "\{fmt_fixed(pts[i].0, 2)} \{fmt_fixed(h - pts[i].1, 2)} \{op}\n",
                )
              }
              if closed {
                stream.write_string("h ")
              }
              stream.write_string("S Q\n")
            }
            None => ()
          }
        }
      Text(tx, ty, runs, fsize, col, anchor, rot, rcx, rcy) =>
        pdf_emit_text(
          stream, tx, ty, h, runs, fsize, col, anchor, rot, rcx, rcy,
        )
    }
  }
  let content_str = stream.to_string()
  let content_len = content_str.to_array().length()

  // Assemble PDF 1.4 objects with exact byte offsets
  let pdf = StringBuilder()
  pdf.write_string("%PDF-1.4\n")
  let offsets : Array[Int32] = [0]
  let add_obj = fn(num : Int32, body : String) {
    offsets.push(pdf.to_string().to_array().length())
    pdf.write_string("\{num} 0 obj\n\{body}\nendobj\n")
  }
  add_obj(1, "<< /Type /Catalog /Pages 2 0 R >>")
  add_obj(2, "<< /Type /Pages /Kids [3 0 R] /Count 1 >>")
  add_obj(
    3,
    "<< /Type /Page /Parent 2 0 R /MediaBox [0 0 \{fmt_fixed(w, 2)} \{fmt_fixed(h, 2)}] /Resources << /Font << /F1 4 0 R /F2 5 0 R /F3 6 0 R /F4 7 0 R >> /ExtGState << /GS100 << /Type /ExtGState /ca 1.0 /CA 1.0 >> /GS85 << /Type /ExtGState /ca 0.85 /CA 0.85 >> /GS35 << /Type /ExtGState /ca 0.35 /CA 1.0 >> /GS24 << /Type /ExtGState /ca 0.24 /CA 1.0 >> /GS18 << /Type /ExtGState /ca 0.18 /CA 1.0 >> >> >> /Contents 8 0 R >>",
  )
  add_obj(
    4, "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica /Encoding /WinAnsiEncoding >>",
  )
  add_obj(
    5, "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold /Encoding /WinAnsiEncoding >>",
  )
  add_obj(
    6, "<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Oblique /Encoding /WinAnsiEncoding >>",
  )
  add_obj(7, "<< /Type /Font /Subtype /Type1 /BaseFont /Symbol >>")
  add_obj(8, "<< /Length \{content_len} >>\nstream\n\{content_str}endstream")

  let xref_pos = pdf.to_string().to_array().length()
  pdf.write_string("xref\n0 \{offsets.length()}\n")
  pdf.write_string("0000000000 65535 f \n")
  for i = 1; i < offsets.length(); i = i + 1 {
    let os = offsets[i].to_string()
    for _p = os.length(); _p < 10; _p = _p + 1 {
      pdf.write_char('0')
    }
    pdf.write_string("\{os} 00000 n \n")
  }
  pdf.write_string(
    "trailer\n<< /Size \{offsets.length()} /Root 1 0 R >>\nstartxref\n\{xref_pos}\n%%EOF\n",
  )
  ascii_bytes(pdf.to_string())
}

///|
fn blend_white(c : Rgba) -> Rgba {
  // EPS Level 2 lacks native alpha transparency; pre-blend translucent fills against white cleanly.
  let a = c.a
  {
    r: (c.r.to_double() * a + 255.0 * (1.0 - a)).round().to_int(),
    g: (c.g.to_double() * a + 255.0 * (1.0 - a)).round().to_int(),
    b: (c.b.to_double() * a + 255.0 * (1.0 - a)).round().to_int(),
    a: 1.0,
  }
}

///|
/// Exports any `plot`-generated SVG into **EPS 3.0** (Encapsulated PostScript)
/// suitable for direct inclusion in LaTeX / ACS / APS manuscripts.
pub fn export_eps(svg : String) -> String raise ExportError {
  let scene = parse_svg_scene(svg)
  let w = scene.width_pt
  let h = scene.height_pt
  let out = StringBuilder()
  out.write_string("%!PS-Adobe-3.0 EPSF-3.0\n")
  out.write_string(
    "%%BoundingBox: 0 0 \{w.ceil().to_int()} \{h.ceil().to_int()}\n",
  )
  out.write_string(
    "%%HiResBoundingBox: 0.00 0.00 \{fmt_fixed(w, 2)} \{fmt_fixed(h, 2)}\n",
  )
  out.write_string("%%Creator: moonMatlib\n")
  out.write_string("%%EndComments\n")
  out.write_string("1 setlinecap 1 setlinejoin\n")
  for cmd in scene.cmds {
    match cmd {
      PushClip(cx, cy, cw, ch) => {
        let py = h - (cy + ch)
        out.write_string(
          "gsave newpath \{fmt_fixed(cx, 2)} \{fmt_fixed(py, 2)} moveto \{fmt_fixed(cw, 2)} 0 rlineto 0 \{fmt_fixed(ch, 2)} rlineto \{fmt_fixed(-cw, 2)} 0 rlineto closepath clip newpath\n",
        )
      }
      PopClip => out.write_string("grestore\n")
      FillRect(rx, ry, rw, rh, col) => {
        let py = h - (ry + rh)
        let bc = blend_white(col)
        out.write_string(
          "gsave \{pdf_rgb(bc)} setrgbcolor newpath \{fmt_fixed(rx, 2)} \{fmt_fixed(py, 2)} moveto \{fmt_fixed(rw, 2)} 0 rlineto 0 \{fmt_fixed(rh, 2)} rlineto \{fmt_fixed(-rw, 2)} 0 rlineto closepath fill grestore\n",
        )
      }
      StrokeRect(rx, ry, rw, rh, col, sw) => {
        let py = h - (ry + rh)
        out.write_string(
          "gsave \{pdf_rgb(col)} setrgbcolor \{fmt_fixed(sw, 2)} setlinewidth newpath \{fmt_fixed(rx, 2)} \{fmt_fixed(py, 2)} moveto \{fmt_fixed(rw, 2)} 0 rlineto 0 \{fmt_fixed(rh, 2)} rlineto \{fmt_fixed(-rw, 2)} 0 rlineto closepath stroke grestore\n",
        )
      }
      Line(x1, y1, x2, y2, col, sw, dash) => {
        out.write_string(
          "gsave \{pdf_rgb(col)} setrgbcolor \{fmt_fixed(sw, 2)} setlinewidth ",
        )
        if !dash.is_empty() {
          out.write_char('[')
          for d in dash {
            out.write_string("\{fmt_fixed(d, 2)} ")
          }
          out.write_string("] 0 setdash ")
        }
        out.write_string(
          "newpath \{fmt_fixed(x1, 2)} \{fmt_fixed(h - y1, 2)} moveto \{fmt_fixed(x2, 2)} \{fmt_fixed(h - y2, 2)} lineto stroke grestore\n",
        )
      }
      Circle(cx, cy, r, fill_c, stroke_c, sw) => {
        let py = h - cy
        match fill_c {
          Some(fc) => {
            let bc = blend_white(fc)
            out.write_string(
              "gsave \{pdf_rgb(bc)} setrgbcolor newpath \{fmt_fixed(cx, 2)} \{fmt_fixed(py, 2)} \{fmt_fixed(r, 2)} 0 360 arc fill grestore\n",
            )
          }
          None => ()
        }
        match stroke_c {
          Some(sc) =>
            out.write_string(
              "gsave \{pdf_rgb(sc)} setrgbcolor \{fmt_fixed(sw, 2)} setlinewidth newpath \{fmt_fixed(cx, 2)} \{fmt_fixed(py, 2)} \{fmt_fixed(r, 2)} 0 360 arc stroke grestore\n",
            )
          None => ()
        }
      }
      Path(pts, closed, fill_c, stroke_c, sw, dash) =>
        if pts.length() >= 2 {
          match fill_c {
            Some(fc) => {
              let bc = blend_white(fc)
              out.write_string("gsave \{pdf_rgb(bc)} setrgbcolor newpath\n")
              for i = 0; i < pts.length(); i = i + 1 {
                let op = if i == 0 { "moveto" } else { "lineto" }
                out.write_string(
                  "\{fmt_fixed(pts[i].0, 2)} \{fmt_fixed(h - pts[i].1, 2)} \{op}\n",
                )
              }
              if closed {
                out.write_string("closepath ")
              }
              out.write_string("fill grestore\n")
            }
            None => ()
          }
          match stroke_c {
            Some(sc) => {
              out.write_string(
                "gsave \{pdf_rgb(sc)} setrgbcolor \{fmt_fixed(sw, 2)} setlinewidth ",
              )
              if !dash.is_empty() {
                out.write_char('[')
                for d in dash {
                  out.write_string("\{fmt_fixed(d, 2)} ")
                }
                out.write_string("] 0 setdash ")
              }
              out.write_string("newpath\n")
              for i = 0; i < pts.length(); i = i + 1 {
                let op = if i == 0 { "moveto" } else { "lineto" }
                out.write_string(
                  "\{fmt_fixed(pts[i].0, 2)} \{fmt_fixed(h - pts[i].1, 2)} \{op}\n",
                )
              }
              if closed {
                out.write_string("closepath ")
              }
              out.write_string("stroke grestore\n")
            }
            None => ()
          }
        }
      Text(tx, ty, runs, fsize, col, anchor, rot, rcx, rcy) => {
        let total_w = measure_runs_width(runs, fsize)
        let dx_anchor = if anchor == "middle" {
          -0.5 * total_w
        } else if anchor == "end" {
          -total_w
        } else {
          0.0
        }
        out.write_string("gsave \{pdf_rgb(col)} setrgbcolor\n")
        let (init_x, base_y) = if rot.abs() > 1.0e-3 {
          out.write_string(
            "\{fmt_fixed(rcx, 2)} \{fmt_fixed(h - rcy, 2)} translate \{fmt_fixed(-rot, 2)} rotate\n",
          )
          (tx - rcx + dx_anchor, -(ty - rcy))
        } else {
          (tx + dx_anchor, h - ty)
        }
        let mut cur_x = init_x
        for run in runs {
          let fs = fsize * run.font_scale
          let fname = if run.italic {
            "/Helvetica-Oblique"
          } else if run.bold {
            "/Helvetica-Bold"
          } else {
            "/Helvetica"
          }
          let py = base_y - run.dy
          let bold_mul = if run.bold { 1.04 } else { 1.0 }
          for ch in run.text {
            let (fn_use, tok) = match symbol_font_code(ch) {
              Some(sym) => ("/Symbol", sym)
              None => (fname, pdf_escape_char(ch))
            }
            out.write_string(
              "\{fn_use} findfont \{fmt_fixed(fs, 2)} scalefont setfont \{fmt_fixed(cur_x, 2)} \{fmt_fixed(py, 2)} moveto (\{tok}) show\n",
            )
            cur_x += char_advance_em(ch) * fs * bold_mul
          }
        }
        out.write_string("grestore\n")
      }
    }
  }
  out.write_string("showpage\n%%EOF\n")
  out.to_string()
}
