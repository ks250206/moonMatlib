///|
/// Pure-MoonBit antialiased software rasterizer + smooth vector stroke font
/// + `riantr/moonbit_image` encoders for high-DPI PNG, TIFF, JPEG, and BMP output
/// across Native, Wasm-GC, and JS targets without external system dependencies.

///|
priv struct RasterCanvas {
  width : Int32
  /// RGB8 pixel buffer (length = width * height * 3)
  buf : FixedArray[Byte]
  clip_stack : Array[(Int32, Int32, Int32, Int32)]
}

///|
fn RasterCanvas::new(width : Int32, height : Int32) -> RasterCanvas {
  let buf = FixedArray::make(width * height * 3, b'\xFF')
  { width, buf, clip_stack: [(0, 0, width - 1, height - 1)], }
}

///|
fn RasterCanvas::clip_bounds(
  self : RasterCanvas,
) -> (Int32, Int32, Int32, Int32) {
  self.clip_stack[self.clip_stack.length() - 1]
}

///|
fn RasterCanvas::push_clip(
  self : RasterCanvas,
  x0 : Int32,
  y0 : Int32,
  x1 : Int32,
  y1 : Int32,
) -> Unit {
  let (cx0, cy0, cx1, cy1) = self.clip_bounds()
  let nx0 = if x0 > cx0 { x0 } else { cx0 }
  let ny0 = if y0 > cy0 { y0 } else { cy0 }
  let nx1 = if x1 < cx1 { x1 } else { cx1 }
  let ny1 = if y1 < cy1 { y1 } else { cy1 }
  self.clip_stack.push((nx0, ny0, nx1, ny1))
}

///|
fn RasterCanvas::pop_clip(self : RasterCanvas) -> Unit {
  if self.clip_stack.length() > 1 {
    ignore(self.clip_stack.pop())
  }
}

///|
fn RasterCanvas::blend_px(
  self : RasterCanvas,
  x : Int32,
  y : Int32,
  col : Rgba,
  cov : Double,
) -> Unit {
  let (cx0, cy0, cx1, cy1) = self.clip_bounds()
  if x < cx0 || x > cx1 || y < cy0 || y > cy1 {
    return
  }
  let a = col.a * cov
  if a <= 0.002 {
    return
  }
  let idx = (y * self.width + x) * 3
  if a >= 0.998 {
    self.buf[idx] = col.r.to_byte()
    self.buf[idx + 1] = col.g.to_byte()
    self.buf[idx + 2] = col.b.to_byte()
  } else {
    let inv = 1.0 - a
    let r0 = self.buf[idx].to_int().to_double()
    let g0 = self.buf[idx + 1].to_int().to_double()
    let b0 = self.buf[idx + 2].to_int().to_double()
    self.buf[idx] = (col.r.to_double() * a + r0 * inv + 0.5).to_int().to_byte()
    self.buf[idx + 1] = (col.g.to_double() * a + g0 * inv + 0.5)
      .to_int()
      .to_byte()
    self.buf[idx + 2] = (col.b.to_double() * a + b0 * inv + 0.5)
      .to_int()
      .to_byte()
  }
}

///|
fn RasterCanvas::fill_rect(
  self : RasterCanvas,
  x : Double,
  y : Double,
  w : Double,
  h : Double,
  col : Rgba,
) -> Unit {
  let (cx0, cy0, cx1, cy1) = self.clip_bounds()
  let mut ix0 = x.floor().to_int()
  let mut iy0 = y.floor().to_int()
  // Inclusive last pixel: a rect covering [x, x + w) ends at ceil(x + w) - 1.
  let mut ix1 = (x + w).ceil().to_int() - 1
  let mut iy1 = (y + h).ceil().to_int() - 1
  if ix0 < cx0 {
    ix0 = cx0
  }
  if iy0 < cy0 {
    iy0 = cy0
  }
  if ix1 > cx1 {
    ix1 = cx1
  }
  if iy1 > cy1 {
    iy1 = cy1
  }
  for py = iy0; py <= iy1; py = py + 1 {
    for px = ix0; px <= ix1; px = px + 1 {
      self.blend_px(px, py, col, 1.0)
    }
  }
}

///|
fn RasterCanvas::draw_aa_segment(
  self : RasterCanvas,
  x1 : Double,
  y1 : Double,
  x2 : Double,
  y2 : Double,
  col : Rgba,
  sw : Double,
) -> Unit {
  let half_w = 0.5 * (if sw < 0.75 { 0.75 } else { sw })
  let pad = half_w + 1.2
  let min_x = (if x1 < x2 { x1 } else { x2 }) - pad
  let max_x = (if x1 > x2 { x1 } else { x2 }) + pad
  let min_y = (if y1 < y2 { y1 } else { y2 }) - pad
  let max_y = (if y1 > y2 { y1 } else { y2 }) + pad
  let (cx0, cy0, cx1, cy1) = self.clip_bounds()
  let mut ix0 = min_x.floor().to_int()
  let mut ix1 = max_x.ceil().to_int()
  let mut iy0 = min_y.floor().to_int()
  let mut iy1 = max_y.ceil().to_int()
  if ix0 < cx0 {
    ix0 = cx0
  }
  if ix1 > cx1 {
    ix1 = cx1
  }
  if iy0 < cy0 {
    iy0 = cy0
  }
  if iy1 > cy1 {
    iy1 = cy1
  }
  let dx = x2 - x1
  let dy = y2 - y1
  let len2 = dx * dx + dy * dy
  for py = iy0; py <= iy1; py = py + 1 {
    let fpy = py.to_double() + 0.5
    for px = ix0; px <= ix1; px = px + 1 {
      let fpx = px.to_double() + 0.5
      let dist = if len2 < 1.0e-12 {
        let ex = fpx - x1
        let ey = fpy - y1
        (ex * ex + ey * ey).sqrt()
      } else {
        let mut t = ((fpx - x1) * dx + (fpy - y1) * dy) / len2
        if t < 0.0 {
          t = 0.0
        } else if t > 1.0 {
          t = 1.0
        }
        let ex = fpx - (x1 + t * dx)
        let ey = fpy - (y1 + t * dy)
        (ex * ex + ey * ey).sqrt()
      }
      if dist <= half_w - 0.5 {
        self.blend_px(px, py, col, 1.0)
      } else if dist < half_w + 0.5 {
        let cov = half_w + 0.5 - dist
        self.blend_px(px, py, col, cov)
      }
    }
  }
}

///|
fn RasterCanvas::draw_dashed_segment(
  self : RasterCanvas,
  x1 : Double,
  y1 : Double,
  x2 : Double,
  y2 : Double,
  col : Rgba,
  sw : Double,
  dash : Array[Double],
  scale : Double,
) -> Unit {
  if dash.is_empty() {
    self.draw_aa_segment(x1, y1, x2, y2, col, sw)
    return
  }
  let dx = x2 - x1
  let dy = y2 - y1
  let total_len = (dx * dx + dy * dy).sqrt()
  if total_len < 1.0e-6 {
    return
  }
  let on_len = dash[0] * scale
  let off_len = (if dash.length() > 1 { dash[1] } else { dash[0] }) * scale
  let period = on_len + off_len
  if period <= 0.1 {
    self.draw_aa_segment(x1, y1, x2, y2, col, sw)
    return
  }
  let mut pos = 0.0
  while pos < total_len {
    let seg_end = if pos + on_len < total_len {
      pos + on_len
    } else {
      total_len
    }
    let t0 = pos / total_len
    let t1 = seg_end / total_len
    self.draw_aa_segment(
      x1 + t0 * dx,
      y1 + t0 * dy,
      x1 + t1 * dx,
      y1 + t1 * dy,
      col,
      sw,
    )
    pos += period
  }
}

///|
fn RasterCanvas::draw_aa_circle(
  self : RasterCanvas,
  cx : Double,
  cy : Double,
  r : Double,
  fill_c : Rgba?,
  stroke_c : Rgba?,
  sw : Double,
) -> Unit {
  let half_w = 0.5 * (if sw < 0.75 { 0.75 } else { sw })
  let pad = r + half_w + 1.5
  let (cx0, cy0, cx1, cy1) = self.clip_bounds()
  let mut ix0 = (cx - pad).floor().to_int()
  let mut ix1 = (cx + pad).ceil().to_int()
  let mut iy0 = (cy - pad).floor().to_int()
  let mut iy1 = (cy + pad).ceil().to_int()
  if ix0 < cx0 {
    ix0 = cx0
  }
  if ix1 > cx1 {
    ix1 = cx1
  }
  if iy0 < cy0 {
    iy0 = cy0
  }
  if iy1 > cy1 {
    iy1 = cy1
  }
  for py = iy0; py <= iy1; py = py + 1 {
    let dy = py.to_double() + 0.5 - cy
    for px = ix0; px <= ix1; px = px + 1 {
      let dx = px.to_double() + 0.5 - cx
      let d = (dx * dx + dy * dy).sqrt()
      match fill_c {
        Some(fc) =>
          if d <= r - 0.5 {
            self.blend_px(px, py, fc, 1.0)
          } else if d < r + 0.5 {
            self.blend_px(px, py, fc, r + 0.5 - d)
          }
        None => ()
      }
      match stroke_c {
        Some(sc) => {
          let dr = (d - r).abs()
          if dr <= half_w - 0.5 {
            self.blend_px(px, py, sc, 1.0)
          } else if dr < half_w + 0.5 {
            self.blend_px(px, py, sc, half_w + 0.5 - dr)
          }
        }
        None => ()
      }
    }
  }
}

///|
fn RasterCanvas::fill_polygon(
  self : RasterCanvas,
  pts : Array[(Double, Double)],
  col : Rgba,
) -> Unit {
  let n = pts.length()
  if n < 3 {
    return
  }
  let mut min_y = pts[0].1
  let mut max_y = pts[0].1
  for p in pts {
    if p.1 < min_y {
      min_y = p.1
    }
    if p.1 > max_y {
      max_y = p.1
    }
  }
  let (cx0, cy0, cx1, cy1) = self.clip_bounds()
  let mut iy0 = min_y.floor().to_int()
  let mut iy1 = max_y.ceil().to_int()
  if iy0 < cy0 {
    iy0 = cy0
  }
  if iy1 > cy1 {
    iy1 = cy1
  }
  for py = iy0; py <= iy1; py = py + 1 {
    let sy = py.to_double() + 0.5
    let xs : Array[Double] = []
    for i = 0; i < n; i = i + 1 {
      let j = (i + 1) % n
      let (x0, y0) = pts[i]
      let (x1, y1) = pts[j]
      if (y0 <= sy && y1 > sy) || (y1 <= sy && y0 > sy) {
        let t = (sy - y0) / (y1 - y0)
        xs.push(x0 + t * (x1 - x0))
      }
    }
    xs.sort_by(fn(a, b) { if a < b { -1 } else if a > b { 1 } else { 0 } })
    let mut k = 0
    while k + 1 < xs.length() {
      let mut ix0 = xs[k].ceil().to_int()
      let mut ix1 = xs[k + 1].floor().to_int()
      if ix0 < cx0 {
        ix0 = cx0
      }
      if ix1 > cx1 {
        ix1 = cx1
      }
      for px = ix0; px <= ix1; px = px + 1 {
        self.blend_px(px, py, col, 1.0)
      }
      k += 2
    }
  }
}

///|
/// Clean proportional geometric sans-serif vector stroke glyphs in normalized box `[0..1] x [0..1]`
/// (x right, y upward from baseline 0 to cap-height 1.0; descenders to -0.25).
fn glyph_strokes(ch : Char) -> Array[Array[(Double, Double)]] {
  match ch {
    '0' =>
      [
        [
          (0.5, 1.0),
          (0.85, 0.82),
          (0.9, 0.5),
          (0.85, 0.18),
          (0.5, 0.0),
          (0.15, 0.18),
          (0.1, 0.5),
          (0.15, 0.82),
          (0.5, 1.0),
        ],
      ]
    '1' =>
      [[(0.25, 0.78), (0.52, 1.0), (0.52, 0.0)], [(0.22, 0.0), (0.82, 0.0)]]
    '2' =>
      [
        [
          (0.14, 0.76),
          (0.3, 0.96),
          (0.62, 1.0),
          (0.84, 0.84),
          (0.84, 0.64),
          (0.14, 0.0),
          (0.88, 0.0),
        ],
      ]
    '3' =>
      [
        [
          (0.16, 0.82),
          (0.35, 1.0),
          (0.68, 1.0),
          (0.84, 0.82),
          (0.84, 0.66),
          (0.64, 0.52),
          (0.42, 0.52),
        ],
        [
          (0.64, 0.52),
          (0.86, 0.36),
          (0.86, 0.18),
          (0.66, 0.0),
          (0.32, 0.0),
          (0.14, 0.16),
        ],
      ]
    '4' => [[(0.70, 0.0), (0.70, 1.0), (0.12, 0.32), (0.90, 0.32)]]
    '5' =>
      [
        [
          (0.82, 1.0),
          (0.22, 1.0),
          (0.18, 0.54),
          (0.54, 0.64),
          (0.82, 0.48),
          (0.86, 0.24),
          (0.68, 0.02),
          (0.34, 0.0),
          (0.14, 0.16),
        ],
      ]
    '6' =>
      [
        [
          (0.80, 0.86),
          (0.58, 1.0),
          (0.26, 0.84),
          (0.14, 0.48),
          (0.18, 0.16),
          (0.46, 0.0),
          (0.78, 0.12),
          (0.86, 0.36),
          (0.72, 0.58),
          (0.44, 0.60),
          (0.16, 0.44),
        ],
      ]
    '7' => [[(0.14, 1.0), (0.88, 1.0), (0.36, 0.0)]]
    '8' =>
      [
        [
          (0.5, 0.54),
          (0.22, 0.66),
          (0.20, 0.86),
          (0.42, 1.0),
          (0.58, 1.0),
          (0.80, 0.86),
          (0.78, 0.66),
          (0.5, 0.54),
          (0.18, 0.38),
          (0.16, 0.16),
          (0.40, 0.0),
          (0.60, 0.0),
          (0.84, 0.16),
          (0.82, 0.38),
          (0.5, 0.54),
        ],
      ]
    '9' =>
      [
        [
          (0.20, 0.14),
          (0.42, 0.0),
          (0.74, 0.16),
          (0.86, 0.52),
          (0.82, 0.84),
          (0.54, 1.0),
          (0.22, 0.88),
          (0.14, 0.64),
          (0.28, 0.42),
          (0.56, 0.40),
          (0.84, 0.56),
        ],
      ]
    'A' =>
      [[(0.08, 0.0), (0.50, 1.0), (0.92, 0.0)], [(0.24, 0.34), (0.76, 0.34)]]
    'B' =>
      [
        [
          (0.16, 0.0),
          (0.16, 1.0),
          (0.64, 1.0),
          (0.82, 0.86),
          (0.82, 0.64),
          (0.64, 0.52),
          (0.16, 0.52),
        ],
        [(0.64, 0.52), (0.86, 0.38), (0.86, 0.14), (0.64, 0.0), (0.16, 0.0)],
      ]
    'C' =>
      [
        [
          (0.86, 0.80),
          (0.66, 1.0),
          (0.34, 1.0),
          (0.14, 0.78),
          (0.14, 0.22),
          (0.34, 0.0),
          (0.66, 0.0),
          (0.86, 0.20),
        ],
      ]
    'D' =>
      [
        [
          (0.16, 0.0),
          (0.16, 1.0),
          (0.56, 1.0),
          (0.84, 0.78),
          (0.84, 0.22),
          (0.56, 0.0),
          (0.16, 0.0),
        ],
      ]
    'E' =>
      [
        [(0.84, 1.0), (0.18, 1.0), (0.18, 0.0), (0.84, 0.0)],
        [(0.18, 0.52), (0.72, 0.52)],
      ]
    'F' =>
      [[(0.84, 1.0), (0.18, 1.0), (0.18, 0.0)], [(0.18, 0.52), (0.72, 0.52)]]
    'G' =>
      [
        [
          (0.86, 0.80),
          (0.66, 1.0),
          (0.34, 1.0),
          (0.14, 0.78),
          (0.14, 0.22),
          (0.34, 0.0),
          (0.70, 0.0),
          (0.86, 0.20),
          (0.86, 0.46),
          (0.54, 0.46),
        ],
      ]
    'H' =>
      [
        [(0.16, 0.0), (0.16, 1.0)],
        [(0.84, 0.0), (0.84, 1.0)],
        [(0.16, 0.52), (0.84, 0.52)],
      ]
    'I' =>
      [
        [(0.50, 0.0), (0.50, 1.0)],
        [(0.24, 1.0), (0.76, 1.0)],
        [(0.24, 0.0), (0.76, 0.0)],
      ]
    'J' => [[(0.74, 1.0), (0.74, 0.24), (0.56, 0.0), (0.30, 0.0), (0.16, 0.18)]]
    'K' =>
      [
        [(0.18, 0.0), (0.18, 1.0)],
        [(0.84, 1.0), (0.18, 0.42)],
        [(0.40, 0.60), (0.86, 0.0)],
      ]
    'L' => [[(0.18, 1.0), (0.18, 0.0), (0.84, 0.0)]]
    'M' => [[(0.12, 0.0), (0.12, 1.0), (0.50, 0.30), (0.88, 1.0), (0.88, 0.0)]]
    'N' => [[(0.16, 0.0), (0.16, 1.0), (0.84, 0.0), (0.84, 1.0)]]
    'O' =>
      [
        [
          (0.50, 1.0),
          (0.82, 0.80),
          (0.88, 0.50),
          (0.82, 0.20),
          (0.50, 0.0),
          (0.18, 0.20),
          (0.12, 0.50),
          (0.18, 0.80),
          (0.50, 1.0),
        ],
      ]
    'P' =>
      [
        [
          (0.18, 0.0),
          (0.18, 1.0),
          (0.64, 1.0),
          (0.84, 0.84),
          (0.84, 0.60),
          (0.64, 0.46),
          (0.18, 0.46),
        ],
      ]
    'Q' =>
      [
        [
          (0.50, 1.0),
          (0.82, 0.80),
          (0.88, 0.50),
          (0.82, 0.20),
          (0.50, 0.0),
          (0.18, 0.20),
          (0.12, 0.50),
          (0.18, 0.80),
          (0.50, 1.0),
        ],
        [(0.60, 0.24), (0.92, -0.06)],
      ]
    'R' =>
      [
        [
          (0.18, 0.0),
          (0.18, 1.0),
          (0.64, 1.0),
          (0.84, 0.84),
          (0.84, 0.62),
          (0.64, 0.48),
          (0.18, 0.48),
        ],
        [(0.54, 0.48), (0.86, 0.0)],
      ]
    'S' =>
      [
        [
          (0.82, 0.84),
          (0.64, 1.0),
          (0.34, 1.0),
          (0.16, 0.84),
          (0.18, 0.66),
          (0.42, 0.54),
          (0.72, 0.44),
          (0.86, 0.26),
          (0.80, 0.08),
          (0.56, 0.0),
          (0.28, 0.0),
          (0.14, 0.16),
        ],
      ]
    'T' => [[(0.08, 1.0), (0.92, 1.0)], [(0.50, 1.0), (0.50, 0.0)]]
    'U' =>
      [
        [
          (0.16, 1.0),
          (0.16, 0.24),
          (0.36, 0.0),
          (0.64, 0.0),
          (0.84, 0.24),
          (0.84, 1.0),
        ],
      ]
    'V' => [[(0.10, 1.0), (0.50, 0.0), (0.90, 1.0)]]
    'W' => [[(0.08, 1.0), (0.26, 0.0), (0.50, 0.66), (0.74, 0.0), (0.92, 1.0)]]
    'X' => [[(0.14, 1.0), (0.86, 0.0)], [(0.86, 1.0), (0.14, 0.0)]]
    'Y' =>
      [[(0.12, 1.0), (0.50, 0.48), (0.88, 1.0)], [(0.50, 0.48), (0.50, 0.0)]]
    'Z' => [[(0.14, 1.0), (0.86, 1.0), (0.14, 0.0), (0.86, 0.0)]]
    'a' =>
      [
        [(0.22, 0.56), (0.48, 0.68), (0.76, 0.58), (0.80, 0.0)],
        [
          (0.80, 0.36),
          (0.44, 0.38),
          (0.18, 0.26),
          (0.18, 0.10),
          (0.42, 0.0),
          (0.72, 0.06),
          (0.80, 0.18),
        ],
      ]
    'b' =>
      [
        [(0.20, 1.0), (0.20, 0.0)],
        [
          (0.20, 0.50),
          (0.46, 0.68),
          (0.76, 0.56),
          (0.84, 0.34),
          (0.76, 0.10),
          (0.46, 0.0),
          (0.20, 0.16),
        ],
      ]
    'c' =>
      [
        [
          (0.80, 0.54),
          (0.58, 0.68),
          (0.30, 0.62),
          (0.16, 0.34),
          (0.30, 0.06),
          (0.58, 0.0),
          (0.80, 0.14),
        ],
      ]
    'd' =>
      [
        [(0.80, 1.0), (0.80, 0.0)],
        [
          (0.80, 0.50),
          (0.54, 0.68),
          (0.24, 0.56),
          (0.16, 0.34),
          (0.24, 0.10),
          (0.54, 0.0),
          (0.80, 0.16),
        ],
      ]
    'e' =>
      [
        [
          (0.18, 0.36),
          (0.82, 0.36),
          (0.78, 0.58),
          (0.54, 0.68),
          (0.26, 0.58),
          (0.16, 0.34),
          (0.26, 0.08),
          (0.54, 0.0),
          (0.78, 0.12),
        ],
      ]
    'f' =>
      [
        [(0.76, 0.94), (0.54, 1.0), (0.42, 0.86), (0.42, 0.0)],
        [(0.18, 0.62), (0.72, 0.62)],
      ]
    'g' =>
      [
        [
          (0.80, 0.66),
          (0.80, -0.14),
          (0.60, -0.28),
          (0.28, -0.26),
          (0.18, -0.14),
        ],
        [
          (0.80, 0.50),
          (0.54, 0.68),
          (0.24, 0.56),
          (0.16, 0.34),
          (0.24, 0.10),
          (0.54, 0.0),
          (0.80, 0.16),
        ],
      ]
    'h' =>
      [
        [(0.20, 1.0), (0.20, 0.0)],
        [(0.20, 0.48), (0.46, 0.68), (0.74, 0.60), (0.80, 0.40), (0.80, 0.0)],
      ]
    'i' => [[(0.50, 0.64), (0.50, 0.0)], [(0.50, 0.90), (0.50, 0.96)]]
    'j' =>
      [
        [(0.58, 0.64), (0.58, -0.16), (0.40, -0.28), (0.24, -0.22)],
        [(0.58, 0.90), (0.58, 0.96)],
      ]
    'k' =>
      [
        [(0.20, 1.0), (0.20, 0.0)],
        [(0.78, 0.66), (0.20, 0.28)],
        [(0.42, 0.42), (0.82, 0.0)],
      ]
    'l' => [[(0.50, 1.0), (0.50, 0.0)]]
    'm' =>
      [
        [(0.12, 0.66), (0.12, 0.0)],
        [(0.12, 0.48), (0.30, 0.68), (0.48, 0.56), (0.50, 0.0)],
        [(0.50, 0.48), (0.68, 0.68), (0.86, 0.56), (0.88, 0.0)],
      ]
    'n' =>
      [
        [(0.20, 0.66), (0.20, 0.0)],
        [(0.20, 0.48), (0.46, 0.68), (0.74, 0.60), (0.80, 0.40), (0.80, 0.0)],
      ]
    'o' =>
      [
        [
          (0.50, 0.68),
          (0.78, 0.56),
          (0.84, 0.34),
          (0.78, 0.12),
          (0.50, 0.0),
          (0.22, 0.12),
          (0.16, 0.34),
          (0.22, 0.56),
          (0.50, 0.68),
        ],
      ]
    'p' =>
      [
        [(0.20, 0.66), (0.20, -0.28)],
        [
          (0.20, 0.50),
          (0.46, 0.68),
          (0.76, 0.56),
          (0.84, 0.34),
          (0.76, 0.10),
          (0.46, 0.0),
          (0.20, 0.16),
        ],
      ]
    'q' =>
      [
        [(0.80, 0.66), (0.80, -0.28)],
        [
          (0.80, 0.50),
          (0.54, 0.68),
          (0.24, 0.56),
          (0.16, 0.34),
          (0.24, 0.10),
          (0.54, 0.0),
          (0.80, 0.16),
        ],
      ]
    'r' =>
      [[(0.26, 0.66), (0.26, 0.0)], [(0.26, 0.46), (0.52, 0.66), (0.78, 0.64)]]
    's' =>
      [
        [
          (0.78, 0.56),
          (0.56, 0.68),
          (0.26, 0.62),
          (0.20, 0.48),
          (0.38, 0.36),
          (0.70, 0.28),
          (0.80, 0.14),
          (0.64, 0.0),
          (0.32, 0.0),
          (0.18, 0.12),
        ],
      ]
    't' =>
      [
        [(0.46, 0.92), (0.46, 0.12), (0.60, 0.0), (0.78, 0.04)],
        [(0.20, 0.64), (0.76, 0.64)],
      ]
    'u' =>
      [
        [(0.20, 0.66), (0.20, 0.18), (0.42, 0.0), (0.68, 0.06), (0.80, 0.22)],
        [(0.80, 0.66), (0.80, 0.0)],
      ]
    'v' => [[(0.16, 0.66), (0.50, 0.0), (0.84, 0.66)]]
    'w' =>
      [[(0.10, 0.66), (0.28, 0.0), (0.50, 0.48), (0.72, 0.0), (0.90, 0.66)]]
    'x' => [[(0.18, 0.66), (0.82, 0.0)], [(0.82, 0.66), (0.18, 0.0)]]
    'y' =>
      [
        [(0.18, 0.66), (0.50, 0.0)],
        [(0.82, 0.66), (0.42, -0.18), (0.24, -0.28)],
      ]
    'z' => [[(0.18, 0.66), (0.82, 0.66), (0.18, 0.0), (0.82, 0.0)]]
    '.' => [[(0.46, 0.04), (0.54, 0.04)]]
    ',' => [[(0.54, 0.08), (0.44, -0.12)]]
    ':' => [[(0.50, 0.52), (0.50, 0.56)], [(0.50, 0.06), (0.50, 0.10)]]
    ';' => [[(0.50, 0.52), (0.50, 0.56)], [(0.52, 0.08), (0.42, -0.12)]]
    '(' =>
      [[(0.68, 1.02), (0.38, 0.72), (0.34, 0.44), (0.38, 0.16), (0.68, -0.14)]]
    ')' =>
      [[(0.32, 1.02), (0.62, 0.72), (0.66, 0.44), (0.62, 0.16), (0.32, -0.14)]]
    '[' => [[(0.66, 1.02), (0.36, 1.02), (0.36, -0.14), (0.66, -0.14)]]
    ']' => [[(0.34, 1.02), (0.64, 1.02), (0.64, -0.14), (0.34, -0.14)]]
    '+' => [[(0.16, 0.46), (0.84, 0.46)], [(0.50, 0.80), (0.50, 0.12)]]
    '-' | '\u2212' => [[(0.18, 0.46), (0.82, 0.46)]]
    '=' => [[(0.16, 0.60), (0.84, 0.60)], [(0.16, 0.32), (0.84, 0.32)]]
    '/' => [[(0.22, -0.08), (0.78, 1.02)]]
    '%' =>
      [
        [(0.20, 0.0), (0.80, 1.0)],
        [(0.26, 0.94), (0.36, 0.82), (0.26, 0.70), (0.16, 0.82), (0.26, 0.94)],
        [(0.74, 0.30), (0.84, 0.18), (0.74, 0.06), (0.64, 0.18), (0.74, 0.30)],
      ]
    '\u00d7' => [[(0.20, 0.72), (0.80, 0.16)], [(0.80, 0.72), (0.20, 0.16)]] // ×
    '\u00b0' =>
      [[(0.50, 0.98), (0.68, 0.84), (0.50, 0.70), (0.32, 0.84), (0.50, 0.98)]] // °
    '\u03b8' =>
      [
        [
          (0.50, 1.0),
          (0.80, 0.82),
          (0.84, 0.50),
          (0.80, 0.18),
          (0.50, 0.0),
          (0.20, 0.18),
          (0.16, 0.50),
          (0.20, 0.82),
          (0.50, 1.0),
        ],
        [(0.18, 0.50), (0.82, 0.50)],
      ] // θ
    '\u03b1' =>
      [
        [
          (0.84, 0.64),
          (0.66, 0.24),
          (0.44, 0.02),
          (0.22, 0.10),
          (0.16, 0.36),
          (0.26, 0.62),
          (0.50, 0.66),
          (0.68, 0.38),
          (0.82, 0.04),
          (0.90, 0.02),
        ],
      ] // α
    '\u03c7' =>
      [
        [(0.18, 0.66), (0.32, 0.64), (0.68, -0.22), (0.82, -0.24)],
        [(0.82, 0.66), (0.18, -0.24)],
      ] // χ
    '\u00c5' =>
      [
        [(0.14, 0.0), (0.50, 0.90), (0.86, 0.0)],
        [(0.26, 0.30), (0.74, 0.30)],
        [(0.50, 1.18), (0.62, 1.09), (0.50, 1.00), (0.38, 1.09), (0.50, 1.18)],
      ] // Å
    '\u03b2' =>
      [
        [
          (0.24, -0.22),
          (0.24, 0.88),
          (0.42, 1.00),
          (0.66, 0.96),
          (0.76, 0.80),
          (0.66, 0.62),
          (0.42, 0.56),
          (0.72, 0.48),
          (0.84, 0.28),
          (0.74, 0.06),
          (0.48, 0.00),
          (0.24, 0.08),
        ],
      ] // β
    '\u03b5' =>
      [
        [
          (0.76, 0.62),
          (0.52, 0.68),
          (0.26, 0.58),
          (0.24, 0.42),
          (0.46, 0.34),
          (0.62, 0.34),
          (0.46, 0.34),
          (0.22, 0.24),
          (0.24, 0.06),
          (0.50, 0.00),
          (0.78, 0.08),
        ],
      ] // ε
    '\u03a9' =>
      [
        [
          (0.14, 0.0),
          (0.36, 0.0),
          (0.22, 0.24),
          (0.18, 0.56),
          (0.28, 0.86),
          (0.50, 0.98),
          (0.72, 0.86),
          (0.82, 0.56),
          (0.78, 0.24),
          (0.64, 0.0),
          (0.86, 0.0),
        ],
      ] // Ω
    '\u03bc' =>
      [
        [(0.22, 0.66), (0.22, -0.22)],
        [(0.22, 0.14), (0.44, 0.0), (0.68, 0.14), (0.76, 0.66)],
        [(0.76, 0.66), (0.76, 0.0)],
      ] // μ
    '\u03c4' =>
      [[(0.16, 0.66), (0.84, 0.66)], [(0.50, 0.66), (0.50, 0.06), (0.64, 0.0)]] // τ
    '\u03b3' =>
      [
        [(0.18, 0.66), (0.50, 0.04), (0.50, -0.24)],
        [(0.82, 0.66), (0.50, 0.04)],
      ] // γ
    '\u0394' => [[(0.14, 0.0), (0.50, 0.96), (0.86, 0.0), (0.14, 0.0)]] // Δ
    '\u00b7' => [[(0.46, 0.48), (0.54, 0.48)]] // ·
    '\'' => [[(0.50, 1.00), (0.44, 0.72)]]
    '|' => [[(0.50, -0.14), (0.50, 1.04)]]
    _ => []
  }
}

///|
fn RasterCanvas::draw_text(
  self : RasterCanvas,
  tx : Double,
  ty : Double,
  runs : Array[TextRun],
  base_font_pt : Double,
  col : Rgba,
  anchor : String,
  rot_deg : Double,
  rot_cx : Double,
  rot_cy : Double,
  scale : Double,
) -> Unit {
  let total_w = measure_runs_width(runs, base_font_pt)
  let dx_anchor = if anchor == "middle" {
    -0.5 * total_w
  } else if anchor == "end" {
    -total_w
  } else {
    0.0
  }
  let rad = rot_deg * 0.017453292519943295
  let ca = @math.cos(rad)
  let sa = @math.sin(rad)
  let has_rot = rot_deg.abs() > 1.0e-3
  let xform = fn(px : Double, py : Double) -> (Double, Double) {
    if !has_rot {
      (px * scale, py * scale)
    } else {
      let rx = px - rot_cx
      let ry = py - rot_cy
      (
        (rot_cx + rx * ca - ry * sa) * scale,
        (rot_cy + rx * sa + ry * ca) * scale,
      )
    }
  }
  let mut cur_x = tx + dx_anchor
  for run in runs {
    let fs = base_font_pt * run.font_scale
    let cap_h = fs * 0.72
    let bold_mul = if run.bold { 1.04 } else { 1.0 }
    let sw = fs * scale * (if run.bold { 0.12 } else { 0.085 })
    let slant = if run.italic { 0.20 } else { 0.0 }
    let baseline_y = ty + run.dy
    for ch in run.text {
      let adv = char_advance_em(ch) * fs * bold_mul
      let strokes = glyph_strokes(ch)
      let g_w = adv * 0.84
      let g_x0 = cur_x + adv * 0.08
      for poly in strokes {
        for k = 0; k + 1 < poly.length(); k = k + 1 {
          let (u0, v0) = poly[k]
          let (u1, v1) = poly[k + 1]
          let p0x = g_x0 + u0 * g_w + v0 * cap_h * slant
          let p0y = baseline_y - v0 * cap_h
          let p1x = g_x0 + u1 * g_w + v1 * cap_h * slant
          let p1y = baseline_y - v1 * cap_h
          let (ax, ay) = xform(p0x, p0y)
          let (bx, by) = xform(p1x, p1y)
          self.draw_aa_segment(ax, ay, bx, by, col, sw)
        }
      }
      cur_x += adv
    }
  }
}

///|
/// Rasterizes a `plot`-generated SVG into an RGB8 `@img.Image` at the requested DPI (default 300 DPI).
pub fn rasterize_svg(
  svg : String,
  dpi~ : Int32 = 300,
) -> @img.Image raise ExportError {
  if dpi < 36 || dpi > 1200 {
    raise EncodeFailed("dpi must be in 36..1200, got \{dpi}")
  }
  let scene = parse_svg_scene(svg)
  let scale = dpi.to_double() / 72.0
  let w_px = (scene.width_pt * scale).round().to_int()
  let h_px = (scene.height_pt * scale).round().to_int()
  if w_px <= 0 || h_px <= 0 {
    raise InvalidSvg("non-positive image dimensions")
  }
  let canvas = RasterCanvas::new(w_px, h_px)
  for cmd in scene.cmds {
    match cmd {
      PushClip(cx, cy, cw, ch) =>
        canvas.push_clip(
          (cx * scale).floor().to_int(),
          (cy * scale).floor().to_int(),
          ((cx + cw) * scale).ceil().to_int(),
          ((cy + ch) * scale).ceil().to_int(),
        )
      PopClip => canvas.pop_clip()
      FillRect(rx, ry, rw, rh, col) =>
        canvas.fill_rect(rx * scale, ry * scale, rw * scale, rh * scale, col)
      StrokeRect(rx, ry, rw, rh, col, sw) => {
        let x0 = rx * scale
        let y0 = ry * scale
        let x1 = (rx + rw) * scale
        let y1 = (ry + rh) * scale
        let swp = sw * scale
        canvas.draw_aa_segment(x0, y0, x1, y0, col, swp)
        canvas.draw_aa_segment(x1, y0, x1, y1, col, swp)
        canvas.draw_aa_segment(x1, y1, x0, y1, col, swp)
        canvas.draw_aa_segment(x0, y1, x0, y0, col, swp)
      }
      Line(x1, y1, x2, y2, col, sw, dash) =>
        canvas.draw_dashed_segment(
          x1 * scale,
          y1 * scale,
          x2 * scale,
          y2 * scale,
          col,
          sw * scale,
          dash,
          scale,
        )
      Circle(cx, cy, r, fill_c, stroke_c, sw) =>
        canvas.draw_aa_circle(
          cx * scale,
          cy * scale,
          r * scale,
          fill_c,
          stroke_c,
          sw * scale,
        )
      Path(pts, closed, fill_c, stroke_c, sw, dash) => {
        let spts = Array::makei(pts.length(), fn(k) {
          (pts[k].0 * scale, pts[k].1 * scale)
        })
        match fill_c {
          Some(fc) => canvas.fill_polygon(spts, fc)
          None => ()
        }
        match stroke_c {
          Some(sc) => {
            let swp = sw * scale
            for k = 0; k + 1 < spts.length(); k = k + 1 {
              canvas.draw_dashed_segment(
                spts[k].0,
                spts[k].1,
                spts[k + 1].0,
                spts[k + 1].1,
                sc,
                swp,
                dash,
                scale,
              )
            }
            if closed && spts.length() >= 3 {
              let last = spts.length() - 1
              canvas.draw_dashed_segment(
                spts[last].0,
                spts[last].1,
                spts[0].0,
                spts[0].1,
                sc,
                swp,
                dash,
                scale,
              )
            }
          }
          None => ()
        }
      }
      Text(tx, ty, runs, fsize, col, anchor, rot, rcx, rcy) =>
        canvas.draw_text(tx, ty, runs, fsize, col, anchor, rot, rcx, rcy, scale)
    }
  }
  @img.Image::new(
    w_px,
    h_px,
    @img.PixelFormat::RGB8,
    Bytes::from_array(canvas.buf),
  )
}

///|
fn encode_raster_format(
  svg : String,
  fmt : @img.ImageFormat,
  dpi : Int32,
) -> Bytes raise ExportError {
  let img = rasterize_svg(svg, dpi~)
  let raw = @img.encode(img, fmt) catch {
    _ => raise EncodeFailed("moonbit_image failed to encode raster image")
  }
  match fmt {
    PNG => png_with_dpi(raw, dpi)
    JPEG => jpeg_with_dpi(raw, dpi)
    TIFF => tiff_with_dpi(raw, dpi)
    BMP => bmp_with_dpi(raw, dpi)
    _ => raw
  }
}

///|
/// Pixels per metre for `dpi` (PNG pHYs / BMP header unit).
fn dpi_to_ppm(dpi : Int32) -> Int32 {
  (dpi.to_double() / 0.0254).round().to_int()
}

///|
fn push_u32_be(out : Array[Byte], v : Int32) -> Unit {
  out.push(((v >> 24) & 0xFF).to_byte())
  out.push(((v >> 16) & 0xFF).to_byte())
  out.push(((v >> 8) & 0xFF).to_byte())
  out.push((v & 0xFF).to_byte())
}

///|
/// CRC-32 (ISO-HDLC, as used by PNG chunks) of `data`.
fn crc32(data : Array[Byte]) -> Int32 {
  let mut c = 0xFFFFFFFFU
  for b in data {
    c = c ^ b.to_uint()
    for _k = 0; _k < 8; _k = _k + 1 {
      c = if (c & 1U) != 0U { 0xEDB88320U ^ (c >> 1) } else { c >> 1 }
    }
  }
  (c ^ 0xFFFFFFFFU).reinterpret_as_int()
}

///|
/// Inserts (or replaces) a `pHYs` chunk after `IHDR` so viewers and layout tools see `dpi`.
fn png_with_dpi(png : Bytes, dpi : Int32) -> Bytes {
  let sig = [b'\x89', b'P', b'N', b'G', b'\r', b'\n', b'\x1A', b'\n']
  if png.length() < 33 {
    return png
  }
  for i = 0; i < 8; i = i + 1 {
    if png[i] != sig[i] {
      return png
    }
  }
  if png[12] != b'I' || png[13] != b'H' || png[14] != b'D' || png[15] != b'R' {
    return png
  }
  let ppm = dpi_to_ppm(dpi)
  let chunk_body : Array[Byte] = [b'p', b'H', b'Y', b's']
  push_u32_be(chunk_body, ppm)
  push_u32_be(chunk_body, ppm)
  chunk_body.push(b'\x01') // unit: metre
  let out : Array[Byte] = []
  for i = 0; i < 33; i = i + 1 {
    out.push(png[i])
  }
  push_u32_be(out, 9)
  for b in chunk_body {
    out.push(b)
  }
  push_u32_be(out, crc32(chunk_body))
  // Copy the remaining chunks, dropping any pHYs the encoder may already have written.
  let mut pos = 33
  while pos + 12 <= png.length() {
    let len = (png[pos].to_int() << 24) |
      (png[pos + 1].to_int() << 16) |
      (png[pos + 2].to_int() << 8) |
      png[pos + 3].to_int()
    let end_pos = pos + 12 + len
    if len < 0 || end_pos > png.length() {
      return png
    }
    let is_phys = png[pos + 4] == b'p' &&
      png[pos + 5] == b'H' &&
      png[pos + 6] == b'Y' &&
      png[pos + 7] == b's'
    if !is_phys {
      for i = pos; i < end_pos; i = i + 1 {
        out.push(png[i])
      }
    }
    pos = end_pos
  }
  Bytes::from_array(out)
}

///|
/// Sets the JFIF `APP0` density to `dpi` dots per inch (inserting a JFIF header if missing).
fn jpeg_with_dpi(jpg : Bytes, dpi : Int32) -> Bytes {
  if jpg.length() < 4 || jpg[0] != b'\xFF' || jpg[1] != b'\xD8' {
    return jpg
  }
  let out : Array[Byte] = []
  for i = 0; i < jpg.length(); i = i + 1 {
    out.push(jpg[i])
  }
  let d_hi = ((dpi >> 8) & 0xFF).to_byte()
  let d_lo = (dpi & 0xFF).to_byte()
  let has_jfif = jpg.length() >= 18 &&
    jpg[2] == b'\xFF' &&
    jpg[3] == b'\xE0' &&
    jpg[6] == b'J' &&
    jpg[7] == b'F' &&
    jpg[8] == b'I' &&
    jpg[9] == b'F' &&
    jpg[10] == b'\x00'
  if has_jfif {
    out[13] = b'\x01' // units: dots per inch
    out[14] = d_hi
    out[15] = d_lo
    out[16] = d_hi
    out[17] = d_lo
    Bytes::from_array(out)
  } else {
    let app0 : Array[Byte] = [
      b'\xFF', b'\xE0', b'\x00', b'\x10', b'J', b'F', b'I', b'F', b'\x00', b'\x01',
      b'\x01', b'\x01', d_hi, d_lo, d_hi, d_lo, b'\x00', b'\x00',
    ]
    let res : Array[Byte] = [out[0], out[1]]
    for b in app0 {
      res.push(b)
    }
    for i = 2; i < out.length(); i = i + 1 {
      res.push(out[i])
    }
    Bytes::from_array(res)
  }
}

///|
/// Writes `biXPelsPerMeter` / `biYPelsPerMeter` of a BMP with a BITMAPINFOHEADER (or larger).
fn bmp_with_dpi(bmp : Bytes, dpi : Int32) -> Bytes {
  if bmp.length() < 54 || bmp[0] != b'B' || bmp[1] != b'M' {
    return bmp
  }
  let dib_size = bmp[14].to_int() |
    (bmp[15].to_int() << 8) |
    (bmp[16].to_int() << 16) |
    (bmp[17].to_int() << 24)
  if dib_size < 40 {
    return bmp
  }
  let out : Array[Byte] = []
  for i = 0; i < bmp.length(); i = i + 1 {
    out.push(bmp[i])
  }
  let ppm = dpi_to_ppm(dpi)
  for k = 0; k < 4; k = k + 1 {
    let b = ((ppm >> (8 * k)) & 0xFF).to_byte()
    out[38 + k] = b
    out[42 + k] = b
  }
  Bytes::from_array(out)
}

///|
/// Adds `XResolution` / `YResolution` (= `dpi`/1) and `ResolutionUnit` (= inch) to the first IFD
/// of a TIFF. The rewritten IFD is appended to the file and the header points at it; the
/// original entries keep their values and offsets.
fn tiff_with_dpi(tiff : Bytes, dpi : Int32) -> Bytes {
  if tiff.length() < 8 {
    return tiff
  }
  let le = if tiff[0] == b'I' && tiff[1] == b'I' {
    true
  } else if tiff[0] == b'M' && tiff[1] == b'M' {
    false
  } else {
    return tiff
  }
  let rd16 = fn(p : Int32) -> Int32 {
    if le {
      tiff[p].to_int() | (tiff[p + 1].to_int() << 8)
    } else {
      (tiff[p].to_int() << 8) | tiff[p + 1].to_int()
    }
  }
  let rd32 = fn(p : Int32) -> Int32 {
    if le {
      rd16(p) | (rd16(p + 2) << 16)
    } else {
      (rd16(p) << 16) | rd16(p + 2)
    }
  }
  let ifd = rd32(4)
  if ifd < 8 || ifd + 2 > tiff.length() {
    return tiff
  }
  let n = rd16(ifd)
  let next_ifd_pos = ifd + 2 + 12 * n
  if next_ifd_pos + 4 > tiff.length() {
    return tiff
  }
  let out : Array[Byte] = []
  for i = 0; i < tiff.length(); i = i + 1 {
    out.push(tiff[i])
  }
  let w16 = fn(v : Int32) {
    if le {
      out.push((v & 0xFF).to_byte())
      out.push(((v >> 8) & 0xFF).to_byte())
    } else {
      out.push(((v >> 8) & 0xFF).to_byte())
      out.push((v & 0xFF).to_byte())
    }
  }
  let w32 = fn(v : Int32) {
    if le {
      w16(v & 0xFFFF)
      w16((v >> 16) & 0xFFFF)
    } else {
      w16((v >> 16) & 0xFFFF)
      w16(v & 0xFFFF)
    }
  }
  if out.length() % 2 == 1 {
    out.push(b'\x00')
  }
  // XResolution and YResolution values: two RATIONALs dpi/1.
  let rational_pos = out.length()
  w32(dpi)
  w32(1)
  w32(dpi)
  w32(1)
  // Entries: (tag, raw 12-byte entry). Existing resolution tags are replaced.
  let entries : Array[(Int32, Array[Byte])] = []
  for k = 0; k < n; k = k + 1 {
    let p = ifd + 2 + 12 * k
    let tag = rd16(p)
    if tag != 282 && tag != 283 && tag != 296 {
      entries.push((tag, Array::makei(12, fn(j) { tiff[p + j] })))
    }
  }
  let new_entry = fn(
    tag : Int32,
    typ : Int32,
    value : Int32,
    inline_short : Bool,
  ) -> (Int32, Array[Byte]) {
    let e : Array[Byte] = []
    let put16 = fn(v : Int32) {
      if le {
        e.push((v & 0xFF).to_byte())
        e.push(((v >> 8) & 0xFF).to_byte())
      } else {
        e.push(((v >> 8) & 0xFF).to_byte())
        e.push((v & 0xFF).to_byte())
      }
    }
    put16(tag)
    put16(typ)
    if le {
      put16(1)
      put16(0)
    } else {
      put16(0)
      put16(1)
    }
    if inline_short {
      // A SHORT value is left-justified in the 4-byte slot.
      put16(value)
      put16(0)
    } else if le {
      put16(value & 0xFFFF)
      put16((value >> 16) & 0xFFFF)
    } else {
      put16((value >> 16) & 0xFFFF)
      put16(value & 0xFFFF)
    }
    (tag, e)
  }
  entries.push(new_entry(282, 5, rational_pos, false))
  entries.push(new_entry(283, 5, rational_pos + 8, false))
  entries.push(new_entry(296, 3, 2, true))
  entries.sort_by(fn(a, b) { a.0.compare(b.0) })
  let new_ifd = out.length()
  w16(entries.length())
  for e in entries {
    for b in e.1 {
      out.push(b)
    }
  }
  w32(rd32(next_ifd_pos))
  // Point the header at the new IFD.
  let hdr : Array[Byte] = []
  if le {
    for k = 0; k < 4; k = k + 1 {
      hdr.push(((new_ifd >> (8 * k)) & 0xFF).to_byte())
    }
  } else {
    for k = 3; k >= 0; k = k - 1 {
      hdr.push(((new_ifd >> (8 * k)) & 0xFF).to_byte())
    }
  }
  for k = 0; k < 4; k = k + 1 {
    out[4 + k] = hdr[k]
  }
  Bytes::from_array(out)
}

///|
/// Exports any `plot`-generated SVG to a high-DPI **PNG** image (default 300 DPI, recorded in `pHYs`).
pub fn export_png(svg : String, dpi~ : Int32 = 300) -> Bytes raise ExportError {
  encode_raster_format(svg, @img.ImageFormat::PNG, dpi)
}

///|
/// Exports any `plot`-generated SVG to a publication-grade **TIFF** image (default 300 DPI,
/// recorded in `XResolution` / `YResolution` / `ResolutionUnit`).
pub fn export_tiff(svg : String, dpi~ : Int32 = 300) -> Bytes raise ExportError {
  encode_raster_format(svg, @img.ImageFormat::TIFF, dpi)
}

///|
/// Exports any `plot`-generated SVG to a **JPEG** image (default 300 DPI, recorded in the JFIF header).
pub fn export_jpeg(svg : String, dpi~ : Int32 = 300) -> Bytes raise ExportError {
  encode_raster_format(svg, @img.ImageFormat::JPEG, dpi)
}

///|
/// Exports any `plot`-generated SVG to a **BMP** image (default 300 DPI, recorded as pixels per metre).
pub fn export_bmp(svg : String, dpi~ : Int32 = 300) -> Bytes raise ExportError {
  encode_raster_format(svg, @img.ImageFormat::BMP, dpi)
}

///|
fn utf8_bytes(s : String) -> Bytes {
  let out : Array[Byte] = []
  for ch in s {
    let cp = ch.to_int()
    if cp < 0x80 {
      out.push(cp.to_byte())
    } else if cp < 0x800 {
      out.push((0xC0 | (cp >> 6)).to_byte())
      out.push((0x80 | (cp & 0x3F)).to_byte())
    } else if cp < 0x10000 {
      out.push((0xE0 | (cp >> 12)).to_byte())
      out.push((0x80 | ((cp >> 6) & 0x3F)).to_byte())
      out.push((0x80 | (cp & 0x3F)).to_byte())
    } else {
      out.push((0xF0 | (cp >> 18)).to_byte())
      out.push((0x80 | ((cp >> 12) & 0x3F)).to_byte())
      out.push((0x80 | ((cp >> 6) & 0x3F)).to_byte())
      out.push((0x80 | (cp & 0x3F)).to_byte())
    }
  }
  Bytes::from_array(out)
}

///|
/// Unified multi-format exporter supporting SVG, PDF 1.4, EPS 3.0, PNG, TIFF, JPEG, and BMP.
pub fn export_image(
  svg : String,
  format : ExportFormat,
  dpi~ : Int32 = 300,
) -> Bytes raise ExportError {
  match format {
    Svg => utf8_bytes(svg)
    Pdf => export_pdf(svg)
    Eps => ascii_bytes(export_eps(svg))
    Png => export_png(svg, dpi~)
    Tiff => export_tiff(svg, dpi~)
    Jpeg => export_jpeg(svg, dpi~)
    Bmp => export_bmp(svg, dpi~)
  }
}
