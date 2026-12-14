///|
/// Experimental powder XRD file parsers:
/// - Delimited XY / XYE / CSV / TSV text formats (auto-skipping headers & comments)
/// - Malvern PANalytical XRDML (`.xrdml`) XML format

///|
/// Parsed experimental powder XRD scan data.
#derive(Debug)
pub struct ObservedPattern {
  two_theta : Array[Double]
  intensity : Array[Double]
  /// Optional per-point standard deviations (e.g. from 3-column `.xye` files).
  sigma : Array[Double]?
  radiation : Radiation?
}

///|
fn split_lines(text : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in text {
    if ch == '\n' {
      out.push(cur.to_string())
      cur.reset()
    } else if ch != '\r' {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
fn split_delimited_fields(line : String) -> Array[String] {
  let out : Array[String] = []
  let cur = StringBuilder()
  for ch in line {
    if ch == ' ' || ch == '\t' || ch == ',' || ch == ';' {
      if !cur.is_empty() {
        out.push(cur.to_string())
        cur.reset()
      }
    } else {
      cur.write_char(ch)
    }
  }
  if !cur.is_empty() {
    out.push(cur.to_string())
  }
  out
}

///|
fn try_parse_double(s : String) -> Double? {
  let v = @string.parse_double(s) catch { _ => return None }
  if v.is_nan() || v.is_inf() {
    None
  } else {
    Some(v)
  }
}

///|
/// Parses 2-column (`2theta, intensity`) or 3-column (`2theta, intensity, sigma`)
/// XY / XYE / CSV / TSV powder XRD data, skipping comments and text header lines.
pub fn parse_xrd_xy(text : String) -> ObservedPattern raise XrdError {
  let lines = split_lines(text)
  let tt : Array[Double] = []
  let iy : Array[Double] = []
  let sig : Array[Double] = []
  let mut has_sigma = true
  for line in lines {
    let fields = split_delimited_fields(line)
    if fields.length() < 2 {
      continue
    }
    let f0 = fields[0]
    if f0.has_prefix("#") ||
      f0.has_prefix("!") ||
      f0.has_prefix(";") ||
      f0.has_prefix("//") {
      continue
    }
    match (try_parse_double(fields[0]), try_parse_double(fields[1])) {
      (Some(x), Some(y)) => {
        tt.push(x)
        iy.push(y)
        if fields.length() >= 3 {
          match try_parse_double(fields[2]) {
            Some(s) => sig.push(s)
            None => has_sigma = false
          }
        } else {
          has_sigma = false
        }
      }
      _ => continue
    }
  }
  if tt.length() < 2 {
    raise InvalidRange("XY/CSV XRD input contains fewer than 2 numeric rows")
  }
  let n = tt.length()
  let mut is_asc = true
  for i = 1; i < n; i = i + 1 {
    if tt[i] < tt[i - 1] {
      is_asc = false
      break
    }
  }
  let use_sigma = has_sigma && sig.length() == n
  if is_asc {
    let sigma = if use_sigma { Some(sig) } else { None }
    { two_theta: tt, intensity: iy, sigma, radiation: None, }
  } else {
    let order = Array::makei(n, fn(i) { i })
    order.sort_by(fn(a, b) {
      if tt[a] < tt[b] {
        -1
      } else if tt[a] > tt[b] {
        1
      } else {
        0
      }
    })
    let tt_s = Array::makei(n, fn(i) { tt[order[i]] })
    let iy_s = Array::makei(n, fn(i) { iy[order[i]] })
    let sigma = if use_sigma {
      Some(Array::makei(n, fn(i) { sig[order[i]] }))
    } else {
      None
    }
    { two_theta: tt_s, intensity: iy_s, sigma, radiation: None, }
  }
}

///|
fn find_substring(haystack : String, needle : String, start : Int32) -> Int32 {
  let h = haystack.to_array()
  let n = needle.to_array()
  let hlen = h.length()
  let nlen = n.length()
  if nlen == 0 || start + nlen > hlen {
    return -1
  }
  for i = start; i <= hlen - nlen; i = i + 1 {
    let mut ok = true
    for j = 0; j < nlen; j = j + 1 {
      if h[i + j] != n[j] {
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
fn slice_chars(s : String, start : Int32, end_idx : Int32) -> String {
  let chars = s.to_array()
  let buf = StringBuilder()
  let hi = if end_idx < chars.length() { end_idx } else { chars.length() }
  for i = start; i < hi; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
/// Extracts `(header, inner, next_pos)` of the first XML element matching `<tag ...>...</tag>`.
fn extract_xml_tag_with_header(
  xml : String,
  tag : String,
  from~ : Int32 = 0,
) -> (String, String, Int32)? {
  let open_prefix = "<\{tag}"
  let pos = find_substring(xml, open_prefix, from)
  if pos < 0 {
    return None
  }
  let chars = xml.to_array()
  let after_name = pos + open_prefix.to_array().length()
  if after_name < chars.length() {
    let ch = chars[after_name]
    if ch != '>' &&
      ch != ' ' &&
      ch != '\t' &&
      ch != '\n' &&
      ch != '\r' &&
      ch != '/' {
      return extract_xml_tag_with_header(xml, tag, from=after_name)
    }
  }
  let gt = find_substring(xml, ">", after_name)
  if gt < 0 {
    return None
  }
  let close_tag = "</\{tag}>"
  let close_pos = find_substring(xml, close_tag, gt + 1)
  if close_pos < 0 {
    return None
  }
  Some(
    (
      slice_chars(xml, pos, gt + 1),
      slice_chars(xml, gt + 1, close_pos),
      close_pos + close_tag.to_array().length(),
    ),
  )
}

///|
/// Extracts the inner text of the first XML element matching `<tag ...>...</tag>`.
fn extract_xml_tag_content(
  xml : String,
  tag : String,
  from~ : Int32 = 0,
) -> (String, Int32)? {
  match extract_xml_tag_with_header(xml, tag, from~) {
    Some((_, inner, next_pos)) => Some((inner, next_pos))
    None => None
  }
}

///|
fn parse_xml_double_tag(xml : String, tag : String) -> Double? {
  match extract_xml_tag_content(xml, tag) {
    Some((inner, _)) => {
      let fields = split_delimited_fields(inner)
      if fields.is_empty() {
        None
      } else {
        try_parse_double(fields[0])
      }
    }
    None => None
  }
}

///|
fn parse_xml_number_list(inner : String) -> Array[Double] raise XrdError {
  let fields = split_delimited_fields(inner)
  let out : Array[Double] = []
  for f in fields {
    match try_parse_double(f) {
      Some(v) => out.push(v)
      None => raise InvalidRange("invalid numeric entry '\{f}' in XRDML list")
    }
  }
  out
}

///|
/// How `parse_xrdml` turns the file's `<usedWavelength>` element into a `Radiation`.
#derive(Eq, Debug)
pub(all) enum XrdmlRadiation {
  /// Follow the `intended` attribute of `<usedWavelength>` (default):
  /// `"K-Alpha 1"` (Kα1 monochromator) → monochromatic `Custom(kAlpha1)`,
  /// `"K-Alpha 2"` → `Custom(kAlpha2)`, `"K-Beta"` → `Custom(kBeta)`,
  /// `"K-Alpha"` or no attribute → `Doublet(kAlpha1, kAlpha2, ratio)`.
  FollowIntended
  /// Always monochromatic Kα1: `Custom(kAlpha1)`.
  ForceMonochromatic
  /// Always the Kα1/Kα2 doublet when both wavelengths are given (falls back to `Custom(kAlpha1)`).
  ForceDoublet
}

///|
/// Value of attribute `name` in an XML start-tag `header` (`name="v"` or `name='v'`).
fn xml_attr_value(header : String, name : String) -> String? {
  for quote in ["\"", "'"] {
    let key = "\{name}=\{quote}"
    let p = find_substring(header, key, 0)
    if p >= 0 {
      let v0 = p + key.to_array().length()
      let v1 = find_substring(header, quote, v0)
      if v1 >= v0 {
        return Some(slice_chars(header, v0, v1))
      }
    }
  }
  None
}

///|
fn xrdml_radiation(xml : String, mode : XrdmlRadiation) -> Radiation? {
  let (intended, wl_xml) = match
    extract_xml_tag_with_header(xml, "usedWavelength") {
    Some((header, inner, _)) => (xml_attr_value(header, "intended"), inner)
    None => (None, xml)
  }
  let ka1 = parse_xml_double_tag(wl_xml, "kAlpha1")
  let ka2 = parse_xml_double_tag(wl_xml, "kAlpha2")
  let doublet = fn() -> Radiation? {
    match (ka1, ka2) {
      (Some(l1), Some(l2)) => {
        let ratio = parse_xml_double_tag(wl_xml, "ratioKAlpha2KAlpha1").unwrap_or(
          0.5,
        )
        if ratio > 0.0 {
          Some(Doublet(l1, l2, ratio))
        } else {
          Some(Custom(l1))
        }
      }
      (Some(l1), None) => Some(Custom(l1))
      _ => None
    }
  }
  let mono = fn(l : Double?) -> Radiation? {
    match l {
      Some(v) => Some(Custom(v))
      None => ka1.map(fn(v) { Custom(v) })
    }
  }
  match mode {
    ForceMonochromatic => mono(ka1)
    ForceDoublet => doublet()
    FollowIntended => {
      // Normalize e.g. "K-Alpha 1" / "K-Alpha1" / "Kalpha 1" to "kalpha1".
      let key = StringBuilder()
      for ch in intended.unwrap_or("") {
        if ch != ' ' && ch != '-' && ch != '_' {
          key.write_char(
            if ch >= 'A' && ch <= 'Z' {
              (ch.to_int() + 32).unsafe_to_char()
            } else {
              ch
            },
          )
        }
      }
      match key.to_string() {
        "kalpha1" => mono(ka1)
        "kalpha2" => mono(ka2)
        "kbeta" => mono(parse_xml_double_tag(wl_xml, "kBeta"))
        _ => doublet()
      }
    }
  }
}

///|
/// Parses a Malvern PANalytical `.xrdml` XML powder diffraction file.
/// Supports `<usedWavelength>`, `<positions axis="2Theta">` (`startPosition`/`endPosition` or `listPositions`),
/// `<intensities>` or `<counts>`, and returns the first scan's `ObservedPattern`.
/// The radiation follows `<usedWavelength intended="...">` by default (`K-Alpha 1` = monochromatic
/// Kα1, `K-Alpha` = Kα1/Kα2 doublet); pass `radiation=ForceMonochromatic` or
/// `radiation=ForceDoublet` to override it.
pub fn parse_xrdml(
  xml : String,
  radiation~ : XrdmlRadiation = FollowIntended,
) -> ObservedPattern raise XrdError {
  let radiation : Radiation? = xrdml_radiation(xml, radiation)
  let dp_block = match extract_xml_tag_content(xml, "dataPoints") {
    Some((inner, _)) => inner
    None => raise InvalidRange("XRDML file missing <dataPoints> element")
  }
  // Prefer <counts> over <intensities>.
  // When only <intensities> is present (cps unless unit="counts") and <commonCountingTime>
  // is given, convert counts-per-second to counts via intensity * commonCountingTime.
  let intensities = match extract_xml_tag_content(dp_block, "counts") {
    Some((inner, _)) => parse_xml_number_list(inner)
    None =>
      match extract_xml_tag_with_header(dp_block, "intensities") {
        Some((header, inner, _)) => {
          let vals = parse_xml_number_list(inner)
          let explicit_counts = find_substring(header, "unit=\"counts\"", 0) >=
            0 ||
            find_substring(header, "unit='counts'", 0) >= 0
          if !explicit_counts {
            match parse_xml_double_tag(dp_block, "commonCountingTime") {
              Some(ct) if ct > 0.0 =>
                for i = 0; i < vals.length(); i = i + 1 {
                  vals[i] *= ct
                }
              _ => ()
            }
          }
          vals
        }
        None =>
          raise InvalidRange(
            "XRDML <dataPoints> missing <counts> or <intensities>",
          )
      }
  }
  let n = intensities.length()
  if n < 2 {
    raise InvalidRange("XRDML contains fewer than 2 intensity points")
  }
  // Apply <beamAttenuationFactors> when present
  match extract_xml_tag_content(dp_block, "beamAttenuationFactors") {
    Some((inner, _)) => {
      let atten = parse_xml_number_list(inner)
      if atten.length() == n {
        for i = 0; i < n; i = i + 1 {
          intensities[i] *= atten[i]
        }
      } else if atten.length() == 1 {
        let f = atten[0]
        for i = 0; i < n; i = i + 1 {
          intensities[i] *= f
        }
      } else if !atten.is_empty() {
        raise InvalidRange(
          "XRDML beamAttenuationFactors length (\{atten.length()}) differs from intensity count (\{n})",
        )
      }
    }
    None => ()
  }
  // Find <positions axis="2Theta"> block (or first <positions>)
  let pos_block = {
    let mut found : String? = None
    let mut cursor = 0
    while true {
      let idx = find_substring(dp_block, "<positions", cursor)
      if idx < 0 {
        break
      }
      let gt = find_substring(dp_block, ">", idx)
      let close = find_substring(dp_block, "</positions>", gt + 1)
      if gt < 0 || close < 0 {
        break
      }
      let header = slice_chars(dp_block, idx, gt + 1)
      let body = slice_chars(dp_block, gt + 1, close)
      if find_substring(header, "2Theta", 0) >= 0 {
        found = Some(body)
        break
      }
      if found is None {
        found = Some(body)
      }
      cursor = close + 12
    }
    match found {
      Some(b) => b
      None => raise InvalidRange("XRDML <dataPoints> missing <positions>")
    }
  }
  let two_theta = match extract_xml_tag_content(pos_block, "listPositions") {
    Some((inner, _)) => {
      let arr = parse_xml_number_list(inner)
      if arr.length() != n {
        raise InvalidRange(
          "XRDML listPositions length (\{arr.length()}) differs from intensity count (\{n})",
        )
      }
      arr
    }
    None =>
      match
        (
          parse_xml_double_tag(pos_block, "startPosition"),
          parse_xml_double_tag(pos_block, "endPosition"),
        ) {
        (Some(start_pos), Some(end_pos)) => {
          let step = (end_pos - start_pos) / (n - 1).to_double()
          Array::makei(n, fn(i) { start_pos + i.to_double() * step })
        }
        _ =>
          raise InvalidRange(
            "XRDML <positions> missing startPosition/endPosition or listPositions",
          )
      }
  }
  let mut is_asc = true
  for i = 1; i < n; i = i + 1 {
    if two_theta[i] < two_theta[i - 1] {
      is_asc = false
      break
    }
  }
  if is_asc {
    { two_theta, intensity: intensities, sigma: None, radiation, }
  } else {
    let order = Array::makei(n, fn(i) { i })
    order.sort_by(fn(a, b) {
      if two_theta[a] < two_theta[b] {
        -1
      } else if two_theta[a] > two_theta[b] {
        1
      } else {
        0
      }
    })
    let tt_s = Array::makei(n, fn(i) { two_theta[order[i]] })
    let iy_s = Array::makei(n, fn(i) { intensities[order[i]] })
    { two_theta: tt_s, intensity: iy_s, sigma: None, radiation, }
  }
}
