///|
/// Multi-panel publication figure composer (`a`, `b`, `c`, ...) for Nature and ACS
/// double-column figures.

///|
/// A single panel inside a multi-panel publication figure.
#derive(Debug)
pub(all) enum FigurePanel {
  SingleRietveld(
    Array[Double],
    Array[Double],
    @xrd.RietveldResult,
    XrdPlotConfig,
  )
  MultiPhaseRietveld(
    Array[Double],
    Array[Double],
    @xrd.MultiPhaseRietveldResult,
    XrdPlotConfig,
  )
  XpsFit(@xps.XpsSpectrum, @xps.XpsFitResult, XpsPlotConfig)
  CrystalPanel(@crystal.CrystalStructure, CrystalPlotConfig)
  SaedPanel(@tem.SaedPattern, SaedPlotConfig)
  StereogramPanel(@tem.Stereogram, StereogramPlotConfig)
  PdfPanel(@xrd.PdfPattern, PdfPlotConfig)
  WilliamsonHallPanel(@xrd.WilliamsonHallResult, WilliamsonHallPlotConfig)
  XafsNormPanel(@xafs.NormalizedXafs, XafsPlotConfig)
  ExafsKPanel(@xafs.ExafsFitResult, XafsPlotConfig)
  ExafsRPanel(@xafs.ExafsFitResult, XafsPlotConfig)
  XrrPanel(@xrr.ReflectivityFitResult, XrrPlotConfig)
  RsmPanel(@xrd.RsmMap, RsmPlotConfig)
  AfmPanel(@afm.AfmImage, AfmPlotConfig)
  SemPanel(@sem.SemImage, SemPlotConfig)
  SemHistogramPanel(@sem.SemParticleStats, String)
  EisNyquistPanel(@eis.EisSpectrum, @eis.EisSpectrum?, EisPlotConfig)
  EisDrtPanel(@eis.DrtResult, EisPlotConfig)
  RamanPanel(@raman.RamanSpectrum, @raman.RamanFitResult, RamanPlotConfig)
  BinaryHullPanel(@thermo.PhaseDiagram, String)
  TernaryPhasePanel(@thermo.PhaseDiagram, String)
  PourbaixPanel(@thermo.PourbaixGrid, String)
  DqdvPanel(@electrochem.DifferentialCapacity, String)
  TafelPanel(Array[Double], Array[Double], @electrochem.TafelResult, String)
  TaucPanel(@optics.TaucResult, String)
  TgaPanel(@thermal.TgaCurve, @thermal.TgaAnalysis, String)
  StressStrainPanel(
    @mechanics.StressStrainCurve,
    @mechanics.TensileProperties,
    String,
  )
  ElasticPolarPanel(Array[Double], Array[Double], String, String)
  BjhPanel(@sorption.BjhResult, String)
  ParetoPanel(
    Array[Array[Double]],
    @discovery.ParetoResult,
    String,
    String,
    String,
  )
}

///|
/// Strips the outer `<svg>`, `<style>`, background `<rect>`, and `</svg>` wrapper from a
/// standalone panel SVG so its primitives can be embedded cleanly inside a composed `<g>`.
fn extract_svg_inner(svg : String) -> String {
  let chars = svg.to_array()
  let n = chars.length()
  // Find end of </style>
  let mut start = 0
  let style_end : FixedArray[Char] = ['<', '/', 's', 't', 'y', 'l', 'e', '>']
  for i = 0; i + 8 <= n; i = i + 1 {
    let mut ok = true
    for j = 0; j < 8; j = j + 1 {
      if chars[i + j] != style_end[j] {
        ok = false
        break
      }
    }
    if ok {
      start = i + 8
      break
    }
  }
  // Find last </svg>
  let mut end = n
  let svg_end : FixedArray[Char] = ['<', '/', 's', 'v', 'g', '>']
  for i = n - 6; i >= start; i = i - 1 {
    let mut ok = true
    for j = 0; j < 6; j = j + 1 {
      if chars[i + j] != svg_end[j] {
        ok = false
        break
      }
    }
    if ok {
      end = i
      break
    }
  }
  let buf = StringBuilder()
  for i = start; i < end; i = i + 1 {
    buf.write_char(chars[i])
  }
  buf.to_string()
}

///|
fn panel_letter(idx : Int32, use_parens : Bool) -> String {
  let code = 'a'.to_int() + idx % 26
  let ch = Int32::unsafe_to_char(code)
  if use_parens {
    "(\{ch})"
  } else {
    "\{ch}"
  }
}

///|
/// Composes multiple XRD / XPS panels into a single publication-grade multi-panel SVG figure
/// (e.g. `NatureDouble` 183 mm or `AcsDouble` 177.8 mm) with bold panel labels (`a`, `b`, ...).
pub fn compose_figure_svg(
  panels : Array[FigurePanel],
  cols~ : Int32 = 2,
  preset~ : JournalPreset = NatureDouble,
  palette~ : Palette? = None,
  gap_mm~ : Double = 3.5,
) -> String raise PlotError {
  let style = PlotStyle::from_preset(preset, palette~)
  let buf = StringBuilder()
  svg_begin(buf, style)
  if panels.is_empty() {
    buf.write_string("</svg>\n")
    return buf.to_string()
  }
  let eff_cols = if cols < 1 {
    1
  } else if cols > panels.length() {
    panels.length()
  } else {
    cols
  }
  let rows = (panels.length() + eff_cols - 1) / eff_cols
  let gap_pt = gap_mm * MM_TO_PT
  let outer_pad = 2.0 * MM_TO_PT
  let cell_w = (
      style.width_pt - 2.0 * outer_pad - (eff_cols - 1).to_double() * gap_pt
    ) /
    eff_cols.to_double()
  let cell_h = (
      style.height_pt - 2.0 * outer_pad - (rows - 1).to_double() * gap_pt
    ) /
    rows.to_double()
  let sub_style : PlotStyle = {
    ..style,
    width_mm: cell_w / MM_TO_PT,
    height_mm: cell_h / MM_TO_PT,
    width_pt: cell_w,
    height_pt: cell_h,
  }
  for i = 0; i < panels.length(); i = i + 1 {
    let row = i / eff_cols
    let col = i % eff_cols
    let ox = outer_pad + col.to_double() * (cell_w + gap_pt)
    let oy = outer_pad + row.to_double() * (cell_h + gap_pt)
    buf.write_string(
      "<g transform=\"translate(\{fmt_fixed(ox, 2)}, \{fmt_fixed(oy, 2)})\">\n",
    )
    let clip_id = "p\{i}"
    match panels[i] {
      SingleRietveld(tt, yo, res, cfg) => {
        let lane : BraggLane = {
          label: res.structure.name,
          color: sub_style.palette.series_color(0),
          reflections: res.pattern.reflections,
          bragg_curve: None,
        }
        render_rietveld_into(
          buf,
          sub_style,
          tt,
          yo,
          res.pattern.intensity,
          res.pattern.background,
          res.residuals,
          res.metrics,
          [lane],
          res.zero_shift,
          cfg,
          clip_id,
        )
      }
      MultiPhaseRietveld(tt, yo, res, cfg) => {
        let lanes : Array[BraggLane] = []
        for k = 0; k < res.phases.length(); k = k + 1 {
          let ph = res.phases[k]
          let wt_s = fmt_fixed(ph.weight_percent, 1)
          lanes.push({
            label: "\{ph.name} (\{wt_s} wt.%)",
            color: sub_style.palette.series_color(k),
            reflections: ph.reflections,
            bragg_curve: Some(ph.bragg_intensity),
          })
        }
        render_rietveld_into(
          buf,
          sub_style,
          tt,
          yo,
          res.y_calc,
          res.y_background,
          res.residuals,
          res.metrics,
          lanes,
          res.zero_shift,
          cfg,
          clip_id,
        )
      }
      XpsFit(spec, fit, cfg) =>
        render_xps_into(buf, sub_style, spec, fit, cfg, clip_id)
      CrystalPanel(st, cfg) => {
        let sub_cfg : CrystalPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_crystal_structure_svg(st, config=sub_cfg)),
        )
      }
      SaedPanel(saed, cfg) => {
        let sub_cfg : SaedPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_saed_svg(saed, config=sub_cfg)),
        )
      }
      StereogramPanel(stereo, cfg) => {
        let sub_cfg : StereogramPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_stereogram_svg(stereo, config=sub_cfg)),
        )
      }
      PdfPanel(pdf, cfg) => {
        let sub_cfg : PdfPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(extract_svg_inner(render_pdf_svg(pdf, config=sub_cfg)))
      }
      WilliamsonHallPanel(wh, cfg) => {
        let sub_cfg : WilliamsonHallPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_williamson_hall_svg(wh, config=sub_cfg)),
        )
      }
      XafsNormPanel(norm, cfg) => {
        let sub_cfg : XafsPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_xafs_norm_svg(norm, config=sub_cfg)),
        )
      }
      ExafsKPanel(fit, cfg) => {
        let sub_cfg : XafsPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_exafs_k_svg(fit, config=sub_cfg)),
        )
      }
      ExafsRPanel(fit, cfg) => {
        let sub_cfg : XafsPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_exafs_r_svg(fit, config=sub_cfg)),
        )
      }
      XrrPanel(fit, cfg) => {
        let sub_cfg : XrrPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(extract_svg_inner(render_xrr_svg(fit, config=sub_cfg)))
      }
      RsmPanel(rsm, cfg) => {
        let sub_cfg : RsmPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(extract_svg_inner(render_rsm_svg(rsm, config=sub_cfg)))
      }
      AfmPanel(img, cfg) => {
        let sub_cfg : AfmPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(extract_svg_inner(render_afm_svg(img, config=sub_cfg)))
      }
      SemPanel(img, cfg) => {
        let sub_cfg : SemPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(extract_svg_inner(render_sem_svg(img, config=sub_cfg)))
      }
      SemHistogramPanel(stats, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_sem_histogram_svg(stats, preset=sub_preset, title=ttl),
          ),
        )
      }
      EisNyquistPanel(obs, calc, cfg) => {
        let sub_cfg : EisPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_eis_nyquist_svg(obs, calc~, config=sub_cfg)),
        )
      }
      EisDrtPanel(drt, cfg) => {
        let sub_cfg : EisPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_eis_drt_svg(drt, config=sub_cfg)),
        )
      }
      RamanPanel(spec, fit, cfg) => {
        let sub_cfg : RamanPlotConfig = { ..cfg, style: sub_style, }
        buf.write_string(
          extract_svg_inner(render_raman_svg(spec, fit, config=sub_cfg)),
        )
      }
      BinaryHullPanel(pd, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_binary_hull_svg(pd, preset=sub_preset, title=ttl),
          ),
        )
      }
      TernaryPhasePanel(pd, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_ternary_phase_svg(pd, preset=sub_preset, title=ttl),
          ),
        )
      }
      PourbaixPanel(grid, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_pourbaix_svg(grid, preset=sub_preset, title=ttl),
          ),
        )
      }
      DqdvPanel(dqdv, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(render_dqdv_svg(dqdv, preset=sub_preset, title=ttl)),
        )
      }
      TafelPanel(eta_v, j_ma, fit, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_tafel_svg(eta_v, j_ma, fit, preset=sub_preset, title=ttl),
          ),
        )
      }
      TaucPanel(res, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(render_tauc_svg(res, preset=sub_preset, title=ttl)),
        )
      }
      TgaPanel(curve, analysis, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_tga_svg(curve, analysis, preset=sub_preset, title=ttl),
          ),
        )
      }
      StressStrainPanel(curve, props, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_stress_strain_svg(curve, props, preset=sub_preset, title=ttl),
          ),
        )
      }
      ElasticPolarPanel(angles, young, plane_lbl, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_elastic_polar_svg(
              angles,
              young,
              plane_label=plane_lbl,
              preset=sub_preset,
              title=ttl,
            ),
          ),
        )
      }
      BjhPanel(bjh, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(render_bjh_svg(bjh, preset=sub_preset, title=ttl)),
        )
      }
      ParetoPanel(objs, pareto, xl, yl, ttl) => {
        let sub_preset = Custom(sub_style.width_mm, sub_style.height_mm)
        buf.write_string(
          extract_svg_inner(
            render_pareto_svg(
              objs,
              pareto,
              x_label=xl,
              y_label=yl,
              preset=sub_preset,
              title=ttl,
            ),
          ),
        )
      }
    }
    // Bold journal-style panel label in top-left corner of cell
    let lbl = panel_letter(i, style.acs_panel_parens)
    buf.write_string(
      "<text class=\"panel-label\" x=\"1.5\" y=\"\{fmt_fixed(style.panel_label_pt, 2)}\">\{xml_escape(lbl)}</text>\n",
    )
    buf.write_string("</g>\n")
  }
  buf.write_string("</svg>\n")
  buf.to_string()
}
