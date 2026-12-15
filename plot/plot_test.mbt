///|
test "Publication-quality SVG plotters for XRD Rietveld, XPS deconvolution, and Nature multi-panel figure" {
  // 1. Multi-phase P25 TiO2 Rietveld + SVG
  let sg_an = @crystal.SpaceGroup::from_number(141)
  let anatase = @crystal.CrystalStructure::new(
    "Anatase",
    @crystal.Lattice::tetragonal(3.7845, 9.5143),
    sg_an,
    [
      @crystal.Site::single(
        "Ti1",
        "Ti4+",
        @crystal.Vec3::new(0.0, 0.75, 0.125),
        b_iso=0.5,
      ),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.0, 0.75, 0.3331),
        b_iso=0.7,
      ),
    ],
  )
  let sg_ru = @crystal.SpaceGroup::from_hm("P 4_2/m n m")
  let rutile = @crystal.CrystalStructure::new(
    "Rutile",
    @crystal.Lattice::tetragonal(4.5937, 2.9587),
    sg_ru,
    [
      @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero(), b_iso=0.5),
      @crystal.Site::single(
        "O1",
        "O2-",
        @crystal.Vec3::new(0.3048, 0.3048, 0.0),
        b_iso=0.7,
      ),
    ],
  )
  let scales = @xrd.scales_from_weight_fractions(
    [anatase, rutile],
    [70.0, 30.0],
    total_intensity_scale=0.02,
  )
  let prof = @xrd.ProfileParams::pseudo_voigt(u=0.0, v=0.0, w=0.05, eta0=0.45)
  let grid = @xrd.two_theta_grid(20.0, 70.0, 0.1)
  let cfg = @xrd.DiffractionConfig::default(
    radiation=@xrd.CuKa1,
    two_theta_min=18.0,
    two_theta_max=74.0,
  )
  let (obs_y, _) = @xrd.simulate_multiphase(
    [
      @xrd.PhaseSpec::new("Anatase", anatase, prof, initial_scale=scales[0]),
      @xrd.PhaseSpec::new("Rutile", rutile, prof, initial_scale=scales[1]),
    ],
    grid,
    cfg,
    background=@xrd.BackgroundParams::chebyshev([120.0, -20.0]),
  )
  let mp_res = @xrd.refine_multiphase_rietveld(
    [
      @xrd.PhaseSpec::new(
        "Anatase",
        anatase,
        prof,
        initial_scale=scales[0],
        refine_lattice=false,
      ),
      @xrd.PhaseSpec::new(
        "Rutile",
        rutile,
        prof,
        initial_scale=scales[1],
        refine_lattice=false,
      ),
    ],
    grid,
    obs_y,
    cfg,
    @xrd.BackgroundParams::chebyshev([120.0, -20.0]),
    refine_zero_shift=false,
  )
  let xrd_svg = @plot.plot_multiphase_rietveld_svg(
    grid,
    obs_y,
    mp_res,
    config=@plot.XrdPlotConfig::default(
      preset=@plot.NatureSingle,
      title="P25 TiO2",
    ),
  )
  assert_true(xrd_svg.has_prefix("<svg "))
  assert_true(xrd_svg.contains("width=\"89.00mm\""))
  assert_true(xrd_svg.contains("Anatase"))
  assert_true(xrd_svg.contains("Rutile"))
  assert_true(xrd_svg.contains("wt.%"))
  assert_true(xrd_svg.contains("</svg>"))

  // 2. XPS C 1s deconvolution SVG (ACS single column preset)
  let be = @xps.binding_energy_grid(280.0, 294.0, 0.1)
  let peaks = [
    @xps.PeakSpec::singlet("C-C", 284.8, 4000.0, 1.15),
    @xps.PeakSpec::singlet("C-O", 286.3, 1800.0, 1.2),
    @xps.PeakSpec::singlet("O-C=O", 289.0, 1100.0, 1.3),
  ]
  let pure = @xps.simulate_xps(be, peaks)
  let spec = @xps.XpsSpectrum::new(
    be,
    Array::makei(be.length(), fn(i) { 200.0 + pure.intensity[i] }),
  )
  let xps_fit = @xps.fit_xps(
    spec,
    peaks,
    options=@xps.XpsFitOptions::default(background=@xps.Shirley),
  )
  let xps_svg = @plot.plot_xps_svg(
    spec,
    xps_fit,
    config=@plot.XpsPlotConfig::default(preset=@plot.AcsSingle, title="C 1s"),
  )
  assert_true(xps_svg.contains("width=\"84.70mm\""))
  assert_true(xps_svg.contains("Binding Energy (eV)"))
  assert_true(xps_svg.contains("Shirley"))
  assert_true(xps_svg.contains("</svg>"))

  // 3. Nature double-column 2-panel composed figure (a + b)
  let fig_svg = @plot.compose_figure_svg(
    [
      @plot.MultiPhaseRietveld(
        grid,
        obs_y,
        mp_res,
        @plot.XrdPlotConfig::default(title="P25 TiO2 Rietveld"),
      ),
      @plot.XpsFit(spec, xps_fit, @plot.XpsPlotConfig::default(title="C 1s")),
    ],
    cols=2,
    preset=@plot.NatureDouble,
  )
  assert_true(fig_svg.contains("width=\"183.00mm\""))
  assert_true(fig_svg.contains("id=\"p0_main\""))
  assert_true(fig_svg.contains("id=\"p1_main\""))
  assert_true(fig_svg.contains(">a</text>"))
  assert_true(fig_svg.contains(">b</text>"))

  // 4. Multi-format exports: PDF 1.4, EPS 3.0, PNG, TIFF, JPEG, BMP
  let pdf_bytes = @plot.export_pdf(xps_svg)
  assert_true(pdf_bytes.length() > 500)
  // PDF magic header "%PDF-1.4"
  assert_eq(pdf_bytes[0], b'%')
  assert_eq(pdf_bytes[1], b'P')
  assert_eq(pdf_bytes[2], b'D')
  assert_eq(pdf_bytes[3], b'F')

  let eps_str = @plot.export_eps(xps_svg)
  assert_true(eps_str.has_prefix("%!PS-Adobe-3.0 EPSF-3.0"))
  assert_true(eps_str.contains("%%HiResBoundingBox:"))
  assert_true(eps_str.contains("%%EOF"))

  // Raster formats (120 DPI in unit test for fast cross-target execution; 300/600 DPI supported)
  let png_bytes = @plot.export_png(xps_svg, dpi=120)
  assert_true(png_bytes.length() > 500)
  // PNG signature: 89 50 4E 47
  assert_eq(png_bytes[0], b'\x89')
  assert_eq(png_bytes[1], b'P')
  assert_eq(png_bytes[2], b'N')
  assert_eq(png_bytes[3], b'G')

  let tiff_bytes = @plot.export_tiff(xps_svg, dpi=96)
  assert_true(tiff_bytes.length() > 500)

  // 5. New publication plotters: VESTA-style Crystal, TEM SAED, Stereogram, PDF G(r), Williamson-Hall
  let crys_svg = @plot.render_crystal_structure_svg(
    anatase,
    config=@plot.CrystalPlotConfig::default(
      title="Anatase TiO_{2} (*{I}4_{1}/*{amd})",
      polyhedra=[@plot.PolyhedronSpec::new("Ti", "O", 2.2)],
    ),
  )
  assert_true(crys_svg.contains("<polygon"))
  assert_true(crys_svg.contains("<circle"))
  assert_true(crys_svg.contains("</svg>"))

  let si_struct = @crystal.CrystalStructure::new(
    "Si",
    @crystal.Lattice::cubic(5.431),
    @crystal.SpaceGroup::from_number(227),
    [
      @crystal.Site::single(
        "Si1",
        "Si",
        @crystal.Vec3::new(0.125, 0.125, 0.125),
      ),
    ],
  )
  let saed = @tem.simulate_saed(si_struct, (1, 1, 0))
  let saed_svg = @plot.render_saed_svg(
    saed,
    config=@plot.SaedPlotConfig::default(title="Si [110] SAED"),
  )
  assert_true(saed_svg.contains("B = [1 1 0]"))
  assert_true(saed_svg.contains("200 kV"))

  let stereo = @tem.stereographic_projection(si_struct.lattice, (0, 0, 1))
  let stereo_svg = @plot.render_stereogram_svg(
    stereo,
    config=@plot.StereogramPlotConfig::default(title="Cubic [001] Stereogram"),
  )
  assert_true(stereo_svg.contains("Center: [001]"))

  let pdf = @xrd.simulate_pdf(
    si_struct,
    config=@xrd.PdfConfig::default(r_min=1.5, r_max=6.0, r_step=0.05),
  )
  let pdf_svg = @plot.render_pdf_svg(
    pdf,
    config=@plot.PdfPlotConfig::default(title="Si X-ray PDF", bond_markers=[
      @plot.PdfBondMarker::new(2.352, "Si-Si"),
    ]),
  )
  assert_true(pdf_svg.contains("Si-Si"))

  let wh = @xrd.williamson_hall_analysis(
    [
      @xrd.PeakWidthInput::new(28.44, 0.35, hkl_label="(111)"),
      @xrd.PeakWidthInput::new(47.30, 0.42, hkl_label="(220)"),
      @xrd.PeakWidthInput::new(56.12, 0.47, hkl_label="(311)"),
      @xrd.PeakWidthInput::new(69.13, 0.55, hkl_label="(400)"),
    ],
    @xrd.CuKa1.wavelength_angstrom(),
  )
  let wh_svg = @plot.render_williamson_hall_svg(
    wh,
    config=@plot.WilliamsonHallPlotConfig::default(title="Williamson-Hall"),
  )
  assert_true(wh_svg.contains("4 sin"))

  // Compose 4-panel Nature figure (a: VESTA Crystal, b: TEM SAED, c: Stereogram, d: PDF G(r)) & export PNG/PDF!
  let multi4_svg = @plot.compose_figure_svg(
    [
      @plot.CrystalPanel(
        anatase,
        @plot.CrystalPlotConfig::default(title="Anatase TiO_{2}", polyhedra=[
          @plot.PolyhedronSpec::new("Ti", "O", 2.2),
        ]),
      ),
      @plot.SaedPanel(
        saed,
        @plot.SaedPlotConfig::default(title="Si [110] SAED"),
      ),
      @plot.StereogramPanel(
        stereo,
        @plot.StereogramPlotConfig::default(title="Cubic [001]"),
      ),
      @plot.PdfPanel(
        pdf,
        @plot.PdfPlotConfig::default(
          title="Si X-ray PDF",
          q_max_label="*{Q}_{max} = 25 Å^{-1}",
          bond_markers=[@plot.PdfBondMarker::new(2.352, "2.35 Å")],
        ),
      ),
    ],
    cols=2,
    preset=@plot.Custom(183.0, 148.0),
  )
  assert_true(multi4_svg.contains(">a</text>"))
  assert_true(multi4_svg.contains(">d</text>"))
  let multi4_pdf = @plot.export_pdf(multi4_svg)
  assert_true(multi4_pdf.length() > 2000)
  let multi4_png = @plot.export_png(multi4_svg, dpi=100)
  assert_true(multi4_png.length() > 2000)
  assert_eq(multi4_png[0], b'\x89')

  // 6. VESTA boundary controls: 2x2x2 supercell, arbitrary fractional bounds, unit_cell_box, view_along [uvw]
  let super_svg = @plot.render_crystal_structure_svg(
    rutile,
    config=@plot.CrystalPlotConfig::default(
      title="Rutile 2×2×2",
      repeat=(2, 2, 2),
      unit_cell_box=@plot.SingleUnitCell,
      polyhedra=[@plot.PolyhedronSpec::new("Ti", "O", 2.2)],
    ),
  )
  assert_true(super_svg.contains("<polygon"))
  assert_true(super_svg.length() > crys_svg.length())

  let bounded_svg = @plot.render_crystal_structure_svg(
    rutile,
    config=@plot.CrystalPlotConfig::default(
      title="Rutile [001] bounded",
      bounds=Some(@plot.FractionalBounds::new(-0.1, 1.1, -0.1, 1.1, 0.0, 1.5)),
      unit_cell_box=@plot.Both,
      view_along=Some((0, 0, 1)),
      polyhedra=[@plot.PolyhedronSpec::new("Ti", "O", 2.2)],
    ),
  )
  assert_true(bounded_svg.contains("<polygon"))
  assert_true(bounded_svg.contains("stroke-dasharray"))
  let bounded_png = @plot.export_png(bounded_svg, dpi=100)
  assert_eq(bounded_png[0], b'\x89')

  // Little-endian TIFF magic: "II" 42 00
  assert_eq(tiff_bytes[0], b'I')
  assert_eq(tiff_bytes[1], b'I')

  let jpeg_bytes = @plot.export_jpeg(xps_svg, dpi=96)
  assert_true(jpeg_bytes.length() > 500)
  // JPEG SOI magic: FF D8
  assert_eq(jpeg_bytes[0], b'\xFF')
  assert_eq(jpeg_bytes[1], b'\xD8')

  let bmp_bytes = @plot.export_bmp(xps_svg, dpi=96)
  assert_true(bmp_bytes.length() > 500)
  assert_eq(bmp_bytes[0], b'B')
  assert_eq(bmp_bytes[1], b'M')
}

///|
test "publication plotters for XAFS, XRR, XRD RSM, AFM, SEM, EIS, and Raman" {
  // 1. XAFS EXAFS R-space plot
  let k_g = Array::makei(241, fn(i) { i.to_double() * 0.05 })
  let shs = [@xafs.ExafsShell::new("Fe-O", "O", 6.0, 1.98, sigma2=0.0055)]
  let chi_o = @xafs.simulate_exafs_k(k_g, shs)
  let xafs_fit = @xafs.fit_exafs_kspace(k_g, chi_o, [
    @xafs.ExafsShell::new("Fe-O", "O", 5.5, 2.02, sigma2=0.007),
  ])
  let exafs_r_svg = @plot.render_exafs_r_svg(
    xafs_fit,
    config=@plot.XafsPlotConfig::default(title="Fe K-edge EXAFS"),
  )
  assert_true(exafs_r_svg.contains("-factor"))

  // 2. XRR Parratt reflectivity + SLD inset plot
  let qz = @xrr.qz_grid(0.01, 0.35, 120)
  let amb = @xrr.Layer::vacuum()
  let film = @xrr.Layer::new(
    "TiO2",
    120.0,
    32.0,
    sld_imag=0.5,
    roughness_angstrom=4.0,
  )
  let sub = @xrr.Layer::substrate(
    "Si",
    20.1,
    sld_imag=0.45,
    roughness_angstrom=3.0,
  )
  let r_obs = @xrr.simulate_reflectivity(qz, amb, [film], sub)
  let xrr_fit = @xrr.fit_reflectivity(
    qz,
    r_obs,
    amb,
    [@xrr.Layer::new("TiO2", 115.0, 31.0, sld_imag=0.5, roughness_angstrom=5.0)],
    sub,
  )
  let sld = @xrr.compute_sld_profile(amb, xrr_fit.layers, xrr_fit.substrate)
  let xrr_svg = @plot.render_xrr_svg(
    xrr_fit,
    config=@plot.XrrPlotConfig::default(
      title="TiO_{2}/Si XRR",
      sld_inset=Some(sld),
    ),
  )
  assert_true(xrr_svg.contains("SLD"))

  // 3. XRD 2D RSM plot
  let qx_g = @xrd.rsm_q_grid(1.50, 1.66, 36)
  let qz_g = @xrd.rsm_q_grid(4.55, 4.92, 40)
  let p_sub = @xrd.EpitaxialPeakSpec::from_lattice(
    "STO", 3.905, 3.905, 1, 0, 3, 1.0e5,
  )
  let p_film = @xrd.EpitaxialPeakSpec::from_lattice(
    "BTO", 3.94, 4.06, 1, 0, 3, 3.0e4,
  )
  let rsm = @xrd.simulate_epitaxial_rsm(qx_g, qz_g, [p_sub, p_film])
  let rsm_svg = @plot.render_rsm_svg(
    rsm,
    config=@plot.RsmPlotConfig::default(title="(103) RSM"),
  )
  assert_true(rsm_svg.contains("<rect"))

  // 4. AFM 2D height map plot
  let afm_z = Array::makei(32 * 32, fn(idx) {
    let x = idx % 32
    let y = idx / 32
    0.4 * (if x > 16 { 1.0 } else { 0.0 }) +
    0.1 * @math.sin(y.to_double() * 0.4)
  })
  let afm_img = @afm.AfmImage::new(32, 32, 500.0, 500.0, afm_z)
  let afm_svg = @plot.render_afm_svg(
    afm_img,
    config=@plot.AfmPlotConfig::default(title="SrTiO_{3} AFM"),
  )
  assert_true(afm_svg.contains("nm"))

  // 5. SEM micrograph + particle size histogram plot
  let sem_data = Array::makei(40 * 40, fn(idx) {
    let x = (idx % 40).to_double()
    let y = (idx / 40).to_double()
    let d1 = (x - 14.0) * (x - 14.0) + (y - 16.0) * (y - 16.0)
    let d2 = (x - 28.0) * (x - 28.0) + (y - 24.0) * (y - 24.0)
    if d1 < 25.0 || d2 < 20.0 {
      0.85
    } else {
      0.15
    }
  })
  let sem_img = @sem.SemImage::new(40, 40, sem_data, pixel_size_nm=5.0)
  let mask = @sem.threshold_binary(sem_img, @sem.otsu_threshold(sem_img))
  let p_stats = @sem.analyze_particles(mask, 5.0, min_pixels=4)
  let sem_svg = @plot.render_sem_svg(
    sem_img,
    config=@plot.SemPlotConfig::default(
      title="Nanoparticles SEM",
      particles_overlay=Some(p_stats),
    ),
  )
  assert_true(sem_svg.contains("<circle"))
  let hist_svg = @plot.render_sem_histogram_svg(p_stats)
  assert_true(hist_svg.contains("Equivalent Diameter"))

  // 6. EIS Nyquist & DRT plots
  let freqs = @eis.log_freq_grid(0.1, 1.0e5, 45)
  let rp : @eis.RandlesParams = {
    r_s: 12.0,
    r_ct: 80.0,
    q_dl: 2.0e-5,
    alpha_dl: 0.9,
    sigma_w: 15.0,
  }
  let eis_obs = @eis.simulate_circuit(rp.to_circuit(), freqs)
  let nyq_svg = @plot.render_eis_nyquist_svg(
    eis_obs,
    calc=Some(eis_obs),
    config=@plot.EisPlotConfig::default(title="EIS Nyquist"),
  )
  assert_true(nyq_svg.contains("Z"))
  let drt = @eis.compute_drt(eis_obs, num_tau=40)
  let drt_svg = @plot.render_eis_drt_svg(
    drt,
    config=@plot.EisPlotConfig::default(title="EIS DRT"),
  )
  assert_true(drt_svg.contains("<polygon"))

  // 7. Raman multi-peak deconvolution plot
  let r_grid = @raman.shift_grid(1200.0, 1750.0, 5.0)
  let r_peaks = [
    @raman.RamanPeakSpec::lorentzian("D", 1350.0, 800.0, 45.0),
    @raman.RamanPeakSpec::lorentzian("G", 1582.0, 1400.0, 28.0),
  ]
  let r_spec = @raman.simulate_raman(r_grid, r_peaks)
  let r_fit = @raman.fit_raman(r_spec, [
    @raman.RamanPeakSpec::lorentzian("D", 1345.0, 750.0, 50.0),
    @raman.RamanPeakSpec::lorentzian("G", 1585.0, 1300.0, 32.0),
  ])
  let raman_svg = @plot.render_raman_svg(
    r_spec,
    r_fit,
    config=@plot.RamanPlotConfig::default(title="Graphene Raman"),
  )
  assert_true(raman_svg.contains("Raman Shift"))

  // 8. Compose 6-panel Nature showcase (XAFS, XRR, RSM, AFM, EIS, Raman) & export PDF + PNG!
  let multi6 = @plot.compose_figure_svg(
    [
      @plot.ExafsRPanel(
        xafs_fit,
        @plot.XafsPlotConfig::default(title="Fe K-edge EXAFS"),
      ),
      @plot.XrrPanel(
        xrr_fit,
        @plot.XrrPlotConfig::default(
          title="TiO_{2}/Si XRR",
          sld_inset=Some(sld),
        ),
      ),
      @plot.RsmPanel(
        rsm,
        @plot.RsmPlotConfig::default(title="BTO/STO (103) RSM"),
      ),
      @plot.AfmPanel(
        afm_img,
        @plot.AfmPlotConfig::default(title="SrTiO_{3} AFM"),
      ),
      @plot.EisNyquistPanel(
        eis_obs,
        Some(eis_obs),
        @plot.EisPlotConfig::default(title="Randles EIS"),
      ),
      @plot.RamanPanel(
        r_spec,
        r_fit,
        @plot.RamanPlotConfig::default(title="Graphene Raman"),
      ),
    ],
    cols=3,
    preset=@plot.Custom(183.0, 118.0),
  )
  assert_true(multi6.contains(">a</text>"))
  assert_true(multi6.contains(">f</text>"))
  let pdf6 = @plot.export_pdf(multi6)
  assert_true(pdf6.length() > 3000)
  let png6 = @plot.export_png(multi6, dpi=96)
  assert_eq(png6[0], b'\x89')
}

///|
test "publication plotters for v0.2.0 modules (thermo, electrochem, optics, thermal, mechanics, sorption, discovery)" {
  // 1. Binary convex hull (Li-O)
  let bin_pd = @thermo.PhaseDiagram::build([
    @thermo.PhaseEntry::new("Li", "Li", -1.90),
    @thermo.PhaseEntry::new("O2", "O", -4.95),
    @thermo.PhaseEntry::new("Li2O", "Li2O", -4.75),
    @thermo.PhaseEntry::new("Li2O2", "Li2O2", -4.90),
    @thermo.PhaseEntry::new("LiO2", "LiO2", -4.55),
    @thermo.PhaseEntry::new("Li2O-meta", "Li2O", -4.50),
  ])
  let bin_svg = @plot.render_binary_hull_svg(
    bin_pd,
    preset=@plot.NatureSingle,
    title="Li–O Binary Hull",
  )
  assert_true(bin_svg.has_prefix("<svg "))
  assert_true(bin_svg.contains("Li–O"))
  assert_true(bin_svg.contains("<polygon"))
  assert_true(bin_svg.contains("</svg>"))

  // 2. Ternary phase diagram (Li-Fe-O)
  let tern_pd = @thermo.PhaseDiagram::build([
    @thermo.PhaseEntry::new("Li", "Li", -1.90),
    @thermo.PhaseEntry::new("Fe", "Fe", -8.30),
    @thermo.PhaseEntry::new("O2", "O", -4.95),
    @thermo.PhaseEntry::new("Li2O", "Li2O", -4.75),
    @thermo.PhaseEntry::new("FeO", "FeO", -7.85),
    @thermo.PhaseEntry::new("Fe2O3", "Fe2O3", -7.90),
    @thermo.PhaseEntry::new("LiFeO2", "LiFeO2", -6.95),
    @thermo.PhaseEntry::new("LiFeO2-meta", "LiFeO2", -6.70),
  ])
  let tern_svg = @plot.render_ternary_phase_svg(
    tern_pd,
    preset=@plot.AcsSingle,
    title="Li–Fe–O Ternary Phase Diagram",
  )
  assert_true(tern_svg.contains("Li"))
  assert_true(tern_svg.contains("Fe"))
  assert_true(tern_svg.contains("stroke-dasharray"))

  // 3. 2D E-pH Pourbaix diagram (Fe-H2O)
  let pbx_grid = @thermo.compute_pourbaix_diagram(
    [
      @thermo.PourbaixSpecies::new("Fe", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
      @thermo.PourbaixSpecies::new(
        "Fe2+",
        "Fe2+",
        false,
        2,
        -0.88,
        1.0,
        0.0,
        0.0,
        log10_conc=-6.0,
      ),
      @thermo.PourbaixSpecies::new(
        "Fe3+",
        "Fe3+",
        false,
        3,
        -0.11,
        1.0,
        0.0,
        0.0,
        log10_conc=-6.0,
      ),
      @thermo.PourbaixSpecies::new(
        "Fe2O3", "Fe2O3", true, 0, -7.68, 2.0, 3.0, 0.0,
      ),
      @thermo.PourbaixSpecies::new(
        "Fe3O4", "Fe3O4", true, 0, -10.52, 3.0, 4.0, 0.0,
      ),
    ],
    n_ph=41,
    n_e=41,
  )
  let pbx_svg = @plot.render_pourbaix_svg(
    pbx_grid,
    title="Fe–H_{2}O Pourbaix",
    show_water_lines=true,
  )
  assert_true(pbx_svg.contains("vs. SHE"))
  assert_true(pbx_svg.contains("pH"))

  // 4. Electrochemistry: dQ/dV, Multi-scan CV, Tafel
  let n_hc = 81
  let hc_v : Array[Double] = []
  let hc_q : Array[Double] = []
  for i = 0; i < n_hc; i = i + 1 {
    let v = 3.0 + i.to_double() * 0.0125
    let q = 160.0 / (1.0 + @math.exp(-(v - 3.45) / 0.035))
    hc_v.push(v)
    hc_q.push(q)
  }
  let half_cycle = @electrochem.HalfCycle::new(hc_v, hc_q)
  let dqdv = @electrochem.compute_dqdv(half_cycle)
  let dqdv_svg = @plot.render_dqdv_svg(dqdv, title="LFP d*{Q}/d*{V}")
  assert_true(dqdv_svg.contains("Voltage (V)"))

  let make_cv = fn(rate : Double) -> @electrochem.CvScan raise {
    let n_pts = 80
    let pots : Array[Double] = []
    let curs : Array[Double] = []
    let amp = 0.004 * @math.pow(rate / 0.01, 0.5)
    for i = 0; i < n_pts; i = i + 1 {
      let e = -0.2 + i.to_double() / (n_pts - 1).to_double() * 1.0
      let cur = amp * @math.exp(-((e - 0.35) / 0.08) * ((e - 0.35) / 0.08))
      pots.push(e)
      curs.push(cur)
    }
    for i = n_pts - 2; i >= 0; i = i - 1 {
      let e = -0.2 + i.to_double() / (n_pts - 1).to_double() * 1.0
      let cur = -amp * @math.exp(-((e - 0.25) / 0.08) * ((e - 0.25) / 0.08))
      pots.push(e)
      curs.push(cur)
    }
    @electrochem.CvScan::new(pots, curs, rate)
  }
  let cv_svg = @plot.render_cv_svg(
    [
      ("10 mV s^{-1}", make_cv(0.01)),
      ("25 mV s^{-1}", make_cv(0.025)),
      ("50 mV s^{-1}", make_cv(0.05)),
    ],
    title="Redox CV",
  )
  assert_true(cv_svg.contains("10 mV"))
  assert_true(cv_svg.contains("50 mV"))

  let taf_j : Array[Double] = []
  let taf_eta : Array[Double] = []
  for i = 0; i < 15; i = i + 1 {
    let lj = -0.5 + i.to_double() * 0.15
    let j = @math.pow(10.0, lj)
    let eta = 0.18 + 0.060 * lj
    taf_j.push(j)
    taf_eta.push(eta)
  }
  let taf_fit = @electrochem.fit_tafel(taf_eta, taf_j)
  let taf_svg = @plot.render_tafel_svg(
    taf_eta,
    taf_j,
    taf_fit,
    title="HER Tafel Plot",
  )
  assert_true(taf_svg.contains("mV dec"))

  // 5. Optics: Tauc bandgap plot
  let n_opt = 90
  let opt_e : Array[Double] = []
  let opt_a : Array[Double] = []
  for i = 0; i < n_opt; i = i + 1 {
    let e = 2.4 + i.to_double() * 0.02
    let a = if e > 3.20 {
      2500.0 * @math.pow(e - 3.20, 0.5) / e
    } else {
      20.0 * @math.exp((e - 3.20) / 0.06)
    }
    opt_e.push(e)
    opt_a.push(a)
  }
  let tauc_res = @optics.fit_tauc_bandgap(
    opt_e,
    opt_a,
    transition=@optics.DirectAllowed,
    e_min_ev=3.30,
    e_max_ev=3.95,
  )
  let tauc_svg = @plot.render_tauc_svg(tauc_res, title="TiO_{2} Tauc Plot")
  assert_true(tauc_svg.contains("Photon Energy"))
  assert_true(tauc_svg.contains("eV"))

  // 6. Thermal: TGA/DTG & DSC (peak + Tg)
  let n_tga = 100
  let tga_t : Array[Double] = []
  let tga_m : Array[Double] = []
  for i = 0; i < n_tga; i = i + 1 {
    let tc = 50.0 + i.to_double() * 6.5
    let step1 = 22.0 / (1.0 + @math.exp(-(tc - 220.0) / 14.0))
    let step2 = 34.0 / (1.0 + @math.exp(-(tc - 480.0) / 16.0))
    tga_t.push(tc)
    tga_m.push(100.0 - step1 - step2)
  }
  let tga_curve = @thermal.TgaCurve::new(tga_t, tga_m, heating_rate_k_min=10.0)
  let tga_res = @thermal.analyze_tga(tga_curve)
  let tga_svg = @plot.render_tga_svg(tga_curve, tga_res, title="TGA / DTG")
  assert_true(tga_svg.contains("Mass (%)"))
  assert_true(tga_svg.contains("DTG"))

  let n_dsc = 120
  let dsc_t : Array[Double] = []
  let dsc_q : Array[Double] = []
  for i = 0; i < n_dsc; i = i + 1 {
    let tc = 40.0 + i.to_double() * 2.0
    let tg_step = 0.25 / (1.0 + @math.exp(-(tc - 105.0) / 3.5))
    let melt_pk = 2.4 * @math.exp(-((tc - 210.0) / 7.5) * ((tc - 210.0) / 7.5))
    dsc_t.push(tc)
    dsc_q.push(0.2 + tg_step + melt_pk)
  }
  let dsc_curve = @thermal.DscCurve::new(
    dsc_t,
    dsc_q,
    heating_rate_k_min=10.0,
    endo_up=true,
  )
  let dsc_tg = @thermal.analyze_glass_transition(dsc_curve, 75.0, 135.0)
  let dsc_pk = @thermal.analyze_dsc_peak(dsc_curve, 175.0, 245.0)
  let dsc_svg = @plot.render_dsc_svg(
    dsc_curve,
    peak=dsc_pk,
    tg=dsc_tg,
    title="Polymer DSC",
  )
  assert_true(dsc_svg.contains("Heat Flow"))
  assert_true(dsc_svg.contains("J g"))

  // 7. Mechanics: Stress-strain & directional Young's modulus polar plot
  let ss_e : Array[Double] = []
  let ss_s : Array[Double] = []
  for i = 0; i <= 80; i = i + 1 {
    let eps = i.to_double() * 0.0015
    let sig = if eps <= 0.004 {
      200000.0 * eps
    } else {
      let ep = eps - 0.004
      800.0 + 380.0 * @math.pow(ep / 0.08, 0.35) - 900.0 * ep * ep
    }
    ss_e.push(eps)
    ss_s.push(sig)
  }
  let ss_curve = @mechanics.StressStrainCurve::new(ss_e, ss_s)
  let ss_props = @mechanics.analyze_tensile(ss_curve, elastic_max_strain=0.0035)
  let ss_svg = @plot.render_stress_strain_svg(
    ss_curve,
    ss_props,
    title="Alloy Tensile Curve",
  )
  assert_true(ss_svg.contains("Engineering Strain"))
  assert_true(ss_svg.contains("UTS"))

  let cu_c = @mechanics.ElasticTensor::cubic(168.4, 121.4, 75.4)
  let (pol_ang, pol_e) = cu_c.young_polar_slice(
    @crystal.Vec3::new(1.0, 0.0, 0.0),
    @crystal.Vec3::new(0.0, 1.0, 0.0),
    n_angles=72,
  )
  let pol_svg = @plot.render_elastic_polar_svg(
    pol_ang,
    pol_e,
    plane_label="(001)",
    title="Cu Young's Modulus",
  )
  assert_true(pol_svg.contains("(001)"))
  assert_true(pol_svg.contains("GPa"))

  // 8. Sorption: N2 Isotherm + BET + BJH
  let iso_p : Array[Double] = [
    0.02, 0.05, 0.08, 0.12, 0.16, 0.20, 0.25, 0.30, 0.40, 0.50, 0.60, 0.68, 0.74,
    0.80, 0.86, 0.92, 0.96,
  ]
  let iso_n : Array[Double] = [
    2.1, 3.0, 3.55, 4.10, 4.58, 5.05, 5.65, 6.30, 7.6, 9.2, 11.4, 15.8, 21.2, 24.0,
    25.4, 26.5, 27.6,
  ]
  let iso = @sorption.Isotherm::new(iso_p, iso_n)
  let bet_res = @sorption.fit_bet(iso, p_min=0.05, p_max=0.30)
  let iso_svg = @plot.render_isotherm_svg(
    iso,
    bet=bet_res,
    title="SBA-15 N_{2} Isotherm",
  )
  assert_true(iso_svg.contains("BET"))
  let bjh_res = @sorption.bjh_pore_distribution(iso)
  let bjh_svg = @plot.render_bjh_svg(bjh_res, title="BJH Mesopore PSD")
  assert_true(bjh_svg.contains("Pore Diameter"))

  // 9. Discovery: Multi-objective Pareto frontier
  let objs : Array[Array[Double]] = [
    [0.85, 0.20],
    [0.72, 0.45],
    [0.55, 0.72],
    [0.32, 0.88],
    [0.18, 0.94],
    [0.40, 0.35],
    [0.50, 0.42],
    [0.25, 0.55],
    [0.62, 0.30],
    [0.45, 0.60],
  ]
  let labels : Array[String] = [
    "C1", "C2", "C3", "C4", "C5", "C6", "C7", "C8", "C9", "C10",
  ]
  let pareto_res = @discovery.extract_pareto_front(
    objs,
    labels,
    maximize=[true, true],
    ref_point=[0.0, 0.0],
  )
  let pareto_svg = @plot.render_pareto_svg(
    objs,
    pareto_res,
    x_label="Conductivity (S cm^{-1})",
    y_label="Stability (eV)",
    title="Materials Pareto Front",
  )
  assert_true(pareto_svg.contains("HV ="))
  assert_true(pareto_svg.contains("Conductivity"))

  // 10. Compose multi-panel figure with ALL 11 new FigurePanel variants & verify PDF + PNG exports!
  let multi_v02 = @plot.compose_figure_svg(
    [
      @plot.BinaryHullPanel(bin_pd, "Li–O Hull"),
      @plot.TernaryPhasePanel(tern_pd, "Li–Fe–O Ternary"),
      @plot.PourbaixPanel(pbx_grid, "Fe–H_{2}O Pourbaix"),
      @plot.DqdvPanel(dqdv, "d*{Q}/d*{V}"),
      @plot.TafelPanel(taf_eta, taf_j, taf_fit, "HER Tafel"),
      @plot.TaucPanel(tauc_res, "TiO_{2} Tauc"),
      @plot.TgaPanel(tga_curve, tga_res, "TGA / DTG"),
      @plot.StressStrainPanel(ss_curve, ss_props, "Tensile"),
      @plot.ElasticPolarPanel(pol_ang, pol_e, "(001)", "Cu E(θ)"),
      @plot.BjhPanel(bjh_res, "BJH PSD"),
      @plot.ParetoPanel(
        objs, pareto_res, "Conductivity", "Stability", "Pareto Front",
      ),
    ],
    cols=3,
    preset=@plot.Custom(183.0, 210.0),
  )
  assert_true(multi_v02.contains(">a</text>"))
  assert_true(multi_v02.contains(">k</text>"))
  let v02_pdf = @plot.export_pdf(multi_v02)
  assert_true(v02_pdf.length() > 4000)
  assert_eq(v02_pdf[0], b'%')
  assert_eq(v02_pdf[1], b'P')
  assert_eq(v02_pdf[2], b'D')
  assert_eq(v02_pdf[3], b'F')

  let v02_png = @plot.export_png(multi_v02, dpi=96)
  assert_true(v02_png.length() > 4000)
  assert_eq(v02_png[0], b'\x89')
  assert_eq(v02_png[1], b'P')
  assert_eq(v02_png[2], b'N')
  assert_eq(v02_png[3], b'G')
}

///|
test "v02_species_markup and v02_species_markup_with_charge handle oxyanions, cations, and hyphens" {
  assert_eq(@plot.v02_species_markup("HFeO2-"), "HFeO_{2}^{-}")
  assert_eq(@plot.v02_species_markup("Fe-oxide"), "Fe-oxide")
  assert_eq(@plot.v02_species_markup("Fe2+"), "Fe^{2+}")
  assert_eq(@plot.v02_species_markup("Fe3+"), "Fe^{3+}")
  assert_eq(@plot.v02_species_markup("SO42-"), "SO_{4}^{2-}")
  assert_eq(@plot.v02_species_markup("FeO42-"), "FeO_{4}^{2-}")
  assert_eq(@plot.v02_species_markup("Fe2O3"), "Fe_{2}O_{3}")
  assert_eq(@plot.v02_species_markup("Cr2O72-"), "Cr_{2}O_{7}^{2-}")
  assert_eq(@plot.v02_species_markup("H+"), "H^{+}")
  assert_eq(@plot.v02_species_markup("OH-"), "OH^{-}")
  assert_eq(@plot.v02_species_markup("VO^2+"), "VO^{2+}")

  assert_eq(@plot.v02_species_markup_with_charge("HFeO2-", -1), "HFeO_{2}^{-}")
  assert_eq(@plot.v02_species_markup_with_charge("SO42-", -2), "SO_{4}^{2-}")
  assert_eq(@plot.v02_species_markup_with_charge("FeO42-", -2), "FeO_{4}^{2-}")
  assert_eq(@plot.v02_species_markup_with_charge("Fe-oxide", 0), "Fe-oxide")
  assert_eq(@plot.v02_species_markup_with_charge("VO2+", 2), "VO^{2+}")
  assert_eq(@plot.v02_species_markup_with_charge("VO2+", 1), "VO_{2}^{+}")

  // Verify Pourbaix SVG renders oxyanions with subscripted stoichiometry and superscripted charge
  let pbx_oxy = @thermo.compute_pourbaix_diagram(
    [
      @thermo.PourbaixSpecies::new("Fe", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
      @thermo.PourbaixSpecies::new(
        "HFeO2-",
        "HFeO2-",
        false,
        -1,
        -3.93,
        1.0,
        2.0,
        1.0,
        log10_conc=-6.0,
      ),
      @thermo.PourbaixSpecies::new(
        "FeO42-",
        "FeO42-",
        false,
        -2,
        -4.84,
        1.0,
        4.0,
        0.0,
        log10_conc=-6.0,
      ),
    ],
    ph_min=8.0,
    ph_max=14.0,
    n_ph=25,
    e_min_v=-1.2,
    e_max_v=1.8,
    n_e=25,
  )
  let pbx_oxy_svg = @plot.render_pourbaix_svg(pbx_oxy)
  assert_true(pbx_oxy_svg.contains(@plot.render_sci_text("HFeO_{2}^{-}")))
  assert_true(pbx_oxy_svg.contains(@plot.render_sci_text("FeO_{4}^{2-}")))
  assert_true(!pbx_oxy_svg.contains(">42-<"))
}

///|
test "binary/ternary phase diagram renderers validate element count and Pourbaix validates grid" {
  // Unary, binary, ternary, and quaternary phase diagrams
  let unary_pd = @thermo.PhaseDiagram::build([
    @thermo.PhaseEntry::new("Fe", "Fe", -8.30),
  ])
  let binary_pd = @thermo.PhaseDiagram::build([
    @thermo.PhaseEntry::new("Li", "Li", -1.90),
    @thermo.PhaseEntry::new("O2", "O", -4.95),
    @thermo.PhaseEntry::new("Li2O", "Li2O", -4.75),
  ])
  let ternary_pd = @thermo.PhaseDiagram::build([
    @thermo.PhaseEntry::new("Li", "Li", -1.90),
    @thermo.PhaseEntry::new("Fe", "Fe", -8.30),
    @thermo.PhaseEntry::new("O2", "O", -4.95),
    @thermo.PhaseEntry::new("LiFeO2", "LiFeO2", -6.95),
  ])
  let quat_pd = @thermo.PhaseDiagram::build([
    @thermo.PhaseEntry::new("Li", "Li", 0.0),
    @thermo.PhaseEntry::new("Ni", "Ni", 0.0),
    @thermo.PhaseEntry::new("Mn", "Mn", 0.0),
    @thermo.PhaseEntry::new("O", "O", 0.0),
    @thermo.PhaseEntry::new("Li2NiMnO4", "Li2NiMnO4", -1.8),
  ])

  // Binary renderer rejects unary, ternary, and quaternary systems
  assert_true(
    (Ok(@plot.render_binary_hull_svg(unary_pd)) catch { e => Err(e) })
    is Err(@plot.InvalidInput(_)),
  )
  assert_true(
    (Ok(@plot.render_binary_hull_svg(ternary_pd)) catch { e => Err(e) })
    is Err(@plot.InvalidInput(_)),
  )
  assert_true(
    (Ok(@plot.render_binary_hull_svg(quat_pd)) catch { e => Err(e) })
    is Err(@plot.InvalidInput(_)),
  )

  // Ternary renderer rejects binary and quaternary systems
  assert_true(
    (Ok(@plot.render_ternary_phase_svg(binary_pd)) catch { e => Err(e) })
    is Err(@plot.InvalidInput(_)),
  )
  assert_true(
    (Ok(@plot.render_ternary_phase_svg(quat_pd)) catch { e => Err(e) })
    is Err(@plot.InvalidInput(_)),
  )

  // Pourbaix renderer rejects degenerate grids (non-increasing bounds or truncated data arrays)
  let sp_min = [
    @thermo.PourbaixSpecies::new("Fe", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
    @thermo.PourbaixSpecies::new("Fe2+", "Fe2+", false, 2, -0.88, 1.0, 0.0, 0.0),
  ]
  let bad_bounds_grid = @thermo.compute_pourbaix_diagram(
    sp_min,
    ph_min=0.0,
    ph_max=14.0,
    n_ph=2,
    e_min_v=-1.0,
    e_max_v=1.0,
    n_e=2,
  )
  bad_bounds_grid.ph_values[1] = bad_bounds_grid.ph_values[0]
  assert_true(
    (Ok(@plot.render_pourbaix_svg(bad_bounds_grid)) catch { e => Err(e) })
    is Err(@plot.InvalidInput(_)),
  )
  let bad_len_grid = @thermo.compute_pourbaix_diagram(
    sp_min,
    ph_min=0.0,
    ph_max=14.0,
    n_ph=2,
    e_min_v=-1.0,
    e_max_v=1.0,
    n_e=2,
  )
  bad_len_grid.dominant_index.clear()
  assert_true(
    (Ok(@plot.render_pourbaix_svg(bad_len_grid)) catch { e => Err(e) })
    is Err(@plot.InvalidInput(_)),
  )
}

///|
test "Pourbaix half-cell alignment, temperature-dependent water lines, and nA microelectrode CV" {
  // 1. Half-cell alignment on 3x3 Pourbaix grid:
  // Construct two pH-only (n_e = 0) species switching at pH ~ 3.5 so ix=0 (pH=0) is species 0
  // and ix=1,2 (pH=7,14) are species 1 across every E row.
  // For NatureSingle (width_pt = 89 * 2.834645669291339 = 252.28346, rect.x = 36.0, rect.w = 206.28346):
  // Half-cell boundary between ix=0 and ix=1 is at rect.x + 0.25 * rect.w = 87.57 (NOT 104.76!).
  let grid_align = @thermo.compute_pourbaix_diagram(
    [
      @thermo.PourbaixSpecies::new("Fe", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
      @thermo.PourbaixSpecies::new("FeO", "FeO", true, 0, -2.04, 1.0, 1.0, 0.0),
    ],
    ph_min=0.0,
    ph_max=14.0,
    n_ph=3,
    e_min_v=-1.0,
    e_max_v=1.0,
    n_e=3,
  )
  // Verify ix=0 -> 0 and ix=1,2 -> 1 in every row (or force explicitly on the array):
  for iy = 0; iy < 3; iy = iy + 1 {
    grid_align.dominant_index[iy * 3 + 0] = 0
    grid_align.dominant_index[iy * 3 + 1] = 1
    grid_align.dominant_index[iy * 3 + 2] = 1
  }
  let align_svg = @plot.render_pourbaix_svg(
    grid_align,
    preset=@plot.NatureSingle,
    show_water_lines=false,
  )
  assert_true(align_svg.contains("x1=\"87.57\""))
  assert_true(!align_svg.contains("x1=\"104.76\""))

  // 2. Temperature-dependent water OER/HER lines differ between 298.15 K and 373.15 K
  let sp = [
    @thermo.PourbaixSpecies::new("Fe", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
    @thermo.PourbaixSpecies::new(
      "Fe2+",
      "Fe2+",
      false,
      2,
      -0.88,
      1.0,
      0.0,
      0.0,
      log10_conc=-6.0,
    ),
  ]
  let g_298 = @thermo.compute_pourbaix_diagram(
    sp,
    n_ph=11,
    n_e=11,
    temp_k=298.15,
  )
  let g_373 = @thermo.compute_pourbaix_diagram(
    sp,
    n_ph=11,
    n_e=11,
    temp_k=373.15,
  )
  let svg_298 = @plot.render_pourbaix_svg(g_298, show_water_lines=true)
  let svg_373 = @plot.render_pourbaix_svg(g_373, show_water_lines=true)
  assert_true(svg_298 != svg_373)

  // 3. nA-scale microelectrode CV (±5e-9 A) renders with nA units and non-collapsed vertical span
  let n_pts = 60
  let pots : Array[Double] = []
  let curs : Array[Double] = []
  let amp_a = 5.0e-9 // 5 nA
  for i = 0; i < n_pts; i = i + 1 {
    let e = -0.2 + i.to_double() / (n_pts - 1).to_double() * 1.0
    let cur = amp_a * @math.exp(-((e - 0.35) / 0.08) * ((e - 0.35) / 0.08))
    pots.push(e)
    curs.push(cur)
  }
  for i = n_pts - 2; i >= 0; i = i - 1 {
    let e = -0.2 + i.to_double() / (n_pts - 1).to_double() * 1.0
    let cur = -amp_a * @math.exp(-((e - 0.25) / 0.08) * ((e - 0.25) / 0.08))
    pots.push(e)
    curs.push(cur)
  }
  let nano_cv = @electrochem.CvScan::new(pots, curs, 0.05)
  let nano_svg = @plot.render_cv_svg(
    [("50 mV s^{-1}", nano_cv)],
    title="Microelectrode nA CV",
  )
  assert_true(nano_svg.contains("nA"))
  // Verify the rendered polyline has substantial vertical spread (> 40 pt, not collapsed flat)
  let marker = "<polyline points=\""
  let chars = nano_svg.to_array()
  let mchars = marker.to_array()
  let mut pts_start : Int32 = -1
  for i = 0; i + mchars.length() <= chars.length(); i = i + 1 {
    let mut ok = true
    for j = 0; j < mchars.length(); j = j + 1 {
      if chars[i + j] != mchars[j] {
        ok = false
        break
      }
    }
    if ok {
      pts_start = i + mchars.length()
      break
    }
  }
  assert_true(pts_start > 0)
  let mut pts_end = pts_start
  while pts_end < chars.length() && chars[pts_end] != '"' {
    pts_end += 1
  }
  let pts_buf = StringBuilder()
  for i = pts_start; i < pts_end; i = i + 1 {
    pts_buf.write_char(chars[i])
  }
  let pts_str = pts_buf.to_string()
  let mut y_min_px = 1.0e9
  let mut y_max_px = -1.0e9
  for tok in pts_str.split(" ") {
    if tok.is_empty() {
      continue
    }
    let parts : Array[StringView] = []
    for p in tok.split(",") {
      parts.push(p)
    }
    if parts.length() == 2 {
      let yv = @string.parse_double(parts[1])
      if yv < y_min_px {
        y_min_px = yv
      }
      if yv > y_max_px {
        y_max_px = yv
      }
    }
  }
  assert_true(y_max_px - y_min_px > 40.0)
}

///|
test "render_pourbaix_svg handles 12-species uniform grid and non-convex/non-uniform fallback" {
  // 1. Uniform 12-species grid (exercises O(1) uniform centroid snap)
  let species = plot_bench_pourbaix_12_species()
  let grid = @thermo.compute_pourbaix_diagram(
    species,
    ph_min=0.0,
    ph_max=14.0,
    n_ph=40,
    e_min_v=-2.0,
    e_max_v=2.0,
    n_e=40,
    temp_k=298.15,
  )
  let svg_u = @plot.render_pourbaix_svg(grid, title="Fe–H_{2}O 12-species")
  assert_true(svg_u.contains("<svg"))
  assert_true(svg_u.contains("</svg>"))
  assert_true(svg_u.contains("<rect "))
  assert_true(svg_u.contains("<line "))

  // 2. Synthetic non-convex ring + non-uniform pH spacing (exercises single-pass O(nx*ny) fallback)
  let ring_species = [
    @thermo.PourbaixSpecies::new("Core", "Fe", true, 0, 0.0, 1.0, 0.0, 0.0),
    @thermo.PourbaixSpecies::new("Ring", "Fe2+", false, 2, -0.88, 1.0, 0.0, 0.0),
  ]
  let ring_grid = @thermo.compute_pourbaix_diagram(
    ring_species,
    ph_min=0.0,
    ph_max=14.0,
    n_ph=10,
    e_min_v=-2.0,
    e_max_v=2.0,
    n_e=10,
    temp_k=298.15,
  )
  let nx = ring_grid.nx_ph
  let ny = ring_grid.ny_e
  let non_unif_ph : Array[Double] = [
    0.0, 0.5, 1.2, 2.5, 4.0, 6.0, 8.5, 10.5, 12.2, 14.0,
  ]
  for ix = 0; ix < nx; ix = ix + 1 {
    ring_grid.ph_values[ix] = non_unif_ph[ix]
  }
  for iy = 0; iy < ny; iy = iy + 1 {
    for ix = 0; ix < nx; ix = ix + 1 {
      let in_ring = iy >= 1 &&
        iy <= 8 &&
        ix >= 1 &&
        ix <= 8 &&
        (iy == 1 || iy == 8 || ix == 1 || ix == 8)
      ring_grid.dominant_index[iy * nx + ix] = if in_ring { 1 } else { 0 }
    }
  }
  let svg_ring = @plot.render_pourbaix_svg(ring_grid, show_water_lines=false)
  assert_true(svg_ring.contains("Core"))
  assert_true(svg_ring.contains("Ring"))
}

///|
test "render_crystal_structure_svg renders coplanar square-planar coordination polyhedra" {
  let lat = @crystal.Lattice::from_parameters(8.0, 8.0, 8.0, 90.0, 90.0, 90.0)
  let sg = @crystal.SpaceGroup::from_number(1)
  let sites : Array[@crystal.Site] = [
    @crystal.Site::single("Cu1", "Cu", @crystal.Vec3::new(0.5, 0.5, 0.5)),
    @crystal.Site::single("O1", "O", @crystal.Vec3::new(0.75, 0.5, 0.5)),
    @crystal.Site::single("O2", "O", @crystal.Vec3::new(0.25, 0.5, 0.5)),
    @crystal.Site::single("O3", "O", @crystal.Vec3::new(0.5, 0.75, 0.5)),
    @crystal.Site::single("O4", "O", @crystal.Vec3::new(0.5, 0.25, 0.5)),
  ]
  let sq_planar = @crystal.CrystalStructure::new(
    "CuO4 square planar", lat, sg, sites,
  )
  let svg = @plot.render_crystal_structure_svg(
    sq_planar,
    config=@plot.CrystalPlotConfig::default(title="CuO_{4} square planar", polyhedra=[
      @plot.PolyhedronSpec::new("Cu", "O", 2.2),
    ]),
  )
  assert_true(svg.contains("<polygon"))
  assert_true(svg.contains("</svg>"))
}
