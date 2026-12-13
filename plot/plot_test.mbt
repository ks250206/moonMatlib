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
