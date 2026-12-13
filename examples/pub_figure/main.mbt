///|
/// Deterministic Box-Muller pseudo-random Gaussian noise generator for realistic synthetic spectra.
fn pseudo_noise(seed_in : Int64) -> (Double, Int64) {
  let s1 = (seed_in * 6364136223846793005L + 1442695040888963407L) &
    0x7FFFFFFFFFFFFFFFL
  let s2 = (s1 * 6364136223846793005L + 1442695040888963407L) &
    0x7FFFFFFFFFFFFFFFL
  let u1 = (s1.to_double() / 9223372036854775807.0).max(1.0e-9)
  let u2 = s2.to_double() / 9223372036854775807.0
  let z = (-2.0 * @math.ln(u1)).sqrt() * @math.cos(2.0 * @math.PI * u2)
  (z, s2)
}

///|
fn add_poisson_like_noise(
  y : Array[Double],
  seed_init : Int64,
  scale : Double,
) -> Array[Double] {
  let mut seed = seed_init
  let out = Array::make(y.length(), 0.0)
  for i = 0; i < y.length(); i = i + 1 {
    let (z, next_s) = pseudo_noise(seed)
    seed = next_s
    let sigma = (if y[i] > 1.0 { y[i] } else { 1.0 }).sqrt() * scale
    let v = y[i] + z * sigma
    out[i] = if v > 0.0 { v } else { 0.0 }
  }
  out
}

///|
fn main {
  try {
    // === Panel a: Multi-phase P25 TiO2 (70 wt.% Anatase + 30 wt.% Rutile) Rietveld ===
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
    let true_scales = @xrd.scales_from_weight_fractions(
      [anatase, rutile],
      [70.0, 30.0],
      total_intensity_scale=0.14,
    )
    let prof_an = @xrd.ProfileParams::pseudo_voigt(
      u=0.01,
      v=0.0,
      w=0.055,
      eta0=0.45,
    )
    let prof_ru = @xrd.ProfileParams::pseudo_voigt(
      u=0.01,
      v=0.0,
      w=0.045,
      eta0=0.50,
    )
    let grid = @xrd.two_theta_grid(20.0, 72.0, 0.08)
    let cfg = @xrd.DiffractionConfig::default(
      radiation=@xrd.CuKa,
      two_theta_min=18.0,
      two_theta_max=76.0,
    )
    let true_bg = @xrd.BackgroundParams::chebyshev([320.0, -70.0, 28.0])
    let (clean_y, _) = @xrd.simulate_multiphase(
      [
        @xrd.PhaseSpec::new(
          "Anatase",
          anatase,
          prof_an,
          initial_scale=true_scales[0],
        ),
        @xrd.PhaseSpec::new(
          "Rutile",
          rutile,
          prof_ru,
          initial_scale=true_scales[1],
        ),
      ],
      grid,
      cfg,
      background=true_bg,
      zero_shift=0.04,
    )
    let obs_y = add_poisson_like_noise(clean_y, 20261213L, 1.0)
    let init_scales = @xrd.scales_from_weight_fractions(
      [anatase, rutile],
      [55.0, 45.0],
      total_intensity_scale=0.12,
    )
    let mp_res = @xrd.refine_multiphase_rietveld(
      [
        @xrd.PhaseSpec::new(
          "Anatase",
          anatase,
          prof_an,
          initial_scale=init_scales[0],
          refine_lattice=true,
        ),
        @xrd.PhaseSpec::new(
          "Rutile",
          rutile,
          prof_ru,
          initial_scale=init_scales[1],
          refine_lattice=true,
        ),
      ],
      grid,
      obs_y,
      cfg,
      @xrd.BackgroundParams::chebyshev([280.0, 0.0, 0.0]),
      initial_zero_shift=0.0,
      refine_zero_shift=true,
      refine_background=true,
    )

    // === Panel b: TiO2 Ti 2p XPS (Ti4+ main doublet + Ti3+ defect doublet + Shirley) ===
    let be = @xps.binding_energy_grid(453.0, 469.0, 0.08)
    let n_be = be.length()
    let true_ti : Array[@xps.PeakSpec] = []
    @xps.add_spin_orbit_doublet(
      true_ti,
      "Ti4+ 2p3/2",
      "Ti4+ 2p1/2",
      458.65,
      14000.0,
      1.05,
      5.72,
      @xps.DOUBLET_RATIO_P,
      shape=@xps.Voigt,
      mixing=0.35,
      fwhm_ratio=1.35,
    )
    @xps.add_spin_orbit_doublet(
      true_ti,
      "Ti3+ 2p3/2",
      "Ti3+ 2p1/2",
      456.85,
      2600.0,
      1.20,
      5.60,
      @xps.DOUBLET_RATIO_P,
      shape=@xps.Voigt,
      mixing=0.35,
      fwhm_ratio=1.30,
    )
    let pure_ti = @xps.simulate_xps(be, true_ti)
    let cum = Array::make(n_be, 0.0)
    for i = 1; i < n_be; i = i + 1 {
      cum[i] = cum[i - 1] +
        0.5 *
        (pure_ti.intensity[i - 1] + pure_ti.intensity[i]) *
        (be[i] - be[i - 1])
    }
    let tot = cum[n_be - 1]
    let clean_ti = Array::makei(n_be, fn(i) {
      850.0 + 1850.0 * (cum[i] / tot) + pure_ti.intensity[i]
    })
    let obs_ti = add_poisson_like_noise(clean_ti, 424242L, 0.9)
    let spec_ti = @xps.XpsSpectrum::new(be, obs_ti, source=@xps.AlKa)

    let init_ti : Array[@xps.PeakSpec] = []
    @xps.add_spin_orbit_doublet(
      init_ti,
      "Ti^{4+} 2p_{3/2}",
      "Ti^{4+} 2p_{1/2}",
      458.5,
      11000.0,
      1.25,
      5.72,
      @xps.DOUBLET_RATIO_P,
      shape=@xps.Voigt,
      mixing=0.35,
      fwhm_ratio=1.35,
    )
    @xps.add_spin_orbit_doublet(
      init_ti,
      "Ti^{3+} 2p_{3/2}",
      "Ti^{3+} 2p_{1/2}",
      456.7,
      2000.0,
      1.35,
      5.60,
      @xps.DOUBLET_RATIO_P,
      shape=@xps.Voigt,
      mixing=0.35,
      fwhm_ratio=1.30,
    )
    let fit_ti = @xps.fit_xps(
      spec_ti,
      init_ti,
      options=@xps.XpsFitOptions::default(
        background=@xps.Shirley,
        endpoint_avg=3,
      ),
    )

    // Compose Nature Double Column (183 mm) 2-panel figure
    let fig = @plot.compose_figure_svg(
      [
        @plot.MultiPhaseRietveld(
          grid,
          obs_y,
          mp_res,
          @plot.XrdPlotConfig::default(
            title="P25 TiO_{2} (Cu K\u03b1)",
            show_hkl_labels=true,
            max_hkl_labels=6,
            show_phase_shading=true,
          ),
        ),
        @plot.XpsFit(
          spec_ti,
          fit_ti,
          @plot.XpsPlotConfig::default(
            title="Ti 2p",
            show_peak_labels=true,
            show_legend=true,
            show_area_percent=true,
          ),
        ),
      ],
      cols=2,
      preset=@plot.NatureDouble,
    )
    // Compose Nature Double Column (183 mm) 4-panel Crystal + TEM + PDF + W-H showcase figure
    let si_struct = @crystal.CrystalStructure::new(
      "Si",
      @crystal.Lattice::cubic(5.431),
      @crystal.SpaceGroup::from_number(227),
      [
        @crystal.Site::single(
          "Si1",
          "Si",
          @crystal.Vec3::new(0.125, 0.125, 0.125),
          b_iso=0.45,
        ),
      ],
    )
    let saed = @tem.simulate_saed(
      si_struct,
      (1, 1, 0),
      config=@tem.SaedConfig::default(
        voltage_kv=200.0,
        g_max=0.95,
        x_ref_hkl=Some((0, 0, 2)),
      ),
    )
    let stereo = @tem.stereographic_projection(
      anatase.lattice,
      (0, 0, 1),
      max_index=2,
    )
    let pdf = @xrd.simulate_pdf(
      rutile,
      config=@xrd.PdfConfig::default(
        r_min=1.2,
        r_max=7.0,
        r_step=0.025,
        q_max=26.0,
        q_damp=0.035,
      ),
    )
    let showcase = @plot.compose_figure_svg(
      [
        @plot.CrystalPanel(
          anatase,
          @plot.CrystalPlotConfig::default(
            title="Anatase TiO_{2} (*{I}4_{1}/*{amd})",
            azimuth_deg=24.0,
            elevation_deg=14.0,
            polyhedra=[@plot.PolyhedronSpec::new("Ti", "O", 2.2)],
          ),
        ),
        @plot.SaedPanel(
          saed,
          @plot.SaedPlotConfig::default(title="Si [110] SAED"),
        ),
        @plot.StereogramPanel(
          stereo,
          @plot.StereogramPlotConfig::default(title="Anatase [001] Stereogram"),
        ),
        @plot.PdfPanel(
          pdf,
          @plot.PdfPlotConfig::default(
            title="Rutile TiO_{2} X-ray PDF",
            q_max_label="*{Q}_{max} = 26 Å^{-1}",
            bond_markers=[
              @plot.PdfBondMarker::new(1.96, "Ti-O"),
              @plot.PdfBondMarker::new(2.96, "Ti-Ti"),
            ],
          ),
        ),
      ],
      cols=2,
      preset=@plot.Custom(183.0, 152.0),
    )

    let args = @env.args()
    if args.length() >= 2 {
      let prefix = args[1]
      @fs.write_string_to_file("\{prefix}.svg", fig)
      @fs.write_bytes_to_file("\{prefix}.pdf", @plot.export_pdf(fig))
      @fs.write_string_to_file("\{prefix}.eps", @plot.export_eps(fig))
      @fs.write_bytes_to_file("\{prefix}.png", @plot.export_png(fig, dpi=240))
      @fs.write_bytes_to_file("\{prefix}.tiff", @plot.export_tiff(fig, dpi=240))
      @fs.write_bytes_to_file("\{prefix}.jpg", @plot.export_jpeg(fig, dpi=240))
      @fs.write_string_to_file("\{prefix}_crystal_tem.svg", showcase)
      @fs.write_bytes_to_file(
        "\{prefix}_crystal_tem.pdf",
        @plot.export_pdf(showcase),
      )
      @fs.write_bytes_to_file(
        "\{prefix}_crystal_tem.png",
        @plot.export_png(showcase, dpi=220),
      )

      // 6-panel Advanced Materials Characterization Suite: XAFS + XRR/SLD + RSM + AFM + EIS + Raman
      let k_g = Array::makei(241, fn(i) { i.to_double() * 0.05 })
      let shs = [
        @xafs.ExafsShell::new("Fe-O", "O", 6.0, 1.98, sigma2=0.0055),
        @xafs.ExafsShell::new("Fe-Fe", "Fe", 4.0, 2.96, sigma2=0.0075),
      ]
      let chi_o = @xafs.simulate_exafs_k(k_g, shs)
      let xafs_fit = @xafs.fit_exafs_kspace(k_g, chi_o, [
        @xafs.ExafsShell::new("Fe-O", "O", 5.4, 2.03, sigma2=0.007),
        @xafs.ExafsShell::new("Fe-Fe", "Fe", 3.5, 2.90, sigma2=0.009),
      ])
      let qz = @xrr.qz_grid(0.012, 0.36, 150)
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
      let r_obs = @xrr.simulate_reflectivity(
        qz,
        amb,
        [film],
        sub,
        background=1.0e-7,
      )
      let xrr_fit = @xrr.fit_reflectivity(
        qz,
        r_obs,
        amb,
        [
          @xrr.Layer::new(
            "TiO2",
            116.0,
            31.0,
            sld_imag=0.5,
            roughness_angstrom=5.0,
          ),
        ],
        sub,
        background=1.0e-7,
      )
      let sld = @xrr.compute_sld_profile(amb, xrr_fit.layers, xrr_fit.substrate)
      let qx_g = @xrd.rsm_q_grid(1.52, 1.65, 52)
      let qz_g = @xrd.rsm_q_grid(4.55, 4.92, 56)
      let p_sub = @xrd.EpitaxialPeakSpec::from_lattice(
        "STO",
        3.905,
        3.905,
        1,
        0,
        3,
        1.0e5,
        fwhm_qx=0.008,
        fwhm_qz=0.012,
      )
      let p_film = @xrd.EpitaxialPeakSpec::from_lattice(
        "BTO",
        3.941,
        4.055,
        1,
        0,
        3,
        3.5e4,
        fwhm_qx=0.018,
        fwhm_qz=0.025,
        mosaic_tilt_deg=0.25,
      )
      let rsm = @xrd.simulate_epitaxial_rsm(
        qx_g,
        qz_g,
        [p_sub, p_film],
        ctr_intensity=600.0,
      )
      let sub_an = @xrd.analyze_rsm_peak(rsm, 1.58, 1.64, 4.78, 4.88, 1, 0, 3)
      let film_an = @xrd.analyze_rsm_peak(rsm, 1.56, 1.62, 4.60, 4.72, 1, 0, 3)
      let strain_ov = @xrd.epitaxial_relaxation(film_an, sub_an, 3.992, 4.036)
      let afm_z = Array::makei(48 * 48, fn(idx) {
        let x = (idx % 48).to_double()
        let y = (idx / 48).to_double()
        // Atomic terraces + nano-islands
        let step_val = if x > 32.0 {
          0.78
        } else if x > 16.0 {
          0.39
        } else {
          0.0
        }
        let isl1 = 1.4 *
          @math.exp(-((x - 10.0) * (x - 10.0) + (y - 16.0) * (y - 16.0)) / 18.0)
        let isl2 = 1.6 *
          @math.exp(-((x - 26.0) * (x - 26.0) + (y - 30.0) * (y - 30.0)) / 22.0)
        let isl3 = 1.2 *
          @math.exp(-((x - 38.0) * (x - 38.0) + (y - 14.0) * (y - 14.0)) / 15.0)
        step_val +
        isl1 +
        isl2 +
        isl3 +
        0.05 * @math.sin(x * 0.6) * @math.cos(y * 0.5)
      })
      let afm_img = @afm.AfmImage::new(48, 48, 600.0, 600.0, afm_z)
      let freqs = @eis.log_freq_grid(0.05, 1.0e5, 55)
      let rp : @eis.RandlesParams = {
        r_s: 12.0,
        r_ct: 75.0,
        q_dl: 2.5e-5,
        alpha_dl: 0.88,
        sigma_w: 14.0,
      }
      let eis_obs = @eis.simulate_circuit(rp.to_circuit(), freqs)
      let eis_fit = @eis.fit_randles(eis_obs, {
        r_s: 10.0,
        r_ct: 65.0,
        q_dl: 2.0e-5,
        alpha_dl: 0.9,
        sigma_w: 12.0,
      })
      let r_grid = @raman.shift_grid(1200.0, 1740.0, 3.0)
      let r_peaks = [
        @raman.RamanPeakSpec::lorentzian("D", 1350.0, 820.0, 46.0),
        @raman.RamanPeakSpec::lorentzian("G", 1582.0, 1500.0, 26.0),
        @raman.RamanPeakSpec::lorentzian("D'", 1620.0, 260.0, 20.0),
      ]
      let r_spec = @raman.simulate_raman(r_grid, r_peaks)
      let r_fit = @raman.fit_raman(r_spec, [
        @raman.RamanPeakSpec::lorentzian("D", 1346.0, 760.0, 52.0),
        @raman.RamanPeakSpec::lorentzian("G", 1585.0, 1400.0, 30.0),
        @raman.RamanPeakSpec::lorentzian("D'", 1618.0, 220.0, 24.0),
      ])
      let suite = @plot.compose_figure_svg(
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
            @plot.RsmPlotConfig::default(
              title="BTO/STO (103) RSM",
              strain_overlay=Some(strain_ov),
            ),
          ),
          @plot.AfmPanel(
            afm_img,
            @plot.AfmPlotConfig::default(title="SrTiO_{3} AFM"),
          ),
          @plot.EisNyquistPanel(
            eis_obs,
            Some(eis_fit.z_calc),
            @plot.EisPlotConfig::default(title="Randles EIS"),
          ),
          @plot.RamanPanel(
            r_spec,
            r_fit,
            @plot.RamanPlotConfig::default(title="Graphene Raman"),
          ),
        ],
        cols=3,
        preset=@plot.Custom(183.0, 122.0),
      )
      @fs.write_string_to_file("\{prefix}_suite.svg", suite)
      @fs.write_bytes_to_file("\{prefix}_suite.pdf", @plot.export_pdf(suite))
      @fs.write_bytes_to_file(
        "\{prefix}_suite.png",
        @plot.export_png(suite, dpi=220),
      )
      println(
        "Exported \{prefix}.{svg,pdf,eps,png,tiff,jpg}, \{prefix}_crystal_tem.{svg,pdf,png}, and \{prefix}_suite.{svg,pdf,png}",
      )
    } else {
      println(fig)
    }
  } catch {
    e => println("ERROR: \{e}")
  }
}
