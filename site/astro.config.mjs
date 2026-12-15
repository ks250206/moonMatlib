import { defineConfig } from 'astro/config';
import starlight from '@astrojs/starlight';
import remarkMath from 'remark-math';
import rehypeKatex from 'rehype-katex';

export default defineConfig({
  site: 'https://ks250206.github.io',
  base: '/moonMatlib',
  markdown: {
    remarkPlugins: [remarkMath],
    rehypePlugins: [rehypeKatex],
  },
  integrations: [
    starlight({
      title: 'moonMatlib',
      description:
        'Pure MoonBit materials science library (v0.2.0): composition & descriptors, N-D phase diagrams/Pourbaix/Ellingham, crystallography, XRD/Rietveld/RSM/PDF, XRR/NRR, TEM, XPS, XAFS, Raman, optics/TMM, EIS, electrochemistry, TGA/DSC, elasticity/tensile, BET/BJH sorption, AFM, SEM, Bayesian discovery, and Nature/ACS publication plotting.',
      defaultLocale: 'root',
      locales: {
        root: {
          label: 'English',
          lang: 'en',
        },
        ja: {
          label: '日本語',
          lang: 'ja',
        },
      },
      social: [
        {
          icon: 'github',
          label: 'GitHub',
          href: 'https://github.com/ks250206/moonMatlib',
        },
      ],
      customCss: ['katex/dist/katex.min.css', './src/styles/custom.css'],
      sidebar: [
        {
          label: 'Getting Started',
          translations: { ja: 'はじめに' },
          items: [
            {
              label: 'Introduction & Quick Start',
              translations: { ja: 'クイックスタート・導入ガイド' },
              slug: 'guides/getting-started',
            },
            {
              label: 'Practical Workflows & Recipes',
              translations: { ja: '実践ワークフロー・レシピ集' },
              slug: 'guides/workflows',
            },
            {
              label: 'Conventions, Units & Architecture',
              translations: { ja: '単位・規約・エラー処理・アーキテクチャ' },
              slug: 'guides/architecture',
            },
          ],
        },
        {
          label: 'Composition, Thermodynamics & Discovery',
          translations: { ja: '組成・熱力学・材料探索' },
          items: [
            {
              label: 'composition — Formulas, Stoichiometry & Descriptors',
              translations: { ja: 'composition — 化学組成・酸化数・記述子' },
              slug: 'reference/composition',
            },
            {
              label: 'thermo — N-D Phase Diagrams, Pourbaix & Ellingham',
              translations: { ja: 'thermo — 相図・Pourbaix・Ellingham 図' },
              slug: 'reference/thermo',
            },
            {
              label: 'discovery — Featurizers, GP Bayesian Opt & Pareto',
              translations: { ja: 'discovery — 記述子・ベイズ最適化・パレート探索' },
              slug: 'reference/discovery',
            },
          ],
        },
        {
          label: 'Diffraction & Structure',
          translations: { ja: '結晶構造・回折' },
          items: [
            {
              label: 'crystal — Space Groups, Wyckoff, ADP, DFT I/O',
              translations: { ja: 'crystal — 空間群・Wyckoff・ADP・DFT入出力' },
              slug: 'reference/crystal',
            },
            {
              label: 'xrd — Rietveld, Le Bail, RSM, PDF & W-H',
              translations: { ja: 'xrd — リートベルト・Le Bail・RSM・PDF' },
              slug: 'reference/xrd',
            },
            {
              label: 'xrr — Parratt XRR & NRR Reflectometry',
              translations: { ja: 'xrr — Parratt XRR / NRR 反射率解析' },
              slug: 'reference/xrr',
            },
            {
              label: 'tem — Electron Diffraction (SAED) & Stereogram',
              translations: { ja: 'tem — 電子回折（SAED）・ステレオ投影' },
              slug: 'reference/tem',
            },
          ],
        },
        {
          label: 'Spectroscopy & Optics',
          translations: { ja: '分光・光学' },
          items: [
            {
              label: 'xps — X-ray Photoelectron Spectroscopy',
              translations: { ja: 'xps — X線光電子分光（XPS）' },
              slug: 'reference/xps',
            },
            {
              label: 'xafs — Athena / Artemis XANES & EXAFS',
              translations: { ja: 'xafs — Athena / Artemis 風 XAFS 解析' },
              slug: 'reference/xafs',
            },
            {
              label: 'raman — Raman & FTIR Deconvolution',
              translations: { ja: 'raman — ラマン分光・デコンボリューション' },
              slug: 'reference/raman',
            },
            {
              label: 'optics — Tauc Bandgap, TMM & Kramers–Kronig',
              translations: { ja: 'optics — Tauc 光学バンドギャップ・TMM・KK変換' },
              slug: 'reference/optics',
            },
          ],
        },
        {
          label: 'Electrochemistry, Thermal, Mechanics & Sorption',
          translations: { ja: '電気化学・熱分析・力学・吸着' },
          items: [
            {
              label: 'eis — Impedance, CNLS, Lin-KK & DRT',
              translations: { ja: 'eis — 電気化学インピーダンス（EIS / DRT）' },
              slug: 'reference/eis',
            },
            {
              label: 'electrochem — Battery Cycling, dQ/dV, CV, GITT & Tafel',
              translations: { ja: 'electrochem — 充放電・dQ/dV・CV・GITT・Tafel' },
              slug: 'reference/electrochem',
            },
            {
              label: 'thermal — TGA/DTG, DSC, Tg & Kissinger/FWO/KAS',
              translations: { ja: 'thermal — TGA/DTG・DSC・Tg・熱分解速度論' },
              slug: 'reference/thermal',
            },
            {
              label: 'mechanics — Elastic Tensors, VRH, Debye & Tensile',
              translations: { ja: 'mechanics — 弾性テンソル・VRH・Debye・引張試験' },
              slug: 'reference/mechanics',
            },
            {
              label: 'sorption — BET, BJH, t-Plot, DR & Gas Isotherms',
              translations: { ja: 'sorption — BET・BJH・t-プロット・吸着等温線' },
              slug: 'reference/sorption',
            },
          ],
        },
        {
          label: 'Microscopy & Publication Plots',
          translations: { ja: '顕微鏡画像解析・論文図出力' },
          items: [
            {
              label: 'afm — AFM Surface Metrology',
              translations: { ja: 'afm — AFM 表面形状・粗さ解析' },
              slug: 'reference/afm',
            },
            {
              label: 'sem — SEM Particle & ASTM Grain Size',
              translations: { ja: 'sem — SEM 粒径分布・ASTM 結晶粒度' },
              slug: 'reference/sem',
            },
            {
              label: 'plot — Nature / ACS Figures & Multi-Format Export',
              translations: { ja: 'plot — Nature / ACS 論文品質プロット' },
              slug: 'reference/plot',
            },
          ],
        },
      ],
    }),
  ],
});
