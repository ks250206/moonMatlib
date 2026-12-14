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
        'Pure MoonBit materials science library for crystallography, XRD/Rietveld/RSM/PDF, XPS, XAFS, XRR/NRR, TEM, AFM, SEM, EIS, Raman, and Nature/ACS publication plotting.',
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
          label: 'Spectroscopy & Electrochemistry',
          translations: { ja: '分光・電気化学' },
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
              label: 'eis — Impedance, CNLS, Lin-KK & DRT',
              translations: { ja: 'eis — 電気化学インピーダンス（EIS / DRT）' },
              slug: 'reference/eis',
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
