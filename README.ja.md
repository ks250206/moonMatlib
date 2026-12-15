# moonMatlib

<p align="center">
  <strong>C FFI 不要の Pure MoonBit 材料科学・物性解析ライブラリ（v0.3.0）</strong><br/>
  <strong>Native（Linux / macOS / Windows）</strong>・<strong>Wasm-GC</strong>・<strong>Wasm（linear）</strong>・<strong>JavaScript</strong> で同一コードがそのまま動作します。
</p>

<p align="center">
  <a href="https://ks250206.github.io/moonMatlib/ja/">📖 リファレンスブック (日本語)</a> •
  <a href="https://ks250206.github.io/moonMatlib/">📖 Documentation (EN)</a> •
  <a href="README.md">🇺🇸 English README</a>
</p>

<p align="center">
  <a href="https://github.com/ks250206/moonMatlib/actions/workflows/ci.yml">
    <img src="https://github.com/ks250206/moonMatlib/actions/workflows/ci.yml/badge.svg" alt="CI" />
  </a>
  <a href="https://github.com/ks250206/moonMatlib/actions/workflows/pages.yml">
    <img src="https://github.com/ks250206/moonMatlib/actions/workflows/pages.yml/badge.svg" alt="Docs Deploy" />
  </a>
  <a href="LICENSE">
    <img src="https://img.shields.io/badge/license-MIT-blue.svg" alt="MIT License" />
  </a>
</p>

---

## 概要

**moonMatlib** v0.3.0 は、[`ks250206/moonScienceCore@0.4.0`](https://mooncakes.io/docs/ks250206/moonScienceCore) を数値計算基盤とし、化学組成・熱力学相図・結晶構造・回折・分光・光学・電気化学・熱分析・力学・ガス吸着・顕微鏡解析・ベイズ材料探索から Nature / ACS 準拠の論文図作成までを一貫して扱える、**全 19 パッケージ構成**の Pure MoonBit ライブラリです。

> **v0.3.0 の主な変更点:** `ks250206/moonScienceCore@0.4.0` に完全統合し、基盤数値カーネル（`LowerConvexHullND`, `kramers_kronig`, `OnlineLinRegress`, 双対 Gram 行列 `pca`/`StandardScaler`, `parse_xy_columns`, `@complex.Complex`, `@vector.Vec3`, `@matrix.Mat3`, `@units`, `@numeric`, `@roots`, `@interpolate`, `@fft.czt`）を直接委譲することで **2,500 行以上の重複コードを削減**しました。`@crystal.Vec3`・`@eis.Complex` はそれぞれ `@vector.Vec3`・`@complex.Complex` の `pub using` 再エクスポート（`@crystal.wrap_unit`・`@eis.complex_phase_deg` 付属）へ統一されています。
>
> **破壊的変更と移行ガイド（v0.2.0 → v0.3.0）:**
> - `@eis.Complex` は `pub using @complex {type Complex}` となりました：`z.abs()` → `z.norm()`、`z.add/sub/mul/div(w)` → `+`/`-`/`*`/`/`、`z.phase_deg()` → `@eis.complex_phase_deg(z)` へ置き換えてください。
> - `@crystal.Vec3` は `pub using @vector {type Vec3}` となりました：`v.wrap_unit()` → `@crystal.wrap_unit(v)` へ置き換えてください。
> - 公開物理定数（`FARADAY_C_MOL`, `GAS_CONST_J_MOL_K`, `EV_TO_KJ_MOL`）は `moonScienceCore/units` の厳密な CODATA 2018/2022 倍精度値へ統一されました。

<p align="center">
  <img src="site/public/figures/rietveld_xps.svg" alt="Nature Double Column 2パネル図: 多相 TiO2 リートベルト精密化と Ti 2p XPS ダブレット分解" width="100%" />
  <br/>
  <sub><strong>図 1.</strong> Pure MoonBit で直接生成した <code>NatureDouble</code>（183 mm）2 パネル図：P25 TiO<sub>2</sub> 多相リートベルト定量解析 ＋ Ti 2p XPS スピン軌道ダブレット解析。</sub>
</p>

```mermaid
flowchart LR
  comp["composition<br/>化学式 · Shannon · Magpie · 前駆体秤量"]
  thermo["thermo · discovery<br/>N次元凸包 · Pourbaix · ベイズ最適化 · パレート"]
  crystal["crystal<br/>230空間群 · 異方性ADP · CIF/POSCAR/QE"]
  diff["xrd · xrr · tem<br/>リートベルト · RSM · PDF · Parratt · SAED"]
  spec["xps · xafs · raman · optics<br/>各種分光 · Tauc / TMM 光学解析"]
  prop["eis · electrochem · thermal · mechanics · sorption<br/>電池 · 速度論 · TGA/DSC · 弾性/引張 · BET/BJH"]
  micro["afm · sem<br/>表面形状・電子顕微鏡画像解析"]
  plot["plot<br/>Nature/ACS · 全30パネル · SVG/PDF/EPS/PNG/TIFF"]

  comp --> crystal
  comp --> thermo
  crystal --> diff
  crystal --> prop
  crystal --> thermo
  crystal --> plot
  thermo --> plot
  diff --> plot
  spec --> plot
  prop --> plot
  micro --> plot
```

## パッケージ一覧

詳しい API・数式・実行例は **[オンラインリファレンスブック（日本語）](https://ks250206.github.io/moonMatlib/ja/)** をご覧ください。

| パッケージ | 分野 | 主な機能 |
| --- | --- | --- |
| [`composition`](https://ks250206.github.io/moonMatlib/ja/reference/composition/) | 組成・記述子 | 化学式パーサ（ネスト括弧・水和物）、Hill/匿名/マークアップ表記、Shannon イオン半径、酸化数推定、前駆体秤量バランス、Goldschmidt/Bartel ペロブスカイト因子、HEA 記述子、132 次元 Magpie 特徴量 |
| [`thermo`](https://ks250206.github.io/moonMatlib/ja/reference/thermo/) | 熱力学相図 | N 次元凸包安定性（$E_{\text{hull}}$・分解反応・化学ポテンシャル）、大ポテンシャル開放系相図、電池電圧プロファイル、$E$–pH Pourbaix 図、Redlich–Kister 混和ギャップ、Ellingham 図 |
| [`discovery`](https://ks250206.github.io/moonMatlib/ja/reference/discovery/) | 材料探索・ベイズ最適化 | 組成・結晶構造特徴量化、標準化＆PCA、ガウス過程交差検証、プール＆単体空間ベイズ最適化（EI/UCB/PI）、多目的パレートフロント＆ハイパーボリューム |
| [`crystal`](https://ks250206.github.io/moonMatlib/ja/reference/crystal/) | 結晶学 | 全 230 空間群（530 ITC セッティング）・3,467 ワイコフ位置、異方性 ADP ($U_{ij}/\beta_{ij}$)、Niggli 簡約＆P1 空間群自動検出、配位多面体・BVS、`CrystalStructure::composition`、CIF / VASP POSCAR / Quantum ESPRESSO `pw.x` / EXTXYZ 入出力 |
| [`xrd`](https://ks250206.github.io/moonMatlib/ja/reference/xrd/) | 粉末・薄膜 XRD | 単相/多相リートベルト精密化（等方・異方性 $U_{ij}$・Hill–Howard 定量）、Le Bail 分解、Scherrer / Williamson–Hall、2D 逆格子マップ (RSM)、X 線 PDF $G(r)$、XY / XRDML パーサ |
| [`xrr`](https://ks250206.github.io/moonMatlib/ja/reference/xrr/) | XRR / NRR 反射率 | Parratt (1954) 漸化式＋Névot–Croce 界面粗さ、X 線光学定数 $(\delta, \beta)$ ＆ NIST 中性子 SLD、深さ方向 SLD プロファイル、多層膜フィッティング |
| [`tem`](https://ks250206.github.io/moonMatlib/ja/reference/tem/) | 電子回折 | 相対論的電子波長 $\lambda_e(V)$、Mott–Bethe 散乱因子、晶帯軸 SAED シミュレーション（ZOLZ/HOLZ）、ステレオ投影＆ウルフネット |
| [`xps`](https://ks250206.github.io/moonMatlib/ja/reference/xps/) | 光電子分光 | Shirley / Tougaard / 線形バックグラウンド、Voigt / GL / SGL / Doniach–Šunjić 波形、スピン軌道ダブレット拘束フィット、Scofield RSF 定量、XY / VAMAS ISO 14976 |
| [`xafs`](https://ks250206.github.io/moonMatlib/ja/reference/xafs/) | XANES・EXAFS | Athena 風規格化＆ $E_0$ 検出、XANES 線形結合フィット (LCF)、AUTOBK EXAFS 抽出、窓付きフーリエ変換、Artemis 風 $k$ 空間・$R$ 空間マルチシェルフィット |
| [`raman`](https://ks250206.github.io/moonMatlib/ja/reference/raman/) | 振動分光 | Whitaker–Hayes 宇宙線除去、AsLS / SNIP ベースライン、Lorentzian / Gaussian / PseudoVoigt / BWF-Fano フィット、温度計測、グラフェン $L_a/L_D$、Si 応力評価 |
| [`optics`](https://ks250206.github.io/moonMatlib/ja/reference/optics/) | 光学分光・薄膜 TMM | UV-Vis / Kubelka–Munk 拡散反射、Tauc 光学バンドギャップ＆Urbach テール、Drude/Lorentz/Tauc–Lorentz/Cauchy/Sellmeier 分散、Kramers–Kronig 変換、Abeles 伝達行列（TMM）多層膜フィット |
| [`eis`](https://ks250206.github.io/moonMatlib/ja/reference/eis/) | 電気化学インピーダンス | 合成可能な等価回路 AST（`R`/`C`/`L`/`CPE`/Warburg）、Randles &amp; Dual-RC CNLS フィット、Lin-KK 検証、Tikhonov 正則化 DRT |
| [`electrochem`](https://ks250206.github.io/moonMatlib/ja/reference/electrochem/) | 電池・電極触媒 | 定電流充放電・クーロン効率、Savitzky–Golay $dQ/dV$・$dV/dQ$、GITT 拡散係数、CV Randles–Ševčík / Dunn / $b$ 値 / ECSA、$iR$・RHE 変換、Tafel / Butler–Volmer 速度論 |
| [`thermal`](https://ks250206.github.io/moonMatlib/ja/reference/thermal/) | 熱分析 | TGA/DTG 重量減少ステップ検出、DSC エンタルピー積分、高分子 $T_g$・結晶化度 %、サファイア比熱 $C_p$、Kissinger＆FWO/KAS 等変換率速度論 |
| [`mechanics`](https://ks250206.github.io/moonMatlib/ja/reference/mechanics/) | 弾性・引張力学 | 6×6 Voigt 弾性定数/コンプライアンス、Born 安定性、VRH 多結晶弾性率、ビッカース硬さ、方位依存 $E$/$G$/$\beta$、音響 Debye 温度、引張特性＆Hollomon 硬化 |
| [`sorption`](https://ks250206.github.io/moonMatlib/ja/reference/sorption/) | ガス物理吸着 | $\text{N}_2$/Ar/$\text{CO}_2$ 等温線パーサ＆吸脱着分離、Rouquerol BET 比表面積、Harkins–Jura/Halsey $t$-プロット、Kelvin/BJH 細孔分布、Langmuir/Freundlich/Sips/DR フィット |
| [`afm`](https://ks250206.github.io/moonMatlib/ja/reference/afm/) | 走査型プローブ顕微鏡 | 平面・多項式レベリング、行アライメント、スカー除去、ISO 25178 粗さ（$S_a, S_q, S_z, S_{sk}, S_{ku}$）、段差解析、グレイン抽出、$H(r)$、GSF/ASCII 入出力 |
| [`sem`](https://ks250206.github.io/moonMatlib/ja/reference/sem/) | 走査型電子顕微鏡 | PNG / TIFF / JPEG / BMP デコード、フィルタ、大津＆適応的二値化、モルフォロジー、粒子統計（D10/D50/D90・対数正規フィット）、ASTM E112 Heyn 結晶粒径 |
| [`plot`](https://ks250206.github.io/moonMatlib/ja/reference/plot/) | 論文品質プロット | Nature / ACS プリセット、VESTA 風 3D 結晶描画、全分野を網羅する **全 30 `FigurePanel`**（相図・Pourbaix・dQ/dV・CV・Tafel・Tauc・TGA/DSC・応力-ひずみ・弾性極座標・BET/BJH・パレート対応）、Pure MoonBit 製 **SVG / PDF / EPS / PNG / TIFF / JPEG / BMP** 出力 |

## 生成図ギャラリー

以下の図はすべて外部ツール（Python / Matplotlib / ImageMagick 等）を使わず、Pure MoonBit のみで計算・描画したものです。

<p align="center">
  <img src="site/public/figures/crystal_tem_pdf.svg" alt="4パネル構造解析図: VESTA風3D結晶構造、TEM SAED、ステレオ投影、X線PDF" width="100%" />
  <br/>
  <sub><strong>図 2.</strong> 結晶・回折解析スイート：VESTA 風 3D 結晶描画、TEM SAED [110] 晶帯軸、ステレオ投影＋ウルフネット、X 線 PDF <em>G</em>(<em>r</em>)。</sub>
</p>

<p align="center">
  <img src="site/public/figures/characterization_suite.svg" alt="6パネル材料評価図: XAFS、Parratt XRR、2D XRD RSM、AFM、EIS、Raman" width="100%" />
  <br/>
  <sub><strong>図 3.</strong> 総合材料評価スイート：XAFS EXAFS、Parratt XRR（SLD 深さインセット付き）、2D XRD RSM、AFM 表面形状、EIS Nyquist / DRT、Raman マルチピーク分解。</sub>
</p>

## ターゲット・対応 OS マトリクス

| パッケージ | `wasm-gc` | `wasm` (linear) | `js` (Browser / Node / Deno / Bun) | `native` (Linux / macOS / Windows) |
| --- | :---: | :---: | :---: | :---: |
| `composition`, `thermo`, `discovery`, `crystal`, `xrd`, `xrr`, `tem`, `xps`, `xafs`, `raman`, `optics`, `eis`, `electrochem`, `thermal`, `mechanics`, `sorption`, `afm`（**17 パッケージ**） | ✅ | ✅ | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (Apple Silicon `arm64`/Intel `x86_64`), Windows (`x86_64`) |
| `sem`, `plot`（**2 パッケージ**） | ✅ | ❌<sup>1</sup> | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (Apple Silicon `arm64`/Intel `x86_64`), Windows (`x86_64`) |
| `examples/pub_figure` | ✅<sup>2</sup> | ❌ | ✅<sup>2</sup> | ✅ Linux / macOS / Windows |

> <sup>1</sup> `sem`・`plot` は `riantr/moonbit_image`（`+native+js+wasm-gc`）に依存します。メモリ上の `String` / `Bytes` API はブラウザや Wasm-GC でもそのまま利用可能です。<br/>
> <sup>2</sup> ファイル保存は `moonbitlang/x/fs` を使用します（Native / Node.js）。標準出力への SVG 生成は全環境で動作します。

## クイックスタート

`moon.mod` に `ks250206/moonMatlib@0.3.0` を追加し、必要なパッケージをインポートして利用します。

```moonbit
// 1. 空間群から結晶構造を生成し、型付き Composition の取得および論文品質 PDF / PNG 出力
let rutile = @crystal.CrystalStructure::new(
  "Rutile TiO2",
  @crystal.Lattice::tetragonal(4.5937, 2.9587),
  @crystal.SpaceGroup::from_number(136), // P4_2/mnm
  [
    @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
    @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3048, 0.3048, 0.0)),
  ],
)
let comp = rutile.composition() // @composition.Composition (Ti2O4)
let svg = @plot.render_crystal_structure_svg(
  rutile,
  config=@plot.CrystalPlotConfig::default(repeat=(2, 2, 2), view_along=Some((1, 1, 0))),
)
let pdf_bytes = @plot.export_pdf(svg)
let png_bytes = @plot.export_png(svg, dpi=300)

// 2. 相図ワークフロー: 2 元系凸包相安定性の計算と論文品質 SVG 描画
let pd = @thermo.PhaseDiagram::build([
  @thermo.PhaseEntry::new("Li", "Li", 0.0),
  @thermo.PhaseEntry::new("O2", "O", 0.0),
  @thermo.PhaseEntry::new("Li2O", "Li2O", -2.07),
  @thermo.PhaseEntry::new("Li2O2", "Li2O2", -1.65),
])
let hull_svg = @plot.render_binary_hull_svg(pd, title="Li–O Convex Hull")
```

同梱の論文図生成サンプルを実行する例：

```bash
# 標準出力に SVG を出力
moon run examples/pub_figure --target native > figure.svg

# 全形式（figure.{svg,pdf,eps,png,tiff,jpg}）を一括出力
moon run examples/pub_figure --target native -- figure
```

## ドキュメント

- **オンラインリファレンスブック（GitHub Pages）**:
  - 日本語版: **https://ks250206.github.io/moonMatlib/ja/**
  - 英語版: **https://ks250206.github.io/moonMatlib/**
- **ローカルプレビュー**（Astro Starlight + MDX + KaTeX）:
  ```bash
  cd site && npm ci && npm run dev
  ```
- **アーキテクチャ設計メモ**: [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)

## 開発・テスト

`moonMatlib` v0.3.0 は mooncakes.io の [`ks250206/moonScienceCore@0.4.0`](https://mooncakes.io/docs/ks250206/moonScienceCore) に依存します：

```bash
# mooncakes.io から依存関係を同期
moon update

# 全ターゲットで警告ゼロチェック
moon check --target wasm-gc --deny-warn
moon check --target wasm --deny-warn
moon check --target js --deny-warn
moon check --target native --deny-warn

# 全 19 パッケージのユニットテスト実行（linear wasm は 17 パッケージに対応）
moon test --target wasm-gc
moon test --target wasm
moon test --target js
moon test --target native
```

## ライセンス

[MIT](LICENSE)
