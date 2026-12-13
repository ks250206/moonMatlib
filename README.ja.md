# moonMatlib

<p align="center">
  <strong>C FFI 不要の Pure MoonBit 材料科学・物性解析ライブラリ</strong><br/>
  <strong>Native（Linux / macOS / Windows）</strong>・<strong>Wasm-GC</strong>・<strong>JavaScript</strong> で同一コードがそのまま動作します。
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

**moonMatlib** は、結晶構造・回折・分光・電気化学・顕微鏡解析から Nature / ACS 準拠の論文図作成までを一貫して扱える、全 11 パッケージ構成の Pure MoonBit ライブラリです。

<p align="center">
  <img src="site/public/figures/rietveld_xps.svg" alt="Nature Double Column 2パネル図: 多相 TiO2 リートベルト精密化と Ti 2p XPS ダブレット分解" width="100%" />
  <br/>
  <sub><strong>図 1.</strong> Pure MoonBit で直接生成した <code>NatureDouble</code>（183 mm）2 パネル図：P25 TiO<sub>2</sub> 多相リートベルト定量解析 ＋ Ti 2p XPS スピン軌道ダブレット解析。</sub>
</p>

```mermaid
flowchart LR
  crystal["crystal<br/>230空間群 · 異方性ADP · CIF/POSCAR/QE"]
  diff["xrd · xrr · tem<br/>リートベルト · RSM · PDF · Parratt · SAED"]
  spec["xps · xafs · raman · eis<br/>各種分光・電気化学解析"]
  micro["afm · sem<br/>表面形状・電子顕微鏡画像解析"]
  plot["plot<br/>Nature/ACS · 3D結晶 · SVG/PDF/EPS/PNG/TIFF"]

  crystal --> diff
  crystal --> plot
  diff --> plot
  spec --> plot
  micro --> plot
```

## パッケージ一覧

詳しい API・数式・実行例は **[オンラインリファレンスブック（日本語）](https://ks250206.github.io/moonMatlib/ja/)** をご覧ください。

| パッケージ | 分野 | 主な機能 |
| --- | --- | --- |
| [`crystal`](https://ks250206.github.io/moonMatlib/ja/reference/crystal/) | 結晶学 | 全 230 空間群（530 ITC セッティング）・3,467 ワイコフ位置、異方性 ADP ($U_{ij}/\beta_{ij}$)、Niggli 簡約＆P1 空間群自動検出、配位多面体・BVS、CIF / VASP POSCAR / Quantum ESPRESSO `pw.x` / EXTXYZ 入出力 |
| [`xrd`](https://ks250206.github.io/moonMatlib/ja/reference/xrd/) | 粉末・薄膜 XRD | 単相/多相リートベルト精密化（等方・異方性 $U_{ij}$・Hill–Howard 定量）、Le Bail 分解、Scherrer / Williamson–Hall、2D 逆格子マップ (RSM)、X 線 PDF $G(r)$、XY / XRDML パーサ |
| [`xrr`](https://ks250206.github.io/moonMatlib/ja/reference/xrr/) | XRR / NRR 反射率 | Parratt (1954) 漸化式＋Névot–Croce 界面粗さ、X 線光学定数 $(\delta, \beta)$ ＆ NIST 中性子 SLD、深さ方向 SLD プロファイル、多層膜フィッティング |
| [`tem`](https://ks250206.github.io/moonMatlib/ja/reference/tem/) | 電子回折 | 相対論的電子波長 $\lambda_e(V)$、Mott–Bethe 散乱因子、晶帯軸 SAED シミュレーション（ZOLZ/HOLZ）、ステレオ投影＆ウルフネット |
| [`xps`](https://ks250206.github.io/moonMatlib/ja/reference/xps/) | 光電子分光 | Shirley / Tougaard / 線形バックグラウンド、Voigt / GL / SGL / Doniach–Šunjić 波形、スピン軌道ダブレット拘束フィット、Scofield RSF 定量、XY / VAMAS ISO 14976 |
| [`xafs`](https://ks250206.github.io/moonMatlib/ja/reference/xafs/) | XANES・EXAFS | Athena 風規格化＆ $E_0$ 検出、XANES 線形結合フィット (LCF)、AUTOBK EXAFS 抽出、窓付きフーリエ変換、Artemis 風 $k$ 空間・$R$ 空間マルチシェルフィット |
| [`raman`](https://ks250206.github.io/moonMatlib/ja/reference/raman/) | 振動分光 | Whitaker–Hayes 宇宙線除去、AsLS / SNIP ベースライン、Lorentzian / Gaussian / PseudoVoigt / BWF-Fano フィット、温度計測、グラフェン $L_a/L_D$、Si 応力評価 |
| [`eis`](https://ks250206.github.io/moonMatlib/ja/reference/eis/) | 電気化学インピーダンス | 合成可能な等価回路 AST（`R`/`C`/`L`/`CPE`/Warburg）、Randles & Dual-RC CNLS フィット、Lin-KK 検証、Tikhonov 正則化 DRT |
| [`afm`](https://ks250206.github.io/moonMatlib/ja/reference/afm/) | 走査型プローブ顕微鏡 | 平面・多項式レベリング、行アライメント、スカー除去、ISO 25178 粗さ（$S_a, S_q, S_z, S_{sk}, S_{ku}$）、段差解析、グレイン抽出、$H(r)$、GSF/ASCII 入出力 |
| [`sem`](https://ks250206.github.io/moonMatlib/ja/reference/sem/) | 走査型電子顕微鏡 | PNG / TIFF / JPEG / BMP デコード、フィルタ、大津＆適応的二値化、モルフォロジー、粒子統計（D10/D50/D90・対数正規フィット）、ASTM E112 Heyn 結晶粒径 |
| [`plot`](https://ks250206.github.io/moonMatlib/ja/reference/plot/) | 論文品質プロット | Nature / ACS プリセット、VESTA 風 3D 結晶描画（スーパーセル・多面体・ORTEP 楕円体）、マルチパネル合成、Pure MoonBit 製 **SVG / PDF / EPS / PNG / TIFF / JPEG / BMP** 出力 |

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

| パッケージ | `wasm-gc` | `wasm` (linear) | `js` (Browser / Node) | `native` (Linux / macOS / Windows) |
| --- | :---: | :---: | :---: | :---: |
| `crystal`, `xrd`, `xrr`, `tem`, `xps`, `xafs`, `raman`, `eis`, `afm` | ✅ | ✅ | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (`arm64`/`x86_64`), Windows (`x86_64`) |
| `sem`, `plot` | ✅ | ❌<sup>1</sup> | ✅ | ✅ Linux (`x86_64`/`arm64`), macOS (`arm64`/`x86_64`), Windows (`x86_64`) |
| `examples/pub_figure` | ✅<sup>2</sup> | ❌ | ✅<sup>2</sup> | ✅ Linux / macOS / Windows |

> <sup>1</sup> `sem`・`plot` は `riantr/moonbit_image`（`+native+js+wasm-gc`）に依存します。メモリ上の `String` / `Bytes` API はブラウザや Wasm-GC でもそのまま利用可能です。<br/>
> <sup>2</sup> ファイル保存は `moonbitlang/x/fs` を使用します（Native / Node.js）。標準出力への SVG 生成は全環境で動作します。

## クイックスタート

`moon.mod` に `moonMatlib` を追加し、必要なパッケージをインポートして利用します。

```moonbit
// 空間群から結晶構造を生成し、2x2x2 スーパーセルを論文品質の PDF / PNG で出力
let rutile = @crystal.CrystalStructure::new(
  "Rutile TiO2",
  @crystal.Lattice::tetragonal(4.5937, 2.9587),
  @crystal.SpaceGroup::from_number(136), // P4_2/mnm
  [
    @crystal.Site::single("Ti1", "Ti4+", @crystal.Vec3::zero()),
    @crystal.Site::single("O1", "O2-", @crystal.Vec3::new(0.3048, 0.3048, 0.0)),
  ],
)
let svg = @plot.render_crystal_structure_svg(
  rutile,
  @plot.CrystalPlotConfig::default(repeat=(2, 2, 2), view_along=Some((1, 1, 0))),
)
let pdf_bytes = @plot.export_pdf(svg)
let png_bytes = @plot.export_png(svg, dpi=300)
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

```bash
# 全ターゲットで警告ゼロチェック
moon check --target wasm-gc --deny-warn
moon check --target wasm --deny-warn
moon check --target js --deny-warn
moon check --target native --deny-warn

# 全 11 パッケージのユニットテスト実行（86 テスト、linear wasm は 77 テスト）
moon test --target wasm-gc
moon test --target wasm
moon test --target js
moon test --target native
```

## ライセンス

[MIT](LICENSE)
