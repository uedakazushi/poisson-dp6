# 論文の読み方とソース構成

2026-12-10 / v0.57。研究再開は [研究方針](../00_research_plan.md) から始める。主たる日本語LuaLaTeX原稿は [poisson-dp6.tex](poisson-dp6.tex) であり、導入・中心結果・基礎構成・未解決問題の本文を持つ一つの論文である。

## 定理・成分・適用範囲を検索する

[分類地図](../notes/classification_map.md)で入力の仮定と尽性の範囲を選び、安定したTeXラベルから証明へ進む。個別成分の検索は `python computations/research_index.py component z_triangle_5_x`、定理の所在は `python computations/research_index.py proof cor:product-components` で確認できる。定理番号を固定した別表は作らない。

[成分索引](../computations/component_catalogue.json)は主原稿の成分表と機械照合する検索用データであり、数学的主張の別の正本ではない。一般値による検索と、特殊点の帰属に必要な条件による候補絞込みを区別する。三角形・二重直線・二次曲線・階数二の詳細証明は既存の節へ保ち、本文を検索索引で置き換えない。

## 目的に応じた読む順

PDFの目次は節と小節の二段階とし、Introductionの「読む順と主題別の入口」からも主題へ移動できる。定理番号は節構成に従って変わるため、研究ノートやコードからは下表のラベルとソースを用いる。

| 目的 | 最初に読む箇所 | 証明へ進む入口 |
|---|---|---|
| 研究全体の到達点と未完部分 | 主原稿の `sec:introduction-results`、`sec:open` | [認定済み成分の総括](chapters/product_components.tex)、`cor:product-components`。百六成分の認定と全体の尽性は区別する |
| 大域方程式と成分性の認定 | 主原稿の `sec:product` | [SNC・混合支持・一般二重成分](chapters/product_supports.tex)、[共鳴・Casimir](chapters/product_resonance.tex) |
| 階数二構造・接葉層・ネット | [階数二の還元とネット](chapters/product_ranktwo.tex) | [階数二の尽性と被約既約純粋型](chapters/product_integral_pure.tex)、`cor:product-eight-ranktwo-components` |
| 固定pure零部分概型と一般支持 | [純混合構造](chapters/product_puremixed.tex) | `cor:product-puremixed-three-membership`、`thm:product-puremixed-one-sided-affine-support`、`thm:product-puremixed-parabolic-membership`。片側最大放物mixed6を全帰属し、両側非Lie・mixed7の残部を区別する |
| 二次曲線と直線を持つ純粋型 | [成分と対数接続](chapters/product_conic_components.tex) | [モノドロミー還元](chapters/product_monodromy.tex)から下表の残余型別の節へ進み、[尽性の総括](sections/product_conic_exhaustiveness.tex)の `thm:product-conic-line-pure-exhaustive` に戻る |
| 三直線型の尽性と残る入力 | [三角形境界](chapters/product_triangle_boundaries.tex)、[二重直線の全尽性](sections/product_doubleline_exhaustiveness.tex) | 二重直線＋別線は `thm:product-doubleline-pure-exhaustive` で全帰属。定数E10の[半単純](sections/product_doubleline_constant_semisimple_remainder.tex)・[平行移動](sections/product_doubleline_constant_translation.tex)・[Jordan](sections/product_doubleline_minimal_constant_exceptional.tex)は全閉点を覆う。三角形は少なくとも一本のPoisson境界直線を持つ全切片が完了し、正則境界・二次元平方零三束・一次元束の両端非零部分・零端点のL非零部分も帰属。次はP=E02,R=L=0 |
| 一般非被約構造と特殊点の局所環 | [一般二重成分](chapters/product_supports.tex)、[長3](sections/product_doubleline_resonance_constant.tex)・[長4](sections/product_doubleline_resonance_zero.tex)の成分 | [局所構造の入口](#局所構造を読む入口)を参照。普遍核・相対二次障害から全局所環を決める。接錐の上界・実枝・被約完備環と区別する |
| 楕円曲線・相対モジュライ | [三次形式上の行列式構成](chapters/product_elliptic.tex) | `thm:product-determinantal-chart`、[三次接続と特異純粋曲線](chapters/product_integral_pure.tex) |
| 曲面切断と旗三様体 | 主原稿の `sec:cube`、[旗の幾何と延長](chapters/flag_geometry.tex) | [成分構成](chapters/flag_components.tex) → [全五成分の尽性](chapters/flag_exhaustiveness.tex) → [非被約構造](chapters/flag_scheme.tex) |
| 先行研究と適用仮定 | [先行研究の比較](sections/introduction_literature.tex) | [references.bib](references.bib)。定理番号・適用しない仮定・新規性の未確認点を保持する |

## ソースを編集するときの入口

`chapters/` は主題ごとの節見出し・短い案内・証明の読み込み順を管理する。`sections/` は個別の定理と証明を置く。既存の [product_classification.tex](sections/product_classification.tex) は四次元積全体の読み込み入口であり、長い証明本文や個々の計算は以下の主題単位から辿る。

| 主題 | 統括ソース | 主な内容・証明入口 |
|---|---|---|
| SNC・支持・二重成分 | [product_supports.tex](chapters/product_supports.tex) | [SNCと混合階数二支持](sections/product_snc_supports.tex)、[従属支持](sections/product_dependent_supports.tex)、Hamilton場と二重直線の一般二重成分 |
| 純混合 | [product_puremixed.tex](chapters/product_puremixed.tex) | rank3全帰属、SS型、固定pure零成分、一般支持、余次元一障害、片側最大放物mixed6の全M帰属 |
| 共鳴・Casimir | [product_resonance.tex](chapters/product_resonance.tex) | [共鳴・双一次零因子・モノポールと障害](sections/product_resonance_casimir.tex)、二つの対角作用 |
| 行列式・相対モジュライ | [product_elliptic.tex](chapters/product_elliptic.tex) | 楕円成分、Picard群、座標変更の自然性 |
| rank2・ネット | [product_ranktwo.tex](chapters/product_ranktwo.tex) | 一方pure零、双pure、安定葉層、被約・非被約ネット |
| 二次曲線型の帰属先 | [product_conic_components.tex](chapters/product_conic_components.tex) | affine支持・可解支持・ブロック接続、割線・接線の対数型 |
| rank2の総括・被約既約pure | [product_integral_pure.tex](chapters/product_integral_pure.tex) | rank2八成分、三次接続、滑らか・節点・尖点の全帰属 |
| モノドロミー・対称性 | [product_monodromy.tex](chapters/product_monodromy.tex) | 冪単型、符号付きJordan型、中心化環、半単純対称性切片 |
| 自明型・水平二次曲線 | [product_trivial_conic.tex](chapters/product_trivial_conic.tex) | 残余曲線型の還元、接線枠、零指数、定数行列式 |
| 被約既約水平残余 | [product_integral_residual.tex](chapters/product_integral_residual.tex) | 原始次数上界、定数・一次・三次の水平点 |
| 位数二型 | [product_order_two.tex](chapters/product_order_two.tex) | 定数・移動する水平直線、射影、全位数二分岐 |
| 自明型の二重水平線 | [product_trivial_double.tex](chapters/product_trivial_double.tex) | 完全微分、全整数共鳴、定数行・両一次行 |
| 接線付き二次残余・純粋型の尽性 | [product_tangent_residual.tex](chapters/product_tangent_residual.tex) | 二次形式の次数・付値別分類、[全二次曲線型の総括](sections/product_conic_exhaustiveness.tex) |
| 三角形境界 | [product_triangle_boundaries.tex](chapters/product_triangle_boundaries.tex) | 全係数系、対数・一境界・定数二境界、共鳴局所環、非半単純gradingを含む全アフィン切片、[混合階数3/4の四成分](sections/product_triangle_zero_pure_components.tex)、[混合階数5の交換対と全帰属](sections/product_triangle_cross_membership.tex)、[正則境界四型の全帰属](sections/product_triangle_regular_reduction.tex)、[平方零二次元三束](sections/product_triangle_squarezero_configurations.tex)、[両端非零一次元束](sections/product_triangle_squarezero_line.tex)、[零端点の残余還元](sections/product_triangle_squarezero_endpoint_proportional.tex) |
| 二重直線境界 | [product_doubleline_boundaries.tex](chapters/product_doubleline_boundaries.tex) | 全境界の十行列・八純粋式、bE10の全rank2還元、E10の三C型の全帰属。半単純の三共鳴値−3,3/2,2から六成分、全II⊂R_cc・ϑの局所次元17。O^(dc,J)滑らか開軌道対を保持。正則冪零、最小共通核・共通像の全補完、Ξ0、最小留数のC^tr・E^tr/E^dl・Q^(3)/Q^(4)、最高次束の四入力とPの全正常化、E^ns・O^dc・T_dl^(3)・O^dc,(2)・R_cc、最高次を含む零境界の全尽性、最後に二重直線＋別線pureの全尽性 |
| 成分の一覧と相異性 | [product_components.tex](chapters/product_components.tex) | [成分表と相異性の証明](sections/product_component_catalogue.tex)、`cor:product-components` |
| 旗の幾何・延長 | [flag_geometry.tex](chapters/flag_geometry.tex) | Cartan構造、断面空間、滑らかな曲面切断への延長 |
| 旗の成分構成 | [flag_components.tex](chapters/flag_components.tex) | Gaussian低階数支持、放物型、正則冪零affine型 |
| 旗の全尽性 | [flag_exhaustiveness.tex](chapters/flag_exhaustiveness.tex) | 可換核、接大域場、安定葉層、有理第一積分 |
| 旗の概型構造 | [flag_scheme.tex](chapters/flag_scheme.tex) | 三次共変式、非零冪零元、トーラス固定部分 |

## 局所構造を読む入口

| 点・成分 | 主張のラベル | ソース |
|---|---|---|
| N一般点・22次元二重構造 | `thm:product-double` | [従属支持](sections/product_dependent_supports.tex) |
| N^ham一般点・19次元二重構造 | `thm:product-concurrent-hamiltonian-components` | [Hamilton場の構成](sections/product_concurrent_hamiltonian.tex) |
| 共鳴値2・16次元の二変数平方零 | `thm:product-doubleline-constant-two-cubic-components` | [全局所環](sections/product_doubleline_constant_resonant_cubic.tex) |
| 共鳴値−3,3/2・16次元滑らかな四成分 | `thm:product-doubleline-constant-minus-three-components`、`thm:product-doubleline-constant-three-half-components` | [半単純留数](sections/product_doubleline_constant_semisimple_remainder.tex) |
| N^dl一般点・17次元二重構造 | `thm:product-doubleline-hamiltonian-components` | [二重直線の構成](sections/product_doubleline_hamiltonian.tex) |
| E^tr/E^dl一般点・17次元二重構造 | `thm:product-doubleline-log-minimal-four-components` | [最小留数の重根Pfaffian](sections/product_doubleline_log_minimal.tex) |
| E^ns一般点・17次元二重構造 | `thm:product-doubleline-highest-mixed-double-components` | [非分離Pfaffianと普遍核](sections/product_doubleline_highest_mixed_double.tex) |
| O^dc一般点・16次元滑らか開軌道 | `thm:product-doubleline-regular-p-open-orbit` | [正則Pの開軌道成分](sections/product_doubleline_highest_regular_p.tex) |
| O^(dc,J)一般点・16次元滑らか開軌道 | `thm:product-doubleline-constant-jordan-components` | [定数境界のJordan留数](sections/product_doubleline_minimal_constant_exceptional.tex)。全四変数族の帰属と旧O^dcとの閉incidenceによる相異性 |
| T_dl^(3)一般点・16次元一変数三重 | `thm:product-doubleline-regular-p-B-triple-component` | [普遍2-jetと三次障害](sections/product_doubleline_highest_cubic.tex)。一般横断環C[[z]]/(z³) |
| O^dc,(2)一般点・16次元二重開軌道 | `thm:product-doubleline-regular-p-B-extra-components` | [追加枝の二次障害と軌道輸送](sections/product_doubleline_highest_exceptional.tex) |
| R_cc一般点・17次元滑らか | `thm:product-doubleline-regular-p-C-extra-component` | [両共点三直線の普遍族](sections/product_doubleline_highest_exceptional.tex)、交換不変・全C追加枝の帰属。対称表示と磁気余接束は `rem:product-concurrent-concurrent-cotangent` |
| Q^(3)一般点・17次元、横断環 `C[[z,w]]/(z,w)^2` | `thm:product-doubleline-resonance-constant-component` | [定数Fの共鳴と長3の平方零構造](sections/product_doubleline_resonance_constant.tex) |
| Q^(4)一般点・17次元、横断環 `C[[z,w]]/(z^2,w^2)` | `thm:product-doubleline-resonance-zero-components` | [零Fの共鳴と長4の完全交叉](sections/product_doubleline_resonance_zero.tex) |
| N^(4)一般点・15次元二重構造 | `thm:product-rankfour-double-components` | [定数接線の零付値型](sections/product_trivial_tangent_constant_line_zero.tex) |
| 一般SS点 | `thm:product-puremixed-ss-components` | [SS型の二枝](sections/product_puremixed_ss.tex) |
| ω_(1/2), ω_1 | `thm:product-triangle-minimal-nodes` | [最小境界の通常交叉](sections/product_triangle_resonant_crossings.tex) |
| ω0 | `thm:product-triangle-zero-three-branches` | [被約三枝・全局所表示・平方零元](sections/product_triangle_zero_lifting.tex) |
| ϑ=II_(1,1,1,0) | `thm:product-doubleline-constant-half-local` | [実横断直線・真の四次初項](sections/product_doubleline_constant_half_geometry.tex)。局所次元17、接錐の台一本。全局所環・形式枝の一意性は未決 |
| Ξ0 | `thm:product-doubleline-image-local-bound`、`cor:product-image-borel-two-branches` | [局所次元と二形式枝](sections/product_doubleline_image_local.tex)、[大域成分への帰属](sections/product_doubleline_image_final.tex) |
| 非対数J2接線点 | `thm:product-unipotent-tacnode` | [二次の接触](sections/product_unipotent_lines.tex) |
| 双対Casimir点 | `prop:product-casimir-obstruction` | [二次・三次障害](sections/product_resonance_casimir.tex)。全局所環の分解は未完 |

Q^(3)、Q^(4)の上添字は一般横断環の長さを表す。[一次Fの全帰属](sections/product_doubleline_resonance_linear.tex)も含め、最小留数のT≠0の四入力は全て帰属済みである。各成分への境界点の帰属から、その点自身の全局所環を一般横断環と同一視しない。

## 組版・検算

リポジトリ直下で次を実行する。

```sh
latexmk papers/poisson-dp6.tex
```

LuaLaTeX・LuaTeX-ja・latexmk・BibTeXを用いる。設定の入口は [.latexmkrc](../.latexmkrc) で、PDFとSyncTeXは `build/poisson-dp6.pdf`、`build/poisson-dp6.synctex.gz` に出力する。PDFと組版中間物はGitで追跡しない。

VS Codeではリポジトリ全体を開き、[LaTeX Workshop設定](../.vscode/settings.json) の `latexmk (LuaLaTeX, project settings)` レシピを使う。分割ソースの `% !TeX root = ../poisson-dp6.tex` は主原稿を指す。`input` と文献の相対パスは `papers/` を基準にする。

計算の依存関係・主題別コード・実行コマンドは [計算ガイド](../computations/README.md)、証明に入れていない再開入力と障害は [研究ノート](../notes/research_notes.md) に置く。組版成功、数学的証明の読解、厳密計算の実行、形式証明は別々の確認状態として扱う。

## 現行版の確認状態

現行v0.57では、三つの二次元平方零境界束の全配置・全補完、両端非零の一次元平方零束、零端点P=E02,R=0でLが独立または非零比例する全入力を帰属した。共通像型はK_vee、共通核型はK_sへ全係数の実target変換で同定する。両Casimir成分の因子交換不変性も証明した。未帰属入力はP=E02,R=L=0へ絞る。

混在配置の排除、双対型を直接の純粋式で扱う論理、共通像・共通核の全係数同定、両端非零束の全十B係数と二次元商の反対重みを独立に点検した。零端点の分岐は全共鳴値と零係数を保持し、L独立の定数pivotと多項式消去、L非零比例の随伴固有値と第二pureの幾何を用いる。R=L=0における跡直交性の補題も、全18係数の線型解と最後の二つの平坦性係数を独立計算で確認した。

106成分と既存の一般局所環を保持し、今回は成分数を増やしていない。閉点の帰属、原稿の証明、独立点検、計算、形式証明を区別する。全既存数学checkerの一括再実行、形式証明器、人間の査読を実施したとは扱わない。

平方零境界の六checkerと、因子交換を加えたCasimir checkerを全実行し、全項目PASSを確認した。静的監査は175 checker・176コマンド・18群、106成分・19分類領域、181 TeXソース・1498ラベル・25使用文献キーを照合し、構文・依存・入力・文献・参照に欠落を認めない。LuaLaTeX・latexmkによる全体組版は592頁・221ブックマークで完了し、SyncTeXを生成した。最終ログに未定義参照・未定義文献・欠字・Overfull・Underfullはない。表題、新しい平方零境界の六節、跡直交性補題、残る完全分類の問題を含む11頁（1, 415, 417, 418, 420, 422, 425, 427, 428, 429, 589頁）を画像で確認した。namerefによるlabel定義の置換と旧字体指定 `\rm` の警告は残る。

PDFとSyncTeXの出力先は `build/`。日本語パッケージ・フォントを含むTeX Live環境が必要であり、VS Code UIでのSyncTeX操作は今回実施していない。PDFと組版中間物はGitでは追跡しない。
