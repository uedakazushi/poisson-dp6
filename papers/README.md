# 論文の読み方とソース構成

2026-12-10 / v0.62。研究再開は [研究方針](../00_research_plan.md) から始める。主たる日本語LuaLaTeX原稿は [poisson-dp6.tex](poisson-dp6.tex) であり、導入・中心結果・基礎構成・未解決問題の本文を持つ一つの論文である。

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
| 固定pure零部分概型と一般支持 | [純混合構造](chapters/product_puremixed.tex) | 全mixed4はP0_4∪M、全mixed5/6/7はMへ帰属。mixed5は少なくとも一側Borel、mixed6は最大放物、mixed7は両支持が非Lieで一共役型となる。`thm:product-puremixed-rankseven-membership` とrank3以下を合わせmixed≤7を処理。mixed8の零スペクトル三次式二軌道も帰属し、残る非零三次式とP0の尽性を区別する |
| 二次曲線と直線を持つ純粋型 | [成分と対数接続](chapters/product_conic_components.tex) | [モノドロミー還元](chapters/product_monodromy.tex)から下表の残余型別の節へ進み、[尽性の総括](sections/product_conic_exhaustiveness.tex)の `thm:product-conic-line-pure-exhaustive` に戻る |
| 三直線型の尽性と残る入力 | [三角形境界](chapters/product_triangle_boundaries.tex)、[二重直線の全尽性](sections/product_doubleline_exhaustiveness.tex) | 二重直線＋別線は `thm:product-doubleline-pure-exhaustive` で全帰属。定数E10の[半単純](sections/product_doubleline_constant_semisimple_remainder.tex)・[平行移動](sections/product_doubleline_constant_translation.tex)・[Jordan](sections/product_doubleline_minimal_constant_exceptional.tex)は全閉点を覆う。三角形は[全尽性の総括](sections/product_triangle_exhaustiveness.tex)、`thm:product-triangle-pure-exhaustive`で全閉点を帰属。Poisson境界・正則境界・二次元平方零三束・一次元束から、最後の二つの零端点の五正常形までを尽くす。未帰属pureは零・共点三直線・三重直線に限り、次の優先入力は両pure零の一般支持 |
| 一般非被約構造と特殊点の局所環 | [一般二重成分](chapters/product_supports.tex)、[長3](sections/product_doubleline_resonance_constant.tex)・[長4](sections/product_doubleline_resonance_zero.tex)の成分 | [局所構造の入口](#局所構造を読む入口)を参照。普遍核・相対二次障害から全局所環を決める。接錐の上界・実枝・被約完備環と区別する |
| 楕円曲線・相対モジュライ | [三次形式上の行列式構成](chapters/product_elliptic.tex) | `thm:product-determinantal-chart`、[三次接続と特異純粋曲線](chapters/product_integral_pure.tex) |
| 曲面切断と旗三様体 | 主原稿の `sec:cube`、[旗の幾何と延長](chapters/flag_geometry.tex) | [成分構成](chapters/flag_components.tex) → [全五成分の尽性](chapters/flag_exhaustiveness.tex) → [非被約構造](chapters/flag_scheme.tex) |
| 先行研究と適用仮定 | [先行研究の比較](sections/introduction_literature.tex) | [references.bib](references.bib)。定理番号・適用しない仮定・新規性の未確認点を保持する |

## ソースを編集するときの入口

`chapters/` は主題ごとの節見出し・短い案内・証明の読み込み順を管理する。`sections/` は個別の定理と証明を置く。既存の [product_classification.tex](sections/product_classification.tex) は四次元積全体の読み込み入口であり、長い証明本文や個々の計算は以下の主題単位から辿る。

| 主題 | 統括ソース | 主な内容・証明入口 |
|---|---|---|
| SNC・支持・二重成分 | [product_supports.tex](chapters/product_supports.tex) | [SNCと混合階数二支持](sections/product_snc_supports.tex)、[従属支持](sections/product_dependent_supports.tex)、Hamilton場と二重直線の一般二重成分 |
| 純混合 | [product_puremixed.tex](chapters/product_puremixed.tex) | rank3全帰属、SS型、固定pure零成分、一般支持、余次元一障害。[一般mixed4の構造](sections/product_puremixed_rankfour_structure.tex)、[Borel正常族](sections/product_puremixed_borel.tex)、[共線三空間を含む四支持](sections/product_puremixed_collinear_four.tex)、[Lie4分類と全mixed4帰属](sections/product_puremixed_resonant_support.tex)、[五平面の括弧像](sections/product_puremixed_five_bracket.tex)、[五支持のJacobi障害](sections/product_puremixed_five_exclusions.tex)、[全mixed5帰属](sections/product_puremixed_rankfive_structure.tex)、[共線三空間を含む六支持](sections/product_puremixed_ranksix_collinear.tex)、[退化曲線と全mixed6帰属](sections/product_puremixed_ranksix_geometry.tex)、[Cartan三形式とmixed7支持](sections/product_puremixed_rankseven_cartan.tex)、[双線型形式とGL3表示](sections/product_puremixed_rankseven_metric.tex)、[全Jacobiとmixed7全帰属](sections/product_puremixed_rankseven_jacobi.tex)、[三次代数束とスペクトル三次式](sections/product_puremixed_spectral_cubic.tex) |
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
| 三角形境界 | [product_triangle_boundaries.tex](chapters/product_triangle_boundaries.tex) | 全係数系、対数・一境界・定数二境界、共鳴局所環、非半単純gradingを含む全アフィン切片、[混合階数3/4の四成分](sections/product_triangle_zero_pure_components.tex)、[混合階数5の交換対と全帰属](sections/product_triangle_cross_membership.tex)、[正則境界四型の全帰属](sections/product_triangle_regular_reduction.tex)、[平方零二次元三束](sections/product_triangle_squarezero_configurations.tex)、[両端非零一次元束](sections/product_triangle_squarezero_line.tex)、[零端点と跡直交性](sections/product_triangle_squarezero_endpoint_proportional.tex)、[五正常形と比例対](sections/product_triangle_zeroend_proportional.tex)、[非可換二型の排除](sections/product_triangle_zeroend_noncommuting.tex)、[独立可換二型の帰属](sections/product_triangle_zeroend_commuting.tex)、[三角形全体の尽性](sections/product_triangle_exhaustiveness.tex) |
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

現行v0.62では、純混合mixed7の全Poisson閉点がMへ属することを証明した（`thm:product-puremixed-rankseven-membership`）。支持のLie性や一般Poisson階数に追加仮定を置かない。両支持はともに非Lieで、跡直交元tr(Z²)=0かつdet Z≠0の一つの射影共役型となる。Z0³=Iの有理共通支持上の全49係数系を完全な再現入力として保持する。

支持の一型還元では、Cartan三形式の引き戻しの根基と混合写像の核の一致、共線冪零二平面上で消える三形式の11次元空間、全Jordan型の収縮条件を用いる。さらに七次元三形式の二つの双線型形式と六次元三形式から1+6、3+3へ分け、交換型GL3表示へ還元する。残余JacobiはH′=PLP⁻¹=tL²+Ncycle、t³+n0n1n2=1で全て解ける。この滑らかな既約三次元超曲面上の固有基底束と尺度により、固定支持の全解は既約六次元となる。M内の通過点で固定pure零の接次元が19と分かり、dim M=19と合わせて全帰属を得る。
mixed7/8には、支持のLie性を仮定せず、三次有限局所自由可換代数O⊕Ω¹を構成した。その全乗法を記述するスペクトル三次式βは元のpure三次式とは異なる。β=0はmixed7では不可能で、mixed8では同表現・双対Casimirの二つのG×C*軌道に限られる（`thm:product-puremixed-zero-spectral-cubic`）。同表現の純混合pencil全体は、既帰属境界点の固定pure零接次元19とdim M=19による通過成分の一意性からMへ入る（`cor:product-puremixed-same-pencil-monopole`）。Mの四パラメーター族のスペクトル三次式も全係数で求めた。

rankseven_cartan と spectral_cubic は、担当による `--certificates` 実行で全項目PASSを確認した。80×56系の階数45とminor100 mod101、11個の独立な三形式、全Jordan型、固定支持点C0のdet=−1/9と微分rank43、四係数の普遍結合代数乗法、Mの普遍三次式、同表現pencilの固定pure零45次minor50 mod101を検算する。混合階数八でも片側Jacobiだけでは不足する反例も厳密に保持する。 rankseven_metric と rankseven_jacobi を加えて高階数の四checkerを登録した。四checkerを統合担当も再実行し、全項目PASSを確認した。metricの全外積恒等式、jacobiの全残余係数と巡回関係、滑らかさ恒等式、rank7代表の45次小行列式57 mod101も再現した。本文の全解の既約性と帰属を計算だけから推定しない。

七次元支持の証明については別担当のAIが独立に読解し、根基の同定、11次元三形式空間、全Jordan型の網羅性、49係数系を点検した。GL3表示・全Jacobiの全帰属・スペクトル構成も別担当のAIが独立に読解し、全Jordan型からの必要性、全係数条件の十分性、固有線束の局所自明性、滑らかな既知点による成分帰属を点検した。これらは原稿上の証明、AIによる読解、厳密計算を区別した確認であり、形式証明器や人間の査読による確認ではない。三次代数の既知理論との関係はMirandaの一次資料、co-Higgsの背景はHitchinの一次資料と比較する。今回の支持還元・Poisson帰属の文献上の新規性の網羅的確認は未完である。

純混合mixed≤7の全閉点の帰属、全Poisson概型の106成分と既存の一般局所環、固定P0の既知四成分を保持し、成分数の下界を増やしていない。次の主入力であるmixed8のβ≠0の全帰属、全Poisson概型とP0の成分尽性・全局所環は未完である。各pureが零・相異なる共点三直線・三重直線に限られるという未帰属領域の整理も保持する。全既存証明・数学checkerを一括再検証したとの主張ではない。

全体静的監査はPASSであり、191 checker・192コマンド・18群、106成分・26分類領域、198 TeXソース・1654ラベル・29使用文献キーを照合した。74共通/検証モジュール、117単独checker、331本の局所import依存を検査した。LuaLaTeX・latexmkで648頁・238しおりのPDFとSyncTeXを生成した。最終ログの未定義参照・引用、重複ラベル、文字欠落、Overfull/Underfull、LaTeX errorは零である。既存のnamerefのlabel再定義警告とltjsarticleの旧形式フォント命令警告は残る。表紙と新四節の代表頁（PDF pp.91,93,95,97,98,101,105）の画像を確認し、欠けを認めなかった。階数七の全帰属定理は5.94、PDF p.101にある。全648頁の目視を意味しない。静的監査は数学checkerを実行せず、組版成功は数学的主張の証明を意味しない。

PDFとSyncTeXの出力先は `build/`。日本語パッケージ・フォントを含むTeX Live環境が必要であり、VS Code UIでのSyncTeX操作は今回実施していない。PDFと組版中間物はGitでは追跡しない。
