# 論文の読み方とソース構成

2026-12-10 / v0.67。研究再開は [研究方針](../00_research_plan.md) から始める。主たる日本語LuaLaTeX原稿は [poisson-dp6.tex](poisson-dp6.tex) であり、導入・中心結果・基礎構成・未解決問題の本文を持つ一つの論文である。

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
| 固定pure零部分概型と一般支持 | [純混合構造](chapters/product_puremixed.tex) | 全purezeroの全Poisson既知成分への帰属は `cor:product-puremixed-all-membership`。固定P0は `thm:product-puremixed-five-components` により正確五成分。D0（13次元）は一般非被約・接17、残る四成分は一般滑らか。D0の一般横断環は `thm:product-puremixed-radial-local-ring` により長さ6・Hilbert(1,4,1)のGorenstein環。全交叉と特殊点局所環は未完 |
| 二次曲線と直線を持つ純粋型 | [成分と対数接続](chapters/product_conic_components.tex) | [モノドロミー還元](chapters/product_monodromy.tex)から下表の残余型別の節へ進み、[尽性の総括](sections/product_conic_exhaustiveness.tex)の `thm:product-conic-line-pure-exhaustive` に戻る |
| 三直線型の尽性と残る入力 | [三角形境界](chapters/product_triangle_boundaries.tex)、[二重直線の全尽性](sections/product_doubleline_exhaustiveness.tex) | 二重直線＋別線は `thm:product-doubleline-pure-exhaustive` で全帰属。定数E10の[半単純](sections/product_doubleline_constant_semisimple_remainder.tex)・[平行移動](sections/product_doubleline_constant_translation.tex)・[Jordan](sections/product_doubleline_minimal_constant_exceptional.tex)は全閉点を覆う。三角形は[全尽性の総括](sections/product_triangle_exhaustiveness.tex)、`thm:product-triangle-pure-exhaustive`で全閉点を帰属。Poisson境界・正則境界・二次元平方零三束・一次元束から、最後の二つの零端点の五正常形までを尽くす。未帰属pureは零・共点三直線・三重直線に限り、次の優先入力は共点三直線の零対かつ非零第二pureと、三重直線の相互積零四入力 |
| 一般非被約構造と特殊点の局所環 | [一般二重成分](chapters/product_supports.tex)、[長3](sections/product_doubleline_resonance_constant.tex)・[長4](sections/product_doubleline_resonance_zero.tex)の成分 | [局所構造の入口](#局所構造を読む入口)を参照。普遍核・相対二次障害から全局所環を決める。接錐の上界・実枝・被約完備環と区別する |
| 楕円曲線・相対モジュライ | [三次形式上の行列式構成](chapters/product_elliptic.tex) | `thm:product-determinantal-chart`、[三次接続と特異純粋曲線](chapters/product_integral_pure.tex) |
| 曲面切断と旗三様体 | 主原稿の `sec:cube`、[旗の幾何と延長](chapters/flag_geometry.tex) | [成分構成](chapters/flag_components.tex) → [全五成分の尽性](chapters/flag_exhaustiveness.tex) → [非被約構造](chapters/flag_scheme.tex) |
| 先行研究と適用仮定 | [先行研究の比較](sections/introduction_literature.tex) | [references.bib](references.bib)。定理番号・適用しない仮定・新規性の未確認点を保持する |

## ソースを編集するときの入口

`chapters/` は主題ごとの節見出し・短い案内・証明の読み込み順を管理する。`sections/` は個別の定理と証明を置く。既存の [product_classification.tex](sections/product_classification.tex) は四次元積全体の読み込み入口であり、長い証明本文や個々の計算は以下の主題単位から辿る。

| 主題 | 統括ソース | 主な内容・証明入口 |
|---|---|---|
| SNC・支持・二重成分 | [product_supports.tex](chapters/product_supports.tex) | [SNCと混合階数二支持](sections/product_snc_supports.tex)、[従属支持](sections/product_dependent_supports.tex)、Hamilton場と二重直線の一般二重成分 |
| 純混合 | [product_puremixed.tex](chapters/product_puremixed.tex) | rank3全帰属、SS型、固定pure零成分、一般支持、余次元一障害。[一般mixed4の構造](sections/product_puremixed_rankfour_structure.tex)、[Borel正常族](sections/product_puremixed_borel.tex)、[共線三空間を含む四支持](sections/product_puremixed_collinear_four.tex)、[Lie4分類と全mixed4帰属](sections/product_puremixed_resonant_support.tex)、[五平面の括弧像](sections/product_puremixed_five_bracket.tex)、[五支持のJacobi障害](sections/product_puremixed_five_exclusions.tex)、[全mixed5帰属](sections/product_puremixed_rankfive_structure.tex)、[共線三空間を含む六支持](sections/product_puremixed_ranksix_collinear.tex)、[退化曲線と全mixed6帰属](sections/product_puremixed_ranksix_geometry.tex)、[Cartan三形式とmixed7支持](sections/product_puremixed_rankseven_cartan.tex)、[双線型形式とGL3表示](sections/product_puremixed_rankseven_metric.tex)、[全Jacobiとmixed7全帰属](sections/product_puremixed_rankseven_jacobi.tex)、[三次代数束とスペクトル三次式](sections/product_puremixed_spectral_cubic.tex)、[開Cartan軌道とmixed8全帰属](sections/product_puremixed_rankeight_cartan.tex)、[固定P0の五成分](sections/product_puremixed_five_components.tex)、[D0の長さ6横断環](sections/product_puremixed_radial_local.tex) |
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
| 共点・三重直線の全係数還元 | [product_concurrent_triple_boundaries.tex](chapters/product_concurrent_triple_boundaries.tex) | [共通像](sections/product_concurrent_common_image.tex)・[共通核](sections/product_concurrent_common_kernel.tex)・[非零比例対](sections/product_concurrent_proportional.tex)の全帰属、[共点三直線／零pureの全帰属](sections/product_concurrent_zero_center.tex)、[全境界Poisson枝](sections/product_concurrent_logarithmic.tex)、[両共点零対の有限入力](sections/product_concurrent_both_zero.tex)、[三重直線四最高次](sections/product_tripleline_squarezero_reduction.tex)・[共通核の全帰属](sections/product_tripleline_common_kernel.tex)。全体の尽性は未完 |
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

共点三直線／零pureの全閉点帰属を完了した。既存の非零共点対の全帰属、零対の境界構造・独立境界の全帰属に、従属二入力の全帰属を合わせた結果である。非共鳴四変数族は全I_yへ入り、共鳴八変数二式の主閉包は全C_x^tr、二つの例外A6は二重直線への普遍pencilにより帰属する。共点型の未帰属点はR=L=0かつB≠0に限る。両共点の零対ではπ_ac=0を証明し、全入力を16変数二次系へ還元した。三重直線の最高次共通核型もΦ0⊂K_sとΦ1⊂C_concにより全帰属した。

| 検証対象 | 厳密計算と論理の確認状態 |
|---|---|
| 従属四変数族sigma | 全五変数の大域性と普遍Jacobi、第二pureがεcとなるpencil、因子交換・尺度・両因子射影変換によるI_x六変数族との全六係数一致。作成担当・主担当・別担当AIがchecker全実行PASS。稠密開から全I_yへの閉性を独立読解 |
| 共鳴八変数二式 | 元の全行列とtarget chartの一致、主開k≠0と零枝への全極限、二A6の実交換・普遍pencil、全三変数ω族とC_x^tr族の同定。主閉包の指定点でJ67/D17・JD=0・minor34/3。作成担当と主担当AIの全checker実行PASS、三既約片の被覆と滑らかな通過点による全帰属を独立読解 |
| 共点三直線／零pureの尽性 | 非零共点対・零対の境界二平面・独立境界・従属二入力・全rank≤2・全境界Poisson枝を合わせ、全閉点を覆うことを本文に記載。固定pure切片の概型同型や根基性は結論しない |
| 両共点の零対 | 射影Wronskian、実S3・尺度正常化、p=0,2を保持する定数pivot消去と矛盾係数3、全大域行列と16変数16二次式の一致、F=0枝を検算。作成担当と主担当AIの全実行PASS、別担当AIも正常化と完全入力を独立読解 |
| 三重直線Φ0 | 同表現Casimirの実縮約、全T,U係数の正則性と六係数極限、アフィンSL2の有限変換、六次支配性行列式32/9を検算。作成担当と主担当AIの全checker実行PASS、別担当の独立計算・主担当読解も実施。既存指定点の実微分階数16を主担当が再実行し、16次元掃引の上界と合わせた。全K_s帰属と最高次共通核型の尽性を本文に統合 |

これらは厳密有理数計算・多項式恒等式とAIによる独立読解であり、形式証明器や人間の査読による確認ではない。既存の106成分と一般局所環、純混合全帰属、固定P0の被約五成分とD0の長さ6一般横断環を保持する。今回新しい全Poisson成分は追加していない。既存結果の必要十分系・証明書・成分認定は各本文とcheckerを参照し、全既存証明・全数学checkerを今回一括再検証したとはしない。

Gerstenhaber–Giaquintoのr行列境界退化、Miranda、Hitchin、Lê、Jelisiejew等との一次資料による比較を保持する。今回の具体的な全帰属・尽性の文献上の新規性の網羅的確認は未完である。研究草稿・数式探索・コード作成と独立AI読解の使用は主原稿の方法節に明記している。

全体静的監査はPASS。210 checker・211コマンド・19群、再利用80・単独130・import辺384、106成分・27分類領域、213 TeXソース・1782ラベル・32引用キーを照合した。数学checkerを実行する監査ではない。現行版はLuaLaTeX・latexmkで698頁、253 bookmarkのPDFとSyncTeXを生成した。表紙と新しい証明の代表9頁（1,653–656,658,668–670頁）を表示して確認した。未解決の参照・引用、欠字、overfull/underfull boxは零である。既存のnamerefのlabel再定義とltjsarticleの旧字体命令に関する警告は残る。全698頁の目視確認は行っていない。

PDFとSyncTeXの出力先は `build/`。LuaLaTeX・LuaTeX-ja・日本語フォントを含むTeX Live環境が必要である。実行環境では不足したLuaLaTeX形式とパッケージをリポジトリ外の一時TeX treeで補う。VS Code UIでのSyncTeX操作は今回実施していない。PDFと組版中間物はGitで追跡しない。
