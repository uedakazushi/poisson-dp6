# 分類範囲と証明を選ぶ地図

2026-12-10 / v0.67。[研究方針](../00_research_plan.md)で課題を選んだ後、この地図で適用範囲と証明の入口を確認する。正確な主張・仮定・十分な証明は[主原稿](../papers/poisson-dp6.tex)、個別の正常形・障害・再開入力は主題別ノートが正本である。検索用の同じ入口を[classification_routes.json](../computations/classification_routes.json)に置く。これは全定理の依存表ではなく、分類を進めるための主要な適用関係の索引である。

<a id="coverage"></a>

## 1. 入力のどこまでが帰属済みか

以下の「全帰属」は、指定条件を満たす**全Poisson閉点**が認定済み成分の有限和に属することを意味する。固定pure切片の根基性、その切片自体の既約成分、全成分交叉や特殊点の局所環まで決定したという意味ではない。一般Poisson階数と、8×8混合係数行列の階数も区別する。

| 最初に確認する条件 | 現在の結論 | 安定した証明ラベル・入口 |
|---|---|---|
| 一般Poisson階数が2以下 | 全帰属。全Poisson概型の一般階数2の成分は正確に8 | [階数二の総括](../papers/sections/product_ranktwo_exhaustion.tex)、`cor:product-all-ranktwo-membership`、`cor:product-eight-ranktwo-components` |
| 一方pureが被約既約三次 | 滑らか・節点・尖点を全帰属 | [被約既約pure](../papers/sections/product_singular_pure_classification.tex)、`thm:product-integral-pure-exhaustive` |
| 一方pureが滑らかな二次曲線＋直線 | 割線・接線、全モノドロミーと全水平残余を全帰属 | [二次曲線型の総括](../papers/sections/product_conic_exhaustiveness.tex)、`thm:product-conic-line-pure-exhaustive` |
| 一方pureが二重直線＋別線 | 全境界・全最高次係数・全第二pureを全帰属 | [二重直線型の総括](../papers/sections/product_doubleline_exhaustiveness.tex)、`thm:product-doubleline-pure-exhaustive` |
| 一方pureが三角形 | 全閉点を帰属。他方pure・全混合係数・一般Poisson階数に追加仮定なし | [三角形型の総括](../papers/sections/product_triangle_exhaustiveness.tex)、`thm:product-triangle-pure-exhaustive` |
| 一方pureが三角形で、少なくとも一辺の逆像がPoisson因子 | 全帰属。因子交換・全零係数・全P,Qを含む | [三角形の全アフィン帰属](../papers/sections/product_triangle_cross_membership.tex)、`cor:product-triangle-poisson-boundary-exhaustive` |
| 一方pureが三角形で、少なくとも一束が正則冪零元を含む | 一次元正則型と二次元三型の全帰属。最高次係数・他方pureに仮定なし | [正則境界の総括](../papers/sections/product_triangle_regular_reduction.tex)、`thm:product-triangle-regular-boundary-exhaustive` |
| 一方pureが三角形で、三つの平方零境界束が全て二次元 | 全配置を尽くし、独立共通像はK_vee、独立共通核はK_sに全帰属 | [配置と全帰属](../papers/sections/product_triangle_squarezero_configurations.tex)、`thm:product-triangle-three-two-dimensional-boundaries` |
| 一方pureが三角形で、全束平方零かつ一次元束の両端が非零 | rank2または別のPoisson境界へ全帰属 | [一次元束](../papers/sections/product_triangle_squarezero_line.tex)、`thm:product-triangle-squarezero-line-two-endpoints` |
| 三角形の全束平方零で、P=E02,R=0かつL非零 | L独立とL非零比例を全帰属。零端点統括への還元段階 | [独立端係数](../papers/sections/product_triangle_squarezero_endpoint.tex)、[非零比例](../papers/sections/product_triangle_squarezero_endpoint_proportional.tex)、`cor:product-triangle-squarezero-two-zero-endpoints` |
| 両pureが零、mixed≤4 | 全閉点を帰属。mixed4はP0_4∪M、左右支持のLie性も結論として従う | [混合階数四の全帰属](../papers/sections/product_puremixed_resonant_support.tex)、`thm:product-puremixed-rankfour-membership` |
| 両pureが零、mixed5 | 全閉点がMへ帰属。少なくとも一方がBorelとなり、反対側は非Lieでもよい | [五次元支持の全帰属](../papers/sections/product_puremixed_rankfive_structure.tex)、`thm:product-puremixed-rankfive-membership` |
| 両pureが零、mixed6 | 全閉点がMへ帰属。少なくとも一方が最大放物となり、反対側は非Lieでもよい | [六次元支持の全帰属](../papers/sections/product_puremixed_ranksix_geometry.tex)、`thm:product-puremixed-ranksix-membership` |
| 両pureが零、mixed7 | 全閉点がMへ帰属。両支持はZ0³=Iの跡直交超平面へ共役され、ともに非Lie | [七次元支持の全Jacobiと帰属](../papers/sections/product_puremixed_rankseven_jacobi.tex)、`thm:product-puremixed-rankseven-membership` |
| 両pureが零、mixed8かつスペクトル三次式β=0 | 同表現・双対Casimirの二軌道へ全帰属。同表現はM、双対はP0_8 | [零スペクトル三次式](../papers/sections/product_puremixed_spectral_cubic.tex)、`thm:product-puremixed-zero-spectral-cubic` |
| 両pureが零、mixed8（全体） | 全閉点がM∪P0_8へ帰属。M以外は双対Casimir軌道 | [開Cartan軌道](../papers/sections/product_puremixed_rankeight_cartan.tex)、`thm:product-puremixed-rankeight-membership` |
| 両pureが零（全体） | 混合階数・一般Poisson階数を制限せず全Poisson既知成分へ帰属 | [純混合全体の総括](../papers/sections/product_puremixed_rankeight_cartan.tex)、`cor:product-puremixed-all-membership` |
| 固定部分概型P0の成分 | 正確にM19、P0_2 16、P0_4 16、D0（13次元）、P0_8 9の五成分。D0の一般横断環は長さ6・Hilbert(1,4,1)のGorenstein環、他四成分は一般滑らか | [固定P0の五成分](../papers/sections/product_puremixed_five_components.tex)、`thm:product-puremixed-five-components` |
| 共点三直線、三境界が全てPoisson因子 | 全閉点を既知成分へ帰属。第二pureも共点ならZ_TT、三重ならN_x^ham、零ならN_x | [全境界Poisson枝](../papers/sections/product_concurrent_logarithmic.tex)、`thm:product-concurrent-logarithmic-membership` |
| 共点三直線、独立共通像対 | 放物枝は空。全閉点が既知十八次元C_concに帰属 | [共通像の全帰属](../papers/sections/product_concurrent_common_image.tex)、`prop:product-concurrent-common-image-parabolic-empty` |
| 共点三直線、共点の混合対が非零 | 独立共通像・独立共通核・比例対の全閉点を帰属 | [全非零対の帰属](../papers/sections/product_concurrent_proportional.tex)、`cor:product-concurrent-nonzero-center-membership` |
| 共点三直線、R=L=B=0、dim〈P,C,K〉=2 | 全閉点を帰属。rank4の四変数族は全B^triangle | [零対の独立境界](../papers/sections/product_concurrent_zero_center.tex)、`thm:product-concurrent-zero-center-independent-membership` |
| 共点三直線／零pure | 非零対・独立境界・従属二入力を合わせて全閉点を帰属 | [全閉点帰属](../papers/sections/product_concurrent_zero_center.tex)、`cor:product-concurrent-zero-pure-exhaustive` |
| 両pureが共点三直線、両共点対が零 | π_ac=0。16変数16二次式＋任意双一次H0へ必要十分還元。F=0/G=0とAB+FG=0は帰属済み | [有限入力](../papers/sections/product_concurrent_both_zero.tex)、`prop:product-concurrent-both-zero-finite-input` |
| 共点三直線、全体 | 未帰属点はR=L=0かつB≠0に限る | [零対の再開入力](product_line_boundaries.md#concurrent-zero-center) |
| 三重直線、最高次独立共通核 | 全閉点を帰属。第二pure零・共点三直線は不可能。三重線のΦ1は全C_conc、Φ0は全K_s | [全補完](../papers/sections/product_tripleline_common_kernel.tex)、`thm:product-tripleline-common-kernel-completion` |
| 三重直線、全体 | 相互積零四入力のうち独立共通核は完了。零・比例・独立共通像の三入力が未完 | [四入力還元](../papers/sections/product_tripleline_squarezero_reduction.tex)、[残る入力](product_line_boundaries.md#tripleline-input) |

階数二・被約既約・二次曲線＋直線・二重直線＋別線・三角形の尽性を合わせた `cor:product-remaining-pure-three-types` により、未帰属点の各pureは零・相異なる共点三直線・三重直線の三型に限る。両pure零と共点三直線／零pureの全帰属を合わせると、因子交換を除く未完の組合せは零／三重直線、共点／共点、共点／三重直線、三重直線／三重直線の四型である。これは新成分が各型に存在するという主張ではない。106成分の相異性と一般局所環は[成分表](../papers/sections/product_component_catalogue.tex)に集約する。

### 残る三型の組合せ

`未完` は型全体の帰属が未証明であることを表す。どのセルでも一般Poisson階数2以下は既に帰属している。

| 第一pure ＼ 第二pure | 零 | 共点三直線 | 三重直線 |
|---|---|---|---|
| 零 | 全閉点の全Poisson成分への帰属は完了。固定P0の成分・局所構造は別問題 | 全帰属 | 未完 |
| 共点三直線 | 全帰属 | 未完 | 未完 |
| 三重直線 | 未完 | 未完 | 未完 |

この表は層の既約性や新成分数を予測するものではない。少なくとも一方が三角形である組合せは、境界に追加条件なく全帰属した。

<a id="triangle-input"></a>

## 2. 完了した三角形分類の依存と再利用する入力

全体系は第一pureを `A=ab` として

\[
U=aA_0+P+bR+a^2K+abL,\qquad
V=bH+Q+aS+abK+b^2L
\]

と書き、八つの跡零行列の全64係数と第二pureの全10係数を保つ。必要十分式は[全係数還元](../papers/sections/product_triangle_pure_reduction.tex)の `eq:product-triangle-flat-ten` と `eq:product-triangle-cubic-eight`。順序付き境界束は `(P,R),(Q,S),(K,L)` である。

[統括証明](../papers/sections/product_triangle_exhaustiveness.tex)は、Poisson境界のある場合、正則冪零元を含む場合、三つの二次元平方零束、一次元平方零束の両端非零、零端点の順に全場合を覆う。各束の抽象GL2基底変更をsourceの射影変換として用いない。

最後の `P=E02,R=L=0,K≠0` では、跡直交性から実target共役で次の五型へ還元する。

| Kの正常形 | 全係数からの結論 | 証明の入口 |
|---|---|---|
| E10、E21 | それぞれ純粋式のd²係数2、c²d係数−2が矛盾。解なし | [非可換二型](../papers/sections/product_triangle_zeroend_noncommuting.tex) |
| κE02、κ≠0 | Q=S=B=0。A0,Hの全補完も決定 | [五正常形と比例型](../papers/sections/product_triangle_zeroend_proportional.tex) |
| E01（独立共通像） | 全共鳴値でQ=S=B=0 | [独立可換二型](../papers/sections/product_triangle_zeroend_commuting.tex) |
| E12（独立共通核） | B=d(αc+βd+γcd+δd²)、αδ−βγ=−1。二次曲線＋割線または二重直線＋別線へ帰属 | [独立可換二型](../papers/sections/product_triangle_zeroend_commuting.tex) |

この最後の幾何的帰着で使う二重直線型の尽性は、三角形全体の尽性に依存しない。定数pivotによる全係数消去と、実際の座標変換・既知成分の閉性を区別する。固定pure切片の根基性、全局所環、未知の成分数について結論を追加しない。

`K=L=0` の切片に固有の `RS=SR=0` を全系へ流用しない。全系のgrading式には `[Q,K]`、`[L,P]` が加わる。十分な証明は原稿へ置き、具体的な再利用可能なpencilと障害は[境界ノート](product_line_boundaries.md#triangle-next)に保持する。

<a id="pure-zero-input"></a>

## 3. 純混合の残部を混同しない

P0は `A=B=0` を課した64変数の部分概型である。P0の成分性、指定mixed階数層の成分性、全84変数のPoisson概型の成分性は、それぞれ異なる主張である。

| 入力 | 使える確定結果 | 保持する残部 |
|---|---|---|
| mixed≤3 | 一般Poisson階数4はCartan型とSS型へ全帰属し、一般階数2以下の既証分類と合わせて全閉点を処理 | 全境界の局所環は別問題 |
| mixed4 | 支持に仮定なく全閉点がP0_4∪Mへ帰属。左右支持はともにLieで、一側の導来次元は2 | 固定P0の根基性や全成分交叉の局所環は別問題 |
| mixed5 | 任意支持から少なくとも一方がBorelへ還元され、全点がMへ帰属。両側非Borelは存在しない | 固定P0の概型構造や全境界の局所環は別問題。反対側のLie性は結論しない |
| mixed6 | 全点で少なくとも一側が最大放物となり、全てMに帰属。両側q=8は存在しない | 固定P0の全概型構造や全境界の局所環は別問題。反対側非Lieの実例がある |
| mixed7 | 全閉点がMへ帰属。両支持は非Lieで同じ一共役型。全49係数からGL3表示へ還元し、固定支持の全解は既約六次元 | 固定P0の全概型構造や全境界の局所環は別問題 |
| mixed8 | 全点がM∪P0_8へ帰属。可逆な片側Jacobi解はMと行列転置Mの二成分、後者の全Poisson点は双対Casimir | 全体の閉点帰属と固定P0の低階数成分・交叉・冪零構造を区別する |

全mixed4の証明は、[一般四平面の構造](../papers/sections/product_puremixed_rankfour_structure.tex)の `thm:product-puremixed-four-one-lie`、[共線三空間を含む支持](../papers/sections/product_puremixed_collinear_four.tex)の `thm:product-puremixed-collinear-four-membership`、[共鳴型と全帰属](../papers/sections/product_puremixed_resonant_support.tex)へ進む。両支持のLie性は `cor:product-puremixed-rankfour-both-lie` の結論であり、最初の仮定ではない。

全mixed5では、[小括弧像の分類](../papers/sections/product_puremixed_five_bracket.tex)、[全Jacobiの支持障害](../papers/sections/product_puremixed_five_exclusions.tex)、[外積像の下界と全帰属](../papers/sections/product_puremixed_rankfive_structure.tex)を組み合わせる。任意五平面のq≥3、q≠4、k≥5と相互不等式を用い、q=3はBorel、両側q=5は二つの最終正常形のJacobi矛盾により排除する。Borel支持での全40係数正常化とMへの全パラメーター変形は既存の `thm:product-puremixed-borel-membership` に置く。これらは既存成分への帰属であり、全Poisson概型の106成分という下界を増やさない。

全mixed6では、[最大共線三空間を含む支持](../papers/sections/product_puremixed_ranksix_collinear.tex)と[跡直交pencilの退化曲線](../papers/sections/product_puremixed_ranksix_geometry.tex)を用いる。両側q=8ならk≤7となり、外積核とGrassmannianの交わりから四つの幾何分岐を得る。実共役正常化・次数別外積像・最小冪零直交元による超平面障害で全分岐を排除し、少なくとも一側を最大放物へ還元する。その後は既存の `thm:product-puremixed-parabolic-membership` を使う。全閉点の帰属であり、全Poisson概型の106成分という下界は不変である。

mixed7では[Cartan三形式による支持還元](../papers/sections/product_puremixed_rankseven_cartan.tex)を使い、全Jordan型からtr(Z²)=0かつdet Z≠0という一型だけを残す。根基が一線となる三形式の11次元空間の完全計算と、rad R*φ=ker Rの同定が根拠である。二つの双線型形式と六次元三形式でGL3表示へ還元し、残余Jacobiをt³+n0n1n2=1で解く。固定支持の全解の既約性と、M内の通過点での固定pure零接次元19から、`thm:product-puremixed-rankseven-membership` により全点をMへ帰属する。全49係数の再現入力と証明依存は[純混合ノート](product_pure_zero.md#rank-seven)に置く。

mixed7/8に共通する[三次代数束](../papers/sections/product_puremixed_spectral_cubic.tex)とスペクトル三次式は、支持のLie性を仮定しない。β=0はmixed7で排除され、mixed8で同表現・双対Casimir二型へ帰属する。同表現の純混合pencil全体のM帰属には、既知の境界点で固定pure零のJacobi微分が45となる滑らかさを用いる。mixed8の全帰属は[Cartan開軌道の二成分](../papers/sections/product_puremixed_rankeight_cartan.tex)から得られる。[片側だけJacobiとなる混合階数八の反例](product_pure_zero.md#spectral-cubic)が示すように、代数束や片側条件の分類をそのまま全Poisson分類と同一視したものではない。固定P0では低階数のD0族が追加の13次元成分となる。一般Poisson階数二と四の分類を合わせた七族閉被覆とN_x^0,N_y^0⊂Mにより、正確に五成分で尽くされる。D0の一般完備局所環は13個の滑らかな変数と長さ6の横断環A6の完備テンソル積である（`thm:product-puremixed-radial-local-ring`）。全交叉・開軌道外の局所構造は未完である。

<a id="proof-methods"></a>

## 4. 帰属・成分性・局所環の証明を選ぶ

| 目的 | 必要な根拠 | 適用範囲を誤らないための条件 |
|---|---|---|
| 正常形を既存族と同定する | 許されたsource/target射影変換と全体尺度による全六係数の等式 | 支持の抽象Lie同型や部分係数の一致だけでは不十分。pure間の相対係数を保つ |
| 既存成分の閉包へ入れる | 全パラメーターでPoissonとなる実際の代数族と、稠密開部分の帰属 | 接空間方向・有限jetだけでは実族にならない。特殊値を除算で捨てない |
| 一点の既知成分から族全体を帰属させる | 像の既約性と、その一点を通る全Poisson成分の一意性 | 単に既約曲線の一点が既知成分に属するだけでは不足。[放物支持の証明](../papers/sections/product_puremixed_parabolic.tex)を参照 |
| 全Poisson概型の滑らかな成分を認定する | 全84方向のJacobi微分J、実族または群・尺度軌道の微分D、JD=0と相補的階数 | 固定pure切片の接空間と取り違えない。有限体の非零minorはQQ階数の下界であり、上界には恒等式等が必要 |
| 一般非被約構造を認定する | 実族の開集合上の普遍横断方向、余核障害、高次残余方程式の制御 | 一点の障害や接錐の上界から一般完備局所環・全準素分解を結論しない |
| 新成分を既存成分と区別する | 次元・一般階数・成分全体の閉条件・正確な一般局所環など | 特殊点では階数や純粋曲線型が変わる。同じ不変量は同一成分への帰属の証明にならない |

特に、点の混合階数と成分の一般混合階数を一致させて候補検索してはいけない。純混合mixed5の全点は、一般mixed8の既存成分Mに属することが上の定理で確定している。成分の一般不変量による検索と、任意の点の帰属判定を区別する。

<a id="verification"></a>

## 5. 必要な検算だけへ進む

証明ラベルを選び、[計算索引](../computations/README.md)の対応行で実行内容を確認する。三角形全入力なら最初は次でよい。

```sh
python computations/run_checks.py --deps check_product_triangle_pure_reduction.py
python computations/check_product_triangle_pure_reduction.py
```

関連群の全実行が必要かは、変更した共通関数と証明の範囲に応じて決める。`--deps` は推移依存と影響先を表示し、`--dry-run` は予定コマンドを表示するだけである。分類routesの関連checkerは入口であり、その終了だけで定理全体の論理・幾何的尽性・文献上の新規性を確認したことにはならない。

特殊点のϑ・Ξ0・ω0・Casimirは[局所構造ノート](product_local_geometry.md)から対象を選ぶ。全体の新成分探索と、既知成分上の形式枝・冪零層の決定を別の課題として進める。
