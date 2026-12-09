# 分類範囲と証明を選ぶ地図

2026-12-10 / v0.57。[研究方針](../00_research_plan.md)で課題を選んだ後、この地図で適用範囲と証明の入口を確認する。正確な主張・仮定・十分な証明は[主原稿](../papers/poisson-dp6.tex)、個別の正常形・障害・再開入力は主題別ノートが正本である。検索用の同じ入口を[classification_routes.json](../computations/classification_routes.json)に置く。これは全定理の依存表ではなく、分類を進めるための主要な適用関係の索引である。

<a id="coverage"></a>

## 1. 入力のどこまでが帰属済みか

以下の「全帰属」は、指定条件を満たす**全Poisson閉点**が認定済み成分の有限和に属することを意味する。固定pure切片の根基性、その切片自体の既約成分、全成分交叉や特殊点の局所環まで決定したという意味ではない。一般Poisson階数と、8×8混合係数行列の階数も区別する。

| 最初に確認する条件 | 現在の結論 | 安定した証明ラベル・入口 |
|---|---|---|
| 一般Poisson階数が2以下 | 全帰属。全Poisson概型の一般階数2の成分は正確に8 | [階数二の総括](../papers/sections/product_ranktwo_exhaustion.tex)、`cor:product-all-ranktwo-membership`、`cor:product-eight-ranktwo-components` |
| 一方pureが被約既約三次 | 滑らか・節点・尖点を全帰属 | [被約既約pure](../papers/sections/product_singular_pure_classification.tex)、`thm:product-integral-pure-exhaustive` |
| 一方pureが滑らかな二次曲線＋直線 | 割線・接線、全モノドロミーと全水平残余を全帰属 | [二次曲線型の総括](../papers/sections/product_conic_exhaustiveness.tex)、`thm:product-conic-line-pure-exhaustive` |
| 一方pureが二重直線＋別線 | 全境界・全最高次係数・全第二pureを全帰属 | [二重直線型の総括](../papers/sections/product_doubleline_exhaustiveness.tex)、`thm:product-doubleline-pure-exhaustive` |
| 一方pureが三角形で、少なくとも一辺の逆像がPoisson因子 | 全帰属。因子交換・全零係数・全P,Qを含む | [三角形の全アフィン帰属](../papers/sections/product_triangle_cross_membership.tex)、`cor:product-triangle-poisson-boundary-exhaustive` |
| 一方pureが三角形で、少なくとも一束が正則冪零元を含む | 一次元正則型と二次元三型の全帰属。最高次係数・他方pureに仮定なし | [正則境界の総括](../papers/sections/product_triangle_regular_reduction.tex)、`thm:product-triangle-regular-boundary-exhaustive` |
| 一方pureが三角形で、三つの平方零境界束が全て二次元 | 全配置を尽くし、独立共通像はK_vee、独立共通核はK_sに全帰属 | [配置と全帰属](../papers/sections/product_triangle_squarezero_configurations.tex)、`thm:product-triangle-three-two-dimensional-boundaries` |
| 一方pureが三角形で、全束平方零かつ一次元束の両端が非零 | rank2または別のPoisson境界へ全帰属 | [一次元束](../papers/sections/product_triangle_squarezero_line.tex)、`thm:product-triangle-squarezero-line-two-endpoints` |
| 三角形の全束平方零で、P=E02,R=0かつL非零 | L独立とL非零比例を全帰属。残部はR=L=0 | [独立端係数](../papers/sections/product_triangle_squarezero_endpoint.tex)、[非零比例](../papers/sections/product_triangle_squarezero_endpoint_proportional.tex)、`cor:product-triangle-squarezero-two-zero-endpoints` |
| 両pureが零 | 部分的に帰属。固定部分概型P0は少なくとも4成分、全体は未完 | [純混合支持](product_pure_zero.md#general-support) |
| 相異なる共点三直線、または三重直線 | 既知成分と指定族はあるが、純粋型全体の尽性は未完 | [残る境界入力](product_line_boundaries.md#doubleline-next) |

初めの四つの尽性を合わせた `cor:product-remaining-pure-four-types` により、未帰属点の各pureは零・三角形・相異なる共点三直線・三重直線の四型に限る。三角形のPoisson境界・正則境界・三二次元平方零束・両端非零一次元束の定理が、この残部を零端点のある一次元束へ狭める。これは新成分が各型に存在するという主張ではない。106成分の相異性と一般局所環は[成分表](../papers/sections/product_component_catalogue.tex)に集約する。

### 残る四型の組合せ

`未完` は型全体の帰属が未証明であること、`△条件付き` は三角形因子の少なくとも一辺がPoisson境界、正則冪零元を含む束がある場合、全束平方零で三束が全て二次元の場合、または一次元束の両端が非零の場合に帰属済みであることを表す。どのセルでも一般Poisson階数2以下は既に帰属している。

| 第一pure ＼ 第二pure | 零 | 三角形 | 共点三直線 | 三重直線 |
|---|---|---|---|---|
| 零 | P0全体は未完 | △条件付き | 未完 | 未完 |
| 三角形 | △条件付き | △条件付き | △条件付き | △条件付き |
| 共点三直線 | 未完 | △条件付き | 未完 | 未完 |
| 三重直線 | 未完 | △条件付き | 未完 | 未完 |

両pureが三角形なら、いずれかの因子で一本でもPoisson境界があれば帰属する。残り得る点では両因子の全境界が非対数的であり、全境界束の全元が平方零で、各因子に少なくとも一つの零端点付き一次元境界束が必要である。この表は層の既約性や新成分数を予測するものではない。

<a id="triangle-input"></a>

## 2. 次の三角形研究で保持する完全入力

第一pureを `A=ab` とすると、

\[
U=aA_0+P+bR+a^2K+abL,\qquad
V=bH+Q+aS+abK+b^2L
\]

であり、八つの跡零行列の全64係数と第二pureの全10係数を残す。未帰属部分では

\[
(P,R)\ne(0,0),\qquad
(Q,S)\ne(0,0),\qquad
(K,L)\ne(0,0)
\]

を課す。「対が非零」は、対の両行列が個別に非零という意味ではない。

必要十分式は[全係数還元](../papers/sections/product_triangle_pure_reduction.tex)の `eq:product-triangle-flat-ten` と `eq:product-triangle-cubic-eight`。三つの境界束の全元が冪零であることは必要条件であり、これだけでJacobi条件は尽くされない。

正則冪零を含む四つの境界型は[全帰属定理](../papers/sections/product_triangle_regular_reduction.tex)で尽くした。現在の残部では、全六行列が平方零であり、

\[
PR=RP=QS=SQ=KL=LK=PQ=QP=SK=KS=LR=RL=0
\]

が必要となる。各束は一次元最小冪零型、二次元共通像型、二次元共通核型に限られる。この必要条件を全Poisson条件と取り違えない。三束が全て二次元の場合と一次元束の両端非零部分は全帰属した。零端点でLが独立な場合と非零比例する場合も全帰属した。残る入力を実変換でP=E02、R=L=0にし、Qの冪零中心化条件、Hの全gradingとA0,S,K,Bの全41係数を保つ。さらにtr(PK)=0が必要であり、PK=0またはKP=0の二分岐とQの像・核分岐を交叉も含めて解く。束を張る空間の抽象GL2基底変更と、sourceの許された射影変換は同じではない。

`K=L=0` の全アフィン切片は帰属済みなので再探索しない。その切片での `RS=SR=0` を全系へ流用もしない。全系のgrading式には `[Q,K]`、`[L,P]` が加わる。具体的な変数・再利用できるpencilは[境界ノート](product_line_boundaries.md#triangle-next)を参照する。

<a id="pure-zero-input"></a>

## 3. 純混合の残部を混同しない

P0は `A=B=0` を課した64変数の部分概型である。P0の成分性、指定mixed階数層の成分性、全84変数のPoisson概型の成分性は、それぞれ異なる主張である。

| 入力 | 使える確定結果 | 保持する残部 |
|---|---|---|
| mixed≤3、一般Poisson階数4 | Cartan型とSS型の被約局所閉層を尽くし、既存成分へ帰属 | 全境界の局所環は別問題 |
| mixed4 | 所定のembedded aff1⊕aff1が一方の支持なら全帰属 | 一般支持対。抽象Lie同型だけでは既証定理を適用しない |
| mixed5 | 実際のPoisson族の例と、全支持の必要十分条件がある | 全支持対と全係数同型の帰属 |
| mixed6 | 括弧像が不足する支持は最大放物型で、その全テンソルはMに帰属 | 両支持の括弧像がsl3全体となる非Lie型 |
| mixed7 | 跡直交元をZ,WとするとZ²≠0、W²≠0 | 半単純・非半単純を含む全Jordan型。Z,Wの冪零性は仮定しない |
| mixed8 | 一般mixed8の既知成分M・P0_8と具体例がある | これらの存在から全mixed8層の帰属やP0全体の尽性は導かない |

再開時は[支持の必要十分条件](product_pure_zero.md#general-support)、`prop:product-puremixed-support-jacobi` から始める。支持の括弧像だけでなく、外積核と全可逆係数同型を保持する。mixed7の既知例には `Z³=−I` となる代表があり、正則冪零だけへ絞る根拠にはならない。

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

特に、mixed5の点の帰属候補を探す際、一般mixed5の成分だけに検索を絞ると候補を落とす。一般mixed6以上の成分の特殊点である可能性もある。成分の一般不変量による検索と、任意の点の帰属判定を区別する。

<a id="verification"></a>

## 5. 必要な検算だけへ進む

証明ラベルを選び、[計算索引](../computations/README.md)の対応行で実行内容を確認する。三角形全入力なら最初は次でよい。

```sh
python computations/run_checks.py --deps check_product_triangle_pure_reduction.py
python computations/check_product_triangle_pure_reduction.py
```

関連群の全実行が必要かは、変更した共通関数と証明の範囲に応じて決める。`--deps` は推移依存と影響先を表示し、`--dry-run` は予定コマンドを表示するだけである。分類routesの関連checkerは入口であり、その終了だけで定理全体の論理・幾何的尽性・文献上の新規性を確認したことにはならない。

特殊点のϑ・Ξ0・ω0・Casimirは[局所構造ノート](product_local_geometry.md)から対象を選ぶ。全体の新成分探索と、既知成分上の形式枝・冪零層の決定を別の課題として進める。
