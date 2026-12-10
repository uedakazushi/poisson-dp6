# 研究ノートの入口

2026-12-10 / v0.67。研究全体の目標・優先順位は[研究方針](../00_research_plan.md)、十分な証明は[主原稿](../papers/poisson-dp6.tex)と[論文の読む順](../papers/README.md)、再現手順は[計算索引](../computations/README.md)を正本とする。以下の主題別ノートには、再開に必要な具体入力、再利用できる構成、障害・反例、未決の局所問題、文献比較を置く。

三角形pureを持つ全Poisson閉点に加え、**両pure零の全Poisson閉点も帰属済み**である。統括は `cor:product-puremixed-all-membership`。[mixed4](product_pure_zero.md#rank-four)はP0_4∪M、[mixed5](product_pure_zero.md#rank-five)・[mixed6](product_pure_zero.md#rank-six)・[mixed7](product_pure_zero.md#rank-seven)はMへ入り、[mixed8](product_pure_zero.md#rank-eight)はM∪P0_8に入る。一般Poisson階数二以下とmixed≤3の既証結果を合わせて全閉点を覆う。全Poisson概型の次の主入力は[共点三直線・三重直線](product_line_boundaries.md#doubleline-next)である。

**固定pure零部分概型P0は正確に五つの既約成分を持つ。** M19、P0_2 16、P0_4 16、[両側放射支持D0（13次元）](product_pure_zero.md#fixed-pure-components)、P0_8 9である。D0に沿って一般非被約で、一般接次元17・横断接次元4となり、他四成分は一般に滑らかである。D0の一般横断環は四変数・九二次関係の長さ6、Hilbert関数(1,4,1)のGorenstein環と確定した。残る五成分の交叉・開軌道外の局所構造を副課題として整理し、全Poisson概型の認定成分数106へ加算しない。

[共点三直線](product_line_boundaries.md#concurrent-input)の非零混合対と、共点三直線／零pureの全閉点は帰属済み。零対B=0の従属四変数族は全I_y、共鳴入力の主閉包は全C_x^tr、二例外枝は二重直線への普遍pencilで処理した。共点型の残部はR=L=0かつB≠0で、両共点零対ならπ_ac=0と16変数16二次式まで還元した。[三重直線の最高次束](product_line_boundaries.md#tripleline-input)の独立共通核型は全帰属済みで、Φ0は全K_s、Φ1は全C_concへ入る。残部は零・比例・独立共通像の三入力である。全体の尽性と部分領域の決着を区別する。

## 分類範囲と再開入力の選択

P²×P²では少なくとも106成分を認定しているが、全体の尽性は未完である。一般rank2は正確に8、認定済み一般rank4は98。純混合の全帰属は既存成分への帰属であり、この下界を増やさない。固定P0の五成分尽性とD0の一般非被約性は、全Poisson概型の成分数とは別の結論である。成分の証明は[原稿の成分表](../papers/sections/product_component_catalogue.tex)の `cor:product-components`、個別の不変量・構成定理・検算は[成分索引](../computations/component_catalogue.json)から検索できる。

[分類地図](classification_map.md)には、帰属済み領域の正確な仮定、残る三pure型の対応表、主要な証明依存、再利用できる方法を置く。共点の[独立共通核型の全帰属](product_line_boundaries.md#concurrent-kernel-residual)と、その双対Casimir縮約は再利用可能な構成として保持する。未完入力は[非零第二pureをもつ零対](product_line_boundaries.md#concurrent-zero-center)と三重直線の各残部である。最優先の[共点・三重直線](product_line_boundaries.md#doubleline-next)と、副課題の[固定P0低階数層](product_pure_zero.md#fixed-pure-components)は各ノートの完全入力から再開する。優先順位は研究方針を正本とし、この入口に詳細todoを重複させない。

## 主題別ノート

| 主題 | 保持する知識・用途 |
|---|---|
| [三直線・非被約pureの境界](product_line_boundaries.md) | 共点型の非零対・共点／零pureの全帰属、両共点零対の16変数入力、三重直線の共通核最高次全帰属、三角形pureの全帰属、二重直線型の全尽性、再利用できる正常形と変形 |
| [純混合部分概型と一般支持](product_pure_zero.md) | 全purezeroの全Poisson既知成分への帰属、mixed7のGL3表示・全Jacobi、mixed8の片側二成分と反対側剛性、三次代数束、固定P0の正確な五成分、D0（13次元）の長さ6一般横断環、残る交叉・特殊点局所環 |
| [局所概型と特殊点](product_local_geometry.md) | 共鳴値−3/3/2/2の六成分、ϑの実直線・局所次元17・接錐の台、固定P0のD0の長さ6横断環、一般横断長さ三・四の相違、一般二重構造、Xi0の二形式枝と残余上界、ω0の三枝と平方零元、Casimir障害、通常交叉・tacnode |
| [階数二・ネット・代数的障害](product_rank_two.md) | 全rank2の構造還元、非被約pureの安定ネット、790次元の二次関係の差、共変量から接場を作れない反例 |
| [二次曲線＋直線とモノドロミー](product_conic_reduction.md) | 完了した有限入力の正常形、全整数共鳴、移動射影・水平枠、原始次数四の障害 |
| [楕円・三次接続・Casimir・モノポール](product_elliptic_and_casimir.md) | 行列式構成、相対Picard商、混合rank7/8、Moore/Weierstrass、特異三次境界、退化因子の注意 |
| [他の模型とFl(3)](models_and_flag.md) | Gaussian座標、五成分尽性の核心、非被約性、制限と延長の区別、三重積の固定版監査 |
| [先行研究と比較](literature.md) | 一次資料の定理番号・版・適用仮定、Kusterの補足記述への反例、Hua–Polishchukの標準鎖括弧が零となる計算 |

## 共通規約と確認状態

未帰属pureは零・共点三直線・三重直線の三型に限られる。両pure零では全混合階数の閉点を処理した。四平面のKlein幾何、五平面のJordan閉性とCartan三形式、六平面の跡直交pencilと退化曲線、七平面のCartan三形式と双線型形式を、それぞれ外積核・Grassmannian・実支持の超平面障害と組み合わせる。正常化後も相手やgraphの全係数を保持し、独立性を失う枝を区別する。有限正常形の検算を幾何的尽性の代用にせず、成分帰属には実Poisson変形または既約族と滑らかな通過点の一意性を用いる。未完成のflattening補題案は[純混合ノート](product_pure_zero.md#rank-six)に置き、今回の帰属証明には使わない。106成分索引・候補診断・変更影響に応じた検算選択を維持し、索引監査、論理点検、数学計算の実行を区別する。

四次元積の大域空間は H0(∧²T)=10⊕64⊕10、π=A+R+B、R∈sl3⊗sl3。Jacobi値域は80⊕80で、全160二次式は独立、疎展開は2480項である。基底・Schouten符号・ターゲット座標は原稿 `prop:product-certificates` と `computations/check_product.py` に固定する。`--full-model` は全式、`--certificates` は非零小行列式の行・列添字を再生成する。

成分の一般滑らかさには、実際の族の微分Dと全Jacobi微分Jについて整数恒等式JD=0と相補的階数を用いる。有限体の階数だけからQQでの上界を推測しない。`check_product.rank_certificate` は整数行列専用なので、有理数入力は分母を払う。一般非被約構造では、族の開集合上の普遍横断方向と二次障害をともに使う。長さ四の認定では、二次障害の階数が実族全体で二であることと、高次残余方程式の排除も必要である。

保持する数学的検証では三角形の両側交差対の最小性・可換性、全十B係数と全P,Qによる八正常族、実射影同定と実Poisson pencilを点検した。Z^(△,5)の交換対はJ68・G15・群と尺度16・mixed5であり、全84方向の直接座標Jacobiでも階数を照合した。少なくとも一本のPoisson境界直線を持つ全切片の帰属は、片側切片と新しい全場合分けを合わせた結論である。全二重直線型と六つの共鳴成分・一般局所環の既存証明と検証は現行原稿・計算索引に保持する。証明・独立読解・厳密計算を合わせた確認であり、全既存定理の一括再検証や形式証明ではない。

高階数の再現資産は rankseven_cartan、rankseven_metric、rankseven_jacobi、spectral_cubic、rankeight_cartan である。七次元の三checkerは全Jordan型と11次元三形式空間、固定支持の49係数入力、双線型形式による分解、GL3表示、残余Jacobiの全係数と固定pure零の45次小行列式を扱う。spectral_cubicは普遍乗法・Mの三次式・同表現pencilの45次小行列式・片側Jacobiの反例を検算し、rankeight_cartanは開軌道・括弧核10+10・quasicentroidの定係数証明書を再生成する。five_componentsはD0族・四成分外の閉条件・N_x^0のMへの一径数極限・固定pure零の滑らかな通過点を検算する。六次元支持の ranksix_collinear、ranksix_geometry と既存の五・四次元支持のcheckerも保持する。最終実行・独立読解・静的監査・組版の確認状態は[原稿案内](../papers/README.md#現行版の確認状態)と[計算案内](../computations/README.md)に集約する。Xi0の帰属は実Poisson曲線の全係数同定で証明され、局所次元17と二形式枝の確認はそれとは独立である。既存全成分の全計算を一括で再実行したとの主張ではない。使用環境の確認値はPython3.12.16 / SymPy1.14.0。形式証明器は未使用で、文献上の新規性の網羅的確認は未完である。

コード実行、証明読解、参照の静的検査、LuaLaTeX組版、PDF表示確認は別々の確認状態として扱う。個別の再現対象と依存関係は[計算索引](../computations/README.md)を使う。旧会話・旧bundle・探索pickle・全試行ログを再開の前提にしない。
