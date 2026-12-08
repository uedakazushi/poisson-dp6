# 研究ノートの入口

2026-12-08 / v0.51。研究全体の目標・優先順位は[研究方針](../00_research_plan.md)、十分な証明は[主原稿](../papers/poisson-dp6.tex)と[論文の読む順](../papers/README.md)、再現手順は[計算索引](../computations/README.md)を正本とする。以下の主題別ノートには、再開に必要な具体入力、再利用できる構成、障害・反例、未決の局所問題、文献比較を置く。

## 現在の分類範囲

P²×P²では少なくとも98の被約既約成分を認定したが、全体の尽性は未完である。一般rank2は正確に8、認定済み一般rank4は90。一般滑らか77・一般二重16・一般横断長さ三3・長さ四2であり、17次元成分は30。全rank≤2点、一方pureが被約既約な全構造、一方pureが滑らかな二次曲線＋直線となる全構造は帰属済み。未知成分があれば一般rank4・非SNCであり、両pureは各々「零または三一次式の積（重複可）」となる。98を総数の予想として固定しない。成分一覧は[原稿の成分表](../papers/sections/product_component_catalogue.tex)の `cor:product-components` に集約する。

## 最初に再開する具体入力

1. **二重直線の定数最小境界E10。** 零境界と一次bE10の全補完は帰属済み。定数E10のCを三正常型に分け、[全48+10係数の具体入力](product_line_boundaries.md#doubleline-minimal-boundary)から残余を解く。半整数共鳴の第二正常族II、Jordan型の別枝とr=0、半単純型の残部、平行移動型を区別する。既帰属部分を再探索せず、固定切片の接空間だけで新成分を数えない。
2. **三角形の両側交差係数。** A=ab、U=aA0+P+bR、V=bH+Q+aSでR,Sがともに非零の部分を解く。[具体入力](product_line_boundaries.md#triangle-next)から全六行列・六三次式へ進む。S=0またはR=0の全切片は、最小Qの非対角・非半単純gradingも含めて帰属済みなので再探索しない。
3. **固定pure零の一般支持。** [必要十分条件と新しい余次元一障害](product_pure_zero.md#general-support)を使う。mixed6の最大放物支持は全てMへ帰属済みなので、両支持の括弧像が全sl3の非Lie型へ進む。mixed7の跡直交元は最小冪零でない。これらとmixed4/5を扱い、P0内の成分分類と全Poisson概型の成分分類を区別する。

## 主題別ノート

| 主題 | 保持する知識・用途 |
|---|---|
| [三直線・非被約pureの境界](product_line_boundaries.md) | 定数E10の三正常型・既帰属枝・残余、bE10と零境界の全尽性、Jordan型の滑らかな開軌道対、三角形の両側交差入力 |
| [純混合部分概型と一般支持](product_pure_zero.md) | P0の四成分、mixed3の八正常族と共通閉包、一般支持条件、中間混合階数の実例 |
| [局所概型と特殊点](product_local_geometry.md) | 一般横断長さ三・四の相違、一般二重構造、Xi0の二形式枝と残余上界、ω0の三枝と平方零元、Casimir障害、通常交叉・tacnode |
| [階数二・ネット・代数的障害](product_rank_two.md) | 全rank2の構造還元、非被約pureの安定ネット、790次元の二次関係の差、共変量から接場を作れない反例 |
| [二次曲線＋直線とモノドロミー](product_conic_reduction.md) | 完了した有限入力の正常形、全整数共鳴、移動射影・水平枠、原始次数四の障害 |
| [楕円・三次接続・Casimir・モノポール](product_elliptic_and_casimir.md) | 行列式構成、相対Picard商、混合rank7/8、Moore/Weierstrass、特異三次境界、退化因子の注意 |
| [他の模型とFl(3)](models_and_flag.md) | Gaussian座標、五成分尽性の核心、非被約性、制限と延長の区別、三重積の固定版監査 |
| [先行研究と比較](literature.md) | 一次資料の定理番号・版・適用仮定、Kusterの補足記述への反例、Hua–Polishchukの標準鎖括弧が零となる計算 |

## 共通規約と確認状態

四次元積の大域空間は H0(∧²T)=10⊕64⊕10、π=A+R+B、R∈sl3⊗sl3。Jacobi値域は80⊕80で、全160二次式は独立、疎展開は2480項である。基底・Schouten符号・ターゲット座標は原稿 `prop:product-certificates` と `computations/check_product.py` に固定する。`--full-model` は全式、`--certificates` は非零小行列式の行・列添字を再生成する。

成分の一般滑らかさには、実際の族の微分Dと全Jacobi微分Jについて整数恒等式JD=0と相補的階数を用いる。有限体の階数だけからQQでの上界を推測しない。`check_product.rank_certificate` は整数行列専用なので、有理数入力は分母を払う。一般非被約構造では、族の開集合上の普遍横断方向と二次障害をともに使う。長さ四の認定では、二次障害の階数が実族全体で二であることと、高次残余方程式の排除も必要である。

本版では非零境界の十行列式・八純粋式と全Jacobi式の一致、最高次束の冪零性、合法なsource剪断を確認した。bE10の全閉点を二正常族へ還元する証明、半単純Cの全係数切片と共鳴枝、Jordan型の閉点切片とr≠0部分の全還元を点検した。新しいO_x/y^(dc,J)では全84方向のJacobi微分の厳密QQ階数68と実軌道次元16を確認し、閉じたincidence条件で旧成分と区別した。これにより成分の下界は98、一般滑らか77となる。原稿の証明・独立読解・厳密計算を合わせた確認であり、全既存定理の一括再検証や形式証明ではない。

保持する主要確認は、doubleline_log_nonzero、doubleline_log_minimal、puremixed_parabolic、doubleline_hamiltonian、triangle_minimal_diagonal、doubleline_log_semisimple、doubleline_image_local、doubleline_image_final の全係数恒等式・必要な厳密階数・原稿の独立読解である。Xi0の帰属は実Poisson曲線の全係数同定で証明され、局所次元17と二形式枝の確認はそれとは独立である。既存全成分の全計算を一括で再実行したとの主張ではない。使用環境の確認値はPython3.12.16 / SymPy1.14.0。形式証明器は未使用で、文献上の新規性の網羅的確認は未完である。

コード実行、証明読解、参照の静的検査、LuaLaTeX組版、PDF表示確認は別々の確認状態として扱う。個別の再現対象と依存関係は[計算索引](../computations/README.md)を使う。旧会話・旧bundle・探索pickle・全試行ログを再開の前提にしない。
