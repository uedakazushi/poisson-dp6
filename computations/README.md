# 数式検証の入口

2026-12-10 / v0.67。研究を再開するときは、先に [研究方針](../00_research_plan.md) を読み、調べる命題と未解決の切片を選ぶ。この文書は実行コマンドと検証範囲の正本であり、数学的証明は [主原稿](../papers/poisson-dp6.tex)、未公表の着想・反例は [研究ノート](../notes/research_notes.md) を参照する。

現行のchecker・実行コマンド・群と参照関係は下記の静的監査で照合する。最終確認値は[原稿案内](../papers/README.md#現行版の確認状態)に記す。`check_product_trivial_tangent_residual.py` は標準実行と接空間検算を別々に掲げる。成分数や尽性の現在の主張は研究方針と原稿を正本とし、単一のcheckerの終了を全分類の確認と解釈しない。

## 分類・成分・証明を検索する

[分類地図](../notes/classification_map.md)と二つのJSON索引を、標準ライブラリだけの [research_index.py](research_index.py) で検索する。数学的主張の正本は原稿であり、索引には正確なTeXラベルと既存checkerへの入口を記録する。

```sh
python computations/research_index.py summary
python computations/research_index.py routes --status partial
python computations/research_index.py route pure_zero --commands
python computations/research_index.py route fixed_pure_zero_components --commands
python computations/research_index.py components --dimension 16 --mixed-rank 5
python computations/research_index.py component z_triangle_5_x
python computations/research_index.py proof thm:product-triangle-zero-pure-five-components
```

`components` は成分の**一般不変量**を一致検索する。任意の点の帰属候補をこの一致検索で除外しない。`component` は構成・一般局所環の証明と正規実行コマンドを表示し、`route` は適用条件・全帰属の状態・主要依存・次の入力を表示する。どちらもcheckerを実行しない。

[component_catalogue.json](component_catalogue.json) は106個の個別成分、[classification_routes.json](classification_routes.json) は27の主要領域を記録する。成分を追加・訂正するときは原稿を先に直し、索引を合わせて `--audit` で照合する。`swap_id: null` は索引上の交換像未確認、空の `zero_pure_sides` は確認済み零恒等式の記録がないことを意味する。一般非零性や成分性の未確認という意味へ読み替えない。

<a id="candidate-inspection"></a>

## 新しい入力を共通の計算核で診断する

[inspect_product_candidate.py](inspect_product_candidate.py) は既存の [check_product.py](check_product.py) を再利用する。全大域性・Jacobi・Pfaffian・混合階数・純粋三次式の因数分解を計算し、`--linearization` で全84方向のJacobi微分と群・尺度方向の厳密QQ階数を追加する。

```sh
python computations/inspect_product_candidate.py --example zeta5 --linearization --candidates
python computations/inspect_product_candidate.py --example split --json
python computations/inspect_product_candidate.py --example zeta5 --write-input build/zeta5-input.json
python computations/inspect_product_candidate.py --input build/zeta5-input.json --linearization --candidates --json
```

任意入力は84個の整数または有理数文字列の配列、あるいはその配列を `coordinates` に持つJSONである。書き出し例には `format: poisson-dp6-global84-v1` も付く。順序は `check_product.BASIS`（第一pure10、混合64、第二pure10）であり、三次単項式と射影場の順序も同モジュールに固定する。`--write-input` は既存ファイルを上書きしない。小数・記号式・代数的パラメーターを解釈する入力器ではない。

純粋三次はQQ上の因数分解と、確実に判定できた幾何型を返す。QQ既約性を複素数上の既約性と取り違えず、未判定は `not_classified` とする。必要なら三次曲線の分類を別途証明する。非Poisson入力では終了コード1、Poisson接次元は未定義として返す。

`--candidates` は認定成分への帰属に必要な条件だけで候補を絞る。入力の階数が一般階数を超える成分、確認済みの全成分pure零恒等式に反する成分を除外する。線形化を計算したときは、連結群G×C*が各既約成分を保つことから、軌道次元≤成分次元≤全Jacobi接次元も使う。一般曲線型・一般局所環との一致は要求せず、特殊化による階数低下を許す。**候補の一致は帰属証明ではなく、候補が空でも全Poisson構造の不存在とはならない。** 106成分は下界である。

## どこから実行するか

repoルートで、対象となる群を明示して実行する。

```bash
python computations/run_checks.py --list
python computations/run_checks.py --dry-run triangle
python computations/run_checks.py --audit
python computations/run_checks.py --deps check_product_doubleline_image_local.py
```

`--list` は群の一覧、`--dry-run` は選択した実行コマンドの表示だけを行う。`--audit` はPythonの構文・依存・CLI宣言とこの索引を静的に照合し、数学モジュールをimportしない。群名だけを指定すると、表にあるコマンドを別プロセスで順に実行し、失敗した時点で止まる。引数を省略しても全検証は始まらない。実行時間の推測値は置かず、実行した場合だけ実測時間を表示する。

```bash
python computations/run_checks.py doubleline
# 一つの証明だけなら、下表のコマンドを直接実行する。
python computations/check_product_triangle_minimal_diagonal.py
```

| 再開する問題 | 最初に見る実行群 | 注意する範囲 |
|---|---|---|
| 共点三直線・三重直線の残部 | `concurrent_triple` | 共点非零対・共点／零pureの全帰属、両共点零対の16変数還元、三重直線の最高次共通核全帰属。全pure型の尽性は未完 |
| 一般三角形境界・両側交差係数 | `triangle` | 最小Qの全gradingと片側アフィン切片は帰属済み。三角形／零pureの六成分と境界族を加え、R,S同時非零を含む全アフィン切片は帰属済み。零端点P=E02,R=L=0の五正常形も尽くし、一方pureが三角形である全閉点を帰属した |
| 二重直線型の全帰属と局所構造 | `doubleline` | 定数E10の三留数型を含め全境界・全補完を帰属。非零境界の全十行列・八純粋式、実族、全Jacobi微分を使う |
| 固定pure零と一般mixed支持 | `puremixed` | 全purezeroの全Poisson既知成分への帰属と、固定P0の正確な五成分を区別する。D0（13次元）は一般非被約・接17、他四成分は一般滑らか。D0の一般横断環は長さ6・Hilbert(1,4,1)で確定。残る副課題は五成分の交叉・特殊点局所環 |
| ω0、Ξ0、SS、τ、Casimirの局所構造 | `local` | 一次接空間、初期方程式による上界、実枝、全完備環を区別する。最小留数の一般横断長3・4は `doubleline` の共鳴checkerを使う |
| 階数二とネット | `ranktwo`, `net` | 幾何的尽性と係数計算を併用する。補助共変量の零条件だけでnet帰属を推測しない |
| H/Jと特異三次・相対商 | `elliptic` | 固定pureの接空間と全Jacobi微分、局所の階数認証と全ファイバーの証明を区別する |
| 二次曲線＋直線の既証尽性を点検 | `conic_log`, `integral`, `order_two`, `trivial_double`, `trivial_tangent`, `trivial_conic` | 対象のsource型・水平残余・モノドロミー・次数を先に決め、対応する群だけを選ぶ |
| Fl(3) または外部cube入力 | `flag`, `cube` | cubeだけ外部repoの固定commitが必要 |

## 環境・依存・コードの役割

数式検算の確認環境はPython 3.12.16 / SymPy 1.14.0。SymPy依存と標準ライブラリのみのcheckerの内訳は、ローカルimportを含めた静的監査で確認する。外部cube入力を除く数学checkerの再現入力は本repo内に揃う。三重直線の例外束排除は同梱の `product_tripleline_exceptional_certificate.json` を読む。これは全有理係数の多項式演算回路であり、Gröbner探索ログではない。その他の基底・係数式・小行列式はコードから再生成する。検索・候補絞込みは二つの小さいJSON索引を読む。基底・係数式・小行列式はコードから再生成する。

各checkerに直接実行する検証処理があり、一部は他のcheckerから共通関数として再利用される。下表の「検証・共通」はこの兼用を表す。「検証」だけのものも独立の証明書であり、他からimportされないという理由で削除しない。現行の再利用数とimport依存辺数は `--audit` で再生成し、最終確認値を原稿案内に記す。

| 共通入口 | 主な役割 |
|---|---|
| [check_product.py](check_product.py) | 84大域基底、160 Jacobi係数、Schouten括弧、群・族の微分、mod101の非零小行列式 |
| [check_product_order_two_pencil_tangent.py](check_product_order_two_pencil_tangent.py) | アフィン4×4行列、全64混合＋10第二pure係数、係数抽出・消去 |
| [check_product_net.py](check_product_net.py) | Gaussian写像、双一次基底、net・接場の係数計算 |
| [check_product_doubleline_log_general.py](check_product_doubleline_log_general.py) | sl3射影場、交換子・外積・純粋作用、全大域性・残余イデアル・線型核の検証 |
| [check_product_doubleline_regular.py](check_product_doubleline_regular.py) | 二重直線の正則入力と行列／辞書表示の変換 |
| [check_product_puremixed_rankthree.py](check_product_puremixed_rankthree.py) | sl3支持、括弧と外積核、八正常族 |
| [check_product_triangle_one_boundary.py](check_product_triangle_one_boundary.py) | 三角形の一境界と最小冪零の表示 |

全依存を固定表として二重管理せず、`run_checks.py --deps <ファイル名>` が直接・推移依存と参照元をASTから表示する。checkerの実行時にはPythonが依存を読み込むので、依存先の主実行を事前に実行しておく必要はない。共通関数・基底を変えた場合は、この依存表示から影響する証明を選ぶ。

変更したPythonからの影響先は、既存コマンドの正確なオプションを保って選べる。

```sh
python computations/run_checks.py --affected check_product_triangle_one_boundary.py
python computations/run_checks.py --changed-since HEAD
```

この二つは**既定で表示のみ**。対象を確認して同じ指定へ `--execute` を加えると実行し、最初の失敗で止まる。`--changed-since` は指定commit・branch・tagから作業ツリーまでの追跡済みPython変更を使い、未追跡ファイルは含めない。コードのimport依存は数学的証明依存の全体ではなく、原稿やJSONだけを変更した場合も静的監査と適用範囲の読解は必要である。診断・索引の補助CLIは影響先として表示するが、この選択で自動実行しない。


## CLIの選択と検証範囲

CLIの表記は実装を読んで確認した。`check_product_order_two_degenerate.py` の証明書フラグは複数形 `--certificates`、`check_product_unipotent_lines.py` だけは単数形 `--certificate` である。引数を無視して本体を実行する古い単独スクリプトもあるため、全ファイルへ機械的に `--help` を付けて検査しない。

| 追加指定 | 対象と意味 |
|---|---|
| `check_product.py --full-model` | 160本すべてのJacobi二次式、2480項、二つの80次独立性を再生成する |
| `check_product_doubleline_regular.py --research-inputs` | 標準実行に加え、共通点の五横断方向と二次障害を計算する |
| `check_product_puremixed_rankthree.py --tangent-spaces` | 八正常族の全Jacobi・群・族の接空間を追加検算する |
| 同上 `--ss-obstruction` | SS代表の横断二次障害を追加する。両オプションは併用可 |
| `check_product_trivial_tangent_residual.py --tangent-spaces` | 二確認点の全Jacobi／軌道階数と小行列式を追加する |
| `check_product_doubleline_image_local.py --degree 3` | 真の三次初項までの局所次元上界と実族を検証する |
| 同上 `--degree 4`（既定） | 四次初項による追加の接錐上界も検証する。全枝尽性は主張しない |
| `check_product_semisimple_slice.py --alpha 1 --chart both_zero` | 正規化した半単純切片を再生成する。`--chart` は `none/open/one_zero/both_zero`、`--groebner` は基底計算を追加する |

`--certificates` に対応するファイルは、実行表の記載に加え、`run_checks.py --deps <ファイル名>` のCLI宣言欄で確認できる。非零小行列式の行・列を必要とする場合に追加する。元の再現表にあった標準実行と各追加フラグの情報を下表にも保持した。

## 主題別の全実行コマンド

以下のコマンド表をrunnerも読む。各コードは一つの主題に置き、元の検証内容を保持している。「対応」は数学的証明または補助計算を解釈するノートへのリンクである。数式の仮定・尽性・幾何的議論はリンク先を参照し、コードの有限計算がそれらすべてを置き換えるとは考えない。

### concurrent_triple / 共点三直線・三重直線の全係数還元

一般Poisson階数を制限せず全64混合＋10第二pure係数を扱う。共点の非零混合対を全帰属し、零対B=0の境界構造、独立境界と従属境界の全帰属を得る。共点三直線／零pureの全閉点帰属は完了。両共点零対ではπ_ac=0と16変数二次系を得る。三重直線では最高次対を相互積零の四入力へ還元し、独立共通核型は全帰属済みである。純粋型全体の尽性は未完。

`python computations/run_checks.py --dry-run concurrent_triple` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_concurrent_pure_reduction.py` | 全74係数の必要十分系、三境界冪零束、共通像x≠0の全局所化消去、六係数正常形・全Jacobi・Bの一意性、既知C_conc滑らか点との全係数一致。SymPy使用 | 検証。[本文](../papers/sections/product_concurrent_pure_reduction.tex) |
| `python computations/check_product_concurrent_regular_center.py` | 正則共点対の実source正常化、可換型の有限零点矛盾、非可換二型の全係数73段の有理pivot消去と最後の単位恒等式。SymPy使用 | 検証。[本文](../papers/sections/product_concurrent_regular_center.tex) |
| `python computations/check_product_concurrent_logarithmic.py` | 指定四係数三次式を持つ可換Cartan退化とdet/t、左右純粋八＋混合四係数の全Jacobi、第二pureの保存代数。帰属は本文の閉性と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_concurrent_logarithmic.tex) |
| `python computations/check_product_tripleline_pure_reduction.py` | 全74係数の必要十分系、最高次trace、実GL2と平行移動、三次rank21/minor−27、二次rank15/minor4κ^7、全27残余＋κτ−1から1を導く480節点証明書。SymPy使用 | 検証。[本文](../papers/sections/product_tripleline_pure_reduction.tex)、[必要証明書](product_tripleline_exceptional_certificate.json) |
| `python computations/check_product_concurrent_common_image.py` | 全64＋10係数と閉点の境界冪零性、QQ定数pivotだけによる29/73→19/63消去、x=r²とr=0の定数矛盾、合法source/target正常化、全三変数族、C_concとの全六係数射影同定と全J階数66/minor11。SymPy使用 | 検証。[本文](../papers/sections/product_concurrent_common_image.tex) |
| `python computations/check_product_tripleline_regular_pencil.py --certificates` | 全74係数Jacobi、実GL2、42変数線型核、三上三角正則型の−3矛盾、例外型の二平方式とBezout8。非零小行列式の厳密値729,−6561,−6561,177147。相互積零四入力は本文の幾何と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_tripleline_squarezero_reduction.tex) |
| `python computations/check_product_concurrent_common_kernel_input.py` | 共点×三重のπ_tの普遍Jacobi・大域性・三Pfaffian因子、指定点のmixed/J/群尺度族階数、三Casimir互換性・Lie微分恒等式・双対対角r表示。K_vee帰属と追加実変形は下記deformation。SymPy使用 | 再利用する構成の検証。[ノート](../notes/product_line_boundaries.md#concurrent-kernel-residual) |
| `python computations/check_product_concurrent_common_kernel_reduction.py` | 独立共通核の全64+10係数からの消去、零枝16/46の269節点算術証明書による1再生、非零枝の正確な残余イデアル、四点・両r符号・全四族の六係数同定。SymPy使用 | 全閉点還元。[本文](../papers/sections/product_concurrent_common_kernel.tex)、[必要証明書](product_concurrent_kernel_zero_certificate.json) |
| `python computations/check_product_concurrent_kernel_deformation.py --certificates` | 全tの双対Casimir表示、標準r行列の二変数多項式縮約、全Jacobi・大域性・純粋係数、t=1,2の全J67と実族D17、JD=0、小行列式46/12・42/12。SymPy使用 | 全K_vee帰属。[本文](../papers/sections/product_concurrent_common_kernel.tex) |
| `python computations/check_product_concurrent_proportional.py --certificates` | 比率を保持する六P型、二非可換型の線型矛盾、三小残余の全パラメーター消去、二A3族と実pencil、全J68/D16とJ65。固定切片の根基性は結論しない。SymPy使用 | 非零比例対の全帰属。[本文](../papers/sections/product_concurrent_proportional.tex) |
| `python computations/check_product_concurrent_zero_center.py` | R=L=B=0の境界構造、正則生成元の排除、全独立境界の線型核と残余イデアル、四変数B^triangle族の普遍Jacobiと全射影退化、従属境界の正確な二正常入力。帰属は下記二checkerと本文を参照。SymPy使用 | 構造・部分全帰属。[本文](../papers/sections/product_concurrent_zero_center.tex) |
| `python computations/check_product_concurrent_zero_simple_membership.py` | 四変数sigma族の全パラメーターPoisson pencil、84大域基底への展開、因子交換・尺度・両因子射影変換によるI_x族との全六係数一致。閉性で全I_y帰属。SymPy使用 | 全帰属。[本文](../papers/sections/product_concurrent_zero_center.tex) |
| `python computations/check_product_concurrent_zero_resonant_membership.py --certificates` | 共鳴八変数二式の主開集合と零枝の極限、二例外A6の実交換・普遍pencil、主閉包のC_x^tr同定と滑らかな通過点J67/D17・minor34/3。SymPy使用 | 全帰属。[本文](../papers/sections/product_concurrent_zero_center.tex) |
| `python computations/check_product_concurrent_both_zero.py` | 射影Wronskian、非零射影の全正常化、p=0,2を保持する定数pivotと矛盾係数3、Dの全核、全大域行列と16変数16二次式の一致、F=0枝。SymPy使用 | 必要十分還元。非零F,Gの全帰属は未完。[本文](../papers/sections/product_concurrent_both_zero.tex) |
| `python computations/check_product_tripleline_kernel_membership.py` | Φ0の実target表示、Casimir縮約の全係数正則性と極限、全アフィンSL2変換、六次支配性行列式32/9。SymPy使用 | 全Φ0⊂K_s。独立共通核の全補完と合わせ全閉点を帰属。[本文](../papers/sections/product_tripleline_common_kernel.tex) |
| `python computations/check_product_tripleline_common_kernel.py --certificates` | 全最高次42係数の核と26次minor1458、P/Q消去の16次minor−1458、第二pure零・共点型の矛盾、実GL2と二不変量、二正常族、全四変数C_conc変形、六変数族の指定点階数。SymPy使用 | 全補完とΦ1の帰属。[本文](../papers/sections/product_tripleline_common_kernel.tex) |

### triangle / 三角形の境界と最小入力

全三角形Jacobi系と、少なくとも一本のPoisson境界直線を持つ全アフィン切片。最小Qの非対角・非半単純gradingとR,S同時非零を含む。三角形／零pureのmixed3/4/5の六つの滑らかな十六次元成分と、その実変形・射影同定を検証する。正則境界、三つの二次元平方零束、一次元平方零束の両端非零部分は帰属済み。最後のP=E02,R=L=0の零端点も五正常形で尽くし、三角形純粋型全体の閉点帰属を完了した。第二pure・一般Poisson階数に追加仮定はない。

`python computations/run_checks.py --dry-run triangle` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_triangle_zero_pure_components.py --certificates` | 三角形／零pureの二普遍族と交換、大域性・全Jacobi・Pfaffian、混合階数上界3/4と確認点での等号、全J68・群14・実族16の厳密QQ階数とmod101小行列式。四成分の相異性は本文の幾何と合わせる。SymPy使用 | 検証・共通。[本文](../papers/sections/product_triangle_zero_pure_components.tex) |
| `python computations/check_product_triangle_minimal_resonant.py` | 最小Qの残る全中心化・二Jordan型、全P/R/Bイデアルと全Jacobiの等号、九式の四閉点族、三普遍変形と対角化、例外軌道の全六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_minimal_resonant.tex) |
| `python computations/check_product_triangle_minimal_diagonal.py` | 全18式の立方補正三枝、17線型族の完全閉点被覆、K_s/P_y/Q_y全六係数同定、四つの実conic変形。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_minimal_diagonal.tex) |
| `python computations/check_product_triangle_minimal_affine.py --certificates` | B/Dの普遍Jacobi・大域性、67/17・68/16とmixed5の証明書、因子交換・Theta/局所Gamma3同定、対角gradingの18式と元イデアルの等号。全最小Q切片の尽性とは区別する。SymPy使用 | 検証・共通。[本文1](../papers/sections/product_triangle_zero_lifting.tex) / [本文2](../papers/sections/product_triangle_minimal_affine.tex) |
| `python computations/check_product_triangle_two_boundaries.py --certificates` | 全定数二境界の係数イデアルと全特殊枝の正常化、Kの68/16証明書・交換、一般二境界の六行列・六三次式。SymPy使用 | 検証・共通。[本文](../papers/sections/product_triangle_two_boundaries.tex) |
| `python computations/check_product_triangle_affine_boundaries.py --certificates` | Q対の68/16・mixed5、全R/Bイデアル、零枝と五軌道、全三境界不変量、実conic変形。SymPy使用 | 検証・共通。[本文](../papers/sections/product_triangle_affine_boundaries.tex) |
| `python computations/check_product_triangle_resonant_crossings.py --certificates` | P対の68/16・mixed5、二つの実uv=0族、全Jacobi67・実node17・群尺度15・像外二次障害68。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_resonant_crossings.tex) |
| `python computations/check_product_triangle_nonlie_components.py --certificates` | 両pure三角形の全t族の大域84・Jacobi・Pfaffian、混合階数と左右支持、J68/実族16の厳密QQ階数とmod101小行列式24/52、G14/Gscale15と交換。SymPy使用 | 検証・共通。[本文](../papers/sections/product_triangle_nonlie_components.tex) |
| `python computations/check_product_triangle_one_boundary.py` | 二次元・正則型と最小冪零共鳴型の全係数分類、六成分の普遍Jacobi/Pf・68/16証明書・Lie包絡、F3への同定。SymPy使用 | 検証・共通。[本文1](../papers/sections/product_triangle_minimal_exhaustion.tex) / [本文2](../papers/sections/product_triangle_one_boundary.tex) |
| `python computations/check_product_triangle_minimal.py` | 最小冪零一次元型の全grading、比例二係数、全対角・非半単純係数イデアル、F3への実Poisson変形、全一境界型の尽性。SymPy使用 | 検証・共通。[本文](../papers/sections/product_triangle_minimal_exhaustion.tex) |
| `python computations/check_product_triangle_log_membership.py` | 可換二平面五型・一生成元全Jordan型の三次不変核、四Cartan同時変形、全順序付き係数、正則冪零型の割線変形と非退化性。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_log_membership.tex) |
| `python computations/check_product_triangle_pure_reduction.py` | 全64混合＋10第二pure係数のJacobiと十行列・八三次式の恒等的一致、三境界冪零束、五正常空間、全対数型と重み式。正則境界の帰属は下記三checkerの証明と合わせる。平方零入力は下記六checkerでP=E02,R=L=0へ還元し、その五正常形をzeroendの三checkerで全帰属。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_pure_reduction.tex) |
| `python computations/check_product_triangle_regular_line.py` | 一次元正則束の順序付き端点制約、実頂点置換、全26係数の線型解、明示係数によるK=L=0。閉点の平方零消去を含む。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_regular_line.tex) |
| `python computations/check_product_triangle_regular_triangular.py` | 二つの上三角正則束の全係数消去、非定数を割らない分岐、別のPoisson境界と全三パラメータconic族、全四Jacobiと二次形式の行列式。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_regular_triangular.tex) |
| `python computations/check_product_triangle_regular_nontriangular.py` | 非三角化型の実SL2正常化、定数pivotの階数21/15/17、全残余理想、全z,εでab+εを持つ実Poisson pencilと二例外点。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_regular_nontriangular.tex) |
| `python computations/check_product_triangle_cross_nilpotents.py` | R,S同時非零で最小・可換・相互積零となる構造定理。全gradingと全十B係数、正則型の閉点還元、非可換最小対の定数2証明書を再生成する。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_cross_nilpotents.tex) |
| `python computations/check_product_triangle_commuting_cross.py` | 共通核の二次曲線型と、B=0の八正常族。全A/H/Bと全十六P/Q係数のQQイデアル等号、除算不要の共役、全共鳴・零係数・非半単純C、大域性・全Jacobi・rank2と例外軸の交換。SymPy使用 | 検証・共通。[本文](../papers/sections/product_triangle_commuting_cross.tex) |
| `python computations/check_product_triangle_cross_membership.py --certificates` | 同次族と既存Z3/4の射影同定、共通像例外軸の全(t,ε)実Poisson pencil、新Z5交換対の全J68・G15・群尺度16、mixed5、非零Pfaffianと小行列式。全アフィン帰属は有限正常形の証明と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_cross_membership.tex) |
| `python computations/check_product_triangle_squarezero_configurations.py` | 三つの二次元平方零束の実source置換、従属・混在配置の全分岐、同像混在の平坦正規形、image型とkernel型の直接三次式障害。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_squarezero_configurations.tex) |
| `python computations/check_product_triangle_squarezero_image.py` | 独立な共通像三束の全平坦条件、全十B係数の解、全JacobiとK_veeへの実target対角・循環変換。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_squarezero_image.tex) |
| `python computations/check_product_triangle_squarezero_kernel.py` | 独立な共通核三束の全平坦条件、全十B係数の解、全Jacobi・PfaffianとK_sへの実target同定。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_squarezero_kernel.tex) |
| `python computations/check_product_triangle_squarezero_line.py` | 両端非零の一次元平方零束の全grading、全十B係数と三次障害、二次元商の反対重み、rank2または別のPoisson境界への全帰属。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_squarezero_line.tex) |
| `python computations/check_product_triangle_squarezero_endpoint.py` | P=E02,R=0でL独立な全入力の定数pivot、零・共鳴値、三次障害とK=0の全係数消去証明書。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_squarezero_endpoint.tex) |
| `python computations/check_product_triangle_squarezero_endpoint_proportional.py` | L=λP・λ非零の全grading、全十B係数の次数恒等式、未制限Sからの必要条件、共鳴値・随伴行列式と第二pure型またはPoisson直線による帰属。R=L=0の跡非直交対は全18係数の線型解と二成分の矛盾で排除。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_squarezero_endpoint_proportional.tex) |
| `python computations/check_product_triangle_zeroend_proportional.py` | 跡直交な平方零対の五正常形の積、全十八係数の階数十二の線型解、実target共役、随伴行列式9、Q=S=B=0と全二係数H・任意κでのJacobi。五型の尽性は本文の基底選択による。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_zeroend_proportional.tex) |
| `python computations/check_product_triangle_zeroend_noncommuting.py` | 非可換二型E10/E21の全十八係数の線型解と全grading、最後に残る定数の三次障害による全入力の排除。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_zeroend_noncommuting.tex) |
| `python computations/check_product_triangle_zeroend_commuting.py` | 独立共通像・共通核対の実target正規化、全二十六係数の階数十七・十八の線型解、共通像のB=Q=S=0、共通核のαδ−βγ=−1とconic/割線・二重直線/別線への帰属。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_zeroend_commuting.tex) |

### doubleline / 二重直線の境界と全補完

全境界に共通する十行列・八純粋式、最高次束の冪零性、一次最小境界bE10の全rank2還元を検証する。定数E10の半単純・平行移動・Jordan型は全閉点を帰属し、正則冪零、独立共通核・共通像、最高次を含む零境界と合わせて二重直線＋別線pureの全帰属を得る。下表は有限還元・実変形・一般横断長2/3/4の局所環に必要な計算を再現する。全尽性の論理は主原稿の総括定理にあり、閉点分類、固定切片の概型構造、全概型の成分性を区別する。

`python computations/run_checks.py --dry-run doubleline` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_doubleline_nonzero_boundary.py` | 任意のN,Mを保つ全十行列・八純粋式と全Jacobiの恒等的一致、実source剪断と全残差変換、最高次束の跡条件、定数E10の三C正常型を全例外値込みで検証。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_nonzero_boundary.tex) |
| `python computations/check_product_doubleline_minimal_linear.py --certificates` | bE10の全58係数から27/51、正規化16/38、8/29への還元、全二正常族、最高次消滅・Pfaffian零、合法変換と残余イデアルの根基を与える有限証明書。全rank2帰属は本文の既存尽性と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_minimal_linear.tex) |
| `python computations/check_product_doubleline_minimal_constant.py --certificates` | 全58係数から半単純Cの十九変数切片、三重み条件、σ=0,u≠0とσ=1,v≠0の全還元、半整数共鳴の二正常族、第一族のE_x^ns同定と第二族の一軌道への全値還元・J65/GS16、探索用ad=0の二Jacobi式。全定数型の尽性は主張しない。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_minimal_constant.tex) |
| `python computations/check_product_doubleline_constant_half_geometry.py --certificates` | 全II⊂R_ccの十変数族・実Poisson直線・全値正常化、全Jacobiと実微分のQQ階数、ϑの真の二次・三次・四次初項と接錐台一本。局所次元17の下界には本文の既知成分帰属を合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_constant_half_geometry.tex) |
| `python computations/check_product_doubleline_constant_semisimple_remainder.py --certificates` | u=v=F3=0のw/t/Z/j/q全枝、最後の8式・S1/A/B有限被覆、全共鳴値と零係数を保持した実pencil・射影同定。σ=−3,3/2の二交換対の全J68/G16と小行列式、B主族・M・L・S_(−1/−2)の全帰属を検証。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_constant_semisimple_remainder.tex) |
| `python computations/check_product_doubleline_constant_resonant_cubic.py --certificates` | σ=2の全族・全十行列八純粋式・大域Jacobi・Pfaffian・mixed4・交換、全84方向のJ66/G15/GS16/GSXY18/JQ69と小行列式80/29/73/34/7。全環(u,v)²は本文の形式切片とNakayamaを合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_constant_resonant_cubic.tex) |
| `python computations/check_product_doubleline_constant_translation.py --certificates` | 平行移動C=(c,1)の全58係数から閉点切片、k≠0排除、q/r各枝とW/T/R・八変数七式の有限被覆、全実pencil・大域Jacobi・射影同定。全帰属は独立済みの半単純部分命題と既存境界定理を用いる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_constant_translation.tex) |
| `python computations/check_product_doubleline_minimal_constant_exceptional.py --certificates` | 全58係数からJordanの十変数閉点切片、r≠0とr=0の全分岐・七変数残余イデアル、Ω成分対の証明書、全J1=Q_y^(3)、ΞからC_x^trへの実pencilと全値同定、交換境界の独立性。全Jordan型の帰属は本文と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_minimal_constant_exceptional.tex) |
| `python computations/check_product_doubleline_highest_mixed_double.py --certificates` | Θ族・交換の大域性と全Jacobi、普遍横断核・mixed3・非分離Pfaffian、厳密QQ階数66/17/18/67とmod101小行列式36/1/48/85。半単純h=−1/−2枝の全パラメーター正常化と実正則境界変形。全局所環・相異性は本文と合わせる。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_highest_mixed_double.tex) |
| `python computations/check_product_doubleline_highest_semisimple_p.py` | 全34変数→14→8変数、三閉点族と局所化イデアル、固定切片の平方零元、全族の大域性・Jacobi・全六係数変換。h=1のC_concへの実二段階退化、零係数は閉性で帰属。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_highest_semisimple_p.tex) |
| `python computations/check_product_doubleline_highest_regular_p.py --certificates` | 全34変数→14→11変数、十二残式と全閉点表、L三枝の正則・共通核境界への全六係数変換、A主枝のF4への実射影退化、O^dcの全Jacobi68・群15・尺度付加16とmod101小行列式。全帰属には下記三checkerと本文の依存定理を合わせる。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_highest_regular_p.tex) |
| `python computations/check_product_doubleline_highest_membership.py --certificates` | K中心化環の全5正常化、A0の全射影変換とF4退化、C主部の例外値を含む分解とB^triangle退化、中心の全J67、C主部の除算しない全値正常化・全パラメーター射影退化。全零境界尽性は本文の依存定理を合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_highest_membership.tex) |
| `python computations/check_product_doubleline_highest_cubic.py --certificates` | B全表の主部/追加部、全パラメーター正常化、QQ(s)上の普遍2-jet、J67/D16/Dδ17/Jq3_68と小行列式、全17核方向による補正変更、交換不変性。一般環(z³)は相対消去を併用。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_highest_cubic.tex) |
| `python computations/check_product_doubleline_highest_exceptional.py --certificates` | B s2追加の普遍族・二重軌道67/15/16/17/68、C μ−1追加を覆う普遍4変数族、R_ccの67/15/16/17とmixed4、全六係数正常化と交換対合、対称Σ族への全値同定、常にmixed4、磁気余接束表示の全Jacobiと押出し。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_highest_exceptional.tex) |
| `python computations/check_product_doubleline_highest_minimal_p.py` | 二つの最小P型の全34係数線型核、跡による高次消去と11/12残式、垂直型の全帰属入力、水平型の四例外枝を覆う三普遍族・正則Pへの実座標変更。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_highest_minimal_p.tex) |
| `python computations/check_product_doubleline_highest_structure.py` | 全48係数の跡恒等式、実source剪断と六行列・六純粋残差の変換、独立共通核の全34変数→12変数の線型核と明示的単位証明書、共通像の全34変数→18変数、反標準射影変換とsource補償、三一次積のc次数別の矛盾・B=0の階数二。四入力への還元には正則型排除と本文の線型代数を合わせる。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_highest_structure.tex) |
| `python computations/check_product_doubleline_highest_regular.py` | L全八係数・B全十係数を保持した正則Kの排除。中心化核の完全性、平行移動・尺度・共役、q=0の非零純粋障害、q≠0の三純粋係数と行列成分から−36=0。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_highest_regular.tex) |
| `python computations/check_product_doubleline_highest_lzero.py` | L=0・最小K・P∈CKの全C/D/B線型還元、四生成元の残余イデアル、全Jacobi・大域性・Pfaffian、三角形への全六係数変換と定数Fの実変形。非比例Pの三式切片も検証するが、その枝の全帰属はsemisimple_pとmixed_double checker・本文を用いる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_highest_lzero.tex) |
| `python computations/check_product_doubleline_highest_proportional.py` | K=0・最小Lの全十B係数と中心化Sの四型、全係数消去・残余イデアル、階数二／二次曲線型への還元、ρ/χへの全パラメーター座標変換。L≠0・K∈CLの閉点帰属は実剪断と三角形／零pureの成分認定を合わせる。固定切片の冪零構造は結論しない。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_highest_proportional.tex) |
| `python computations/check_product_doubleline_zero_boundary.py` | 全48混合＋10純粋係数のJacobiと六行列・六純粋式の恒等的一致、大域性、K=L=0への特殊化。非零最高次の全解分類は主張しない。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_zero_boundary.tex) |
| `python computations/check_product_doubleline_resonance_constant.py --certificates` | Λ族・因子交換の普遍Jacobiと大域性、定数F枝の全六係数正常化、普遍横断二方向と三独立二次障害、65/17/19/68証明書。長さ3の全局所環は本文の形式消去と合わせて認定。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_resonance_constant.tex) |
| `python computations/check_product_doubleline_resonance_linear.py` | F=fc枝の全七パラメーター実変形、大域性・Pfaffian、Λ族への射影反転の全六係数同定。例外係数の全帰属は本文の密度・閉性を用いる。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_resonance_linear.tex) |
| `python computations/check_product_doubleline_resonance_zero.py --certificates` | F=0定数Tの全八パラメーター実族、普遍横断二方向・二次障害の相対階数2、65/17/19/67証明書、非定数TのE_y^dlへの射影同定。長さ4の全局所環は本文の相対形式的議論を用いる。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_resonance_zero.tex) |
| `python computations/check_product_doubleline_log_nonzero.py --certificates` | 全ν≠0七パラメーターの射影正常化、四パラメーター実Poisson族・大域性・Pfaffian、C^tr交換対の全J67/実族17・mixed4・JD=0。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_log_nonzero.tex) |
| `python computations/check_product_doubleline_log_minimal.py --certificates` | ν=0の全重根正常形・T共鳴、二実族・普遍横断方向、66/17/18/67と一般二重証明書、低次数三枝の全パラメーター退化。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_log_minimal.tex) |
| `python computations/check_product_doubleline_log_general.py` | 零境界全Jacobiの必要十分表示、三Jordan型の全線型核・不変B・残余イデアル、二非可換三角形変形、最小型三恒等式・Pfaffian・ν非零の全表示。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_log_general.tex) |
| `python computations/check_product_doubleline_log_semisimple.py` | 非正則半単純の全中心化・全B、随伴固有値と判別式、二つの共鳴正常形、D=0全Jacobiと曲線型安定化。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_log_semisimple.tex) |
| `python computations/check_product_doubleline_image_final.py` | Γ0=Ξ0、全kの二段射影同定、九正常族の最後のB^triangle帰属、8Ωの全Jacobi67・minor97 mod101。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_image_final.tex) |
| `python computations/check_product_doubleline_image_membership.py` | 共通像八族の全帰属、Casimir縮約、B変形、J/二次曲線型への帰属、最後のΞ0単一軌道への正常化・63/15証明書。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_image_membership.tex) |
| `python computations/check_product_doubleline_log_affine.py` | 零境界・最高次零・正則半単純留数の全Jacobi表示、全十B係数、source剪断と三角形への実変形。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_log_affine.tex) |
| `python computations/check_product_doubleline_kernel_completion.py --certificates` | 全74係数から五正常族への閉点被覆、C_concの66/18・mixed8・交換不変、S0/S1の全帰属。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_kernel_completion.tex) |
| `python computations/check_product_doubleline_image_completion.py` | 共通像の全係数消去・境界保存正常化、九族の閉点被覆、全特殊値と根基等号、普遍Jacobi・大域性。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_image_completion.tex) |
| `python computations/check_product_doubleline_minimal.py --certificates` | 最小境界五入力の補助恒等式、I対の全六パラメーターJacobi/Pfaffianと67/17証明書。全補完の尽性は主張しない。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_minimal.tex) |
| `python computations/check_product_doubleline_regular.py` | 全係数開切片xy(x,y)、二正常族、負符号全C・正符号全Jの実pencil、定数両因子同定、全r尺度恒等式、QQ階数と小行列式。`--research-inputs`で共通点の二次障害も再現。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_regular.tex) |
| `python computations/check_product_doubleline_triangular.py` | 閉切片の全五正常族、全係数イデアル等号、非零重みの定数変換と帰属、G_x/G_yの66/18証明書・交換相異性。第四族の全B_x帰属を支える二次Poisson変形・固定左支持4・67/17証明書とminor100/52、第五族の全C帰属を支える三次変形・67/17証明書とminor16/69を検証。`--certificates`で小行列式。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_triangular.tex) |

### local / 局所環・障害・形式枝

ω0、Ξ0、SS点、τ、Casimir点。接空間・計算した初期式・実枝・全局所環という異なる結論を区別する。

`python computations/run_checks.py --dry-run local` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_doubleline_image_local.py --degree 4` | Ξ0の63/15・商六方向、真の二次／三次／四次初項、実二変数族・全大域性・形式枝座標、滑らかな確認点。SymPy使用 | 検証・共通。[本文](../papers/sections/product_doubleline_image_local.tex) |
| `python computations/check_product_triangle_zero_lifting.py` | ω0の62変数の厳密消去、9変数表示、三次障害、全三枝の被約完備環、D≠0/D²=0と交叉の証明を支える恒等式・実族・QQ階数。SymPy使用 | 検証・共通。[本文](../papers/sections/product_triangle_zero_lifting.tex) |
| `python computations/check_product_triangle_zero_obstruction.py` | ω0の62/13・商9、二次障害の四錐、局所次元17。全局所環の認定ではない。SymPy使用 | 検証。[本文](../papers/sections/product_triangle_zero_obstruction.tex) |
| `python computations/check_product_puremixed_ss.py` | 六パラメーターのJacobi ideal w(u−v)、二成分の67/17証明書、SS点66/18と非零二次障害、全SSの射影剪断。`--certificates`で非零小行列式を再生成。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_ss.tex) |
| `python computations/check_casimir_obstruction.py` | imJ=対角∧³sl3のQQ前像、全二次障害消失、非零三次障害 | 検証。[本文](../papers/sections/product_resonance_casimir.tex) |
| `python computations/check_product_unipotent_lines.py --certificate` | 冪単残余の全十六代表・一軌道規格化、τからW1/W2への二族、一次/二次jetと17次元接空間、68次添加障害、tacnodeの整数証明書。SymPy使用 | 検証。[本文](../papers/sections/product_unipotent_lines.tex) |

### puremixed / 両pure零と混合支持

固定pure零部分概型、八正常族の帰属、一般支持の条件。一般mixed4は全点をP0_4∪Mへ帰属し、mixed5は少なくとも一側Borel、mixed6は最大放物へ還元して全点をMへ帰属する。mixed7も、両支持の一型還元・GL3表示・残余Jacobiの全解と既約性から全点がMに入る。mixed5/6の反対側は非Lieでもよく、mixed7は両側とも非Lieである。mixed8もM∪P0_8へ全帰属し、一般Poisson階数二以下の既証分類と合わせて全purezeroを処理する。固定P0自体は、N_x^0,N_y^0のM帰属とD0（13次元）の追加により正確に五成分となる。D0の一般横断環は長さ6・Hilbert(1,4,1)のGorenstein環と確定した。全交叉・特殊点局所環は別問題である。

`python computations/run_checks.py --dry-run puremixed` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_puremixed_rankfour_structure.py` | 四平面の括弧像・外積像の下界、圧縮二型の中心・導来代数・Klein核、共線三空間の一般延長、二形式pencilと外冪同型の恒等式。任意支持への尽性は本文の評価核の幾何と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_rankfour_structure.tex) |
| `python computations/check_product_puremixed_borel.py` | 片側Borelの全40係数Jacobi、実target/source共役、二つの階数6線型系の全解、最大放物型と半単純型への全パラメーターPoisson変形、同表現Casimirのmixed5境界。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_borel.tex) |
| `python computations/check_product_puremixed_collinear_four.py` | 共線三空間を含む二source型の全32係数Jacobi、実正常化、半単純型の二軌道、冪零型の二全正常族、Borel／半単純支持への全パラメーターPoisson変形。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_collinear_four.tex) |
| `python computations/check_product_puremixed_resonant_support.py --certificates` | 全Cartan重みと全32係数Jacobi、共鳴型の二次係数線型包52/52/52、階数10線型系・全6パラメーター、aff1直和への明示変形、J0階数48・minor97 mod101。全mixed4帰属は構造・共線・既存aff1の証明と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_resonant_support.tex) |
| `python computations/check_product_puremixed_five_bracket.py` | q=3の四正常形の括弧像・外積像・Jordan閉性・生成Lie代数と交わり、対称型の十次外積行列式−81、全27行列成分のJordan associatorとCartan三形式の恒等式。任意五平面への尽性とq=4排除は本文の証明。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_five_bracket.tex) |
| `python computations/check_product_puremixed_five_exclusions.py` | 最大共線三空間を含む支持の普遍括弧像・定数小行列式、六支持型の全40 target係数Jacobiと有限系の係数イデアル同値、最終アフィン二型の共線性・中心化障害。一般支持の正常化とは区別する。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_five_exclusions.tex) |
| `python computations/check_product_puremixed_rankfive_structure.py` | 放物超平面の次数別外積像、二次行列の全Jordan型、q=k=5の二最終正常形を厳密計算。任意五平面のk≥5と放物超平面化の尽性、全mixed5帰属は本文の幾何と他二checkerの排除を合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_rankfive_structure.tex) |
| `python computations/check_product_puremixed_parabolic.py --certificates` | 全48係数Jacobi同値、全frame作用、点/直線×ss/nilの4全核・rank落ちイデアル、Mへの実Poisson一次族と65/19・65証明書。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_parabolic.tex) |
| `python computations/check_product_puremixed_ranksix_collinear.py` | 最大共線三空間を含む六平面の普遍括弧像、実unipotent共役と二正常族、八次外積小行列式8/1、反対側非Lieのmixed6例の全Jacobiと支持不変量。一般支持への適用は本文の超平面障害と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_ranksix_collinear.tex) |
| `python computations/check_product_puremixed_ranksix_geometry.py` | 跡直交表示・退化曲線の恒等式、共通余核型の全graph係数を保持した次数別外積、直線上共通像型の二正常族と普遍小行列式、最小冪零直交元の放物交わり。四分岐の尽性は本文の入射幾何とgcdによる証明。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_ranksix_geometry.tex) |
| `python computations/check_product_puremixed_rankseven_cartan.py --certificates` | 共線冪零二平面上で消える三形式の80×56系・11次元核・45次minor100 mod101、全半単純パラメーターと残る全Jordan型の収縮、左右支持の有理正常化、全49係数Jacobi入力・C0のdet=−1/9と微分rank43。根基の同定と任意支持への適用は本文。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_rankseven_cartan.tex) |
| `python computations/check_product_puremixed_rankseven_metric.py` | 七次元三形式から作る二つの非退化双線型形式と積の1+6固有分解、六次元三形式の3+3分解、全Pの交換型GL3正常形とCartan引き戻し恒等式。QQ(ω)上の完全演算。全Jacobi残余は次のcheckerと本文。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_rankseven_metric.tex) |
| `python computations/check_product_puremixed_rankseven_jacobi.py --certificates` | GL3表示に課す残余Jacobiの全係数、H′=tL²+Ncycleとt³+n0n1n2=1、Q関係からの反対側Jacobi、M内のmixed7点の固定pure零J0階数45・minor57 mod101を検算。全解の既約六次元性・全M帰属は本文の固有基底束と滑らかな通過点の証明。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_rankseven_jacobi.tex) |
| `python computations/check_product_puremixed_spectral_cubic.py --certificates` | 四係数の普遍三次代数乗法と結合性、Mの全パラメーターのスペクトル三次式、同表現/双対CasimirのId/transpose同定、同表現純混合pencilのJacobiと固定pure零J0階数45・minor50 mod101、片側Jacobiだけ成立するmixed8反例。零三次式の全帰属は本文の旗多様体の証明と合わせる。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_spectral_cubic.tex) |
| `python computations/check_product_puremixed_rankeight_cartan.py --certificates` | Cartan三形式の無限小安定化群56×64・rank56/minor95、括弧核の10+10次元直和・minor8、quasicentroid 288×64・rank63/minor43、双対Casimirの固定pure零接次元9。片側解の二成分と全mixed8帰属は本文の開軌道・連結群・剛性の証明。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_rankeight_cartan.tex) |
| `python computations/check_product_puremixed_five_components.py --certificates` | 両側放射族D0の全9係数Jacobi・Poisson階数≤2、P0_4の導来共通核閉条件、D0の軌道13・J0階数47/minor90・接17、N_x^0のMからの実一径数極限とJ0階数45/minor45。正確五成分・一般非被約性は本文の閉被覆・既約性と合わせる。横断環は次のradial_localで検算する。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_five_components.tex) |
| `python computations/check_product_puremixed_radial_local.py --certificates` | D0の全64混合方向のJ0・四横断核・軌道補空間、全160係数の二次障害9、A6上の厳密Jacobi、全三次式の生成とHilbert(1,4,1)・長さ6・socle1。全局所環は本文の形式切片とNakayamaの議論。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_radial_local.tex) |
| `python computations/check_product_puremixed_large_support.py` | mixed6の不足括弧像全十型と外積階数、八つの五平面による括弧像低下、冪零中心化群の全変数正常化、mixed7禁止型と既存例。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_large_support.tex) |
| `python computations/check_product_puremixed_support_reduction.py --certificates` | 片側支持の全32係数Jacobi、Mの固定pure零45/19証明書、Casimir二変数族の混合階数表、Mのmixed6/7点・支持。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_support_reduction.tex) |
| `python computations/check_product_supports.py` | 混合rank2支持の線形全解表、affine一変数例外、共鳴λ=2,−1の核 | 検証。[支持](../papers/sections/product_snc_supports.tex) / [共鳴](../papers/sections/product_resonance_casimir.tex) |
| `python computations/check_product_puremixed_degeneration.py` | 三つの支持共役、八正常族の全係数Poisson変形、AA→SS変形の行列式・特殊値、SS支持の正規化代数次元。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_degeneration.tex) |
| `python computations/check_product_puremixed_components.py` | 固定pure部分概型の三成分、SS点、Casimir点の64列Jacobiと実族の相補証明書48/16・55/9、指定aff1⊕aff1支持の全16係数分類。`--certificates`で小行列式。SymPy使用 | 検証。[本文](../papers/sections/product_puremixed_components.tex) |
| `python computations/check_product_puremixed_rankthree.py` | 四支持の中心・括弧・外積核、八正常族の全Jacobi・Pfaffian・混合階数。`--tangent-spaces`で全Jacobiと族・群作用の微分、`--ss-obstruction`でSS代表の横断二次障害を厳密計算。一般SS点の全局所環と八族の全帰属は上記SS・degenerationの二checkerと本文で処理。SymPy使用 | 検証・共通。[本文](../papers/sections/product_puremixed_rankthree.tex) |

### components / 成分の構成と一般非被約構造

個別の実族、全Jacobi微分、軌道・族の微分、支持・純粋型の不変量。全体の成分尽性を一括で主張する実行群ではない。

`python computations/run_checks.py --dry-run components` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_doubleline_hamiltonian.py --certificates` | N^dl二成分の全十一次元族・普遍横断方向・大域性、66/17/18/67のQQ階数、50/4/24/37 mod101小行列式。SymPy使用 | 検証。[本文](../papers/sections/product_doubleline_hamiltonian.tex) |
| `python computations/check_product_concurrent_hamiltonian.py` | 全十五パラメーターのPoisson族と普遍横断一次変形、全84基底、64/19/20/65のQQ階数・mod101小行列式、純粋型・混合階数・Pfaffian。SymPy使用 | 検証・共通。[本文](../papers/sections/product_concurrent_hamiltonian.tex) |
| `python computations/check_product_casimir_components.py` | K_s/K_veeの普遍括弧・Pfaffian、J/Dの67/17証明書、混合rank8。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_casimir_components.tex) |
| `python computations/check_product_conic_component.py` | C17の四次多項式族、普遍Jacobi・無限小対称性、67/17証明書、mixedrank8。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_conic_component.tex) |
| `python computations/check_product_affine_secant_components.py` | A_MP/A_PMとA_MMの全Jacobi・68/16証明書、Pfaffian、最小/主冪零支持、A_MMの交換不変性。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_affine_secant_components.tex) |
| `python computations/check_product_borel_secant_components.py` | B_x/B_y17の一次Poisson族、67/17証明書、支持の固有値型、r=0境界と二つの半単純境界の射影座標同値。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_borel_secant_components.tex) |
| `python computations/check_product_block_connections.py` | 二次行列式四成分の普遍Jacobi・Pfaffian、68/16証明書、共鳴交点の67/17と非零二次障害。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_block_connections.tex) |
| `python computations/check_product_translation_components.py` | 平行移動型二成分の全Jacobi・68/16証明書、可解支持、Pfaffian。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_translation_components.tex) |
| `python computations/check_product_weighted_solvable_components.py` | 主冪零方向を持つ可解支持二成分の全Jacobi・68/16証明書、支持とPfaffian因子。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_weighted_solvable_components.tex) |
| `python computations/check_product_quadratic_block_components.py` | W四成分の68/16証明書と支持、両source型の半単純・Jordan二次元ブロックの全係数条件、Z_CT/D/Wへの普遍Poisson変形と座標同値。SymPy使用 | 検証・共通。[本文](../papers/sections/product_quadratic_block_components.tex) |
| `python computations/check_product_triangle_four_components.py` | Vの二成分の普遍一次族、Pfaffian、67/17証明書、G×C*の開軌道と滑らかな境界。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_triangle_four_components.tex) |

### semisimple / 半単純対称性の切片

開辺と零辺の全帰属、および正規化された小Jacobi切片の再生成。

`python computations/run_checks.py --dry-run semisimple` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_semisimple_open.py` | α=1・二辺非零開切片の八変数消去、QQ分岐イデアル、七型全帰属、Cの最小冪零境界。SymPy使用 | 検証・共通。[本文](../papers/sections/product_semisimple_open.tex) |
| `python computations/check_product_semisimple_zero.py` | 零辺切片の原28式からの定数消去、QQ理想等号、10+20族の全Jacobiと全帰属、境界J67、鏡像とA_MMの一致。SymPy使用 | 検証・共通。[本文](../papers/sections/product_semisimple_zero.tex) |
| `python computations/check_product_semisimple_slice.py --alpha 1 --chart both_zero` | 半単純対称性の小Jacobi切片を再生成。α=1全切片の全帰属はopen/zeroの二checkerと本文で証明済み。SymPy使用 | 検証・共通。[本文](../papers/sections/product_semisimple_zero.tex) |

### ranktwo / 階数二と純粋三次の還元

接大域場、両pure非零、既約pureと三角形の安定・非安定分岐。大域尽性の幾何的証明は対応原稿を読む。

`python computations/run_checks.py --dry-run ranktwo` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_ranktwo.py` | 一般行列P,Qの括弧恒等式、π_sの大域表示とdet=−3、三角形放射型の共鳴核 | 検証。[本文](../papers/sections/product_rank_two_reduction.tex) |
| `python computations/check_product_triangle_ranktwo.py` | R_△の普遍Jacobi・階数二・65/19証明書・因子交換、三角形分岐と共鳴成分への変形。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_triangle_ranktwo.tex) |
| `python computations/check_product_bipure.py` | 固定半単純場の全11次元切片、接大域場・無限小自己同型の次元1。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_bipure_structure.tex) |
| `python computations/check_product_tangent_reduction.py` | 全NN切片11次元、反対半単純への変形、共役型別の接性・固有値条件。標準Pythonのみ | 検証。[本文](../papers/sections/product_net_component.tex) |
| `python computations/check_irreducible_pure_net.py` | 残差行列の全型、node/cusp/Fermatの射影安定化群、尖点対数形式の非閉性、二次曲線＋割線／接線の対数接続。SymPyを使用 | 検証。[本文](../papers/sections/product_irreducible_pure_net.tex) |
| `python computations/check_product_ranktwo_core.py` | 既約純粋三次の無限小Poisson自己同型が零、全放射支持の剪断恒等式。SymPyを使用 | 検証。[本文](../papers/sections/product_rank_two_reduction.tex) |
| `python computations/check_product_cubic_ranktwo.py` | 三次曲線の各型の全共鳴核、重複直線を含む変形と定階数持上げ。SymPyを使用 | 検証。[本文](../papers/sections/product_cubic_ranktwo.tex) |

### net / Gaussianネットと非被約純粋曲線

Gaussian同型、Plücker関係、共変量、三重線・二重線の安定ネットと最高次還元。補助反例も保持する。

`python computations/run_checks.py --dry-run net` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_plucker.py` | 全Plücker二次関係1050次元、226重量ブロックのQQ階数と既約表現分解。標準Pythonのみ | 検証・共通。[ノート](../notes/product_rank_two.md) |
| `python computations/check_product_net_covariants.py` | 18変数chart上の二次共変量消滅、affine非net点、三角型での接場抽出の障害。SymPyを使用 | 検証・共通。[ノート](../notes/product_rank_two.md) |
| `python computations/check_product_tripleline_reduction.py` | 三重直線の最高次共通像・従属・零の還元と射影場括弧。SymPyを使用 | 検証。[本文](../papers/sections/product_tripleline_exhaustion.tex) |
| `python computations/check_product_tripleline_kernel.py` | 一般A=s0+s1a+s2bの共通核全解、21次minor4κ⁸、下位式、detN=Aの一次展開行列。SymPyを使用 | 検証・共通。[本文1](../papers/sections/product_doubleline_exhaustion.tex) / [本文2](../papers/sections/product_tripleline_exhaustion.tex) |
| `python computations/check_product_doubleline_independent.py` | 二重直線の独立最高次還元に使う残差固有値、adの固有値−1の排除。SymPyを使用 | 検証。[本文](../papers/sections/product_doubleline_exhaustion.tex) |
| `python computations/check_product_doubleline_dependent.py` | 従属最高次の二方向、階数10の線型全解と低次全分岐、二つの明示net。SymPyを使用 | 検証。[本文](../papers/sections/product_doubleline_exhaustion.tex) |
| `python computations/check_product_doubleline_zero_highest.py` | 零最高次の28×16系rank14/minor−2、普遍Jacobi・PfaffianとGaussian84係数一致。SymPyを使用 | 検証。[本文](../papers/sections/product_doubleline_exhaustion.tex) |
| `python computations/check_product_double_line_net.py` | 三つの二重直線安定ネット、混合rank8/4/4、階数二局所尽性の65/19証明書。標準Pythonのみ | 検証。[本文](../papers/sections/product_net_double_line.tex) |
| `python computations/check_ranktwo_net_boundary.py` | 安定な三重直線ネットでのJacobi＋Pfaffianの階数65、net微分19、局所尽性。SymPyを使用 | 検証。[本文](../papers/sections/product_net_component.tex) |
| `python computations/check_semisimple_covariant_slice.py` | 反対半単純切片の共変量零理想、Gr(3,5)の五式、h⁰F=1の非net反例。SymPyを使用 | 検証。[ノート](../notes/product_rank_two.md) |
| `python computations/check_product_net.py` | Gaussian同型84、Plücker錐成分の65/19証明書、両純粋三次の滑らかさ、接場なし、既約三次の安定性、π_sのネット表示。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_net_component.tex) |

### elliptic / 楕円・行列式・三次接続

H/J、相対商、Moore/Weierstrass族、特異三次と次数一排除。

`python computations/run_checks.py --dry-run elliptic` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_elliptic.py` | H_yの普遍Jacobiの厳密補間、65/19証明書、射影rank10、トレース不変量と楕円曲線の普遍恒等式。標準Pythonのみ | 検証・共通。[本文1](../papers/sections/product_elliptic_components.tex) / [本文2](../papers/sections/product_relative_moduli.tex) |
| `python computations/check_product_determinantal_chart.py` | 一般18行列変数で全八列・逆写像・左右変換則を厳密検証。SymPyを使用 | 検証・共通。[本文](../papers/sections/product_determinantal_naturality.tex) |
| `python computations/check_smooth_pure_degreeone.py` | 滑らかな純粋成分を持つ接続の次数一をA=0で排除する、18行列変数の普遍外積恒等式。SymPyを使用 | 検証。[本文](../papers/sections/product_smooth_pure_classification.tex) |
| `python computations/check_product_moore_family.py` | Jの普遍Jacobi、Moore接続の分子恒等式、三次式の勾配ゲージへの境界を有理関数体上で検証。SymPyを使用 | 検証。[本文](../papers/sections/product_cubic_connection.tex) |
| `python computations/check_product_cubic_connection_component.py --certificates` | JのMoore行列を厳密微分し、整数JD=0、65/19証明書、mixedrank8、非零Pfaffianを検証。SymPyを使用 | 検証・共通。[本文](../papers/sections/product_cubic_connection.tex) |
| `python computations/check_product_singular_cubic_connection.py` | 四パラメーターWeierstrass族の行列式・単純極・普遍Jacobi、節点/尖点の正規化像とB変換、四代表のJacobi/固定pure階数65/65、族の微分とpure射影。`--certificates`で全minor添字 | 検証・共通。[本文](../papers/sections/product_singular_pure_classification.tex) |
| `python computations/check_product_relative_quotient.py` | 次数3の作用と八列の同時共役、線型行列式表示、零三次曲線との射影Poisson同型。SymPyを使用 | 検証。[本文](../papers/sections/product_relative_moduli.tex) |

### conic_log / 二次曲線の対数接続と留数

割線・接線の対数型、モノドロミー、冪零中心化環、符号付きJordan型。

`python computations/run_checks.py --dry-run conic_log` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_tangent_conic_log.py` | 接線C-logの全型・共鳴核と割線への普遍変形、upper Jordan例外の持上げ。SymPy使用 | 検証。[本文](../papers/sections/product_tangent_conic_log.tex) |
| `python computations/check_product_residual_monodromy.py` | 水平三次式の不変核、滑らかな残余三次のSmith四型と極係数。SymPy使用 | 検証。[本文](../papers/sections/product_residual_monodromy.tex) |
| `python computations/check_product_regular_unipotent.py` | 主冪零中心化環、三次不変核、J3全正常形と割線・接線sourceの普遍SNC変形の全Jacobi・Pfaffian。SymPy使用 | 検証。[本文](../papers/sections/product_regular_unipotent.tex) |
| `python computations/check_product_nilpotent_centralizer.py` | 捩れ閉一形式の全共鳴、階数一中心化環、正負整数共鳴の全三次条件、W1/W2への普遍変形と射影座標同値。SymPy使用 | 検証。[本文](../papers/sections/product_nilpotent_centralizer.tex) |
| `python computations/check_product_signed_monodromy.py` | 階数二Fuchs接続の非対数項・唯一の共鳴の消滅、C-log横断ゲージ、符号付きJordanのSNC変形、位数二の射影・判別式恒等式。SymPy使用 | 検証。[本文](../papers/sections/product_signed_monodromy.tex) |
| `python computations/check_product_conic_line_connections.py` | 割線C-logの全標準形・例外重み・三次式の一意性・成分への座標同値、B_xの次数四ゲージ。SymPy使用 | 検証。[本文1](../papers/sections/product_borel_secant_components.tex) / [本文2](../papers/sections/product_secant_conic_log.tex) |
| `python computations/check_product_conic_log_components.py` | Q_sr/Q_rs16の一次Poisson族、全Pfaffian恒等式、支持代数、割線点と接線境界の68/16証明書。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_conic_log_components.tex) |
| `python computations/check_product_conic_triangle.py` | L_CT/L_TC16の線型Poisson族、68/16証明書、PM境界のLie指数恒等式。標準Pythonのみ | 検証・共通。[本文](../papers/sections/product_conic_triangle.tex) |

### integral / 整数型の水平残余

Smith指数、次数入力、定数・一次・二次元束・三次の水平点と全帰属。

`python computations/run_checks.py --dry-run integral` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_integral_residual_degrees.py` | 特異点の随伴ベクトルの局所恒等式、全整数次数・六Smith型、水平点の重み。全解と帰属・不存在は下記のconstant_point、linear_membership、pencil_point、cubic_pointと本文で処理。SymPy使用 | 検証。[本文](../papers/sections/product_integral_residual_degrees.tex) |
| `python computations/check_product_integral_low_degree.py` | 定数核の横断接線条件、節点正規化、指数二の場合の全九係数の階数九と非零小行列式。SymPy使用 | 検証。[本文](../papers/sections/product_integral_low_degree.tex) |
| `python computations/check_product_integral_constant_point.py` | 次数二の第二pureの一意性、五ブロックの全20共鳴拡張係数、全線型系の階数16/17、V_x/B_xへの座標同定と接線変形。SymPy使用 | 検証。[本文](../papers/sections/product_integral_constant_point.tex) |
| `python computations/check_product_integral_linear_point.py` | K=(1,a,b)の全64混合係数、19→11自由係数、全Jacobiイデアル等号、両sourceの二パラメーター正常形。pencil_tangent checkerの基底を参照。成分帰属は下記linear_membershipで検証。SymPy使用 | 検証。[本文](../papers/sections/product_integral_low_degree.tex) |
| `python computations/check_product_integral_linear_membership.py` | 二正常族へのWeierstrass多項式退化、大域性・全Jacobi・全六係数同定、全Jacobi65次minor。SymPy使用 | 検証。[本文](../papers/sections/product_integral_low_degree.tex) |
| `python computations/check_product_integral_pencil_point.py` | 一次水平点rank2の全六代表、64混合＋10純粋係数、両境界スペクトルとの全イデアル等号、二正常族のJへのPoisson退化と局所証明書。SymPy使用 | 検証。[本文](../papers/sections/product_integral_pencil_point.tex) |
| `python computations/check_product_integral_cubic_point.py` | 最後の次数三Kの接線条件、節点の非零5次行列式・尖点の4次小行列式と次元0/1、残余自己同型による自明モノドロミー。SymPy使用 | 検証。[本文](../papers/sections/product_integral_cubic_point.tex) |
| `python computations/check_product_integral_residual.py` | 節点・尖点残余の全局所重み型と記号的Smith指数p、C-log残余因子、安定化核、双対化・接錐の一形式。SymPy使用 | 検証。[本文](../papers/sections/product_integral_residual.tex) |

### order_two / 位数二の水平残余

滑らかな二次残余、直線束、共点三線・二重線・三重線、全アフィン拡張。

`python computations/run_checks.py --dry-run order_two` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_order_two_degenerate.py` | Y_x/Y_yの全パラメーターJacobi・ゲージ・射影、68/16の整数相補証明書と支持括弧、水平三角形の全一次中心・定数像。`--certificates`で行・列添字も再生成。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_degenerate.tex) |
| `python computations/check_product_order_two_finite.py` | 位数二の鋭い因子次数、三線型ブロックの全16変数アフィン拡張、B_y/Cへの座標同値。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_finite.tex) |
| `python computations/check_product_order_two_linear_pair.py` | 移動一次線のrank3係数型。全64混合係数の消去、非零変数だけをpivotとする全特殊点、割線型Cへの同定と接線型の排除。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_finite.tex) |
| `python computations/check_product_order_two_pencil_secant.py` | 割線sourceのrank2直線束の全係数。全非零ρ・全zを保持した消去、全Jacobiイデアル、唯一の対数的族。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_pencil_secant.tex) |
| `python computations/check_product_order_two_pencil_tangent.py` | 接線sourceの十一代表への全軌道還元、64混合係数と10純粋係数、全イデアル等号、全残余二次式の退化。SymPy使用 | 検証・共通。[本文](../papers/sections/product_order_two_pencil_tangent.tex) |
| `python computations/check_product_order_two_concurrent.py` | 共点三線/二重線の一般極係数とdw=ω_A/r、非定数接線例の水平射影・モノドロミーの局所入力・Cへの全六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_concurrent.tex) |
| `python computations/check_product_order_two_nonreduced.py` | 三重線の極係数矛盾、全rの平方ブロック、定数射影の接線共点三線の普遍変形とD_x^res/B_yへの全六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_nonreduced.tex) |
| `python computations/check_product_order_two_moving_rankone.py` | 共点三線の階数一平方と次数排除、全64係数・全16平行移動係数のイデアル等号、C/B_yへの全六係数同定、二重線の必要次数入力。pencil_tangent checkerの大域基底とconic_componentの族を参照。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_moving_rankone.tex) |
| `python computations/check_product_order_two_linear_double.py` | 定数単純行の半整数全共鳴・全16アフィン係数、新Xの全Jacobi・Pfaffian・射影・交換不変性、69/15相補証明書、全加法安定化群と多項式Lie–Poisson同定。`--certificates`でminor添字を再生成。SymPy使用 | 検証・共通。[本文](../papers/sections/product_order_two_linear_double.tex) |
| `python computations/check_product_order_two_both_linear.py` | 両一次行の全64混合係数、特殊枝の排除、Tr局所化イデアルの等号、r=1/2の唯一軌道、全JacobiとCへの全六係数同定。SymPy使用 | 検証・共通。[本文](../papers/sections/product_order_two_both_linear.tex) |
| `python computations/check_product_order_two_double_moving.py` | 接線位数二・二重線の定数重複行、全16平行移動係数と三共鳴値、U_x/Y_xと割線sourceへの普遍Poisson変形。SymPy使用 | 検証。[本文](../papers/sections/product_order_two_double_moving.tex) |

### trivial_double / 自明モノドロミーと重複直線

共点三線、三重線・二重線の全Smith指数、定数行と両一次行。

`python computations/run_checks.py --dry-run trivial_double` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_trivial_monodromy.py` | 自明共点三線のH_x同定・W交叉族・有理水平座標、三角形原始行の留数線型性、CL行列式の余因子表示と第二pureの一意性。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_monodromy.tex) |
| `python computations/check_product_trivial_nonreduced.py` | 任意Smith指数の三乗極の矛盾、三重線の全整数正常形、両sourceのZ_CCへの普遍Poisson変形。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_nonreduced.tex) |
| `python computations/check_product_trivial_double_residue.py` | 全Smith指数の二重線極、完全微分の三恒等式、対数正常形とZ_CTへのPoisson変形。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_double_residue.tex) |
| `python computations/check_product_trivial_double_constant_repeated.py` | 定数重複行の全整数共鳴・アフィン拡張・全Jacobiイデアル、W_1,x/A_MMへの変形と六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_double_constant_repeated.tex) |
| `python computations/check_product_trivial_double_constant_simple.py` | 定数単純行の両source各八代表、全64混合係数、全平坦性/Pfaffianイデアル、D_xへの同定。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_double_constant_simple.tex) |
| `python computations/check_product_trivial_double_both_linear.py` | 両一次行の四代表、r=1を含む極恒等式、基点付き代表の全二分岐と単位イデアル。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_double_both_linear.tex) |

### trivial_tangent / 自明モノドロミーの接線型残余

接線付き二次残余の全必要入力、metric/lineの次数・付値別消去。

`python computations/run_checks.py --dry-run trivial_tangent` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_trivial_tangent_residual.py` | 接線二次残余の付値・当初の16必要入力、水平式、定数QのB=0正常形、一次Qの二族の全Jacobiと枠、第一例のV_x同定、第二h族のG同値・JへのPoisson変形と滑らかなpure。SymPy使用 | 検証・共通。[本文](../papers/sections/product_trivial_tangent_residual.tex) |
| `python computations/check_product_trivial_tangent_residual.py --tangent-spaces` | 二例の全Jacobi微分67/65・実G軌道15/16・mixed4/6の厳密QQ階数、非零mod101小行列式、第二例のh方向。帰属と既知成分の次元を合わせて全概型での滑らかさを得る。SymPy使用 | 検証・共通。[本文](../papers/sections/product_trivial_tangent_residual.tex) |
| `python computations/check_product_trivial_tangent_linear_metric.py` | u=0,e=1の五正常Qの全被覆、全64混合係数、特殊パラメーターを含む全消去、d=0排除・d=1のV_xとd=2のJ。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_linear_metric.tex) |
| `python computations/check_product_trivial_tangent_linear_determinant.py` | detQ=cfの一次対称表示、平坦性の三枝、次数二以下の全原始行、唯一正常形とH_xの全六係数同定、65次minor。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_linear_determinant.tex) |
| `python computations/check_product_trivial_tangent_constant_line.py` | 定数ℓの階数一因子分解、奇数付値の全水平式・平坦性・第二pure、u=1,e=2のT_x同定と他の奇数入力の排除。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_constant_line.tex) |
| `python computations/check_product_trivial_tangent_constant_line_zero.py` | u=0の定数ℓの全分類、N_x^(4)代表、全Jacobi・軌道・横断方向・二次障害の68/15/16/69証明書、Pfaffianと混合階数。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_constant_line_zero.tex) |
| `python computations/check_product_trivial_tangent_constant_line_four.py` | u=4,e=3の二標準行、全16平行移動・全10第二pure係数、Pfaffianによる一型排除、非退化全正常族とH_xの全六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_constant_line_four.tex) |
| `python computations/check_product_trivial_tangent_quadratic_metric.py` | 一次ℓ四型の全64係数、Pfaffian可除性の線型化、二次Q復元、detQと接線余因子の微分恒等式、二基点型の普遍障害。SymPy使用 | 検証・共通。[本文](../papers/sections/product_trivial_tangent_quadratic_metric.tex) |
| `python computations/check_product_trivial_tangent_quadratic_zero.py` | u=0の全Jacobiイデアル、接点型二枝の排除、全h正常族の原始次数・有理水平枠、滑らかなpureへのPoisson変形と65次証明書。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_quadratic_zero.tex) |
| `python computations/check_product_trivial_tangent_quadratic_one.py` | u=1の全イデアルと全特殊枝、k≠0正常族の原始次数・接線条件・有理水平枠、一次D_kによるH_xの全六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_quadratic_one.tex) |
| `python computations/check_product_trivial_tangent_quadratic_three.py` | u=3の階数三型の完全平方、接点型22→17係数の厳密行操作、全Jacobiイデアルにおける三余因子の零剰余と全排除。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_tangent_quadratic_three.tex) |

### trivial_conic / 自明モノドロミーの二次曲線枠

有限留数、枠の指数配分、定数・移動metric/line、最後の原始枠。

`python computations/run_checks.py --dry-run trivial_conic` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product_trivial_conic_residual.py` | 接線二次曲線残余の完全微分と安定化代数、両sourceの有界接線枠恒等式、五付値型、固定枠のアフィン線型性。留数の明示的絞り込みは下記finite checker。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_conic_residual.tex) |
| `python computations/check_product_trivial_conic_finite.py` | C留数の六整数候補、C/L次数から四入力への絞り込み、両成分・両節点の対数微分、接線sourceの全正常形とZ_CCへの変形。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_conic_finite.tex) |
| `python computations/check_product_trivial_conic_frames.py` | m1の全重み条件とA_MM/B_x同定、m2の全16アフィン＋6純粋係数のイデアル等号とH_xの随伴行列表示。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_conic_frames.tex) |
| `python computations/check_product_trivial_conic_zero_frames.py` | k2の全次数・全重み・二正常族とH_x/T_x/D_y^res帰属、k3の十必要行次数配分。SymPy使用 | 検証・共通。[本文](../papers/sections/product_trivial_conic_zero_frames.tex) |
| `python computations/check_product_symmetric_pencil.py` | 非零定数行列式を持つ一次対称行列の全正常形を支える自己随伴・跡・定数合同・固定接点の恒等式。SymPy使用 | 検証。[本文](../papers/sections/product_symmetric_pencil.tex) |
| `python computations/check_product_trivial_conic_constant_line.py` | 定数ℓの全16平行移動＋6第二pure係数、全共鳴、(0,3,3)排除、(0,2,4)枠・普遍族とB_xへの退化・全六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_conic_constant_line.tex) |
| `python computations/check_product_trivial_conic_constant_metric.py` | 直交支持の外積同型、全Jacobiの一階jet分解、第二pureの二次因子と因子交換後の対数性。零pure排除・全帰属は本文の幾何的証明。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_conic_constant_metric.tex) |
| `python computations/check_product_trivial_conic_moving_data.py` | 一次Qの全正常化、全64混合係数・全平坦性/Jacobiイデアル、三配分のV_x/J同定、全λ族と枠、2ρ0のJacobi65次minor。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_conic_moving_data.tex) |
| `python computations/check_product_trivial_conic_linear_line.py` | 最後(1,3,3)の全一次系・行列式、指数二の排除、原始枠・大域接続・全Jacobi・J切片への全六係数同定。SymPy使用 | 検証。[本文](../papers/sections/product_trivial_conic_linear_line.tex) |

### core / P²×P²の共通模型

84基底・160 Jacobi式、双一次零因子、一般横断二重構造の独立検算。

`python computations/run_checks.py --dry-run core` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_product.py --full-model` | 84基底、独立160 Jacobi二次式、2480項、十一の追加成分の証明書、一般二重の二次障害。標準Pythonのみ | 検証・共通。[基底と証明書](../papers/sections/product_snc_supports.tex) |
| `python computations/check_product_double.py` | 任意関数としての普遍横断一次変形の全四恒等式を独立検証 | 検証。[本文](../papers/sections/product_dependent_supports.tex) |
| `python computations/check_product_divisor.py` | 全行列変数による余因子・Jacobi・Pfaffian恒等式、Gaussian rank36、monopole resultantと一般族の純粋因子排除 | 検証。[本文](../papers/sections/product_resonance_casimir.tex) |

### flag / Fl(3)

Gaussian支持、affine/放物/零因子構造、尽性と全概型の非被約性。

`python computations/run_checks.py --dry-run flag` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_flag.py` | Gaussian/Jacobi次元、R,B,P±の微分、延長式、torus固定ideal | 検証。[本文](../papers/chapters/flag_components.tex) |
| `python computations/check_support.py` | 階数4支持の全9固定点と接空間・矩形射微分 | 検証。[本文](../papers/chapters/flag_components.tex) |
| `python computations/check_affine.py` | 7次元成分、rank6、核、Jacobi微分21・軌道微分7、全作用写像比較とrank1 nilpotent Lie型 | 検証。[構成](../papers/chapters/flag_components.tex) / [尽性](../papers/chapters/flag_exhaustiveness.tex) |
| `python computations/check_rank6_supports.py` | 可換核五型、局所化ideal等式、principal nilpotentの全軌道表示 | 検証。[本文](../papers/chapters/flag_exhaustiveness.tex) |
| `python computations/check_tangent_symmetries.py` | 非正則接ベクトル場二型でのPfaffian ideal包含・二乗包含 | 検証。[本文](../papers/chapters/flag_exhaustiveness.tex) |
| `python computations/check_divisorial.py` | adjugate恒等式、放物型の二次形式表示とGaussian恒等式 | 検証。[本文](../papers/chapters/flag_components.tex) |
| `python computations/check_cubic_obstruction.py` | 四次重み零行列の階数579/580、15P+tr(bC)の264乗数証明書 | 検証。[本文](../papers/chapters/flag_scheme.tex) |
| `python computations/check_foliation_examples.py` | 代数的可積分だがpencilでないprimitive rank4例、affine型のnon-Kupka点 | 検証。[本文](../papers/chapters/flag_exhaustiveness.tex) |

### cube / (P¹)³の固定版監査

外部repoの指定commitだけを入力とする八つの小行列式の再現。

`python computations/run_checks.py --dry-run cube` で実行内容を表示する。

| 実行コマンド | 検証内容 | 役割・対応 |
|---|---|---|
| `python computations/check_cube_certificates.py /path/to/nc-birat-3folds` | HEAD=6887c8af698515785ae5da06bbb70f0abe75879bを確認し、印刷8小行列式を再現 | 検証。[固定入力](https://github.com/uedakazushi/nc-birat-3folds/blob/6887c8af698515785ae5da06bbb70f0abe75879b/monograph/classification_cube.tex) |

## 外部入力と確認状態

`puremixed_radial_local --certificates` は、D0の一般横断環A6の全二次障害と全三次式生成、Hilbert(1,4,1)・長さ6・socle1を厳密計算しPASSした。全局所環同定は形式切片・Nakayamaによる本文の証明と合わせる。固定P0の五成分の全交叉と開軌道外の局所構造は未完である。


共点・三重直線の現行検証は、必要十分な全係数系と正則型排除を基礎に、共通核の有限算術証明書とr行列縮約、非零比例対の全正常化、零対の境界構造とB^triangle退化、三重直線の最高次共通核二正常族の全帰属と、両共点零対の16変数必要十分系を対象とする。上表が再現コマンドの正本であり、厳密計算、独立読解、静的監査、組版の実施状態は[原稿案内](../papers/README.md#現行版の確認状態)に集約する。全既存checkerの一括再実行は行わない。

新規四節は、作成担当以外のAIが独立に読み、sourceで許される正常化、特殊係数・κ=0/≠0の全被覆、全残余系からの恒等式、既約族と滑らかな通過点による成分帰属を点検した。原稿の証明、独立読解、数学checkerの実行、静的監査、組版を区別する。形式証明器や人間の査読による確認ではない。先行研究との網羅的な新規性確認も未完である。

既存の106成分と一般局所環、純混合全閉点の帰属、固定P0の正確な五成分とD0の一般非被約性を保持する。これらの既存checkerを今回一括再実行したという意味ではない。全Poisson概型の下界106は不変で、残る主入力は共点の零対かつ非零第二pureと、三重直線の零・比例・独立共通像という三最高次入力の全補完である。D0の一般横断環は長さ6と確定し、五成分交叉と特殊点局所環が副課題として残る。

最終静的監査・LuaLaTeX組版・PDF表示確認の状態は[原稿案内](../papers/README.md#現行版の確認状態)を正本とする。`--audit` は数学checkerを実行しない。既存の候補診断・106成分索引・変更影響による計算選択を継続利用する。

cube監査だけは、別の `nc-birat-3folds` checkout が必要である。入力を最新HEADへ読み替えず、commit `6887c8af698515785ae5da06bbb70f0abe75879b` と `monograph/classification_cube.tex` の `cube:th:classification` を用いる。checker自身がHEADを照合し、八つの小行列式だけを再現する。GIT・量子化など同repoの後続結果を再検証するコマンドではない。

```bash
python computations/run_checks.py --dry-run cube --cube-repo /path/to/nc-birat-3folds
python computations/run_checks.py cube --cube-repo /path/to/nc-birat-3folds
python /path/to/nc-birat-3folds/computations/check_jacobi.py
```

保持する三角形の数学的検証では `triangle_cross_nilpotents`、`triangle_commuting_cross`、`triangle_cross_membership --certificates` の三checkerを全実行して全てPASSである。全十B係数の消去、正則・非可換交差対の排除、全十六P/Q係数のイデアル等号、八正常族、既存二族との全係数射影同定、共通像の実二変数Poisson pencil、新Z5交換対の全Jacobiと実軌道微分を再生成した。

独立な監査では、既存のfield/bracket helperを使わず四座標からJacobi式を作り、正則型・非可換型の係数イデアルと全P,Qの残余イデアルを照合した。新Z5代表の全84方向の直接座標Jacobi行列は175行でQQ階数68、群15・尺度追加16であり、既存160行エンジンと一致する。全アフィン尽性は片側切片・構造定理・有限正常形・全八族の帰属の証明依存を読解した。閉点還元と成分認定を、固定切片の被約性や全特殊点の局所環と同一視しない。

定数E10の半単純全枝・平行移動型・共鳴値−3/3/2/2の六成分と一般局所環については、対応する三checkerの全実行と独立座標監査を保持する。全二重直線pureの尽性は正則境界の開閉切片と非正則五入力の全補完の論理点検に基づく。これらの既存計算を今回一括再実行したとの主張ではない。

静的構成は `run_checks.py --audit` と `--list` から再生成する。数学checker・コマンドの被覆と依存関係は現行ソースのASTと本表を正本として照合する。`run_checks.py --audit` は構文・依存・CLI・被覆に加え、成分表とJSON、定理ラベル、主要依存、入力・文献・文書リンクを監査する。数学モジュール実行や形式証明ではない。使用環境はPython 3.12.16 / SymPy 1.14.0。上記の既存実行のPASSを保持するが、現行版の全体静的監査の最終状態は原稿案内を参照する。


既存の横断長3・4の検算は、普遍横断二方向、長さ3の三独立二次障害と65/17/19/68、長さ4の相対二次障害の階数2と65/17/19/67を確認している。二つの全完備局所環については本文と検証器の独立読解を行い、相対的な一次消滅、二次係数行列の可逆性またはNakayamaによる高次項の吸収を点検済みである。非零T四入力の実変形・全六係数の射影同定・零係数への帰属、および `doubleline_zero_boundary` の全48+10係数とJacobi式の恒等的一致も確認済みである。

既存の `doubleline_log_nonzero`、`doubleline_log_minimal`、`puremixed_parabolic` には、全ν≠0・全T=0帰属、一般二重の普遍横断方向・二次障害、最大放物支持の全48係数・全核・Mへの実一次族について厳密計算と独立点検がある。`doubleline_hamiltonian`、`triangle_minimal_diagonal`、`doubleline_log_semisimple`、`doubleline_image_local`、`doubleline_image_final` も、N^dlの66/17/18/67、全対角最小Q切片、全半単純留数、Ξ0の実族・全パラメーター同定・局所次元17・二形式枝・三次／四次初項を検証している。全checkerを今回一括再実行したという意味ではない。形式証明器による確認はしていない。

完全重複ファイルはない。`triangle_zero_obstruction` と `triangle_zero_lifting` は二次障害と実際の全局所環、`doubleline_image_local` と `doubleline_image_final` は局所構造と明示的な大域帰属、`integral_linear_point` と `integral_linear_membership` は全正常形と成分帰属という異なる証明を担う。似た名称だけで統合・削除せず、探索履歴や巨大な再生成出力は加えない。
