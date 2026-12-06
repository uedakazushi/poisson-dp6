# Poisson structures on degree-six del Pezzo varieties

2026-12-06 / v0.12（P²×P²の十七成分・三角形型の階数二分岐・Picard群による相対商、全分類は研究中）

**再開：** [研究方針](00_research_plan.md) → [AGENTS.md](AGENTS.md) → [研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)。

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を分類する。**最優先目標はP²×P²の完全分類。現在は少なくとも十七成分を確定している。** SNC部分の五成分尽性、二つの一般二重構造、三次形式空間を支配する二成分、一方の純粋成分が零の一般階数二構造の高混合階数部分を証明した。Fl(3)の被約台の五成分尽性と全概型の非被約性、三重積(P¹)³の指定版八成分分類の独立監査を保持する。四次元積の全成分の尽性は未証明である。

## P²×P²：少なくとも十七の既約成分

| 族 | 個数 | アフィン次元 | 一般混合階数 | 一般点の概型構造 |
|---|---:|---:|---:|---|
| 分離S |1|20|0|滑らか |
| C×C, C×T, T×C |3|17|1|滑らか |
| T×T |1|18|2|滑らか |
| 可換放射型N_x,N_y |2|22|2|**横断二重点** |
| 共鳴λ=2、因子交換 |2|20|3|滑らか |
| 共鳴λ=−1、因子交換 |2|16|3|滑らか |
| モノポール構成を含むM |1|19|8|滑らか |
| 標準対角作用K_s、双対対角作用K_vee |2|17|8|滑らか |
| 滑らかな三次曲線を伴う射影型H_x,H_y |2|19|8|滑らか |
| 両純粋成分を持つ階数二型R_△ |1|19|4|滑らか |

Cは滑らかな二次曲線と割線、Tは三角形。Sと最初の四つの混合成分が**SNC log symplectic軌跡の閉包を尽くす**。十七成分全体の尽性は未証明。混合階数はsl3⊗sl3の8×8係数行列の階数で、多様体上の点ごとの階数と異なる。N・共鳴型・R_△の七成分では点ごとの一般階数は二、残る十成分では四。

N_x,N_yの一般点では、全Poisson概型の完備局所環が `C[[t1,…,t22,z]]/(z²)` となる。普遍的な横断一次変形と非零二次障害の両方を用いて証明した。Casimir点では接空間29、全二次障害は消えるが、内在的三次障害は非零。固定双一次因子上で零となる全構造は `adj(N)∈C Q` という八二次式で概型として記述する。

K_sとK_veeの一般退化因子は三つの(1,1)因子で、各因子の行列階数は前者で2、後者で3。H_yは純粋第一成分A=0で、純粋第二成分Bの全三次形式空間A10への射影が支配的、一般fiberは9次元である。一般のBの零曲線は滑らか。H_xは因子交換。固定した一般三次式B_E上で構成した9次元の被約ファイバー成分F_Eは、3×3の正規化線型行列式表示の空間と同型である。そのPGL3_x幾何商は **Pic⁰(E)∖{O_E}**。混合階数8の部分の商はPic⁰(E)∖Pic⁰(E)[3]で、非零三等分点8個の上では混合階数がちょうど7となる。全点で一般Poisson階数は4。パラメーター曲線C=E/μ3からの商写像の次数は3で、射影商モデルはE_inv≅Eと決定した。全ファイバーの幾何的既約性・概型構造は未決。線型行列式表示とPicard群の対応はBeauvilleの既知定理を用いる。双対Casimir点にはK_vee,H_x,H_yの少なくとも三成分が通る。

**一般階数二の構造定理：** π=A+R+B、π²=0、一方の純粋成分が零、混合rank≥4なら、A=B=0となり、座標変更とスカラー倍を除いて標準×標準Casimir π_sただ一つである。混合rankは8で、4〜7は生じない。その葉は、二点を結ぶ直線ℓを固定した `(ℓ×ℓ)\Δ`。これはK_sの境界に属する。さらにA=0、B≠0で零三次曲線が三角形なら、階数二構造はR_△∪E_2,x∪Z_TTに全て帰属する。他の三次曲線型と、両純粋成分非零の全帰属は残る。

**新成分R_△の内在的表示：** Z=a∂a−c∂cに接しZ不変な全双ベクトルは11次元の線型Poisson空間L_Zをなし、群掃引の閉包がR_△である。R_△は19次元の有理多様体で因子交換不変。一般の接大域場と無限小Poisson自己同型はいずれも一次元、群による有理商は4次元。一般の飽和接葉層Fは `0→O(−1,−1)→O⊕O(−1,0)⊕O(0,−1)→F→0` と表示され、その非局所自由集合はP¹×P¹内の(1,1)曲線である。これは葉層の特異集合全体の記述とは異なる。一般の両純粋成分非零の場合もdetF=Oかつ全偏極で半安定となるが、安定分岐の分類は未了。

完全な証明と基底は主原稿から読み込む [四次元積の本文](papers/sections/product_classification.tex)。これは独立論文ではなく、主原稿は引き続き `papers/poisson-dp6.tex`。各成分の構成・Jacobi微分・族の微分・非零小行列式は再現コードで検証できる。成分定理と概型構造の文献上の新規性は未確認。

## Fl(3)の完全分類：被約既約成分

| 被約成分 | アフィン次元 | 一般Gaussian階数 | 幾何的表示 |
|---|---:|---:|---|
| R | 13 | 2 | Gr(2,8)のpencil錐 |
| B | 10 | 4 | 二つの平面のpencilの積 |
| P−, P+ | 8,8 | 6 | 各Segre P²×P⁵錐、二次形式×pencil |
| A | 7 | 6 | 正則冪零元を含む二次元affine Lie代数作用の軌道閉包 |

**この五成分で尽くされ、各成分の一般点はPoisson概型で滑らかである。** 証明は主原稿 `thm:flag-complete`。Gaussian階数は8×8反対称行列の階数で、三様体上の双ベクトルの点ごとの階数とは異なる。

- 階数四の支持概型はP²×P²で、階数四以下はR∪Bで尽くされる。
- 零因子を持つ全非零解はP±。Gaussian階数は二次形式の階数の二倍。
- 大域ベクトル場に接する解、零因子のない閉有理形式の分岐を分類した。
- 残る安定な有理第一積分は、両射影のP¹上のガロア被覆と垂直不変因子の次数≤3によりHのpencilに限られる。
- 従って階数八の解は存在せず、階数六では支持の跡直交補空間が常に可換である。

**全Poisson概型は非被約である。** Jacobi idealをI、8×8 PfaffianをPとするとP∈sqrt(I)\I。八つの三次共変式Cは被約台上で消え、15P+tr(bC)∈I。四次斉次部分の有理数線型代数でP∉Iを確認する。冪零指数・成分交叉・埋め込まれた成分の全記述は未了。

Kuster, [arXiv:2503.14446v3](https://arxiv.org/abs/2503.14446v3), Theorem 5.7にはprimitive葉層の三成分R,B,Aが既に記載される。本稿はその尽性定理を入力にせず独立に証明し、零因子を持つ二成分と非被約性を併せて扱う。三族の新規性は主張しない。文献比較・適用範囲と補足記述の点検は本文とノートに記す。

## 他の模型と切断

| 対象 | 現在の結果 | 残ること |
|---|---|---|
| 次数6曲面S6 | Poisson概型はA7 | 商・相対問題は後続課題 |
| (P¹)³ | 八成分、次元13,10,10,10,9,9,9,9。[指定commit](https://github.com/uedakazushi/nc-birat-3folds/blob/6887c8af698515785ae5da06bbb70f0abe75879b/monograph/classification_cube.tex)の尽性・一般正則性を独立監査し8小行列式を再現。固定滑らかな曲面への一意延長 | Jacobi ideal全体の根基性、GIT・量子化は別課題 |
| Fl(3) | 五成分の尽性・非被約性、滑らかな偏極切断への一意延長と特殊二重点 | 成分交叉と冪零構造の詳細、特異切断 |
| P²×P² | 十七成分、SNC部分の尽性、一般二重構造、三角形型の階数二分岐、Pic⁰(E)による相対商 | 全成分の尽性、Hの全ファイバーの既約性、他の三次曲線型と両純粋成分非零の階数二構造 |

## 再現と確認状態

Python 3.12.16 + SymPy 1.14.0で、ルートから各スクリプトを実行する。四次元積とflagの計算には外部データは不要。cube監査だけは下記の固定commitの入力を用いる。

| コード | 検証内容 |
|---|---|
| `python computations/check_flag.py` | Gaussian/Jacobi次元、R,B,P±の微分、延長式、torus固定ideal |
| `python computations/check_support.py` | 階数4支持の全9固定点と接空間・矩形射微分 |
| `python computations/check_affine.py` | 7次元成分、rank6、核、Jacobi微分21・軌道微分7、全作用写像比較とrank1 nilpotent Lie型 |
| `python computations/check_rank6_supports.py` | 可換核五型、局所化ideal等式、principal nilpotentの全軌道表示 |
| `python computations/check_tangent_symmetries.py` | 非正則接ベクトル場二型でのPfaffian ideal包含・二乗包含 |
| `python computations/check_divisorial.py` | adjugate恒等式、放物型の二次形式表示とGaussian恒等式 |
| `python computations/check_cubic_obstruction.py` | 四次重み零行列の階数579/580、15P+tr(bC)の264乗数証明書 |
| `python computations/check_foliation_examples.py` | 代数的可積分だがpencilでないprimitive rank4例、affine型のnon-Kupka点 |
| `python computations/check_product.py --full-model` | 84基底、独立160 Jacobi二次式、2480項、十一の追加成分の証明書、一般二重の二次障害。標準Pythonのみ |
| `python computations/check_product_supports.py` | 混合rank2支持の線形全解表、affine一変数例外、共鳴λ=2,−1の核 |
| `python computations/check_product_double.py` | 任意関数としての普遍横断一次変形の全四恒等式を独立検証 |
| `python computations/check_product_divisor.py` | 全行列変数による余因子・Jacobi・Pfaffian恒等式、Gaussian rank36、monopole resultantと一般族の純粋因子排除 |
| `python computations/check_casimir_obstruction.py` | imJ=対角∧³sl3のQQ前像、全二次障害消失、非零三次障害 |
| `python computations/check_product_casimir_components.py` | K_s/K_veeの普遍括弧・Pfaffian、J/Dの67/17証明書、混合rank8。標準Pythonのみ |
| `python computations/check_product_elliptic.py` | H_yの普遍Jacobiの厳密補間、65/19証明書、射影rank10、トレース不変量と楕円曲線の普遍恒等式。標準Pythonのみ |
| `python computations/check_product_ranktwo.py` | 一般行列P,Qの括弧恒等式、π_sの大域表示とdet=−3、三角形放射型の共鳴核 |
| `python computations/check_product_triangle_ranktwo.py` | R_△の普遍Jacobi・階数二・65/19証明書・因子交換、三角形分岐と共鳴成分への変形。標準Pythonのみ |
| `python computations/check_product_bipure.py` | 固定半単純場の全11次元切片、接大域場・無限小自己同型の次元1。標準Pythonのみ |
| `python computations/check_product_relative_quotient.py` | 次数3の作用と八列の同時共役、線型行列式表示、零三次曲線との射影Poisson同型。SymPyを使用 |
| `python computations/check_cube_certificates.py /path/to/nc-birat-3folds` | HEAD=6887c8af698515785ae5da06bbb70f0abe75879bを確認し、印刷8小行列式を再現 |


v0.12では新しい三本 `check_product_triangle_ranktwo.py`, `check_product_bipure.py`, `check_product_relative_quotient.py` を実行し、全assert成功。新しい三角形型の全帰属、接葉層と11次元切片、相対Picard商の証明も独立読解した。Beauvilleの一次資料の該当命題を確認した。既存の成分・flag等の検算は以前の実行結果を保持し、今回の再検証とは区別する。
`check_product.py --certificates`, `check_product_casimir_components.py --certificates`, `check_product_elliptic.py --certificates`, `check_product_triangle_ranktwo.py --certificates`, `check_product_bipure.py --certificates` は小行列式の行・列を出力する。cube入力の元コードも同じ固定commitで `python /path/to/nc-birat-3folds/computations/check_jacobi.py` を実行する。入力原稿の証明と独立監査範囲は研究ノートを参照。
低階数支持、接ベクトル場への還元、有限étale被覆によるflagの尽性、四次元積のSNC・一般二重・支持・切片・成分認定を独立に論理点検した。証明と計算を形式証明器で検証したわけではない。文献上の新規性の全確認は未了。

組版はTeX Live（LuaLaTeX、LuaTeX-ja）、latexmk、BibTeXを用い、`latexmk papers/poisson-dp6.tex`。PDFとSyncTeXの出力は `build/`、生成物をGit追跡しない。v0.12の組版を実行したが、この環境ではformatと日本語パッケージが欠落し、本文の読み込み前に失敗。PDF・SyncTeX未生成。ラベル・参照・引用・環境とinputの静的整合を確認。VS Codeでは既存LaTeX Workshopレシピを使用する。

正本はこのrepoのmain。通常コミットで保存後、[research-hub](https://github.com/uedakazushi/research-hub)の当該項目を更新する。GitHub Actionsは追加・実行しない。
