# Poisson structures on degree-six del Pezzo varieties

2026-12-06 / v0.9（P²×P²の十二成分と一般二重構造、全分類は研究中）

**再開：** [研究方針](00_research_plan.md) → [AGENTS.md](AGENTS.md) → [研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)。

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を分類する。**Fl(3)の被約台の五成分尽性と全Poisson概型の非被約性を証明した。** 四次元積P²×P²では少なくとも十二成分を確定し、SNC部分の尽性と二つの一般二重構造を証明した。三重積(P¹)³の既存八成分分類は指定版の独立監査と証明書再現を終えた。全分類の主課題は四次元積の残る成分の尽性である。

## P²×P²：少なくとも十二の既約成分

| 族 | 個数 | アフィン次元 | 一般混合階数 | 一般点の概型構造 |
|---|---:|---:|---:|---|
| 分離S |1|20|0|滑らか |
| C×C, C×T, T×C |3|17|1|滑らか |
| T×T |1|18|2|滑らか |
| 可換放射型N_x,N_y |2|22|2|**横断二重点** |
| 共鳴λ=2、因子交換 |2|20|3|滑らか |
| 共鳴λ=−1、因子交換 |2|16|3|滑らか |
| モノポール構成を含むM |1|19|8|滑らか |

Cは滑らかな二次曲線と割線、Tは三角形。Sと最初の四つの混合成分が**SNC log symplectic軌跡の閉包を尽くす**。十二成分全体の尽性は未証明。混合階数はsl3⊗sl3の8×8係数行列の階数で、多様体上の点ごとの階数と異なる。Nと共鳴型の点ごとの一般階数は二、残る六成分では四。

N_x,N_yの一般点では、全Poisson概型の完備局所環が `C[[t1,…,t22,z]]/(z²)` となる。普遍的な横断一次変形と非零二次障害の両方を用いて証明した。Casimir点では接空間29、全二次障害は消えるが、内在的三次障害は非零。固定双一次因子上で零となる全構造は `adj(N)∈C Q` という八二次式で概型として記述する。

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
| P²×P² | 十二成分、SNC部分の尽性、二つの一般二重成分、双一次零因子の切片、Casimirの三次障害 | 十二成分の尽性、非SNC・重複退化因子と一般階数二の残る構造 |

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
| `python computations/check_cube_certificates.py /path/to/nc-birat-3folds` | HEAD=6887c8af698515785ae5da06bbb70f0abe75879bを確認し、印刷8小行列式を再現 |


既存八スクリプトは実行済みで変更していない。新しい六本を本版で実行し、全assert成功。
`check_product.py --certificates` は小行列式の行・列を出力する。cube入力の元コードも同じ固定commitで `python /path/to/nc-birat-3folds/computations/check_jacobi.py` を実行する。入力原稿の証明と独立監査範囲は研究ノートを参照。
低階数支持、接ベクトル場への還元、有限étale被覆によるflagの尽性、四次元積のSNC・一般二重・支持・切片・成分認定を独立に論理点検した。証明と計算を形式証明器で検証したわけではない。文献上の新規性の全確認は未了。

組版はTeX Live（LuaLaTeX、LuaTeX-ja）、latexmk、BibTeXを用い、`latexmk papers/poisson-dp6.tex`。PDFとSyncTeXの出力は `build/`、生成物をGit追跡しない。v0.9の組版を実行したが、この環境ではformatと日本語パッケージが欠落し、本文の読み込み前に失敗。PDF・SyncTeX未生成。79ラベル・80参照・9引用キー、49証明環境とinputの静的整合確認は成功している。VS Codeでは既存LaTeX Workshopレシピを使用する。

正本はこのrepoのmain。通常コミットで保存後、[research-hub](https://github.com/uedakazushi/research-hub)の当該項目を更新する。GitHub Actionsは追加・実行しない。
