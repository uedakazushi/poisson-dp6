# Poisson structures on degree-six del Pezzo varieties

2026-12-06 / v0.8（Fl(3)の被約成分分類を完了、全次数6模型の分類は研究中）

**再開：** [研究方針](00_research_plan.md) → [AGENTS.md](AGENTS.md) → [研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)。

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を分類する。**Fl(3)の被約台の五成分尽性と全Poisson概型の非被約性を証明した。** 主課題を四次元積P²×P²の全分類へ移し、三重積(P¹)³の既存8成分の独立監査を並行する。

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
| (P¹)³ | 既存原稿に8成分、次元13,10,10,10,9,9,9,9の分類。固定滑らかな(1,1,1)曲面への一意延長を本稿で証明 | [nc-birat-3foldsの指定原稿](https://github.com/uedakazushi/nc-birat-3folds/blob/main/monograph/classification_cube.tex)の全証明の独立監査 |
| Fl(3) | 五成分の尽性・非被約性、滑らかな偏極切断への一意延長と特殊二重点 | 成分交叉と冪零構造の詳細、特異切断 |
| P²×P² | 双ベクトル84=10+64+10、Jacobi値域80+80、incidence一般制限核9、分離20次元成分、混合階数一の判定 | 混合部分を含む全成分の分類 |

## 再現と確認状態

Python 3.12.16 + SymPy 1.14.0で、ルートから各スクリプトを実行する。外部計算データは不要。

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

厳密有限計算は実行済み。低階数支持、接ベクトル場への還元、有限étale被覆による尽性を独立に論理点検した。証明と計算を形式証明器で検証したわけではない。文献上の新規性の全確認は未了。

組版はTeX Live（LuaLaTeX、LuaTeX-ja）、latexmk、BibTeXを用い、`latexmk papers/poisson-dp6.tex`。PDFとSyncTeXの出力は `build/`、生成物をGit追跡しない。v0.8の組版を実行したが、この環境ではformatと日本語パッケージが欠落し、本文の読み込み前に失敗。PDF・SyncTeX未生成。参照・引用・環境の静的整合確認は成功している。VS Codeでは既存LaTeX Workshopレシピを使用する。

正本はこのrepoのmain。通常コミットで保存後、[research-hub](https://github.com/uedakazushi/research-hub)の当該項目を更新する。GitHub Actionsは追加・実行しない。
