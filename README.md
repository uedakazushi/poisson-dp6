# Poisson structures on degree-six del Pezzo varieties

2026-12-06 / v0.7（研究中、全分類は未完）

**再開：** [研究方針](00_research_plan.md) → [AGENTS.md](AGENTS.md) → [研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)。

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を分類する。現在はFl(3)の被約成分の尽性を優先し、四次元積P²×P²、三重積(P¹)³、曲面および切断・延長を同じ研究計画で扱う。

## Fl(3)で確定した五成分

| 被約成分 | 次元 | 一般Gaussian階数 | 幾何的表示 |
|---|---:|---:|---|
| R | 13 | 2 | Gr(2,8)のpencil錐 |
| B | 10 | 4 | 二つの平面のpencilの積 |
| P−, P+ | 8,8 | 6 | 各Segre P²×P⁵のアフィン錐、二次形式×pencil |
| A | 7 | 6 | 正則冪零元を含む二次元affine Lie代数作用の軌道閉包 |

五成分はそれぞれ一般点で滑らか。Gaussian階数四の支持概型はP²×P²に同型で、**階数四以下はR∪Bで尽くされる**。**零因子を持つ全非零Poisson構造はP±で尽くされる**。P±上のGaussian階数は二次形式の階数の二倍。

階数六では、支持の跡直交補空間Kが可換という追加条件の下でP±とAの三型に分類できる。非正則な大域ベクトル場に接する場合も全解が既知五成分に属する。**一般のKの可換性と階数八の不存在は未証明**であり、五成分の無条件尽性は主張しない。ここでGaussian階数は8×8反対称行列の階数で、三様体上の双ベクトルの点ごとの階数とは異なる。

## 他の確立した内容

- 三重積の固定滑らかな(1,1,1)曲面への全Poisson構造の一意延長。
- Fl(3)の滑らかな偏極切断への集合として一意な延長と、特殊な二重点ファイバー。
- P²×P²の双ベクトル空間84=10+64+10、incidenceへの一般制限核9、分離20次元既約成分、混合階数一の必要十分条件。
- 三重積8成分の全分類は [nc-birat-3foldsの既存原稿](https://github.com/uedakazushi/nc-birat-3folds/blob/main/monograph/classification_cube.tex)を明示的な入力とする。本repoでの全証明の独立監査は未了。

## 再現と確認状態

Python 3 + SymPyで、ルートから次のスクリプトを個別に実行する。

| コード | 検証内容 |
|---|---|
| `python computations/check_flag.py` | Gaussian/Jacobi次元、既存4成分の微分、延長式、torus固定ideal |
| `python computations/check_support.py` | 階数4支持の全9固定点と接空間・矩形射微分 |
| `python computations/check_affine.py` | 7次元成分の明示式、rank6、核、Jacobi微分21・軌道微分7 |
| `python computations/check_rank6_supports.py` | 可換核五型、局所化ideal等式、principal nilpotentの全軌道表示 |
| `python computations/check_tangent_symmetries.py` | 非正則接ベクトル場二型でのPfaffian ideal包含・二乗包含 |
| `python computations/check_divisorial.py` | adjugate恒等式、放物型の二次形式表示とGaussian恒等式 |

有限計算は厳密な有理数・記号計算で実行済み。主原稿の該当証明に仮定と適用範囲を記した。全概型の被約性、形式証明、文献上の新規性は未確認。

組版はTeX Live（LuaLaTeX、LuaTeX-ja）、latexmk、BibTeXを用い、`latexmk papers/poisson-dp6.tex`。PDFとSyncTeXの出力は `build/`、生成物をGit追跡しない。今回の環境ではformatと日本語パッケージが欠落し、組版は本文の読み込み前に失敗。PDF生成成功とは扱わない。VS Codeでは既存LaTeX Workshopレシピを使用する。

正本はこのrepoのmain。通常コミットで保存後、[research-hub](https://github.com/uedakazushi/research-hub)の当該項目を更新する。GitHub Actionsは追加・実行しない。
