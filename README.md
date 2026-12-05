# Poisson structures on degree-six del Pezzo varieties

2026-12-06 / v0.6（研究中）

**入口：** [研究方針](00_research_plan.md) → [研究ノート](notes/research_notes.md) → [日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)。

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型・既約成分・超平面切断への制限と延長を分類する。対象は次数6曲面、\((\mathbb P^1)^3\)、\(\mathrm{Fl}(3)\)、\(\mathbb P^2\times\mathbb P^2\)。Fujita分類の滑らかな非錐型を対象にし、特異・錐型への拡張は別問題。

**初期の確実な成果：** \((\mathbb P^1)^3\) 上の固定した滑らかな \((1,1,1)\) 因子に対する全Poisson構造の明示的な一意延長を直接証明。\(\mathbb P^2\times\mathbb P^2\) の双ベクトル空間の84次元分解、incidence超平面への双ベクトル制限の9次元核、旗多様体の非零Poisson族も直接証明。詳細は主原稿。

**既存研究（独立再証明未了）：** [nc-birat-3folds](https://github.com/uedakazushi/nc-birat-3folds) の [classification_cube.tex](https://github.com/uedakazushi/nc-birat-3folds/blob/main/monograph/classification_cube.tex) は \((\mathbb P^1)^3\) のPoisson概型の被約台の8成分分類と一般点の被約性を記載。ここでは同分類を「既存原稿に証明あり」と扱い、本リポジトリでの全証明の検証済み主張とはしない。新規性・先行性も未確定。

**現在の追加成果：** 四次元積の分離20次元族は一般点で滑らかな既約成分（滑らかな偏極三次曲線の無限小自己同型消滅による）。混合階数1は両純粋項の保存ベクトル場で必要十分判定。旗多様体では h0(∧²T)=28、h0(∧³T)=27、h0(∧²T(-H))=1。固定滑らかな超平面切断への双ベクトル延長は一次元アフィン直線、Poisson延長は集合として常に一意。旗多様体のGaussian写像 ∧²H0(H)→H0(Ω¹(2H)) が同型、Jacobi二次式27本が線型独立、13次元pencil錐が一般点で滑らかな既約成分であることを証明。整数係数・有理数の階数計算28,27,15を実行し、15次小行列式 mod101=35を確認。固定滑らかなSへのPoisson延長は集合として常に一意、トーラス不変反標準断面の一次元空間上だけファイバーが二重点、他は被約一点（主原稿 §4）。

**旗多様体の第二成分：** 旗多様体ではJacobi条件を L(η∧η)=0、L:∧⁴W→H0(2H)（全射、核43次元）と記述した。階数4は支持四次元空間Eの線型射影の像が高々2次元であることと同値。二つのP²のpencilの積から E=U⊗V を構成し、10次元の第二既約成分が一般点で滑らかであることを証明（階数4、接空間次元10）。13次元pencil成分と異なる。

**旗多様体の階数6成分：** Fl(3)で階数6の二つの8次元放物型成分を確定。3次元線型Poisson族をPGL3で動かし、Jacobi微分階数20と作用族微分階数8（有理数計算）で一般点の滑らかさ・成分性を証明。支持が平面型・直線型の極大放物部分代数なので相異なり、双対性が交換する。トーラス固定概型は三つの2次元線型空間の被約和、共通直線を持ち、Gaussian階数は高々4。全体の階数8の有無は未決定。

**階数4支持の完全分類：** Fl(3)の階数4支持概型 Y=Gr(4,W)∩P(ker L) は滑らかであり、矩形族 Gr(2,3)×Gr(2,3)→Y は同型。トーラス固定9点（零重み交叉次元0,1,2で0,6,3個）を完全列挙、全接空間次元4、矩形射微分階数4を有理数で確認し、射影固定点存在・正則性・有限étale次数1で尽性と概型同型を証明。Gaussian階数4以下はpencilと二重pencil成分で集合として完全分類。

**最優先の未解決問題：** \(\mathbb P^2\times\mathbb P^2\) と \(\mathrm{Fl}(3)\) の全Poisson概型の既約成分・境界・非被約性の分類。既存分類と同じ固定複素多様体上の概型を先に分類し、自己同型群商は別に扱う。

## 組版・確認

TeX Live（LuaLaTeX, LuaTeX-ja, latexmk）、BibTeXを用いる。リポジトリ直下で `latexmk papers/poisson-dp6.tex`。PDFとSyncTeXは `build/` に出力し、Git追跡しない。VS CodeではLaTeX Workshop推奨のレシピを用いる。GitHub Actionsは追加・実行しない。

有限検算：Python 3 + SymPyで `python computations/check_flag.py`。Gaussian rank 28、pencil Jacobi rank 15、小行列式 mod 101 = 35、Jacobi quadratic rank 27を再確認。新成分のJacobi rank 18、小行列式 mod 101 = 88、Plücker map rank 27、延長式の記号恒等式も確認済み。放物型2点のJacobi rank 20、作用族 rank 8、小行列式 mod101=(52,14),(66,84)、トーラス固定イデアルも確認済み。追加検算 `python computations/check_support.py` は実行済み（固定点9、全接空間次元4、全矩形射微分階数4）。LuaLaTeX組版・独立査読は未実施。

研究正本はこのリポジトリの `main`。進展時には本研究の方針・ノート・本文を先に更新し、次に [research-hub](https://github.com/uedakazushi/research-hub) の研究一覧を更新する。