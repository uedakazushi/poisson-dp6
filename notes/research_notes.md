# 現行研究ノート：次数6のPoisson分類

2026-12-06 / v0.4。必読の研究目標は [研究方針](../00_research_plan.md) を参照。本文に証明のある命題は [主原稿](../papers/poisson-dp6.tex) の節番号で参照し、ここに全文を重複しない。

## 基本的な変数の配置

- \(Q=(\mathbb P^1)^3\)、\(L=\mathcal O_Q(1,1,1)\)。\(H^0(L)=8\)、\(H^0(\wedge^2T_Q)=27\)。
- \(X=\mathbb P^2\times(\mathbb P^2)^\vee\)、\(M=\mathcal O_X(1,1)\)。\(H^0(\wedge^2T_X)=10\oplus64\oplus10\)（第一因子の三次形式、\(\mathfrak{sl}_3\otimes\mathfrak{sl}_3\)、第二因子の三次形式）。\(H^0(\wedge^2T_X(-M))=\mathbb C^3\otimes\mathbb C^3\) は9次元。
- \(F=\operatorname{Fl}(3)=\{\sum x_i y_i=0\}\subset X\)、\(\dim F=3\)、\(H=M|_F\)、\(H^3=6\)。\(S=F\cap H'\) は滑らかな場合次数6のdel Pezzo曲面。\(Q\) の滑らかな \(L\)-因子も同じ同型類のS。

## 既存の三重積8成分（本研究で再証明未了）

[nc-birat-3folds/classification_cube.tex](https://github.com/uedakazushi/nc-birat-3folds/blob/main/monograph/classification_cube.tex) の \(\mathcal R\)（13次元）、\(\mathcal L_i\)（各10次元）、\(\mathcal T\)（9次元）、\(\mathcal S_{ij}\)（各9次元）。pencil族 \(\mathcal R\) の射影化はGr(2,8)。一般成分の接空間による一般点の被約性の検査は既存原稿にあり、全スキームが被約とは書いていない。新規性未確認。

## 二つの「制限」を混同しない

1. 任意の周囲の双ベクトル \(\wedge^2T_X\) を \(\wedge^2T_X|_D\) の断面に制限する写像。
2. \(D\) をPoisson部分多様体とする \(\pi\) が接方向に誘導する \(\wedge^2T_D\) の断面。

(1) の核が9次元あることから、(2) のPoisson延長が複数あるとは言えない。Poisson接性は \(\pi^\sharp(N_D^*)=0\) という追加の線型条件である。

三重積の滑らかなL因子については(1)が単射であり、pencil族を用いて(2)の全Poisson構造を実現する。主原稿 §2。

## 明示的な旗多様体Poisson族

\(x=[x_0:x_1:x_2]\)、\(y=[y_0:y_1:y_2]\) を双対座標とする。\(h_0\) は \(x_0\partial_{x_0}-x_2\partial_{x_2}-y_0\partial_{y_0}+y_2\partial_{y_2}\)、\(h_1\) は \(x_1\partial_{x_1}-x_2\partial_{x_2}-y_1\partial_{y_1}+y_2\partial_{y_2}\)。これらは可換でincidence式を保つので \(h_0\wedge h_1\) が \(F\) にPoisson構造を与える。これはr-matrix型の基本的な例であり、全分類でも新規性の主張でもない。

## 確立した成分と旗多様体の切断

四次元積の分離20次元族は一般点で滑らかな既約成分（滑らかな偏極三次曲線の無限小自己同型消滅による）。混合階数1は両純粋項の保存ベクトル場で必要十分判定。旗多様体では h0(∧²T)=28、h0(∧³T)=27、h0(∧²T(-H))=1。固定滑らかな超平面切断への双ベクトル延長は一次元アフィン直線、Poisson延長は集合として一意。旗多様体のGaussian写像 ∧²H0(H)→H0(Ω¹(2H)) が同型、Jacobi二次式27本が線型独立、13次元pencil錐が一般点で滑らかな既約成分であることを証明。整数係数・有理数の階数計算28,27,15を実行し、15次小行列式 mod101=35を確認。固定滑らかなSへのPoisson延長は集合として常に一意、トーラス不変反標準断面の一次元空間上だけファイバーが二重点、他は被約一点（主原稿 §4）。 次は27本の二次式の最小素分解・pencil以外の幾何的族の構成と混合階数1の保存三次形式の全型。

## Plücker還元と新しい成分

旗多様体ではJacobi条件を L(η∧η)=0、L:∧⁴W→H0(2H)（全射、核43次元）と記述した。階数4は支持四次元空間Eの線型射影の像が高々2次元であることと同値。二つのP²のpencilの積から E=U⊗V を構成し、10次元の第二既約成分が一般点で滑らかであることを証明（階数4、接空間次元10）。13次元pencil成分と異なる。 証明は主原稿 §4（prop:plucker, thm:rectangle）。計算コード `computations/check_flag.py` に全入力を含めた。行列階数と小行列式を実際に再計算済み。全階数4支持の分類は未完であり、P(ker L)∩Gr(4,W) の幾何学的成分の理解が次の核心。階数6・8の存在は未決定。

## 計算計画・障害

**P2×P2 のJacobi：** 次元84のうち最初と最後の10変数は各因子の三次形式。混合64変数を \(8\times8\) 行列と考え、rank strataで初めに方程式を絞る。三つの種類のSchouten成分を別々に抽出し、GL3×GL3作用で正規化する。既約性は一般点のJacobi rankだけでは証明できない。正規形族の閉包、同次座標での包含、最小素イデアルを別途示す。

**Fl(3) のJacobi：** \(0\to T_F\to T_X|_F\to M|_F\to0\) から得た断面次元とGaussian同型を使用する。単に \(\wedge^2\mathfrak{sl}_3\) の像が全てと仮定しない。既存の旗多様体Poissonの文献は特別な構成族を扱う場合があるため、全Poisson分類との区別が必要。

**先行性の未確認点：** Pymの総説、Lu–Mouquin、Kuznetsov–Prokhorovの指定箇所を調査の入口とした。全成分分類の一次文献の網羅調査はまだ行っていない。他研究の未公表定理を利用するときは原稿名・具体箇所・仮定を都度指定する。
