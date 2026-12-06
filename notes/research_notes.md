# 現行研究ノート：次数6のPoisson分類

2026-12-06 / v0.7。必読の研究目標は [研究方針](../00_research_plan.md) を参照。本文に証明のある命題は [主原稿](../papers/poisson-dp6.tex) の節番号で参照し、ここに全文を重複しない。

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

四次元積の分離20次元族は一般点で滑らかな既約成分（滑らかな偏極三次曲線の無限小自己同型消滅による）。混合階数1は両純粋項の保存ベクトル場で必要十分判定。旗多様体では h0(∧²T)=28、h0(∧³T)=27、h0(∧²T(-H))=1。固定滑らかな超平面切断への双ベクトル延長は一次元アフィン直線、Poisson延長は集合として一意。旗多様体のGaussian写像 ∧²H0(H)→H0(Ω¹(2H)) が同型、Jacobi二次式27本が線型独立、13次元pencil錐が一般点で滑らかな既約成分であることを証明。整数係数・有理数の階数計算28,27,15を実行し、15次小行列式 mod101=35を確認。固定滑らかなSへのPoisson延長は集合として常に一意、トーラス不変反標準断面の一次元空間上だけファイバーが二重点、他は被約一点（主原稿 §4）。 次は新たな五成分の無条件尽性と、四次元積の混合階数1の保存三次形式の全型。

## Plücker還元と新しい成分

旗多様体ではJacobi条件を L(η∧η)=0、L:∧⁴W→H0(2H)（全射、核43次元）と記述した。階数4は支持四次元空間Eの線型射影の像が高々2次元であることと同値。二つのP²のpencilの積から E=U⊗V を構成し、10次元の第二既約成分が一般点で滑らかであることを証明（階数4、接空間次元10）。13次元pencil成分と異なる。 証明は主原稿 §4（prop:plucker, thm:rectangle）。計算コード `computations/check_flag.py` に全入力を含めた。行列階数と小行列式を実際に再計算済み。全階数4支持の分類は thm:flag-support-four で解決。階数6には二つの放物型と七次元affine型が存在する。階数8の存在は未決定。

## 放物型成分と固定部分

Fl(3)で階数6の二つの8次元放物型成分を確定。3次元線型Poisson族をPGL3で動かし、Jacobi微分階数20と作用族微分階数8（有理数計算）で一般点の滑らかさ・成分性を証明。支持が平面型・直線型の極大放物部分代数なので相異なり、双対性が交換する。トーラス固定概型は三つの2次元線型空間の被約和、共通直線を持ち、Gaussian階数は高々4。全体の階数8の有無は未決定。 証明は主原稿 thm:parabolic, prop:torusfixed。計算入力は `computations/check_flag.py`。階数6の支持写像の閉軌道により2成分の区別ができる。トーラス固定部分だけでは全成分数は決定できない（極限でGaussian階数が落ちる）。

## 階数4支持の尽性

Fl(3)の階数4支持概型 Y=Gr(4,W)∩P(ker L) は滑らかであり、矩形族 Gr(2,3)×Gr(2,3)→Y は同型。トーラス固定9点（零重み交叉次元0,1,2で0,6,3個）を完全列挙、全接空間次元4、矩形射微分階数4を有理数で確認し、射影固定点存在・正則性・有限étale次数1で尽性と概型同型を証明。Gaussian階数4以下はpencilと二重pencil成分で集合として完全分類。 証明と九点の表は本文 thm:flag-support-four、再現は `python computations/check_support.py`。可換核の階数6は別節の三型で分類済み。次は無条件の階数6・8を扱う。固定点存在を適用する際、階数6以上の開集合は射影的でないことに注意し、支持の射影的コンパクト化を利用する。

## 計算計画・障害

**P2×P2 のJacobi：** 次元84のうち最初と最後の10変数は各因子の三次形式。混合64変数を \(8\times8\) 行列と考え、rank strataで初めに方程式を絞る。三つの種類のSchouten成分を別々に抽出し、GL3×GL3作用で正規化する。既約性は一般点のJacobi rankだけでは証明できない。正規形族の閉包、同次座標での包含、最小素イデアルを別途示す。

**Fl(3) のJacobi：** \(0\to T_F\to T_X|_F\to M|_F\to0\) から得た断面次元とGaussian同型を使用する。単に \(\wedge^2\mathfrak{sl}_3\) の像が全てと仮定しない。既存の旗多様体Poissonの文献は特別な構成族を扱う場合があるため、全Poisson分類との区別が必要。

**先行性の未確認点：** Pymの総説、Lu–Mouquin、Kuznetsov–Prokhorovの指定箇所を調査の入口とした。全成分分類の一次文献の網羅調査はまだ行っていない。他研究の未公表定理を利用するときは原稿名・具体箇所・仮定を都度指定する。

## 高階数の確定内容と無条件尽性の障害

**正則冪零affine成分。** A=diag(1,0,−1), N=E01+E12 として [A,N]=N。
η_A=3e0∧e4+3e0∧e7+3e1∧e7+e2∧e6−e5∧e6 は2X_A∧X_Nに対応する。
Gaussian rank6、K=(imη)^⊥=〈N,N²〉、Jacobi微分21・軌道微分7。
軌道閉包が7次元既約成分である証明は本文 thm:flag-affine。
N²≠0なので全元が二乗零の放物型核と異なる。

**可換核の分類。** sl3の可換2planeは、正則元の中心化代数三型（Cartan、重固有値2-Jordan、正則冪零）と二つの冪零根基の計五型。
最初の二型ではPf6がJacobi idealに属するためrank6無し。
冪零根基は非退化二次形式の6dim開集合、正則冪零核はA²×Gmの3dim開集合で、後者を正規化群が推移的に動かす。
全ての入力・局所化ideal等式は `check_rank6_supports.py`、証明は prop:flag-abelian-kernel。
一般のKの可換性をこの有限型検査から推測してはならない。

**接ベクトル場による分類。** 非正則Aはスカラー倍・共役を除いてdiag(1,1,−2)又はE01。
i_Xω=0の線型空間は各12dim。両方でPf8∈I。
半単純型では26個のPf6がI、最小冪零型では24個がI、さらに2個の二乗がI。
残る支持座標からK可換が従い、全解は五成分に属する。
二乗包含を使う箇所は閉点の主張で、概型の根基性ではない。
本文 prop:flag-nonregular-tangent と `check_tangent_symmetries.py`。

**零因子の全分類。** 零因子を持つ非零ωはq(y)ξ_x又はq(x)ξ_yで尽くされる。
P±は各Segre P²×P⁵の錐、Gaussian rank=2rank(q)、P+∩P−={0}。
証明は thm:flag-divisorial。Ω1_F(2,1)のFrobeniusがx^t adj(B)xであること、
sym adjB=0⇒rank B≤1が核心。ただし6式のidealはrank≤1の被約idealと同一ではない。

## 葉層の構造定理による次の還元

零因子を持たない非零Poisson構造の飽和葉層TcalFはrank2、detTcalF=O。
接触列のkernelは二つの射影の垂直接束 O(2,−1)⊕O(−1,2)。
H=O(1,1)に関する正傾斜のlineがTFに入る場合はこの二つだけ。
それを葉層が含むと平面の葉層のpullbackになり、normal O(2,2)に反する。
よって半安定である。傾斜零line O(a,−a)のa≠0も飽和すると垂直接束となるため、
strictly semistableの場合は大域ベクトル場が接する。
正則行列のベクトル場は有限零点を持ち、Koszul列とH1O=0からπ=X_A∧X_B。
primitive性と反射性でTcalF≅O²、括弧が定数係数線型結合なので二次元Lie代数作用型となる。
非正則行列は本文の有限計算で処理済み。これらの構造証明の本文への統合と独立点検を次に行う。

LPT2013 Theorem1.1はPicard数を仮定せず、半安定KcalF=0を
stable rationally connected、strictly semistable、零因子のない閉有理1形式の三分岐に分ける。
Lemma2.5（H0Ω1=0）で最後の分岐は同じnormal bundleを保ったlogarithmic形式の極限となる。
極因子の総類(2,2)と非零residueの関係から、型は(1,1)+(1,1)、(1,0)+(0,1)+(1,1)、
又は2(1,0)+2(0,1)。前二つはpencil、最後は二重pencilである。

**残る注意はstable rational first integralの可約特殊ファイバー。**
LPT Theorem1.2では可約ファイバーの余剰成分数がρ−1=1以下だが、二成分のファイバー一つは残る。
Theorem3.3のwhole multiple fibreが高々二つという主張だけでは、その部分的重複によるdfの零因子を除けない。
Picard数1を仮定したProp3.5をFl(3)へ無条件に適用しない。
普通のpencilHの場合はRに入るが、全rational first integralのpencil次数をまだ制御していない。
二つの射影の一般P1ファイバーではfoliation tangencyが無く、接触との係数はそれぞれ平面三次式になる。
第一積分の各P1への制限の全ramificationは特殊ファイバー由来なので、固定分岐値のcover/Riccatiとして調べる余地がある。

## 実行・文献上の制約

今回、階数4の既存証明を独立に論理点検しコードを再実行した。新しいaffine、可換核、非正則接性、零因子の記号・有理数検算を実行した。
LuaLaTeXはformatとLuaTeX-jaの欠落で本文読込前に失敗。PDF・SyncTeX未生成、原稿由来の組版エラー有無は未確認。
LPT2013（arXiv:1112.3871v3）Theorem1.1/Lemma2.5/§9、BFM2023（arXiv:2209.06487v2）TheoremA/B/§6を一次確認。
全分類の既知性・新規性は未確定。古い会話や探索pickle群は再開に必要ない。
