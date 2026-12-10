# 四次元積：三直線・非被約pureの境界入力

2026-12-10 / v0.67。三角形型の全帰属と再利用する正常形・変形を整理し、未完の共点・三重直線型の入力を区別する。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

<a id="triangle-next"></a>

## 三角形pureの全帰属と最後の五正常形

[三角形型の統括定理](../papers/sections/product_triangle_exhaustiveness.tex) `thm:product-triangle-pure-exhaustive` により、一方のpureが三角形なら全Poisson閉点が認定済み成分へ帰属する。他方pure、境界のPoisson性、一般Poisson階数に追加仮定はない。十分な証明は原稿に置き、ここには再利用する還元と障害だけを残す。

Poisson境界、正則冪零束、三二次元平方零束、両端非零の一次元束、零端点で非零な隣接係数の順に処理すると、最終入力は

\[
 A=ab,\qquad P=E_{02},\qquad R=L=0,\qquad K\ne0,
\]

\[
 U=aA_0+P+a^2K,\qquad V=bH+Q+aS+abK
\]

となる。三束は全元が平方零である。全Poisson条件は[十行列・八三次式](../papers/sections/product_triangle_pure_reduction.tex)を保つ。Hの全grading、Qの冪零中心化条件を先に解いた表示は41係数を持つが、これは制約前の係数数であり、解空間の次元ではない。

[跡直交性](../papers/sections/product_triangle_squarezero_endpoint_proportional.tex) `lem:product-triangle-squarezero-opposite-trace` によってtr(PK)=0となる。非零平方零行列は階数一なので、これはPK=0またはKP=0を意味する。[五正常形の補題](../papers/sections/product_triangle_zeroend_proportional.tex) `lem:product-triangle-zeroend-five-pairs` は実target共役だけで次を尽くす。

| K | 全係数の帰結・有用な障害 |
|---|---|
| E10 | T2=T6の全18係数線型系は階数12。二つのF11係数を使うとT0のd²係数が2となり矛盾 |
| E21 | 同じ階数12の消去後、T0のc²d係数が−2となり矛盾 |
| κE02、κ≠0 | Q=S=B=0。P,Kを固定する共役でA0=2diag(2/3,−1/3,−1/3)、Hは下記全族 |
| E01 | A0,H,Bの全26係数線型系は階数17。定数係数の四恒等式でB=0、別の四恒等式でQ=S=0 |
| E12 | 同じ全26係数系は階数18。B=d(αc+βd+γcd+δd²)、αδ−βγ=−1が必要 |

比例型の全補完は

\[
 H=\begin{pmatrix}h+1&0&0\\0&-2h-1&z\\0&0&h\end{pmatrix},\qquad
 \kappa\ne0,\quad h,z\in\mathbb C
\]

で、全パラメーターでPoissonとなる。独立共通核型では第二pureの斉次化が

\[
 y_2(\alpha y_0y_1+\beta y_0y_2+\gamma y_1y_2+\delta y_2^2)
\]

となる。括弧内のHessian行列式は2α。α≠0なら滑らかな二次曲線＋割線、α=0ならβγ=1なので二重直線＋別線となり、既証尽性へ帰着する。この表示を満たす全パラメーターがPoissonであるとは主張しない。

証明は[比例型](../papers/sections/product_triangle_zeroend_proportional.tex)、[非可換型](../papers/sections/product_triangle_zeroend_noncommuting.tex)、[独立可換型](../papers/sections/product_triangle_zeroend_commuting.tex)を参照する。全線型系は定数pivotで解き、共鳴値による除算を避ける。負転置をPoisson系の対称性と仮定しない。二つの非可換型を排除した後で初めてPK=KP=0を結論できる。

### 帰属した三二次元束と両端非零一次元束

[三二次元束の配置](../papers/sections/product_triangle_squarezero_configurations.tex)は、同型三束の像・核の従属と、像型・核型の混在を全て排除する。混在の双対型は負転置を全Poisson系の対称性とせず、実target変換後の条件 `B_c=−d+ph, B_d=3c` の混合微分矛盾から排除する。

| 残る配置 | 全補完と帰属の入口 |
|---|---|
| 三つの独立な共通像 | [全補完](../papers/sections/product_triangle_squarezero_image.tex)。kp=ell q=−rs、u=qr/p、v=ps/q、B=(1+u−v)cd。実target対角変換diag(1,p/q,q/s)と循環置換でK_veeへ全係数同定。B=0も含む |
| 三つの独立な共通核 | [全補完](../papers/sections/product_triangle_squarezero_kernel.tex)。同じ積条件とu,vでB=cd。実target対角変換diag(1,q/p,s/q)と循環置換でK_sへ同定 |
| 一次元束P=pF,R=rF、pr≠0 | [全帰属](../papers/sections/product_triangle_squarezero_line.tex)。全十B係数と二次元商の反対gradingから、rank2または別のPoisson境界が必ず現れる |

二つのCasimir成分は因子交換でそれぞれ保たれる（`cor:product-casimir-exchange`）。一般不変量が一致したという診断だけで帰属を結論したものではない。証明は原稿へ置き、ここでは再利用するパラメーターと入口だけを保持する。

### 帰属済みの正則境界と再利用する実変形

| 正則元を含む境界束 | 全帰属の理由・証明 |
|---|---|
| 一次元正則型 | 順序付き係数の積pr=0から、実頂点置換後にK=L=0。[証明](../papers/sections/product_triangle_regular_line.tex) |
| 二次元の鎖型 `〈E01,E12〉` | 全零・共鳴値を保持して別のPoisson境界を強制。[証明](../papers/sections/product_triangle_regular_triangular.tex) |
| 二次元の可換正則型 `〈N,N²〉` | Poisson境界、または第二pureが滑らかな二次曲線＋直線。[証明](../papers/sections/product_triangle_regular_triangular.tex) |
| 二次元の非三角化型 `〈N,J〉` | 全正常形は下記の一パラメーター族と二点。実Poisson pencilにより全帰属。[証明](../papers/sections/product_triangle_regular_nontriangular.tex) |

N=E01+E12、J=E10−E21、D=diag(1,0,−1)とする。非三角化型の三角形族π_zは

\[
\begin{gathered}
 A_0=\operatorname{diag}(z-1,1-z,0),\quad H=(z-1)D,\quad
 P=N,\ R=J,\ Q=(z-2)E_{02},\ L=-zE_{20},\\
 S=z(2-z)E_{12},\quad K=z(2-z)E_{10},\quad B=cd
\end{gathered}
\]

である。六係数を(ab,ac,ad,bc,bd,cd)の順に書くと

\[
 \delta_z=(1,0,-1,z,az+c,z),\qquad
 \Pi_{z,\varepsilon}=\pi_z+\varepsilon\delta_z
\]

は全z,εで実際にPoissonであり、ε≠0では第一pure `x0(x1x2+εx0²)` が滑らかな二次曲線＋割線となる。既知成分の有限和の閉性でε=0も帰属する。z=0,2を除算で除かない。全84基底でδ_zの非零係数は `{0:1,29:−1,36:z,39:1,53:z,74:z}`。点の接方向だけを実変形の代用にしない。

K=L=0の全アフィン切片で得た交差対RS=SR=0を全系へ流用しない。平方零の還元段階で最初に使う積零条件は六つの隣接対であり、非隣接対の性質には別の証明が必要である。全系では `[S,A0]−S` に `[Q,K]`、`[H,R]−R` に `[L,P]` が加わる。

### 完了した全アフィン切片と再利用できる帰属

K=L=0では `U=aA0+P+bR, V=bH+Q+aS` であり、P,Q=0も全Bも保持して全帰属した。十分な証明は[交差対の構造](../papers/sections/product_triangle_cross_nilpotents.tex)、[全係数の正常形](../papers/sections/product_triangle_commuting_cross.tex)、[帰属と成分](../papers/sections/product_triangle_cross_membership.tex)を参照する。

R,Sがともに非零なら、正則冪零と非可換対は存在せず、`R²=S²=RS=SR=0` となる。正則型の排除では全Bを線型に解いた後の係数 `−3k²` を用い、非可換な最小対では方程式の線型結合が定数2となる。いずれも全P,Qに依存しない部分系からの結論である。

| 交差対 | 全係数解と帰属 |
|---|---|
| 独立共通核 | 第二pureは `B=3(h−1)cd+e c³, 3(h−1)e=1`。滑らかな二次曲線＋直線なので全帰属 |
| 独立共通像 | B=0。一般のP=Q=0族はZ_x^(△,4)。x=−2/3の動径型は全rank2。x=−1/3の二例外軸は下記pencilで二次曲線型へ帰属 |
| 比例最小 | B=0。一般のP=Q=0族はZ_x^(△,3)。x=w=0の動径型は全rank2。x=±2/3の二例外軸は同じ新成分Z_x^(△,5) |

共通像の例外軸は

\[
 \pi_t=(ab, tcd-bc^2, ad+td^2-bcd, -bc+td-acd, -ad^2, 0)
\]

であり、全t,εの実Poisson pencil

\[
 \pi_{t,\varepsilon}=\pi_t+\varepsilon(-t,0,-c,c^2,cd,0)
\]

を持つ。εt≠0で第一pure `ab−εt` は滑らかな二次曲線＋直線となる。既知成分の有限和の閉性から全t,εを含めて帰属する。一点の接空間や二次持上げだけを実変形の代用にしない。

新成分Z_x^(△,5)は

\[
 \zeta_5=(ab,ac-bc^2-d,-bcd,-c(ac+b-d),-d(ac+2b-d),0)
\]

の群・尺度軌道閉包であり、因子交換がZ_y^(△,5)を与える。両者は16次元、mixed5・rank4、一般点滑らか。全Jacobi・群・群尺度のQQ階数は68/15/16である。既存の16次元mixed5成分P^△、Q^△、D^△は一般に両pureが非零なので、新しい交換対と異なる。成分認定と文献上の新規性の確認は区別する。

<a id="doubleline-minimal-boundary"></a>

## 全帰属した二重直線型と定数最小境界E10

**一方のpureが二重直線＋別線となる全Poisson閉点は帰属済み。** [総括](../papers/sections/product_doubleline_exhaustiveness.tex)の `thm:product-doubleline-pure-exhaustive` は、正則冪零境界の開閉切片と非正則五入力の全補完を合わせる。最高次K,L・他方のpure・単純境界のPoisson性に追加仮定はない。

全表示は `U=N+bM+aD+a²K+abL`、`V=C+bH+aP+abK+b²L`。D,C,H,P,K,Lの全48係数とB(c,d)の全10係数を保持する。全十行列・八純粋式は[非零境界の全方程式](../papers/sections/product_doubleline_nonzero_boundary.tex)の `prop:product-doubleline-nonzero-full-equations`。最高次束の全元は冪零だが、零境界固有の相互積零性は流用しない。source剪断b′=b+taはN,Mを固定し、`C′=C+tN, D′=D−tM, H′=H+tM, P′=P+t(D−H)−t²M, K′=K−tL` と変換する。

定数境界N=E10=∂c、M=0では、許されたtargetアフィン変換によってCは次の三型に尽くされる。零・共鳴値を含む証明は `lem:product-doubleline-constant-C-normal-forms`。

| Cの型 | 全閉点の帰属を与える正本 | 要点 |
|---|---|---|
| `(c,σd)` | [半単純全帰属](../papers/sections/product_doubleline_constant_semisimple_remainder.tex)、`thm:product-doubleline-constant-semisimple-exhaustive` | 19変数切片、非零u/v/F3枝、w/t/j/q枝、最後のS1/A/B被覆と全例外値 |
| `(c,1)` | [平行移動全帰属](../papers/sections/product_doubleline_constant_translation.tex)、`thm:product-doubleline-constant-translation-exhaustive` | 全58係数から閉点冪消去、k≠0排除、W/T/Rと小残余模型の全枝 |
| `(c+d,d)` | [Jordan全帰属](../papers/sections/product_doubleline_minimal_constant_exceptional.tex)、`thm:product-doubleline-constant-jordan-exhaustive` | 全58係数からr=0を含む全場合分け |

### 半単純型の有限模型と再利用できる特殊化

正本は[全係数切片](../papers/sections/product_doubleline_minimal_constant.tex)と上記の半単純全帰属。u,v,F3非零の全枝は既帰属なので残部を `u=v=F3=0` とする。このとき `B=F0+F1d+F2d²−c(t+wd)`。w≠0は二次曲線型または片側アフィン三角形へ、w=0,t≠0は独立・正則境界と次のZ族へ帰属する。

Z_(j,σ)=(a,1,a,c,σd+jb−a(j+σ)c,−c)は全値でC_concに属する。実pencilは

\[
 Z_{j,\sigma,\varepsilon}
 =(a+\varepsilon a^2,1,a,c+\varepsilon(ac+d),
 \sigma d+jb-a(j+\sigma)c+\varepsilon(1-j)ad,-c).
\]

ε≠0で因子交換・尺度により既存の共通核族へ入り、閉性で全j,σを含む。j≠0の残部はC_x^trへの実pencil、q≠0の残部はΨへの実pencilで帰属する。

最後のq=j=0ではL=0。D=p+rd、H=h+kd、α=(σ−1)r−k、T=−p−h+αd、K=A+zd、F=F0+F1d+F2d²、G=(σ+1)F0+(F1+σh)d+αd²、`A=((σ+1)F0r+p(p+h))/3` と置く。全式は

\[
\begin{aligned}
 rG-DT+\sigma dK'-3K&=0, & GK'-KT&=0,\\
 GF'-(T+G')F+(D-H)G-\sigma dK&=0, &
 (\sigma-1)F_2-(\sigma+1)k+(\sigma-1)r&=0
\end{aligned}
\]

の係数に必要十分に一致する。閉点はS1（σ=1,k=0）、A（k=(σ−1)r,F2=σr）、B（r=σF2,k=(σ−1)F2）の三場合で覆われる。**A∩Bの条件はr(σ−1)²=0**であり、σ=−1をBへ委譲してはいけない。AのF0=0はQ_y^(4)、σ=−3は新しい滑らかな開軌道対、σ=−1はG_xへのpencilである。BのF2≠0は主族C_concとσ=3/2,2の成分、F2=0はrank2・M・L・S_(−1)・S_(−2)で全て帰属する。

σ=−1の全五変数族Π=(a,1+a(−h+rd),0,c+b(h−2rd)+a(x+yd),−d,F0+hd−rd²)には

\[
 \Pi_\varepsilon=\Pi+\varepsilon
 (0,-3F_0b-hbd-cd,-d^2,-xbd,0,yd^3/3)
\]

という実Poisson pencilがあり、ε≠0でG_xへ射影同定される。元の五パラメーターを除算しない。

最後のL_(σ,β,x,y)=(a,1,0,c+a(x+yd),σd+a(σ+1)β,β)も全てC_x^trに入る。h=βyt、j=−σβ²yt²、e=βyt(2+xt)とすると、全五変数の多項式族

\[
\begin{aligned}
 (&a+ea^2,1+ea,0,\\
 &c+hb+a((e-h)c+x+y(1+xt)d),\\
 &\sigma d+jb+a((\sigma+1)\beta-jc+\sigma hd),\beta)
\end{aligned}
\]

はt=0でLとなり、稠密開集合上でj≠0の既帰属pencilへ一致する。σ=0,1、β=0、y=0も多項式閉性で含まれる。実一次核の二次持ち上がりだけを無限次数の変形と見なさず、この全Jacobi恒等式を使う。

三つの共鳴値−3,3/2,2の六成分と証明書は[局所構造ノート](product_local_geometry.md#constant-resonant-components)へまとめる。平行移動型の閉点消去と帰属も上記原稿・`check_product_doubleline_constant_translation.py --certificates`で再生成できる。

### 完了した半整数共鳴と代表点の局所構造

σ=1/2、F3=g≠0、第二pureが三一次式の積の場合、全解は

\[
\begin{aligned}
 \mathsf I&=(a,1+2a(f-\kappa d),0,c+b(-2f+\kappa d)+a(x+yd),d/2,d(f-\kappa d+gd^2)),\\
 \mathsf {II}&=(a,1-\kappa ad,0,c+\kappa bd+a(x+yd-\kappa cd/2),d(1-\kappa ad)/2,d^2(gd-2\kappa))
\end{aligned}
\]

に尽くされる。両式はg=0にも延び、全パラメーターで **I⊂E_x^ns、II⊂R_cc** である。Iの帰属は既存Θ_eとの全係数同定と既約掃引閉包の極大性による。

IIのκgx≠0は全てϑ=II_(1,1,1,0)と同じ軌道である。剪断 `(a,b,c,d)↦(a,b+pa,c+p,d)`、p=2y/(3κ)でyを消し、次に `(Aa,Bb,(B/A)c,λd)` と尺度1/B、A=κ²/g、λ=g/κ、B=A²/xでϑへ移る。従って全四変数掃引閉包はϑの16次元軌道閉包となる。

ϑから既知R_ccへは[実Poisson直線と射影正常化](../papers/sections/product_doubleline_constant_half_geometry.tex)、`prop:product-doubleline-constant-half-second-membership`を使う。Φ=(a,2b,1/d,c/d)の後の十変数二次係数族は、全てR_ccに入り、将来の同定にも再利用できる。全接空間19・実軌道16・局所次元17であり、この軌道閉包自身は成分ではない。横断接錐の台は一本の直線だが、全完成局所環・被約性・形式枝の一意性は未決。[局所ノート](product_local_geometry.md#theta)と `check_product_doubleline_constant_half_geometry.py --certificates`を参照する。

一般にad=0を保つ六係数 `(A(a),P(a,d),0,R(a,b,c,d),S(a,d),B(d))` のJacobi条件は

\[
 A R_b+P R_c+A P_a-S P_d-PA'=0,\qquad
 SB'+PS_a-BS_d-SR_b-BR_c=0.
\]

Rのb,cに依存しない部分はこの二式に現れない。全大域性の次数条件を保ち、CやBを固定した狭い試行族の不存在を全Poisson変形の不存在と解釈しない。

### 完了したJordan型の全閉点帰属

正本は[Jordan型の全帰属](../papers/sections/product_doubleline_minimal_constant_exceptional.tex)、`thm:product-doubleline-constant-jordan-exhaustive`。全58係数から十変数・十八式の閉点切片を再生成し、r,F,t,p,x,yの零値を全て保持して場合分けする。

全四変数族

\[
 \Omega_{r,z,v,w}=(a,1+rad+rz a^2/3,0,c+d+a(w+vd)+rzab/3,d+za,-rd^2/3+z/2)
\]

と因子交換の掃引閉包は、16次元・一般点滑らか・mixed4・rank4のO_x/y^(dc,J)。全特殊値も帰属する。単純線のPoisson性を閉incidenceで扱う相異性の証明を保持する。

r≠0は条件 `pz=z(3F+r)=0` の二枝に尽くされ、z≠0がΩ、z=0が

\[
 \mathsf J_1(p,r,F,v,w)
 =(a,1+a(p+rd),0,c+d-bp+a(w+vd),d,d(Fd+p)).
\]

全五変数族の掃引閉包は既存 **Q_y^(3)** に等しい。座標交換Φ=(c,d,b,a)による `−Φ_*Λ_(h,e)=J1(1,1,e,h,0)` と既約成分の極大性を使う。Pfaffianは `d(−1+(F−r)ad)`、mixedは高々3。帰属は全特殊点の局所環を一括して決める主張ではない。

r=0ではF≠0がJ1、F=0,t≠0が交換後の独立境界束へ帰属する。後者の二係数はtarget原点での値の行列式が常に1である。F=t=0では、閉点でpu=0を加えた残余イデアルは七変数上の五式

\[
 px=pu=x(u+y-x)=0,\quad
 u^2-ux+xv-2py=0,\quad
 z(6p+3u+y-2x)-2xw=0
\]

に一致する。p≠0はJ1、p=x=0はΩまたは交換後の零境界、p=0,x≠0はtarget剪断後にΞ_(x,β,0)へ入る。最後の族には

\[
 \begin{aligned}
 \Xi_{x,\beta,\epsilon}=(&a(1+x\epsilon a),1+x\epsilon a,0,\\
 &(1+x\epsilon a)(c+d)+(\epsilon-1)\beta a,
 d-xb+xa(c+d)+2\beta a,\beta)
 \end{aligned}
\]

という全パラメーターPoisson pencilがあり、合法な変換で **C_x^tr** の定義族へ移る。閉性によりx=0、β=0、ε=0も含む。再現は `check_product_doubleline_minimal_constant_exceptional.py --certificates`。有限切片の根基性や全特殊点の完備環は結論しない。

### 完了した一次境界bE10

境界を保つ合法な変換の後、全補完は六係数の二族

\[
 (a,b+ac(\alpha+rd),aQ,c,0,-cQ),\quad Q=u+vd+rd^2,
\]
\[
 (a,b+aqd,0,c-bqd+a(Y+Zd),0,0)
\]

に尽くされる。全点でK=L=0、Pfaffian=0、一般Poisson階数2。全rank2の既存尽性により帰属する。任意の非定数比例境界(u+vb)E10、v≠0もsourceアフィン変換で含まれる。正規化八変数残余イデアルの根基は `(X)+(α,u,v,r)(q,Y,Z)` であり、根基化前のイデアルや全Poisson概型を被約と結論しない。十分な証明は[一次境界の全補完](../papers/sections/product_doubleline_minimal_linear.tex)。

<a id="doubleline-highest"></a>

## 全帰属した零境界：全式と有限還元

**A=a、U0=0の全大域Poisson閉点は、最高次K,Lと第二pureの全係数を保持して帰属済み。** [全帰属の総括](../papers/sections/product_doubleline_highest_membership.tex)の `thm:product-doubleline-zero-boundary-exhaustive` を正本とする。以下の全式・正常形は今後の非零境界との比較に使う。零境界を再び未完の探索入力として扱わない。

全48混合係数を保持した表示は

\[
 U=aD+a^2K+abL,\qquad V=C+bH+aP+abK+b^2L,
 \qquad C,D,H,P,K,L\in\mathfrak{sl}_3.
\]

第二pure B(c,d)も次数三以下の全10係数を残す。必要十分条件は六行列式

\[
\begin{gathered}
[D,C]=H,\quad [D,P]+[K,C]=2K,\quad [D,H]+[L,C]=2L,\\
[K,P]=0,\quad [D,K]+[K,H]+[L,P]=0,\quad [D,L]+[L,H]=0
\end{gathered}
\]

と、六つの純粋適合式

\[
\begin{aligned}
q_D&=\mathcal L_{v_D}B+v_C\wedge v_L,&
q_K&=\mathcal L_{v_K}B+v_D\wedge v_K+v_P\wedge v_L,\\
q_L&=\mathcal L_{v_L}B+v_H\wedge v_L,&
q_C&=\mathcal L_{v_C}B+v_C\wedge v_H,\\
q_P&=\mathcal L_{v_P}B+(v_D-v_H)\wedge v_P+v_C\wedge v_K,&
q_H&=\mathcal L_{v_H}B+2v_C\wedge v_L
\end{aligned}
\]

の消滅である。ここでv_Mは行列Mの射影場、L_v B=v(B)−B div(v)。全Jacobiとの恒等的一致は `prop:product-doubleline-zero-full-equations`、再現は `check_product_doubleline_zero_boundary.py`。平坦性の展開では[K,L]の二項が相殺する。しかし全純粋条件も使うと、以下の構造定理により **K²=L²=KL=LK=0が帰結する**。これは行列式だけに可換性を仮定して解いた結果ではない。

### 最高次束の有限還元と完了範囲

平坦式の跡と実source剪断 b′=b+ta により、全鉛筆〈K,L〉が冪零になる。剪断は K′=K−tL、P′=P+t(D−H) であり、全純粋条件も保つ。正則元を持つ場合はKを正則にできるが、全純粋条件の三係数と平坦式の三成分から−36=0となり不存在。最小冪零だけの独立束は共通像か共通核で、共通核も全係数の短い単位イデアル証明で排除される。証明は[最高次束の構造](../papers/sections/product_doubleline_highest_structure.tex)、[正則型の不存在](../papers/sections/product_doubleline_highest_regular.tex)。`cor:product-doubleline-highest-four-inputs` の四入力は次の通り。

| 最高次対 | 現在の結論 | 証明・次の作業 |
|---|---|---|
| (0,0) | 全閉点帰属済み | `cor:product-doubleline-zero-affine-exhaustive` |
| (0,E10) | 全閉点帰属済み。実剪断によりL≠0、K∈CLの全比例型を覆う | [四S型の全還元](../papers/sections/product_doubleline_highest_proportional.tex)、`cor:product-doubleline-highest-proportional-exhaustive` |
| (E10,0) | 全P型を帰属済み。水平最小型は正則型の掃引閉包を経由 | [比例Pの全帰属](../papers/sections/product_doubleline_highest_lzero.tex)、下記の具体入力 |
| (E10,E12) | 全閉点帰属済み。非零の三一次積pureは不可能、B=0はrank2。他のpureは既存尽性を適用 | `thm:product-doubleline-highest-image-exhaustive`。全34係数→18変数とc次数0/1/2の排除を保持 |

ここで行列添字は0始まり。境界束M2+bM4の共通像・核の補完と、現在の最高次対K,Lは別の入力である。境界束の既帰属を最高次対へ無条件に流用しない。

共通像の全帰属では、全線型条件からBのc³係数が消える。三一次因子を持つ非零Bは、cのアフィン変更によりcG(d)またはJ(d)c²+F(d)へ移る。一方c次数0は一変数命題による。後者ではJが定数になる射影Möbius変換とJ∝dの場合を分け、順序付きK,Lは実source剪断で復元する。各非零枝はG=0、6j=0、3=0という矛盾に落ちる。Bの射影反標準変換と、正常化後にPの定数K成分を再度消すことが必要である。十分な証明と全係数の検算は原稿・highest_structure checkerを参照する。

### L=0の全P型と現在の帰属

K=∂dを固定する。[K,P]=0の全射影場は P=(α+βc)∂c+(γ+δc)∂d。source平行移動、targetの平行移動・剪断と尺度で、A=a、K=∂d、L=0を保ちつつ次の五型へ移る。いずれもD,C,Hの全24係数とBの全10係数から出発している。

| P | 現在の結論 | 十分な証明 |
|---|---|---|
| 0（元のP∈CK） | 全帰属 | `prop:product-doubleline-highest-minimal-proportional` |
| c∂c | 全帰属。全閉点は三族I/II/IIIで尽きる | [半単純P](../papers/sections/product_doubleline_highest_semisimple_p.tex)、`cor:product-doubleline-highest-semisimple-p-exhaustive` |
| c∂d | 全帰属。階数二、二次曲線＋直線、交換後の共通核・正則境界に入る | [最小P二型](../papers/sections/product_doubleline_highest_minimal_p.tex)、`thm:product-doubleline-highest-vertical-p-exhaustive` |
| ∂c | 正則Pの掃引閉包を経由して全帰属 | 同稿 `prop:product-doubleline-highest-horizontal-p-reduction` |
| ∂c+c∂d | 全閉点表の全族・全例外値を帰属 | [正則P](../papers/sections/product_doubleline_highest_regular_p.tex)、`prop:product-doubleline-regular-p-closed-point-table` |

水平最小Pの還元ではD−H=(t0+t1c)∂dとなる。t1≠0なら実変換 `(a',b',c',d')=(t1a,b+a+t0,t1c,t1d)` で正則Pへ移る。t1=0の四場合も、全パラメーターを保持した三つの多項式Poisson族の特殊値として覆う。正則Pの帰属は独立した実退化と成分認定で証明した。従ってこの還元と合わせても依存は循環しない。

半単純Pの第一族は

\[
 D=(0,h+tc),\quad H=(0,2h),\quad
 C=(z-hc+tc^2,u+vc-2d+tcd),\quad B=z+h^2c
\]

であり、閉点条件は `t(h−1)=tz=z(h+1)(h+2)=0`。t=z=0は最高次零、h=−1は実Poisson pencilで正則境界、h=−2はE_y^ns、h=1はC_concへ入る。最後は `π_e=(a+ea³,0,a(1+a+c−eac),c(−1+a+c+eac),b(2+a−eac)+d(−2+c+eac)+c,c+ec³)` を使う。一般eで両pureを同時に共点三直線へ正常化し、C_concからの実退化を六係数で同定する。Pf=(1+e)ac(a+c)²だけ、または一点の二次障害零だけで帰属を推測したものではない。

全半単純切片の第一層では、閉点条件へ根基化する前のイデアルに `t(h−1)(h−2)` と `t²(h−1)` が現れ、`t(h−1)` は非零平方零元となる。一方、上のB=z+h²cを代入済みの狭い族では三式になる。この固定切片の冪零構造と全Poisson概型の一般二重成分E^nsを同一視しない。

### 正則Pの全閉点表と全帰属先

P=∂c+c∂d、K=∂dでは、全34係数の線型核は14パラメーター。三つの高次係数を閉点上で消去すると

\[
\begin{gathered}
 B=f+yc+\lambda d+\mu c^2,\quad
 D=(-\lambda,y+x+r+\delta c),\quad H=(h,r+vc),\\
 C=(x+\gamma c,z+wc+\alpha d),\quad
 \delta=\alpha+2-\lambda,\quad\gamma=\delta-2\mu+h-v
\end{gathered}
\]

と12本の必要十分式になる。全式の正本は `eq:product-doubleline-regular-p-twelve`。固定部分概型の根基性は結論しない。

λμ≠0は滑らかな二次曲線＋直線なので全帰属。λ≠0,μ=0はK,Pの流れでy=f=0にでき、六係数は

\[
 \mathscr L_{\lambda,h,z}=(a,-\lambda a,a^2,
 a+h(b+c),z+(\lambda-2)d+a(b+c),\lambda d),
\]

条件は `λ≠0, h(λ−1)=0, (λ−h)z=0`。三枝は**全帰属済み**。Φ=(d,c,a,b)、全体尺度−1/λで境界行列は `(−E01+zE20+bE21)/λ` となり、z≠0は正則冪零、z=0は独立共通核の全補完へ入る。hに依存せず全例外値を含む。証明は `prop:product-doubleline-regular-p-L-membership`。

λ=0ならh=0で、次の全表に帰着する。z,wは全行で任意。

| 族 | α,μ,v,γ,x | 残る必要十分条件・現在の状態 |
|---|---|---|
| A | α,1,0,α,α(y−r)/2 | (2α+1)r=0、α(y²−r²−4f)=0。α=−1/2の全族はO_x^dc。r=0,f=y²/4はF4への実退化で帰属。α=r=0,f自由の追加枝もF4 |
| B | s−2,s²,−2s(s−1),−s,((s−2)y+(s−1)r)/2 | (s−2)((s−1)y+sr)=0、f=−x(y+r)/2。主部はT_dl^(3)、s=2追加部はO_x^dc,(2) |
| C | −1,μ,1−μ,−μ,−y/2 | 2μr=(1−μ)y、2(μ+1)f=y(y+r)。主部閉包はB^triangle、μ=−1追加枝はR_cc |

B族のs≠0,2では r=−(s−1)y/s、f=y²/(4s²) となり、B=s²(c+y/(2s²))²。C族のμ≠0,−1でも r=(1−μ)y/(2μ)、f=y²/(4μ) となり、B=μ(c+y/(2μ))²である。Pの流れ c'=c+y/(2μ)、d'=d+yc/(2μ)+y²/(8μ²) により、両一般枝では y=r=x=f=0 とでき、z,wは自由のまま残る。この一般二重直線pureの正常形を次の直接入力にできる。一方、Bのs=2とCのμ=−1では一般に被約共点三直線が現れるため、この正常化を例外値へ流用しない。

s=0,2、μ=0,−1やy,r,z,wの零値は全て含む。A0はF4からの極の相殺を伴う実退化、C主部はB^triangleからの多項式退化で帰属する。B主部は `y=sq,r=(1−s)q,f=q²/4` という既約四変数族で、新T_dl^(3)へ全て帰属する。C主部はμ≠0の有理グラフの閉包であり、μ0の任意のrも `μ=t,y=2tr/(1−t),f=tr²/(1−t)²` により含まれる。全例外枝の証明は[追加枝の成分](../papers/sections/product_doubleline_highest_exceptional.tex)に置く。

| 成分 | 次元・一般全局所環 | 証明の入口 |
|---|---|---|
| T_dl^(3) | 16、`C[[s1,…,s16,z]]/(z³)`、交換不変 | `thm:product-doubleline-regular-p-B-triple-component`。普遍二次変形と三次余核類を使用 |
| O_x/y^dc,(2) | 各16、`C[[s1,…,s16,z]]/(z²)`、開軌道交換対 | `thm:product-doubleline-regular-p-B-extra-components`。全軌道へ横断核を輸送 |
| R_cc | 17、一般点滑らか、交換不変、両pure被約共点三直線 | `thm:product-doubleline-regular-p-C-extra-component`。全4parameter実族がC追加枝を覆う |

T_dl^(3)の三次障害は、ある二次補正を選んだ時だけの失敗ではない。全17次元kerJの変更に対して余核類が不変であることを点検し、普遍2-jetを実族へ輸送して相対残余イデアルI⊂(z³)を得た。非零三次係数が単元となるためI=(z³)である。全成分の一般局所環と特別な境界点の全局所環は区別する。

A0の帰属証明とは別に、変形探索の障害として次を保持する。M_F=(a,0,a(a+2c),a,1+c+a(b+c),c²+F)を使える。ただし一次のpure方向δB=dだけから二次曲線型への帰属は結論できない。F≠0のとき二次補正を含む式 `Bε=c²+F+εd+ε²d²/(4F)` は `c²+(√F+εd/(2√F))²` と書け、二次斉次行列の階数は依然2である。これは滑らかな二次曲線への実変形の構成ではない。補正の各次数で自由核成分を零にする探索が途中で止まっても、他の補正を排除する真の障害の証明とは区別する。


### 非分離Pfaffianの一般二重成分と開軌道成分

六係数の順序を(ab,ac,ad,bc,bd,cd)として

\[
 \Theta_e=(a+ea^3,0,a(a-2),1+(a+2)c,c-2d+b(a-4),1+4c)
\]

は全eで大域Poisson。掃引閉包E_y^nsと交換E_x^nsは17次元・一般mixed3・一般rank4で、一般全完備局所環は `C[[s1,…,s17,z]]/(z²)`。Pfは `a(ea²+a−1+(1+4e)a²c)` で、一般には二因子の多項式の積へ分離しない。これが従来のE^tr/E^dlとの相異性を与える。普遍横断核と二次障害は[局所構造ノート](product_local_geometry.md#nonseparable-double)および[証明](../papers/sections/product_doubleline_highest_mixed_double.tex)に置く。

正則PのA族α=−1/2はO_x^dcへ入る。その確認点は

\[
 \Omega_*=(a,0,a(4a+6c+5)/4,(4a-2c+1)/4,
 (2ab+2ac+2b+2c-d)/2,c^2-1/4).
\]

全Jacobi階数68、群方向15、群と尺度16であるから、G×C*軌道閉包は全概型の滑らかな16次元成分になる。一般mixed4・rank4、第一pure二重直線／第二pure被約共点三直線。交換O_y^dcと相異なる。四パラメーター族の掃引閉包の既約性により全特殊値も同じ成分へ入る。これは閉点表の全てがO^dcに属するという主張ではない。

### 比例最高次の残余と三角形／零pureの四成分

K=0,L=∂dではS=D−Hを四型へ還元し、全閉点をrank2、滑らかな二次曲線＋直線、または

\[
\rho_u=(a,uac,ab,0,b^2-2d,0),\qquad
\chi_v=\left(a,a,a(vc+b),0,b^2-\frac{2v}{v-1}bc+\frac2{v-1}d,0\right)
\]

へ帰着する。v≠1であり、v=0,−1も処理済み。残余族の全帰属は、同じ二次補正ηを持つ実Poisson族 `R_(u,t)=ρ_u+tδ3+t²η`、`X_(v,t)=χ_v+tδ4,v+t²η` による。十分な証明・全式は[三角形／零pureの成分](../papers/sections/product_triangle_zero_pure_components.tex)の `thm:product-triangle-zero-pure-components` にまとめた。

両族のG×C*掃引閉包は16次元成分Z_x^(△,3)、Z_x^(△,4)であり、因子交換で四成分となる。一般mixed階数は3・4、一般Poisson階数は4、一般点は全Poisson概型で滑らか。u=v=3,t=1では全J68、群14、実族16。第一pureはt≠0で三角形、第二pureは族全体で零。相異性は一般mixed階数、一般rank、pure零の側を用いて既存同次元成分と比較している。t=0が残余ρ、χそのものなので帰属は実際の閉包による。個々の境界点の全局所環は別の問題である。一般退化因子には既約な双次数(2,1)因子があり、sourceの一点上のP²に沿って特異となる。指定点の局所最低次項が二重一次式なので、自己交叉を許す正規交叉でもない。純粋曲線が三角形であることと全Pfaffian因子の正規交叉性を区別する。

定数最小境界E10と三角形の全アフィン切片は全帰属した。三角形の三非対数境界も[統括定理](../papers/sections/product_triangle_exhaustiveness.tex)で帰属した。両pure零の全閉点の帰属も完了し、全体の尽性の未完入力は共点・三重直線型に残る。固定P0の局所問題は[純混合ノート](product_pure_zero.md#fixed-pure-components)へ分ける。

<a id="doubleline-next"></a>

## 入力を広げる順序と完了範囲

| 対象 | 完了した範囲 | 次に保持すべき入力 |
|---|---|---|
| 三角形 A=ab | 境界のPoisson性や第二pureに仮定を加えず全閉点を帰属 | 固定pure部分概型や特殊点の全局所環は別問題 |
| 二重直線 A=a | 全境界・最高次・第二pureを含め全閉点を帰属 | 固定pure部分概型や特殊点の全局所環は別問題 |
| 両pure零 | 全閉点を全Poisson既知成分へ帰属。固定P0の被約五成分も確定 | D0の一般横断環は長さ6と確定。残る五成分交叉と特殊点局所環 |
| 共点三直線 A=a(a−1) | 非零の共点対と、共点三直線／零pureを全帰属。両共点零対は16変数二次系へ還元 | 両共点の非零F,G,AB+FG、相手が三重直線の零対 |
| 三重直線 A=1 | 最高次の相互積零性と独立共通核型の全帰属。Φ0⊂K_s、Φ1⊂C_conc | 零・比例・独立共通像の全補完 |

<a id="concurrent-input"></a>

### 共点三直線の現在の全入力

第一pureの標準表示は A=a(a−1)、共点は[0:0:1]、三境界は a=0,1,∞。元の ab(a−b) 表示からは (a,b)→(a/b,1/b) と全体尺度−1で移る。全混合係数は

\[
U=P+aC+a^2K+b(R+aL),\qquad
V=Q+aS+b(D+aK)+b^2L
\]

であり、八つのsl3行列の64係数と第二pureの10係数を残す。[必要十分系](../papers/sections/product_concurrent_pure_reduction.tex) `thm:product-concurrent-pure-finite-reduction` は、曲率 A(U_a+V_b)−A'U+[V,U] の十行列係数と八つの第二pure三次式である。三境界のnormal束は〈P,R〉、〈P+C+K,R+L〉、〈K,L〉で、各元は冪零、共点対は[R,L]=0を満たす。

[正則共点対の排除](../papers/sections/product_concurrent_regular_center.tex) `thm:product-concurrent-regular-center` により、〈R,L〉の全元は行列階数1以下である。ここでいう行列階数は、8×8混合テンソルの階数や一般Poisson階数とは異なる。正則R=Nへ移す三境界の置換、N固定共役、実b平行移動と尺度で、境界Pを可換・上三角非可換・非三角化の三型へ正常化する。後二型は全係数の73段の非零有理数pivotと単位恒等式で排除される。証明・証明書は本文とcheckerにあり、ノートには重複させない。

| 共点対の型 | 現在の結論 | 次の具体入力 |
|---|---|---|
| 独立共通像 | 全閉点がC_concに帰属。x=−Q20=S10は必ず非零 | この型は完了。全係数の定数pivot消去と境界冪零性からx=0は排除される |
| 独立共通核 | 全四正常族を帰属。三族は二重直線型、π_tは全K_vee | [正常形と変形](#concurrent-kernel-residual)を再利用 |
| 非零比例対 | 六P型と全比率を保持して全帰属 | [全帰属定理](../papers/sections/product_concurrent_proportional.tex)。ρの既知16次元成分の記号同定は任意の副課題 |
| 零対R=L=0 | B=0は独立境界・従属二入力とも全帰属 | [非零第二pureの入力](#concurrent-zero-center)。R_cc等の既知点も含むのでU=0を仮定しない |

独立共通像の全帰属は [空性命題](../papers/sections/product_concurrent_common_image.tex) `prop:product-concurrent-common-image-parabolic-empty` と既存の六係数族の全帰属を合わせる。r=m8、z=m22−m7に対しx=r²が得られ、境界冪零性によりp=k=0となる。残余Jacobi式は (zr+1)(4zr−3)=0 を含むのでr=0は不可能である。この排除はsource正常化より前で、消去の除算は非零有理数に限る。再現は `check_product_concurrent_common_image.py`。

実source変換・尺度を加えると、全解は制約のない三変数(u,v,w)族へ移る。既存六変数族の(t,u_old,v_old,p,q,n)=(1,0,1,v+1,1−u,w)であり、B=cd(c+d)。checkerはこの全表示、既知C_conc族との全六係数射影同定、通過点の全Jacobi階数66も独立に検算する。既約性と既知の滑らかな通過点から全族を帰属させ、不変量の一致だけを根拠にしない。

三境界の全てがPoisson因子となる条件は P=C=K=R=L=0 であり、平坦性からD=0となる。この場合U=0,V=Q+aSで、残る条件はLie_Q B=Lie_S B=0だけである。Bが零ならN_x、三重直線ならN_x^ham、共点三直線ならZ_TTへ全帰属し、他のpure型には既証尽性を適用する。証明は[全境界Poisson枝](../papers/sections/product_concurrent_logarithmic.tex) `thm:product-concurrent-logarithmic-membership`。

このZ_TT帰属に使う再利用可能な構成は、任意の二変数三次式を指定したCartan退化である。三次可換代数の転置正則表現U_t,V_tを用い、U_0=E01,V_0=E02を保ちながら det(X,U_tX,V_tX)/t の極限を任意の二変数三次式にする。左右独立に用いると、任意のA∈K_p、B∈K_q、R∈U_p⊗U_qがZ_TTに入る。全特殊係数も閉性で含む。行列と証明は `lem:product-concurrent-prescribed-cartan-degeneration`。

**零対で最初に使える式。** R=L=0として H(a)=D+aK、J(a)=P+a(C−D) と置くと

\[
U=J+aH,\qquad V=Q+aS+bH,\qquad [H(a),J(a)]=0.
\]

最後の等式は [D,P]=0、[D,C]+[K,P]=0、[K,C−D]=0 と同値である。さらに十式の残る四係数と八つの第二pure式を課す必要がある。可換pencilだけからPoisson性を逆に結論しない。特にR=L=0からU=0を推論すると既知R_ccの点も捨ててしまう。

<a id="concurrent-kernel-residual"></a>

### 独立共通核型の全帰属と再利用する変形

**状態：型全体の全閉点が帰属済み。** [原稿](../papers/sections/product_concurrent_common_kernel.tex)の `thm:product-concurrent-common-kernel-exhaustive` は全64混合＋10第二pure係数から四正常族を尽くす。m46=0枝は269節点の有理係数演算証明書で1を再生して排除し、m46≠0枝は実射影変換で正常化する。r=±iの両符号も残る尺度で同定する。三族は第二pureが非定数一次式で既証の二重直線型に入り、第四族π_tは**全tでK_vee**に属する。元の固定pure切片の根基性は結論しない。

π_tの全六係数と四族は本文の `eq:product-concurrent-kernel-family`、`eq:product-concurrent-kernel-four-families` を正本とする。Pfaffianは

\[
(ac-b-d)(ac+a-b-d)(ac+a-b-d-1)
\]

であり、三因子はいずれも行列階数3の非退化双一次形式である。t≠0のpureは共点三直線／三重直線、t=0では共点／零となる。

帰属の要点は、双対対角作用ρを使う表示π_t=−C0+ρ(Ad_g r'_t)と、実際の標準r行列縮約である。e=E20,f=E21,H0=diag(2,−1,−1)/3,H2=diag(1,−2,1)/3、H=H0∧H2、R=E02∧E20+E01∧E10+E21∧E12に対して

\[
\operatorname{Ad}_{I-(e+f)/(2\epsilon)}
 (\epsilon R+(\epsilon-4t\epsilon^2)H)
=r'_t+\epsilon\{R+H-2t(H_0\wedge f+H_2\wedge e)\}-4t\epsilon^2H.
\]

右辺はε=0まで多項式で延び、純粋係数は
A=−a(a−1)(2bε+1)(2εt−1)、B=−t(2dε−1)(2cε−2dε+1)となる。非零一般εで第一pureは三角形で、双ベクトルそのものが標準Casimir族へ同定される。t=1,2で全Jacobi階数67、群・尺度・t・εの実族微分17により滑らかさと唯一の通過成分K_veeを確定した。t=0の接次元20からは全局所環や全通過成分を結論しない。

`check_product_concurrent_common_kernel_reduction.py` が全係数からの消去・269節点証明書・四族を再生成し、`check_product_concurrent_kernel_deformation.py --certificates` が全t,εの縮約、全Jacobiと実族の相補階数を検証する。

#### 互換Casimir方向と既存16次元像

\[
q_0=ac-b-d,\qquad q_1=q_0+a,\qquad q_2=q_1-1.
\]

対応する三つの双対Casimirは

\[
\begin{aligned}
C_0&=(0,q_0,aq_0,cq_0,(b+d)q_0,0),\\
C_1&=(0,q_1,aq_1,(c+1)q_1,(b+d)q_1,0),\\
C_2&=(0,q_2,aq_2,(c+1)q_2,(b+d+1)q_2,0).
\end{aligned}
\]

各Ci自身がPoissonで、全tについて `[pi_t,Ci]=0`。従って各々はpi_tとの実Poisson pencilを与える。ただし三つのCiは相互には互換でない。

これらのpencilはpure型を変えず、新たな接方向も与えない。実際、

\[
E=b\partial_b+c\partial_c+d\partial_d
\]

とすれば、全tで次の恒等式が成立する。

\[
\begin{aligned}
C_0&=-\pi_t-t\partial_t\pi_t-\mathcal L_E\pi_t,\\
C_1&=C_0+\mathcal L_{a\partial_b}\pi_t,\\
C_2&=C_1-\mathcal L_{\partial_b}\pi_t.
\end{aligned}
\]

t=1で群作用・全体尺度・t微分の張る空間は16次元であり、Ci三本を加えても16次元のままである。全Poisson接空間は17次元であり、上のr行列縮約のε微分がこの三本にはない横断方向を与える。

#### 双対対角作用による明示表示

\[
Q_0=\begin{pmatrix}0&0&-1\\0&1&0\\-1&0&0\end{pmatrix},\qquad
q_0=(1,a,b)Q_0(1,c,d)^t.
\]

跡零行列の基底を

\[
(X_0,\ldots,X_7)=
(E_{11}-I/3,E_{22}-I/3,E_{10},E_{20},E_{12},E_{21},-E_{01},-E_{02})
\]

とし、第一因子のX_i作用と第二因子の `-Q0^{-1} X_i^t Q0` 作用の和をD_iと書く。
すると全tに対して

\[
\pi_t=-C_0-D_0\wedge D_3-D_1\wedge D_3
       +D_1\wedge D_5+tD_3\wedge D_5-D_3\wedge D_6.
\]

この五項r行列は上のr′_tに定数共役される。K_veeへの帰属には、表示だけでなく本文の標準r行列縮約を用いる。


以上の全t恒等式とt=1の像階数は `computations/check_product_concurrent_common_kernel_input.py` の `compatible_casimirs` が既存の疎Schouten核で検証する。帰属と17次元の実変形は別のdeformation checkerと本文で確定した。

同表現Casimir成分K_sへの帰属は排除できる。[標準対角Casimir成分](../papers/sections/product_casimir_components.tex) `thm:product-same-casimir-component` の証明にある閉条件により、その全Pfaffianは行列階数2以下の双一次形式三個の積の錐に属する。一方、この族の三因子はすべて行列階数3で相異なる既約式なので、一意分解によりこの閉条件を満たさない。K_veeへの帰属は上で確定している。

<a id="concurrent-zero-center"></a>

### 共点三直線／零pureの全帰属と再利用する変形

**共点三直線／零pureの全閉点は帰属済み。** `cor:product-concurrent-zero-pure-exhaustive` が非零共点対と零対を統合する。R=L=B=0ではP,C,Kは共線冪零二平面に入り、一境界が零となる。独立境界のrank4族は全B^triangleへ入る。証明は[零対の原稿](../papers/sections/product_concurrent_zero_center.tex)を正本とする。

従属四変数族sigmaの全六係数は `eq:product-concurrent-zero-center-sigma`。互換方向は `(−q1*a²/2,0,−a,0,(k−1)ac−b,c)` で、全パラメーターの大域Poisson pencilとなる。一般変形を因子交換・尺度・実射影変換でI_xの六変数族へ同定し、閉性により元の全sigmaはI_yに入る。q1=0を除外しない。再現は `check_product_concurrent_zero_simple_membership.py`。

共鳴八変数二式は `eq:product-concurrent-zero-center-tau`。T=θ(θ+1)、x=v−θq、y=w−θr、ell=λ−1で `kx+Th=ky+T*ell=0` と書く。主開k≠0の閉包と、k=θ=0、k=0・θ=−1の二A6で全閉点を覆う。後二者は実三境界置換で交換され、第二pureを `t(h+(λ−1)d)` とする普遍pencilで全帰属する。主閉包は既知C_x^trの滑らかな点ω_(2,3,0)を含み、J67/D17・minor34/3と既約性から全C_x^trへ帰属する。主閉包の根基性や固定切片の概型同型は主張しない。再現は `check_product_concurrent_zero_resonant_membership.py --certificates`。

**残る入力はR=L=0、B≠0。** Bが共点三直線の場合は因子交換により相手の共点対も零とできる。Bが三重直線の場合は最高次の相互積零四入力を併用する。H(a)=D+aK、J(a)=P+a(C−D)の可換性と、全十行列・八三次式を出発点とする。R=L=0からU=0を仮定してはいけない。


### 両共点零対の16変数入力

[完全入力](../papers/sections/product_concurrent_both_zero.tex)の `thm:product-concurrent-both-zero-projection` と `prop:product-concurrent-both-zero-finite-input` を用いる。A=a(a−1)、B=c(c−1)、両共点対零なら **π_ac=0**。非零射影の仮定では境界冪零性とWronskianから共通二重零点を得て、実S3で正常化する。平坦式の例外p=0,2を保持した後も純粋三次式の係数3が矛盾する。

残る全入力は `(A,0,F,G,H0+bμ+dν,B)` で、H0は任意双一次式。Fはa次数2・c次数1、Gはa次数1・c次数2であり、μ,νは同じ大域行列から決まる次数制限を持つ。全係数と必要十分な16個の二次式は本文に明示した。F=0またはG=0は全Z_TT、Δ=AB+FG=0は全rank≤2の帰属を使う。残る全解ではF,G,Δは非零多項式である。

二次元の場 `X=A∂a−G∂c`、`Y=F∂a+B∂c` により、二Jacobi式は `[X,Y]=−μX−νY` と書ける。また

\[
X(\Delta)=(A'-G_c-\nu)\Delta,\qquad
Y(\Delta)=(F_a+B'+\mu)\Delta.
\]

H0の四係数はこの系から分離している。次は `F(0,c), F(1,c), [a²]F` と `G(a,0), G(a,1), [c²]G` という六つの一次式を、実S3で零・非零に層別する。「必ず一境界が零」はまだ証明していない。全解の既約分解や固定切片の根基性も未確定。再現は `check_product_concurrent_both_zero.py`。

<a id="tripleline-input"></a>

### 三重直線の現在の全入力

[全係数還元](../papers/sections/product_tripleline_pure_reduction.tex) `thm:product-tripleline-pure-finite-reduction` は A=1 とし、最高次行列をC=M6,D=M7、Q=aC+bDと書く。平坦性は

\[
[U,V]=M_0+M_1+3Q.
\]

m=1,2についてtr(U^m[U,V])=0の最高次部分が3a^m tr(Q^{m+1})となるため、全方向のQは冪零である。この議論にはπ²=0もB=X_U∧X_Vも不要である。sourceのGL2と全体尺度を組み合わせれば、最高次対の任意の基底変更を実現できる。

例外非三角化pencil〈N,E10−E21〉は、三次式から得る係数κについてκ=0をJacobi恒等式、κ≠0を有理多項式の単位イデアル証明書で全排除する。κの非零一般値だけの計算ではない。証明書は `computations/product_tripleline_exceptional_certificate.json` の480節点の演算回路で、全27残余多項式とκτ−1から1を再生する。探索ログやGröbner中間出力は不要である。

さらに[正則最高次束の全排除](../papers/sections/product_tripleline_squarezero_reduction.tex) `thm:product-tripleline-highest-squarezero` により、全閉点でC²=D²=CD=DC=0となる。残る最高次対は次の四表示である。独立共通核型は下記の二正常族へ全補完し、双方の全帰属を証明した。他の三入力が未完である。

| 次元 | 表示 |
|---|---|
| 0 | (C,D)=(0,0) |
| 1 | (E01,0) |
| 2 | (E01,E02)、(E02,E12) |

三上三角正則型は、三次平坦式と最高次二三次式の全線型核から二次・定数式を使うと、一次平坦式に−3が残る。非三角化例外型には、全Poisson条件の下で二つの平方式と定数8のBezout恒等式による短い別証明もある。平坦性だけで排除する既存のより強い命題と有限算術証明書は保持する。再現は `python computations/check_product_tripleline_regular_pencil.py --certificates`。線型核・実変換・全係数恒等式を検算し、閉点の分類と固定切片の根基性を区別する。

独立共通核最高次(K,L)=(E02,E12)は [全補完定理](../papers/sections/product_tripleline_common_kernel.tex) `thm:product-tripleline-common-kernel-completion` で処理した。第二pureはdを因子に持ち、B=0と相異なる共点三直線は全係数の矛盾で不可能である。他の既証pure型を除くとB=βd³となり、βp²=4と2×2行列N²=0を得る。実際のsource/target GL2作用を使い、符号を捨てずβ=1,p=2,N=0または6E01へ正常化する。

N≠0の四変数族Φ1は、純粋係数が `1−ε(b+w)³`、`d³+εc³` となる全パラメーターPoisson pencilにより全てC_concへ入る。N=0の六変数族Φ0は全K_sに帰属する（`thm:product-tripleline-kernel-zero-membership`）。全正常形は `eq:product-tripleline-kernel-normal-matrices` のν=0に保持する。点(h,m,r,v,w,z)=(1,2,3,4,5,6)はmixed8・rank4、全Jacobi階数64、群14・群尺度15・族微分付加16である。接次元20との差を局所次元や新成分数の根拠にしない。全行列・全Jacobi・実変換・Poisson pencilを `check_product_tripleline_common_kernel.py --certificates` が再生成する。


Φ0の帰属では、targetの実射影変換の後にmixedを `−Q(a−c,b−d)+J` と書く。Qの二次斉次部は `(x,y)^t(x,y)`、Jは標準交代行列である。標準r行列とCartan外積を同じ移動基底で共役し、`π_s+TU(R_T−H_T)+3T²H_T` のT=0極限を取る。一変数切片 `(m,h,r,z,v,w)=U(−10,−2,4,−4,−8,2)/9` は全K_sに属する。実SL2と相対平行移動で動かした六変数写像はU=1で微分行列式32/9を持つため支配的であり、閉性から全Φ0が帰属する。縮約行列・有限変換式は本文、再現は `check_product_tripleline_kernel_membership.py`。固定パラメーター一点の接空間から帰属を推測したものではない。さらに同時平行移動の二次元安定化群と実微分階数16から、群・尺度の掃引閉包はK_s内の16次元既約部分多様体となる（`cor:product-tripleline-kernel-zero-sweep`）。

次は零・比例・独立共通像の三最高次表示を十行列・八三次式へ代入して全補完を求める。第二pureの10係数を保ち、全rank≤2の既証分類は利用できるが、rank2の外積条件をrank4へ追加しない。

## 純粋三角形の必要十分な有限接続系

第一pureをA=abとした全64混合係数と第二pureの全10係数は、[純粋三角形の還元](../papers/sections/product_triangle_pure_reduction.tex) の thm:product-triangle-pure-finite-reduction により、10個の跡零行列方程式と8個のtarget三次式、すなわち80+80個のscalar生成式へ必要十分に還元される。三つの境界ではそれぞれ、非対数の最高係数をなす二行列の全線型結合が冪零となる。非零空間は一次元二型または二次元五型で覆えるが、行列対の基底変更係数を固定して消してはいけない。

全境界で対数的な場合は、可換二行列と、それらが保存する第二pureという必要十分条件になる。その全解はS∪Z_TT∪Z_TCへ帰属した（thm:product-triangle-log-exhaustive）。可換二平面の五型と各不変三次式を同時にCartan・三角形へ変形し、一生成元の全Jordan型では正則冪零の場合を二次曲線＋割線へ変形する。非半単純・B=0・低Poisson階数も含む。証明は [全対数型の帰属](../papers/sections/product_triangle_log_membership.tex)、再現は `check_product_triangle_log_membership.py`。非対数型も後続の境界分岐と五正常形の解析で全帰属し、`thm:product-triangle-pure-exhaustive` に統括した。有限系の導出自体と、その全閉点の帰属証明は区別する。第一pureの規格化は全体のスカラー倍を伴い、第二pureと混合部分の相対係数は保持する。再現は `check_product_triangle_pure_reduction.py`。

## 両純粋三角形の非Lie支持二成分

六係数の順序を(ab,ac,ad,bc,bd,cd)として、π_t=(ab,2tac+d−c²,tad−cd,−bc,−2bd,−tcd)は全tで大域Poisson、Pf=bd(2tac−c²+2d)である。t≠0でmixed3、左支持〈a∂a,b∂b,∂a〉はLie、右支持〈diag(−1,1,0),diag(1,0,−1),E01+E12〉はLieでない。第一境界a=0だけが非対数的で、両pureは三角形となる。

表示族のG×C*掃引閉包をY_y^△、因子交換をY_x^△とする。t=3で全Jacobi QQ階数68、実族(t,G,scale)の微分階数16、mod101小行列式24/52、整数JD=0を認証し、全概型の一般点が滑らかな16次元成分とした。G軌道だけは14次元、scale添加で15次元なので、単一G軌道閉包とはしない。rank3上の支持のLie閉性が因子交換された二成分と既存Lie支持の成分を区別する。既存非Lie成分Y_x/Y_yとは両pureが三一次式の積となる閉条件で区別する。

証明は [三角形非Lie成分](../papers/sections/product_triangle_nonlie_components.tex)、thm:product-triangle-nonlie-components。再現は `check_product_triangle_nonlie_components.py --certificates`。この明示族の認定は、同じ正則冪零境界を持つ全係数解や、全非対数三角形型の尽性ではない。

## 一境界だけ非対数的な三角形型

A=abでa=0だけが非対数的な場合、U=aA0+P+bQ、V=bHと置くと、[H,A0]=0、[H,P]=P、[H,Q]=Q、および第二pureの四つのLie微分式へ必要十分に還元される。W=〈P,Q〉が二次元、または正則冪零を含む場合の全係数解を尽くした（thm:product-triangle-one-boundary-exhaustive）。Wの抽象的基底変更をsource変換として消さず、順序付き対の係数を保持する。

新しい一般mixed4・rank4・16次元成分はY_x^(△,4),Y_y^(△,4),L_x^△,L_y^△の四つ。代表は本文のρ_x,λ_x、x=2の整数化点で全Jacobi/実族微分68/16、小行列式51/18と31/18、G14・Gscale15・実族16を認証した。Y対は片側支持だけ非Lie、L対は両支持Lieで、導来二平面の共通像・共通核によって交換対を区別する。いずれも両pureが三直線という閉条件を持ち、既知D_x/D_yと異なる。

最小冪零一次元型も非半単純Hを含めて全帰属し、**一境界だけが非対数的な三角形型の全帰属が完了した**（thm:product-triangle-one-boundary-complete）。二次元束・正則一次元束の結果と合わせた尽性である。複数の非対数境界の整合条件は別に残る。原稿は [一境界型の成分](../papers/sections/product_triangle_one_boundary.tex) と [最小一次元型の尽性](../papers/sections/product_triangle_minimal_exhaustion.tex)、再現は check_product_triangle_one_boundary.py と check_product_triangle_minimal.py。

最小冪零境界からの16次元二成分O_y^△、O_x^△は、族

\[
\omega_t=
\bigl(ab,-c(at+c),-2atd-cd+c,-bc,0,-tcd\bigr)
\]

のG×C*掃引閉包と因子交換である（thm:product-triangle-minimal-components）。一般mixed3・rank4、両pure三角形であり、3ω_2における全Jacobi/実族のQQ階数68/16、非零mod101小行列式23/56、G14・Gscale15・実族16を認定した。非Lie支持のLie包絡は4次元である。Lie包絡次元≤4はmixed3の開集合上の閉条件なので、一般包絡5次元のY^△と区別される。他の16次元mixed3/rank4成分は両支持Lie、または一般pureに既約二次因子を持つため相異なる。

P=E01を固定した全gradingは、Pを保つ定数共役により

\[
D(t)=\operatorname{diag}\bigl((t+1)/3,(t-2)/3,(1-2t)/3\bigr),
\quad D(0)+E_{02},\quad D(1)+E_{21}
\]

の半単純族と二つの非半単純型へ還元される。P,Qがともに非零で比例する枝はPfaffian零となる。Q=0の半単純共鳴t=0は、全係数イデアルの二枝からF3またはO_y^△へ入る。t=1は全てrank≤2、他の対角族はF3または既知の二次曲線＋直線型へ入る。非半単純二型は実際のPoisson変形で対角族へ移る。全H、全十係数B、各零枝を保持した証明と計算を上の現行原稿・checkerに集約しており、探索用Python断片を再開の前提としない。

混合階数五の成分P_x^△はp_(1/2)+δ_(1/2)のG×C*軌道閉包、P_y^△は交換である。各16次元・一般rank4、全Jacobi68・群尺度16、minor86/81で一般点の滑らかさを認証した。非零vはsourceのb尺度で同じ軌道となる。両pure三角形で、交換対は第一・第二pureの係数比が三角形の置換で符号しか変わらないことから区別する。混合階数が五でない同次元成分とはmixed階数で区別する。Q対との区別は以下の三境界不変量を使う。証明は [混合階数五と通常交叉](../papers/sections/product_triangle_resonant_crossings.tex)、再現は check_product_triangle_resonant_crossings.py。

## 定数二境界切片と交換不変な共通核成分

A=ab、U=aA0+P、V=bH+Qにおける全Poisson条件は、[P,Q]=0、[Q,A0]=Q、[H,P]=P、[H,A0]=0、L_A0 B=L_H B=0、L_P B=X_A0∧X_P、L_Q B=X_H∧X_Qである。P,Qは可換冪零で、順序付き対の係数を保持して零・比例・正則・共通像・共通核に分ける。PまたはQが零なら全一境界型、独立共通像は全L_y^△、比例最小は全O_x^△へ帰属する。正則対は二次曲線型または実Poisson変形によりV_xへ帰属する（thm:product-triangle-constant-two-boundaries）。

独立共通核P=E01,Q=E21の全解は、分母のない中心化群正常化後、
A0=diag(x,(1−x)/2,(−1−x)/2)+rE20、
H=diag(h,h−1,1−2h)+vE02、
B=−cd+rc/2−vcd²/2+ℓc³となる。残余イデアルは
(r(x−1),r(h−1/3),v(x+1/3),v(h−1),rv,ℓ(x−1),ℓ(h−1),ℓr,ℓv)。
対角枝は全F4、r,v枝はK^△、三次追加枝は二次曲線型の有限閉和へ帰属する。これは全閉点の被覆で、切片の全局所環や全Poissonの交叉構造をこのイデアルだけから同一視しない。

K^△はσ=ω1+c∂b∧∂dのG×C*軌道閉包。16次元・mixed4・rank4・一般点滑らかで、両支持の導来二平面が共通核型である。全Jacobi68・群尺度16、minor92/4を認証した。T(a,b;c,d)=(b/a,1/a;1/d,c/d)に対してT_*(−ι_*σ)=σなので交換不変。一般二境界入力U=aA0+P+bR、V=bH+Q+aSの六行列・六三次式は同じ節に明示する。R,Sがともに非零の場合も含め、この全アフィン入力は帰属済みである。定数部分の証明・再現は [定数二境界](../papers/sections/product_triangle_two_boundaries.tex) と check_product_triangle_two_boundaries.py、全アフィン帰属は [両側交差係数の全帰属](../papers/sections/product_triangle_cross_membership.tex) を参照する。

## 最小定数境界の二つの成分

S=0、Q=E01の片側アフィン切片に、全パラメーターPoisson族Phi_(t,s,r)とPsi_(r,v)を構成した。前者の群・尺度掃引閉包B^△は17次元、後者のPsi_(1,1)の群・尺度軌道閉包D^△は16次元。両者は一般mixed5・rank4・両pure三角形で、各々因子交換不変である。全六係数、交換式、成分性・相異性の証明は [最小定数境界](../papers/sections/product_triangle_minimal_affine.tex) の thm:product-triangle-minimal-affine-components。五つのsource場が全族のmixed≤5を与え、認証点でmixed5、全Jacobi/実微分は67/17・68/16、小行列式62/13・81/43。Dの純粋係数比1は既存P/Qの±1/2、±2と異なる。Bには共通像型の三角形変形Theta_hkも入る（prop:product-triangle-borel-image-bridge）。

A0/Hが共に対角の場合の全P/R/B係数は、零・共鳴を保持した18式へ必要十分に還元される（prop:product-triangle-minimal-affine-diagonal）。その全閉点帰属も thm:product-triangle-minimal-diagonal-exhaustive で完結した。f/g/j非零の三局所化イデアルは定数二境界またはconic割線型へ入り、f=g=j=0の72通りの支持／grading選択から17の最大線型被覆を得る。qのみの交差枝はK_s、(t,h,k)=(5,0,−1)の(r,x)枝はQ_y^△、(3,0,−1)の(p,r)枝はP_y^△へ全六係数で同定する。残る三つの二係数枝と一つの四係数枝には実conic pencilを構成した。零係数は既約族の閉性で含め、17を成分数とは解釈しない。t=0,1の非対角Hと二つの非半単純gradingは次の全帰属定理で処理した。[全対角切片](../papers/sections/product_triangle_minimal_diagonal.tex)、再現は check_product_triangle_minimal_diagonal.py。

<a id="minimal-q"></a>

## 最小Qの全gradingと片側アフィン全切片

**最小Qに関する残部は解決済み。** Q=E01を保つ共役でA0は−D_t、−D_0−E02、−D_1−E21の三型となり、全P/R/B係数を保って全閉点を既知成分へ帰属させた（thm:product-triangle-minimal-affine-exhaustive）。t=0の非対角中心化部分はH20が零かどうか、t=1ではH12の非零性と固有値差で分ける。非半単純な第二型の九式ではq²=y²=0が従うので閉点はq=y=0だが、係数イデアルが根基的とは主張しない。残る四閉点族のうち二族は定数二境界、二族は全係数Poisson変形で対角切片へ入る。

t=0,H20≠0ではH=κE02+E20、B=c(1−κd²)/2、残余条件r(κ−1)(4κ−1)=0という必要十分表示を使う。κ=1/4の族Π_rは、r≠0で

\[
\varphi_r(a,b,c,d)=\left(b,\frac{2a}{r},\frac{2c}{d-2},-\frac{d+2}{d-2}\right),
\qquad-(\varphi_r)_*\Pi_r=\omega_{1/2}+\delta_{1/2}
\]

と全六係数で一致する。従ってP_x^△の稠密G×C*軌道であり、r=0も閉性で同成分に入る。行列代表・逆変換は原稿の lem:product-triangle-minimal-exceptional-orbit に置く。

Q=0は全一境界、Q正則は既証の正則切片へ帰着する。[Q,A0]=Qにより非零Qは正則または最小冪零で尽くされるので、**S=0の片側アフィン切片全体が帰属した**。source交換と全尺度−1によりR=0側も含む（cor:product-triangle-one-affine-exhaustive）。三角形全体、両側交差係数が非零の入力、固定切片の全概型構造はこの結論に含まれない。十分な証明は[共鳴・非半単純型の尽性](../papers/sections/product_triangle_minimal_resonant.tex)、全係数イデアル・三普遍変形・射影同定の再現は `check_product_triangle_minimal_resonant.py`。

## 正則定数境界を持つ片側アフィン切片

A=ab,U=aA0+P+bR,V=bH+Q、Q正則冪零の全補完は、全gradingを共役で処理してA0=diag(−1,0,1),Q=N=E01+E12,H=diag(h,k,−h−k),P=qN²,R=rE01+tE12,B=(2h+k)cd−(h+k)c³となる。残余idealは(k(h+k),r(h−k−1),t(h+1),t(k−1),q(2h+k−1)−r+t)である。q=0の2直線、q≠0の5軌道という完全な閉点分類を与え、全帰属する。全係数消去と枝の証明は [片側アフィン境界](../papers/sections/product_triangle_affine_boundaries.tex)、再現は check_product_triangle_affine_boundaries.py。S=0でQ最小の入力は上の別定理で全帰属している。

Q_x^△の代表はχ=(2ab,2ac+bc²−2cd,4ad+bcd−2d²,−2bc−2c²+2d,−bd−2cd,cd)。全Jacobi68・G尺度16、mixed5、minor39/98。三source境界の法線行列の一般階数は{0,1,2}でP_xの{0,1,1}と異なる。交換Q_yと反対側Pはpure係数比を符号まで取って区別する。残る四軌道のうちζ=(ab,ac+2bd−cd,2ad−d²,2bc−c²+d,bd−cd,−cd)にはζ+ε(−1/2,−1,b−c/2,0,0,0)という大域Poisson直線があり、一般点のpureが二次曲線＋割線となる。既存有限和の閉性で特殊点も帰属する。

## 二重直線の最小境界束と十七次元成分

A=a、U0=M2+bM4が正則冪零を含まない場合、定数target共役とsourceのb平行移動により、0、E10、bE10、E10+bE12、E10+bE20の五入力に還元される。定数・一次の順序を保ち、抽象GL2変更で入れ替えない。U0=0は単純境界a=0の対数性であり、二重境界を含む全対数性と同一視しない。

共通核入力E10+bE20を持つ閉じた六パラメーター族を構成し、代表varpi*=(a,1,b+3ac,c,d+4a,2−2c²)で全Jacobi67・実族群尺度17、交換側も同じ階数を認証した。minorはx側10/15、y側28/83、mixed4のminorは3である。掃引閉包I_xと交換I_yは相異なる17次元成分・一般点滑らかであり、一般pureは二重直線＋別線と被約共点三直線。全族のPfaffianのd係数が−1なので全パラメーターで一般rank4である。N_x^dl/N_y^dlとは一般混合階数4と2によって異なり、他の17次元成分との相異性には一般pure型・混合階数・横断局所環を併用する。全六パラメーター式・完全な証明は [二重直線最小境界](../papers/sections/product_doubleline_minimal.tex)、再現は check_product_doubleline_minimal.py。共通核入力の全補完は次の五族で完了した。共通像と最高次を含む零境界も全帰属済みであり、bE10も全rank2へ帰属した。定数E10も三留数型の全帰属によって完了した。

## 共通核の全補完と共点三直線の十八次元成分

A=a,U0=E10+bE20に対し全64混合＋全10第二pure係数を保持して解いた。全閉点はI、二次曲線接線型C1/C2、追加六パラメーター族S0/S1で尽くされる。全表示・零枝・イデアル所属は [共通核全補完](../papers/sections/product_doubleline_kernel_completion.tex) に置き、check_product_doubleline_kernel_completion.py が全入力から再生成する。二乗の零式から係数を零にする箇所は閉点分類であり、固定切片の概型構造を決定したものではない。

S0/S1はPi_(h,q,z,t)のG×C*掃引閉包C_concへ全帰属する。z=0でS0の部分族、t=0でS1の部分族を含み、各部分族の掃引は17次元。全共通核境界の掃引上界は、第一pureの軌道5、順序付き境界pair軌道6、全切片6から17となるため、部分族が稠密となる。Piの点(3,0,1,1)でJacobi66・実族18、minor4/71、mixed8。一般pureはa(1−tz²a²)とt−c²で、両方とも相異なる共点三直線。同じ滑らかな点を因子交換・射影変換・尺度の合成が固定するのでC_concは交換不変。全共通核入力はI_x、C_conc、既知の二次曲線型の有限和へ帰属済み。

## 共通像の九正常族と全帰属

A=a,U0=E10+bE12の全混合・全第二pure係数を解き、境界を保つ変換と尺度を除いてO(4),L(4),N(3),K(2),K_−(1),K_2(1),K_(1/2)(1),K_(1,0)(3),K_(1,1)(3)の九族で全閉点を覆う。括弧は表示パラメーター数で、掃引成分の次元ではない。全正常形と特殊値の処理は [共通像全補完](../papers/sections/product_doubleline_image_completion.tex)、再現は check_product_doubleline_image_completion.py。

八族の全帰属を決定した（thm:product-doubleline-image-memberships）。Oは双対対角CasimirとJordanian型項の和へ全係数同定し、冪単共役の実多項式縮約からK_veeへ入る。Kは三角形への二次Poisson変形でB^△へ入り、K_(1,0)はK(h,1)の群変換と閉性で同じ成分へ入る。K_2は交換後の正則冪零開切片で、負符号族の被約共点三線と二重線の違いからJへ帰属する。K_(1/2)は実二次曲線変形、L/Nはrank≤2、K_−は接線付き二次曲線型で全帰属する。

最後のK_(1,1)は因子交換後にXi_(u,v,r)=(-r,b+uc+d,vc+r,−c,−b−d,−c)となる。結合剪断でuを消し、r(v+u²/4)≠0の全点はXi0=(-1,b+d,c+1,−c,−b−d,−c)と同じG×C*軌道に入る。全Xi掃引閉包はこの15次元軌道閉包である。Xi0の全接空間21（J63/群尺度15、minor53/8）だけから成分を判定しない。[局所構造ノート](product_local_geometry.md#xi0)の実Poisson曲線でXi0∈B^△を証明したので、B^△の群尺度／交換不変性と閉性からK_(1,1)の全特殊値も同じ成分へ入る。九正常族の全閉点帰属は完了し、この軌道閉包を新成分とは数えない。[八族と一軌道への還元](../papers/sections/product_doubleline_image_membership.tex)・[最後の全係数退化](../papers/sections/product_doubleline_image_final.tex)。

## 共通像O基点の三方向変形と未決の個別同定

Oの基点には、第一pureをa−epsilon a³−2delta a²、第二pureをd²(c+delta)+rho d³へ変える三方向の互換Poisson変形もある。再生成は既存checkerのopen_boundary_deformation()。第二pureは全パラメーターでd²(c+rho d+delta)となり、同次化後も二重直線と相異なる別線である。従って全族の認定済み成分の有限和への帰属は `thm:product-doubleline-pure-exhaustive` から従う。ただしK_veeへの全族包含、または各点を含む具体的な成分の同定は未決であり、O基点のK_vee帰属だけから推測しない。

## 非被約pureの正則冪零境界と全開切片

A=aの全大域混合係数をU=M2+aM0+bM4+a²M6+abM7、V=M3+bM1+aM5+abM6+b²M7と書く。a=0上では

\[
U_0=M_2+bM_4,\qquad V_0=M_3+bM_1+b^2M_7,\qquad [V_0,U_0]=U_0.
\]

従ってtr(U0^j)=0（j=1,2,3）であり、U0の全線型結合は冪零である。U0≡0の対数枝、階数一冪零の枝、正則冪零を含む枝に分かれる。正則冪零が有限点で現れる開部分では、source平行移動と定数target共役でM2=N=E10+E21、M3=H=diag(−1,0,1)とする。[H,N]=Nの全解H+αN+βN²に対し、Nの中心化群がα,βを消す。M0の−E02係数m7が非零なら、source尺度と定数target共役、全体の同時尺度によりm7=−1へ規格化できる。

[正則冪零境界の全開切片](../papers/sections/product_doubleline_regular.tex) の prop:product-doubleline-regular-chart は、固定pure・固定正常化の全Jacobi切片が

\[
\operatorname{Spec}\mathbf C[u,v,w]/(x^2y,xy^2),\qquad
x=u+3v,\quad y=4u-12v+9w^2
\]

であることを証明する。u=m0、v=m37、w=m6であり、全58残存係数から有理数行簡約32変数95式、m7=−1後20変数70式、定数係数の多項式消去後3変数へ進み、最後のイデアルをQQ上のGröbner基底で厳密比較する。変数の除算や一般値への特殊化を用いない。基底・変数順序・全再現規約は本文と `check_product_doubleline_regular.py` に集約した。二枝の交差に埋込み構造があるが、これは固定pure切片であり、全84変数Poisson概型の局所環ではない。

source shear(a,b)↦(a,b+ha)とtarget exp(hN)により、w↦w+2h、u↦u−9h(h+w)/2、v↦v+3h(h+w)/2となる。x,yは保たれ、h=−w/2で二つの全正常族ρ_r^±（u=±3r,v=r,w=0）へ移る。全行列表示と十分性は thm:product-doubleline-regular-open に置く。**負符号族は全rでC、正符号族は全rでJ、共通点ρ0はJ∩Cに属する。従ってm7≠0全開切片はC∪Jへ帰属する。m7=0の五正常族も全て帰属した。従ってこの正則冪零正常化の開閉全切片で帰属が完了した。境界rank1冪零、全対数枝はこの仮定からは結論しない。**

共通点はF=E01−E12、P=E02を用いて

\[
A=a,\qquad U=N+bF+aP,\qquad V=H+2bP,\qquad B=-cd^2
\]

と書ける。Pfaffianは−(bd−1)(2bd²+c²−2d)、mixed rankは4、target支持のLie包絡はsl3である。全Jacobi微分QQ階数64（minor67 mod101）、実G軌道QQ階数15（minor72 mod101）という既存入力も保持する。ρ0からは、sourceが二次曲線＋接線・水平残余が被約既約三次となる実Poisson pencilを作り、Jの唯一の滑らかな点（Jacobi65、minor6）へ移してJ帰属を示す。ρ_1^-からは両pureを二次曲線＋割線にするpencilを作り、mixed8とJacobi67（minor54）でCの唯一の滑らかな点へ入る。ρ_1^-自体もJacobi67（minor41）なので、既約r族全体がCへ入る。証明と方向の全六係数は本文の二つの帰属命題にあり、checkerが独立再生成する。ρ_1^-でG軌道15、r・scale追加後の実微分16であり、新17次元成分を構成したものとは数えない。

正符号族の帰属は prop:product-doubleline-regular-plus-membership で決定した。ρ_1^++tδ_+のt=1点ηは、定数両因子射影変換と尺度で既知最後133族π_s、s=(√2−1)/2へ全六係数で一致する（eq:product-doubleline-plus-J-identity）。ηのJacobi65・minor81とJの次元19により唯一の通過成分Jを得て、pencil全体がJへ入る。さらにgλ=(λ³a,λ²b;c/λ,d/λ²)に対し λ^−2(gλ)_*ρ_r^+=ρ_(r/λ²)^+ であり、非零rは一つのG×C*軌道となる。閉性でr=0も含む。ρ0の一点帰属や、ηのPfaffianがLQに分かれることだけから帰属を推定していない。

m7=0の全閉点では、境界の冪零性とJacobi帰結からm4=m6=m47=0、続くm34²=0からm34=0となる。同じ全係数消去で重みm1/m0=−1,2,0の三枝へ分かれ、非零重み二族と重み零三族の全五正常族を得る（thm:product-doubleline-triangular-closed）。五族の全帰属先は順にY_y^△、L_TC、G_x、B_x、Cである。第四族 τ(0,−κh,κ,ζ,(ζ−κ)h,−3κh²/4,ζh) の全B_x帰属は prop:product-doubleline-triangular-fourth-membership、第五族 τ(0,α,0,0,β,γ,β−4α) の全C帰属は prop:product-doubleline-triangular-fifth-membership で証明した。これは全閉点の尽性であり、冪零係数を消した切片概型の同型や被約性を主張しない。

第四族は定数source剪断とtarget exp(zN)でh→h+2zとでき、h=0、κ≠0の部分をsource尺度と全体尺度でk=ζ/κの正常族q_kへ移す。全(k,t)の二次Poisson変形Ξ_(k,t)は、全パラメーターで左mixed支持が〈a∂a−b∂b,b∂a,∂a,∂b〉に含まれるためmixed≤4である。(k,t)=(2,1/2)では全Jacobi67・実微分17・JD=0、小行列式100/52、mixed4の小行列式98で、両pureが滑らかな二次曲線＋割線となる。従って掃引閉包自体が一般mixed4の17次元成分であり、既知分類から候補B_x/B_yだけが残る。一般左支持のHeisenberg商上の固有値(2,−1)によってB_xと同定する。境界点のmixed4だけから一般mixed8成分を除外したり、Lie型の重根条件を境界に延長したりしない。t=0と元の三パラメーター空間の閉性から全第四族へ戻す。

第五族のC帰属では、α≠0の開集合を定数source剪断・target exp(zN)（z=−γ/(3α)）でγ=0とし、source尺度と全体尺度でk=β/αの一パラメーター族θ_kへ移す。全(k,t)の実三次Poisson族Θ_(k,t)を構成し、Θ_(k,0)=θ_k、Θ_(1,1)で全Jacobi67・minor16、mixed8・det98304、両pureは滑らかな二次曲線と割線を持つ。既知分類と滑らかな通過成分の一意性からΘ_(1,1)はCだけに属し、既約なパラメーター平面全体がCへ入る。さらに元の三パラメーター空間の閉性でα=0も含める。Jacobi65となる第五族自体の一点から通過成分を推定する論法ではない。

G_xの六係数は (a,1,aα+bκ+(1+aκ+bσ)c,c,aγ−b(2α+δ)+(aδ−bκ)c+2d,−σc³/3−κc²−αc+γ/3)。全五パラメーターでJacobi零、Pfaffianは c²−2d+b(σc²+2κc+2α+δ)−a(σc³/3+δc+2γ/3)。点(σ,α,κ,γ,δ)=(3,1,2,4,5)で全Jacobi66・群＋実族＋尺度18、minor78/97、G16、mixed4を厳密認証した。一般第一pureは非被約二重線＋別線、一般第二pureは被約共点三線（認証点のbinary cubic判別式−160/3）なので因子交換G_yとは相異なる。新二成分は各18次元、一般滑らか・rank4。target Lie包絡は〈N,H,E20,E21〉の4次元である。source支持は二平行移動と線型場X=[[α,κ],[γ,−2α−δ]]、Y=[[κ,σ],[δ,−κ]]からなり、認証点ではX,Y,[X,Y],[Y,[X,Y]]がgl2を張るため、generic source Lie包絡はaff2の6次元である。証明は [三角閉切片と二成分](../papers/sections/product_doubleline_triangular.tex)、再現は `check_product_doubleline_triangular.py --certificates`。

共通点ρ0の軌道横断五方向の二次障害ideal `z4(z0,z2,z3)` は、全局所環が未決である点の再開用入力として保持する。全84座標は `check_product_doubleline_regular.py --research-inputs` から再生成できる。正符号族の帰属を支えるδ_+・定数変換・全r恒等式は同checkerの既定実行へ組み込み、探索pickleを必要としない。

A=B=1の全64混合Jacobiは160式であり、1138単項式の係数行列はQQ上でrank160となる。次数二単項式を先に置く行簡約から一次式は出ない。これはその係数行空間による短縮の限界であり、より高次数のイデアル計算で一次帰結が出ないという主張ではない。非被約pureの既存最高次分類はrank2の外積条件を用いるため、今回のrank4への一般化には別の構造還元が必要である。

## 零境界の全半単純アフィン切片

A=a、U0=0、M6=M7=0でD=M0半単純（零行列を含む）なら、全閉点は認定済み成分へ帰属する（thm:product-doubleline-log-all-semisimple）。平坦性[D,C]=H、[D,H]=[D,P]=0からH=0となる。正則ならC/PはCartan、残余JacobiでPとDが比例し、source剪断とY_e=(1+eb)∂bの実三角形変形によりS∪Z_TT∪Z_TCへ入る。非正則非零ではD=λc∂c、B=cq(d)、C/Pのd成分をf/gとしてfq′−qf′=0、qg′−gq′=λgへ還元する。g=0は同じ三角形変形、g≠0はqの判別式λ²≠0からBをρcdへ移し、g定数またはg∝d²という全一境界三角形型へ帰着する。D=0ではU=0,V=C+aP、L_CB=L_PB=0だが[C,P]=0は一般に不要。可換ならsource共通像二平面とpureを同時Cartan変形し、非可換の場合はBの曲線型で分ける。B=0、被約既約、滑らかな二次曲線＋直線は既存全帰属を用い、三角形／相異なる共点三線の安定化は可換、三重線はN^ham、二重線＋別線はN^dlに入る。全十B係数・零係数・共鳴を保持する。非半単純Dの全三型も下記の定理で帰属済みであり、最高次を含む零境界の全補完も上記の有限還元と帰属で完了している。[正則の場合](../papers/sections/product_doubleline_log_affine.tex)・[全半単純の場合](../papers/sections/product_doubleline_log_semisimple.tex)、再現は check_product_doubleline_log_affine.py と check_product_doubleline_log_semisimple.py。


<a id="doubleline-minimal-residue"></a>

## 零境界の最小留数：全帰属と共鳴成分

A=a、U0=0、M6=M7=0ではU=aD,V=C+bH+aPであり、平坦性は[D,C]=H,[D,H]=[D,P]=0。全半単純留数に加えて、非零半単純部を持つ非半単純型と正則冪零型も全帰属した。前者はD=c∂c+∂d、後者はD=∂c+c∂dへ正常化できる。source剪断b↦b−paでP=p(D−H)を消し、残る非可換枝にAε=a(1+εb)という実際の三角形Poisson変形を構成した。ε≠0では二つの境界が対数的なので、全一境界定理と閉性が帰属を与える。全式と十分な証明は[全Jordan還元](../papers/sections/product_doubleline_log_general.tex)の thm:product-doubleline-log-mixed-Jordan / thm:product-doubleline-log-regular-nilpotent、再現は `check_product_doubleline_log_general.py`。

**D=∂dの全閉点の帰属も完了している。** 必要十分式と、その全分岐の帰属先を再利用できる形で保持する。

\[
\begin{gathered}
Q=q_0+q_1c+q_2c^2,\quad R=r_0+r_1c,\quad L=\ell+q_2c,\\
T=t_0+t_1c,\quad W=w_0+w_1c,\quad B=\sum_{i=0}^3\beta_i c^i.
\end{gathered}
\]

全解はC=(Q+νd)∂c+(R+Ld)∂d、H=−ν∂c−L∂d、P=T∂c+W∂dと、次の三恒等式に必要十分である（prop:product-doubleline-log-minimal-equations）。

\[
\nu B'=0,\qquad
QB'-(Q'+L)B-QL+\nu R=0,\qquad
TB'-T'B+\nu W-(1+L)T=0.
\]

六係数は(a,0,a,Q+ν(d−b)+aT,R+L(d−b)+aW,B)、Pfaffianはa(B+Q+ν(d−b)+aT)。従ってν=0,T=0,B+Q=0という全rank≤2範囲は既帰属である。ν=0,Q=L=T=0は全N_y^dlへ帰属する。またF=B+Qの二変数三次同次化が三つの相異なる一次因子を持つ場合は、P¹上の三点の安定化からQ=L=T=0が強制される。ここで被約性を調べるのは**BだけでなくF=B+Q**である。

### 非零横断係数の全帰属

ν≠0ではB=β、Q=q0+q1c、L=ℓ、T=t0+t1cであり、R,Wは三恒等式から一意に決まる。射影変換

\[
(a,b,c,d)\longmapsto(a,\nu b-t_0a,c,\nu d+q_1c+q_0+\beta)
\]

と全体のν⁻¹倍により、μ=q1+ℓ,t=t1として

\[
(a,0,a,d-b-\beta+tac,\mu(d-b)+ta((\mu+1)c+\beta),\beta)
\]

へ移る。ν以外の係数を割らない。この正常形は、第一pureをa(1+tεa)へ動かす四パラメーターPoisson族のε=0であり、全点が **C_x^tr** に入る。C_x^trと交換C_y^trは17次元・一般mixed4・一般rank4・一般滑らかで、一般pureは共点三直線／三重直線となる。証明と実族の全六係数は[非零横断係数](../papers/sections/product_doubleline_log_nonzero.tex)の thm:product-doubleline-log-nonzero-components / cor:product-doubleline-log-nonzero-exhaustive、再現は `check_product_doubleline_log_nonzero.py`。

### ν=0,T=0の全帰属と四つの一般二重成分

F=B+Qと置くと残る式はQF′=(Q′+L)Fである。重根を持つFのaffine正常形はfc³,fc²(c−1),fc²,fc,f（f≠0）の五つ。最初の二族

\[
\begin{array}{c|c|c}
F&Q&L\\\hline
fc^3&uc+vc^2&2u+vc\\
fc^2(c-1)&kc(c-1)&k(c-1)
\end{array}
\]

に任意一次式R,Wを加えた六係数(a,0,a,Q,R+L(d−b)+aW,F−Q)の群・尺度掃引閉包を **E_x^tr、E_x^dl** とする。その交換と合わせて四つの新しい17次元・一般mixed3・一般rank4成分であり、一般全完備局所環はC[[s1,…,s17,z]]/(z²)。一般二重構造は稠密実族上の普遍横断方向によって証明し、単一点の接空間増大から推測していない。

低次数の三族も、この二族の明示的な多項式変形の極限へ入る。F=0,T=0はrank≤2、Fの同次化が被約ならQ=L=0でN_y^dlへ入るので、**ν=0,T=0の全点の帰属は完了**した。十分な証明と全変形式は[ν=0の分類と一般二重成分](../papers/sections/product_doubleline_log_minimal.tex)の thm:product-doubleline-log-minimal-four-components / cor:product-doubleline-log-minimal-zero-T-membership、再現は `check_product_doubleline_log_minimal.py`。

### ν=0,T≠0の四入力の全帰属

R=r0+r1c、W=w0+w1cは以下の全てで自由とし、六係数は(a,0,a,Q+aT,R+L(d−b)+aW,B)。cのaffine変換後、入力は次の四行で尽くされる。τ≠0とし、最初の二行ではf≠0。表示した自由係数の零値・例外値を含む全閉点で、表の帰属が成立する。

| F | Q | L | B | T | 帰属先 |
|---|---|---|---|---|---|
| fc | (f−1)c | 0 | c | τ | Q_x^(3) |
| f | u+c | −1 | f−u−c | τ(c+u−f) | Q_x^(3) |
| 0、T定数 | u+vc | −1−v | −u−vc | τ | Q_x^(4) |
| 0、T非定数 | kc | −1 | −kc | τc | E_y^dl |

Q_x^(3)はΛ_(h,e)=(a+ea²,0,a,1+c+ac,b−d+a(1+hc),−c)の群・尺度掃引閉包であり、Q_x^(4)は[零F共鳴の全八パラメーター族](../papers/sections/product_doubleline_resonance_zero.tex)の掃引閉包である。交換対を含む四成分はいずれも17次元・一般mixed3・一般rank4。x側の一般pureは被約共点三直線／二重直線＋別線であり、上添字3、4は一般横断環の長さを表す。全局所環と相異性は[局所構造ノート](product_local_geometry.md#resonance-length-three-four)から原稿へ進む。第一・第二行は同じ長さ三成分であり、別々の成分として数えない。

第一行は全パラメーターPoisson pencilを作り、稠密開集合上のsource反転とtargetアフィン変換でΛへ同定する。第二行も定数の両射影変換でΛ_(h,0)へ移る。第三行は長さ四の定義族のε=0そのもの。第四行はk≠0で因子交換・尺度−1/k・target変換(c,d)↦(c/(k+τc),kd/(k+τc))を用い、T'=0かつF'=τc²(1−τc)/kのE_x^dlへ移し、k=0は閉性で含める。十分な証明と例外値の扱いは[線型F](../papers/sections/product_doubleline_resonance_linear.tex)、[定数Fと長さ三](../papers/sections/product_doubleline_resonance_constant.tex)、[零Fと長さ四](../papers/sections/product_doubleline_resonance_zero.tex)。対応する同名の `check_product_doubleline_resonance_*.py` が全係数恒等式と必要な厳密証明書を再生成する。

Pfaffianの分離性は帰属判定の障害として有効である。E^tr/E^dl族とQ^(4)族では両因子に関して分離する閉条件が成立するが、Λの一般Pfaffianはa(1+(1−e)ac)で分離しない。従って重根型の近さだけでこれらを同じ成分へ帰属させることはできない。

固定切片の冪零構造、各共鳴族のε=0境界自身の全局所環、C^tr境界の全局所環は別の課題である。全成分の下界は106で、全体の尽性と文献上の新規性は未確定。次の主分類入力は[三角形の三非対数境界](#triangle-next)へ進む。
