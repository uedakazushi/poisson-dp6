# 四次元積：三直線・非被約pureの境界入力

2026-12-08 / v0.43。未完の主分類を再開するための入力を先頭に置き、帰属済みの切片を後にまとめる。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

<a id="minimal-q"></a>

## 最初に再開する入力：最小Qの未帰属一軌道

**状態：正常化と全係数条件は証明済み、以下の一軌道の成分帰属は未確認。** 第一pureを A=ab とし、片側アフィン入力を

\[
 U=aA_0+P+bR,\qquad V=bH+Q,\qquad Q=E_{01}
\]

と書く。最小Qの非対角中心化部分 t=0、H20≠0 の未決代表は κ=1/4、r=1 である。既証の表示へ代入すれば

\[
\begin{gathered}
 A_0=\operatorname{diag}(-1,2,-1)/3,\quad
 H=E_{02}/4+E_{20},\quad P=E_{01}/2+E_{21},\\
 R=-\operatorname{diag}(1,0,-1)/4+E_{02}/8-E_{20}/2,
 \qquad B=\frac c2\left(1-\frac{d^2}{4}\right)
\end{gathered}
\]

となる。行列場と六係数の変換規約は[最小定数境界](../papers/sections/product_triangle_minimal_affine.tex)、全係数還元は[全対角切片と非対角の還元](../papers/sections/product_triangle_minimal_diagonal.tex)の `prop:product-triangle-minimal-zero-centralizer-reduction` にある。

再開時は `computations/check_product_triangle_minimal_diagonal.py` の `resonant_zero_centralizer()` でこの入力と残余イデアルを再生成する。次の達成点は、全係数の射影同定、実際の大域Poisson変形と閉性、または実族と全Jacobi微分による新成分認定のいずれかで、この一軌道の帰属を決めることである。支持型や一点の接空間だけで帰属を推定しない。

非対角部分の再開入力として、t=0、H20≠0ではA0/Qを保つ共役によりH=κE02+E20、B=c(1−κd²)/2へ移る。全条件はP=r((2κ+1)E01/3+E21)、R=r(κ−1)(2diag(1,0,−1)−E02+4E20)/6、およびr(κ−1)(4κ−1)=0に必要十分であり、全イデアル等号を検証済み。r=0またはκ=1はR=0で既帰属。κ=1/4,r≠0はa↦a/rでr=1の一軌道へ還元するが、帰属は未確認。次はこの一軌道とH20=0の非対角部分を扱う。証明・再現は同節の prop:product-triangle-minimal-zero-centralizer-reduction と同checker。

<a id="doubleline-next"></a>

## 入力を広げる順序と完了範囲

| 対象 | 完了した範囲 | 次に保持すべき入力 |
|---|---|---|
| 三角形 A=ab | 全対数、全一境界、定数二境界 R=S=0、S=0かつQ正則、Q最小でA0/Hが共に対角の全切片 | 最小Qの t=0,1 の非対角Hと二つの非半単純grading、その後 R,S が共に非零の順序付き四係数 |
| 二重直線 A=a | 正則冪零正常化の開閉切片、独立共通核・共通像の全補完 | 定数最小 E10、一次最小 bE10、零境界の残部 |
| 零境界 U0=0 | 最高次 M6=M7=0、D半単純。D=0、零pure、全共鳴を含む | 非半単純Dと最高次 M6/M7 非零 |
| 共点・三重直線 | 一般二重成分N^ham/N^dlと利用可能な帰属 | この純粋型全体の尽性。rank2で用いた外積条件をrank4へ流用しない |

Xi0の共通像帰属は完了している。残る局所枝・冪零層は[局所構造ノート](product_local_geometry.md#xi0)、一般純混合支持は[純混合ノート](product_pure_zero.md#general-support)へ分ける。以下は境界型を選んで再開するための既存表示・障害・証明の入口である。

## 純粋三角形の必要十分な有限接続系

第一pureをA=abとした全64混合係数と第二pureの全10係数は、[純粋三角形の還元](../papers/sections/product_triangle_pure_reduction.tex) の thm:product-triangle-pure-finite-reduction により、10個の跡零行列方程式と8個のtarget三次式、すなわち80+80個のscalar生成式へ必要十分に還元される。三つの境界ではそれぞれ、非対数の最高係数をなす二行列の全線型結合が冪零となる。非零空間は一次元二型または二次元五型で覆えるが、行列対の基底変更係数を固定して消してはいけない。

全境界で対数的な場合は、可換二行列と、それらが保存する第二pureという必要十分条件になる。その全解はS∪Z_TT∪Z_TCへ帰属した（thm:product-triangle-log-exhaustive）。可換二平面の五型と各不変三次式を同時にCartan・三角形へ変形し、一生成元の全Jordan型では正則冪零の場合を二次曲線＋割線へ変形する。非半単純・B=0・低Poisson階数も含む。証明は [全対数型の帰属](../papers/sections/product_triangle_log_membership.tex)、再現は `check_product_triangle_log_membership.py`。非対数型の全解・全成分帰属は未完であり、この有限系を三角形型全体の全帰属と呼ばない。第一pureの規格化は全体のスカラー倍を伴い、第二pureと混合部分の相対係数は保持する。再現は `check_product_triangle_pure_reduction.py`。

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

K^△はσ=ω1+c∂b∧∂dのG×C*軌道閉包。16次元・mixed4・rank4・一般点滑らかで、両支持の導来二平面が共通核型である。全Jacobi68・群尺度16、minor92/4を認証した。T(a,b;c,d)=(b/a,1/a;1/d,c/d)に対してT_*(−ι_*σ)=σなので交換不変。一般二境界入力U=aA0+P+bR、V=bH+Q+aSの六行列・六三次式は同じ節に明示したが、R=S=0に加え、下記のS=0・Q正則の全切片も帰属済み。残る入力はS=0・Q最小と、R,Sが共に非零の系である。証明・再現は [定数二境界](../papers/sections/product_triangle_two_boundaries.tex) と check_product_triangle_two_boundaries.py。

## 最小定数境界の二つの成分

S=0、Q=E01の片側アフィン切片に、全パラメーターPoisson族Phi_(t,s,r)とPsi_(r,v)を構成した。前者の群・尺度掃引閉包B^△は17次元、後者のPsi_(1,1)の群・尺度軌道閉包D^△は16次元。両者は一般mixed5・rank4・両pure三角形で、各々因子交換不変である。全六係数、交換式、成分性・相異性の証明は [最小定数境界](../papers/sections/product_triangle_minimal_affine.tex) の thm:product-triangle-minimal-affine-components。五つのsource場が全族のmixed≤5を与え、認証点でmixed5、全Jacobi/実微分は67/17・68/16、小行列式62/13・81/43。Dの純粋係数比1は既存P/Qの±1/2、±2と異なる。Bには共通像型の三角形変形Theta_hkも入る（prop:product-triangle-borel-image-bridge）。

A0/Hが共に対角の場合の全P/R/B係数は、零・共鳴を保持した18式へ必要十分に還元される（prop:product-triangle-minimal-affine-diagonal）。その全閉点帰属も thm:product-triangle-minimal-diagonal-exhaustive で完結した。f/g/j非零の三局所化イデアルは定数二境界またはconic割線型へ入り、f=g=j=0の72通りの支持／grading選択から17の最大線型被覆を得る。qのみの交差枝はK_s、(t,h,k)=(5,0,−1)の(r,x)枝はQ_y^△、(3,0,−1)の(p,r)枝はP_y^△へ全六係数で同定する。残る三つの二係数枝と一つの四係数枝には実conic pencilを構成した。零係数は既約族の閉性で含め、17を成分数とは解釈しない。t=0,1の非対角Hと二つの非半単純gradingは残る。[全対角切片](../papers/sections/product_triangle_minimal_diagonal.tex)、再現は check_product_triangle_minimal_diagonal.py。

## 正則定数境界を持つ片側アフィン切片

A=ab,U=aA0+P+bR,V=bH+Q、Q正則冪零の全補完は、全gradingを共役で処理してA0=diag(−1,0,1),Q=N=E01+E12,H=diag(h,k,−h−k),P=qN²,R=rE01+tE12,B=(2h+k)cd−(h+k)c³となる。残余idealは(k(h+k),r(h−k−1),t(h+1),t(k−1),q(2h+k−1)−r+t)である。q=0の2直線、q≠0の5軌道という完全な閉点分類を与え、全帰属する。全係数消去と枝の証明は [片側アフィン境界](../papers/sections/product_triangle_affine_boundaries.tex)、再現は check_product_triangle_affine_boundaries.py。S=0でQ最小の入力はこの結果に含まれない。

Q_x^△の代表はχ=(2ab,2ac+bc²−2cd,4ad+bcd−2d²,−2bc−2c²+2d,−bd−2cd,cd)。全Jacobi68・G尺度16、mixed5、minor39/98。三source境界の法線行列の一般階数は{0,1,2}でP_xの{0,1,1}と異なる。交換Q_yと反対側Pはpure係数比を符号まで取って区別する。残る四軌道のうちζ=(ab,ac+2bd−cd,2ad−d²,2bc−c²+d,bd−cd,−cd)にはζ+ε(−1/2,−1,b−c/2,0,0,0)という大域Poisson直線があり、一般点のpureが二次曲線＋割線となる。既存有限和の閉性で特殊点も帰属する。

## 二重直線の最小境界束と十七次元成分

A=a、U0=M2+bM4が正則冪零を含まない場合、定数target共役とsourceのb平行移動により、0、E10、bE10、E10+bE12、E10+bE20の五入力に還元される。定数・一次の順序を保ち、抽象GL2変更で入れ替えない。U0=0は単純境界a=0の対数性であり、二重境界を含む全対数性と同一視しない。

共通核入力E10+bE20を持つ閉じた六パラメーター族を構成し、代表varpi*=(a,1,b+3ac,c,d+4a,2−2c²)で全Jacobi67・実族群尺度17、交換側も同じ階数を認証した。minorはx側10/15、y側28/83、mixed4のminorは3である。掃引閉包I_xと交換I_yは相異なる17次元成分・一般点滑らかであり、一般pureは二重直線＋別線と被約共点三直線。全族のPfaffianのd係数が−1なので全パラメーターで一般rank4である。N_x^dl/N_y^dlとは一般混合階数4と2によって異なり、その他の17次元成分とは一般の両pureが被約かどうかによって異なる。全六パラメーター式・完全な証明は [二重直線最小境界](../papers/sections/product_doubleline_minimal.tex)、再現は check_product_doubleline_minimal.py。共通核入力の全補完は次の五族で完了した。共通像の正常族は後続節、残る三入力は未完である。

## 共通核の全補完と共点三直線の十八次元成分

A=a,U0=E10+bE20に対し全64混合＋全10第二pure係数を保持して解いた。全閉点はI、二次曲線接線型C1/C2、追加六パラメーター族S0/S1で尽くされる。全表示・零枝・イデアル所属は [共通核全補完](../papers/sections/product_doubleline_kernel_completion.tex) に置き、check_product_doubleline_kernel_completion.py が全入力から再生成する。二乗の零式から係数を零にする箇所は閉点分類であり、固定切片の概型構造を決定したものではない。

S0/S1はPi_(h,q,z,t)のG×C*掃引閉包C_concへ全帰属する。z=0でS0の部分族、t=0でS1の部分族を含み、各部分族の掃引は17次元。全共通核境界の掃引上界は、第一pureの軌道5、順序付き境界pair軌道6、全切片6から17となるため、部分族が稠密となる。Piの点(3,0,1,1)でJacobi66・実族18、minor4/71、mixed8。一般pureはa(1−tz²a²)とt−c²で、両方とも相異なる共点三直線。同じ滑らかな点を因子交換・射影変換・尺度の合成が固定するのでC_concは交換不変。全共通核入力はI_x、C_conc、既知の二次曲線型の有限和へ帰属済み。

## 共通像の九正常族と全帰属

A=a,U0=E10+bE12の全混合・全第二pure係数を解き、境界を保つ変換と尺度を除いてO(4),L(4),N(3),K(2),K_−(1),K_2(1),K_(1/2)(1),K_(1,0)(3),K_(1,1)(3)の九族で全閉点を覆う。括弧は表示パラメーター数で、掃引成分の次元ではない。全正常形と特殊値の処理は [共通像全補完](../papers/sections/product_doubleline_image_completion.tex)、再現は check_product_doubleline_image_completion.py。

八族の全帰属を決定した（thm:product-doubleline-image-memberships）。Oは双対対角CasimirとJordanian型項の和へ全係数同定し、冪単共役の実多項式縮約からK_veeへ入る。Kは三角形への二次Poisson変形でB^△へ入り、K_(1,0)はK(h,1)の群変換と閉性で同じ成分へ入る。K_2は交換後の正則冪零開切片で、負符号族の被約共点三線と二重線の違いからJへ帰属する。K_(1/2)は実二次曲線変形、L/Nはrank≤2、K_−は接線付き二次曲線型で全帰属する。

最後のK_(1,1)は因子交換後にXi_(u,v,r)=(-r,b+uc+d,vc+r,−c,−b−d,−c)となる。結合剪断でuを消し、r(v+u²/4)≠0の全点はXi0=(-1,b+d,c+1,−c,−b−d,−c)と同じG×C*軌道に入る。全Xi掃引閉包はこの15次元軌道閉包である。Xi0の全接空間21（J63/群尺度15、minor53/8）だけから成分を判定しない。[局所構造ノート](product_local_geometry.md#xi0)の実Poisson曲線でXi0∈B^△を証明したので、B^△の群尺度／交換不変性と閉性からK_(1,1)の全特殊値も同じ成分へ入る。九正常族の全閉点帰属は完了し、この軌道閉包を新成分とは数えない。[八族と一軌道への還元](../papers/sections/product_doubleline_image_membership.tex)・[最後の全係数退化](../papers/sections/product_doubleline_image_final.tex)。

## 共通像O基点の補助的な未決変形

Oの基点には、第一pureをa−epsilon a³−2delta a²、第二pureをd²(c+delta)+rho d³へ変える三方向の互換Poisson変形もある。再生成は既存checkerのopen_boundary_deformation()。O基点のK_vee帰属だけではこの三変数変形全体の帰属を決めないため、その比較は補助的な未解決課題として保持する。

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

A=a、U0=0、M6=M7=0でD=M0半単純（零行列を含む）なら、全閉点は認定済み成分へ帰属する（thm:product-doubleline-log-all-semisimple）。平坦性[D,C]=H、[D,H]=[D,P]=0からH=0となる。正則ならC/PはCartan、残余JacobiでPとDが比例し、source剪断とY_e=(1+eb)∂bの実三角形変形によりS∪Z_TT∪Z_TCへ入る。非正則非零ではD=λc∂c、B=cq(d)、C/Pのd成分をf/gとしてfq′−qf′=0、qg′−gq′=λgへ還元する。g=0は同じ三角形変形、g≠0はqの判別式λ²≠0からBをρcdへ移し、g定数またはg∝d²という全一境界三角形型へ帰着する。D=0ではU=0,V=C+aP、L_CB=L_PB=0だが[C,P]=0は一般に不要。可換ならsource共通像二平面とpureを同時Cartan変形し、非可換の場合はBの曲線型で分ける。B=0、被約既約、滑らかな二次曲線＋直線は既存全帰属を用い、三角形／相異なる共点三線の安定化は可換、三重線はN^ham、二重線＋別線はN^dlに入る。全十B係数・零係数・共鳴を保持する。残るのは非半単純Dと最高次M6/M7非零である。[正則の場合](../papers/sections/product_doubleline_log_affine.tex)・[全半単純の場合](../papers/sections/product_doubleline_log_semisimple.tex)、再現は check_product_doubleline_log_affine.py と check_product_doubleline_log_semisimple.py。
