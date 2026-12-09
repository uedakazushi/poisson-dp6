# 四次元積：純混合部分概型と一般支持

2026-12-10 / v0.58。固定pure零の部分概型P0を、全Poisson概型の成分数と分けて扱う。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

## 次に使う入力

P0は少なくともM、P0_2、P0_4、P0_8の四成分を持つが、全体の尽性は未証明である。mixed≤3の一般rank4層と、片側が所定のembedded aff1⊕aff1であるmixed4は帰属済み。次は[括弧像・外積核の必要十分条件](#general-support)と余次元一の括弧像障害から、残る支持型を扱う。mixed6の括弧像が不足する側は最大放物型に限られ、その全テンソルはMへ帰属済み。mixed7では最小冪零の跡直交元は排除され、Z²≠0が必要である。Z自身の冪零性は仮定しない。mixed5/6/7の実例があるので、その層を空として除かない。一方だけpure零のco-Higgs再記述と、両pure零の全支持問題も区別する。

## 三一次式の積または零の純粋成分を持つ階数四への着手

全rank2、被約既約純粋曲線、滑らかな二次曲線＋直線、二重直線＋別線、および三角形の純粋型は帰属済みである。未知成分の探索は一般rank4・非SNCで、各pureが零・相異なる共点三直線・三重直線のいずれかとなる範囲に限る（cor:product-remaining-pure-three-types）。A=0の場合、R=ΣX_i⊗M_iを自明rank3束上のco-Higgs場Φと見ると、Jacobiの双次数(2,1)は[Φ,Φ]=0である。残る(1,2)成分は[R,B]+[R,R]_(1,2)/2=0。これはJacobi式を型別に分けた必要十分な再記述であり、co-Higgs場を分類できたという主張ではない。Rを固定すると後者はBの十係数に関する線型条件なので、積分可能なRの型ごとに解く入口となる。A=0で一般Poisson階数4なら、一般点における混合部分の2×2評価行列R_evalは階数2である。これは8×8係数行列の混合階数とも、全ての点で階数2という主張とも異なる。

この区別はPfaffianの恒等式 Pf(π)=−det(R_eval) から直接分かる。例えば A=B=0、R=ac ∂a∧∂c+bd ∂b∧∂d は、可換な大域対角場から作るPoisson構造で、一般Poisson階数は4である一方、a=b=0では混合評価が零となる。従って一般点の階数条件を全点の条件へ強めて支持を排除してはいけない。この例・訂正は再開ノートの評価階数の説明に関するもので、既証の成分帰属や三角形尽性の仮定を変更しない。

この方法の先行文献候補はRayan, Constructing co-Higgs bundles on CP², arXiv:1309.7014（原著abstract確認）。同論文の中心はSchwarzenbergerのrank2束であり、本研究の自明rank3束に直接の分類定理を与えるとは確認していない。rank2 co-Higgsから射影束Poissonを作る一般構成と、今回のrank3・追加純粋Bの適合条件を区別する。一方pure零の全分類と、以下の両pure零・mixed3の有限正常形は別の範囲である。

## 三角形二成分F3/F4とSS型の全局所通常交叉

E_x=a∂a+b∂b、E_y=c∂c+d∂dとし、π0=(λac+μbd)∂ac+κE_x∧E_y、Δx=ab∂ab+bc∂bc、Δy=cd∂cd−ad∂ad、Θ=(bE_x)∧(dE_y)を用いる。六パラメーター線型族Π=π0+uΔx+vΔy+wΘの全Jacobi係数イデアルは正確に(w(u−v))である。w=0とu=vのG掃引閉包をF3/F4とすると、一般mixed階数3/4、一般Poisson階数4、両pure三角形であり、各成分は因子交換不変である。

両族の整数点で全Jacobi階数67と実族微分17が相補となり、成分性・全概型での一般滑らかさを証明する。mod101小行列式はF3が39/84、F4が15/82。F3は他の17次元成分と一般mixed階数で異なり、F4はmixed4のB/Vと両pureが三一次式の積である閉条件により異なる。証明は [SS型の二成分](../papers/sections/product_puremixed_ss.tex)、thm:product-puremixed-ss-components。

共通点π*=π0(2,3,5)ではJ66、実node族の全微分18、非零二次障害の添加後67を確認し、小行列式は10/16/97 mod101である。実族から全完備局所環への接空間同型により、18変数の残余イデアルIは(w(u−v))に含まれる。非零二次障害からIに次数2元があり、単元を除いて同生成元を含むためI=(w(u−v))となる。従って全局所環はC[[t1,…,t16,r,s]]/(rs)、通過成分は正確F3/F4で、交叉はこの点の近傍で滑らかな16次元である。同結論は一般SS点に成立する。特殊SS点や全交叉の構造は未完。再現は `check_product_puremixed_ss.py`（`--certificates`で小行列式添字）。

## 両pure零・mixed3の四支持と八正常族

A=B=0、mixed rank3、一般Poisson階数4の全構造は [純混合階数三](../papers/sections/product_puremixed_rankthree.tex) の thm:product-puremixed-rankthree-normalforms により八正常族へ還元される。左右支持U,VはともにLie部分代数で導来次元1となり、射影場の外積が零となる一意な二平面Wと一次元中心Zを持つ。定数射影変換による支持の四型をn,a,b,sとすると、Z⊂Wなのはn,a、Z⊄Wなのはb,sである。

{n,a}²の四組では、本文の順序付き基底で係数行列は

\[
\begin{pmatrix}\alpha&\beta&\tau\\
\gamma&\delta&0\\ \sigma&0&0\end{pmatrix},
\qquad \tau\delta\sigma\ne0
\]

となる。{b,s}²の四組ではdiag([[α,β],[γ,δ]],ζ)、ζ(αδ−βγ)≠0である。内側型と外側型を混ぜた組はJacobi条件と可逆性に反する。全正常族は全パラメーターで大域Poisson構造となり、非零Pfaffianを持つ。この正常形は同じ族内のG同値を一意化したものではない。

全八族はF3∩F4へ帰属する（cor:product-puremixed-three-membership）。n型支持を(Z,P,Q+tH)、b型支持を(H,Q,Z+tC)へ動かし、各係数行列を保持すれば、それぞれa型・s型へ変形する。AA型ではC'=diag(1,−2,1)、T_t=Z+tC'を使い、左右支持を(T_{σk},P,H)、(T_{τk},P,H)、係数行列を

\[
M(k)=\begin{pmatrix}
\alpha&\beta&\tau\\
\gamma&\delta&\tau\gamma k\\
\sigma&\sigma\beta k&\sigma\tau k
\end{pmatrix}
\]

とする全係数Poisson変形がある。detM=−στ(1−αk)(δ−βγk)であり、k=0が元の全AA、一般k≠0がSS型となる。これにより全八族の被約閉包はSS型の閉包と等しく、pure零・mixed3・一般rank4の被約層は15次元既約である。SS支持の正規化群は各3次元、二つの支持軌道の次元は計10、固定支持の係数ファイバーは5次元である。証明は [全正常族の共通閉包](../papers/sections/product_puremixed_degeneration.tex)、再現は `check_product_puremixed_degeneration.py`。

mixed≤2で一般rank4の場合は可換支持をCartanへ変形してZ_TTへ入る。未完なのはmixed≥4、SS閉包の境界の全局所環、およびF3∩F4の全構造である。`check_product_puremixed_rankthree.py --tangent-spaces` は全八標本の接空間計算を保持する。

SS族の(α,β,γ,δ,ζ)=(2,3,7,11,17)では、全Jacobi階数66、接空間18、正常族とG作用による実微分の階数15である。添字を0始まりとした標準84基底の三横断方向をΔ0=7e2+6e5+6e18+3e22、Δ1=e73、Δ2=−6e11−7e43+3e76+6e79と取ると、二次障害写像は定数倍を除いてx1(x0−x2)となる。非零障害をJへ添加した階数は67、小行列式は33 mod101であり、他の五つの二次組合せと実族方向との交叉はimJに入ることをQQ上で確認した。--ss-obstruction が再生成する。この計算自体は二次障害の決定である。全SS型のF3/F4帰属と一般SS点の全局所通常交叉は、上の実node族による独立の証明で確定した。表示した標準84基底の二次障害は、別座標での接空間計算を再現する入力として保持する。

pure零・mixed≤3・一般rank4の被約局所閉層には、正確に二つの既約成分がある（cor:product-puremixed-lowrank-components）。Cartan⊗Cartanの掃引閉包のrank4開部は16次元、SS閉包のrank4開部は15次元。前者は左右Cartanの支持軌道6+6と可逆2×2係数4から次元を得る。全rank2支持のCartan変形と全rank3支持のSS変形で被覆し、混合rankの閉条件と次元で相互非包含を得る。全Poisson概型の成分数とは別の、指定局所閉層の成分分類である。

## 純混合部分概型の四つの既知成分と固定pureの局所剛性

P0=V(A,B)は全Poisson概型内の64混合変数の閉部分概型であり、混合階数・点ごとの階数を制限しない。少なくともM、P0_2=Cartan⊗Cartan掃引、P0_4=Π(λ,κ,μ,0,0,w)掃引、P0_8=双対CasimirのG×C*軌道閉包という四成分がある。次元19,16,16,9、一般mixed8,2,4,8、各一般点でP0は滑らか・一般Poisson階数4である。Mの四次元線型族は両pure零なので、その全群掃引もP0に含まれ、全Poisson成分であることからP0の成分でもある。初期点π_M*においてJ0/D0は45/19、非零mod101小行列式82/95となる。この整理は全Poisson成分数を増やさない。証明は thm:product-puremixed-three-components、prop:product-puremixed-monopole-component。

全Jacobi微分の混合64列をJ0とし、pure零を保つ実族・群方向の混合64行をD0とする。Cartan点、F4のpure零点、SS点、Casimir点で、それぞれJ0/D0階数48/16,48/16,48/16,55/9、mod101小行列式59/37,64/42,35/71,100/97を厳密確認した。全てJ0D0=0であり、実族次元と全接空間次元の一致から部分概型内の成分性・滑らかさを得る。一般SS点でP0は滑らか16次元、全SS型とその退化であるmixed3・一般rank4全層がP0_4に入る。mixed3でも点ごとの一般階数2の場合までこの主張を広げない。

双対CasimirではG軌道8次元、尺度を加えて9次元であり、pure零を保つ局所変形はこの開軌道で尽くされる。全Poisson接空間29次元や全概型での高次障害とは異なる結果である。P0全体の尽性、全境界、全PoissonのCasimir完備局所環は未完。証明は [純混合部分概型](../papers/sections/product_puremixed_components.tex)、再現は `check_product_puremixed_components.py --certificates`。

固定した四次元射影支持については、左右の少なくとも一方が

\[
\mathfrak d=\langle H=a\partial_a,\ P=b\partial_a,\ K=a\partial_a+b\partial_b,\ Q=bK\rangle
=\langle H,P\rangle\oplus\langle K,Q\rangle
\]

に定数射影共役なら、他方も同じembedded支持となり、全mixed4純混合構造がP0_4へ帰属する（thm:product-puremixed-one-sided-affine-support）。相手の全32係数を保持したJacobi条件から、二つの共線二平面とその相互可換性を得る。共線平面の中心p,qは混合階数四によって異なり、可換性から共変平面はq⊥,p⊥に一致する。これで両支持が同じ埋込み型となり、以下の固定両支持の分類を適用できる。これは表示のembedded支持の仮定であり、抽象aff1⊕aff1という同型だけでは代用しない。両2平面は点ごと共線で相互に可換。外積核はΛ²〈H,P〉⊕Λ²〈K,Q〉で、射影核直線の分解可能点は正確に二つである。この二点をJacobi条件とmixed4の可逆性が保存するため、固定両支持上の全係数行列は2×2ブロック対角または反対角に限られる。各ブロックは任意のGL2行列である。

任意ブロックまで延長した八次元線型Poisson族BについてP0_4=closure(G·B)。反対角はtarget同次0,1交換で対角に移り、一般ブロックは二つのアフィン因子の定数射影剪断によりΠ(λ,κ,μ,0,0,w)へ全六係数で一致する。退化ブロックは閉性で含む。全16係数Jacobiイデアルは16個の二次小行列式条件とQQ線型包が一致し、同じcheckerが外積核・全ブロック族・定数変換を再現する。全mixed4支持をこの型に分類したわけではない。

<a id="general-support"></a>

## 一般支持に対する再開入力

次の全支持分類に使える基底非依存の条件も保持する。混合階数rの純混合テンソルの左右支持をS,T、対応する同型をF:S*→T、その転置をFᵗ:T*→Sとし、b_S:Λ²S→sl3をLie括弧、b_S*:sl3*→Λ²S*をその双対、K_Sを大域外積写像Λ²S→H0(Λ²T_P²)の核とする。全Jacobi条件は

\[
(\Lambda^2F)(\operatorname{im}b_S^*)\subset K_T,\qquad
(\Lambda^2F^{\mathsf t})(\operatorname{im}b_T^*)\subset K_S
\]

と必要十分に同値である。これはSchouten括弧の(1,2)と(2,1)の二直和成分をそれぞれ零とする条件で、支持自体がLieであるという仮定を用いない。特にrank(b_S)+rank(ω_T)≤r(r−1)/2、および左右交換した不等式が必要である。r=4では右辺6となり、括弧像と外積核の分解可能元の型を比較する有限次元の入口になる。現時点でこの条件を満たす全支持対を列挙したわけではない。

高次元支持には追加の制約がある。[S,S]を括弧の線型包とすると、dim S≥7では[S,S]=sl3である。跡形式の直交元Zが非零ならSはΩ_Z(X,Y)=tr(Z[X,Y])に関して等方的となるが、非零Zの中心化次元は2または4なので等方次元は高々6となるためである。dim S=6で括弧像が不足する場合、Zはdiag(1,1,−2)またはE01へ共役・尺度変換でき、Sはその四次元中心化代数を含み、商は四次元symplectic空間のLagrangian二平面となる。これは固定Zに対して必要十分である（prop:product-puremixed-large-support-bracket）。

**中間混合階数は実在する。** 同表現Casimir族Ψ_(t,u)=tπ_s+u(r_s−h_s)は両pure零・全パラメーターPoissonで、混合行列式は−(t−u)³(t+u)³(3t²+u²)。非零のt=±uではmixed5、3t²+u²=0ではmixed7、他の非零点ではmixed8となる。u≠0ではPf=2u(a−c)(ad−bc)((t+u)b+(u−t)d)が非零なので一般Poisson階数4である。Mの四パラメーター族の混合行列式はh⁵(hy²+xz²)であり、π_M*とπ_M*+π_M2はそれぞれ有理係数mixed6/7、原点でPf=1となる。mixed6の初期点は左支持がLie、右支持が非Lieであり、mixed7では両支持が必ず非Lieとなる。既知成分内の実例であって、各階数層全体の帰属ではない。全証明・再現は [一般純混合支持](../papers/sections/product_puremixed_support_reduction.tex) と check_product_puremixed_support_reduction.py。


## 余次元一の括弧像障害とmixed6/7の絞り込み

両pure零の実際の混合支持Sについて、任意の余次元一部分空間H⊂Sには

\[
\dim[S,S]-\dim[H,H]\le2
\]

という必要条件がある（prop:product-puremixed-hyperplane-bracket）。[S,S]は全括弧の線型包で、S自体がLieであることは仮定しない。括弧双対の像のうちHへ制限して零となる二形式は共通因子を持つ。Jacobi条件がこれを他方の外積核へ移すので、その次元が3以上なら4次元以上の共線な射影場空間ができるが、P²ではその次元は高々3である。この議論ではS,Tがテンソルの実際の支持であり、F:S*→Tが同型であることが必要である。

**mixed6で括弧像が不足する支持は、点または直線の安定化代数に限られる。** Kirillov形式の等方性から得る四次元中心化代数とLagrangian二平面を、半単純型・最小冪零型でそれぞれ六表示へ正常化する。重複する最大放物二型を除いた八型では、[S,S]の次元7に対し[H,H]の次元3となる明示的五平面Hがある。差4は上の不等式に反する。従って純混合mixed6の各支持は、六次元最大放物型（括弧像5次元）または括弧像がsl3全体の非Lie支持である。全代表と五平面の基底は原稿の thm:product-puremixed-six-deficient-support に置く。

mixed7の支持を跡形式でS=Z⊥と書くと、**Z²≠0** が必要である（cor:product-puremixed-seven-not-minimal）。最小冪零ZではSが最大放物六平面を含み、括弧像の差が8−5=3となるためである。既知のM内のmixed7例は左右ともZ³=−Iとなる代表を持ち、この障害では除かれない。

最大放物支持の帰属は下記で完了した。次はmixed6の両側全括弧像非Lie型、およびmixed7の残るZのJordan型を扱う。これらの必要条件は各層全体の帰属やP0の成分尽性ではない。mixed8でも既知の成分・例から全層の尽性は導かず、全支持の条件を保持する。証明は[純混合の大支持](../papers/sections/product_puremixed_large_support.tex)、全十型・八五平面・冪零中心化群の普遍恒等式・既知mixed7例の再現は `check_product_puremixed_large_support.py`。この障害の文献上の新規性は未確認である。

## 最大放物支持の全帰属

**両pure零・mixed6で左右どちらかの支持が六次元最大放物なら、全てMに属する。** 点安定化と直線安定化を双方扱い、一方が点型なら他方も点型となる。Mは因子交換不変である。証明は[最大放物支持](../papers/sections/product_puremixed_parabolic.tex)の thm:product-puremixed-parabolic-membership。

全48係数のJacobi式から、Levi部分の三つのtarget場は一つの点pに対応する最大共線三空間h_pを張る。pを固定するとそのframeはGL3で、残る二場の16係数は全frame上で階数12の斉次線型系となる。半単純・冪零の両frameを含め、階数4の核束は既約である。相手側のLie閉性は仮定しない。

直線型核束は既知のMの滑らかな点π_M*を含む。点型核束の代表Π_ptには、Π_pt+tΔという実Poisson一次族があり、t=1で正確にπ_M*+π_M1へ入る。端点の全Jacobi／M実族の微分が65／19で相補的なので唯一の通過成分がMであり、既約一次族の全体、続いて既約核束の全体がMへ帰属する。Π_pt自身もJ65で、帰属を証明した後に滑らかさを得る。単なる端点の所属と閉性だけではこの結論は出ない。

再現は `check_product_puremixed_parabolic.py`。全48係数同値、全4正常核、rank落ちのイデアル、普遍Jacobi、既存族との等号、65／19の証明書を含む。各正常形の全係数と零枝は原稿に置く。したがって残るmixed6支持は両側とも非Lieかつ括弧像sl3全体に限られる。mixed4/5、mixed7、P0全体の尽性は未完である。
