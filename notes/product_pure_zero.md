# 四次元積：純混合部分概型と一般支持

2026-12-10 / v0.65。固定pure零の部分概型P0を、全Poisson概型の成分数と分けて扱う。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

## 次に使う入力

**両pureが零である全Poisson閉点は、全Poisson概型の既知成分へ帰属した。** 統括は `cor:product-puremixed-all-membership`。[全mixed4](#rank-four)はP0_4∪M、[全mixed5](#rank-five)・[全mixed6](#rank-six)・[全mixed7](#rank-seven)はMへ、[全mixed8](#rank-eight)はM∪P0_8へ入る。一般Poisson階数二以下とmixed≤3の既証分類を合わせて、混合階数・一般Poisson階数を制限しない全閉点を覆う。全Poisson概型の認定成分数106という下界は増やしていない。

**固定pure零部分概型P0の既約成分は正確に五つである。** M、P0_2、P0_4、[両側放射支持の族D0](#fixed-pure-components)、P0_8で尽くされる。D0は13次元、一般混合階数三・一般Poisson階数二で、その稠密開軌道に沿う全横断環はA6と確定した。Hilbert関数は(1,4,1)、長さ6、埋込み次元4で、Gorensteinかつ非完全交叉である。D0上での固定P0の一般接空間は17次元、残る四成分は一般に滑らかである。全Poisson成分への帰属、固定P0の五成分尽性、D0の全一般局所環には、それぞれの証明を用いる。

全Poisson概型の次の主入力は[共点三直線・三重直線](product_line_boundaries.md#doubleline-next)である。本ノートでは固定P0の五成分の全交叉と、D0の軌道境界を含む特殊点の局所環を未決の副課題として保持する。一方pure零のco-Higgs再記述、片側Jacobi、両pure零の全Poisson条件も区別する。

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

mixed≤2で一般rank4の場合は可換支持をCartanへ変形してZ_TTへ入る。mixed4/5/6/7の全帰属は下記で扱う。mixed8の全帰属も後述のCartan開軌道の議論で得られる。SS閉包の境界の全局所環、およびF3∩F4の全構造は別に残る。`check_product_puremixed_rankthree.py --tangent-spaces` は全八標本の接空間計算を保持する。

SS族の(α,β,γ,δ,ζ)=(2,3,7,11,17)では、全Jacobi階数66、接空間18、正常族とG作用による実微分の階数15である。添字を0始まりとした標準84基底の三横断方向をΔ0=7e2+6e5+6e18+3e22、Δ1=e73、Δ2=−6e11−7e43+3e76+6e79と取ると、二次障害写像は定数倍を除いてx1(x0−x2)となる。非零障害をJへ添加した階数は67、小行列式は33 mod101であり、他の五つの二次組合せと実族方向との交叉はimJに入ることをQQ上で確認した。--ss-obstruction が再生成する。この計算自体は二次障害の決定である。全SS型のF3/F4帰属と一般SS点の全局所通常交叉は、上の実node族による独立の証明で確定した。表示した標準84基底の二次障害は、別座標での接空間計算を再現する入力として保持する。

pure零・mixed≤3・一般rank4の被約局所閉層には、正確に二つの既約成分がある（cor:product-puremixed-lowrank-components）。Cartan⊗Cartanの掃引閉包のrank4開部は16次元、SS閉包のrank4開部は15次元。前者は左右Cartanの支持軌道6+6と可逆2×2係数4から次元を得る。全rank2支持のCartan変形と全rank3支持のSS変形で被覆し、混合rankの閉条件と次元で相互非包含を得る。全Poisson概型の成分数とは別の、指定局所閉層の成分分類である。

## 固定P0の四つの一般に滑らかな成分と局所剛性

P0=V(A,B)は全Poisson概型内の64混合変数の閉部分概型であり、混合階数・点ごとの階数を制限しない。一般に滑らかな四成分はM、P0_2=Cartan⊗Cartan掃引、P0_4=Π(λ,κ,μ,0,0,w)掃引、P0_8=双対CasimirのG×C*軌道閉包であり、残るD0の構造は[末節](#fixed-pure-components)に記す。四成分の次元は19,16,16,9、一般mixed8,2,4,8、各一般点でP0は滑らか・一般Poisson階数4である。Mの四次元線型族は両pure零なので、その全群掃引もP0に含まれ、全Poisson成分であることからP0の成分でもある。初期点π_M*においてJ0/D0は45/19、非零mod101小行列式82/95となる。この整理は全Poisson成分数を増やさない。証明は thm:product-puremixed-three-components、prop:product-puremixed-monopole-component。

全Jacobi微分の混合64列をJ0とし、pure零を保つ実族・群方向の混合64行をD0とする。Cartan点、F4のpure零点、SS点、Casimir点で、それぞれJ0/D0階数48/16,48/16,48/16,55/9、mod101小行列式59/37,64/42,35/71,100/97を厳密確認した。全てJ0D0=0であり、実族次元と全接空間次元の一致から部分概型内の成分性・滑らかさを得る。一般SS点でP0は滑らか16次元、全SS型とその退化であるmixed3・一般rank4全層がP0_4に入る。mixed3でも点ごとの一般階数2の場合までこの主張を広げない。

双対CasimirではG軌道8次元、尺度を加えて9次元であり、pure零を保つ局所変形はこの開軌道で尽くされる。全Poisson接空間29次元や全概型での高次障害とは異なる結果である。固定P0の五成分尽性とD0の一般局所環は末節で確定しているが、固定P0の全境界・全交叉、および全84変数Poisson概型のCasimir完備局所環は未完である。証明は [純混合部分概型](../papers/sections/product_puremixed_components.tex)、再現は `check_product_puremixed_components.py --certificates`。

固定した四次元射影支持については、左右の少なくとも一方が

\[
\mathfrak d=\langle H=a\partial_a,\ P=b\partial_a,\ K=a\partial_a+b\partial_b,\ Q=bK\rangle
=\langle H,P\rangle\oplus\langle K,Q\rangle
\]

に定数射影共役なら、他方も同じembedded支持となり、全mixed4純混合構造がP0_4へ帰属する（thm:product-puremixed-one-sided-affine-support）。相手の全32係数を保持したJacobi条件から、二つの共線二平面とその相互可換性を得る。共線平面の中心p,qは混合階数四によって異なり、可換性から共変平面はq⊥,p⊥に一致する。これで両支持が同じ埋込み型となり、以下の固定両支持の分類を適用できる。これは表示のembedded支持の仮定であり、抽象aff1⊕aff1という同型だけでは代用しない。両2平面は点ごと共線で相互に可換。外積核はΛ²〈H,P〉⊕Λ²〈K,Q〉で、射影核直線の分解可能点は正確に二つである。この二点をJacobi条件とmixed4の可逆性が保存するため、固定両支持上の全係数行列は2×2ブロック対角または反対角に限られる。各ブロックは任意のGL2行列である。

任意ブロックまで延長した八次元線型Poisson族BについてP0_4=closure(G·B)。反対角はtarget同次0,1交換で対角に移り、一般ブロックは二つのアフィン因子の定数射影剪断によりΠ(λ,κ,μ,0,0,w)へ全六係数で一致する。退化ブロックは閉性で含む。全16係数Jacobiイデアルは16個の二次小行列式条件とQQ線型包が一致し、同じcheckerが外積核・全ブロック族・定数変換を再現する。この埋込み型の分類と、次節の残る支持型の帰属を合わせて全mixed4を処理する。

<a id="rank-four"></a>

## 純混合階数四の全支持と全帰属

**A=B=0、mixed4の全Poisson閉点はP0_4∪Mに属する。** 支持のLie閉性や一般Poisson階数を仮定しない。左右支持は結果としてともにLie部分代数となり、少なくとも一方の導来代数は二次元である。全帰属は [四次元Lie支持と全帰属](../papers/sections/product_puremixed_resonant_support.tex) の `thm:product-puremixed-rankfour-membership`、両支持のLie性は `cor:product-puremixed-rankfour-both-lie` による。新しい成分の認定ではなく、全Poisson概型の成分数の下界106は変わらない。

支持にLie性を仮定しない入口は [四平面の構造](../papers/sections/product_puremixed_rankfour_structure.tex) の `thm:product-puremixed-four-one-lie` である。q_S=dim[S,S]、k_S=rank(ω_S)と置くと、任意の四平面でq_S≥2、k_S≥3、実支持対ではq_S+k_T≤6とその左右交換が成り立つ。q_S=2なら中心化代数と二形式pencilの三型からSがLieとなる。k_S=3なら、評価核のPlücker像はKlein二次超曲面内の平面または滑らかな平面二次曲線となり、Sはh_pを含む型、または二つの二平面U,Lによる圧縮型(U⊗L)_0である。圧縮型の括弧双対像は全分解可能だが外積核のKlein形式は非退化なので、両側q=3はJacobi条件に反する。これで一方のq=2を得る。

Lie側の導来次元二という条件で残る実際の埋込みは次の四型である。対角部分代数をt、上三角冪零部分をn_+=⟨E01,E12,E02⟩とする。

| 片側支持の埋込み | 全テンソルの帰属 | 証明に使う構成 |
|---|---|---|
| t+⟨E02,E12⟩ | P0_4 | 二つの相互可換な共線二平面と全可逆2×2ブロック |
| C diag(1,1,−2)+n_+ | P0_4 | 全六パラメーター正常族、アフィン直和型へのPoisson変形、固定pure零の滑らかな点 |
| t+⟨E01,E02⟩ | M | h_pを含む半単純補方向、Borel支持へのPoisson曲線 |
| C diag(2,−1,−1)+n_+ | M | h_pを含む冪零補方向、全係数を保つ半単純補方向への変形 |

二つの抽象aff1⊕aff1型は射影共役ではなく、像の和の次元が異なる。抽象Lie同型で埋込みを取り違えない。h_pを含む実支持S=h_p+CXでは、XpがCpに属さなければdim[S,S]=5に対しdim[h_p,h_p]=2となり、余次元一障害に反する。従ってXp∈Cpである。その全Jacobi条件は、相手の基底Y0,Y1,Y2がY3と可換であることを含み、独立性から相手支持は四次元中心化代数z(Y3)になる。ここが一般支持のLie性を後から回復する箇所である。全帰属の詳細は [共線三空間を含む支持](../papers/sections/product_puremixed_collinear_four.tex) の `thm:product-puremixed-collinear-four-membership` を参照する。

共鳴型の正常族ではmixed4条件は(r,q)≠(0,0)であり、全像の閉包が既約となる。アフィン直和型への実Poisson変形でP0_4に入る一点を得た後、その点の純混合Jacobi微分の階数48とdim P0_4=16から通過成分の一意性を証明して全族を帰属させる。一点の所属と既約性だけを帰属の根拠にしない。

再現は `check_product_puremixed_rankfour_structure.py`、`check_product_puremixed_resonant_support.py`、`check_product_puremixed_collinear_four.py`。有限正常形・全係数恒等式・小行列式の検算と、任意四平面への尽性・評価核の幾何の証明を区別する。この帰属定理単独は固定P0の成分数や局所環を決めない。正確な五成分とD0の一般局所環は末節の独立の証明によるもので、全交叉と特殊点の局所環は未決である。四次元Lie部分代数の行列分類は既知であり、本研究の支持構造還元・Poisson帰属の文献上の新規性は未確認である。

<a id="general-support"></a>

## 一般支持に対する再開入力

次の全支持分類に使える基底非依存の条件も保持する。混合階数rの純混合テンソルの左右支持をS,T、対応する同型をF:S*→T、その転置をFᵗ:T*→Sとし、b_S:Λ²S→sl3をLie括弧、b_S*:sl3*→Λ²S*をその双対、K_Sを大域外積写像Λ²S→H0(Λ²T_P²)の核とする。全Jacobi条件は

\[
(\Lambda^2F)(\operatorname{im}b_S^*)\subset K_T,\qquad
(\Lambda^2F^{\mathsf t})(\operatorname{im}b_T^*)\subset K_S
\]

と必要十分に同値である。これはSchouten括弧の(1,2)と(2,1)の二直和成分をそれぞれ零とする条件で、支持自体がLieであるという仮定を用いない。特にrank(b_S)+rank(ω_T)≤r(r−1)/2、および左右交換した不等式が必要である。r=4,5,6ではこの相互条件と各支持の幾何を組み合わせ、r=7ではCartan三形式と双線型形式による正常化から全Jacobiを解いて全帰属を得る。r=8では可逆な片側Jacobi解の二成分と反対側条件の剛性から全帰属を得る。これらは全Poisson既知成分への全閉点帰属であり、固定P0の全成分構造とは区別する。

高次元支持には追加の制約がある。[S,S]を括弧の線型包とすると、dim S≥7では[S,S]=sl3である。跡形式の直交元Zが非零ならSはΩ_Z(X,Y)=tr(Z[X,Y])に関して等方的となるが、非零Zの中心化次元は2または4なので等方次元は高々6となるためである。dim S=6で括弧像が不足する場合、Zはdiag(1,1,−2)またはE01へ共役・尺度変換でき、Sはその四次元中心化代数を含み、商は四次元symplectic空間のLagrangian二平面となる。これは固定Zに対して必要十分である（prop:product-puremixed-large-support-bracket）。

**中間混合階数は実在する。** 同表現Casimir族Ψ_(t,u)=tπ_s+u(r_s−h_s)は両pure零・全パラメーターPoissonで、混合行列式は−(t−u)³(t+u)³(3t²+u²)。非零のt=±uではmixed5、3t²+u²=0ではmixed7、他の非零点ではmixed8となる。u≠0ではPf=2u(a−c)(ad−bc)((t+u)b+(u−t)d)が非零なので一般Poisson階数4である。t=±u≠0はBorel支持を持ち、下記の帰属からK_s∩Mに入る。Mの四パラメーター族の混合行列式はh⁵(hy²+xz²)であり、π_M*とπ_M*+π_M2はそれぞれ有理係数mixed6/7、原点でPf=1となる。mixed6の初期点は左支持がLie、右支持が非Lieであり、mixed7では両支持が必ず非Lieとなる。mixed5/6/7全層のMへの帰属は下の各構造定理による。mixed7の全帰属は固定支持の全解の既約性と、Mの滑らかな通過点により証明され、これらの実例だけから推測するものではない。全証明・再現は [一般純混合支持](../papers/sections/product_puremixed_support_reduction.tex) と check_product_puremixed_support_reduction.py。

<a id="rank-five"></a>

## 純混合階数五の全支持と全帰属

**A=B=0、mixed5の全Poisson構造は少なくとも一方にBorel支持を持ち、全てMに属する。** 任意の左右五平面から始め、支持のLie性や一般Poisson階数を仮定しない。統括は [混合階数五の構造と全帰属](../papers/sections/product_puremixed_rankfive_structure.tex) の `thm:product-puremixed-rankfive-membership` である。mixed4の結果と合わせ、純混合mixed≤5の全閉点は処理済みとなる。この帰属は全Poisson概型の106成分という既知下界を増やさない。

構造還元では、任意五平面について外積階数k≥5、括弧像次元q≥3を証明する。外積の下界では、k≤4を仮定すると外積核の射影化とGr(2,S)の交わりが二次元以上となる。共線二平面の中心pを用いた入射集合から、Sがどのh_pも含まなければ、商sl3/Sへの写像α↦(pα)_0が全pで階数一以下となる。この線型行列空間の共通像型・共通核型は、それぞれ商の次元三、Sの次元五に反する。従ってあるh_pを含むが、その二つの補方向との外積は、独立な二次式F,Gの一次式倍FH0(O(1))+GH0(O(1))を張り、その次元が五以上となる。有限標本の外積階数を一般化する議論ではない。

括弧像の側は [五平面の小括弧像](../papers/sections/product_puremixed_five_bracket.tex) にまとめた。q=4はKirillov形式とCartan三形式の降下によって存在しない。q=3ではCI+SがJordan閉となり、S+[S,S]とそのイデアルS∩[S,S]から、Borel、点放物内の非Lie型、転置の直線型、全対称跡零行列の四型を得る。外積階数は順に5,7,6,10である。実Poisson支持では、対称型は相互次元不等式に反し、二つの非Lie放物型はtargetの独立性と中心化代数の次元に反する。従ってq=3の実支持はBorelに限る。

相互不等式q_S+k_T≤10とq_T+k_S≤10から、実支持のqは3または5である。両側がBorelでないと仮定すれば、両側q=5、k=5となる。q=5の括弧直交三空間は全非正則で、共通像型または共通核型に限られるため、支持は点または直線の最大放物代数の超平面に入る。点型はk≥6で排除され、直線型のk=5は二つの実正常形に還元される。どちらも全target係数を保持したJacobi条件から、共線場空間の次元または中心化代数と独立性が矛盾する。これで両側非Borelの可能性がなくなり、既存のBorel全帰属を適用できる。排除の詳細は [五次元支持のJacobi障害](../papers/sections/product_puremixed_five_exclusions.tex) に置く。

**両支持がLieであるというmixed4の性質は、mixed5には延長できない。** 下記のBorel正常族π_ss(τ,q)の(τ,q)=(0,1)では、反対側支持は

\[
 T=\langle D_0,D_1,E_{02},E_{10},-E_{12}+E_{20}\rangle
\]

である。ここでD0=diag(2,−1,−1)/3、D1=diag(−1,2,−1)/3とする。[D0,−E12+E20]=−E20はTに属さないため、Tは非Lieである。この例はBorel側の全正常族の一員なので大域Poisson性とmixed5を満たす。一般の線型五平面がBorelになるのでもなく、全Jacobiの相互条件から少なくとも一側のBorel性を得ている。

再現は `check_product_puremixed_five_bracket.py`、`check_product_puremixed_five_exclusions.py`、`check_product_puremixed_rankfive_structure.py`。任意支持の幾何・正常化の尽性と、有限正常形・全40係数Jacobi・普遍恒等式の検算を区別する。固定P0の五成分尽性は末節で確定している。構造定理の新規性の網羅的な文献確認、固定P0の全交叉と特殊点の局所環は未完である。

<a id="borel-five"></a>

## Borel支持に正常化した後の全解

一般支持の還元で少なくとも一側がBorelになることを得た後は、[Borel支持](../papers/sections/product_puremixed_borel.tex) の `thm:product-puremixed-borel-membership` を使う。この定理は片側支持だけを固定し、相手支持のLie性を仮定せず全解をMへ帰属させる。

第一支持を標準Borelにして、相手の五つの跡零行列U,V,X,Y,Zの全40係数を保持する。全Jacobiは三つの外積式と五つの括弧式に等しい。独立共線二平面⟨U,X⟩、⟨V,Y⟩の像点p,qは異なり、[V,⟨U,X⟩]=0から共変平面とVの制約が得られる。p=e0,q=e1に正常化した後、同時対角係数λ≠0とλ=0の二場合で尽くされる。実際の両因子の共役で最初の四場を固定し、Zの全8係数の階数6の非斉次線型系を解くと、半単純型π_ss(τ,q)と冪零型π_nil(τ,ω)という二つの全2パラメーター族となる。全パラメーターでmixed5を保ち、軌道パラメーターの一意性は主張しない。

半単純型の各点は、全εでPoissonとなりε≠0で混合階数六・最大放物支持となる多項式曲線の特殊点である。冪零型の各点も、全係数を保つ多項式曲線で一般のεにおける半単純型へ移る。従って既証の最大放物型の全帰属とMの閉性から全点がMに入る。各固定(τ,q)または(τ,ω)について稠密開部分の帰属を証明しており、一つの標本を変形しただけではない。

同表現Casimirのmixed5境界Ψ_(1,1)は、第二因子の実射影変換と尺度により−2π_ss(0,0)に一致する。因子交換でt=−u側も扱えるので、両境界はK_s∩Mに属する（`cor:product-puremixed-borel-casimir-boundary`）。再現は `check_product_puremixed_borel.py`。全40係数Jacobi同値、実共役、二つの全線型解、全パラメーター変形、Casimir境界の全係数等号を厳密確認する。

Borel正常化と全帰属は一般支持の還元より先に独立に成立しており、混合階数五の統括定理への逆依存はない。一般支持の構造、実Jacobiによる排除、正常化後の全係数解、Mへの帰属という四段階を区別する。


## 余次元一の括弧像障害とmixed6/7の構造

両pure零の実際の混合支持Sについて、任意の余次元一部分空間H⊂Sには

\[
\dim[S,S]-\dim[H,H]\le2
\]

という必要条件がある（prop:product-puremixed-hyperplane-bracket）。[S,S]は全括弧の線型包で、S自体がLieであることは仮定しない。括弧双対の像のうちHへ制限して零となる二形式は共通因子を持つ。Jacobi条件がこれを他方の外積核へ移すので、その次元が3以上なら4次元以上の共線な射影場空間ができるが、P²ではその次元は高々3である。この議論ではS,Tがテンソルの実際の支持であり、F:S*→Tが同型であることが必要である。

**mixed6で括弧像が不足する支持は、点または直線の安定化代数に限られる。** Kirillov形式の等方性から得る四次元中心化代数とLagrangian二平面を、半単純型・最小冪零型でそれぞれ六表示へ正常化する。重複する最大放物二型を除いた八型では、[S,S]の次元7に対し[H,H]の次元3となる明示的五平面Hがある。差4は上の不等式に反する。従って純混合mixed6の各支持は、六次元最大放物型（括弧像5次元）または括弧像がsl3全体の非Lie支持である。全代表と五平面の基底は原稿の thm:product-puremixed-six-deficient-support に置く。

mixed7の支持を跡形式でS=Z⊥と書くと、**Z²≠0** が必要である（cor:product-puremixed-seven-not-minimal）。最小冪零ZではSが最大放物六平面を含み、括弧像の差が8−5=3となるためである。既知のM内のmixed7例は左右ともZ³=−Iとなる代表を持ち、この障害では除かれない。

mixed6の両側全括弧像型は次節で排除され、全mixed6が最大放物支持を持つ場合へ還元される。mixed7の直交元は[Cartan三形式による一型還元](#rank-seven)でさらに絞られる。mixed8の全帰属には、後述のCartan三形式の開軌道と両側Jacobiを用いる。既知例だけから尽性を推測していない。証明は[純混合の大支持](../papers/sections/product_puremixed_large_support.tex)、全十型・八五平面・冪零中心化群の普遍恒等式・既知mixed7例の再現は `check_product_puremixed_large_support.py`。この障害の文献上の新規性は未確認である。

<a id="rank-six"></a>

## 純混合階数六の全支持と全帰属

**A=B=0、mixed6の全Poisson閉点では、少なくとも一方の支持が最大放物部分代数となり、全てMに属する。** 統括は[跡直交pencilと退化曲線](../papers/sections/product_puremixed_ranksix_geometry.tex)の `thm:product-puremixed-ranksix-membership`。支持のLie性や一般Poisson階数に追加仮定を置かず、既存の最大放物支持の全48係数解と帰属を使う。これによりmixed≤6の全閉点が処理済みとなる。この帰属は全Poisson概型に新しい成分を追加する主張ではない。

各六次元実支持は、既証の不足括弧像の分類により最大放物型またはq=8である。両側q=8を仮定すると相互条件からk≤7となる。Sの跡直交二平面D=〈P,Q〉に対し、外積核とGr(2,S)の交わりから共線二平面の族が一次元以上となる。Sがh_pを含まなければ、退化集合rank(Pp,Qp)≤1が曲線を含む。その二次minorsの最大公約因子により、共通余核型、Dが最小冪零元を含む型、ある二平面上でP,Qが共通像直線を持つ型に尽くされる。

最大共線三空間h_pを含む分岐は[共線三空間を含む六支持](../papers/sections/product_puremixed_ranksix_collinear.tex)で扱う。pを動かす方向が一つなら五超平面の括弧像が三次元以下となり、実支持の括弧像低下≤2から放物型を得る。方向が二つなら実際の射影共役で半単純・冪零の二正常族へ移り、普遍外積小行列式8,1からk≥8となる。共通余核型は次数別の外積像から放物型となり、最小冪零型は最大放物代数との五次元交わりによる括弧像低下≥3で排除される。最後の共通像型は直線の内外で全四係数を保持して正常化され、放物型またはk≥8となる。従って両側q=8は存在せず、少なくとも一方が最大放物型となる。

**mixed6でも両支持Lieとはならない。** H=diag(2,−1,−1)/3、K=diag(0,1,−1)とすると、既存の直線放物・半単純標構の(z0,z1,z2,z3)=(0,1,1,0)には、一方が直線安定化代数で(q,k)=(5,6)、他方が

\[
 S=\langle H,E_{01},E_{02},K,E_{10}-E_{21},E_{20}+E_{12}/4\rangle
\]

で(q,k)=(8,10)となる実Poisson点がある。後者はh_pを含むが非Lieである。テンソルの全係数と既存正常族との同定は `rem:product-puremixed-ranksix-collinear-nonlie` に置く。片側の最大放物性と両側のLie性を混同しない。

再現は `check_product_puremixed_ranksix_collinear.py` と `check_product_puremixed_ranksix_geometry.py`。実共役・全graph係数・普遍小行列式・例の全Jacobiを確認する計算と、退化曲線の四分岐および超平面障害の幾何的証明を区別する。

### 一般六平面に関する障害と補助着想

「任意の六平面はq≤5の五超平面を含む」という仮定は使えない。既証の五平面分類では、低q五平面は点・直線の最大放物内の超平面（二族、各次元≤2+5=7）または対称跡零型（共役族次元5）である。各五平面を含む六平面はP²なので、低q超平面を含む六平面の族の閉包はGr(6,8)の次元12に対して高々9次元となる。一般六平面は全五超平面でq≥6を満たす。k≤7と実支持のJacobi条件を併用することが必要である。

別の補助着想として、外積三次式の双対Fに対応する8次交代形式を、対称三次テンソルの三つのslice F0,F1,F2からなるKoszul行列で表す方法がある。Sが六次元なら、その外積像を消すFの交代形式は階数≤4となる。ここから「階数≤4ならFは高々二変数に依存する」「そのようなFからなる三次元線型空間は共通二変数型またはℓ²V型」という二補題を用いる案がある。**これらの補題の証明は未完成で、係数同定・全場合分けの独立検証も未実施である。今回の統括定理はこの方針に依存しない。** 再開する場合は、全特異な三次対称行列空間の共通核・共通一次因子分類と、三次式pencilの微分行列の小行列式から着手する。

## 最大放物支持の全帰属

**両pure零・mixed6で左右どちらかの支持が六次元最大放物なら、全てMに属する。** 点安定化と直線安定化を双方扱い、一方が点型なら他方も点型となる。Mは因子交換不変である。証明は[最大放物支持](../papers/sections/product_puremixed_parabolic.tex)の thm:product-puremixed-parabolic-membership。

全48係数のJacobi式から、Levi部分の三つのtarget場は一つの点pに対応する最大共線三空間h_pを張る。pを固定するとそのframeはGL3で、残る二場の16係数は全frame上で階数12の斉次線型系となる。半単純・冪零の両frameを含め、階数4の核束は既約である。相手側のLie閉性は仮定しない。

直線型核束は既知のMの滑らかな点π_M*を含む。点型核束の代表Π_ptには、Π_pt+tΔという実Poisson一次族があり、t=1で正確にπ_M*+π_M1へ入る。端点の全Jacobi／M実族の微分が65／19で相補的なので唯一の通過成分がMであり、既約一次族の全体、続いて既約核束の全体がMへ帰属する。Π_pt自身もJ65で、帰属を証明した後に滑らかさを得る。単なる端点の所属と閉性だけではこの結論は出ない。

再現は `check_product_puremixed_parabolic.py`。全48係数同値、全4正常核、rank落ちのイデアル、普遍Jacobi、既存族との等号、65／19の証明書を含む。各正常形の全係数と零枝は原稿に置く。この既存結果と前節の一般支持の還元を合わせ、全mixed6を帰属する。mixed7・mixed8の全帰属は後続節で扱う。固定P0の成分とその局所構造は別に検討する。

<a id="rank-seven"></a>

## 純混合階数七の支持一型・全Jacobi解・全帰属

**A=B=0、mixed7の全Poisson閉点はMに属する。** 統括は[七次元支持の全Jacobiと帰属](../papers/sections/product_puremixed_rankseven_jacobi.tex)の `thm:product-puremixed-rankseven-membership`。まず[Cartan三形式と七次元支持](../papers/sections/product_puremixed_rankseven_cartan.tex)の `thm:product-puremixed-rankseven-support` により、両支持を S0=Z0⊥、Z0=E02+E10+E21、Z0³=I へ定数射影共役する。一般の跡直交元Zはtr(Z²)=0かつdet Z≠0を満たす。両支持はこの一つの共役型を持ち、[S,S]=sl3なのでともに非Lieである。支持型の還元、全Jacobi解、M帰属を別々に証明している。

第一支持Sから第二支持Tへ向かう跡双対写像Rを使うと、片側Jacobiは全pに対する[R(n_p),R(n_p)]=0、n_p={pα:α(p)=0}となる。Cartan三形式φ(A,B,C)=tr(A[B,C])の引き戻しτ_Rは、これらの二平面上で消える三形式の11次元空間Wに入る。[T,T]=sl3によりrad τ_R=ker R=CZが厳密に成立する。Wはφとdet(Av,Bv,Cv)のvに関する十係数で張られ、全Jordan型の収縮条件が上の支持型を強制する。これは六平面への帰属定理を七次元支持の超平面へ流用する議論ではない。

完全な再現入力には、S0の基底

\[
H_1,H_2,E_{02},E_{10},E_{21},E_{01}-E_{12},E_{12}-E_{20}
\]

に関する全49係数のC∈GL7を用いる。括弧行列Bと外積三次式行列Wを作り、B(Λ²C)Wᵗ=0とW(Λ²C)Bᵗ=0を双方課す。`fixed_support_equations` が変数を制限せず全系を生成する。M内のmixed7点から実Krylov共役で得る有理点C0は原稿に全49係数を表示し、det C0=−1/9、全Jacobi微分の階数43、左右それぞれの微分も階数43である。固定支持での接空間六次元はこの点の厳密な値である。全解の六次元性と帰属には、次の普遍正常形と既約性を用いる。

再現は `check_product_puremixed_rankseven_cartan.py --certificates`。80×56の一定線型系の階数45と11個の独立な核、全(a,b)の半単純収縮、残る全Jordan型、C0のJacobiと微分を厳密検算する。45次小行列式は100 mod101。任意支持に対する根基の同定と正常化の論理は原稿にあり、独立したAIによる読解も実施した。人間の査読・形式証明・文献上の新規性の網羅的確認とは区別する。

### 二つのCartan引き戻しから全Jacobiへ

[三形式の双線型形式](../papers/sections/product_puremixed_rankseven_metric.tex)の `thm:product-puremixed-rankseven-gl3-normalform` では、七次元三形式から作る二つの非退化双線型形式の積が1+6の固有空間分解を与える。六次元三形式の自己準同型でさらに3+3に分け、二つの根三平面を保存する型を排除する。ω²+ω+1=0、d=ω−ω²、Z=diag(1,ω,ω²)、L=diag(ω²,1,ω)とし、根三平面U,V'の間を交換する作用素を

\[
R(Z)=0,\quad R(Z^2)=aZ,\quad
R|_U=P:U\to V',\quad R|_{V'}=Q:V'\to U,
\]
\[
a\ne0,\qquad Q=a^2L^{-1}P^{-\mathsf t}L^2,\qquad
\det(P/a)=\omega
\]

と書く。これは全49係数から得た必要十分なCartan引き戻し正常形であり、この段階の九次元パラメーター全体をPoissonと見なさない。

[全Jacobiの解](../papers/sections/product_puremixed_rankseven_jacobi.tex)ではH'=PLP⁻¹に残る交換子条件を課し、H'=tL²+N_cycleへ還元する。N_cycleは三つの巡回成分n0,n1,n2を持ち、条件は

\[
t^3+n_0n_1n_2=1
\]

となる。Qの関係を保持しているため反対側Jacobiも従う。三次超曲面は滑らかで既約な三次元空間であり、各H'の順序付き固有基底の行列式を指定した二次元トーラス束とa∈C*を合わせると、固定支持の全解は既約六次元になる。係数が零となる枝も三次超曲面上に含めており、一般点だけの正常化ではない。

既知のπ_M*+π_M2はこの族に入り、固定pure零の全64方向Jacobi微分の階数は45であり、45次小行列式は57 mod101である。dim M=19と接次元19の一致により、P0でこの点を通る成分はMだけになる。固定支持の全解の既約性、両支持の共役軌道、Mの閉性から全mixed7をMへ帰属させる。49変数に制限した微分rank43と、固定pure零の64変数の微分rank45を取り違えない。

再現は `check_product_puremixed_rankseven_metric.py` と `check_product_puremixed_rankseven_jacobi.py --certificates`。前者は二つの双線型形式・固有分解・全PのCartan恒等式、後者は残余Jacobiの係数・三次関係・固定pure零の非零小行列式を扱う。全解の既約性と成分帰属の証明は原稿を参照する。最終実行・独立読解の確認状態は[原稿案内](../papers/README.md#現行版の確認状態)に集約する。

<a id="spectral-cubic"></a>

## 高混合階数の三次代数束と零スペクトル三次式

ここでは[スペクトル三次式の節](../papers/sections/product_puremixed_spectral_cubic.tex)に合わせ、R:g_y→g_xを用いる。前節のRの跡転置である。mixed7/8ではRは全n_p上で単射であり、その像E_RはP(V_y)上のΩ¹に同型な二次元部分束となる。可換二平面U⊂sl3はCI⊕Uという三次元結合代数に拡張されるので、通常の行列積からA_R=O⊕E_R≃O⊕Ω¹という三次有限局所自由可換代数が得られる。これは片側Jacobiからの構成であり、反対側もR†を用いて別に課す。

跡零の局所基底u,vで乗法は四係数a,b,c,dから一意に定まり、β(su+tv)=(bs³−3as²t+3dst²−ct³)u∧vがその全乗法を記述する。大域にはβ_R∈H0(Sym³T(−3))≃Sym³V_yとなり、双対射影平面上の三次式である。元の二つのpure三次式とは異なる。局所乗法を直接証明しているため、非被約な三次代数も含む。Mirandaの三重被覆との関係と確認箇所は[文献ノート](literature.md)を参照する。

**β_R=0はmixed7では不可能であり、mixed8では同表現・双対Casimirの二つのG×C*軌道に限る。** 零三次式はE_R²=0と同値で、最小冪零旗多様体への線型写像を用いて証明する（`thm:product-puremixed-zero-spectral-cubic`）。同表現π_sはMへ、双対π_CはP0_8へ属する。同表現の純混合pencil Ψ_(t,u)=tπ_s+u(r_s−h_s)も全体がMへ入る（`cor:product-puremixed-same-pencil-monopole`）。根拠は既帰属点Ψ_(1,1)における固定pure零の64列Jacobi微分の階数45とdim M=19であり、これにより通過成分がMに一意化される。pencilの既約性とMの閉性を続けて使う。一点の所属だけを帰属の根拠にしていない。

Mの四パラメーター族(h,x,y,z)のスペクトル三次式は

\[
F_R(\xi)=h\xi_0^2\xi_1-x\xi_0\xi_1^2-h\xi_0\xi_2^2
          +y\xi_1^3-z\xi_1^2\xi_2.
\]

全パラメーターと全アフィン点で乗法・跡・この式の一致を検算している。mixed7は前節で全帰属し、mixed8も次節のCartan開軌道によって全帰属する。スペクトル三次式はMの幾何や局所構造の解析に再利用できるが、その全型別分類を全帰属の前提にはしない。

### 片側Jacobiだけでは不足する具体例

Mの(h,x,y,z)=(1,0,1,0)に対応するRの値を全て行列転置し、R'=transpose∘Rとする。元の混合係数行列はdet C=1なので、R'も混合階数八である。転置は可換性を保つため[R'(n_p),R'(n_p)]=0は全pで成立する。しかし

\[
R'{}^\dagger(E_{01})=-E_{12},\qquad
R'{}^\dagger(E_{02})=\operatorname{diag}(1,1,-2)/3,
\]

の交換子はE12≠0である。E01,E02∈n_e0なので反対側Jacobiは成立しない。従って三次代数束の分類をそのまま全Poisson分類と同一視できない。

再現は `check_product_puremixed_spectral_cubic.py --certificates`。四係数の普遍乗法、Mの普遍三次式、Casimir二型の写像の同定、同表現pencilの全Jacobi、固定pure零の45次minor50 mod101、片側だけ成立する上の反例を含む。零三次式の任意支持への分類は原稿の旗多様体の証明に依存し、有限標本計算の一般化ではない。


<a id="rank-eight"></a>

## 混合階数八の全帰属と純混合全体の閉点帰属

**mixed8の純混合Poissonテンソルは全てM∪P0_8に属する。** Mに属さない点は、左右の射影共役と非零尺度を除いて双対Casimir点だけである。証明は[開Cartan軌道と全mixed8帰属](../papers/sections/product_puremixed_rankeight_cartan.tex)の `thm:product-puremixed-rankeight-membership`。スペクトル三次式の滑らかさ・非零性には仮定を置かない。

可逆作用素Rでは、片側JacobiとR*φ∈Wが同値となる。Cartan三形式の安定化群はμ3×Aut(sl3)で、そのGL8軌道は56次元の開集合である。軌道写像を11次元線型空間Wへ制限すると、可逆な片側Jacobi解Hは滑らかで19次元となる。安定化群の六連結成分のうち三つずつが連結な尺度作用によって結ばれるので、Hの既約成分は高々二つである。実際にはMの可逆部分と、その値の三次行列を転置した族の二成分で尽くされる。IdはMに入るが、転置作用素は固定pure零の接次元9を持つ双対CasimirなのでMには入らず、二成分は相異なる。

第二成分に反対側Jacobiを課すと、跡転置F=R†についてbΛ²Fが括弧写像bの核を殺す。この核は、共通像と共通核の二つの冪零二平面族から来る10+10次元の直和である。従って[FX,FY]=B[X,Y]となり、Cartan三形式の交代性からC=B†Fは[CX,Y]=[X,CY]を満たす。sl3のこのquasicentroidは尺度だけなので、FとRはLie自己同型の尺度倍となる。同表現型はM、双対型はP0_8へ帰属する。行列自体の転置と跡転置を区別することがこの段階で必要である。

再現は `check_product_puremixed_rankeight_cartan.py --certificates`。無限小安定化群の56×64行列は階数56・minor95 mod101、括弧核の28×20行列は階数20・minor8、quasicentroidの288×64行列は階数63・minor43である。双対Casimirの固定pure零接次元9も再現する。安定化群はLêの既知定理と比較し、このsl3の場合は無限小計算とnormalizer・Schurの補題から自証している。二成分の上界と全帰属は本文の幾何・線型代数の証明であり、有限標本の外挿ではない。

`cor:product-puremixed-all-membership` は一般Poisson階数二以下の既証分類、混合階数二のCartan帰属、混合階数三・一般Poisson階数四の帰属、mixed4〜8の各定理を合わせる。これで全purezeroの閉点が全Poisson概型の既知成分へ入る。固定P0の四成分での被覆はこの系からは従わず、実際に次の族が反例を与える。

<a id="fixed-pure-components"></a>

## 固定P0の正確な五成分とD0の長さ六横断環

共線三空間h_pと可換冪零二平面n_pを用い、D0=⋃_(p,q) h_p⊗h_q、N_x^0=⋃_p n_p⊗sl3、N_y^0をその因子交換とする。D0は閉既約13次元族で、一般混合階数は三、一般Poisson階数は二である。N_x^0、N_y^0は閉既約18次元族で、混合階数は高々二である。一般Poisson階数二と四の分類を合わせると、固定P0内ではこれら三族と四つの既知成分による七つの閉既約族の被覆が得られる。後述のN_x^0,N_y^0⊂Mにより、五成分で尽くされる。

D0の一般点は既知四成分のいずれにも入らない。標準h_pの基底をH=diag(2,−1,−1),E01,E02とし、係数行列C=I3を取る。この点はD0のG×C*稠密軌道上にあり、固定pure零Jacobi微分の階数47、接次元17を持つため19次元Mには入らない。mixed3なのでmixed≤2という閉条件を持つP0_2にも入らない。P0_4の一般支持の導来像は共通核を二次元持つが、D0の支持h_pの導来像〈E01,E02〉の共通核は一次元である。この条件は全括弧を縦積みした行列のrank≤1という多項式閉条件なので、P0_4の境界でも破れない。最後にD0の稠密軌道は13次元であり、9次元P0_8には含まれない。

N_x^0のM帰属には、Mの点(h,x,y,z)=(1,2,3,4)を第一因子の行列g=[[1,1,1],[1,2,3],[1,3,6]]で共役した後、E01,E02成分へ射影する。これは全体尺度tとdiag(t⁻¹,1,1)の共役を組み合わせた一径数極限として得られるので、その像qはMに属する。この点の固定pure零Jacobi微分は階数45、45次minorは45 mod101であり、P0はqで19次元の滑らかな概型となる。通過成分Mの一意性とN_x^0の既約性からN_x^0全体がMへ入り、因子交換不変性でN_y^0もMに入る。有限jetの消失から帰属を推測する必要はない。

これにより固定P0の既約成分は正確に次の五つである。

| 成分 | 次元 | 一般混合階数 | 一般Poisson階数 | 固定P0の一般局所状態 |
|---|---:|---:|---:|---|
| M | 19 | 8 | 4 | 滑らか |
| P0_2 | 16 | 2 | 4 | 滑らか |
| P0_4 | 16 | 4 | 4 | 滑らか |
| D0 | 13 | 3 | 2 | 横断A6、長さ6・Hilbert(1,4,1)、Gorenstein・非完全交叉 |
| P0_8 | 9 | 8 | 4 | 滑らか |

D0の稠密開軌道の任意の点qにおいて、固定P0の全完備局所環は

\[
\widehat{\mathcal O}_{\mathcal P_0,q}
\simeq\mathbb C[[t_1,\ldots,t_{13}]]\widehat\otimes_{\mathbb C} A_6,
\qquad
A_6=\mathbb C[[z_0,z_1,z_2,z_3]]/Q,
\]
\[
Q=(z_0^2,z_0z_1,z_0z_3,z_1^2,z_1z_2,
z_2^2,z_2z_3,z_3^2,z_0z_2+z_1z_3)
\]

と決定される。A6のHilbert関数は(1,4,1)、長さ6、埋込み次元4で、Gorensteinかつ非完全交叉である。極大イデアルmはm³=0、m²≠0を満たす。従ってD0上での固定P0の一般接次元は17、横断接次元は4となる。これは接錐だけの記述ではなく、群・尺度の軌道に沿う形式分解を含む全局所環の結論である。

証明は[放射成分の全局所環](../papers/sections/product_puremixed_radial_local.tex)の `thm:product-puremixed-radial-local-ring`、再現は [check_product_puremixed_radial_local.py](../computations/check_product_puremixed_radial_local.py)（`--certificates`で有理数体上の階数証明書を出力）。詳細な消去とNakayamaの証明は原稿を参照する。固定P0の五成分の全交叉、D0の軌道境界を含む特殊点の局所環は未決であり、全84変数Poisson概型の局所環へこの結論を移してはいない。

五成分尽性の証明は[固定pure零の五成分](../papers/sections/product_puremixed_five_components.tex)の `thm:product-puremixed-five-components`、再現は `check_product_puremixed_five_components.py`。D0は全Poisson概型では既存成分R_△に含まれる。固定P0の成分分類と一般横断長さの決定は、全Poisson概型の認定成分数106を増やすものではない。
