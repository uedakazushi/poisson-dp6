# 四次元積：二次曲線＋直線とモノドロミー

2026-12-10 / v0.58。この純粋型の全帰属は完了している。有限還元、整数共鳴、座標同定、流用できない仮定を保持する。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

## 利用範囲

全帰属の主定理は[分類入口](../papers/sections/product_conic_exhaustiveness.tex)の `thm:product-conic-line-pure-exhaustive`。ここに新しい未分類入力を想定して探索を戻さない。再利用時は、水平残余の曲線と第二pureの零曲線、射影モノドロミーとSL3の持上げ、割線と接線の仮定を区別する。特に[原始次数四のゲージ](#primitive-gauge)は、既約三次の次数上界を可約pureへ流用できない具体例である。特殊点の全局所環は[局所構造ノート](product_local_geometry.md)に分けた。

## 二次曲線と割線を持つ七つの成分

A_MPは `(ab−1)∂a∧∂b+(1−4cd)∂c∧∂d+(a∂a−b∂b)∧(c∂c−d∂d)+b∂a∧(2c²∂c+(2cd−1)∂d)` のG×C*軌道閉包で、A_PMは因子交換である。混合rank2、左右のaffine支持の導来直線がそれぞれ最小冪零／主冪零である。Jacobi微分68・軌道微分16、整数JD=0、非零小行列式mod101は1/69、交換点では92/79。全概型の一般点は滑らか16次元。両純粋三次が二次曲線＋割線でも、従来のC17やZ_CC17だけでは尽くされない。

A_MMはμ_p,z=(ab−1)∂ab+(cd+z)∂cd+h_x∧h_y+p∂a∧∂dのG×C*軌道閉包である（thm:product-minimal-minimal-component）。全パラメーターでJacobiが成り立ち、Pfaffianは(ab−1)(cd+z)−pbc。pz≠0は(a,b,c,d)→(a/p,pb,c/z,d)でμ_1,1に移る一つのG軌道であり、全族が同成分に属する。μ_1,1のJ68/D16から16次元成分性と一般滑らかさを認定し、一般mixed2・rank4・G軌道15となる。左右の導来直線がともに最小冪零でA_MP/A_PMと異なり、両pureが真の二次因子を持つのでL_CTやWとも異なる。F(a,b,c,d)=(d,−c,−b,a)による−F_*μ_1,1=μ_1,1から因子交換で不変。構成・相異性・交換の全証明はaffine_secant節、検算は同checker。

Q_srの全一次族は本文 eq:product-conic-log-family を参照。純粋成分は `A=2(1+tb)(b−a²), B=d(1+2cd+tc²)`、混合支持は左がsl2、右が二次元可換イデアルへスカラーとして作用する三次元可解代数で、混合rank3。Q_rsは因子交換。t=1でJacobi68・G×C*軌道16、小行列式43/75。t=0で両側の直線が接線になり、群軌道＋族微分は16、小行列式43/26、群とスカラーのみでは15。従って接線点も滑らか16次元で、tが横断方向を与える。全族JacobiとPfaffianは整数多項式恒等式。Qの一般退化因子の双次数はsrで(2,0),(0,1),(1,2)、rsでは交換する。

各対の二成分は内在的混合支持のLie型から区別する。G×C*の16次元軌道が各成分に開稠密なので、同じ成分なら二つの開軌道が交わる。四成分と既存16成分の分離には、一方pure零、三直線の積、mixedrank≤2という閉条件を使う。純粋曲線の型だけによる成分判定はできない。証明と恒等式の所在は thm:product-affine-secant-components、thm:product-conic-log-components。再現は `check_product_affine_secant_components.py` と `check_product_conic_log_components.py`。

B_x/B_yは本文 eq:product-borel-secant-family の一次族β_tから得る17次元成分。t≠0は全てG共役で、G×C*の開軌道を持つ。一般mixed4、両pureは二次曲線＋割線。左右の導来代数は三次元Heisenberg代数で、その中心による商上の固有値は(2,−1)と(−1,−1)。この重根の有無からswapを区別する。t1でJ67/Dorbit17、minor64/12、交換点は68/61。t0はmixed2、軌道16だが族方向を加えると17、minor30/8なので全概型の滑らかな境界。Pfaffianはr=b−tcで `(1+2cd)(ar−1)−cr²`、一般退化因子は(1,0)+(2,3)でswapは交換した双次数。共鳴r=0のC-log点は、明示一次族と因子交換を含む射影座標同値によってB_yへ帰属する。checkerは有理数演算だけでこの座標同値も再現する。

<a id="primitive-gauge"></a>

### 可約pureで次数三の上界が壊れる具体例

B_xの接続は、f=ab−1に対してdet1の有理行列N0を用い `Ω=N0⁻¹dN0` と書ける。原始化したN=fN0を同次化すると次数4、`detN=x0⁶(x1x2−x0²)³` となる。表示は本文の「四次の原始有理ゲージ」に集約した。原始性とゲージの定数左行列・有理scalarを除く一意性から、次数3以下には下げられない。これは既約三次の次数上界を可約pureへ移す方法の具体的な障害であり、非自明なモノドロミーだけが高次数の原因ではない。

## 三次元可解支持の四成分

h_x=a∂a−b∂b、e_y=c∂c+d∂dとすると、τ_x=(ab−1)∂ab−cd∂cd−h_x∧e_y+∂a∧∂d+∂b∧∂cからT_x、因子交換からT_yを得る。G×C*軌道閉包は滑らかな一般点を持つ16次元成分で、mixed3・rank4。左右の支持はともに二次元可換導来イデアルを持つ三次元可解代数で、商作用の固有値比が−1と1。両支持が共通完全旗を持つという閉条件が、主sl2および1⊕2型sl2を持つQ/D^resとの相違を与える。

T_xのPfaffianは−ad(bc+1)+cd+bc+1。aについて一次で二係数が互いに素なので既約で、反標準斉次化の因子双次数は(1,0),(0,1),(2,2)。純粋曲線はconic+secant／triangleでswapを区別する。証明はthm:product-translation-components、prop:product-translation-distinction、検算はcheck_product_translation_components.py。

さらに主原稿thm:product-weighted-solvable-componentsのυ_xと因子交換からU_x/U_yを得る。両支持は可解だが、その二次元可換導来イデアルへの商作用の重みは左が(−1,−2)、右が(1,−2)。Tの支持とはLie代数としても異なる。U_xのPfaffianは2c(bc−1)(2abd−b²c−2d)、既約因子の双次数は(0,1),(1,1),(2,1)である。Tには両側の純粋因子があるがU_xには(1,0)因子がなく、U_yには(0,1)因子がない。この閉因子条件でも成分を区別できる。全Jacobi・68/16証明書・支持の再現はcheck_product_weighted_solvable_components.py。

## 二次三角ゲージと三角形型の六成分

W_{j,x}（j=1,2）はf=ab−1、h_x=a∂a−b∂b、X_j=j a^{j−1}∂b、K_r=rc∂c+(r+1)d∂dを使ったη_{j,r}=f∂ab+jr cd∂cd−h_x∧K_r+X_j∧c∂dのG×C*掃引閉包である。因子交換と合わせて四つの16次元成分、一般mixed2・rank4・G軌道14次元となる（thm:product-quadratic-block-components）。r=2でJ68/D16、両側の導来直線は最小冪零。二次曲線側の支持の共役不変量tr_3(H²)/(tr_support ad H)²=2/j²がj=1,2を区別する。L_CTとの違いは同側の主冪零／最小冪零型であり、A_MP/A_PMとは純粋三次式の三直線条件で異なる。

V_x/V_yは17次元・一般mixed4・rank4の成分で、G×C*の稠密開軌道を持つ（thm:product-triangle-four-components）。ν_t=ν_0+t∂b∧c∂dで全Jacobi恒等式が成立し、t≠0は全てG共役。ν_1ではJ67/Dorbit17、ν_0では軌道とスカラー方向16・族方向を含めて17なので、ν_0も全概型の滑らかな境界である。一般純粋曲線はconic+secant／triangle。mixed≤4と片側純粋三次式が三直線の積という閉条件により、既存17成分およびswapを区別する。全式・証明は本文、再現は `check_product_quadratic_block_components.py`（SymPy使用）と `check_product_triangle_four_components.py`（標準Pythonのみ）。

## 二次曲線・直線型の複数平方固有値の全帰属

A=(ab−1)∂ab、projective monodromy [T]=[diag(1,λ,λ)]、λ²≠1を仮定する一般階数四構造は、Z_CT∪D_x∪W_1,x∪W_2,xで尽くされる（thm:product-scalar-block-exhaustive）。水平残余の被約性や初期ゲージの次数は仮定しない。定数1+2分解と不変三次式から水平残余はy0Q(y1,y2)、接続はM⁻¹dM+rI_2 dlog fとなる。

Qが相異なる二因子を持つときは各行を原始化する。正則なPfaffianと単純極条件から原始行列式Δは1またはC、行次数は(0,0),(1,1),(0,2)に限る。最後の二次三角表示では底への非依存条件がq p+r(bp_b−ap_a)=hfとなり、剪断後はp=a,b,a²,b²の四重みだけが残る。a,bの交換で二組を同定してW_1,x/W_2,xへ帰属する。Qが平方の場合は境界のSmith指数と水平係数の付値が±n_Dとなることを用い、三つの可能次数型を尽くす。二つは平方性または定数・ab係数の比較に反し、残る型ではMが定数、接続はrI_2 dlog f、B=q c²となる。B=q c(c+εd)への変形によりZ_CTへ帰属する。証明はprop:product-square-block-logarithmicと上記主定理。

接線型A=(b−a²)∂ab、同じ射影diag(1,λ,λ)、λ²≠1でも、平方・非平方の水平二次式を尽くし、Z_CT∪D_x∪W_1,xへ全帰属する（thm:product-tangent-scalar-block-exhaustive）。一次行列式M=[[b,a],[a,1]]の固定pure条件はQ=−r z2²、B=−(r+1)c²のみを与える。M_ε=[[b,a],[a,1+εb]]、Q_ε=r(εz1²−z2²)、B_ε=−(r+1)(c²−εd²)という普遍変形でD_xへ入る。二次三角型の作用素E=∂a+2a∂bは二次以下の多項式上で冪零であり、非平方Qではq−rEの可逆性から定数型に還元する。平方S=qc²/fの残る型はp=(q/r)a+νf+μ、B=0で、f_t=b+t²b²−a²とp_t=(q/r)(a+tb)による明示族がW_1,xへ帰属する。初期ゲージの次数や残余の被約性を追加仮定にしない。

非自明な二次元Jordanブロックも両source型で尽くした（thm:product-jordan-block-exhaustive、thm:product-tangent-jordan-block-exhaustive）。[T]=1⊕λJ2、λ²≠1のrank4は、f=ab−1またはb−a²、E_f=h_xまたは∂a+2a∂bとして

π=f∂ab+qc²∂cd−E_f∧(r(c∂c+d∂d)+κc∂d)、qκ≠0、exp(−4πir)≠1

だけであり、全てC-logでZ_CTに属する。原始水平平方の次数三型を分け、一次行の全大域条件と定数行の閉性を解く。接線型でも見かけ上残る上三角解は有理ゲージでスカラーmonodromyとなり、Jordan仮定から除かれる。B_ε=q(c²−εd²)、K_ε=r(c∂c+d∂d)+κ(c∂d+εd∂c)による変形と、必要ならsourceの割線化でSNCへ入る。

従って滑らかなCとLの和をpureに持つrank4では、割線・接線の双方で「T²に二つ以上の異なる固有値がある」全域が既知成分に属する（cor:product-conic-line-multiple-square-eigenvalues）。T²の三つの固有値群は定数対角型、1+2型は上の半単純/Jordan分類へ還元する。ブロック内の固有値が符号だけ異なる場合も、T自体の単純スペクトルからC-logとなる。非半単純な場合には、この条件を「T²が非スカラー」と置き換えない。非半単純三型は下の中心化環とFuchs共鳴の議論で全帰属し、自明型Iと位数二diag(1,1,−1)も水平残余別の全分類で尽くした。射影型の数を成分数と混同しない。全係数比較・普遍Poisson変形・W_1への座標同値は `check_product_quadratic_block_components.py` で再現する。

## 二次曲線＋直線の純粋型の全帰属と補助構造

二次曲線＋直線でCに沿って対数的な全rank4分岐は、割線型・接線型の両方で尽くした。割線型は五つの行列標準形と成分への帰属を用いる。帰属先は第一因子の向きでS/Z_CC/Z_CT/L_CT/C/A_PM/B_y/Q_sr（thm:product-secant-conic-log-normalforms、prop:product-secant-conic-log-known-membership）。割線sourceは非対数型も全て帰属済み。接線sourceの非対数型も、全モノドロミー型と水平残余型を合わせて全帰属済みである。二次曲線に沿う対数性を課すとΩは三つの大域形式と定数行列M,N,Pで書け、平坦性は `[M,N]=−N/2,[M,P]=−P/2,[N,P]=0` となる。接線型で残る純粋Bの条件は `D_M B=β(M,N), D_N B=−2β(M,P), D_P B=β(N,P)`。独立なN,Pが共通核型なら唯一BからQの接線点が得られ、共通像型ではB=0となる。これはrank2に限定しない有限行列系である。接線型ではP=0ならB=2β(M,N)+K、D_MK=D_NK=0であり、minimal Nの半単純共鳴はr=0,1/4,1/3に限る。f_t=(1+tb)(b−a²)、R_t=−(E+tF)⊗M−H⊗N+F⊗Pを使い、t=−s²、P=sN、B_s=2β(M,N)+K+2sB_secとすれば全て割線へ持ち上がる。upper Jordanのr=1/3,M=M_r+vE02は、p=(3r−1)q/v,t=−p²とした明示族でL_CTへ入る。行列が非半単純な例外を単に半単純化して落とさないことが重要である。完全な証明はthm:product-tangent-conic-log-exhaustive。

接線型では `z=b−a²` により補集合がA¹×G_mとなる。一般の単純極flat Ωは `Ω=G⁻¹dG+G⁻¹RG dz/z`、`G∈GL3(C[a,z,z⁻¹])`、`detG=c z^(−trR)` と書ける。Rの跡は整数だが零とは限らない。Fuchs型横断方程式の有限増大と有理型Hartogsでゲージを有理化する。T=exp(−2πiR)に対し、二次曲線のmeridianはT、直線はT⁻²。異なるモノドロミー固有値群への射影はFuchs接続の元の正則格子へ延長するので、T²の各固有値群は大域定数ブロックとなる。T²が単純スペクトルならΩ=P dlogzでmixedrank≤1、残る条件はL_vP B=0。定数2+1分解がなければ射影Tは I、diag(1,1,−1)、J2(1)⊕1、J3(1)、J2(1)⊕(−1)の五型である。この還元の証明は product_tangent_conic_monodromy.tex。後三型の全帰属は下の中心化環・Fuchs解析により完了した。

水平残余三次C0が滑らかならΩ=0である（prop:product-conic-line-smooth-residual-exclusion）。非自明射影monodromyはC0のPoisson安定化群E[3]から位数3・単純squareとなり、mixed≤1と安定化Lie代数零により除かれる。自明の場合は境界一般点でN=G(s)diag(1,t^p,t^q)H、S=C0(Ny)/detNの単純極から(p,q)=(0,1),(1,1),(1,2),(1,3)のみ。極係数の一致が001と013を排除し、011/012では境界P1からC0への非定数写像を強制するので不可能となる。Hを除いた後はBがsourceに依存してよいが正則であることだけを用いる。

非自明Jordan型の水平三次式は、J2⊕1でF3(y1,y2)、J3でy2[c(2y0y2−y1²)+d y2²]、J2⊕(−1)でy2(c y1²+d y2²)。射影order2型はy2(Q(y0,y1)+c y2²)。SL3持上げのscalar三乗を含めた不変式であり、曲線の射影不変性だけではない。J2⊕1では三つの線型因子が個別に保存され、Pfaffianの大域因子はsourceのL^αC^βと(d_i,1)三つで、Σd_i+α+2β=3。J3では(d,1),(e,2)とsource因子でd+e+α+2β=3。二次因子は線型因子に接する。この有限次数表と被約三直線のpencil排除は有効な補助知識として保持する。非半単純三型の全帰属は、因子別の全行列表示を経ずに以下の一定中心化環とFuchs共鳴から証明した。有限射影モノドロミーでは因子次数と境界格子を引き続き用いる。

二次曲線＋直線の純粋型には未分類入力を残さない。初期ゲージの次数を仮定せずに得た有限次数表を、全e=1、全d=0、e=2,d=1の三付値型まで尽くした結果である。原始次数四のB_xを含むため、被約既約pureの基本群・単一因子detN・次数三以下の上界を別の水平残余へ流用してはいけない。後続の三角形・二重直線型の尽性を合わせると、非零sourceで残る純粋式は共点三直線x0x1(x0+x1)と三重直線x0³である。これらでは全64混合係数と第二pureの十係数を保持する。pure零の型には[純混合ノート](product_pure_zero.md)のco-Higgs再記述を使う。純粋曲線のSNC性と全Pfaffian因子のSNC性は別条件であり、既知成分のpure型・混合rank・退化因子・実際の座標同定を併用する。

## 有限モノドロミーと水平曲線型の還元

自明型で相異なる共点三線の水平残余は全帰属済み（thm:product-trivial-concurrent-exhaustive）。既存の原始因子次数還元と全十六代表の計算は、非自明J2を最後の除外以外では使わない。二定数線の接線族u=0はW_1,x∩W_2,x、最後の012点χは `D=[[x0,0,0],[-x2,x2,−x1],[0,−x1,x0]]`、detD=L C、N=adjDによりH_xへ入る。u≠0のtacnode局所環はu=0へ流用しない。

三角形残余で各線が個別に保存されるなら、原始三行R_hの行列式はΔ=C^kL^l、k,l∈{0,1}、Σd_i=2k+l≤3。接続はΩ=(R⁻¹dR+R⁻¹diag(r_i)R dlog f)_0、水平残余はκ∏(R_i y)/detR。固定Rに対する大域性と第二pureの条件はr_iの二差とκにアフィン線型である（lem:product-triangle-primitive-frame、prop:product-triangle-frame-linear-system）。C上の左核は正確に二つの等しい留数に支えられ、対応する二行の外積はCで割れる。L側の留数はdiag(−d_i−2r_i)。これで次数111を排除し、自明型のΔ=CLを次数012へ絞る。この場合r=(1,0,0)に規格化でき、N_hの三行をCR_1,LR_2,R_3としてD=adj(N_h)/(CL)が線型、N_h=adjDとなる。第二pureの残余核も零なのでH_xに入る（prop:product-triangle-CL-reduction）。Δ=Cの型は定数ブロック分類へ入り、接線型の非対数三角形はない。共点型と合わせ、自明型の全被約三直線はS∪H_x∪Z_CT∪D_x∪W_1,x∪W_2,xへ帰属する。原始行の次数上界であり、任意の展開ゲージの次数≤3ではない。

位数二の水平三次式はy2(Q2(y0,y1)+c y2²)。滑らかな二次曲線＋割線、三角形、二線が交換される共点三線、二重線＋別線、三重線だけが可能で、滑らかな二次曲線＋接線は現れない（lem:product-order-two-residual-types）。三角形ではP=R⁻¹E22Rの分母ΔのC因子が正則延長で消去されるのでPは一次以下。階数一行列の線型空間の性質から一定像／一定核の二形になる。一定像型の全式はα1切片へ帰属する。一定核型では水平中心hが一次以下で、target拡大による極限で既知D/Wの線型接続へ帰着する。全一次中心の係数比較は、Dではr=−1、W2では定数中心のみ、W1ではr=−1/2または−3/2を与える。位数二からr=−1を除き、−1/2はα1切片、−3/2がYとなる。従って位数二の水平三角形は全帰属済みで、接線sourceでは全てC-log（thm:product-order-two-triangle-exhaustive）。

位数二で滑らかな二次曲線＋割線の水平残余について、一般の次数六以下の射影（prop:product-order-two-bounded-projector）をC非対数の条件で強めた。局所指数は(0,1,r)、r∈1/2+Z。極照合とdetQの次数からr=1/2だけとなり、ord_Cδ=2、ord_CdetQ=3を得る。Φ=L^αC^βℓqの可能次数は(d,e,α,β)=(0,2,1,0),(0,3,0,0),(1,2,0,0)。Pは二次以下、(ℓ/L^d)^3が水平である（prop:product-order-two-sharp-degrees）。d=0では発散零のアフィン接続へ還元し、最高二次部のD/W1/W2と全十六平行移動変数を解いてD_x^res∪B_y∪Cへ全帰属する。接線sourceはこのd=0非対数型を持たない。

(d,e)=(1,2)ではP=vℓ、ℓ,vは一次以下、ℓv=1。Ω=(Vda−Udb)/fに対してℓV=fℓ_a、ℓU=−fℓ_b、Vv=−fv_a、Uv=fv_bである（cor:product-order-two-linear-pair）。ℓの三係数が独立ならℓ=(1,a,b)、v=(1+ra+sb,−r+tb,−s−ta)^tと書け、全係数消去により割線型はC、接線型は存在しない（thm:product-order-two-fullrank-line）。係数rank2ではℓ_hv_h=L²により基点がL上にあり、ℓ=(1,h,0)、v=(1−ρh,ρ,σ0+σ1a+σ2b)^tとなる。割線ではh=a,a−b、接線ではh=a,bの四入力。割線h=aは六代表へ還元し、唯一の残余族はC-log、h=a−bは非零ρと全zを保持して全解を排除した。接線は十一代表へ還元し、残る三つのPoisson族のPfaffianはline×rank2二次式、line×平方、零のいずれかで、滑らかな二次因子はない。全64混合係数・全10純粋係数のイデアル等号で特殊値も含めて尽くした。従ってこの滑らかな水平残余型は全帰属済みで、割線非対数型はD_x^res/B_y/C、接線は全てC-log。再現は二つの `check_product_order_two_pencil_*.py`。水平立方のL三次極を無視して自由な大域変形項として加える議論は使わない。

位数二の共点三線と二重線はC0=z2(z0²+c z2²)として同時に扱う。C非対数の一般点では正則2+1分解と二次元の次数付き格子から指数(0,1,r)、r∈1/2+Z、非零極kE10を得る。二次元ゲージの第一列u=(u0,u1)に対してu0²/detG=−a0rk、det(u,u')=k detG。従って有理関数w=u1/u0がdw=ω_A/rを満たす。展開行列を二つの有理行とsqrt(f)倍の有理行に取れるため、wは局所解析関数だけでなくCの関数体上にある。割線ではω_A=−ds/sの非零留数と矛盾し、共点三線・二重線ともC-log。三重線では非対数極−rk y0²y2とS=g y2³の極係数が一致しないので両sourceでC-log。これらと滑らかな残余・三角形の分類を合わせ、割線sourceの位数二を全て尽くした（thm:product-order-two-secant-exhaustive）。

接線sourceの共点三線・二重線ではw=−a/r+w0なので旗写像は次数一。定数射影の二重線はZ_CT/D_x/W1xへ入り、定数射影の共点三線はD_x^res/B_yへ入る。共点三線ではさらに原始多項式行ℓ,mと二次式q=m²+κf^(2r)ℓ²を導き、Pfaffian次数から全非定数射影を尽くした。C非対数型の全帰属先はD_x^res∪B_y∪Cで、単純固有値射影はアフィン次数二以下となる（thm:product-order-two-tangent-concurrent-exhaustive）。全64混合係数の行対消去と全16係数のアフィン拡張を用い、射影の次数を仮定していない。具体例P=(1−a,1,b)^t(1,a,0)のπ*=(X,Y)_*Π_C(0,1)/2という同定も有効で、X:(a,b)↦(a+b,2b)、Y:(c,d)↦(−1/c,−2(d+c+1)/c)。証明は product_order_two_moving_rankone.tex、既存の座標同定と定数射影の証明は product_order_two_concurrent.tex、product_order_two_nonreduced.tex。

位数二の接線sourceで二重線＋別線を持つ場合、Φ=λℓm²の原始行次数は(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)に限られる（prop:product-order-two-double-line-finite-input）。このうちm定数の四次数型は全帰属した（thm:product-order-two-double-constant-row-exhaustive）。m=y0とすると接続はアフィン場となり、その線型部分はC-logである。全半整数rを保持した平行移動方程式により、非定数射影が残る値はr=−1/2,1/2,3/2の三つだけとなる。全16平行移動係数と第二pureの全低次係数を解くと三正常族を得て、射影は一次以下になる。r=−1/2族はU_x、r=3/2族はY_xへ、全六係数の同定を伴う明示Poisson変形で入る。r=1/2族も割線sourceへの実際のPoisson変形と既証の位数二／符号付きJordan型の尽性により既知成分の和へ属するが、その単独の成分名はまだ同定していない。定数射影の既証帰属と合わせ、m定数を尽くす。証明は product_order_two_double_moving.tex、再現は `check_product_order_two_double_moving.py`。

単純因子ℓが定数の場合も全帰属した（thm:product-order-two-constant-simple-row）。ℓ=y0とすると全接続はアフィンとなり、C上で正則な中心を除いた線型接続は非対数性を保つ。最高target次数の平方残余からD/Wの二つの線型ブロックへ還元する。全16平行移動係数の行列に対する十四次小行列式を指数s=−rの多項式として計算し、独立な二つの定数中心解と合わせ、非定数中心が残る値をs=−1/2,−3/2へ制限した。Dの余分な候補s=1/2も階数十四で除かれる。全四例外のJacobi idealを解くと、Dの二族はD_xとX、Wの二族はB_yとY_xへ入る。定数射影の既証W_1,xも合わせ、全帰属先はD_x∪W_1,x∪B_y∪Y_x∪Xとなる。証明・全半整数の有限化・全16係数のイデアル等号は product_order_two_linear_double.tex と `check_product_order_two_linear_double.py` に置く。

両原始行が一次の場合も全てCへ帰属した（thm:product-order-two-both-linear-exhaustive）。非対数極係数Q=(V−2aU)|CはQ=−(λ/r)(ℓ_C^t×m_C^t)m_Cとなる。P=vℓ、ℓv=1からℓのアフィン基点はなく、三標準行(1,a,b),(1,a,0),(1,b,0)で尽くせる。deg_aQ≤4と全64混合係数の消去で、rank2二型とrank3のm_b=0を排除する。残るm=(T+u,Ta+v,Tb+wa+z)、T≠0について、Trを可逆とした全整合イデアルは(u,2v−w,w²−2,2r−1,Tz−1)。従って半整数全体からr=1/2の一軌道だけとなる。代表のPfaffianは−(1+ac+bd)(1+(a+1)c+(b+2a+2)d)²/4で、Π(1,−1)の具体的な射影変換と全六係数で同定する。全係数消去は有理定数pivotのみを用い、m_b=0を別に保持するので特殊値を落としていない。本文は product_order_two_both_linear.tex、再現は `check_product_order_two_both_linear.py`。割線sourceの結果と合わせ、二次曲線＋直線の非自明射影モノドロミー型は全帰属済みである（cor:product-order-two-tangent-exhaustive、cor:product-conic-line-finite-monodromy-reduction）。

自明モノドロミーで三重水平線を持つ場合は全てC-logである。任意Smith指数に対し、Sの非零極係数は一次式の三乗だがβ(P,Q0)は純三乗単項式を持たない。極照合からQ0=0を得る。自明型のC-log行列は半単純で固有値差が整数なので、全正常形はM=diag(0,n,−n)、B=κy0³、n∈Z、κ≠0となる。両sourceで全てZ_CCに属する（thm:product-trivial-triple-line-exhaustive）。証明は product_trivial_nonreduced.tex。二重線＋別線をこの定理で尽くしたとはしない。

自明型の水平残余が滑らかな二次曲線と接線の和なら、割線sourceではΩ=0となりSへ帰属する（thm:product-trivial-tangent-conic-residual-split）。双対化一形式と特異点の方向形式が完全微分であることを、sourceの非零留数と比較する。接線sourceへこの分離結論を拡張していない。

自明型の水平残余が滑らかな二次曲線と割線の和の場合は、水平直線ℓと二交点の接線τ±から原始三行枠Rを取る。その行次数和は九以下である（prop:product-trivial-secant-conic-frame）。接続はRとdiag(0,n,−m−n)dlogfから得られ、固定Rでの大域性・純粋成分条件はnと二つの残余係数にアフィン線型である。Cでの原始行の留数衝突は n(n+m)(2n+m)=0、Lでは固有値 −d_i−2r_i の衝突を与える。これと最低次の二次因子・原始性から、二接線の交換を除いて次の四つの必要入力を得る（thm:product-trivial-conic-four-inputs）。

| u | k | m | n | 追加の次数条件 |
|---:|---:|---:|---:|---|
| 0 | 3 | 0 | 0 | 十個の必要行次数配分を全て帰属または排除 |
| 1 | 2 | 0 | 0 | 全H_x∪T_x∪D_y^resへ帰属 |
| 3 | 1 | 1 | 0 | 行次数(0,2,0)。全A_MM∪B_xへ帰属 |
| 4 | 1 | 2 | −1 | 行次数(0,2,2)。全H_xへ帰属 |

正指数の二型は全係数と成分帰属まで解いた（thm:product-trivial-conic-positive-frames）。m=1では定数の二行を規格化すると、非定数行の残る二次多項式pについて κp−(a∂a−b∂b)p=νf となる。定数平行移動でνを除き、原始性からp≠0を用いると、全固有値の比較によりp=ta^j、κ=j、j=1,2へ帰着する。正常形は f∂ab+(jcd+h)∂cd−h_x∧h_y+jta^(j−1)∂b∧∂c、th≠0であり、j=1はA_MM、j=2はB_xに属する。m=2では全16アフィン拡張と全6純粋係数を解くとB=0となり、D_h=[[L,0,0],[kx1,x2,−L],[lx2,−L,x1]]、detD_h=LCの行列式構成Φ_x(D_h)として全H_xへ帰属する。水平三次式z0(z1z2−klz0²)から、滑らかな二次曲線＋割線である条件は正確にkl≠0である。証明は product_trivial_conic_frames.tex、再現は `check_product_trivial_conic_frames.py`。

零指数の(u,k)=(1,2)も全帰属した（thm:product-trivial-conic-zero-ktwo）。ℓ非定数なら可能行次数は(1,1,2),(1,2,2),(2,2,2)。次数二へ同次化したN_hの全二次小行列式はCLで割れ、D=adj(N_h)/(CL)が一次、detD=CL、N_h=adjDとなる。第二pureは零なのでH_xに属する。候補(1,1,3)は二つの一次行の外積の次数矛盾で排除する。ℓ定数ならR=[[1,0,0],[p,f,0],[q,0,f]]で、全重みを保持した係数比較によりp=tb^j、q=sa^j、j=1,2、st≠0に帰着する。j=1はT_x、j=2はD_y^resと全六係数で同定した。証明は product_trivial_conic_zero_frames.tex、再現は `check_product_trivial_conic_zero_frames.py`。

再利用できる第二pure一意性補題も得た（lem:product-linear-determinant-pure-uniqueness）。一次3×3行列Dと定数三次形式B,GがB(Dz)=detD·Gを満たしB≠0なら、detDは三つの一次式の積となる。D(x*)=Iに規格化して係数行列をCI+g_Bへ入れ、三重線以外はg_Bの可解性から同時三角化する。三重線ではdetD=λ³である。従ってdetD=CLのように滑らかな二次因子を持つ行列式構成には、同じ接続を持つ非零の第二pureを加えられない。

零指数k3の必要行次数配分は次の十個であり、全て帰属または排除した（thm:product-trivial-secant-conic-exhaustive）。d=degℓ、e=degQ、l=ord_LdetR_hとする。

| d | e | l | (d0,d+,d−) | 結論と入口 |
|---:|---:|---:|---|---|
| 0 | 2 | 0 | (0,2,4) | B_xの一軌道。constant_line節 |
| 0 | 2 | 0 | (0,3,3) | 不存在。constant_line節 |
| 1 | 1 | 0 | (1,1,4) | V_xの一軌道。moving_data節 |
| 1 | 1 | 0 | (1,2,3) | Jの一軌道。moving_data節 |
| 2 | 0 | 0 | (2,0,4), (2,1,3), (2,2,2) | 因子交換後のC-log全分類。constant_metric節 |
| 1 | 2 | 1 | (1,3,3) | 全J。linear_line節 |
| 2 | 1 | 1 | (2,2,3) | Jの一軌道。moving_data節 |
| 3 | 0 | 3 | (3,3,3) | 因子交換後のC-log全分類。constant_metric節 |

定数ℓではR=[[1,0],[p,fM]]、detM=fからMの二行次数(0,2)/(1,1)へ還元する。全16平行移動係数と第二pureの全6係数を解き、二次三角型g=a²だけが非退化二次残余を与える。(0,3,3)、g=0,a、および全共鳴は残余二次式が可約となり排除される。生き残るρ_t、t≠0は一軌道であり、実際のPoisson族P_hと射影座標同定からB_xへ入る。十分な証明と枠は product_trivial_conic_constant_line.tex。

定数QではΩ^tQ+QΩ=0より第二支持はso(Q)に入る。外積写像 ∧²so(Q)→q·H0(O(1)) が同型なのでB=qb。B=0なら第一支持は可換でrank2、第二支持はso3の二次元部分代数となり、残余直線はqの接線になるため割線の仮定に反する。従ってB≠0、因子交換後にqに沿って対数的となり既証の全分類へ入る。四配分の各実現や最小帰属先を確定したという主張ではない。証明は product_trivial_conic_constant_metric.tex。

一次Qには再利用可能な対称行列束補題がある。detQが非零定数なら、定数合同で Q=[[0,0,1],[0,1,u],[1,u,v]]、u,v一次となる。自己随伴な冪零行列の線型空間を正則元の有無で分け、全体を〈N,N²〉へ入れる。source依存のtarget変換を使わないため、積の射影同値を保つ。source尺度と定数合同から五入力と一つの自由係数νへ有限化し、全64混合係数の水平性・平坦性・全Jacobiを解くとV_xの一型とJの二型だけが残る。Jの二型は実際の族ρ_λのλ=0,1であり、λ=0での全Jacobi65次minorと既知のdimJ=19から全族の帰属が従う。補題は product_symmetric_pencil.tex、全解は product_trivial_conic_moving_data.tex。

最後の(1,3,3)では、C上の枠の像は水平二次曲線の滑らかな部分に入る。留数一形式の関数体上の等式からdlog(τ+/ℓ)=c da/aとなり、比はγa^n、逆の比はγ⁻¹b^nである。有限の基点でもこの単元性は保たれる。両接線のLaurent次数[-3,3]と一次ℓの非定数性を合わせると|n|≤2。接線交換・尺度でn=1,2とでき、τ+=a^nℓ+fσ+、τ−=b^nℓ+fσ−、σ±一次となる。D=(ℓ,σ+,σ−)はdetD=ηfを満たす。二次形式の多項式性を全係数で比較するとn=2はℓ(0,0)=0を強制し、ell adjQ ell=cf²に矛盾する。n=1の全解はσ+=−ℓ_b+aK、σ−=−ℓ_a−b(ℓ_0+K)である。

一次行列式には普遍恒等式 detD=f[det(ℓ_0,ℓ_a,ℓ_b)−a det(ℓ_0,ℓ_a,K)−b det(ℓ_0,ℓ_b,K)] がある。detD=ηf、η≠0の定数項だけでℓの係数rank3が強制されるため、rank2は基点位置の分類なしに全て排除される。rank3ではℓ=(1,a,b)に取れ、残るa,b係数からK=(s,0,0)、η=1。枠は R_s=[[1,a,b],[a(1+s f),a²,1],[b(1−(1+s)f),1,b²]]、detR_s=f³となる。全sで大域Poisson構造を与え、B=−cd−s(s+1)。target(c,d)→(−d,c)で半単純切片のJ型 r=1−s に全六係数が一致する。厳密な(1,3,3)はs(s+1)≠0であり、s=0,−1は既処理のe=1への境界。証明と全一次系は product_trivial_conic_linear_line.tex と対応checker。別の手法で基点を規格化する場合には、Aut(C∪L)の全平面上の軌道を有限個とみなせない点に注意する。

これらに自明二重線の完全微分の障害と三重線の分類を合わせ、割線付き二次曲線を一方の純粋曲線に持つ全構造を帰属した（thm:product-secant-pure-exhaustive）。全rank2の既証結果も使うので、階数の追加仮定は不要である。原始接線枠の上界を任意の初期展開行列へ流用してはいない。

接線sourceではこの水平残余を持つ全構造がC-logであり、全正常形は f∂ab−nH_f∧(c∂c−d∂d)+(κ+λcd)∂cd、f=b−a²、n∈Z、κλ≠0となる。全てZ_CCへ属する（thm:product-trivial-tangent-source-secant-conic）。滑らかな二次成分・直線成分・二節点の方向直線の一形式が全て±dlog型なのに対し、sourceの形式は−dsである。滑らかな直線像の無界Smith(0,1,q)も含む全局所旗でこの障害を適用している。割線sourceの指数零k3も上記の全分類で処理した。接線sourceの水平二次曲線＋接線は、後述する有限入力の全分類によって別途解決した。

## 自明二重線の全帰属と整数共鳴

水平三次式をF=z2 z0²とし、一般境界点で有理枠をG diag(1,t^p,t^q)、0≤p≤qに取る。非対数極は β=p k20 y0²y1+p k21 y0y1²−q k10 y0²y2。p=0ではβ=0とSの正則性がGの最初の二列を固定成分の平面に入れ、その微分から非対数性が消える。p≥1ならβ≠0なのでΦはC因子を持たない。(p,q)=(1,2)で二つの鎖係数が非零だと二次因子が階数三となり、二重線型に反する。残る三型は(1,1)、(1,q)のk10、(p,p+1)のk21であり、それぞれr=1,q,−pと有理完全微分dw=ω_A/rを与える。従ってr=0は存在しない。これはモノドロミーの固有射影を用いない証明である。

割線sourceのω_A=−da/aは非零留数を持つため、非対数型は不存在。対数型は Ω=diag(n/3,n/3,−2n/3)dlogf、B=κd、n∈Z、κ≠0で尽くされ、第二pureをd(κ+εc)へ変形して全Z_CTへ入る。本文は product_trivial_double_residue.tex。

接線sourceの非対数型ではΦ=λℓm²、degℓ+2degm≤3であり、ℓ,mはCの一般点でも独立である。行スカラーはℓで(2r−1)/3、mで−(1+r)/3、r∈Z\{0}。次数組は(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)だけとなる。任意整数を有限範囲へ切らず、全係数式で扱う。

m定数では、線型接続Γの非対数型は最高target次数S2=0から留数(0,1)を要求する。自明モノドロミーの有理アフィン枠の平行移動もCで正則となり、full Smith(0,0,1)の固定平面の議論で矛盾する。従ってΓは整数固有値の対角dlog接続となる。全平行移動で残る固有値は1だけであり、零固有値の対数平行移動は自明モノドロミーが排除する。両固有値1も水平三次式の正則性から一方向の平行移動を消せる。

その全非対数正常形は、u=(-rc,−d)、v=(-2rac,−2ad+w)、B=h、r∈Z\{0},w≠0,(r+1)h=0であり、Φ=hf+rwc。h=0族は実際の割線変形と全六係数同定からW_1,xへ入る。r=−1ではhを自由に保った別のPoisson変形により全A_MMへ入る。原始行のsource次数はh=0で(0,0)、h≠0で(2,0)となり、(1,0),(3,0)は非対数型には現れない。証明は product_trivial_double_constant_repeated.tex。

ℓ定数、m一次は、各source八代表を全64混合係数で解く。割線型は不整合または半整数値を強制して排除され、接線型はm=(0,1,a)、Φ=−r(c+ad)²、B=(1−r)d²の全整数r≠0族だけとなる。既知の接線行列式族とtarget交換で全六係数が一致し、全D_xに属する。証明は product_trivial_double_constant_simple.tex。

両一次行では、Q=(V−2aU)|C=−(λ/r)(ℓ_C^t×m_C^t)m_Cを使う。r=1では二固有値が重なるが、重複行の固有値は単純なのでこの恒等式は非半単純留数も含めて有効である。単純行の全四代表は(1,a,b),(1,a,0),(1,b,0),(a,b,0)。最後のC上の基点を持つ型を、位数二の正則射影からの非消滅と取り違えて落としてはいけない。最初の三型はrを記号に保った全係数式で排除し、最後の型はm_bが零/非零の全二分岐を単位イデアルとして排除する。全て不存在である。証明は product_trivial_double_both_linear.tex。

従って自明二重線は両sourceで全帰属済み（thm:product-trivial-double-exhaustive）。初期ゲージの次数上界、スペクトル射影、一般の非整数値への特殊化を用いず、C上の基点と全整数共鳴を保持した。

## 接線付き水平二次曲線の有限還元と全帰属

第一pureも水平残余も滑らかな二次曲線＋接線、自明モノドロミーの場合だけを考える。C-logなら半単純留数は接線三次式の冪零安定化代数と両立せず、分離型Sとなる。非対数型ではΦ=κL^αℓq、q=y^tQy、detQ=cC^uL^(3e−2u)、d+e+α=3、ℓ adj(Q)ℓ^t=0である。p=0を固定平面の議論で除くとΦに垂直C因子はない。局所型からu∈{0,1,3,4}となり、次数三以下へ還元される。

水平式は dℓ=ℓΩ−(u/3−1)ℓ dlogf、dQ=Ω^tQ+QΩ+(u/3)Q dlogf。後者の跡とdetQの付値が係数を強制するため、未制限の自由整数を追加する必要はない。固定したℓ,Qについて全64混合係数の線型系を解き、その後に全平坦性、接線条件、第二pureの底独立性を課す。

e=0は全帰属済みである。B=q b≠0なら因子交換後のC-log分類を使える。B=0は割線付き水平二次曲線の場合と異なり、実際に存在する。直交支持の二次元Borelとsourceの可換支持から唯一正常形π0=f∂ab−E_x∧H_y+∂b∧E_yを得る。E_x=∂a+2a∂b、H_y=c∂c+2d∂d、E_y=∂c+c∂dである。実際のPoisson族π_t=(1+ta)f∂ab+2tc(2d−c²)∂cd−(E_x+tH_x)∧H_y+∂b∧E_yにより、t≠0で因子交換後のC-log型へ入り、閉性でπ0も既知成分に帰属する。

### 一次二次形式と定数水平直線の全分類

全e=1入力は次の表で尽くされる。空欄ではなく「不存在」とした箇所は、指定した原始次数のPoisson構造が存在しないという結論である。

| u | e | d | 全解の帰属 |
|---:|---:|---:|---|
|0|1|0|不存在|
|0|1|1|V_x、正常形は全概型の滑らかな17次元点|
|0|1|2|J、全h族は同じG軌道、全概型の滑らかな19次元点|
|1|1|0,2|不存在|
|1|1|1|H_x、全概型の滑らかな19次元点|

u=0の証明は [定数行列式の一次水平二次形式](../papers/sections/product_trivial_tangent_linear_metric.tex) の thm:product-trivial-tangent-linear-metric-exhaustive。Q(s,t)=[[0,0,1],[0,1,s],[1,s,t]]と置くと、接線sourceの許された定数射影変換だけでQ(0,a),Q(0,b),Q(a,νb),Q(b,0),Q(b,a)が全入力を覆う。νは全複素数を保持し、ν≠0で全64混合係数の水平系に階数55の小行列式−2^21ν^4/3^8を与え、ν=0も別に解く。全平坦性と全Jacobiのイデアル比較により、非零Pfaffianを持つのはQ(a,0)のd=1型とQ(a,−4b)のd=2型だけである。有限標本の計算を五型の被覆や全パラメーターの尽性の代用にしない。

u=1の証明は [行列式が二次曲線となる一次水平二次形式](../papers/sections/product_trivial_tangent_linear_determinant.tex) の thm:product-trivial-tangent-linear-determinant-exhaustive。対称一次行列detQ=cfの全合同型を一つへ還元し、全64混合係数、全平坦性、全原始行を解く。残る一軌道は第二pure零で、明示的な線型行列Dの随伴行列構成と全六係数を照合してH_xへ帰属する。

d=0のうちe>1の全結果は次の通りである。e=1,d=0は上の表で既に排除されている。

| u | e | d | 全解の帰属 |
|---:|---:|---:|---|
|0|2|0|N_x^(4)、一つのG軌道|
|0|3|0|不存在|
|1|2|0|T_x、非零κは一つのG軌道|
|1|3|0|不存在|
|3|2,3|0|不存在|
|4|3|0|H_x、四パラメーター正常族|

共通の入口は [定数水平直線と奇数付値](../papers/sections/product_trivial_tangent_constant_line.tex) の lem:product-tangent-constant-line-factorization。ℓ=y0に規格化するとQの下2×2ブロックはηmm^tであり、mは原始、η=η0f^s、第一行を(A,B,C)としてBm2−Cm1=χf^k、s+2k=u、2s+2degm≤eとなる。奇数uではs=1かつm定数が強制され、u=3は原始性と矛盾し、u=1は唯一のe=2正常形へ還元される。閉形式の単純極と自明射影モノドロミーから正則性を得る段階、さらに大域射影場の条件でその形式を零にする段階は、単なる一般の留数値への特殊化では置き換えられない。全整数共鳴を含む証明とT_xへの実際のPoisson変形は thm:product-tangent-constant-line-odd。

u=0は [零付値・定数水平直線](../papers/sections/product_trivial_tangent_constant_line_zero.tex) の thm:product-tangent-constant-line-zero。ηとBm2−Cm1が単元となるので、原始列mは(1,0),(1,a),(1,b)に尽くされる。定数mはe=0へ戻り、(1,b)は大域性と矛盾し、(1,a)から[局所構造ノート](product_local_geometry.md#rank-four-double)のζ_xだけが残る。u=4は [行列式指数四](../papers/sections/product_trivial_tangent_constant_line_four.tex) の thm:product-trivial-tangent-constant-line-four-exhaustive。mの斉次共通零点はC上にあり、(1,a),(a,b)の二型を全て調べる。有限点型はPfaffian条件で排除され、残る四パラメーター族は第二pure零で、DとadjDの全六係数同定により全てH_xに入る。この四パラメーター表示は全解を覆うもので、軌道空間の次元を主張しない。

### 一次二次形式の二つの具体例と帰属

u=0,e=1の二つの正常形の全式・有理枠・変形は [接線付き水平二次残余](../papers/sections/product_trivial_tangent_residual.tex) に集約する。第一例は d=1、Φ=−(1+ac)(c²+2d+2acd)、第二pure B=−c²dであり、V_xへの明示的なPoisson変形と全六係数同定を持つ（prop:product-tangent-degree-one-V-boundary）。全Jacobi微分のQQ階数67、接空間17と既知dimV_x=17から、全概型で滑らか、通過成分はV_xだけである。G軌道は15次元、mixed rankは4。

第二例ρ_hはd=2、Q=Q(a,−4b)であり、全h∈Cが同じG軌道に属する（prop:product-tangent-degree-two-J-family）。sourceの放物平行移動(a,b)↦(a+s,b+2sa+s²)と定数target変換を合わせるとh↦h−6sとなるため、hはモジュライではない。ρ_0には実際のPoisson変形Π_t=ρ_0+tδがあり、第一pureの同次式はx0²x2−x0x1²+2t x1x2²でt≠0なら滑らかである。第二pure非零・混合部分非零・Pfaffian非零により、滑らかな第一pureの既証分類からS,P_net,H_xを除くとJだけが残る。Jの閉性と全hのG同値により全族のJ帰属が従う。全Jacobi微分のQQ階数65、接空間19、dimJ=19から全hが全概型の滑らかな点であり、通過成分はJだけである。G軌道は16次元、mixed rankは6。

再現は `check_product_trivial_tangent_residual.py` の通常実行と `--tangent-spaces`。後者は全84変数のJacobi微分と実際の群軌道微分のQQ上の厳密階数を計算し、mod101の非零小行列式も再生成する。第一例のJacobi/G/G×C*の小行列式は48/93/16、第二例h=0は42/44/13、Gにh微分を加えたものは52。h微分が軌道接方向に入るだけでは全hのG同値は従わず、上の実際の座標変換がその証明となる。

第二pureの二重線と水平残余の二重線は異なる条件であり、因子交換だけで自明二重線残余の尽性定理を適用してはいけない。

### 二次Q・一次ℓの三付値型の全帰属

e=2,d=1の全結果は次の通りであり、接線付き水平二次曲線の有限入力は全て解決した。

| u | e | d | 全解と帰属 |
|---:|---:|---:|---|
|0|2|1|係数階数三の一パラメーター正常族π_h、全てJ|
|1|2|1|係数階数三の正常族、k≠0、全てH_x|
|3|2|1|不存在|

共通還元は [一次水平直線による二次形式の復元](../papers/sections/product_trivial_tangent_quadratic_metric.tex)。原始一次行は(1,a,b),(1,a,0),(1,b,0),(a,b,0)の四型で全てを覆う。係数階数二の基点はC∪L上に限られ、接点、L∖C、C∖Lの三軌道を保持する。水平式を解いた後では、kerℓ上で混合係数の二次項の行列式が消えるため、Φのℓ可除性は全64混合係数と全10純粋係数のアフィン線型条件になる。q=Φ/ℓを復元すれば、二次Qの36係数を独立変数として増やさずに済む。Gaussの補題と斉次双次数が多項式性と次数上界を保証する。

全Jacobi条件の後にはdetQ/f^uと(ℓ adjQ ℓ^t)/f²が定数となる。従って非退化性と接線条件はf=1の点(a,b)=(0,1)で判定できるが、原始性と正確な次数は別に確認する。二基点型(1,b,0),(a,b,0)は可除性の単一係数がそれぞれ−2(3r+1),3r+1となり、r=u/3−1、u=0,1,3では不存在である。これは平坦性を用いない障害である。

u=0の全分類とJ帰属は [二次形式の定数行列式型](../papers/sections/product_trivial_tangent_quadratic_zero.tex) の thm:product-tangent-quadratic-zero-exhaustive。残るπ_hは全hでdetQ=−2、原始次数e=2、明示枠R_h=N_h/f、detR_h=2を持つ。h=0には第一pureをx0²x2−x0x1²+t x1x2²へ滑らかにする実際のPoisson変形があり、全t≠0で滑らかなpureの既証分類からJへの帰属を得る。2π_0の全Jacobi階数65とmod101の非零65次小行列式45により、π_0は全概型で滑らかで唯一通過成分はJである。一パラメーター族の像の閉包の既約性から全hがJに属する。このπ_hの全hのG同値は主張しておらず、先のe=1,d=2のρ_h族のG同値を流用しない。

u=1の証明は [行列式付値一](../papers/sections/product_trivial_tangent_quadratic_one.tex) の thm:product-tangent-quadratic-one-exhaustive。階数三の行からk≠0の全正常族が残り、detQ=−k²f/4、第二pure零となる。明示的な線型D_k、detD_k=f、R_k=adjD_kを用いた全六係数同定でH_xに入る。k=0は二次形式が退化するため除かれ、k≠0では定数成分とb²項が斉次原始次数二を保証する。接点型の二枝は、一方が全パラメーターでQの次数一以下、他方がdetQ=0であり、正確なe=2入力には残らない。

u=3の証明は [行列式付値三の不存在](../papers/sections/product_trivial_tangent_quadratic_three.tex) の thm:product-tangent-quadratic-three-exhaustive。階数三の行では全Jacobiイデアルの解でqが完全平方となる。接点型では22係数を定数線型消去で17係数・29式へ移し、32本のGröbner基底でadjQ(0,1)の第一行三成分が全て零になることを証明する。従ってdetQ(0,1)=0となり、detQ=cf³、c≠0と矛盾する。零留数を一般の非零留数へ置き換える議論は用いていない。

係数消去では、全Jacobi係数の有理数線型包から線型帰結を先に抽出し、全行空間の基底を次の入力へ用いると、パラメーター除算なしに小さい有限イデアルへ移れる。例外値を落とす飽和や一般値への特殊化は不要である。全e=0、e=1、d=0の既証結果と合わせ、二次曲線＋直線の純粋型全体を [分類節](../papers/sections/product_conic_exhaustiveness.tex) の thm:product-conic-line-pure-exhaustive で尽くす。

## 特異既約な水平残余の留数型

自明モノドロミーで残余が節点または尖点なら、C非対数の一般点でN=G diag(1,t^p,t^q)Hとする。像が残余の滑らかな点ならSmith011/012だけが残り、像写像φの双対化一形式の引き戻しは−ω_Aまたは−ω_A/2。像が特異点ならその像は一定で、非対数にはq=p+1と方向写像ψの非定数性が必要である。接錐Qの形式η=det(u,v,dv)/Q(v)についてψ*η=−ω_A/pが成立する（lem:product-integral-residual-residue-maps）。任意の整数pを許し、ゲージ次数を仮定しない。

割線sourceのC上ではω_A=−ds/s、接線sourceでは−ds。節点側の形式は対数微分で、任意の有理引き戻しも高々単純極。尖点側は完全微分で、任意の引き戻しの留数は零。この違いから割線×尖点、接線×節点はC-log、従ってΩ=0となる。残る接線×尖点の写像は次数一、割線×節点は座標を選べばγs^mである。残余曲線と第二純粋曲線を混同せず、被約既約pureの既証尽性を直接流用しない。留数型の証明は product_integral_residual.tex。

大域次数を加えると、CがΓの特異点へ潰れる局所分岐は全て排除される。特異点u_*に対するadj(N)u_*の共通付値は、滑らかな像を持つ境界では1、特異点へ潰れる境界ではdetNの全付値である。これをdeg adj(N)=2dと3d=2a+b（detN=C^aL^b）に比較して、非零混合接続の原始展開次数を2≤d≤4に制限した（thm:product-integral-residual-degree-four）。水平特異点K=[N^−1u_*]の原始次数と、全五行・六Smith入力の現在地は次の通りである。

| d | (a,b) | CのSmith型 | LのSmith型と像 | degK | 現在の結論 |
|---:|---|---|---|---:|---|
| 2 | (2,2) | 011 | 011、特異点 | 0 | 全H_xへ帰属、B=0 |
| 2 | (3,0) | 012 | 000 | 2 | 存在しない |
| 3 | (3,3) | 012 | 012、滑らかな点 | 3 | 存在しない |
| 3 | (3,3) | 012 | 012、特異点 | 1 | 係数階数二・三を合わせ全Jへ帰属 |
| 4 | (3,6) | 012 | 024または033、特異点 | 0 | 全V_x∪B_xへ帰属 |

割線×節点では3|m|≤2d≤8からまずm=±1,±2を得る。Lの像が滑らかな場合の正規化写像は次数一（cor:product-integral-residual-power-two）。次数二でdetN=C³となる行は、N|Cの定数核から得る非零定数列wが全ての接線に入るという矛盾で排除した。さらに次数三で|m|=2なら、標準節点三次の接線行g(s²,t²)に次数二の列のsyzygyが必要となるが、全九係数の行列は階数九で小行列式−6を持つ。従って次数三の必要入力ではm=±1だけとなる。証明は prop:product-integral-degree-two-single-conic-exclusion、prop:product-integral-degree-three-power-two-exclusion、再現は `check_product_integral_low_degree.py`。

定数Kの二行は第二pureを含めて全帰属した（thm:product-integral-constant-point-exhaustive）。次数二ではN=adjD、D一次、detD=CLとし、DをKに適合するブロック表示に取る。残るBの最高target次数に対する不変式核が零なのでB=0、従ってH_xへ入る。次数四ではtargetの二次同次部分をr=−2のD/Wブロックへ還元した上で、全16放射係数と全4三次係数を保持した線型Jacobi系を解く。W2の全拡張は残余可約なので除外し、Dの全拡張族はV_x、W1の全拡張族はB_xへ入る。既知成分上の全概型で滑らかな点を含む既約族という議論と、接線sourceへの定数階数の核束変形を用いる。整数共鳴で高次target項を捨てていない。証明は product_integral_constant_point.tex、再現は `check_product_integral_constant_point.py`。

次数三では水平特異点のアフィン表示は dK+ΩK=K dlogf を満たす。degK=1で係数行列が階数三なら、target変換によりK=(1,a,b)とでき、特異点条件からB=f(c,d)が強制される。全64混合係数への水平条件で19自由係数、Φの勾配零で11自由係数となり、全Jacobi idealは八線型式と一つの二次式で生成される。割線型の残りはpq=−1、接線型はq=p²であり、全正常形はそれぞれG_m×A¹、A²の二パラメーター族である（prop:product-integral-linear-point-fullrank）。両族は全パラメーターでJへ帰属した（thm:product-integral-linear-point-fullrank-membership）。既証Weierstrass族の実際の多項式退化から、両正常形の(p,h)=(-1,1)を全六係数で同定し、全Jacobi微分の65次小行列式mod101=15/60を確認した。既知のdimJ=19による滑らかさ・通過成分の一意性とパラメーター空間の既約性で全族へ広げる。原稿は product_integral_low_degree.tex、再現は `check_product_integral_linear_point.py` と `check_product_integral_linear_membership.py`。正常形の全点が指定したモノドロミー・残余既約性・展開次数を持つという逆向きの断定はしていない。

係数階数二の一次Kも全Jへ帰属した（thm:product-integral-pencil-point-exhaustive）。同次恒等式NK=C²u_*から基点はC上に限られる。全六標準形の水平系は25自由係数であり、全10純粋係数を加えた特異点条件は線型となる。K=(1,a,0)以外の四形はその段階で矛盾し、残る二入力は26自由係数となる。両境界Smith012からの留数固有値(−1,0,1)と全Jacobiを課すと、それぞれG_m×A³の全正常族を得る。分母pの非零性はイデアル自身が強制しており、一般値への特殊化は用いない。割線型は係数階数三のJ族から、接線型は割線型からの多項式Poisson退化を持ち、既知J点における65次小行列式mod101=85/98と既約性から全帰属する。証明は product_integral_pencil_point.tex、再現は `check_product_integral_pencil_point.py`。

次数三Kの最後の必要入力も不存在と証明した（thm:product-integral-cubic-point-exclusion）。Lの像が滑らかな場合の次数一正規化写像からN|L=u_Lv_L、deg u_L=3、v_L定数となる。E=ker v_Lは二次元で、e∈EについてNe=LQ_eと書くとEから二次列Q_eの空間へ単射となる。C上ではQ_e=u_C·一次形式、L上ではQ_eがu_Lの接線に属することが必要である。これを全係数で解くと、節点型は二つの向きとも非零行列式±κ^10で次元零、尖点型は非零4次小行列式2κ³で次元一となり、二次元の単射と矛盾する。本文は product_integral_cubic_point.tex、再現は `check_product_integral_cubic_point.py`。次数・随伴付値の基礎と有用な接線障害は既存節に保持する。

滑らかな残余も合わせ、被約既約水平残余の全帰属先はS∪H_x∪V_x∪B_x∪Jとなる（cor:product-integral-residual-exhaustive）。射影モノドロミーを追加仮定しない。節点残余のPoisson自己同型はμ3に限られ、非恒等元ならT²は単純スペクトルとなりC-logを経てΩ=0に矛盾する。尖点では残余dzを保つ平行移動が三次埋込みの線型系〈1,z,z³〉を保つ条件から自明となる。水平残余の曲線と第二pureの零曲線を同一視しない。

## 冪単対数の定数化と全非半単純モノドロミー

Fuchs接続の冪単モノドロミーの対数は、留数の整数共鳴を許しても元の正則格子へ延長する（lem:product-horizontal-nilpotent-extension）。定数留数Rの枠で格子Λをt∂t+Rに安定とし、有限商t^(−m)Oⁿ/t^mOⁿへ移す。作用素の冪零部分は各次数で同じR_nであり、元の作用素の多項式なのでΛもR_nに安定となる。CとLのmeridianがT,T⁻²であることから、水平log(T_u)はP²上の正則自己準同型となり一定である（prop:product-conic-line-constant-nilpotent）。この一定行列をNとすると[Ω,N]=0。これは単純極の接続全体を対数的と仮定せず、横断方向のFuchs性だけを使う。

J3ではsl3中心化環は〈N,N²〉で可換である。Ω=Nα+N²βの平坦性からα,βは閉じ、C+Lを極に持つ大域閉一形式はdlog fの定数倍に限られる。従ってΩ=M dlog f、Mは主冪零となる。M=E01+E12に規格化するとB=γy2(2y0y2−y1²)+δy2³、(γ,δ)≠(0,0)。Mt=[[0,1,0],[t,0,1],[0,t,0]]、ℓt=y2−ty0、Qt=2y0y2−y1²による不変対の変形と、接線sourceのfε=b+εb²−a²への変形により全てZ_CCへ入る。三重水平線も含む（thm:product-regular-unipotent-exhaustive）。再現は `python computations/check_product_regular_unipotent.py`。

J2⊕1ではN=E01、H=diag(1/3,1/3,−2/3)、P=E02、Q=E21として中心化環が〈H,N,P,Q〉となる。捩れ閉一形式dθ+λω∧θ=0の大域解は、λ=1,−1/2だけで一次元より大きくなる（lem:product-global-twisted-oneforms）。対角モノドロミーが単一固有値であることからH係数rは整数なので、非対数候補はr=±1だけである。定数共役後、正の型はΩ=(H+uN)ω+P dg/f、負の型はΩ=(−H+uN)ω+Q dg/f、deg g≤2,u≠0となる。G=I+(g/f)PまたはI+(g/f)Qでモノドロミーも直接確認する（prop:product-rankone-centralizer-reduction）。

正の共鳴ではB=A0y1²y2+B0y1y2²とB0f+{f,g}=κが全条件である。割線型ではκ=B0=0でC-logとなる。接線型の非対数部分はg=−κa（κ≠0）、B=A0y1²y2で、A0≠0のτ族に加え、A0=0の二重水平線もW_1,x∩W_2,xへ帰属する。A0=0でもS=κy1y2²/f≠0なので階数四である（prop:product-rankone-positive-resonance）。

負の共鳴の全条件はB=νy1²y2+h y1³、u{f,g}−νg+hf=κである。割線型ではH_fの非零重み±1,±2を使い、C-log以外はg=a^j、ν=−uj、j=1,2に規格化する。K_t=(tc−uc²)∂c+((t+1)d−ucd)∂dを使う全Poisson族と(c',d')=(c/(t−uc),d/(t−uc))によってW_j,xへ入る。接線型では二次以下の多項式上でH_fが冪零なので、非対数はν=h=0、g=σa、B=0だけである。f_t=b+t²b²−a²、p_t=1+2t(a+tb)、g_{j,t}=σ(p_t^j−1)/(2jt)という二つの多項式変形が、j=1,2それぞれのW成分へ持ち上げる。従ってこの三重水平線の族もW_1,x∩W_2,xへ属する（prop:product-rankone-negative-resonance）。全J2⊕1はC-logまたはW1/W2で尽くされ、接線型の非対数部分は全て両成分の交わりにある（cor:product-unipotent-J2-exhaustive）。再現は `python computations/check_product_nilpotent_centralizer.py`。

符号付きJ2⊕(−1)は局所的な二固有値群の正則分解を用いる。階数二接続Ω=(Pdt+Qds)/tが非対数的なら[P0,Q0]=Q0からP0の二固有値差は1となる。平坦性の次の係数の対角成分は、横断Fuchs方程式の唯一の共鳴項(P1)21を零にする。従って横断モノドロミーはスカラーとなり、非自明Jordanに矛盾する（lem:product-ranktwo-connection-nonlog）。この二固有値Jordan型はC-logとなり、全正常形でモノドロミーがexp(−2πiM)に等しいことを正則ゲージで確認すると、帰属先はZ_CT∪L_CTに絞られる（thm:product-signed-jordan-exhaustive）。再現は `python computations/check_product_signed_monodromy.py`。これは位数二の半単純型の尽性を含まない。

## 共点三直線の冪単残余と非対数標準形

projective monodromy J2(1)⊕1、水平残余が相異なる三直線という仮定の下で、Pfaffianの原始水平因子の双次数を(d_i,1)とするとΣd_i+α+2β=3である。三つのPoisson切断s1,s2,s1+s2とH0(T_X⊗L⁻¹)=0から比s1/s2がCasimirとなるpencil補題により、(1,1,1)と(0,1,1)を排除した。後者でLをPoissonと使うのは、Lが実際のPfaffian因子であるためであり、純粋成分の因子だからではない。

二本が定数なら、三本とも定数のC-log型か、接線型f=b−a²でΩ=(D+uE01)dlog f−κE02 da/f、D=diag(1/3,1/3,−2/3)、B=A0 y1²y2、A0κ≠0の非対数族に限る。Pfaffianはcd(A0 f c+κd)、水平因子次数は(0,0,2)。有理ゲージG=I−κaE02/fによりprojective monodromyはu≠0でJ2(1)⊕1、u=0で自明となる。全非零パラメーターはG×C*の一軌道であり、u=A0=κ=1の代表τに規格化できる（cor:product-unipotent-single-orbit）。全族がW_1,x∩W_2,xに含まれ、τでの全完備局所環まで[局所構造ノート](product_local_geometry.md#tacnode)の通り決定した。

最後の三線次数型(0,1,2)も非自明J2に対して排除した（prop:product-unipotent-012-exclusion）。ℓ3=Cℓ1+Lℓ2に規格化した後、L=1チャートでz=ℓ1=y0、v=ℓ2=r0+r1c+r2dとする。sourceとtargetの座標正規化後も二係数λ,μを独立に保持し、S=λv²/f+μv、λμ≠0と書く。r1,r2が独立なら、その共通零点はC∩L、L\C、C\Lの三軌道に限られ、双一次式の行列階数2/3で六代表となる。従属の場合は原始性から割線型でv=a+c,a+b+c、接線型でv=a+c,b+cの二代表となる。割線・接線を合わせて全十六代表である。

全source射影場とtarget affine場の積四十八変数に対し、二つの行の水平条件とdivergence条件を解く。非空の解空間はいずれも三次元であり、平坦性とB=(λv²+μfv+U_cV_d−U_dV_c)/fのsource独立性を加えると、残る条件はλ,μも含めて有理数上の一次式となる。唯一の平方因子のない解は、接線型f=b−a²、v=b+c+ad、λ=−1,μ=1、B=0、U=(a²+c+ad)∂c、V=(ab+ac+bd)∂c+(b+c+ad)∂dである。有理水平座標q=(b+c+ad)/f、h=d+aqを持つため、その射影monodromyは自明である。従って非自明J2型に残らない。L,Cはこの型のPfaffian因子ではないので、この排除では両者をPoissonと仮定するpencil論法を用いない。

以上から、相異なる三直線の水平残余と非自明J2(1)⊕1を持つ非対数rank4は、上記の接線族uA0κ≠0で尽くされ、割線型には存在しない（cor:product-unipotent-squarefree-nonlog-normalform）。この接線族はW_1,xとW_2,xだけが局所的に通ることまで確定している。二重・三重水平線とJ3の帰属は、上の中心化環による全分類で処理済みである。再現は `python computations/check_product_unipotent_lines.py --certificate`。全十六代表の有限化は本文の幾何学的証明、各代表の全線型条件と唯一解の水平座標は厳密計算で確認する。

## 半単純対称性の二辺非零開切片の全帰属

A=(ab−1)∂a∧∂b、B=(kcd+z)∂c∧∂d、h_x=a∂a−b∂b、h_y=c∂c−d∂dを固定する。α≠0に対する[h_x+αh_y,π]=0の全Jacobi式は `check_product_semisimple_slice.py` が生成する。V_i,W_iの重みは(0,0,−1,1,−2,2,1,−1)。αが±1,±2,±1/2以外なら混合項はh_x∧(r00W0+r01W1)となり、条件はz(r00+r01)=0だけである。α=−1は第二因子のc,d交換でα=1へ移る。α=0ではBに追加変数があり、この生成コードの範囲外である。

α=1では十四混合係数を

`x=r00,y=r01,u=r10,v=r11,p=r23,q=r26,r=r32,s=r37,e=r45,f=r54,g=r62,h=r67,i=r73,j=r76`

とする。**q s≠0の全閉点の帰属は証明済み**（thm:product-semisimple-open-exhaustive）。第二因子の(c,d)→(qc,sd)は第一純粋成分を保存し、q=s=1に規格化する。元28式から八変数を順次消去する際の係数は±1,±3だけである。残る六変数idealでは(k−1)(k−z)=0、k=zの下でk(k−1)(k−2)=0、k=1の下でt(t−1)(t−3)=0（t=p+r）が従う。p−rの除算や飽和を用いず、各枝のidealを簡潔な生成系とQQ上で完全に照合した。全標準形と十分な証明は現行原稿へ集約した。

| 分岐 | 帰属と証明の要点 |
|---|---|
| k=1,t=0 | ℓ²−r²=1の既約族。Π_C(1,3)との明示射影変換と67/17証明書により、G掃引閉包はC |
| k=1,t=1 | −γ(1+ad−bc,c−ra,d+(1−r)b)という普遍net表示により、全rでP_net |
| k=1,t=3 | r=3/2がF=x0(x1x2−x0²)の勾配境界と一致。Jの唯一の滑らか19次元点を通る既約族なので全rでJ |
| k=z=0の曲線 | D_r=[[-Y0,Y2,−Y1],[-rY1,Y0,0],[(1−r)Y2,0,Y0]]の行列式構成を交換してH_x |
| k=z=0の二孤立表示 | x=y=1はE_2,y、x=y=−1/2はE_−1,y。明示共鳴パラメーターと座標変換 |
| k=z=2 | swap(q_−1)の明示射影変換でQ_rs |

再現は `python computations/check_product_semisimple_open.py`。Cの比較点ではJ67/D17、net点ではJ65/D19を相補的な非零小行列から認定する。J境界のJ65下界には既知成分Jの次元19を合わせて上界を得る。非相補的な有限体順位をQQ順位の等号として扱わない。

## 半単純対称性の零辺と全切片の全帰属

q=1,s=0の全閉点は十本、q=s=0は十二族と八鏡像、計二十族の多項式族で尽くされる（thm:product-semisimple-zero-exhaustive）。反対の一辺非零は−F_*、F(a,b,c,d)=(b,a,d,c)と対角変換で前者へ移る。この鏡像はG×C*作用であり、因子交換ではないので成分の帰属を変えない。

原28式の係数−1,−3だけで一辺切片の九変数、両辺零の六変数を順次消去する。一辺切片ではr(r−1)=0、r=0では(x−1)(2x+1)=0が従い、各残余idealの簡潔な生成系との等号をQQ上で証明した。両辺零はef=0に沿って分け、e≠0/f≠0の各四族、e=f=0の十二族を得る。全三十族を元の全Jacobi係数へ戻して恒等的に零となることも確認した。特殊パラメーターや分岐交点を除外する飽和は用いていない。

| 切片と本文の型 | 全族の帰属先 |
|---|---|
| 一辺非零(a)〜(j) | P_net、H_x、D_x、V_x、W_1,x、B_x、L_CT、U_x、B_y、C |
| 両辺零(k)〜(r) | W_2,x、E_2,y、B_x、C、Z_CT、Z_CC、T_x、Q_sr |
| 両辺零(s1)〜(s4) | W_1,x、L_CT、A_MM、B_y |
| (k),(l),(m),(n),(s1)〜(s4)の鏡像 | 各元族と同じ成分 |

十分な表示と証明はproduct_semisimple_zero節に集約した。(a)は−γ(1−bc,c−a,d+eb)、(b)はdet D_e=Y0(Y1Y2−Y0²)の明示行列式構成。(j),(r),(s4)は既知C-log標準形へ直接移る。(m)は実際のPoisson pencilからB_xの開軌道へ入り、(d),(i),(n)はそれぞれ既知の滑らかな点ν0、ξ0、ηを通ることで、既約な族全体の帰属を決定する。これら三点のJ67下界には既知成分の次元17を合わせ、QQでの等号・局所唯一性を得る。ηのCへの係数極限と二つのB_y境界の射影同値は既存open/borel節・checkerに保持した。

開切片の七型と合わせ、α1切片全体の全閉点は、P_net/H_x/J/C/E_2,y/E_−1,y/Q_sr/Q_rs/Z_CC/Z_CT/L_CT/D_x/T_x/U_x/W_1,x/W_2,x/B_x/B_y/V_x/A_MMという二十個の既知成分の和集合へ帰属する（cor:product-semisimple-slice-exhaustive）。これは全Poisson空間や切片の非被約構造の尽性を主張しない。再現は `python computations/check_product_semisimple_zero.py`。零辺の再探索は不要で、次は三一次式の積・pure零の範囲で対称性を仮定しない一般点を扱う。
