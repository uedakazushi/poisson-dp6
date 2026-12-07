# 四次元積：楕円・三次接続・Casimir・モノポール

2026-12-08 / v0.43。既知の大域構成、相対ファイバー、境界と、未決の成分交叉を整理する。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

## 再開する場合の焦点

被約既約pureの全帰属は完了している。残る相対概型の交叉・冪零構造、特異pureファイバー、Casimir全通過成分、モノポール一般退化因子の絶対既約性は別課題である。成分帰属と支持・Pfaffianの必要条件を混同しない。Casimirの全局所障害は[局所構造ノート](product_local_geometry.md#casimir-obstruction)、一次文献の適用範囲と鎖モジュライの反例は[文献ノート](literature.md)を参照する。

## 対角作用の二成分と修正CYBE切片

標準×双対の対角場D_iと、標準×標準のE_i=V_i+W_iを使う。各々でr=第2∧第6＋第3∧第7＋第4∧第5、h=第0∧第1とすると、対応するCasimir,r,hが線型Poisson族をなす。群掃引K_vee,K_sは各17次元成分。点(t,u,v)=(1,2,3)のJ/D階数67/17と混合rank8は `check_product_casimir_components.py` が整数で確認する。K_sの混合detは−(t−u)³(t+u)³(3t²+v²)。一般Pfaffianは三つの(1,1)因子で、K_veeでは各rank3、K_sでは各rank2。rank≤2因子三個の積という閉条件で二成分を区別する。完全な式と証明は `papers/sections/product_casimir_components.tex`。

双対Casimirの線型切片Cπ_C⊕ρ(∧²sl3)のPoisson概型は、A1×{r:[r,r] mod CΩ=0}と一致する（prop:product-casimir-yang-baxter）。incidence補集合を半単純余随伴軌道SL3/S(GL1×GL2)と同定し、対称分解[m,m]⊂hからρ(Ω)=0を得る。既存rank55証明でkerρ3=CΩなので逆も成立。これは全形式局所変形の記述ではない。二次Kuranishi障害を消す補正は線型切片外に出るため、切片自体の二次方程式と矛盾しない。

## 滑らかな三次形式を支配する二成分

H_yはA=0、H_xはB=0の各19次元成分。分母のない族P(t,ξ,η)は `papers/sections/product_elliptic_components.tex` に全式を置く。Pの各変数別次数は1以下なのでJacobiは各変数別2以下であり、{0,1,2}³の27点における全座標係数の整数恒等式が普遍証明になる。`check_product_elliptic.py` はこれと、P(2,1,−1)でのJ/D階数65/19、mixedrank8、非零Pfaffian、B射影rank10を再現する。

純粋Bは[(t+3)ξ+(t−3)ηd³−6c³−6(1+ξη)cd]∂c∧∂dであり、認証点は滑らかなFermat三次式5+d³−6c³。H_y→A10は支配的。下の行列式座標により、任意の滑らかなB上のH_yの全ファイバーは滑らかな既約9次元と証明した。同じ滑らかなBを持つ全Poisson構造の成分帰属も、S∪P_net∪H_y∪Jとして解決した。特にA=0かつrank4なら必ずH_yに属する。全相対概型の交叉・冪零構造、特異Bのファイバー、B=0境界、一般退化因子の絶対既約性は未解決。εP(ε^−1,0,0)→π_Cと因子交換からH_x,H_yとも双対Casimir点を含む。

## 固定三次形式上の楕円商

本文 prop:product-elliptic-parameter-curve、prop:product-relative-quotient-identification、thm:product-relative-picard、thm:product-determinantal-chart を参照。任意の滑らかなB上でH_yの全ファイバーはPic⁰(E)∖{O_E}上のPGL3主束である。一般Hesse形式上の明示族の掃引F_Eはこの全ファイバーに一致し、その射影商モデルはZ=E_inv≅Eとなる。

定数m,kはk(3k+4m³)≠0を満たすものとする。

- Hesse三次はE: Y0³+βY1³+γY2³−6mY0Y1Y2=0、βγ=−6k。
- 族のパラメーターはq=ξη、m=λ(1+q)、k=λ³(t²−9)q。
- C: w²=(m−λ)(9λ²(m−λ)+k)はE/μ3と同型。μ3は(U,V)↦(ζU,ζ²V)で自由に作用する。
- C上でq=(m−λ)/λ、t=w/[λ(m−λ)]、ξ=−6/[β(t+3)]、η=q/ξと取り、第二平面の座標変更d↦−β d/(6λ)を施すと、純粋第二成分は上記Eへ固定される。有限被覆や根の選択は不要。
- G不変量I2=tr(RKRᵗK)、I3=二つの対称三次trace tensorでR³を縮約したものを用いる。X=I2/8、Y=3I3/20とするとE_inv: Y²=X³+A X+B、A=162km−27m⁴、B=−243k²+810km³+54m⁶。
- C→E_invは次数3（Xの極はC上の3点に各位数2）。C→Z→E_invと分解し、二つの次数は(3,1)と確定する。I2/I3の普遍恒等式とWeierstrass式・判別式は `check_product_elliptic.py` の整数係数補間で再現する。独立な全変数記号計算でもI3を検証した。

### 軌道再構成と混合階数の層別

次の二つのG不変量もE_inv上で表示される。

I4 = tr((R K Rᵗ K)²) = 8(X²−A),

det(R) = 3X⁴+6AX²+12BX−A².

z=λt、r=m−λ,p=z−3λ,h=z+3λと置くと、τ:(r,p,h)↦(−p/6,−h,6r)は位数3である。正規化した混合八列は(-LG−2mI,GL+2mI,L,G,L²,−G²,LG²,GL²)と書け、τは全列のGによる同時共役になる。従ってC→E_invの三点は同一のPGL3_x軌道であり、次数対は(3,1)である。さらにdet(Y0I+Y1G−Y2L)は指定した三次形式に一致する。

Beauvilleの定理により、正規化線型行列式表示D_Eの幾何商は非自明な次数零直線束の空間Pic⁰(E)∖{O_E}であり、D_Eはその上のPGL3主束。二行列L,Gから上記八列を作る閉埋込みΨを考えると、F_E⊂Ψ(D_E)かつ両者は既約9次元なので等しい。よってF_Eの商は自然にPic⁰(E)∖{O_E}となる。I2,I3の極からO_EがWeierstrass無限遠点へ対応することも分かる。

detRはE_invの3-division polynomialであり、その零点は非零三等分点8個、全て単純。主束上で行列式の微分が消えないため、ここでrankRはちょうど7（6以下には落ちない）。従ってrank8部分の商はPic⁰(E)∖Pic⁰(E)[3]、rank7部分は8軌道。高混合階数のrank2還元定理により、F_Eの全点で一般Poisson rankは4である。

**行列式構成の自然性と全ファイバー。** 任意の線型行列D(Y)に対しΩ_D=(dD adjD)_0はEuler水平で重み3を持つ。−ι_R(dc∧dd)=Ω_DによりΦ(D)=B_detD+Rを定める。Φ(UDV)=detU detV·(U,1)_*Φ(D)、(1,g)_*Φ(D)=detg·Φ(D∘g^−1)。右SL3不変性によりD0をA_s=diag(s,1,1)、s=detD0へ一意に正規化する。Φ(A_s(Y0I+Y1G−Y2L))の逆は、b0=s、Q_j=s^−1 A_s^−1 T_j A_s、G=Q3+b1 I/(3s)、L=Q2−b2 I/(3s)。この閉埋込みの像と既存H_yの開部分はともに既約19次元で、稠密包含から一致する。これを先に証明してから任意DのPoisson性を導くので循環しない。B≠0は座標変更でこれらのチャートに覆われ、H_y自身は滑らかである。滑らかなBのH_y内の全概型ファイバーは正規化線型決定表示の空間となり、族の最小分解によってPGL3主束と同定される。他成分を含む全構造の成分帰属は次の滑らかな純粋成分の定理で解決するが、全相対概型の交叉・冪零構造や全Poisson概型の交点での滑らかさは別問題である。

再計算に必要な入力は既存の大域基底・族Pとtrace pairing Kだけである。I4を(t,q)座標で計算すると

I4(P(t,1,q)) = 8(36q⁴−72q³−156q²t²+2484q²−222qt²+1926q+t⁴−12t²+63).

これをq=m/λ−1、λ²t²=9λ²+k/(m−λ)に代入すると上式になる。det(R)も同じ代入で上記の3-division polynomialになる。これらの二式はSymPyの全変数恒等式として検証し、`check_product_elliptic.py` の整数補間でも全恒等式を確認した。`check_product_relative_quotient.py` は元の族からの八列、同時共役、線型行列式表示、EとE_invの射影Poisson同型を有理函数の恒等式として検証する。形式証明器では検証していない。

## 三次接続成分と被約既約純粋成分の全分類

**Aの零曲線が被約既約なら、全Poisson構造はS∪P_net∪H_x∪Jに属する。** Bが被約既約の場合はH_xをH_yに置き換える。滑らか・節点・尖点を全て含む。Jは因子交換で不変であり、19次元、一般混合rank8・一般Poisson rank4・全概型の一般点で滑らかである。特に「両pureが滑らかなら分離族かnet」という二分は成立しない。完全な証明は thm:product-cubic-connection-component、thm:product-integral-pure-exhaustive。

任意階数でA=f≠0なら、R=∂a∧v_U+∂b∧v_Vから平坦接続Ω=(Vda−Udb)/fを得る。水平場D_a=∂a−v_V/f、D_b=∂b+v_U/fを使ってπ=fD_a∧D_b+Cと書くと、C=B−v_U∧v_V/fは水平な鉛直三次双ベクトルである。rank2条件はC=0であり、一般rank4ではC≠0。この区別を落とすと三次接続分岐を失う。

被約既約三次Eの補集合の基本群はZ/3。非中心なSL3モノドロミーは固有値(1,ζ,ζ²)を持つので、単純極の局所式Ω=(Pdt+Qds)/tと[P,Q]=QはQ=0を強制する。全体が対数的ならΩ=0となるため、射影モノドロミーは常に自明である。原始同次ゲージN、detN=cf^mを取ると、局所格子Λ=NO³はt∂t安定で、次数付き旗は∂sF_k⊂F_{k+1}を満たす。空いた次数では旗が定数になり、同次次数の比較から非零接続の可能性は正確にm=1/2/3、Smith型001/011/012に限られる。Eが滑らかな場合には局所graded Nakayamaにより有限点でもSmith型は跳躍しない（lem:product-simple-pole-graded-lattice、thm:product-smooth-cubic-gauge-degree）。

滑らかなEの次数三では像直線と接線平面の旗の次数d,eがd+e=9を満たす。分岐次数と平面曲線のδ不変量から(d,e)=(3,6),(6,3)だけが残る。C=C₀(Ny)/detNの単純極条件はf²∣C₀(Ny)であり、C₀≠0なら像の双対六次曲線を排除する。従って像は滑らかな三次埋込みφである。その偏極L=φ*O(1)、H=O_E(1)、η=LH⁻¹を用いると、η≠Oの場合は線型表示Mを選んでMN=fJ₁、N=adj(M)J₁と分解できる。MとJ₁のBeauvilleパラメーターはη⁻¹とη²なので、非自明な二等分点は排除される。η=Oは下の勾配ゲージである。像と接線旗が局所格子を一意に決めるため、これでrank4 Poisson構造に現れる次数三接続を尽くす（prop:product-cubic-gauge-osculating-flags、prop:product-cubic-gauge-factorization、thm:product-cubic-gauge-exhaustive）。この記述だけで相対概型の全交叉や冪零構造を決定したとはしない。

具体的にはt=(1,u,v)、λ=(1+u³+v³)/(uv)、F=Σx_i³−λx₀x₁x₂、q=−2t=(v³−u³,u(1−v³),v(u³−1))とし、標準Moore行列からN=adj(M_t)M_qを作る。uv(u³−1)(v³−1)(u³−v³)≠0、λ³≠27上で、純粋成分をA=F(x)、B=F(y)、混合接続を(N⁻¹dN)₀とすると普遍Poisson族となる。全係数式は本文に置く。`check_product_moore_family.py`はQ(u,v)上の64個のJacobi係数、Moore行列との普遍恒等式、勾配境界の一次jetを厳密に検証する。(u,v)=(2,3)でJacobi微分/実族微分は65/19、整数積零、小行列式はmod101で34/37、混合行列式は81、Pfaffian原点値361/91である（`check_product_cubic_connection_component.py`）。

**保持する境界例。** tをHesse曲線の原点へ寄せるとNの射影極限はF I−x(∇F)ᵗとなる。これから任意の三次Fに線型なPoisson族π_Fを得る（prop:product-cubic-gradient-boundary）。そのPfaffianはF(x)F(y)−(∇F(x)·y)(yᵗHessF(x)y)/2である。F=x₀³+x₁³+x₂³なら両pureは滑らか、Pfaffianのアフィン原点値は−8、混合rankは6であり、分離でもnetでもない。一般Moore点の混合rank8と、この特殊境界点のrankを区別する。

このPfaffian公式は一般の十係数を機械展開した結果ではなく、Euler式からの直接計算である。x=(1,a,b)、q=∇F(x)·y、h=HessF(x)yと置くと、上のゲージからUy=q e₂−h₂x/2、Vy=−q e₁+h₁x/2を得る。従ってdet(y,Uy,Vy)=q²y₀−q[h₁(ay₀−y₁)+h₂(by₀−y₂)]/2。HessF(x)x=2∇F(x)によるah₁+bh₂=2q−h₀を代入すると、これはq(y·h)/2に等しい。PfaffianがAB−det(y,Uy,Vy)であることから公式が従い、両辺の同次性により全体へ延長する。

固定された非零混合接続に対して他方の純粋成分Bは一意である。差の非零三次式の安定化群は真部分空間を保つが、ゲージの次数・像曲線の接線旗から非零接続の係数行列は線型既約になるためである（prop:product-smooth-pure-unique-extension）。これにより次数一はnet、次数二はH、次数三はJへ帰属する。滑らかなBかつA=0の一般rank4分岐はH_yだけで尽くされ、co-Higgs側で同じ滑らかなB上の別成分を再探索する必要はない。

## 節点・尖点を含む次数三分岐の尽性

完全な証明は [特異既約純粋曲線の節](../papers/sections/product_singular_pure_classification.tex) にある。Smith型012は一般点でのみ使う。Q=coker Nはf²で零になる純次元一のCM層であり、正規化の像直線F0と接線平面F1から `d+e=9+a−b−ℓ` を得る。aは接線商の降下の欠損、bは像直線の降下の欠損、ℓは実際の像と飽和との長さである。導手の長さからa∈{0,1}、b∈{1,2}、ℓ≥0なのでd+e≤9となる。滑らかな等式d+e=9をそのまま使うことはできない。

rank4の残余三次式C0についてf²|C0(Ny)。像が二次曲線ならNᵗQN=f²Sを得て、射影行列がPGL2のSym²表現から来るため原始行列の次数が偶数となり、m=3に矛盾する。従って像は特異既約三次。像の型が節点なら(d,e)=(3k,4k)、尖点なら(3k,3k)なので、上界から正規化の被覆次数kは一である。さらにBの極消去から `φ*ω_C0=−ω_A/2` を得る。双対化一形式の極因子は節点で二つの単純極、尖点で一つの二位極なので、正規化の同型は特異点も保ち、Eから像三次曲線への同型へ降下する。

このとき補正は節点で(a,b,ℓ)=(0,1,1)、尖点で(0,1,2)と決まる。これは実際の像層と飽和との差の長さであり、特異点での全Smith型の分類ではない。

有限点で格子の型を別に選ぶ自由度はない。同じ一般点の像写像φなら、N⁻¹N′と逆行列が全余次元一で正則となり、P²の正規性と射影性から定数GL3である。L=φ*O(1)、η=LH⁻¹として、η=Oは勾配族、η≠OならN=adj(M)J₁、余核線束η⁻¹とη²という分解が特異点も含めて成立する。存在にはBeauville Proposition1.11を使い、特異点でのdMkの階数二は閉埋込みの二次元Zariski接空間から示す。η²=Oかつη≠Oは不可能。

節点標準形はF=x₀b²−a³−x₀a²、尖点はF=x₀b²−a³。正規化の座標ρで、明示Weierstrass族のηはO_E(P−o)、節点の貼合せ値はλ=(ρ−1)/(ρ+1)、尖点は−1/ρとなる。節点ではρ=0,±1を除く族とρ=∞の勾配族でG_m∖{−1}、尖点ではρ≠0の族と勾配族でG_a全体を覆う。従って特異既約pureの全次数三分岐もJへ帰属する。次数三では他方pureも非零で同じ特異型の既約三次である。一般化Picard群の群構造と、Poisson族・成分への帰属の追加論証を区別する。

`check_product_singular_cubic_connection.py` は四パラメーター族全体の行列式・単純極・Jacobi、正規化像とBの変換を厳密に確認する。節点Weierstrass点(u,v,l,m)=(1,0,3,6)、尖点(0,0,1,1)のJacobi/固定A/族の微分階数は65/65/19、小行列式はmod101で14/54/80と29/17/34。混合rankは8と6である。節点・尖点の勾配点も65/65で、QQ階数を確認した。全四点でpure射影の微分はrank10。Jの既知次元19と合わせ、全Poisson概型の滑らかさ・固定pureファイバーの滑らかさ9次元を得る。全特異ファイバーでの概型構造や全点の滑らかさをこの証明書だけで主張しない。

<a id="bilinear-divisor"></a>

## 双一次零因子とモノポール

π=s_Qτ_N、s_Q=yQx≠0に対し、r=y adj(N)x、Jacobiの縮約はs_Q(s_Q dr−r ds_Q)、Pfaffianは−s_Q²r。従って固定Qの九次元切片のidealはadj(N) mod C Qの八二次式。rankN≤1は任意Q、rankN=2はQ∝adj(N)かつrankQ1、rankN3はN∝Q^-1。Qrank2ではrankN≤1のみ。thm:product-adjugate と `check_product_divisor.py`。

Q可逆で点ごとに一般階数四なら一つのスカラー線だけとなり、その退化因子は滑らかなincidenceの三重。対応するCasimir構造の混合rankは八。固定因子上で零となる構造の全記述と、因子へ任意の非零構造を延長する全問題は区別する。

モノポール初期点はFKMM1999 §1.2のSL2根座標から、monic p=z³+sz²+uz+vとq=az²+bz+cを使い、s=0かつqのスカラー作用でHamiltonian簡約して得る。四変数の行列と三つの可換方向はsec:product-monopole-component。初期点のPfaffianはRes(p,q)、射影化ではX0F_(2,3)で被約・非SNC。四次元線型Poisson族の群掃引Mは19次元で、一般混合rank8。初期点の既知構成と、この成分判定を区別する。

## モノポール成分の一般退化因子の制約

四次元線型族をM=tM_*+rM_0+kM_1+ℓM_2とし、det(M)の(3,3)斉次化をH(x,y)とする。tk≠0の開集合では、Hはxだけ、またはyだけに依存する非定数因子を持たない。従って初期点の純粋因子X0は成分の一般点に残らず、その閉因子条件でCasimir点をM19の閉包から排除することはできない。

実際、y0³,y1³,y2³の係数はそれぞれ

\[
-x_0(tx_0-\ell x_2)^2,\quad
-tx_2^2(tx_0-\ell x_2),\quad
tx_2(kx_1^2+rx_0x_1+tx_0^2).
\]

最初の二つの最大公約因子はtx0−ℓx2であり、tk≠0なら三つ目を割らない。x0³の係数は−t²y0³、x2³の係数は(ky2+ℓy1)(ky0²+ry0y1+ty1²)で、後者はy0で割れない。これで両方の純粋因子が排除される。五係数の恒等式を `check_product_divisor.py` が一般パラメーターで検証する。一般退化因子の絶対既約性や全特異型は未決である。
