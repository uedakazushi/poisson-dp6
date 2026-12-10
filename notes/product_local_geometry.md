# 四次元積：局所概型・交叉・特殊な代表

2026-12-10 / v0.65。実Poisson変形、真の初期方程式、一般非被約構造の証明入力を整理する。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

## 読む順と主張の範囲

局所問題を再開する場合は、[Xi0](#xi0)の未決接錐方向、[ω0](#omega0)の全準素分解と冪零層、[Casimirの障害](#casimir-obstruction)を優先する。[固定P0の放射成分D0](#fixed-pure-radial-local)では一般横断環A6が確定しており、残るのは固定P0の全交叉と特殊点の局所環である。これらは成分帰属・成分数の分類とは別の課題である。

| 入力 | 決定済み | 未決または適用限界 |
|---|---|---|
| ϑ=II_(1,1,1,0) | 全II⊂R_cc、実横断直線、局所次元17、横断接錐の台は一本 | 全完成局所環・被約性・形式枝と通過成分の一意性 |
| Xi0 | 局所次元17、同じB^△上の滑らかな二形式枝、交叉15次元 | 全形式枝、残余P0/Lの実現、全冪零構造。計算された接錐の上界を実枝と数えない |
| ω0 | 全被約三枝、交叉、全局所イデアルの有理表示、非零平方零元 | 全準素分解と冪零層全体 |
| 双対Casimir | 全二次障害零、非零三次障害、K_vee/H_x/H_yを通る | 全局所環と全通過成分 |
| 固定P0のD0 | 稠密開軌道上で横断A6、Hilbert(1,4,1)・長さ6・Gorenstein・非完全交叉 | 固定P0の全交叉と特殊点の局所環。全84変数概型の局所環の主張ではない |
| N、N^ham、N^dl、N^(4)、E^tr、E^dl、E^ns | 一般横断二重構造と普遍横断方向 | 各特殊点の全交叉。単一点の障害だけで一般非被約性を結論しない |
| T_dl^(3) | 16次元、一変数横断長さ三・Gorenstein、普遍2-jetと非零三次障害 | 全特殊パラメーターの局所環は別問題 |
| O_x/y^dc,(2) | 16次元の一般二重開軌道、全B s2追加枝帰属 | 軌道境界の全局所環は別問題 |
| O_x/y^(dc,J) | 16次元の滑らかな開軌道、全四変数族の帰属 | 軌道境界や隣接するJordan別枝の全局所環は未決 |
| O_x/y^(dc,−3)、O_x/y^(dc,3/2) | 各16次元、PGL3×PGL3の滑らかな開軌道、全四変数族の帰属 | 開軌道の局所環を全境界点へ移してはいない |
| O_x/y^(dc,2,(3)) | 各16次元、開軌道上で二変数平方零・横断長さ三 | 軌道境界の全局所環は別問題 |
| Z_x/y^(△,5) | 各16次元、mixed5・rank4、群と尺度の開軌道上で滑らか | 軌道境界自身の全局所環は未決 |
| Q_x^(3)、Q_y^(3) | 一般横断長さ三、平方零極大イデアル・埋込次元二、非Gorenstein | 元の共鳴切片やε=0境界自身の全局所環 |
| Q_x^(4)、Q_y^(4) | 一般横断長さ四、二つの平方による完全交叉・Gorenstein | 元の定数T切片やε=0境界自身の全局所環 |

以下では代表点、普遍横断式、実族、反例として使える支持条件を保持する。成分の構成と証明全文はリンク先の原稿を正本とする。

<a id="fixed-pure-radial-local"></a>

## 固定pure零の放射成分D0の全一般局所環

固定P0の13次元成分D0は、H=diag(2,−1,−1)とした代表点q_D=H⊗H+E01⊗E01+E02⊗E02のG×C*稠密開軌道を持つ。その軌道上の全点で完備局所環は `C[[t1,…,t13]]` とA6の完備テンソル積である。A6の表示は[純混合ノート](product_pure_zero.md#fixed-pure-components)に置く。Hilbert関数(1,4,1)、長さ6、埋込み次元4、m³=0・m²≠0であり、Gorensteinかつ非完全交叉である。

全接次元17と軌道次元13の差だけから長さを推定したのではない。証明は[放射成分の全局所環](../papers/sections/product_puremixed_radial_local.tex)の `thm:product-puremixed-radial-local-ring`、厳密検算は [check_product_puremixed_radial_local.py](../computations/check_product_puremixed_radial_local.py)（`--certificates`）。形式スライスによる全局所環の証明と、有理数体上の行列・二次関係・三次単項式の検算は区別する。

これは64混合変数からなる固定P0の結果である。D0は全Poisson概型ではR_△に含まれ、認定済み106成分に加算しない。固定P0の五成分の全交叉と、D0の軌道境界を含む特殊点の局所環は未決であり、全84変数Poisson概型へ同じ横断環を主張しない。

<a id="triangle-mixed-five-zero"></a>

## 三角形／零pureの混合階数5の開軌道

Z_x/y^(△,5)は[両側交差の帰属](../papers/sections/product_triangle_cross_membership.tex)の `thm:product-triangle-zero-pure-five-components` で構成する16次元成分である。x側の代表ζ5と全係数は[境界ノート](product_line_boundaries.md#triangle-next)に置く。全Jacobi微分J、PGL3×PGL3の群微分G、尺度を加えたDのQQ階数は68/15/16で、JD=0。mod101の小行列式はx側37/8/8、y側25/16/85である。接空間次元16と実軌道次元16の一致から全概型はこの開軌道で滑らかとなる。一般mixed5、一般Poisson階数4、一方のpureは恒等的に零である。

ζ5のPfaffianをdQとすると、`Q=(d−ac−b)²−b²(c²+1)` である。Qはdについてモニックな二次式で、判別式の因子c²+1はC(a,b,c)で平方でないため既約である。Qと全偏微分はb=0,d=ac上で消える。さらに(a,b,c,d)=(1,0,i,i)ではdが単元であり、局所座標(a,b,c,d)=(1+A,B,i+C,i+D)で最低次項は `(D−iA−C−B)²` となる。したがって一般開軌道の退化因子は、自己交叉を許す意味でも正規交叉でない。この恒等式・偏微分・二次初項を直接記号計算でも照合した。正規交叉型の形式変形理論をこの一般点へ直接適用しないための具体的な障害として保持する。

共通像型の別の例外軸はJ65であり、この軸の成分性を接空間から推定しない。全(t,ε)の実Poisson pencilで二次曲線型へ帰属した。両軸の交叉点や開軌道の境界の全局所環は、この帰属定理とは別の課題である。

<a id="constant-resonant-components"></a>

## 定数半単純留数の三つの共鳴値と六成分

σ=−3,3/2,2はそれぞれ16次元・一般Poisson階数4・一般mixed4の交換対を与える。x側の一般pureは「二重直線＋別線／被約共点三直線」、y側では逆である。全パラメーター族・全Jacobi式・相異性の証明は[半単純全帰属](../papers/sections/product_doubleline_constant_semisimple_remainder.tex)および[共鳴値2](../papers/sections/product_doubleline_constant_resonant_cubic.tex)を正本とする。

| 成分 | 認証点のパラメーター | rank(J,G,Gと尺度,全接空間) | 開軌道上の全完備局所環 |
|---|---|---|---|
| O_x/y^(dc,−3) | Ω^-_(F,r,x,y)の(3,1,2,5) | 68,16,16,16 | C[[s1,…,s16]] |
| O_x/y^(dc,3/2) | Ω^(3/2)_(f,p,x,y)の(1,1,2,3) | 68,16,16,16 | C[[s1,…,s16]] |
| O_x/y^(dc,2,(3)) | B^[2]_(p,x,y)の(1,2,3) | 66,15,16,18 | C[[s1,…,s16,u,v]]/(u²,uv,v²) |

滑らかな二対は群G自身の開軌道を持つ。旧Jordan対ではG軌道次元が全閉包上で15以下なので相異なる。旧O^dcとの相異性には、二重直線型の単純線がPoisson因子であるという閉条件を使う。二対相互の相異性は単純境界の留数Cの特性多項式による。A=aを保つ合法なsource変換と尺度の後、Cはtarget共役を除いてC+αN+βHとなるが、N,Hは〈E10,E12〉内なので対角Cの固有値は変わらない。σ=−3と3/2の特性多項式は異なる。

共鳴値2の認証点では、原稿に記した二つの整数横断方向X,Yに対して `JX=JY=0`、`rank[D|X|Y]=18`、`rank[J|Jac(X),[X,Y],Jac(Y)]=69`。五つの非零小行列式mod101はJ/G/D/核付加/障害付加の順に80/29/73/34/7である。実群と尺度の軌道に沿う形式積分解を用いて66変数を消去すると、残余環はC[[u,v]]/I、I⊂(u,v)²となる。三つの独立二次障害とNakayamaによりI=(u,v)²を得る。これは二次近似だけから厚みを推測した結論ではない。

この長さ三の横断環のHilbert関数は(1,2)、socle次元は2で、非Gorenstein・非完全交叉である。既存Q^(3)対と環の形は同じだが、成分次元は16と17で異なる。T_dl^(3)の(1,1,1)型とは埋込み次元とGorenstein性が異なる。長さ三の成分は二つの交換対とT_dl^(3)の合計5である。

再現は `check_product_doubleline_constant_semisimple_remainder.py --certificates` と `check_product_doubleline_constant_resonant_cubic.py --certificates`。全84方向を四つの座標Jacobi多項式へ直接微分する独立計算でも、主要階数と三つの二次障害の独立性を照合した。全特殊値は既約掃引閉包に属するが、その全てで同じ局所環を主張しない。形式証明器は未使用である。

<a id="theta"></a>

## 半整数共鳴の代表点ϑ：実変形と四次初項

全IIがR_ccへ帰属し、代表点ϑの16次元軌道閉包は同成分の真部分集合である。[十分な証明](../papers/sections/product_doubleline_constant_half_geometry.tex)と `check_product_doubleline_constant_half_geometry.py --certificates` が、全パラメーター恒等式と局所計算の正本である。

全hでPoissonとなる実際の直線は

\[
 \begin{aligned}
 \vartheta_h=(&a+ha^2/2,1-ad+ha,0,\\
 &c+bd+a(1-cd/2)+h(ac-b),d(1-ad+ha)/2,d^2(d-2)+hd).
 \end{aligned}
\]

Φ=(a,2b,1/d,c/d)、Ψ_h=(ha+1,b−a/h+1/h²,hc−1,d+2/h²)により、h≠0で `(Ψ_h)_*Φ_*ϑ_h=Σ_(-1,h−1,−3/h²)`。座標変換の見かけの極はh=0の既知成分への閉性による帰属を妨げない。h=2は全Jacobi67・実微分17の滑らかな点である。

ϑの全接空間19に対し群・尺度軌道は16次元。65個の独立Jacobi式を形式消去した横断3変数(s,t,u)では二次初項は `(u(s−7t/2),u²)` である。定数行結合に加えてs,t,u倍の二次式を保持し、三次項を消した真の四次初項を作る。u=0上で二つの四次式の最大公約因子が2s−7tとなるので、接錐の台は直線 `u=2s−7t=0` に含まれる。R_ccの次元17による下界と合わせ、**局所次元17と接錐の台の等号**を得る。

補正した3-jetの残差をそのまま初期理想としない。この点では群と尺度を除いた一次方向は3本あるが、台の次元は1である。台一本という結論は複数の接する形式枝や冪零層を排除しない。独立点検では二つの標本について直接座標Jacobiの4-jetと形式消去結果を照合し、全恒等式の再生成とは別に実施した。形式証明器による確認ではない。

## 定数最小境界の滑らかなJordan開軌道

O_x/y^(dc,J)の認証点Ω_(3,2,1,1)と因子交換では、全Jacobi微分のQQ階数68、群方向15、尺度を含む実軌道16である。従ってその軌道上で全完備局所環は `C[[s1,…,s16]]` となる。全四変数族の帰属は、既約掃引閉包がこの認定済み成分を含むことと成分の極大性による。全特殊値自身の滑らかさを一括して主張していない。

旧O_x/y^dcとの相異性には、pureの単純線MがPoisson因子であるという閉条件を使う。`A∈Cℓ²m` と全source混合場のMへの接性を二つの双対射影平面上の閉incidenceで表し、固有射影によって境界を含めて閉じる。新しい認証点では `{a,c}|a=0=1` なので条件を満たさない。全証明と小行列式は[Jordan留数の成分](../papers/sections/product_doubleline_minimal_constant_exceptional.tex)にあり、原稿 `thm:product-doubleline-constant-jordan-components` を参照する。

<a id="regular-p-nilpotents"></a>

## 正則Pからの一変数三重環と二重開軌道

T_dl^(3)の一般全完備局所環は `C[[s1,…,s16,z]]/(z³)`。B主部の実16次元掃引Sに沿う普遍δ(s),η(s)について、全160式 `Jδ=0,Jη+Jac(δ)=0` を用いて相対残余イデアルI⊂(z³)を得る。s4でJ67、D16、Dδ17、Jq3_68、mod101小行列式14/80/14/88。全17核方向kで[δ,k]∈imJも検証し、二次補正の選択に依存しない三次障害からI=(z³)を得る。有限次までの形式積分を全次数のPoisson曲線と呼ばない。[十分な証明](../papers/sections/product_doubleline_highest_cubic.tex)、`check_product_doubleline_highest_cubic.py --certificates`。

O_x/y^dc,(2)は全局所環 `C[[s1,…,s16,z]]/(z²)` を持つ開軌道対。B s2追加枝の確認点でJ67、G15、Gscale16、核付加17、二次障害付加68となる。横断核を実軌道上へ群輸送してI⊂(z²)、非零二次余核類から等号を得る。これは固定入力切片の計算ではない。[証明](../papers/sections/product_doubleline_highest_exceptional.tex)、`check_product_doubleline_highest_exceptional.py --certificates`。

長さ三のT_dl^(3)は横断Hilbert関数(1,1,1)、埋込み次元1、Gorenstein完全交叉である。次節のQ^(3)は(1,2)、埋込み次元2、非Gorensteinであり、長さが同じでも局所環は異なる。R_ccは一般点滑らかな17次元成分であり、特殊点の接空間次元とは区別する。下記の対称表示のΣ_(0,−1,1/2)では全JのQQ階数66、接空間次元18を確認している。

## 共点mixed4成分の対称表示と交点入力

R_ccの[普遍族](../papers/sections/product_doubleline_highest_exceptional.tex)は、全パラメーターで可逆な射影変換と尺度により

\[
\Sigma_{u,v,k}=(a^2+u,0,ac+1,-ac-1,ad-bc+k,c^2+v)
\]

と同値である。六係数の順は(ab,ac,ad,bc,bd,cd)。交換はΣ_(u,v,k)↦Σ_(v,u,−k)。底座標(a,c)についてM=[[a²+u,ac+1],[ac+1,c²+v]]と置くと、detM≠0上で(b,d)^T=M(ξ1,ξ2)^Tとなり、括弧は{a,ξ1}={c,ξ2}=1、{ξ1,ξ2}=k/detMとなる。全値同定と押出しの証明・再現は上の原稿と `check_product_doubleline_highest_exceptional.py --certificates` を参照する。標準余接束・磁気項という構成一般の新規性は主張しない。

全kについてΣ_(0,0,k)∈R_cc∩B^triangleである。Cの二枝がμ=−1、χ=0で交わることと、対称表示への全値同定から従う。k=1/2では全Jacobi微分のQQ階数65、全接空間次元19を独立に再計算した。この階数は具体点での計算的観察であり、他の通過枝や冪零構造を排除しない。全局所環は未決。再現には検証器の `symmetric(0,0,sympy.Rational(1,2))` を `regular.dictionary` に渡してから全84方向の `engine.derivative_matrix` を作り、QQ上の階数を求める。

<a id="resonance-length-three-four"></a>

## 二方向の横断変形と長さ三・四の一般局所環

最小留数のν=0,T≠0から得るQ^(3)、Q^(4)の交換対四成分は、いずれも17次元・一般mixed3・一般rank4である。x側の一般pureは被約共点三直線／二重直線＋別線で、y側では逆になる。族・全四入力の帰属は[最小留数ノート](product_line_boundaries.md#doubleline-minimal-residue)。認定済み106成分のうち、一般滑らかな成分は83、一般二重は16、長さ三は5、長さ四は2であり、17次元成分は30ある。全成分表は主原稿を正本とする。

S=C[[s1,…,s17]]として、一般点の全完備局所環は次の通りである。

| 成分 | 全完備局所環 | 横断環のHilbert関数 | 代数的性質 |
|---|---|---|---|
| Q_x^(3)、Q_y^(3) | S[[z,w]]/(z,w)² | (1,2) | Cohen–Macaulay、非Gorenstein、非局所完全交叉 |
| Q_x^(4)、Q_y^(4) | S[[z,w]]/(z²,w²) | (1,2,1) | Cohen–Macaulay、Gorenstein、余次元二の局所完全交叉 |

前者はS上で基底1,z,wを持ち、横断環のsocleが〈z,w〉の二次元となる。後者は基底1,z,w,zwを持ち、socleは〈zw〉の一次元である。従って長さの違いだけでなく、一般局所環のGorenstein性と完全交叉性も異なる。長さ三を一変数のC[z]/(z³)と同一視しない。

証明の共通入口は、実際の17次元族Sに沿う二つの普遍横断核方向と全Jacobi微分である。認証点における階数・小行列式は次の通り。

| 成分 | 認証点 | rank(J,D,[D,δ0,δ1],[J,二次障害]) | 対応する小行列式 mod101 |
|---|---|---|---|
| Q_x^(3) | Λ_(h,e)の(h,e)=(3,5) | 65,17,19,68 | 15,50,68,82 |
| Q_x^(4) | ψ_(v,ε)の(v,ε)=(3,1) | 65,17,19,67 | 18,77,81,5 |

長さ三では普遍横断核からI⊂(z,w)²を得て、三つの独立な二次障害により逆包含を証明する。長さ四では、二次障害の像が族S全体で正確に二次元であることを確認し、二次部分を(z²+αzw,w²)にする。これが全三次単項式を含むことと相対Nakayamaから高次・追加方程式を除き、z'=z+αw/2で(z'²,w²)を得る。一点だけの二次階数から、s_i zwのような追加関係がないとは結論できない。

十分な証明、普遍方向の完全な指定、分母、整数方向は[長さ三の原稿](../papers/sections/product_doubleline_resonance_constant.tex)の `thm:product-doubleline-resonance-constant-component` と[長さ四の原稿](../papers/sections/product_doubleline_resonance_zero.tex)の `thm:product-doubleline-resonance-zero-components` を参照する。再現は `check_product_doubleline_resonance_constant.py --certificates` と `check_product_doubleline_resonance_zero.py --certificates`。両認証点そのものでも表示した全完備局所環が成立するが、帰属を証明した元のε=0切片の全点へ同じ局所環を移してはいない。

<a id="nonseparable-double"></a>

## 両因子に分離しないPfaffianと一般二重構造

E_x^ns、E_y^nsは17次元・一般mixed3・一般rank4で、全一般完備局所環が `C[[s1,…,s17,z]]/(z²)` となる。族Θ_eとPfaffianは[直線境界ノート](product_line_boundaries.md#doubleline-highest)、十分な証明は[非分離二重成分](../papers/sections/product_doubleline_highest_mixed_double.tex)の `thm:product-doubleline-highest-mixed-double-components`。

e=2で、全Jacobi J、群・尺度・e方向D、普遍横断方向δを使い、厳密QQ階数は `66,17,18,67`、mod101小行列式は `36,1,48,85`。δ(e)はJ(2)で辞書順に選んだ66列・66行を用い、自由座標63を1、他を0としてQQ(e)上で解く。全160式J(e)δ(e)=0を恒等的に確認し、共通分母は4(44e+5)。一点の核を普遍核と仮定していない。

実17次元族Sに沿う普遍横断核により、形式消去後の残余イデアルIは(z²)に含まれる。非零二次障害がz²の単元倍を与え、全環でI=(z²)となる。確認点そのものと稠密開集合で成立する。元のh=−2族の全点が帰属することと、その全特殊点で同じ局所環を持つことは区別する。

既存17次元一般二重E^tr/E^dlのPfaffianは二因子に分離し、その係数flatteningの階数は1である。E^nsでは一般eで階数2、また一般混合階数は3なのでmixed2のN^dlとも異なる。Q^(3)/Q^(4)とは横断環の長さ、他の成分とは次元または一般被約性で区別する。再現は `check_product_doubleline_highest_mixed_double.py --certificates`。

## 最小留数の重根Pfaffianと四つの十七次元一般二重成分

E_x^tr、E_x^dlと交換の四成分は17次元・一般mixed3・一般rank4で、一般全完備局所環はC[[s1,…,s17,z]]/(z²)である。元の全族と関連する全帰属切片は[最小留数ノート](product_line_boundaries.md#doubleline-minimal-residue)、十分な証明と普遍横断方向は[原稿](../papers/sections/product_doubleline_log_minimal.tex)の thm:product-doubleline-log-minimal-four-components に置く。

認証用の2パラメーター族は、trでは(a,0,a,uc+vc²,(2u+vc)(d−b)+ac,2c³−uc−vc²)、dlでは(a,0,a,kc(c−1),1+k(c−1)(d−b)+ac,c(c−1)(fc−k))。認証点はそれぞれ(u,v)=(2,1)、(f,k)=(2,3)。両方で全J66、群・尺度・実族D17、普遍横断δ付加18、二次障害付加67となる。mod101小行列式はtrが72/51/4/47、dlが68/38/52/19。

族と群作用から形式的に滑らかな17変数部分族Sを取り、66独立Jacobi式の消去後にSをz=0へ直線化する。全パラメーターでJδ=0かつδが横断するので残余イデアルは(z²)に含まれ、非零二次障害がz²の単元倍を与えて等号となる。認証点でもこの全完備環を得る。単一点の非零二次障害だけでは一般二重を証明できないという原則を保持する。再現は `check_product_doubleline_log_minimal.py --certificates`。

## 共点三直線と二重直線の十七次元一般二重成分

h_dl=〈c∂c,∂d,c∂d〉≅aff1⊕Cとする。族Π=P(a)∂ab+∂b∧(X+aY)+βc∂cd、degP≤3、X,Y∈h_dlは全十一次元でPoissonである。X,Yは可換でなくてよい。群掃引閉包N_x^dlと交換N_y^dlは各17次元、一般mixed2・rank4で、一般pureは相異なる共点三直線／二重直線＋別線。証明は [二重直線を持つ一般二重成分](../papers/sections/product_doubleline_hamiltonian.tex) の thm:product-doubleline-hamiltonian-components。

滑らかな掃引部分は、sourceの中心p∈P²と第二pureの五次元軌道O_dlを底に持つ、K_p⊕(U_p⊗g_B)という階数10のベクトル束の混合階数2部分である。pは左支持の共通像から正則に回収できる。普遍横断方向はN^hamと同じF=PP''/2−(P')²/3、Z=(P−aP'/3)Y−(P'/3)Xによるε=−bF∂ab+∂a∧Z+b∂b∧(Z'/2+[X,Y])−X∧Y。第二pureが非定数でもX/Y/Z/[X,Y]がそれを保存するので[Π,ε]=0となる。局所射影枠でεを移せば十分で、大域G不変切断は不要である。

代表P=a³+a+1、X=c∂c、Y=(c+1)∂d、β=1は六係数(a³+a+1,0,0,c,a(c+1),c)。一変数判別式−31、全Jacobi66・実族17・δ=6ε付加18・二次障害付加67、mod101小行列式50/4/24/37を持つ。普遍方向による残余イデアルI⊂(z²)と非零二次障害からI=(z²)、一般全完備環C[[t1,…,t17,z]]/(z²)を得る。再現は check_product_doubleline_hamiltonian.py --certificates。全二重直線型の尽性や特殊交叉は未確定。

局所問題の再開に有用な特殊点は(a²−a,0,0,(1+2a)c,1+3a+5ac,c)。全Jacobi65、群尺度14、実族17となり、一般点より接空間が増える。この点を一般二重構造の証明点と取り違えない。一般点の証明に必要なのは上の判別式−31の点である。

## 共点三次とアフィンHamilton支持の十九次元成分

deg P≤3、β∈C、X,Yを標準面積形式を保つアフィン場とし、

\[
\pi=P(a)\partial_a\wedge\partial_b+\beta\partial_c\wedge\partial_d
       +\partial_b\wedge(X+aY)
\]

と置く。X,Yは五次元空間〈∂c,∂d,c∂c−d∂d,d∂c,c∂d〉の任意の元であり、可換性は不要である。全パラメーターでPoissonとなり、PfaffianはβP。一般の第一pureは相異なる共点三直線、第二pureは三重直線、mixedは2、一般Poisson階数は4である。群掃引の閉包をN_x^ham、その因子交換をN_y^hamとする。成分性・相異性・局所環の証明は [共点三次とHamilton支持](../papers/sections/product_concurrent_hamiltonian.tex) の thm:product-concurrent-hamiltonian-components。

中心pとtarget直線Lを固定した族は4+1+10=15次元の線型空間であり、基底P²×dualP²の次元4を加えて19次元となる。B≠0かつmixed2の開部分では、Bの三乗因子からL、左支持の共通像からpを正則に回収できるため、パラメーター空間からの写像はこの開部分で同型である。従って単なるパラメーター数え上げではなく、滑らかな十九次元部分多様体を得る。

普遍的な横断一次方向は、F=PP''/2−(P')²/3、Z=(P−aP'/3)Y−P'X/3として

\[
\epsilon=-bF\partial_a\wedge\partial_b+\partial_a\wedge Z
 +b\partial_b\wedge\bigl(Z'/2+[X,Y]\bigr)-X\wedge Y
\]

である。既存N成分の普遍式をu=b,v=aへ移したもので、Hamilton性により追加のβ∂cdともSchouten可換となる。第二pureの接方向はB=1で〈1,c,d〉だが、−X∧Yは一般に二次項を持つのでεは族に横断する。これは一点の余剰接方向だけから一般非被約性を推測する議論とは異なる。

P=a(a−1)、β=1、X=d∂c+2c∂d、Y=(c+d+1)∂c+(c−d)∂dで、全Jacobi微分J、実族微分D、整数化した普遍横断方向Δ=3ε、q=Jac(Δ)の証明書は次の通りである。

| 行列 | QQ上の階数 | 非零小行列式 mod101 |
|---|---:|---:|
| J |64|13|
| D |19|4|
| [D,Δ] |20|89|
| [J,q] |65|9|

普遍横断方向から族の開集合上で残余方程式が(z²)に入り、非零二次障害から正確に(z²)となる。従って一般点の全完備局所環はC[[t1,…,t19,z]]/(z²)である。十九次元の既知六成分は一般mixed4または8、新成分全体はmixed≤2なので一致しない。交換族とは、第一pureが一般に被約な共点三直線か、三重直線かで区別する。再現は `check_product_concurrent_hamiltonian.py`。

## 非Lie混合支持のY_x/Y_y

Y_xは `χ_t=2(ab−1)∂ab−3cd∂cd+H∧K+2F∧P−tE∧Q` のt≠0のG×C*軌道閉包であり、Y_yは因子交換。H=a∂a−b∂b、E=a²∂a+(ab−2)∂b、F=∂b、K=3c∂c+d∂d、P=c∂d、Q=∂d。t≠0は同一G軌道で、t=0は2η_1,−3/2となりW_1,xにも属する。全パラメーターJacobiとPf=6c(ta(ab−1)−(ab−1)d−ac)を確認した。一般退化因子は(0,1),(0,1),(3,1)。射影モノドロミーは位数二、水平射影はPmat=[[1,0,0],[0,0,0],[ta,0,0]]。

整数代表の非零84基底座標は `{0:−2,5:2,10:3,11:1,18:−3,19:−1,37:2,39:2,61:−1,79:−3}`。全Jacobi微分J68／群とスカラー微分D16の小行列式mod101はx側52/100、交換側63/13で、JD=0を整数上で確認する。従って全概型で滑らかな16次元点であり、軌道閉包は成分。第一支持〈H,E,F〉は[F,E]=a∂bを含まず、第二支持〈K,P,Q〉は可解Lie代数。この非Lie性が既存の同次元・同mixed3・同rank4成分Q,D^res,T,Uとの相異性を与える。純粋曲線型の順序からY_x≠Y_y。他次元・他一般階数の成分とも異なる。Wとの共通点での全通過成分や局所環は未決。証明は thm:product-nonlie-support-components、再現は `check_product_order_two_degenerate.py`。この新二成分は「既成分への帰属のみ」を探索目的にしてはならない具体例である。

## 二重双一次因子を持つ十五次元成分X

f=b−a²とし、pureをA=f、B=c²/2−4kd、混合場を u=(c/2+2ka, ac+3d/2+kb)、v=(2ac+d+6kb, bc+2ad) とするPoisson族ξ_kを取る。X=閉包(G・ξ_1)は十五次元成分で、k≠0は一つのG軌道、ξ_0もその境界にある（thm:product-double-flag-component）。(c,d)↦(c/k,d/k)がξ_kをξ_1へ移し、重み(1,2,1,2)の同時拡大が全体のスカラー倍をG軌道へ吸収する。F(a,b,c,d)=(c/4,d/2,4a,2b)はξ_1を−ξ_1へ押すため、因子交換で新たな別成分は生じない。Gにおける全安定化群は(a,b,c,d)↦(a+s,b+2sa+s²,c−4s,d−sc+2s²)の加法群G_aであり、稠密開軌道はG/G_a、有理商の次元は零である。

Pfaffianは(3/2)(ac+d+2kb)²で、同次式は(3/2)x0 y0(x1 y1+x0 y2+2kx2 y0)²となる。k≠0で双一次因子は滑らか。両pureは二次曲線＋接線、一般混合rankは6である。単純固有値への射影は P=(1,−4ka,4ka²−2kb)^t(1,0,0)、原始行はℓ=(1,0,0)、m=(2kb,a,1)、相対指数r=3/2である。射影は非定数で次数二となり、定数射影の分類では検出できない。

ξ_1における全Jacobi微分69と実際のG軌道微分15の相補小行列式はmod101で33/80、整数上でJD=0である。これにより全概型で滑らかな十五次元点と成分性を認定する。次元十六以上の成分とは次元で、十五次元のN_x^(4),N_y^(4)とは一般mixed6対4で区別する。混合rank6は係数行列全体をQQ上でも確認した。原稿は product_order_two_linear_double.tex、再現は `check_product_order_two_linear_double.py --certificates`。成分の追加と全体の尽性は別である。

P²×P²の標準アフィン開集合上のξ_1について、A=a,F=b−a²,T=c+4a,H=ac+d+2bが多項式座標系であり、括弧は{A,F}=F,{A,T}=T/2,{A,H}=3H/2,{F,T}=H、残り二つは零となる。三次元Heisenberg代数に重み1,1/2,3/2の導分を加えた四次元可解Lie代数の双対である。H≠0は一つのシンプレクティック葉、H=0のrank零部分概型は被約直線F=T=H=0。rank2葉の第一積分はT≠0でF/T²である（prop:product-double-flag-linear-model）。この多項式同型は因子ごとの射影同型ではないため、固定コンパクト化の成分分類を別の問題に置き換えない。Lie–Poisson一般構成はPym2018 Remark3.7で確認し、この具体的コンパクト化・成分認定との関係を区別する。

<a id="rank-four-double"></a>

## 一般階数四の十五次元横断二重成分

f=b−a²とし、係数の順序を(ab,ac,ad,bc,bd,cd)として

\[
\zeta_x=(f,\,-c+ad,\,-2d,\,1-3ac+bd,\,c-3ad,\,2d^2),
\qquad \operatorname{Pf}(\zeta_x)=(c+ad)^2-2d
\]

と置く。これは自明モノドロミー・接線付き水平二次残余の(u,e,d)=(0,2,0)を実現する。N_x^(4)=閉包(G・ζ_x)、N_y^(4)をその因子交換とすると、双方が全Poisson概型の被約化の十五次元既約成分であり、一般rank4、一般mixed4である。全概型のζ_xでの完備局所環は

\[
\widehat{\mathcal O}_{\operatorname{Pois},\zeta_x}
\simeq\mathbb C[[t_1,\ldots,t_{15},z]]/(z^2).
\]

G軌道は十五次元、全Jacobi接空間は十六次元で、余分な一次方向Δは非零の二次障害を持つ。Jacobi微分をJ、軌道微分行列をG、ΔのJacobi二次項をqとすると、次の四証明書を用いる。

| 行列 | QQ上の厳密階数 | 非零小行列式 mod101 |
|---|---:|---:|
| J |68|91|
| G |15|4|
| [G,Δ] |16|37|
| [J,q] |69|10|

整数恒等式J[G,Δ]=0、実際の群軌道、一次元横断方向の二次障害を合わせて局所環を決める。単に接空間が軌道より一次元大きいことから二重構造を推測するのではない。証明は [定数水平直線の零付値型](../papers/sections/product_trivial_tangent_constant_line_zero.tex) の thm:product-tangent-constant-line-zero、thm:product-rankfour-double-components、再現は [対応checker](../computations/check_product_trivial_tangent_constant_line_zero.py)。二つのrank2成分N_x,N_yの一般二重構造とは別の成分である。

帰属探索には次の閉条件が有効である。D_xのtarget側混合支持は共通の固定射影点を持つ。この性質はP²上のincidenceの射影像なので閉であるが、ζ_xのtarget支持は共通固有直線を持たない。D_yでは第一pureが三直線の積となる閉条件があり、ζ_xの滑らかな二次曲線＋接線はこれを満たさない。Xとは一般mixed6対4で区別する。両pureの曲線型や成分次元だけでDやXへ帰属させることはできない。N_y^(4)の第一pureは非被約または零となる閉条件を満たす一方、ζ_xの第一pureは被約なので、N_x^(4)とN_y^(4)も異なる。

## 一般二重構造と障害計算

N_xは点pの可換U_p、U_p不変二変数三次形式4次元、U_p⊗sl3の16次元を動かす22次元族。混合rank2の開集合ではpが回収される。普遍的εの完全式と大域性は eq:product-extra-tangent、thm:product-double。

その純粋y項A∧Bが22次元族に横断する一次変形を与える。整数点でrankJ=61、rankD=22、法線方向の付加rank23、二次障害の付加rank62。61式の消去後の残余idealは、普遍εによって(z²)に含まれ、非零二次障害によって(z²)に等しい。従ってC[[t1,…,t22,z]]/(z²)。単一点の二次障害だけでは一般非被約性は証明できない（z(z+t²)は被約）。普遍式の独立検算は `check_product_double.py`。

<a id="casimir-obstruction"></a>

### 双対Casimirの高次障害

双対Casimir点ではkerJ=Cπ_C⊕ρ(∧²sl3)の29次元、imJ=ρ(∧³sl3)の55次元。全56三重作用のQQ前像を再構成でき、全二次障害は零。一方、最初の28素数を係数とする明示方向に非零の三次障害がある。二次持上げκの変更は[kerJ,kerJ]⊂imJのため三次障害類を変えない。`check_casimir_obstruction.py` と prop:product-casimir-obstruction。K_vee,H_x,H_yの三成分を通ることは確定したが、全通過成分は未決。接空間29から29次元成分を推測しない。

## 二次行列式ブロックと通常交叉

主原稿 sec:product-block-connections に構成・証明を集約した。f=ab−1、二次正方行列L=[[a,1],[1,b]]に対し、アフィン接続はΩ=L⁻¹dL+rI dlog f。この非対数的な定数2+1ブロックの混合項を固定すると、第二純粋項はB=(r+1)cd+kに限られ、Jacobi条件は正確に(2r+1)k=0となる。k=0の族とr=−1/2の共鳴族、さらに因子交換からD_x/D_y/D_x^res/D_y^resを得る。全て16次元・一般rank4で、一般mixedは4/4/3/3。非共鳴のG軌道は14次元、共鳴非零点では15次元。主原稿 prop:product-block-degree-one の尽性は、線型2×2ゲージの行列式がconicであるという仮定付きであり、一般の2+1ブロックを尽くすものではない。

全族のPfaffianは−r(ac+d)(c+bd)+k(ab−1)。π_0,0は双一次ネット(x0y0,x1y1+x0y2,x0y1+x2y2)のGaussian像で、D_x∩P_netに属する。r=−1/2,k=0の共鳴交点とは異なる境界であり、π_0,0における全局所分解は未決である。

共鳴交点p=2π_−1/2,0では、J67、G×C*軌道15、二つの族方向を加えた階数17、交差二次障害をJに加えた階数68を厳密認証した。全局所環はC[[z1,…,z15,u,v]]/(uv)である。二つの実族が滑らかな17次元形式空間内の横断超曲面を与えるので残るidealは(uv)に含まれ、非零二次障害によりuvの単元倍を含むことが決定的である。接空間次元17だけから二枝を主張したのではない。証明はprop:product-block-node、整数証明書はcheck_product_block_connections.py。

## O成分の二つの通常交叉

ω_t は[三角形境界のノート](product_line_boundaries.md)の最小冪零境界族を表す。 r=1/2,1とし、p_r=6ω_r、δ_(1/2)=(a+2c)∂b∧∂d、δ_1=c∂b∧∂dと置く。実際の大域族6ω_(r+u)+vδ_rのJacobi式は、r=1/2では12uv(0,a(a+c),0,−c(a+c))、r=1では6uv(0,ac,0,−c²)である。全Jacobi微分67、群尺度方向15、u,vを加えた実node接方向17、混合二次障害をJに添加した階数68を認証した。実node族から接空間同型を作り、残余イデアルI⊂(uv)と非零二次初項からI=(uv)を得る。従って全完備局所環はC[[t1,…,t15,u,v]]/(uv)。通過二成分はr=1/2でO_y^△とP_x^△、r=1でO_y^△とK^△であり、局所交叉は滑らか15次元である。mod101小行列式は(J,D,D0,[J,q])の順で80/75/41/51、61/77/97/38。固定pure切片だけの主張ではない（thm:product-triangle-minimal-nodes）。

<a id="omega0"></a>

## ω0の三枝と特殊な平方零元

ω_0の全局所次元17・全接空間22に加え、被約完備局所環と全三枝を決定した（thm:product-triangle-zero-three-branches）。全84変数から13群尺度方向を分離し、62独立Jacobi式を厳密に消去すると、9変数zと6個だけの非零補正座標が残る。補正は4×4行列M(0)=Iの逆と±D、D=z0z3−z1z2で表され、全非被約局所イデアルもこの有理式族のJacobi係数として指定される。

二次障害の4錐のうち、Gamma2のD≠0部分は実際の三次初項D(z0−z6),D(z1−z8)で除かれる。残るGamma0/Gamma1/Gamma3は全点が実Poisson族へ持ち上がり、任意の素イデアルによる商の分数体での全場合分けと、最後の単元行列式−2(u−1)(u+v−2)から、被約完備環は滑らか13変数×三錐の和と決定される。三枝はO_y^△（16次元）、F3（17次元）、B^△（17次元）へ正確に対応する。横断局所型は順にA3、3×2階数一錐、2×2行列式錐×A1。被約成分の二者交叉は次元15,13,16、三重交叉は13で、16次元の交叉だけ行列式錐の特異点を持つ。

全局所環にはD≠0,D²=0が成立する。恒等式2D²=D(D−E)+sD(alpha−u)−rD(beta−v)が平方零性を与え、二次障害錐Gamma2上の点が全二次障害を消す一方D=−1となることが非零性を与える。これは通過三成分の一般点での滑らかさと両立する特殊な非被約性であり、一般横断二重・長さ三・長さ四の成分の一般構造とは別の特殊点現象である。形式的切片と準素分解を混同しない。全準素分解・冪零層全体は未決。全証明、補正行列、実族、交叉は [全三枝と平方零元](../papers/sections/product_triangle_zero_lifting.tex)、二次入力は [二次障害](../papers/sections/product_triangle_zero_obstruction.tex)。再現は check_product_triangle_zero_lifting.py。

<a id="xi0"></a>

## Xi0の実Poisson曲面・全局所次元・二形式枝

実族Π_+(x,k,λ)の六係数は [局所次元と実変形](../papers/sections/product_doubleline_image_local.tex) に固定する。条件λk−λ−k=0によりパラメーター曲面はA¹_x×(A¹_k∖{1})。y=2λ−x(k+2)と置くとF=xk²+(x+y−2)k−2x−y=0で、原点のF_k=−2だからx,yは局所座標となる。Δ=(k−1)(k+2)としてΓ_k=Π_+(2k/Δ,k,k/(k−1))はk=0でXi0を通り、k≠0,1,−2ではB^△の標準三角形族へ二段の定数射影変換で全係数同定できる。発散する変換をk=0へ延ばす必要はなく、曲線そのものの正則性と成分の閉性で十分である。これが局所障害解析に依存しない帰属証明である。

全Jacobi63の独立列を正規空間Wに取り、15群尺度方向と横断6方向を分離する。63正規方程式を形式的逆写像定理で消去するとC[[t1,…,t15,z0,…,z5]]/Iを得る。二次障害は横断dim≤3までしか与えないが、実方程式の二次項を消す定数行操作から真の三次初項を取り出すと、被約接錐はP0/P1/P+/P−の四つの二平面へ抑えられる。実二変数族の掃引がdim17を与え、上下界が一致する。四次初項は二次式の一次係数syzygyも使って抽出し、P1上に(z1³z2,z1²z2²,z1z2³)を与えるため、残余はP0/P+/P−と一直線Lだけとなる。これは接錐の上界であり等号や全枝の認定ではない。

実族の切片座標は(z0,…,z5)=(y,x,x,y,0,−2x²)である。対称性(a,b,c,d)↦(a,−b,c,−d)と全体尺度−1で第二枝を得る。I_+=(z0−z3,z1−z2,z4,z5+2z2²)、I_−=(z0+z3,z1+z2,z4,z5−2z2²)はともにIを含む二次元滑らかな素イデアルで、局所dim上界から極小素イデアルとなる。I_++I_−は横断原点の極大イデアルなので、二枝の交叉は滑らか15次元。両枝は同じ大域既約成分B^△上にある。全形式枝・P0/Lの実現・全完備局所イデアルの有限生成式・冪零層は未決。再現は check_product_doubleline_image_local.py --degree 4 と check_product_doubleline_image_final.py。

<a id="tacnode"></a>

## 非対数接線点の二つの枝と全tacnode

τ=(b−a²)∂ab+c²d∂cd+(∂a+2a∂b)∧(c²∂c+(cd+d)∂d)+∂b∧(cd∂c+d²∂d) と置く。m=2,−1、t=mε、E_{m,ε}=(1+εa)∂a+(2a+mεb)∂b、W_t=(c²+tc)∂c+(cd+d)∂d、K=cd∂c+d²∂dを使った二つの多項式Poisson族Π_{m,ε}は、ε=0でτとなる。source pureはm=2で(1+εa)(b−a²)、m=−1で(1+εa)b−a²、target pureは(1−t)cd(c+t)である。全Jacobi恒等式と明示射影座標変換によって、ε≠0の前者はη_{2,2ε−1}、後者はη_{1,−ε−1}へ移る。従ってτ∈W_1,x∩W_2,x（prop:product-unipotent-w-membership）。

全Poisson概型の完備局所環は `C[[z1,…,z15,u,v]]/(v(v−u²))` である（thm:product-unipotent-tacnode）。局所枝は正確にW_1,xとW_2,xで、それぞれ滑らかな16次元、十五の軌道方向に横断する平面で二次の接触を持つ。全局所環は被約だが、二枝の概型的交叉は `C[[z1,…,z15,u]]/(u²)` となる。因子交換点でも同様である。

証明の要点は、二つの実族の一次jetが群方向を除いて一致し、補正後の二次jet差νがその共通接空間に入らないことである。整数上J D(τ,P_+,ν)=0とJ67・D17の相補証明書、添加行列(J,Jac(ν))の階数68を確認した。十五の群方向を形式的直積因子として分離し、六十七の独立な一次式を消去すると残るideal I⊂C[[u,v]]を得る。二つの滑らかな実曲線からI⊂(f_+f_−)、非零二次障害からその単元倍がIに入るので等号となり、追加枝・埋め込み成分・付加的冪零構造を除く。二次jet差が接触次数を正確に二とする。接空間の次元だけによる局所環の推測ではない。全jet恒等式、小行列式、二つの普遍族と座標同値の再現は `check_product_unipotent_lines.py --certificate`。
