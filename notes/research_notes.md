# 研究ノート：次数6のdel Pezzo多様体のPoisson構造

2026-12-07 / v0.32。研究の入口は [研究方針](../00_research_plan.md)。十分な証明は [主原稿](../papers/poisson-dp6.tex) に置き、ここでは再開に必要な構成、障害、文献比較、次の着手を整理する。

## 全模型の現在地と依存

曲面S6のPoisson概型はA7（prop:surface）。Fl(3)は被約台の五成分R,B,P−,P+,A、次元13,10,8,8,7の完全分類が完了した（thm:flag-complete）。三重積の八成分はnc-birat-3foldsの指定commitの原稿を入力とし、尽性・一般正則性の独立監査と印刷八小行列式の再現を終えた。P²×P²は少なくとも四十六成分。一般rank2は正確に八、既知の一般rank4は三十八で、N二成分以外の四十四成分は一般点で滑らかである。全rank2点と一方pureが被約既約な全構造の帰属は証明済み。全体の尽性は未完で、未知成分は一般rank4・非SNC、両pureがそれぞれ可約・非被約・零に限られる。

二次曲線＋直線を第一pureとする場合は、割線source全体を階数・モノドロミー・水平残余の重複度の追加仮定なしに全帰属した。自明二重線残余は全整数共鳴と二原始行の次数制約で両sourceとも尽くした。接線sourceで未知なのは自明型の接線付き水平二次曲線で、原始Qが非定数の十六必要入力だけである。定数Qの第二pure零正常形も実際の変形で帰属済み。位数二の定数単純行から得たXの15次元・一般mixed6・交換不変性と線型Lie–Poisson表示、零指数k3の十配分の全帰属等も保持する。四十六は下界であり総数の予想として固定しない。

Fl(3)の尽性の外部入力はLPT2013 Theorem 1.1（半安定・Kfol=0の構造）、Lemma 2.5（閉形式の対数変形）、Theorem 1.2/3.2（安定の場合r(f)≤ρ−1）、Theorem 3.3（単連結Kähler上の多重ファイバー高々二つ）。各仮定は本文で検証した。Kuster2026 Theorem 5.7は先行する同じ三成分分類の主張として引用し、尽性の証明の入力にはしない。

## 制限写像の区別

四次元積からincidence因子への一般双ベクトル制限は9次元核を持つ（prop:kernel）。これはFをPoisson部分多様体にする接性条件もJacobi条件も課していない。従ってPoisson延長の9次元の曖昧さという意味ではない。

一方、固定滑らかな曲面SへのPoisson延長は、三重積では一意で7次元線型族をなす。Fl(3)では全双ベクトル延長が接触形式による一次元の余地を持つが、Poisson延長は集合として一意である。特殊なトーラス不変反標準切断の一次元部分上だけ延長ファイバーが二重点となる。証明と全式はthm:extension、thm:flagunique。固定Sに関する一意性を周囲の全Poisson分類と混同しない。

## Gaussian座標と支持分類の参照

F={yx=0}、H=O(1,1)、W=H0(H)≅sl3、dim W=8。
γ:∧²W→H0(Ω¹_F(2H))は同型、Jacobiは27独立二次式L(η²)=0。
L:∧⁴W→H0(2H)は全射でker Lは43次元。
チャートx=(1,a,b), y=(−b−ac,c,1)の基底は
`[b, ac, c, 1, -ab-a²c, a, -b²-abc, bc]`。
Gaussian階数はη:W*→Wの行列階数である。

階数4支持概型Y=Gr(4,W)∩P(ker L)はP²×P²に同型（thm:flag-support-four）。9個のトーラス固定点の接空間次元4と矩形族の微分階数4を厳密計算し、射影固定点存在・正則性・有限étale次数1で概型同型を証明する。固定点検査を高階数の非射影開集合に直接適用してはならない。

可換核K=(im η)^⊥の五型とrank6の結果はprop:flag-abelian-kernel。Cartan型と混合半単純Jordan型ではPf6∈Jacobi idealでrank6なし。二つの冪零根基は二次形式族P±、正則冪零中心化代数はaffine軌道Aを与える。完全分類により全rank6でKは可換と分かったので、この有限型検査を一般のKの可換性の根拠として逆用する必要はない。

## 五成分の幾何と尽性の核心

P±はq×pencilで、各被約成分がSegre P²×P⁵のアフィン錐、Gaussian階数は2 rank(q)、P+∩P−={0}。零因子を持つ全非零解はここに属する（thm:flag-divisorial）。

A=diag(1,0,−1), N=E01+E12、[A,N]=Nから得られるaffine型の整数Gaussian表示は
η_A=3e0∧e4+3e0∧e7+3e1∧e7+e2∧e6−e5∧e6。
これは2X_A∧X_Nに対応し、rank6、K=〈N,N²〉。Jacobi微分21・軌道微分7により7次元成分を確定する。N²≠0のため放物型の核と異なる（thm:flag-affine）。このaffine族自体はKuster2026にも記載される。

primitive葉層の半安定性は接触列のkernel O(2,−1)⊕O(−1,2)から従う。厳密半安定なら大域ベクトル場に接する。非正則場は二型の有限計算、正則場は有限零点とKoszul列から二次元Lie作用へ帰着する。閉有理形式は極因子総類(2,2)を保って対数形式へ変形し、R∪Bに属する（本文sec:flag-foliation-reduction）。

残る安定な有理第一積分ではr(f)≤1。完全な証明はsec:flag-rational-pencilsに置く。再開に必要な核心は次の二点。

- 各射影の垂直接束への制限は基底の非零三次式。零曲線と第一積分の基点像を除くと、(π,f)はB×(P¹\S)上の有限étale被覆になる。二つの基本群因子の像は可換で、rulingの連結性と一般葉の既約性から両方推移的、従って正則。一般ruling上の第一積分はガロア被覆で、各値の分岐指数は一様。
- 唯一の可約ファイバーmU+nVに重複度の差があれば、両射影を使ってU=(a,0), V=(0,b)を強制する。不変性から各因子が対応する三次式を割るのでa,b≤3。二つの他の純粋多重ファイバーがある場合、normal式2H=U+V−cD（c=1−1/p−1/q>0）はa,b>2を与え、a=b=3からm=nとなり矛盾する。

多重ファイバーの最大公約数条件と、部分的に重複するファイバーは区別する。r=0、r=1で他の多重ファイバー数k=0,1,2を全て扱うとD=Hだけが残る。有限群の分類・Hurwitz空間・平面三次曲線補集合の基本群の分類には依存しない。単にp,q,m,nの数値条件を調べる方法では例えば(p,q,m,n)=(2,3,2,3), U=(3,0), V=(0,4)が残るが、これは四次の不変垂直因子を要求するため排除される。数値候補はPoisson解の存在例ではない。

## 全概型の非被約性と次の代数計算

Jacobi idealをIとする。固定した基底・体積・跡双対でP=Pf8、b=交換子写像、C=η³/3!の体積双対の交換子を定義する（thm:flag-cubic-reduction）。

- 15P+tr(bC)∈I。有理数係数行列1397×600の階数579、264個の非零二次乗数を再構成して全係数を照合する。
- Pを追加すると階数580。Pは重み零の四次式なので、これはP∉Iの厳密証明。
- 幾何的完全分類からC∈sqrt(I)、P∈sqrt(I)。従ってPの剰余類は非零冪零元で、Poisson概型全体は非被約。一般点の滑らかさと矛盾しない。

Pの冪零指数、冪零部分の台、全埋め込まれた成分、sqrt(I)の生成系は未計算。Cの定義とPfaffian恒等式は `check_cubic_obstruction.py` から再生成できる。巨大な展開出力やキャッシュは不要。幾何的根基所属と、明示的なC_i^n∈Iの計算証明書とは区別する。

零因子分類の補助計算にも概型上の注意がある。Ω¹(2,1)のFrobenius式はx^t adj(B)x。sym(adj B)=0とrank B≤1は閉点では同値だが、六式のidealはrank≤1の被約idealとは同じでない。B=diag(1,0,0)における接空間は前者が6、後者が5。零点集合の分類をideal等式へ強めない。

## 先行研究の精査と保持する明示例

Kuster, *Codimension-one foliations on adjoint varieties*, [arXiv:2503.14446v3](https://arxiv.org/abs/2503.14446v3), 2026-07-28, §5.2.1、Theorem 5.7（PDF p.26）はprimitive葉層のR,B,A三成分を記載する。Proposition 5.3はn≥3を仮定する一方、§5.2.1ではn=2へ引用される。続くLemma 5.8とPropositions 5.9–5.11は接する一次元葉層・群作用を仮定しており、安定な有理葉層の分岐を別に処理する必要がある。本稿はこの点を独立に解決した。先行する分類主張と今回の証明を区別し、分類自体の新規性は主張しない。

**代数的可積分な二重対数型がpencilとは限らない。** 本文rem:flag-log-counterexampleの
ω=4c da−2a dc=γ(3e2∧e5−e1∧e3)、f=a²/cはprimitive、Gaussian rank4、一般ファイバー類(2,1)、r(f)=2。従ってB\Rに属する。Kuster Example 5.6の交叉についての補足記述に対する反例であり、Theorem 5.7そのものの反例ではない。高次元版Proposition 5.4の論証でも、一般葉Zの射影ファイバーとの交叉が葉の一つだけとは限らない点に注意する。

**affine型のnon-Kupka点。** p=([1:0:0],[0:0:1])ではX_A=X_N=0。そのためω_aff=ι_(X_A∧X_N)volは二次以上で消え、ω_aff(p)=dω_aff(p)=0。Example 5.6のnon-Kupka点が無いという文は文字通りには成り立たないが、これだけで成分性・剛性の結論を否定しない。本稿の成分性はJacobi微分21・軌道微分7で直接証明している。両明示例の検算は `check_foliation_examples.py`。

LPT2013の一次資料は [arXiv:1112.3871v3](https://arxiv.org/abs/1112.3871v3)。全Poisson分類Theorem 9.1やProposition 3.5はPicard数1限定であり、Fへの適用根拠にしない。BFM2023, arXiv:2209.06487v2のTheorem BのcominusculeリストにもFは入らない。必要な書誌情報・DOIは `papers/references.bib` に集約する。

## 四次元積の全方程式と四十六成分

H0(∧²T)=10⊕64⊕10、π=A+R+B、R∈sl3⊗sl3の8×8行列。Jacobi値域は80⊕80。全160二次式は独立で、疎展開は2480項。`check_product.py --full-model` は標準Pythonだけで全式を生成する。基底・Schouten符号・ターゲット座標・証明書の生成法は本文 prop:product-certificates とコードに固定した。`--certificates` は必要な小行列式の行・列添字を再生成する。

| 族 | 個数 | 次元 | 一般混合階数 | 点ごとの一般階数 | 全Poisson概型の一般点 |
|---|---:|---:|---:|---:|---|
| 分離S |1|20|0|4|滑らか |
| Z_CC, Z_CT, Z_TC |3|17|1|4|滑らか |
| Z_TT |1|18|2|4|滑らか |
| N_x, N_y |2|22|2|2|横断二重点 |
| E_2,x, E_2,y |2|20|3|2|滑らか |
| E_−1,x, E_−1,y |2|16|3|2|滑らか |
| モノポールを含むM |1|19|8|4|滑らか |
| K_s, K_vee |2|17|8|4|滑らか |
| H_x, H_y |2|19|8|4|滑らか |
| R_△ |1|19|4|2|滑らか |
| P_net |1|19|8|2|滑らか |
| C |1|17|8|4|滑らか |
| L_CT,L_TC |2|16|2|4|滑らか |
| 三次接続J |1|19|8|4|滑らか |
| A_MP,A_PM |2|16|2|4|滑らか |
| A_MM（交換不変） |1|16|2|4|滑らか |
| Q_sr,Q_rs |2|16|3|4|滑らか |
| B_x,B_y |2|17|4|4|滑らか |
| D_x,D_y |2|16|4|4|滑らか |
| D_x^res,D_y^res |2|16|3|4|滑らか |
| T_x,T_y |2|16|3|4|滑らか |
| U_x,U_y |2|16|3|4|滑らか |
| W_1,x,W_1,y,W_2,x,W_2,y |4|16|2|4|滑らか |
| V_x,V_y |2|17|4|4|滑らか |
| Y_x,Y_y |2|16|3|4|滑らか |
| X（交換不変） |1|15|6|4|滑らか |

全体については「少なくとも四十六成分」であり、全成分数とは断定しない。SNC部分・全rank2・一方純粋曲線が被約既約の部分では尽性を証明した。本文 cor:product-components、cor:product-eight-ranktwo-components、thm:product-integral-pure-exhaustive。群掃引の像の微分Dが実際にJacobi微分Jの核に入ることを整数で検算し、非零小行列式からrankJ+rankD=84を得た場合に一般滑らかさを証明する。有限体でのrankのみからQQでの上界を推測しない。`check_product.rank_certificate` は整数行列専用であり、有理数入力は先に分母を払って整数化する。

### 非Lie混合支持のY_x/Y_y

Y_xは `χ_t=2(ab−1)∂ab−3cd∂cd+H∧K+2F∧P−tE∧Q` のt≠0のG×C*軌道閉包であり、Y_yは因子交換。H=a∂a−b∂b、E=a²∂a+(ab−2)∂b、F=∂b、K=3c∂c+d∂d、P=c∂d、Q=∂d。t≠0は同一G軌道で、t=0は2η_1,−3/2となりW_1,xにも属する。全パラメーターJacobiとPf=6c(ta(ab−1)−(ab−1)d−ac)を確認した。一般退化因子は(0,1),(0,1),(3,1)。射影モノドロミーは位数二、水平射影はPmat=[[1,0,0],[0,0,0],[ta,0,0]]。

整数代表の非零84基底座標は `{0:−2,5:2,10:3,11:1,18:−3,19:−1,37:2,39:2,61:−1,79:−3}`。全Jacobi微分J68／群とスカラー微分D16の小行列式mod101はx側52/100、交換側63/13で、JD=0を整数上で確認する。従って全概型で滑らかな16次元点であり、軌道閉包は成分。第一支持〈H,E,F〉は[F,E]=a∂bを含まず、第二支持〈K,P,Q〉は可解Lie代数。この非Lie性が既存の同次元・同mixed3・同rank4成分Q,D^res,T,Uとの相異性を与える。純粋曲線型の順序からY_x≠Y_y。他次元・他一般階数の成分とも異なる。Wとの共通点での全通過成分や局所環は未決。証明は thm:product-nonlie-support-components、再現は `check_product_order_two_degenerate.py`。この新二成分は「既成分への帰属のみ」を探索目的にしてはならない具体例である。

### 二重双一次因子を持つ十五次元成分X

f=b−a²とし、pureをA=f、B=c²/2−4kd、混合場を u=(c/2+2ka, ac+3d/2+kb)、v=(2ac+d+6kb, bc+2ad) とするPoisson族ξ_kを取る。X=閉包(G・ξ_1)は十五次元成分で、k≠0は一つのG軌道、ξ_0もその境界にある（thm:product-double-flag-component）。(c,d)↦(c/k,d/k)がξ_kをξ_1へ移し、重み(1,2,1,2)の同時拡大が全体のスカラー倍をG軌道へ吸収する。F(a,b,c,d)=(c/4,d/2,4a,2b)はξ_1を−ξ_1へ押すため、因子交換で新たな別成分は生じない。Gにおける全安定化群は(a,b,c,d)↦(a+s,b+2sa+s²,c−4s,d−sc+2s²)の加法群G_aであり、稠密開軌道はG/G_a、有理商の次元は零である。

Pfaffianは(3/2)(ac+d+2kb)²で、同次式は(3/2)x0 y0(x1 y1+x0 y2+2kx2 y0)²となる。k≠0で双一次因子は滑らか。両pureは二次曲線＋接線、一般混合rankは6である。単純固有値への射影は P=(1,−4ka,4ka²−2kb)^t(1,0,0)、原始行はℓ=(1,0,0)、m=(2kb,a,1)、相対指数r=3/2である。射影は非定数で次数二となり、定数射影の分類では検出できない。

ξ_1における全Jacobi微分69と実際のG軌道微分15の相補小行列式はmod101で33/80、整数上でJD=0である。これにより全概型で滑らかな十五次元点と成分性を認定し、従来の四十五成分とは次元で区別する。混合rank6は係数行列全体をQQ上でも確認した。原稿は product_order_two_linear_double.tex、再現は `check_product_order_two_linear_double.py --certificates`。成分の追加と全体の尽性は別である。

P²×P²の標準アフィン開集合上のξ_1について、A=a,F=b−a²,T=c+4a,H=ac+d+2bが多項式座標系であり、括弧は{A,F}=F,{A,T}=T/2,{A,H}=3H/2,{F,T}=H、残り二つは零となる。三次元Heisenberg代数に重み1,1/2,3/2の導分を加えた四次元可解Lie代数の双対である。H≠0は一つのシンプレクティック葉、H=0のrank零部分概型は被約直線F=T=H=0。rank2葉の第一積分はT≠0でF/T²である（prop:product-double-flag-linear-model）。この多項式同型は因子ごとの射影同型ではないため、固定コンパクト化の成分分類を別の問題に置き換えない。Lie–Poisson一般構成はPym2018 Remark3.7で確認し、この具体的コンパクト化・成分認定との関係を区別する。

### SNC部分の完全分類

平面SNC三次曲線はE（滑らかな三次）、C（滑らかな二次と割線）、T（三角形）の三型。対数場の次元は0,1,2。Pym Proposition 5.14のChern指標式で混合交差項の和Σa_i²b_i、Σa_ib_i²が零となり、各退化成分が一方の因子から来る。固定曲線対に対する全式はaΠ_x+bΠ_y+R、R∈g_Dx⊗g_Dy。非退化条件はTTでab−detR≠0、他でab≠0。SNC軌跡の閉包は表のSとZの五成分で尽くす。詳細証明はthm:product-snc-closure。

Okumura2020 Theorem 1.2、Proposition 4.1とPym Exercise 5.17は各因子次元≥3を仮定するため、P²×P²へその分類結論を直接適用しない。一般的なChern指標の公式と、その積に対する正値性の議論を用いる。

### 混合階数二の必要十分条件と例外

R=u1⊗v1+u2⊗v2、wU=u1∧u2、wV=v1∧v2とすると、Jacobiは本文 eq:rank2-left/right の二式。両wが非零なら左右支持はともに二次元Lie部分代数。可換四型とaffine全型に対する純粋三次成分の線形解表は sec:product-rank2-supports。`check_product_supports.py` がQQまたはQQ(t)で各表の全解を検算する。これは支持ごとの全表示であり、それらの閉包の全成分への帰属は残る。

wU=0の二平面は、一意の点pの三次元放射代数h_pに含まれる。パラメーターはP²×P²で、対角が可換二平面U_p、補集合がaffine型。相手VをLieに限定すると解を失う。例えばU=〈E01,E02〉、V=〈E01,E12〉、A=B=0はPoissonだがVはLieでない。

共鳴族はB=a(2b−a²)∂a∧∂b、h=−a∂a−2b∂b、Z_λ=ker(V↦L_VB+λh∧V)から得る。一般λの核はCh、λ=2でdim5、λ=−1でdim3。π=sB+∂u∧(−usλh+vV1+V2)を群で動かすとE_2,x、E_−1,xが得られる。因子交換でもう二成分。接線型conic+lineも同じ共鳴値を持ち、全核を割線型へ持ち上げて対応する共鳴成分へ帰属させる（thm:product-ranktwo-onepure-nonzero）。

さらにp,qを動かしてR∈h_p⊗h_q、A=B=0とする13次元族がある。両hの場が点ごとに従属なので任意のRがPoisson。一般混合階数は三、点ごとの階数は二。全族はR_△に含まれる（prop:product-puremixed-ranktwo）。局所係数F=γac+aU(d)+cV(b)+L(b,d)を、γ≠0で二つの射影剪断によりγa′c′+L−UV/γへ移すと、R_△のQ=T=0切片になる。γ=0は閉包で処理する。下の余因子切片ではrankN=1の分岐としても現れる。

**三角形型の全帰属。** π²=0、A=0、B≠0で零曲線が三角形なら、π∈R_△∪E_2,x∪Z_TT（本文 prop:product-ranktwo-triangle）。B=cd∂c∧∂d、h=αc∂c+βd∂dの共鳴直線はβ=1、α=−1、α−β=1で、三角形の対称群で同値。通常の共鳴点ではZ_h=〈h,∂c,d∂c〉、核内の二ベクトル場は第一平面の射影変換で新成分の標準形ν_αへ帰着する。共鳴交点では核は5次元で、B_ε=(cd+ε)∂c∧∂dへそのまま持ち上がり、E_2,xの境界となる。h=0は可換放射二平面をCartanへ変形しZ_TTへ帰属する。点ごとにrank1の構造補題を併用するので、この結論は先に放射型を仮定したものではない。

通常の共鳴点(α,β)=(1/2,1)では、B_ε=(cd+εc³)∂c∧∂dと核〈h,∂c−2εc∂d,d∂c+2ε(c²∂c+cd∂d)〉がE_−1,xへの変形を与える。従ってこの点の全放射族はR_△とE_−1,xの双方に含まれる。本文 rem:product-triangle-minusone-boundary。全成分交叉の尽性は未決。

### 一般階数二の高混合階数部分

π²=0かつA=0またはB=0なら、Rは点ごとに行列階数高々一。左右の像の飽和L=O(a,b),M=O(c,d)について、Euler列とR∈H0(L⊗M)からa,d∈{0,1}, −d≤b≤0, −a≤c≤0。b=0またはc=0なら混合階数一または放射支持。残るL=O(1,−1),M=O(−1,1)ではR=(Py mod x)⊗(Qx mod y)、rankP,Q≥2となる。一方のJacobi成分がQP=tIを強制し、rankの不等式からt≠0。これで標準×標準Casimir π_sに帰着し、全sl3支持から純粋成分も零になる。詳細は thm:product-ranktwo-highmixed、検算は `check_product_ranktwo.py`。

従ってこの仮定下の混合rank≥4の構造は一軌道・スカラー倍のみで、実際のrankは8。葉は二点を結ぶ直線ℓを固定した(ℓ×ℓ)\Δである。単に片方の射影分布の像が一次元だから固定h_pに入る、とする還元は誤りで、π_sが反例になる。一方の純粋成分が零の残る全帰属も、下の全三次曲線型の分類により解決した。両純粋成分非零のrank2の尽性も、安定・厳密半安定の二分によって解決した。

### 一方の純粋成分が零の階数二構造の尽性

A=0、B≠0なら、全ての構造は S∪Z_TC∪Z_TT∪N_y∪E_2,x∪E_−1,x∪R_△ に入る。A=B=0なら Z_TT∪N_x∪N_y∪R_△∪K_s に入る。因子交換も含めた包含は thm:product-ranktwo-onepure-exhaustive。各成分との交叉の全記述とは区別する。

被約既約三次（滑らか・節点・尖点）ではg_B={V:L_VB=0}=0であり、点ごとrank1の構造補題の全分岐でR=0を得る。節点・尖点の八次小行列式は24,36、Hesse族では2187(κ³−1)²。完全な証明は prop:product-irreducible-pure-ranktwo。零曲線の射影自己同型Lie代数と、Poisson双ベクトルそのものを保つg_Bは区別する。

可約・重複型では左放射型 B+∂u∧(−uh+vV1+V2) の条件はh∈g_B、V_i∈ker(V↦L_VB+h∧V)。右支持型と混合rank1も別途処理する。一般と特殊で核次元が一致する多項式変形では、非零最大小行列式を局所化して任意の核ベクトルを持ち上げる。接線→割線、共点三直線→三角形、二重直線→三角形または共点型、三重直線→二重直線または二次曲線と割線、を使う。全核表と必要な座標変換は papers/sections/product_cubic_ranktwo.tex に集約した。check_product_cubic_ranktwo.py は全層の核、特殊値の小行列式、七変形、接線→割線の直接pushforwardを厳密再現する。

三重直線の混合rank1をZ_TCへ移すには、面積保存場h=X_Hに対しHε=H+εK、Bε=1+εHε、hε=X_Hεを使う。一般の二次Kで一般非零εのconicが滑らかかつ無限遠に横断的となる。この構成により任意の右場を含む。

### 両純粋成分を持つ階数二成分と接葉層

R_△は19次元の有理既約成分で、因子交換に不変。一般混合rank4、一般Poisson rank2、両純粋成分は非零で零曲線は三角形。六次元線型族の群掃引を、認証点ν_3におけるJ/D階数65/19と整数JD=0により成分と認定した。小行列式はmod101で29,21。`check_product_triangle_ranktwo.py` が全基底のJacobi相互可換性・Pfaffian零・交換対称性・共鳴境界を再現する。

より内在的には、Z=V0−W0=a∂a−c∂cに対しL_Z={π: Z∧π=0, [Z,π]=0}は11次元の線型Poisson空間で、R_△=closure(G·L_Z)。二次式Q(b),T(d)、双一次式L(b,d)、定数θによる全表示は本文 prop:product-triangle-invariant-slice。Zの中心化群Hは次元8で、G×^H L_Z→R_△は双有理。一般接大域場はCZ、無限小Poisson自己同型もCZなので、群軌道次元15、有理商次元4（スカラー倍で割る前）。`check_product_bipure.py` は制約核次元11、接大域場・自己同型の次元1を整数上界とmod101の非零小行列式1,17,17から証明する。

Q,T,L≠0なら、飽和接葉層Fは0→O(−1,−1)→O⊕O(−1,0)⊕O(0,−1)→F→0で記述される。最初の射は(L̃,Y1,−X1)、L̃は(X0,X2;Y0,Y2)の双一次式。c1F=0、c2F=H_xH_y、H0F=CZ。Fの非局所自由集合はX1=Y1=L̃=0で、一般にP1×P1内の滑らかな(1,1)有理曲線。埋込みF→TXの葉層特異集合全体やπの零集合全体とは同一視しない。完全な構成・反射性と飽和性は prop:product-triangle-tangent-resolution。

任意のπ²=0、A,B≠0にもdetF=O・零因子なし・全偏極で半安定が成立する。各純粋成分は平面上の二つの大域場の外積だが、積上のπ自身の大域外積表示は従わず、R_△の混合rank4が反例。U_A=P²_x∖{A=0}上ではFは自明P²_y束の平坦PGL3接続となる。全偏極で安定な分岐は下のネット成分で実現する。安定で一方の純粋零因子が被約ならネットに属し、厳密半安定分岐は全帰属を解決した。三重直線の安定分岐も下で尽くした。二重直線と別の直線の和も下の行列分類で解決し、全安定分岐がネットに属する。正則葉層の構造定理を特異なFへ直接適用しない（prop:product-bipure-semistable）。

### ネットのPlücker錐と安定分岐

L=O(1,1)、W=H0(L)≅C9とし、ω=f0 df1∧df2−f1 df0∧df2+f2 df0∧df1からΓ:∧³W→H0(∧²TX)を得る。Γは84次元線型同型であり、Cauchy分解の10⊕64⊕10各成分で非零となることから証明できる。Plücker錐の像P_netは有理19次元既約成分。完全な証明と明示三行列は thm:product-net-component。check_product_net.py の証明書は Γの84次行列式23、J/D階数65/19の小行列式69/98、mixedrank8の行列式43（全てmod101）と整数JD=0。明示点の両三次のJacobian idealは全15次元の四次形式を含み、小行列式85/87により複素数上の滑らかさが従う。Z↦Z∧πの16次小行列式41も接大域場なしを直接認証する。

一般元の純粋三次曲線は共通基底曲線E={f0=f1=f2=0}とそれぞれ同型。一般葉の閉包Sは二つの(1,1)因子の滑らかな完全交叉で、−K_S=L|S、K_S²=6、E∈|−K_S|。一般葉はS∖E。一般G軌道次元16、有理商次元3であり、商の完全な幾何的記述・有理性は未証明。一般の接葉層は全偏極で安定であり、安定分岐は実在する。

特別なネットf=x×y、すなわち (x1y2−x2y1,x2y0−x0y2,x0y1−x1y0) は標準Casimir π_sを与える。既存のπ_sとの全整数係数一致をコードで確認した。従ってπ_s∈K_s∩P_net。この特殊ネットの基底集合は対角面であり、一般の楕円基底曲線とは異なる。

**接大域場の一般条件。** 両純粋成分非零の場合、Z∧π=0から [Z,π]=cπ（c定数）、A=Z_x∧U_x、B=Z_y∧U_yを得る（prop:product-bipure-tangent-fields）。c=0は一般には成立しない。例えばZ=a∂a+b∂b+c∂c+d∂d、Y=∂a+∂c、π=Z∧Yでは [Z,π]=−π、A=−b∂a∧∂b、B=−d∂c∧∂d。従って不変切片だけを分類して接大域場分岐の尽性とはできない。

純粋三次形式の一方が既約、すなわち零曲線が被約かつ既約なら、接葉層は全偏極で安定。滑らか・節点の対数場は零、尖点の唯一の候補2a∂a+3b∂bは純粋双ベクトルを外積として割れないことによる。詳細は同命題。被約既約純粋曲線については、以下の接続の議論によってネット帰属を証明した。安定な可約被約曲線は下の一般定理で処理し、二重直線と別の直線の和も下で処理し、全安定分岐の尽性が成立する。

### 被約既約純粋曲線のネット尽性

A,B≠0、π²=0、一方の零曲線Eが被約既約ならπ∈P_net（thm:product-irreducible-pure-net）。滑らか・節点・尖点を全て含む。Nori1983 p307、§6 Prop6.5/Example6.7 の既知基本群π₁(P²∖E)=Z/3を用いるが、全ての有限モノドロミー接続が自動的に代数的になるとは仮定しない。

平坦SL3接続Ω∈H⁰(Ω¹(E))⊗sl3を滑らかな極の一般点で(P dt+Q ds)/tと書くと、純粋Bの正則性と平坦性から v_P∧v_Q=0、[P,Q]=Q。Q≠0ならPの固有値は(2/3,−1/3,−1/3)に限る（局所行列補題）。Qが恒等零ならΩは対数的で、滑らか・節点では対数的一形式なし、尖点では唯一のαがdα≠0となるため、いずれもflat Ω=0、B≠0に矛盾する。

有限基本群によりモノドロミーは半単純で、上の固有値から射影モノドロミーは自明。横断Fuchs方程式の一様有限増大評価とHartogs延長によりΩ=(N⁻¹dN)₀を有理行列で表示する。原始的な同次m次行列NではdetN=c f^m、Smith指数は0=n1≤n2≤n3、和m。単純極により残差は下三角で固有値n_i−m/3なのでm=1が強制される。したがってN(x)yは双一次ネットとなる。この論法は被約既約性を本質的に使う。完全な証明を本文に置き、局所行列式とnode/cusp/Fermat安定化群・dαはcheck_irreducible_pure_net.pyで検証する。

### 被約純粋曲線を持つ安定分岐と代数可積分性

A,B≠0、π²=0、F安定なら、純粋因子の被約性なしでFは代数可積分、U_A上の射影モノドロミーは有限である（prop:product-stable-algebraic）。高次数の一般完全交叉曲面への制限は安定かつ単連結なので、BogomolovとUhlenbeck–Yauからc₂(F)H²>0。Druel2018 Theorem6.1をF*へ適用し、対称冪の高次消滅とProposition8.4によって代数可積分性を得る。有限モノドロミーは代数葉と射影束の平坦性から従う。正則葉層やTXの直和分解は仮定しない。著者訂正文はProp5.4とCor8.3を修正するが、Prop8.4の証明は変更不要と明記する。

**片側の純粋零因子が被約なら、安定分岐は全てネットで尽くす**（thm:product-stable-reduced-net）。二次曲線に沿う対数接続は、割線ならB=0、接線なら大域場の外積となる。三直線では非対数的成分が高々一つだと大域水平接場が存在する。従って安定分岐で対数的な成分は高々一本の直線。非対数的成分の射影meridianは自明なので、残る補集合C²の単連結性から有理展開行列Nを得る。非対数的成分の行列式重複度は一。

残る対数的直線ℓに沿って、Λ=NR³はt∂tと∂sに安定である。有限商の次数射影と定数体を用いる格子補題により、定数行変換で各行がℓ^niで割れる。原始性n1=0、各ni≤m、和3m−2からm≤2。m2なら下二行がℓ²×定数行となってyだけの非定数第一積分を生じB=0となる。従ってm1。完全な証明は本文の格子補題と次数排除命題にあり、ここでは重複しない。

非被約純粋曲線は、三重直線と二重直線＋別の直線の両方を直接的な行列計算で全て解決した。有限モノドロミーだけから高次極を持つ接続の有理性を結論する方法は使わない。A=s0+s1a+s2bに対してΩ=(Vda−Udb)/A、平坦性[U,V]=A(Ua+Vb)−s1U−s2V、純粋条件v_U∧v_V=ABを全係数で扱う。

### 接大域場の完全な還元と三つの階数四成分

固定Z=Zx+Zyに対し、接二重ベクトル空間T_ZをZ∧H⁰(T)で割った商は (K_Zx/CZx)⊗(K_Zy/CZy)、K_z={u:z∧u=0}。片側に零因子がなければ商は零。双方z_i=ℓ_i e_iなら商は四次元でadZの重みは−(λx+λy)。純粋非零成分の重み{0,λx}∩{0,λy}との比較により、外積でない分岐はc=0かつλx+λy=0に限られる。半単純反対重みはR_△、冪零対の全11次元切片も明示線型変形によりR_△へ入る。h⁰F=1ならこの分岐、h⁰F=2ならF=O²で二次元Lie代数作用となる（thm:product-bipure-tangent-dichotomy）。

二次元作用は可換とaffineに分かれる。可換分岐はZ_TTへ帰属する。affineの両射影がprincipal型なら一軌道でC、principal/minimal型ならL_CTまたはL_TC、minimal/minimal型なら派生場が冪零対なのでR_△に入る。従って全厳密半安定双純粋rank2は R_△∪Z_TT∪C∪L_CT∪L_TC に属する。個々の成分との交叉全体を決定する主張ではない。

CはH=−V0−2V1−W0−2W1、E=V2+V5+W2+W5のπ_aff=H∧Eを滑らかな点として含む17次元成分。二パラメーター四次多項式族と全証明はthm:product-conic-component。J/D階数67/17の小行列式はmod101で57/86、一般点(1,2)では80/76、mixed determinant80。一般純粋曲線は両側とも二次曲線と割線、一般点はrank4、一般軌道15、有理商次元2。因子交換で不変。

L_CT,L_TCは各16次元の階数四成分で、一般混合rank2、純粋曲線型C/TとT/C。μ=3の認証点でJ/D階数68/16、小行列式12/26。全Poisson変形はLie作用の軌道閉包より大きい。構成の全表示、principal/minimal affine点からの境界変形、Lie型の全表は本文 thm:product-conic-triangle-components と thm:product-bipure-strict-semistable-exhaustive に保持する。

両純粋曲線が三重直線でも安定なネット点が存在する。f=(1+ac,c+ad+b,d−bc)から得るπはA=1、B=c³、mixedrank8、H⁰F=0である。接場行列の16次小行列式はmod101で2、混合行列式は98。従って非被約pureだけから接大域場を強制して安定分岐を排除する方針は成立しない。完全な表示は本文のネット節、検算はcheck_product_tangent_reduction.py。さらにネット内で片側三重直線かつ安定ならこの例のG×C*軌道に限る（prop:product-net-stable-triple-line）。det(X₀I+X₁N₁+X₂N₂)=X₀³から冪零二平面を分類し、同時上三角型を大域接場で排除する。例外型はJとN=[[0,0,0],[1,0,0],[0,−1,0]]の一つだけである。

この点の全Jacobi微分のQQ階数は58、全Poisson接空間は26次元。一方、Pfaffian係数の微分を加えたJ₂は65、net微分Dは19で、整数J₂D=0とmod101の小行列式80/85がある。従って階数二以下Poisson概型はこの点で滑らかな19次元で、近傍でネットに一致する（prop:product-net-triple-line-local、check_ranktwo_net_boundary.py）。局所尽性から別の安定成分の大域的不在は結論しない。

### 三重直線の安定分岐全体と非被約ネット

**三重直線を持つ安定な階数二構造の全ては既存ネットの一軌道・定数倍に限られる**（thm:product-stable-triple-line-exhaustive）。A=1、R=ΣV_i∧v_Mi、C=M6,D=M7と書く。Ω=Vda−Udbは二次多項式係数で、[U,V]=M0+M1+3aC+3bD、v_U∧v_Vはa,bに依存しない。

最高次のQ=aC+bD、S=a²M5−ab(M0−M1)−b²M4は可換かつ射影場として平行である。独立なC,Dの全pencilはrank1 nilpotentに限られる。共通像型とdim⟨C,D⟩=1はB0を強制する。C=D0では非零大域水平場が存在するので安定でない。従って安定分岐は共通核型だけである。これらの証明は product_tripleline_exhaustion.tex、検算はcheck_product_tripleline_reduction.pyに保持する。

共通核型をC=E01,D=−E21と規格化し、平行移動すると、二次方程式は24未知数の57線形式となる。その21次小行列式は正確に4κ⁸、全てのκ≠0で残る自由度は3。下位の3係数式が全自由度を決め、detN=1の一次行列Nκを得る。κ0も排除するため特殊値の取りこぼしはない。Nκ⁻¹dNκ=ΩとB=c³/κ²を厳密検証する（check_product_tripleline_kernel.py）。これでネット外の三重直線型も排除した。Druelの代数可積分性には依存しない直接証明である。

ネット内で両純粋零因子が二重直線＋別の直線となる安定部分は、G×C*で正確に三代表となる（prop:product-net-stable-double-lines）。M=I+(a−1)S+bT、S=E11+E23とし、detM=aの全係数式を解く。代表Tと全正規化は本文に置く。混合階数は8,4,4、両側の支持交点での評価rankの組は(2,2),(1,2),(2,1)。因子交換は後二つを交換する。全てで接場行列rank16、J₂/Dのrank65/19・整数積零を確認し、mod101小行列式は(48,4),(40,98),(12,93)。従って非被約純粋曲線を二つ持つ安定ネットは三重直線を含む四代表で尽くし、全域で階数二概型は局所的にネットと一致する。G作用だけの有限軌道分類と取り違えず、非零定数倍も含める。

### 二重直線の全分岐と一般階数二八成分の尽性

A=aと規格化した二重直線＋別線の分岐も、C=M6,D=M7の張る次元2,1,0で全て解決した（product_doubleline_exhaustion.tex）。次元2では全pencilがrank1nilpotentに限られ、共通像型を排除する。比例する最高次の標準形では[C,Y]=2C、β(C,Y)=0からadYの固有値が0,±2となり、[M−3δC,Y]=M−3δCがM=3δC、B0を強制する。平行移動後のδを保持する。

共通核型の57×24線型系は三重直線と同じ係数行列を持つ。一般Aでもminor4κ⁸を保ち、下位式はu=w0,κv=s0を強制する。展開行列はNκ=[[1,−a/κ,0],[bκ²,A,aκ²],[0,b/κ,1]]でdetNκ=A、B=c²(s1/κ−s2d/κ+s0c/κ²)。κ0は上の残差固有値で排除する。check_product_tripleline_kernel.pyが一般s0,s1,s2を記号のまま検証する。

最高次次元1ではC=E10,D0、三次条件と平行移動でM0=M+ηE12,M1=M,M4=0,M5=εE12に帰着する。外積条件はs0=0,εs2+ηs1=0,s1X+s2Y0を与える。相対方向が平行ならnet(a,c+ad,b+d)、独立ならnet(b,c−ad+pa+z,a+d)。零パラメータと線型解の零枝を全て処理し、二つの19×16系のrank10と低次条件の全解をcheck_product_doubleline_dependent.pyで再現する。後者のBは被約な二次曲線＋接線であるが、ネット表示自体は被約分岐の定理に依存しない。

最高次が零なら、a0上の残差P=Y+bN,Q=X+bFは[P,Q]=Q,βPQ0を満たす。Q0は大域接場、Q≠0ならP+I/3がrank1idempotent pencilである。固定像は全て大域接場を与えるかB0。動く像の共通核型はY=E00−I/3,N=E10,X=E02,F=E12に規格化できる。28×16線型系の全解はM=N+μF,E=νF、固定14次minor−2。全非線形条件も恒等的に成立し、net(d,a−bd,c−b+νad−μbd)に一致する。check_product_doubleline_zero_highest.pyは全μνのJacobi/Pfaffianと84係数一致を検証する。

これらを被約・三重直線の結果と合わせ、**A,B≠0かつ安定なrank2は全てP_net**（thm:product-stable-ranktwo-net-exhaustive）。一方pure零と厳密半安定の全帰属も既にあるので、全rank≤2点が既知成分の有限和に入る。未知の全Poisson既約成分が一般rank2なら、その全体がこの閉有限和に入り、既約性と成分の極大性に反する。従って **一般rank2成分はN二つ、E四つ、R_△、P_netの正確に八つ**（cor:product-eight-ranktwo-components）。rank≤2閉部分概型自身の既約成分数や全scheme構造は、この系とは別の問題である。

### Gaussian逆像のPlücker二次障害

#### 表現の記法と二次関係

W=H⁰(O(1,1))=U⊗V とし、座標関数側の標準三次元表現を E=U*、F=V* とする。したがって Plücker座標関数は Λ³(E⊗F) に属する。以下の数字は既約SL₃表現を表し、10=最高重み(3,0)=Sym³(E)、10̄=最高重み(0,3)=Sym³(E*)、8=(1,1)、27=(2,2)、1=(0,0) とする。第二因子にも同じ記法を用いる。点の表現と座標関数の表現を混同しない。

I_Gr,2 を Gr(3,9) のPlücker錐の二次関係の空間とする。二要素集合I、四要素集合Jに対する

    Σ_{j∈J} (−1)^{position(j,J)} p_{I∪{j}} p_{J∖{j}}

を、添字の順列符号と重複時の零を含めて展開する。標準的な全Plücker二次関係であり、その有理数上の階数は1050である。重みはI,Jに含まれる九基底の第一・第二因子別の出現回数で与える。226重量ブロックごとの **有理数による掃き出し** と、三変数Schur指標を用いる最高重み減算法により

    I_Gr,2 ≅ (27,8) ⊕ (8,27) ⊕ (27,1) ⊕ (1,27)
             ⊕ (10,10)
             ⊕ (10,8) ⊕ (8,10) ⊕ (10̄,8) ⊕ (8,10̄)
             ⊕ 2(8,8) ⊕ (8,1) ⊕ (1,8)

を得る。次元の和は432+54+100+320+128+16=1050。コード `check_product_plucker.py` は全二次式をその場で生成し、各重みでQQとmod101の階数が一致することも確認する。数値標本からの推測ではない。

既存Gaussian同型Γによって、160個のJacobi式と100個のPfaffian係数はI_Gr,2に入る。前者の表現は (10,8)⊕(8,10)、後者は (10,10) である。既存のJacobi独立性と、Pfaffian係数に現れる100個の相異なる純粋成分積A_i B_jから、合計260式が独立と分かる。Jacobi式にはA_i B_j項がない。

従って、二次式のベクトル空間として不足する商は790次元で、

    (27,8) ⊕ (8,27) ⊕ (27,1) ⊕ (1,27)
    ⊕ (10̄,8) ⊕ (8,10̄) ⊕ 2(8,8) ⊕ (8,1) ⊕ (1,8)

である。この事実から「JacobiとPfaffianに加えて790個の独立な追加条件が本質的に必要」と結論してはいけない。高次の理想所属、根基、開集合への制限、接葉層の安定性などで追加条件が従う可能性が残る。ここで確定したのは **二次斉次成分の線型的な差** である。

#### 十六個の二次共変量

混合項Rをsl₃⊗sl₃として書き、跡零三次行列X_i,Y_jと係数r_ijを用いて

    T_R = Σ r_ij X_i⊗Y_j ∈ End(C³⊗C³),
    C_x(R) = (tr_y T_R²)_0,
    C_y(R) = (tr_x T_R²)_0

と置く。添字0は跡零部分を表す。これらはPGL₃×PGL₃同変で、各々八個、合計十六個の二次式である。上記分解の (8,1)⊕(1,8) がこれに当たる。

**確定した恒等式：** Γ(Λ³の分解可能三ベクトル) 上では C_x=C_y=0。

再現コード `check_product_net_covariants.py` は、一般行列 [I₃ | Z] の18個の独立変数で全84個の三次小行列式を作り、Γを適用して、C_x,C_y の全成分が多項式として厳密に零であることを確認する。このPlücker chartは稠密であり、二次斉次性によりアフィン錐全体での恒等式になる。

応用として

    H=−V₀−2V₁−W₀−2W₁,
    E=V₂+V₅+W₂+W₅,
    π_aff=H∧E

について C_x=C_y=2E₂₀≠0。従って π_aff はnet成分に属さない。これは全Poisson接空間の次元を使わない独立の非包含証明である。

#### 二次共変量から接場を直接作る方法の障害

C_x,C_y は一般には接ベクトル場ではない。三角型線型族の係数を

    (p,q,r,s,t,κ)=(2,3,5,7,11,13)

とした点では、三ベクトル場 (C_x,0)∧π と (0,C_y)∧π は有理数上で一次独立である。従って (α C_x,β C_y)∧π=0 ならα=β=0。

Sym²(H⁰(Λ²T_X)*) における各adjointの重複度は一である。そのため全空間からsl₃⊕sl₃への二次同変多項式写像は (αC_x,βC_y) の形に限られ、**全ての階数二Poisson点で接場になる非零の二次同変写像は存在しない。** これは高次共変量、別の表現を添えた行列値共変量、あるいは有理的な接場抽出を排除しない。さらに、C_x=C_y=0だけではネット所属は従わない。Z=∂a+a∂b+∂c+c∂d、Y_η=∂b+η∂d に対するπ_η=Z∧Y_ηは全ηでJacobi=Pfaffian=C_x=C_y=0であり、η≠0ならA=1、B=η（両側三重直線）である。Γ逆像の非零座標はp012=1,p014=−1,p016=−η,p023=1,p034=−η,p036=η。I=(0,1),J=(0,2,3,4)のPlücker関係はη+1となり、η≠−1ではネット外。η=−1ではネット(1,c−a,b+d−ac)を与える。従ってradical(Jacobi+Pfaffian+C16)とPlücker idealは異なる。この反例はh⁰F=2でZ_TT内にあり、安定性で飽和した場合の可能性は否定しない。check_product_net_covariants.pyが全恒等式を再現する。

#### 安定分岐の尽性と二次関係の位置づけ

安定な双純粋rank2のネット尽性は幾何と行列分類で解決した。従って安定な開集合上で、Jacobi＋Pfaffianの被約零集合はnetに一致する。これを全方程式の理想等式や非被約構造の不存在へ強めることはしていない。790次元の二次関係の差、共変量からの接場抽出の障害、厳密半安定上の共変量零の非net反例は、概型としての飽和や内在的な代数説明のために保持する。

### 一般二重構造と障害計算

N_xは点pの可換U_p、U_p不変二変数三次形式4次元、U_p⊗sl3の16次元を動かす22次元族。混合rank2の開集合ではpが回収される。普遍的εの完全式と大域性は eq:product-extra-tangent、thm:product-double。

その純粋y項A∧Bが22次元族に横断する一次変形を与える。整数点でrankJ=61、rankD=22、法線方向の付加rank23、二次障害の付加rank62。61式の消去後の残余idealは、普遍εによって(z²)に含まれ、非零二次障害によって(z²)に等しい。従ってC[[t1,…,t22,z]]/(z²)。単一点の二次障害だけでは一般非被約性は証明できない（z(z+t²)は被約）。普遍式の独立検算は `check_product_double.py`。

双対Casimir点ではkerJ=Cπ_C⊕ρ(∧²sl3)の29次元、imJ=ρ(∧³sl3)の55次元。全56三重作用のQQ前像を再構成でき、全二次障害は零。一方、最初の28素数を係数とする明示方向に非零の三次障害がある。二次持上げκの変更は[kerJ,kerJ]⊂imJのため三次障害類を変えない。`check_casimir_obstruction.py` と prop:product-casimir-obstruction。K_vee,H_x,H_yの三成分を通ることは確定したが、全通過成分は未決。接空間29から29次元成分を推測しない。

### 対角作用の二成分と修正CYBE切片

標準×双対の対角場D_iと、標準×標準のE_i=V_i+W_iを使う。各々でr=第2∧第6＋第3∧第7＋第4∧第5、h=第0∧第1とすると、対応するCasimir,r,hが線型Poisson族をなす。群掃引K_vee,K_sは各17次元成分。点(t,u,v)=(1,2,3)のJ/D階数67/17と混合rank8は `check_product_casimir_components.py` が整数で確認する。K_sの混合detは−(t−u)³(t+u)³(3t²+v²)。一般Pfaffianは三つの(1,1)因子で、K_veeでは各rank3、K_sでは各rank2。rank≤2因子三個の積という閉条件で二成分を区別する。完全な式と証明は `papers/sections/product_casimir_components.tex`。

双対Casimirの線型切片Cπ_C⊕ρ(∧²sl3)のPoisson概型は、A1×{r:[r,r] mod CΩ=0}と一致する（prop:product-casimir-yang-baxter）。incidence補集合を半単純余随伴軌道SL3/S(GL1×GL2)と同定し、対称分解[m,m]⊂hからρ(Ω)=0を得る。既存rank55証明でkerρ3=CΩなので逆も成立。これは全形式局所変形の記述ではない。二次Kuranishi障害を消す補正は線型切片外に出るため、切片自体の二次方程式と矛盾しない。

### 滑らかな三次形式を支配する二成分

H_yはA=0、H_xはB=0の各19次元成分。分母のない族P(t,ξ,η)は `papers/sections/product_elliptic_components.tex` に全式を置く。Pの各変数別次数は1以下なのでJacobiは各変数別2以下であり、{0,1,2}³の27点における全座標係数の整数恒等式が普遍証明になる。`check_product_elliptic.py` はこれと、P(2,1,−1)でのJ/D階数65/19、mixedrank8、非零Pfaffian、B射影rank10を再現する。

純粋Bは[(t+3)ξ+(t−3)ηd³−6c³−6(1+ξη)cd]∂c∧∂dであり、認証点は滑らかなFermat三次式5+d³−6c³。H_y→A10は支配的。下の行列式座標により、任意の滑らかなB上のH_yの全ファイバーは滑らかな既約9次元と証明した。同じ滑らかなBを持つ全Poisson構造の成分帰属も、S∪P_net∪H_y∪Jとして解決した。特にA=0かつrank4なら必ずH_yに属する。全相対概型の交叉・冪零構造、特異Bのファイバー、B=0境界、一般退化因子の絶対既約性は未解決。εP(ε^−1,0,0)→π_Cと因子交換からH_x,H_yとも双対Casimir点を含む。

### 固定三次形式上の楕円商

本文 prop:product-elliptic-parameter-curve、prop:product-relative-quotient-identification、thm:product-relative-picard、thm:product-determinantal-chart を参照。任意の滑らかなB上でH_yの全ファイバーはPic⁰(E)∖{O_E}上のPGL3主束である。一般Hesse形式上の明示族の掃引F_Eはこの全ファイバーに一致し、その射影商モデルはZ=E_inv≅Eとなる。

定数m,kはk(3k+4m³)≠0を満たすものとする。

- Hesse三次はE: Y0³+βY1³+γY2³−6mY0Y1Y2=0、βγ=−6k。
- 族のパラメーターはq=ξη、m=λ(1+q)、k=λ³(t²−9)q。
- C: w²=(m−λ)(9λ²(m−λ)+k)はE/μ3と同型。μ3は(U,V)↦(ζU,ζ²V)で自由に作用する。
- C上でq=(m−λ)/λ、t=w/[λ(m−λ)]、ξ=−6/[β(t+3)]、η=q/ξと取り、第二平面の座標変更d↦−β d/(6λ)を施すと、純粋第二成分は上記Eへ固定される。有限被覆や根の選択は不要。
- G不変量I2=tr(RKRᵗK)、I3=二つの対称三次trace tensorでR³を縮約したものを用いる。X=I2/8、Y=3I3/20とするとE_inv: Y²=X³+A X+B、A=162km−27m⁴、B=−243k²+810km³+54m⁶。
- C→E_invは次数3（Xの極はC上の3点に各位数2）。C→Z→E_invと分解し、二つの次数は(3,1)と確定する。I2/I3の普遍恒等式とWeierstrass式・判別式は `check_product_elliptic.py` の整数係数補間で再現する。独立な全変数記号計算でもI3を検証した。

#### 軌道再構成と混合階数の層別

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

### 三次接続成分と被約既約純粋成分の全分類

**Aの零曲線が被約既約なら、全Poisson構造はS∪P_net∪H_x∪Jに属する。** Bが被約既約の場合はH_xをH_yに置き換える。滑らか・節点・尖点を全て含む。Jは因子交換で不変であり、19次元、一般混合rank8・一般Poisson rank4・全概型の一般点で滑らかである。特に「両pureが滑らかなら分離族かnet」という二分は成立しない。完全な証明は thm:product-cubic-connection-component、thm:product-integral-pure-exhaustive。

任意階数でA=f≠0なら、R=∂a∧v_U+∂b∧v_Vから平坦接続Ω=(Vda−Udb)/fを得る。水平場D_a=∂a−v_V/f、D_b=∂b+v_U/fを使ってπ=fD_a∧D_b+Cと書くと、C=B−v_U∧v_V/fは水平な鉛直三次双ベクトルである。rank2条件はC=0であり、一般rank4ではC≠0。この区別を落とすと三次接続分岐を失う。

被約既約三次Eの補集合の基本群はZ/3。非中心なSL3モノドロミーは固有値(1,ζ,ζ²)を持つので、単純極の局所式Ω=(Pdt+Qds)/tと[P,Q]=QはQ=0を強制する。全体が対数的ならΩ=0となるため、射影モノドロミーは常に自明である。原始同次ゲージN、detN=cf^mを取ると、局所格子Λ=NO³はt∂t安定で、次数付き旗は∂sF_k⊂F_{k+1}を満たす。空いた次数では旗が定数になり、同次次数の比較から非零接続の可能性は正確にm=1/2/3、Smith型001/011/012に限られる。Eが滑らかな場合には局所graded Nakayamaにより有限点でもSmith型は跳躍しない（lem:product-simple-pole-graded-lattice、thm:product-smooth-cubic-gauge-degree）。

滑らかなEの次数三では像直線と接線平面の旗の次数d,eがd+e=9を満たす。分岐次数と平面曲線のδ不変量から(d,e)=(3,6),(6,3)だけが残る。C=C₀(Ny)/detNの単純極条件はf²∣C₀(Ny)であり、C₀≠0なら像の双対六次曲線を排除する。従って像は滑らかな三次埋込みφである。その偏極L=φ*O(1)、H=O_E(1)、η=LH⁻¹を用いると、η≠Oの場合は線型表示Mを選んでMN=fJ₁、N=adj(M)J₁と分解できる。MとJ₁のBeauvilleパラメーターはη⁻¹とη²なので、非自明な二等分点は排除される。η=Oは下の勾配ゲージである。像と接線旗が局所格子を一意に決めるため、これでrank4 Poisson構造に現れる次数三接続を尽くす（prop:product-cubic-gauge-osculating-flags、prop:product-cubic-gauge-factorization、thm:product-cubic-gauge-exhaustive）。この記述だけで相対概型の全交叉や冪零構造を決定したとはしない。

具体的にはt=(1,u,v)、λ=(1+u³+v³)/(uv)、F=Σx_i³−λx₀x₁x₂、q=−2t=(v³−u³,u(1−v³),v(u³−1))とし、標準Moore行列からN=adj(M_t)M_qを作る。uv(u³−1)(v³−1)(u³−v³)≠0、λ³≠27上で、純粋成分をA=F(x)、B=F(y)、混合接続を(N⁻¹dN)₀とすると普遍Poisson族となる。全係数式は本文に置く。`check_product_moore_family.py`はQ(u,v)上の64個のJacobi係数、Moore行列との普遍恒等式、勾配境界の一次jetを厳密に検証する。(u,v)=(2,3)でJacobi微分/実族微分は65/19、整数積零、小行列式はmod101で34/37、混合行列式は81、Pfaffian原点値361/91である（`check_product_cubic_connection_component.py`）。

**保持する境界例。** tをHesse曲線の原点へ寄せるとNの射影極限はF I−x(∇F)ᵗとなる。これから任意の三次Fに線型なPoisson族π_Fを得る（prop:product-cubic-gradient-boundary）。そのPfaffianはF(x)F(y)−(∇F(x)·y)(yᵗHessF(x)y)/2である。F=x₀³+x₁³+x₂³なら両pureは滑らか、Pfaffianのアフィン原点値は−8、混合rankは6であり、分離でもnetでもない。一般Moore点の混合rank8と、この特殊境界点のrankを区別する。

このPfaffian公式は一般の十係数を機械展開した結果ではなく、Euler式からの直接計算である。x=(1,a,b)、q=∇F(x)·y、h=HessF(x)yと置くと、上のゲージからUy=q e₂−h₂x/2、Vy=−q e₁+h₁x/2を得る。従ってdet(y,Uy,Vy)=q²y₀−q[h₁(ay₀−y₁)+h₂(by₀−y₂)]/2。HessF(x)x=2∇F(x)によるah₁+bh₂=2q−h₀を代入すると、これはq(y·h)/2に等しい。PfaffianがAB−det(y,Uy,Vy)であることから公式が従い、両辺の同次性により全体へ延長する。

固定された非零混合接続に対して他方の純粋成分Bは一意である。差の非零三次式の安定化群は真部分空間を保つが、ゲージの次数・像曲線の接線旗から非零接続の係数行列は線型既約になるためである（prop:product-smooth-pure-unique-extension）。これにより次数一はnet、次数二はH、次数三はJへ帰属する。滑らかなBかつA=0の一般rank4分岐はH_yだけで尽くされ、co-Higgs側で同じ滑らかなB上の別成分を再探索する必要はない。

### 節点・尖点を含む次数三分岐の尽性

完全な証明は [特異既約純粋曲線の節](../papers/sections/product_singular_pure_classification.tex) にある。Smith型012は一般点でのみ使う。Q=coker Nはf²で零になる純次元一のCM層であり、正規化の像直線F0と接線平面F1から `d+e=9+a−b−ℓ` を得る。aは接線商の降下の欠損、bは像直線の降下の欠損、ℓは実際の像と飽和との長さである。導手の長さからa∈{0,1}、b∈{1,2}、ℓ≥0なのでd+e≤9となる。滑らかな等式d+e=9をそのまま使うことはできない。

rank4の残余三次式C0についてf²|C0(Ny)。像が二次曲線ならNᵗQN=f²Sを得て、射影行列がPGL2のSym²表現から来るため原始行列の次数が偶数となり、m=3に矛盾する。従って像は特異既約三次。像の型が節点なら(d,e)=(3k,4k)、尖点なら(3k,3k)なので、上界から正規化の被覆次数kは一である。さらにBの極消去から `φ*ω_C0=−ω_A/2` を得る。双対化一形式の極因子は節点で二つの単純極、尖点で一つの二位極なので、正規化の同型は特異点も保ち、Eから像三次曲線への同型へ降下する。

このとき補正は節点で(a,b,ℓ)=(0,1,1)、尖点で(0,1,2)と決まる。これは実際の像層と飽和との差の長さであり、特異点での全Smith型の分類ではない。

有限点で格子の型を別に選ぶ自由度はない。同じ一般点の像写像φなら、N⁻¹N′と逆行列が全余次元一で正則となり、P²の正規性と射影性から定数GL3である。L=φ*O(1)、η=LH⁻¹として、η=Oは勾配族、η≠OならN=adj(M)J₁、余核線束η⁻¹とη²という分解が特異点も含めて成立する。存在にはBeauville Proposition1.11を使い、特異点でのdMkの階数二は閉埋込みの二次元Zariski接空間から示す。η²=Oかつη≠Oは不可能。

節点標準形はF=x₀b²−a³−x₀a²、尖点はF=x₀b²−a³。正規化の座標ρで、明示Weierstrass族のηはO_E(P−o)、節点の貼合せ値はλ=(ρ−1)/(ρ+1)、尖点は−1/ρとなる。節点ではρ=0,±1を除く族とρ=∞の勾配族でG_m∖{−1}、尖点ではρ≠0の族と勾配族でG_a全体を覆う。従って特異既約pureの全次数三分岐もJへ帰属する。次数三では他方pureも非零で同じ特異型の既約三次である。一般化Picard群の群構造と、Poisson族・成分への帰属の追加論証を区別する。

`check_product_singular_cubic_connection.py` は四パラメーター族全体の行列式・単純極・Jacobi、正規化像とBの変換を厳密に確認する。節点Weierstrass点(u,v,l,m)=(1,0,3,6)、尖点(0,0,1,1)のJacobi/固定A/族の微分階数は65/65/19、小行列式はmod101で14/54/80と29/17/34。混合rankは8と6である。節点・尖点の勾配点も65/65で、QQ階数を確認した。全四点でpure射影の微分はrank10。Jの既知次元19と合わせ、全Poisson概型の滑らかさ・固定pureファイバーの滑らかさ9次元を得る。全特異ファイバーでの概型構造や全点の滑らかさをこの証明書だけで主張しない。

### 二次曲線と割線を持つ七つの成分

A_MPは `(ab−1)∂a∧∂b+(1−4cd)∂c∧∂d+(a∂a−b∂b)∧(c∂c−d∂d)+b∂a∧(2c²∂c+(2cd−1)∂d)` のG×C*軌道閉包で、A_PMは因子交換である。混合rank2、左右のaffine支持の導来直線がそれぞれ最小冪零／主冪零である。Jacobi微分68・軌道微分16、整数JD=0、非零小行列式mod101は1/69、交換点では92/79。全概型の一般点は滑らか16次元。両純粋三次が二次曲線＋割線でも、従来のC17やZ_CC17だけでは尽くされない。

A_MMはμ_p,z=(ab−1)∂ab+(cd+z)∂cd+h_x∧h_y+p∂a∧∂dのG×C*軌道閉包である（thm:product-minimal-minimal-component）。全パラメーターでJacobiが成り立ち、Pfaffianは(ab−1)(cd+z)−pbc。pz≠0は(a,b,c,d)→(a/p,pb,c/z,d)でμ_1,1に移る一つのG軌道であり、全族が同成分に属する。μ_1,1のJ68/D16から16次元成分性と一般滑らかさを認定し、一般mixed2・rank4・G軌道15となる。左右の導来直線がともに最小冪零でA_MP/A_PMと異なり、両pureが真の二次因子を持つのでL_CTやWとも異なる。F(a,b,c,d)=(d,−c,−b,a)による−F_*μ_1,1=μ_1,1から因子交換で不変。構成・相異性・交換の全証明はaffine_secant節、検算は同checker。

Q_srの全一次族は本文 eq:product-conic-log-family を参照。純粋成分は `A=2(1+tb)(b−a²), B=d(1+2cd+tc²)`、混合支持は左がsl2、右が二次元可換イデアルへスカラーとして作用する三次元可解代数で、混合rank3。Q_rsは因子交換。t=1でJacobi68・G×C*軌道16、小行列式43/75。t=0で両側の直線が接線になり、群軌道＋族微分は16、小行列式43/26、群とスカラーのみでは15。従って接線点も滑らか16次元で、tが横断方向を与える。全族JacobiとPfaffianは整数多項式恒等式。Qの一般退化因子の双次数はsrで(2,0),(0,1),(1,2)、rsでは交換する。

各対の二成分は内在的混合支持のLie型から区別する。G×C*の16次元軌道が各成分に開稠密なので、同じ成分なら二つの開軌道が交わる。四成分と既存16成分の分離には、一方pure零、三直線の積、mixedrank≤2という閉条件を使う。純粋曲線の型だけによる成分判定はできない。証明と恒等式の所在は thm:product-affine-secant-components、thm:product-conic-log-components。再現は `check_product_affine_secant_components.py` と `check_product_conic_log_components.py`。

B_x/B_yは本文 eq:product-borel-secant-family の一次族β_tから得る17次元成分。t≠0は全てG共役で、G×C*の開軌道を持つ。一般mixed4、両pureは二次曲線＋割線。左右の導来代数は三次元Heisenberg代数で、その中心による商上の固有値は(2,−1)と(−1,−1)。この重根の有無からswapを区別する。t1でJ67/Dorbit17、minor64/12、交換点は68/61。t0はmixed2、軌道16だが族方向を加えると17、minor30/8なので全概型の滑らかな境界。Pfaffianはr=b−tcで `(1+2cd)(ar−1)−cr²`、一般退化因子は(1,0)+(2,3)でswapは交換した双次数。共鳴r=0のC-log点は、明示一次族と因子交換を含む射影座標同値によってB_yへ帰属する。checkerは有理数演算だけでこの座標同値も再現する。

B_xの接続は、f=ab−1に対してdet1の有理行列N0を用い `Ω=N0⁻¹dN0` と書ける。原始化したN=fN0を同次化すると次数4、`detN=x0⁶(x1x2−x0²)³` となる。表示は本文の「四次の原始有理ゲージ」に集約した。原始性とゲージの定数左行列・有理scalarを除く一意性から、次数3以下には下げられない。これは既約三次の次数上界を可約pureへ移す方法の具体的な障害であり、非自明なモノドロミーだけが高次数の原因ではない。

### 二次行列式ブロックと通常交叉

主原稿 sec:product-block-connections に構成・証明を集約した。f=ab−1、二次正方行列L=[[a,1],[1,b]]に対し、アフィン接続はΩ=L⁻¹dL+rI dlog f。この非対数的な定数2+1ブロックの混合項を固定すると、第二純粋項はB=(r+1)cd+kに限られ、Jacobi条件は正確に(2r+1)k=0となる。k=0の族とr=−1/2の共鳴族、さらに因子交換からD_x/D_y/D_x^res/D_y^resを得る。全て16次元・一般rank4で、一般mixedは4/4/3/3。非共鳴のG軌道は14次元、共鳴非零点では15次元。主原稿 prop:product-block-degree-one の尽性は、線型2×2ゲージの行列式がconicであるという仮定付きであり、一般の2+1ブロックを尽くすものではない。

全族のPfaffianは−r(ac+d)(c+bd)+k(ab−1)。π_0,0は双一次ネット(x0y0,x1y1+x0y2,x0y1+x2y2)のGaussian像で、D_x∩P_netに属する。r=−1/2,k=0の共鳴交点とは異なる境界であり、π_0,0における全局所分解は未決である。

共鳴交点p=2π_−1/2,0では、J67、G×C*軌道15、二つの族方向を加えた階数17、交差二次障害をJに加えた階数68を厳密認証した。全局所環はC[[z1,…,z15,u,v]]/(uv)である。二つの実族が滑らかな17次元形式空間内の横断超曲面を与えるので残るidealは(uv)に含まれ、非零二次障害によりuvの単元倍を含むことが決定的である。接空間次元17だけから二枝を主張したのではない。証明はprop:product-block-node、整数証明書はcheck_product_block_connections.py。

### 三次元可解支持の四成分

h_x=a∂a−b∂b、e_y=c∂c+d∂dとすると、τ_x=(ab−1)∂ab−cd∂cd−h_x∧e_y+∂a∧∂d+∂b∧∂cからT_x、因子交換からT_yを得る。G×C*軌道閉包は滑らかな一般点を持つ16次元成分で、mixed3・rank4。左右の支持はともに二次元可換導来イデアルを持つ三次元可解代数で、商作用の固有値比が−1と1。両支持が共通完全旗を持つという閉条件が、主sl2および1⊕2型sl2を持つQ/D^resとの相違を与える。

T_xのPfaffianは−ad(bc+1)+cd+bc+1。aについて一次で二係数が互いに素なので既約で、反標準斉次化の因子双次数は(1,0),(0,1),(2,2)。純粋曲線はconic+secant／triangleでswapを区別する。証明はthm:product-translation-components、prop:product-translation-distinction、検算はcheck_product_translation_components.py。

さらに主原稿thm:product-weighted-solvable-componentsのυ_xと因子交換からU_x/U_yを得る。両支持は可解だが、その二次元可換導来イデアルへの商作用の重みは左が(−1,−2)、右が(1,−2)。Tの支持とはLie代数としても異なる。U_xのPfaffianは2c(bc−1)(2abd−b²c−2d)、既約因子の双次数は(0,1),(1,1),(2,1)である。Tには両側の純粋因子があるがU_xには(1,0)因子がなく、U_yには(0,1)因子がない。この閉因子条件でも成分を区別できる。全Jacobi・68/16証明書・支持の再現はcheck_product_weighted_solvable_components.py。

### 二次三角ゲージと三角形型の六成分

W_{j,x}（j=1,2）はf=ab−1、h_x=a∂a−b∂b、X_j=j a^{j−1}∂b、K_r=rc∂c+(r+1)d∂dを使ったη_{j,r}=f∂ab+jr cd∂cd−h_x∧K_r+X_j∧c∂dのG×C*掃引閉包である。因子交換と合わせて四つの16次元成分、一般mixed2・rank4・G軌道14次元となる（thm:product-quadratic-block-components）。r=2でJ68/D16、両側の導来直線は最小冪零。二次曲線側の支持の共役不変量tr_3(H²)/(tr_support ad H)²=2/j²がj=1,2を区別する。L_CTとの違いは同側の主冪零／最小冪零型であり、A_MP/A_PMとは純粋三次式の三直線条件で異なる。

V_x/V_yは17次元・一般mixed4・rank4の成分で、G×C*の稠密開軌道を持つ（thm:product-triangle-four-components）。ν_t=ν_0+t∂b∧c∂dで全Jacobi恒等式が成立し、t≠0は全てG共役。ν_1ではJ67/Dorbit17、ν_0では軌道とスカラー方向16・族方向を含めて17なので、ν_0も全概型の滑らかな境界である。一般純粋曲線はconic+secant／triangle。mixed≤4と片側純粋三次式が三直線の積という閉条件により、既存17成分およびswapを区別する。全式・証明は本文、再現は `check_product_quadratic_block_components.py`（SymPy使用）と `check_product_triangle_four_components.py`（標準Pythonのみ）。

### 二次曲線・直線型の複数平方固有値の全帰属

A=(ab−1)∂ab、projective monodromy [T]=[diag(1,λ,λ)]、λ²≠1を仮定する一般階数四構造は、Z_CT∪D_x∪W_1,x∪W_2,xで尽くされる（thm:product-scalar-block-exhaustive）。水平残余の被約性や初期ゲージの次数は仮定しない。定数1+2分解と不変三次式から水平残余はy0Q(y1,y2)、接続はM⁻¹dM+rI_2 dlog fとなる。

Qが相異なる二因子を持つときは各行を原始化する。正則なPfaffianと単純極条件から原始行列式Δは1またはC、行次数は(0,0),(1,1),(0,2)に限る。最後の二次三角表示では底への非依存条件がq p+r(bp_b−ap_a)=hfとなり、剪断後はp=a,b,a²,b²の四重みだけが残る。a,bの交換で二組を同定してW_1,x/W_2,xへ帰属する。Qが平方の場合は境界のSmith指数と水平係数の付値が±n_Dとなることを用い、三つの可能次数型を尽くす。二つは平方性または定数・ab係数の比較に反し、残る型ではMが定数、接続はrI_2 dlog f、B=q c²となる。B=q c(c+εd)への変形によりZ_CTへ帰属する。証明はprop:product-square-block-logarithmicと上記主定理。

接線型A=(b−a²)∂ab、同じ射影diag(1,λ,λ)、λ²≠1でも、平方・非平方の水平二次式を尽くし、Z_CT∪D_x∪W_1,xへ全帰属する（thm:product-tangent-scalar-block-exhaustive）。一次行列式M=[[b,a],[a,1]]の固定pure条件はQ=−r z2²、B=−(r+1)c²のみを与える。M_ε=[[b,a],[a,1+εb]]、Q_ε=r(εz1²−z2²)、B_ε=−(r+1)(c²−εd²)という普遍変形でD_xへ入る。二次三角型の作用素E=∂a+2a∂bは二次以下の多項式上で冪零であり、非平方Qではq−rEの可逆性から定数型に還元する。平方S=qc²/fの残る型はp=(q/r)a+νf+μ、B=0で、f_t=b+t²b²−a²とp_t=(q/r)(a+tb)による明示族がW_1,xへ帰属する。初期ゲージの次数や残余の被約性を追加仮定にしない。

非自明な二次元Jordanブロックも両source型で尽くした（thm:product-jordan-block-exhaustive、thm:product-tangent-jordan-block-exhaustive）。[T]=1⊕λJ2、λ²≠1のrank4は、f=ab−1またはb−a²、E_f=h_xまたは∂a+2a∂bとして

π=f∂ab+qc²∂cd−E_f∧(r(c∂c+d∂d)+κc∂d)、qκ≠0、exp(−4πir)≠1

だけであり、全てC-logでZ_CTに属する。原始水平平方の次数三型を分け、一次行の全大域条件と定数行の閉性を解く。接線型でも見かけ上残る上三角解は有理ゲージでスカラーmonodromyとなり、Jordan仮定から除かれる。B_ε=q(c²−εd²)、K_ε=r(c∂c+d∂d)+κ(c∂d+εd∂c)による変形と、必要ならsourceの割線化でSNCへ入る。

従って滑らかなCとLの和をpureに持つrank4では、割線・接線の双方で「T²に二つ以上の異なる固有値がある」全域が既知成分に属する（cor:product-conic-line-multiple-square-eigenvalues）。T²の三つの固有値群は定数対角型、1+2型は上の半単純/Jordan分類へ還元する。ブロック内の固有値が符号だけ異なる場合も、T自体の単純スペクトルからC-logとなる。非半単純な場合には、この条件を「T²が非スカラー」と置き換えない。ここで残る候補だった非半単純三型も、下の中心化環とFuchs共鳴の議論で全帰属した。未知分岐の射影型はIまたはdiag(1,1,−1)に限り、この二型は成分数を意味しない。全係数比較・普遍Poisson変形・W_1への座標同値は `check_product_quadratic_block_components.py` で再現する。

### 双一次零因子とモノポール

π=s_Qτ_N、s_Q=yQx≠0に対し、r=y adj(N)x、Jacobiの縮約はs_Q(s_Q dr−r ds_Q)、Pfaffianは−s_Q²r。従って固定Qの九次元切片のidealはadj(N) mod C Qの八二次式。rankN≤1は任意Q、rankN=2はQ∝adj(N)かつrankQ1、rankN3はN∝Q^-1。Qrank2ではrankN≤1のみ。thm:product-adjugate と `check_product_divisor.py`。

Q可逆で点ごとに一般階数四なら一つのスカラー線だけとなり、その退化因子は滑らかなincidenceの三重。対応するCasimir構造の混合rankは八。固定因子上で零となる構造の全記述と、因子へ任意の非零構造を延長する全問題は区別する。

モノポール初期点はFKMM1999 §1.2のSL2根座標から、monic p=z³+sz²+uz+vとq=az²+bz+cを使い、s=0かつqのスカラー作用でHamiltonian簡約して得る。四変数の行列と三つの可換方向はsec:product-monopole-component。初期点のPfaffianはRes(p,q)、射影化ではX0F_(2,3)で被約・非SNC。四次元線型Poisson族の群掃引Mは19次元で、一般混合rank8。初期点の既知構成と、この成分判定を区別する。

### モノポール成分の一般退化因子の制約

四次元線型族をM=tM_*+rM_0+kM_1+ℓM_2とし、det(M)の(3,3)斉次化をH(x,y)とする。tk≠0の開集合では、Hはxだけ、またはyだけに依存する非定数因子を持たない。従って初期点の純粋因子X0は成分の一般点に残らず、その閉因子条件でCasimir点をM19の閉包から排除することはできない。

実際、y0³,y1³,y2³の係数はそれぞれ

\[
-x_0(tx_0-\ell x_2)^2,\quad
-tx_2^2(tx_0-\ell x_2),\quad
tx_2(kx_1^2+rx_0x_1+tx_0^2).
\]

最初の二つの最大公約因子はtx0−ℓx2であり、tk≠0なら三つ目を割らない。x0³の係数は−t²y0³、x2³の係数は(ky2+ℓy1)(ky0²+ry0y1+ty1²)で、後者はy0で割れない。これで両方の純粋因子が排除される。五係数の恒等式を `check_product_divisor.py` が一般パラメーターで検証する。一般退化因子の絶対既約性や全特異型は未決である。

### 文献と新規性

局所格子の入力はCompoint–Corel, *Stable flags, trivializations and regular connections*, Pacific J. Math.263(2)(2013),283–352、DOI10.2140/pjm.2013.263.283。[出版社PDF](https://msp.org/pjm/2013/263-2/pjm-v263-n2-p.pdf)の§4.2、Proposition52・Lemma54（pp.332–333）を確認した。対数格子と留数安定旗の対応、半単純部分と冪零部分それぞれへの安定性は既知入力である。本稿は必要な冪単対数の延長を有限商上のJordan分解から直接証明し、CとLのmeridianがT,T⁻²であることからP²上の一定中心化環へ還元する。そのPoisson分類への適用と全帰属は別の論証であり、新規性の網羅的確認は未了である。

明示Weierstrass行列Mのu=0の場合は既知である。Ishitsuka, *An algorithm to obtain linear determinantal representations of smooth plane cubics over finite fields*, JSIAM Letters8(2016),69–72、DOI10.14495/jsiaml.8.69、[出版元PDF](https://www.jstage.jst.go.jp/article/jsiaml/8/0/8_69/_pdf)、Remark4（pp70–71）にGalinatの表示として掲載される。原式と巻頁・DOIを確認した。余核とηの符号は本稿の列ベクトル規約で直接決め、既知の行列式表示と今回の単純極接続・Jacobi恒等式・全帰属を区別する。

特異既約曲線の線型行列式分解には、Beauville, *Determinantal Hypersurfaces*, Michigan Math. J.48(2000),39–64、[著者PDF](https://math.univ-cotedazur.fr/u/beauvill/pubs/det.pdf)、Proposition1.11を用いる。この命題は一般ACM層に対するもので、特異曲線上の線束にも適用できる。非自明次数零線束のH⁰/H¹消滅と、曲線の場合のACM条件を確認した。Proposition3.1の滑らかさを外したと見なすのではない。

直接使う一次資料はPym2018 Proposition 5.14 / Example 5.7、Okumura2020 Theorem 1.2の仮定、FKMM1999 §1.2と2015訂正。Pym・Okumuraの原文と適用範囲は確認済みである。Pymのmonopole例の次元表記は使わず、上の簡約で四次元の式を直接導出する。Gotoの原論文の書誌はDOI 10.1090/conm/309/05342（2002、Contemporary Mathematics 309、69–84）で確認したが本文は未取得。

関連するcompatible rational brackets：Faybusovich–Gekhtman, Physics Letters A272(4) (2000),236–244, DOI 10.1016/S0375-9601(00)00445-X、arXiv:nlin/0006045, Proposition3.1。k=0はAtiyah–Hitchin括弧。weighted k>0が固定s=0の簡約へ降りることや、今回の追加三方向との同一性は未確認。

対角作用についてはDonin–Gurevich, *Quantum orbits of R-matrix type*, Lett.Math.Phys.35(1995),263–276、DOI10.1007/BF00761298、arXiv:hep-th/9411034v1の§1式(2)、§2 Proposition2を確認。対称余随伴軌道のKKSとr行列のpencilは既知構成。Gurevich–Panyushev, Duke Math.J.73(1994),249–255の [MPI/93-38原稿](https://archive.mpim-bonn.mpg.de/3605/1/preprint_1993_38.pdf) §2式(7)、§3 Theorem1/Proposition3の対称性判定を確認した。Gekhtman–Shapiro–Vainshtein, Moscow Math.J.12(2012),293–312、arXiv:1101.0015v2 Proposition3.1と§5.2は非零修正項を持つr行列とSL3のCremmer–Gervais式を記す。これらの分類を全XのPoisson概型分類に読み替えない。

関連候補はMatviichuk, *Elliptic log symplectic brackets on projective bundles*, Selecta Math.31, article20(2025), DOI10.1007/s00029-024-01014-5、arXiv:2310.05284。対象はP^(n−1)×polydiscで、ellipticは余次元二の葉のmoduliに関する条件。Hの純粋Bが滑らかな三次曲線を持つことだけで同論文と同定しない。またLPT2013の余次元一葉層定理を四次元のrank2へそのまま適用しない。

相対商の入力はBeauville, *Determinantal Hypersurfaces*, Michigan Math.J.48(2000),39–64、DOI10.1307/mmj/1030132707、arXiv:math/9910030v2。[著者版PDF](https://math.univ-cotedazur.fr/u/beauvill/pubs/det.pdf)の§§1.5–1.6（最小分解の一意性）、Proposition3.1（次数g−1で切断を持たない直線束と線型行列式表示）、Proposition3.3とRemark3.4（商とY0係数をIにする正規化）を確認した。Picard群による行列式表示の分類は既知。本稿のPoisson成分との同定と混合rank7/8の層別は別途の成果として記すが、文献上の新規性は未確認。

三次接続の行列表示にはBuchweitz–Pavlov, *Moore matrices and Ulrich bundles on an elliptic curve*, Enseign.Math.(2)70(2024),1–24、DOI10.4171/LEM/1018、arXiv:1511.05502を用いる。[出版社版PDF](https://ems.press/content/serial-article-files/47567)のTheorem A=1.3、Remark1.4(b)、Theorem2.3、§§2.4–2.7を一次資料で確認した。Moore行列の全determinantal表示の被覆、次数9の三倍写像、kernel/cokernelの群法則と−2tの座標式は既知入力である。Poisson族Jの全パラメーター恒等式・成分認定・被約既約純粋成分の尽性は本文の追加論証であり、これらの文献上の新規性は未確認である。

**鎖モジュライとの比較。** Hua–Polishchuk, *Bosonization of Feigin–Odesskii Poisson varieties*, [arXiv:2306.14719v1](https://arxiv.org/pdf/2306.14719)、§3.3、Lemma3.10・Corollary3.11（pp.14–16）を確認した。固定した線束の二矢印鎖 $s:L_0\to L_1$, $t:L_1\to L_2$ は、次数差が3,3なら二つの非零Homの射影化がP²×P²になる。しかし同論文の標準括弧はこの場合に零であり、Jではない。以下は原論文の式に対する本研究での直接計算である。$A_i=L_iL_{i-1}^{-1}$ とすると、cotangent/tangentの微分とPoisson chain mapは

\[
 d_C(\alpha,\beta)=(-s\alpha,s\alpha-t\beta,t\beta),\qquad
 d_T(c_0,c_1,c_2)=(s(c_0-c_1),t(c_1-c_2)),
\]
\[
 \phi^{-1}(\alpha,\beta)=(s\alpha,s\alpha,t\beta),\qquad
 \phi^0(b_0,b_1,b_2)=(0,tb_1).
\]

大域的な写像 $h(b_0,b_1,b_2)=(b_1+b_2,b_1+b_2,b_2)$ は $h d_C=\phi^{-1}$、$d_T h=\phi^0$ を満たす。従ってchain mapは零ホモトピックで、古典的な双ベクトルは零である。この確認は式の代入と独立読解によるもので、計算コードや形式証明器の検証ではない。Corollary3.11の隣接矢印への写像の標的は積Poisson構造である。シフトした対象や高階数束による別の実現は、この排除には含まれない。

同著者の *Shifted Poisson structures and moduli spaces of complexes*, [arXiv:1706.09965v3](https://arxiv.org/pdf/1706.09965)、§4 Theorem4.7と§5 Theorems5.1/5.2も確認した。前者はKronecker複体を通した非可換平面上のsheaf、後者は $\mathbb P\operatorname{Ext}^1(\xi,\mathcal O)$ とFeigin–Odesskii括弧を扱う。これらとJの同定には、具体的なモジュライ問題・安定条件・P²×P²との同型と混合括弧の照合が必要であり、未実施である。刊行版の書誌情報はここでは補わず、確認したarXiv版を `references.bib` に明記する。

CPV2009：Cukierman–Pereira–Vainsencher, Stability of foliations induced by rational maps, Ann. Fac. Sci. Toulouse (6)18(4)(2009),685–715, DOI 10.5802/afst.1221, arXiv:0709.4072。[出版版](https://www.numdam.org/item/10.5802/afst.1221.pdf) のTheorem1.2・§1.5はP^r上で1≤q≤r−2の有理写像由来葉層の成分性を扱い、§§4–5はパラメーター化とGrassmann多様体からの射影を扱う。本稿の積上のΓ同型・全Poisson概型での19次元成分性は直接の適用ではない。構成一般の既知性と今回の厳密成分認定を区別する。

関連する一般非被約moduli：da Costa–Lizarbe–Pereira, Bulletin des Sciences Mathématiques174(2022),103092、DOI 10.1016/j.bulsci.2021.103092、arXiv:2102.10608v2, Introduction§1.3 Tables3–4。Pnの次数三・余次元一葉層の成分についてで、今回のP²×P²のPoisson概型へ直接適用しない。四十六成分・二重構造・全ファイバー・切片・構造定理・三次障害の文献上の新規性は未確認。

### 可約・非被約・零の純粋成分を持つ階数四への着手

全rank2と被約既約純粋曲線上の帰属が確定したので、未知成分の探索は一般rank4・非SNCで、両pureがそれぞれ可約・非被約・零である分岐に限る。A=0の場合、R=ΣX_i⊗M_iを自明rank3束上のco-Higgs場Φと見ると、Jacobiの双次数(2,1)は[Φ,Φ]=0である。残る(1,2)成分は[R,B]+[R,R]_(1,2)/2=0。これはJacobi式を型別に分けた必要十分な再記述であり、co-Higgs場を分類できたという主張ではない。Rを固定すると後者はBの十係数に関する線型条件なので、積分可能なRの型ごとに解く入口となる。A=0で一般rank4ならRは点ごとにrank2である。

この方法の先行文献候補はRayan, Constructing co-Higgs bundles on CP², arXiv:1309.7014（原著abstract確認）。同論文の中心はSchwarzenbergerのrank2束であり、本研究の自明rank3束に直接の分類定理を与えるとは確認していない。rank2 co-Higgsから射影束Poissonを作る一般構成と、今回のrank3・追加純粋Bの適合条件を区別する。次は特異Bの型ごとに全解とHの境界を比較し、A=B=0のM・Kなどとの接続を詰める。

二次曲線＋直線でCに沿って対数的な全rank4分岐は、割線型・接線型の両方で尽くした。割線型は五つの行列標準形と成分への帰属を用いる。帰属先は第一因子の向きでS/Z_CC/Z_CT/L_CT/C/A_PM/B_y/Q_sr（thm:product-secant-conic-log-normalforms、prop:product-secant-conic-log-known-membership）。割線sourceは非対数型も全て帰属済み。接線sourceで残る未知型は射影TがIで、滑らかな二次曲線＋接線の水平残余の非定数Qだけである（cor:product-conic-line-refined-remainder）。二次曲線に沿う対数性を課すとΩは三つの大域形式と定数行列M,N,Pで書け、平坦性は `[M,N]=−N/2,[M,P]=−P/2,[N,P]=0` となる。接線型で残る純粋Bの条件は `D_M B=β(M,N), D_N B=−2β(M,P), D_P B=β(N,P)`。独立なN,Pが共通核型なら唯一BからQの接線点が得られ、共通像型ではB=0となる。これはrank2に限定しない有限行列系である。接線型ではP=0ならB=2β(M,N)+K、D_MK=D_NK=0であり、minimal Nの半単純共鳴はr=0,1/4,1/3に限る。f_t=(1+tb)(b−a²)、R_t=−(E+tF)⊗M−H⊗N+F⊗Pを使い、t=−s²、P=sN、B_s=2β(M,N)+K+2sB_secとすれば全て割線へ持ち上がる。upper Jordanのr=1/3,M=M_r+vE02は、p=(3r−1)q/v,t=−p²とした明示族でL_CTへ入る。行列が非半単純な例外を単に半単純化して落とさないことが重要である。完全な証明はthm:product-tangent-conic-log-exhaustive。

接線型では `z=b−a²` により補集合がA¹×G_mとなる。一般の単純極flat Ωは `Ω=G⁻¹dG+G⁻¹RG dz/z`、`G∈GL3(C[a,z,z⁻¹])`、`detG=c z^(−trR)` と書ける。Rの跡は整数だが零とは限らない。Fuchs型横断方程式の有限増大と有理型Hartogsでゲージを有理化する。T=exp(−2πiR)に対し、二次曲線のmeridianはT、直線はT⁻²。異なるモノドロミー固有値群への射影はFuchs接続の元の正則格子へ延長するので、T²の各固有値群は大域定数ブロックとなる。T²が単純スペクトルならΩ=P dlogzでmixedrank≤1、残る条件はL_vP B=0。定数2+1分解がなければ射影Tは I、diag(1,1,−1)、J2(1)⊕1、J3(1)、J2(1)⊕(−1)の五型である。この還元の証明は product_tangent_conic_monodromy.tex。後三型の全帰属は下の中心化環・Fuchs解析により完了した。

水平残余三次C0が滑らかならΩ=0である（prop:product-conic-line-smooth-residual-exclusion）。非自明射影monodromyはC0のPoisson安定化群E[3]から位数3・単純squareとなり、mixed≤1と安定化Lie代数零により除かれる。自明の場合は境界一般点でN=G(s)diag(1,t^p,t^q)H、S=C0(Ny)/detNの単純極から(p,q)=(0,1),(1,1),(1,2),(1,3)のみ。極係数の一致が001と013を排除し、011/012では境界P1からC0への非定数写像を強制するので不可能となる。Hを除いた後はBがsourceに依存してよいが正則であることだけを用いる。

非自明Jordan型の水平三次式は、J2⊕1でF3(y1,y2)、J3でy2[c(2y0y2−y1²)+d y2²]、J2⊕(−1)でy2(c y1²+d y2²)。射影order2型はy2(Q(y0,y1)+c y2²)。SL3持上げのscalar三乗を含めた不変式であり、曲線の射影不変性だけではない。J2⊕1では三つの線型因子が個別に保存され、Pfaffianの大域因子はsourceのL^αC^βと(d_i,1)三つで、Σd_i+α+2β=3。J3では(d,1),(e,2)とsource因子でd+e+α+2β=3。二次因子は線型因子に接する。この有限次数表と被約三直線のpencil排除は有効な補助知識として保持する。非半単純三型の全帰属は、因子別の全行列表示を経ずに以下の一定中心化環とFuchs共鳴から証明した。有限射影モノドロミーでは因子次数と境界格子を引き続き用いる。

二次曲線＋直線の未知分岐は、接線source・自明モノドロミー・接線付き水平二次曲線の非定数Qに限る。初期ゲージの次数を仮定せずに得た十六個の必要入力が次の対象であり、各入力の全実現・全解・全帰属は未完。これは未知成分数の主張ではない。原始次数四のB_xを含むため、被約既約pureの基本群・単一因子detN・次数三以下の上界を他の水平残余へ流用しない。既知成分のpure型・混合rank・退化因子次数と実際の座標同定により帰属を区別する。

### 有限モノドロミーと水平曲線型の還元

自明型で相異なる共点三線の水平残余は全帰属済み（thm:product-trivial-concurrent-exhaustive）。既存の原始因子次数還元と全十六代表の計算は、非自明J2を最後の除外以外では使わない。二定数線の接線族u=0はW_1,x∩W_2,x、最後の012点χは `D=[[x0,0,0],[-x2,x2,−x1],[0,−x1,x0]]`、detD=L C、N=adjDによりH_xへ入る。u≠0のtacnode局所環はu=0へ流用しない。

三角形残余で各線が個別に保存されるなら、原始三行R_hの行列式はΔ=C^kL^l、k,l∈{0,1}、Σd_i=2k+l≤3。接続はΩ=(R⁻¹dR+R⁻¹diag(r_i)R dlog f)_0、水平残余はκ∏(R_i y)/detR。固定Rに対する大域性と第二pureの条件はr_iの二差とκにアフィン線型である（lem:product-triangle-primitive-frame、prop:product-triangle-frame-linear-system）。C上の左核は正確に二つの等しい留数に支えられ、対応する二行の外積はCで割れる。L側の留数はdiag(−d_i−2r_i)。これで次数111を排除し、自明型のΔ=CLを次数012へ絞る。この場合r=(1,0,0)に規格化でき、N_hの三行をCR_1,LR_2,R_3としてD=adj(N_h)/(CL)が線型、N_h=adjDとなる。第二pureの残余核も零なのでH_xに入る（prop:product-triangle-CL-reduction）。Δ=Cの型は定数ブロック分類へ入り、接線型の非対数三角形はない。共点型と合わせ、自明型の全被約三直線はS∪H_x∪Z_CT∪D_x∪W_1,x∪W_2,xへ帰属する。原始行の次数上界であり、任意の展開ゲージの次数≤3ではない。

位数二の水平三次式はy2(Q2(y0,y1)+c y2²)。滑らかな二次曲線＋割線、三角形、二線が交換される共点三線、二重線＋別線、三重線だけが可能で、滑らかな二次曲線＋接線は現れない（lem:product-order-two-residual-types）。三角形ではP=R⁻¹E22Rの分母ΔのC因子が正則延長で消去されるのでPは一次以下。階数一行列の線型空間の性質から一定像／一定核の二形になる。一定像型の全式はα1切片へ帰属する。一定核型では水平中心hが一次以下で、target拡大による極限で既知D/Wの線型接続へ帰着する。全一次中心の係数比較は、Dではr=−1、W2では定数中心のみ、W1ではr=−1/2または−3/2を与える。位数二からr=−1を除き、−1/2はα1切片、−3/2がYとなる。従って位数二の水平三角形は全帰属済みで、接線sourceでは全てC-log（thm:product-order-two-triangle-exhaustive）。

位数二で滑らかな二次曲線＋割線の水平残余について、一般の次数六以下の射影（prop:product-order-two-bounded-projector）をC非対数の条件で強めた。局所指数は(0,1,r)、r∈1/2+Z。極照合とdetQの次数からr=1/2だけとなり、ord_Cδ=2、ord_CdetQ=3を得る。Φ=L^αC^βℓqの可能次数は(d,e,α,β)=(0,2,1,0),(0,3,0,0),(1,2,0,0)。Pは二次以下、(ℓ/L^d)^3が水平である（prop:product-order-two-sharp-degrees）。d=0では発散零のアフィン接続へ還元し、最高二次部のD/W1/W2と全十六平行移動変数を解いてD_x^res∪B_y∪Cへ全帰属する。接線sourceはこのd=0非対数型を持たない。

(d,e)=(1,2)ではP=vℓ、ℓ,vは一次以下、ℓv=1。Ω=(Vda−Udb)/fに対してℓV=fℓ_a、ℓU=−fℓ_b、Vv=−fv_a、Uv=fv_bである（cor:product-order-two-linear-pair）。ℓの三係数が独立ならℓ=(1,a,b)、v=(1+ra+sb,−r+tb,−s−ta)^tと書け、全係数消去により割線型はC、接線型は存在しない（thm:product-order-two-fullrank-line）。係数rank2ではℓ_hv_h=L²により基点がL上にあり、ℓ=(1,h,0)、v=(1−ρh,ρ,σ0+σ1a+σ2b)^tとなる。割線ではh=a,a−b、接線ではh=a,bの四入力。割線h=aは六代表へ還元し、唯一の残余族はC-log、h=a−bは非零ρと全zを保持して全解を排除した。接線は十一代表へ還元し、残る三つのPoisson族のPfaffianはline×rank2二次式、line×平方、零のいずれかで、滑らかな二次因子はない。全64混合係数・全10純粋係数のイデアル等号で特殊値も含めて尽くした。従ってこの滑らかな水平残余型は全帰属済みで、割線非対数型はD_x^res/B_y/C、接線は全てC-log。再現は二つの `check_product_order_two_pencil_*.py`。水平立方のL三次極を無視して自由な大域変形項として加える議論は使わない。

位数二の共点三線と二重線はC0=z2(z0²+c z2²)として同時に扱う。C非対数の一般点では正則2+1分解と二次元の次数付き格子から指数(0,1,r)、r∈1/2+Z、非零極kE10を得る。二次元ゲージの第一列u=(u0,u1)に対してu0²/detG=−a0rk、det(u,u')=k detG。従って有理関数w=u1/u0がdw=ω_A/rを満たす。展開行列を二つの有理行とsqrt(f)倍の有理行に取れるため、wは局所解析関数だけでなくCの関数体上にある。割線ではω_A=−ds/sの非零留数と矛盾し、共点三線・二重線ともC-log。三重線では非対数極−rk y0²y2とS=g y2³の極係数が一致しないので両sourceでC-log。これらと滑らかな残余・三角形の分類を合わせ、割線sourceの位数二を全て尽くした（thm:product-order-two-secant-exhaustive）。

接線sourceの共点三線・二重線ではw=−a/r+w0なので旗写像は次数一。定数射影の二重線はZ_CT/D_x/W1xへ入り、定数射影の共点三線はD_x^res/B_yへ入る。共点三線ではさらに原始多項式行ℓ,mと二次式q=m²+κf^(2r)ℓ²を導き、Pfaffian次数から全非定数射影を尽くした。C非対数型の全帰属先はD_x^res∪B_y∪Cで、単純固有値射影はアフィン次数二以下となる（thm:product-order-two-tangent-concurrent-exhaustive）。全64混合係数の行対消去と全16係数のアフィン拡張を用い、射影の次数を仮定していない。具体例P=(1−a,1,b)^t(1,a,0)のπ*=(X,Y)_*Π_C(0,1)/2という同定も有効で、X:(a,b)↦(a+b,2b)、Y:(c,d)↦(−1/c,−2(d+c+1)/c)。証明は product_order_two_moving_rankone.tex、既存の座標同定と定数射影の証明は product_order_two_concurrent.tex、product_order_two_nonreduced.tex。

位数二の接線sourceで二重線＋別線を持つ場合、Φ=λℓm²の原始行次数は(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)に限られる（prop:product-order-two-double-line-finite-input）。このうちm定数の四次数型は全帰属した（thm:product-order-two-double-constant-row-exhaustive）。m=y0とすると接続はアフィン場となり、その線型部分はC-logである。全半整数rを保持した平行移動方程式により、非定数射影が残る値はr=−1/2,1/2,3/2の三つだけとなる。全16平行移動係数と第二pureの全低次係数を解くと三正常族を得て、射影は一次以下になる。r=−1/2族はU_x、r=3/2族はY_xへ、全六係数の同定を伴う明示Poisson変形で入る。r=1/2族も割線sourceへの実際のPoisson変形と既証の位数二／符号付きJordan型の尽性により既知成分の和へ属するが、その単独の成分名はまだ同定していない。定数射影の既証帰属と合わせ、m定数を尽くす。証明は product_order_two_double_moving.tex、再現は `check_product_order_two_double_moving.py`。

単純因子ℓが定数の場合も全帰属した（thm:product-order-two-constant-simple-row）。ℓ=y0とすると全接続はアフィンとなり、C上で正則な中心を除いた線型接続は非対数性を保つ。最高target次数の平方残余からD/Wの二つの線型ブロックへ還元する。全16平行移動係数の行列に対する十四次小行列式を指数s=−rの多項式として計算し、独立な二つの定数中心解と合わせ、非定数中心が残る値をs=−1/2,−3/2へ制限した。Dの余分な候補s=1/2も階数十四で除かれる。全四例外のJacobi idealを解くと、Dの二族はD_xとX、Wの二族はB_yとY_xへ入る。定数射影の既証W_1,xも合わせ、全帰属先はD_x∪W_1,x∪B_y∪Y_x∪Xとなる。証明・全半整数の有限化・全16係数のイデアル等号は product_order_two_linear_double.tex と `check_product_order_two_linear_double.py` に置く。

両原始行が一次の場合も全てCへ帰属した（thm:product-order-two-both-linear-exhaustive）。非対数極係数Q=(V−2aU)|CはQ=−(λ/r)(ℓ_C^t×m_C^t)m_Cとなる。P=vℓ、ℓv=1からℓのアフィン基点はなく、三標準行(1,a,b),(1,a,0),(1,b,0)で尽くせる。deg_aQ≤4と全64混合係数の消去で、rank2二型とrank3のm_b=0を排除する。残るm=(T+u,Ta+v,Tb+wa+z)、T≠0について、Trを可逆とした全整合イデアルは(u,2v−w,w²−2,2r−1,Tz−1)。従って半整数全体からr=1/2の一軌道だけとなる。代表のPfaffianは−(1+ac+bd)(1+(a+1)c+(b+2a+2)d)²/4で、Π(1,−1)の具体的な射影変換と全六係数で同定する。全係数消去は有理定数pivotのみを用い、m_b=0を別に保持するので特殊値を落としていない。本文は product_order_two_both_linear.tex、再現は `check_product_order_two_both_linear.py`。割線sourceの既証結果と合わせ、二次曲線＋直線の未知点の射影モノドロミーは自明に限られる（cor:product-order-two-tangent-exhaustive、cor:product-conic-line-finite-monodromy-reduction）。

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

接線sourceではこの水平残余を持つ全構造がC-logであり、全正常形は f∂ab−nH_f∧(c∂c−d∂d)+(κ+λcd)∂cd、f=b−a²、n∈Z、κλ≠0となる。全てZ_CCへ属する（thm:product-trivial-tangent-source-secant-conic）。滑らかな二次成分・直線成分・二節点の方向直線の一形式が全て±dlog型なのに対し、sourceの形式は−dsである。滑らかな直線像の無界Smith(0,1,q)も含む全局所旗でこの障害を適用している。割線sourceの指数零k3も上記の全分類で処理した。接線sourceの水平二次曲線＋接線は別の未解決型である。

### 自明二重線の全帰属と整数共鳴

水平三次式をF=z2 z0²とし、一般境界点で有理枠をG diag(1,t^p,t^q)、0≤p≤qに取る。非対数極は β=p k20 y0²y1+p k21 y0y1²−q k10 y0²y2。p=0ではβ=0とSの正則性がGの最初の二列を固定成分の平面に入れ、その微分から非対数性が消える。p≥1ならβ≠0なのでΦはC因子を持たない。(p,q)=(1,2)で二つの鎖係数が非零だと二次因子が階数三となり、二重線型に反する。残る三型は(1,1)、(1,q)のk10、(p,p+1)のk21であり、それぞれr=1,q,−pと有理完全微分dw=ω_A/rを与える。従ってr=0は存在しない。これはモノドロミーの固有射影を用いない証明である。

割線sourceのω_A=−da/aは非零留数を持つため、非対数型は不存在。対数型は Ω=diag(n/3,n/3,−2n/3)dlogf、B=κd、n∈Z、κ≠0で尽くされ、第二pureをd(κ+εc)へ変形して全Z_CTへ入る。本文は product_trivial_double_residue.tex。

接線sourceの非対数型ではΦ=λℓm²、degℓ+2degm≤3であり、ℓ,mはCの一般点でも独立である。行スカラーはℓで(2r−1)/3、mで−(1+r)/3、r∈Z\{0}。次数組は(0,0),(1,0),(2,0),(3,0),(0,1),(1,1)だけとなる。任意整数を有限範囲へ切らず、全係数式で扱う。

m定数では、線型接続Γの非対数型は最高target次数S2=0から留数(0,1)を要求する。自明モノドロミーの有理アフィン枠の平行移動もCで正則となり、full Smith(0,0,1)の固定平面の議論で矛盾する。従ってΓは整数固有値の対角dlog接続となる。全平行移動で残る固有値は1だけであり、零固有値の対数平行移動は自明モノドロミーが排除する。両固有値1も水平三次式の正則性から一方向の平行移動を消せる。

その全非対数正常形は、u=(-rc,−d)、v=(-2rac,−2ad+w)、B=h、r∈Z\{0},w≠0,(r+1)h=0であり、Φ=hf+rwc。h=0族は実際の割線変形と全六係数同定からW_1,xへ入る。r=−1ではhを自由に保った別のPoisson変形により全A_MMへ入る。原始行のsource次数はh=0で(0,0)、h≠0で(2,0)となり、(1,0),(3,0)は非対数型には現れない。証明は product_trivial_double_constant_repeated.tex。

ℓ定数、m一次は、各source八代表を全64混合係数で解く。割線型は不整合または半整数値を強制して排除され、接線型はm=(0,1,a)、Φ=−r(c+ad)²、B=(1−r)d²の全整数r≠0族だけとなる。既知の接線行列式族とtarget交換で全六係数が一致し、全D_xに属する。証明は product_trivial_double_constant_simple.tex。

両一次行では、Q=(V−2aU)|C=−(λ/r)(ℓ_C^t×m_C^t)m_Cを使う。r=1では二固有値が重なるが、重複行の固有値は単純なのでこの恒等式は非半単純留数も含めて有効である。単純行の全四代表は(1,a,b),(1,a,0),(1,b,0),(a,b,0)。最後のC上の基点を持つ型を、位数二の正則射影からの非消滅と取り違えて落としてはいけない。最初の三型はrを記号に保った旧全係数式で排除し、最後の型はm_bが零/非零の全二分岐を単位イデアルとして排除する。全て不存在である。証明は product_trivial_double_both_linear.tex。

従って自明二重線は両sourceで全帰属済み（thm:product-trivial-double-exhaustive）。初期ゲージの次数上界、スペクトル射影、一般の非整数値への特殊化を用いず、C上の基点と全整数共鳴を保持した。

### 接線付き水平二次曲線の残る有限入力

第一pureも水平残余も滑らかな二次曲線＋接線、自明モノドロミーの場合だけを考える。C-logなら半単純留数は接線三次式の冪零安定化代数と両立せず、分離型Sとなる。非対数型ではΦ=κL^αℓq、q=y^tQy、detQ=cC^uL^(3e−2u)、d+e+α=3、ℓ adj(Q)ℓ^t=0である。p=0を固定平面の議論で除くとΦに垂直C因子はない。局所型からu∈{0,1,3,4}となり、次数三以下へ還元される。

水平式は dℓ=ℓΩ−(u/3−1)ℓ dlogf、dQ=Ω^tQ+QΩ+(u/3)Q dlogf。後者の跡とdetQの付値が係数を強制するため、未制限の自由整数を追加する必要はない。固定したℓ,Qについて全64混合係数の線型系を解き、その後に全平坦性、接線条件、第二pureの底独立性を課す。

e=0は全帰属済みである。B=q b≠0なら因子交換後のC-log分類を使える。B=0は割線付き水平二次曲線の場合と異なり、実際に存在する。直交支持の二次元Borelとsourceの可換支持から唯一正常形π0=f∂ab−E_x∧H_y+∂b∧E_yを得る。E_x=∂a+2a∂b、H_y=c∂c+2d∂d、E_y=∂c+c∂dである。実際のPoisson族π_t=(1+ta)f∂ab+2tc(2d−c²)∂cd−(E_x+tH_x)∧H_y+∂b∧E_yにより、t≠0で因子交換後のC-log型へ入り、閉性でπ0も既知成分に帰属する。

残る必要入力は次の十六組である。表は各組の全存在や成分数を主張しない。

| u | e | d |
|---:|---:|---|
| 0,1 | 1 | 0,1,2 |
| 0,1 | 2 | 0,1 |
| 0,1 | 3 | 0 |
| 3 | 2 | 0,1 |
| 3 | 3 | 0 |
| 4 | 3 | 0 |

証明と全係数の入力は product_trivial_tangent_residual.tex。まずe=1,u=0の定数行列式pencilとe=1,u=1のdetQ=cfから進む。全解・全帰属は未完である。

#### 一次二次形式の二つの具体例

u=0,e=1の中に、原始行の次数がd=1,2となる実例がある。第一例の全式、V_xへの実際のPoisson変形と滑らか性は product_trivial_tangent_residual.tex に収める。Φ=−(1+ac)(c²+2d+2acd)、第二pureはB=−c²dで、全Jacobi微分の有理数上の階数は67、接空間次元は17である。既知の17次元成分V_xへの帰属と合わせ、全概型の滑らかな点で通過成分はV_xだけとなる。G軌道は15次元、スカラー方向もこの軌道接空間に入り、mixed rankは4である。この点からV_xの稠密軌道へ至る明示変形がある。

第二例は帰属未確認であり、hを任意の複素数として次の行列で与えられる。f=b−a²、y=(1,c,d)^tとし、跡零行列U,Vから誘導される射影ベクトル場をu_y,v_yと書けば、π=f∂ab+∂a∧u_y+∂b∧v_y+B∂cdである。

\[
U=\begin{pmatrix}
1&-a-h&-4a^2-ah-2b\\
0&0&2a+h\\
0&0&-1
\end{pmatrix},\qquad
V=\begin{pmatrix}
a-h&-ah+b+h^2/2&-4ab+ah^2/2+4bh\\
-1&-a&4b-h^2/2\\
0&1&h
\end{pmatrix},
\]
\[
B=-d(c^2+3hcd+h^2d^2-2d),\quad
Q=\begin{pmatrix}0&0&1\\0&1&a\\1&a&-4b\end{pmatrix},\quad
\ell=(1,-a-h,-2a^2-2ah-2b-h^2/2).
\]

detQ=−1、ℓ adj(Q)ℓ^t=0、Φ=(ℓy)(y^tQy)が恒等的に成り立つ。有理水平枠も明示できる。K=E10−E21とし、

\[
T=\begin{pmatrix}
1&-a-h&-2a^2-2ah-2b-h^2/2\\
0&1&2a+h\\
0&0&1
\end{pmatrix},\qquad
R=\exp(-aK)\operatorname{diag}(1,f,f^2)T .
\]

detR=f³、RΩ−dR=−R dlogfであり、固定残余はF=z0(2z0z2+z1²)。従って射影モノドロミーは自明で、接線付き水平二次曲線を持つ。全パラメータhで大域性、全Jacobi、非対数性、Pfaffianと枠の恒等式を検算した。

第二例h=0では、全84変数のJacobi微分は有理数上で階数65、接空間は19次元、G軌道とG×C*軌道はともに16次元、mixed rankは6。h微分をG軌道微分へ加えても階数16である。これだけでJへの帰属や滑らか性は結論しない。16次元のG軌道を含むため、15次元成分Xには属さない。

再現は `check_product_trivial_tangent_residual.py` の通常実行と `--tangent-spaces`。後者は全Jacobi微分と実際の群軌道微分の有理数上の厳密階数を計算し、mod101の非零小行列式も再生成する。第一例のJacobi/G/G×C*の小行列式は48/93/16、第二例h=0は42/44/13、Gにh微分を加えたものは52。有限体の階数だけから有理数上の上界を推測しない。

五つの一次Q候補Q(0,a),Q(0,b),Q(a,νb),Q(b,0),Q(b,a)、ただしQ(s,t)=[[0,0,1],[0,1,s],[1,s,t]]、は次の全正常化の着手点になる。この候補列の被覆を接線sourceの許された定数座標変換で証明することは未完であり、二例がu=0,e=1の全解とは主張しない。また、第二pureの二重線と水平残余の二重線は異なる条件であり、因子交換だけで自明二重線残余の尽性定理を適用してはいけない。

### 特異既約な水平残余の留数型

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

### 冪単対数の定数化と全非半単純モノドロミー

Fuchs接続の冪単モノドロミーの対数は、留数の整数共鳴を許しても元の正則格子へ延長する（lem:product-horizontal-nilpotent-extension）。定数留数Rの枠で格子Λをt∂t+Rに安定とし、有限商t^(−m)Oⁿ/t^mOⁿへ移す。作用素の冪零部分は各次数で同じR_nであり、元の作用素の多項式なのでΛもR_nに安定となる。CとLのmeridianがT,T⁻²であることから、水平log(T_u)はP²上の正則自己準同型となり一定である（prop:product-conic-line-constant-nilpotent）。この一定行列をNとすると[Ω,N]=0。これは単純極の接続全体を対数的と仮定せず、横断方向のFuchs性だけを使う。

J3ではsl3中心化環は〈N,N²〉で可換である。Ω=Nα+N²βの平坦性からα,βは閉じ、C+Lを極に持つ大域閉一形式はdlog fの定数倍に限られる。従ってΩ=M dlog f、Mは主冪零となる。M=E01+E12に規格化するとB=γy2(2y0y2−y1²)+δy2³、(γ,δ)≠(0,0)。Mt=[[0,1,0],[t,0,1],[0,t,0]]、ℓt=y2−ty0、Qt=2y0y2−y1²による不変対の変形と、接線sourceのfε=b+εb²−a²への変形により全てZ_CCへ入る。三重水平線も含む（thm:product-regular-unipotent-exhaustive）。再現は `python computations/check_product_regular_unipotent.py`。

J2⊕1ではN=E01、H=diag(1/3,1/3,−2/3)、P=E02、Q=E21として中心化環が〈H,N,P,Q〉となる。捩れ閉一形式dθ+λω∧θ=0の大域解は、λ=1,−1/2だけで一次元より大きくなる（lem:product-global-twisted-oneforms）。対角モノドロミーが単一固有値であることからH係数rは整数なので、非対数候補はr=±1だけである。定数共役後、正の型はΩ=(H+uN)ω+P dg/f、負の型はΩ=(−H+uN)ω+Q dg/f、deg g≤2,u≠0となる。G=I+(g/f)PまたはI+(g/f)Qでモノドロミーも直接確認する（prop:product-rankone-centralizer-reduction）。

正の共鳴ではB=A0y1²y2+B0y1y2²とB0f+{f,g}=κが全条件である。割線型ではκ=B0=0でC-logとなる。接線型の非対数部分はg=−κa（κ≠0）、B=A0y1²y2で、A0≠0のτ族に加え、A0=0の二重水平線もW_1,x∩W_2,xへ帰属する。A0=0でもS=κy1y2²/f≠0なので階数四である（prop:product-rankone-positive-resonance）。

負の共鳴の全条件はB=νy1²y2+h y1³、u{f,g}−νg+hf=κである。割線型ではH_fの非零重み±1,±2を使い、C-log以外はg=a^j、ν=−uj、j=1,2に規格化する。K_t=(tc−uc²)∂c+((t+1)d−ucd)∂dを使う全Poisson族と(c',d')=(c/(t−uc),d/(t−uc))によってW_j,xへ入る。接線型では二次以下の多項式上でH_fが冪零なので、非対数はν=h=0、g=σa、B=0だけである。f_t=b+t²b²−a²、p_t=1+2t(a+tb)、g_{j,t}=σ(p_t^j−1)/(2jt)という二つの多項式変形が、j=1,2それぞれのW成分へ持ち上げる。従ってこの三重水平線の族もW_1,x∩W_2,xへ属する（prop:product-rankone-negative-resonance）。全J2⊕1はC-logまたはW1/W2で尽くされ、接線型の非対数部分は全て両成分の交わりにある（cor:product-unipotent-J2-exhaustive）。再現は `python computations/check_product_nilpotent_centralizer.py`。

符号付きJ2⊕(−1)は局所的な二固有値群の正則分解を用いる。階数二接続Ω=(Pdt+Qds)/tが非対数的なら[P0,Q0]=Q0からP0の二固有値差は1となる。平坦性の次の係数の対角成分は、横断Fuchs方程式の唯一の共鳴項(P1)21を零にする。従って横断モノドロミーはスカラーとなり、非自明Jordanに矛盾する（lem:product-ranktwo-connection-nonlog）。この二固有値Jordan型はC-logとなり、全正常形でモノドロミーがexp(−2πiM)に等しいことを正則ゲージで確認すると、帰属先はZ_CT∪L_CTに絞られる（thm:product-signed-jordan-exhaustive）。再現は `python computations/check_product_signed_monodromy.py`。これは位数二の半単純型の尽性を含まない。

### 共点三直線の冪単残余と非対数標準形

projective monodromy J2(1)⊕1、水平残余が相異なる三直線という仮定の下で、Pfaffianの原始水平因子の双次数を(d_i,1)とするとΣd_i+α+2β=3である。三つのPoisson切断s1,s2,s1+s2とH0(T_X⊗L⁻¹)=0から比s1/s2がCasimirとなるpencil補題により、(1,1,1)と(0,1,1)を排除した。後者でLをPoissonと使うのは、Lが実際のPfaffian因子であるためであり、純粋成分の因子だからではない。

二本が定数なら、三本とも定数のC-log型か、接線型f=b−a²でΩ=(D+uE01)dlog f−κE02 da/f、D=diag(1/3,1/3,−2/3)、B=A0 y1²y2、A0κ≠0の非対数族に限る。Pfaffianはcd(A0 f c+κd)、水平因子次数は(0,0,2)。有理ゲージG=I−κaE02/fによりprojective monodromyはu≠0でJ2(1)⊕1、u=0で自明となる。全非零パラメーターはG×C*の一軌道であり、u=A0=κ=1の代表τに規格化できる（cor:product-unipotent-single-orbit）。全族がW_1,x∩W_2,xに含まれ、τでの全完備局所環まで下記の通り決定した。

最後の三線次数型(0,1,2)も非自明J2に対して排除した（prop:product-unipotent-012-exclusion）。ℓ3=Cℓ1+Lℓ2に規格化した後、L=1チャートでz=ℓ1=y0、v=ℓ2=r0+r1c+r2dとする。sourceとtargetの座標正規化後も二係数λ,μを独立に保持し、S=λv²/f+μv、λμ≠0と書く。r1,r2が独立なら、その共通零点はC∩L、L\C、C\Lの三軌道に限られ、双一次式の行列階数2/3で六代表となる。従属の場合は原始性から割線型でv=a+c,a+b+c、接線型でv=a+c,b+cの二代表となる。割線・接線を合わせて全十六代表である。

全source射影場とtarget affine場の積四十八変数に対し、二つの行の水平条件とdivergence条件を解く。非空の解空間はいずれも三次元であり、平坦性とB=(λv²+μfv+U_cV_d−U_dV_c)/fのsource独立性を加えると、残る条件はλ,μも含めて有理数上の一次式となる。唯一の平方因子のない解は、接線型f=b−a²、v=b+c+ad、λ=−1,μ=1、B=0、U=(a²+c+ad)∂c、V=(ab+ac+bd)∂c+(b+c+ad)∂dである。有理水平座標q=(b+c+ad)/f、h=d+aqを持つため、その射影monodromyは自明である。従って非自明J2型に残らない。L,Cはこの型のPfaffian因子ではないので、この排除では両者をPoissonと仮定するpencil論法を用いない。

以上から、相異なる三直線の水平残余と非自明J2(1)⊕1を持つ非対数rank4は、上記の接線族uA0κ≠0で尽くされ、割線型には存在しない（cor:product-unipotent-squarefree-nonlog-normalform）。この接線族はW_1,xとW_2,xだけが局所的に通ることまで確定している。二重・三重水平線とJ3の帰属は、上の中心化環による全分類で処理済みである。再現は `python computations/check_product_unipotent_lines.py --certificate`。全十六代表の有限化は本文の幾何学的証明、各代表の全線型条件と唯一解の水平座標は厳密計算で確認する。

### 非対数接線点の二つの枝と全tacnode

τ=(b−a²)∂ab+c²d∂cd+(∂a+2a∂b)∧(c²∂c+(cd+d)∂d)+∂b∧(cd∂c+d²∂d) と置く。m=2,−1、t=mε、E_{m,ε}=(1+εa)∂a+(2a+mεb)∂b、W_t=(c²+tc)∂c+(cd+d)∂d、K=cd∂c+d²∂dを使った二つの多項式Poisson族Π_{m,ε}は、ε=0でτとなる。source pureはm=2で(1+εa)(b−a²)、m=−1で(1+εa)b−a²、target pureは(1−t)cd(c+t)である。全Jacobi恒等式と明示射影座標変換によって、ε≠0の前者はη_{2,2ε−1}、後者はη_{1,−ε−1}へ移る。従ってτ∈W_1,x∩W_2,x（prop:product-unipotent-w-membership）。

全Poisson概型の完備局所環は `C[[z1,…,z15,u,v]]/(v(v−u²))` である（thm:product-unipotent-tacnode）。局所枝は正確にW_1,xとW_2,xで、それぞれ滑らかな16次元、十五の軌道方向に横断する平面で二次の接触を持つ。全局所環は被約だが、二枝の概型的交叉は `C[[z1,…,z15,u]]/(u²)` となる。因子交換点でも同様である。

証明の要点は、二つの実族の一次jetが群方向を除いて一致し、補正後の二次jet差νがその共通接空間に入らないことである。整数上J D(τ,P_+,ν)=0とJ67・D17の相補証明書、添加行列(J,Jac(ν))の階数68を確認した。十五の群方向を形式的直積因子として分離し、六十七の独立な一次式を消去すると残るideal I⊂C[[u,v]]を得る。二つの滑らかな実曲線からI⊂(f_+f_−)、非零二次障害からその単元倍がIに入るので等号となり、追加枝・埋め込み成分・付加的冪零構造を除く。二次jet差が接触次数を正確に二とする。接空間の次元だけによる局所環の推測ではない。全jet恒等式、小行列式、二つの普遍族と座標同値の再現は `check_product_unipotent_lines.py --certificate`。

### 半単純対称性の二辺非零開切片の全帰属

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

### 半単純対称性の零辺と全切片の全帰属

q=1,s=0の全閉点は十本、q=s=0は十二族と八鏡像、計二十族の多項式族で尽くされる（thm:product-semisimple-zero-exhaustive）。反対の一辺非零は−F_*、F(a,b,c,d)=(b,a,d,c)と対角変換で前者へ移る。この鏡像はG×C*作用であり、因子交換ではないので成分の帰属を変えない。

原28式の係数−1,−3だけで一辺切片の九変数、両辺零の六変数を順次消去する。一辺切片ではr(r−1)=0、r=0では(x−1)(2x+1)=0が従い、各残余idealの簡潔な生成系との等号をQQ上で証明した。両辺零はef=0に沿って分け、e≠0/f≠0の各四族、e=f=0の十二族を得る。全三十族を元の全Jacobi係数へ戻して恒等的に零となることも確認した。特殊パラメーターや分岐交点を除外する飽和は用いていない。

| 切片と本文の型 | 全族の帰属先 |
|---|---|
| 一辺非零(a)〜(j) | P_net、H_x、D_x、V_x、W_1,x、B_x、L_CT、U_x、B_y、C |
| 両辺零(k)〜(r) | W_2,x、E_2,y、B_x、C、Z_CT、Z_CC、T_x、Q_sr |
| 両辺零(s1)〜(s4) | W_1,x、L_CT、A_MM、B_y |
| (k),(l),(m),(n),(s1)〜(s4)の鏡像 | 各元族と同じ成分 |

十分な表示と証明はproduct_semisimple_zero節に集約した。(a)は−γ(1−bc,c−a,d+eb)、(b)はdet D_e=Y0(Y1Y2−Y0²)の明示行列式構成。(j),(r),(s4)は既知C-log標準形へ直接移る。(m)は実際のPoisson pencilからB_xの開軌道へ入り、(d),(i),(n)はそれぞれ既知の滑らかな点ν0、ξ0、ηを通ることで、既約な族全体の帰属を決定する。これら三点のJ67下界には既知成分の次元17を合わせ、QQでの等号・局所唯一性を得る。ηのCへの係数極限と二つのB_y境界の射影同値は既存open/borel節・checkerに保持した。

開切片の七型と合わせ、α1切片全体の全閉点は、P_net/H_x/J/C/E_2,y/E_−1,y/Q_sr/Q_rs/Z_CC/Z_CT/L_CT/D_x/T_x/U_x/W_1,x/W_2,x/B_x/B_y/V_x/A_MMという二十個の既知成分の和集合へ帰属する（cor:product-semisimple-slice-exhaustive）。これは全Poisson空間や切片の非被約構造の尽性を主張しない。再現は `python computations/check_product_semisimple_zero.py`。零辺の再探索は不要で、次は対称性を仮定しない一般点と残るモノドロミー型を扱う。

## 三重積の八成分分類の独立監査の範囲

外部入力の固定版は [nc-birat-3folds commit 6887c8af698515785ae5da06bbb70f0abe75879b](https://github.com/uedakazushi/nc-birat-3folds/tree/6887c8af698515785ae5da06bbb70f0abe75879b)。`monograph/classification_cube.tex` の cube:th:classification と cube:prop:res、冒頭から「成分の極大性と一般点での被約性」までを独立に点検した。Gaussian像のpencil判定、symplectic selfadjoint operator、判別式不一致からrank≤2への還元、rank2排除、rank1の非共鳴/共鳴と零辺の場合分けを追跡し、具体的gapは見つからなかった。GIT商・del Pezzo制限・量子化の後続部分は監査対象外。形式証明・新規性確定とは異なる。

| 型 | QQ Jacobi rank | 接空間次元 | 軌道次元 | 印刷Jacobi minor mod101 | 印刷orbit minor mod101 |
|---|---:|---:|---:|---:|---:|
| pencil R |14|13|9|96|52|
| single edge S23 |18|9|6|57|82|
| toric T |18|9|6|74|92|
| logarithmic L2 |17|10|7|52|75|

元の `computations/check_jacobi.py` をQQで再実行し、上の八小行列式を独立な実装で照合した。他の四成分は因子置換で得られる。再現は外部repoを上記commitに読取専用checkoutし、`python /path/to/nc-birat-3folds/computations/check_jacobi.py`、続いて `python computations/check_cube_certificates.py /path/to/nc-birat-3folds`。後者は入力HEADの一致を確認し、入力を変更しない。外部原稿の全文を本repoへ重複移管していない。

## 確認状態・再現上の制約

Python3.12.16 / SymPy1.14.0。今回の五checkerは trivial_double_residue、trivial_double_constant_repeated、trivial_double_constant_simple、trivial_double_both_linear、trivial_tangent_residual で、全項目PASSを確認した。任意Smith指数の極係数と完全微分の三恒等式、定数重複行の全整数共鳴と全アフィン拡張、定数単純行の両source各八代表、両一次行の四代表と全整合イデアル、接線二次残余の付値・有限入力・第二pure零正常形を厳密検算した。一次Qの二つの具体例は全パラメータでJacobi・大域性・有理枠を確認し、第一例のV_xへの明示変形と全六係数同定も検算した。--tangent-spacesも実行し、二例の全Jacobi/軌道の厳密QQ階数と非零小行列式を再生成した。第一例の滑らか性は既知dimV_xとの比較による証明、第二例の帰属は未確認である。新しい証明は作成担当とは別に独立読解し、五checkerを別実行した。既知成分への帰属は全六係数の同定または実際のPoisson変形と閉性による。任意次数の初期ゲージからの還元、完全微分の留数障害、全整数の尽性、定数座標による正常化は本文の数学的証明であり、有限標本の観察ではない。既存四十六成分の認定、全rank2、被約既約pure、局所環等は保持するが、その全計算を今回再実行したわけではない。形式証明器は未使用で、文献上の新規性は未確定である。

四十六成分の認定証明書、全非半単純型、A_MM、X、τの全局所環、α1全切片、被約既約pure、全rank2、相対ファイバー等の有効な証明と再現資産を保持する。TeXとMarkdownの参照・ラベル・inputの静的検査と本文組版は別の確認状態である。

2026-12-07に主原稿全体をLuaLaTeXで308頁へ組版し、未定義参照・引用、欠落文字、Overfull警告がないことを確認した。主要10頁を表示確認し、全頁の抽出文字のページ外逸脱も零だった。新しいラベルと原稿・checkerの参照先は静的に確認した。通常環境のビルド手順はREADME。組版と静的整合は別々に確認した。旧会話・旧bundle・探索pickle・全試行ログは研究再開の前提ではない。
