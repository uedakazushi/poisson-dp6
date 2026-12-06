# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-06 / v0.22。再開時は本書、[AGENTS.md](AGENTS.md)、必要な[主原稿](papers/poisson-dp6.tex)・[研究ノート](notes/research_notes.md)の順に読む。全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 研究固有の目標と達成基準

基礎体は C。滑らかな次数6のdel Pezzo多様体（曲面S6、三重積(P1)^3、旗三様体Fl(3)、四次元積P2×P2）上の **Poisson概型の被約既約成分の完全分類を最優先** とする。全成分の構成、次元、尽性、非包含性、一般点の局所構造を証明した後、交叉・冪零構造・自己同型商・相対問題・量子化へ進む。特異・錐型は現段階の対象外。

**最優先はP²×P²の完全分類である。全階数二と、片側の純粋三次曲線が被約既約である全軌跡の尽性は解決した。** 全Poisson概型の一般階数二成分はN_x,N_y,E_2,x,E_2,y,E_−1,x,E_−1,y,R_△,P_netの八つで尽くされる。被約既約な純粋曲線は滑らか・節点・尖点を全て含み、その全構造は分離S、双一次ネットP_net、対応する行列式成分H、三次接続成分Jへ帰属する。特異曲線の次数三分岐は、導手補正式、二次像の偶数次数障害、双対化一形式の極の比較によって三次埋込みへ還元し、一般化Picard群と明示Weierstrass族でJに帰属させた。Jは十九次元、一般階数四・混合階数八で、次数三の分岐では両純粋曲線が同型な被約既約曲線となる。二次曲線と割線を両側に持つA_MP/A_PM（混合rank2）・Q_sr/Q_rs（混合rank3）の四つの16次元成分と、B_x/B_y（混合rank4）の二つの17次元成分も確定した。二次曲線に沿って対数的な全rank4分岐は、割線型・接線型の両方で標準形と成分への帰属まで解決した。非対数的な二次行列式ブロックのD_x/D_y/D_x^res/D_y^resと、三次元可解支持のT_x/T_y/U_x/U_yという八つの16次元成分も確定した。D_xとD_x^resの共鳴交点では全完備局所環が通常交叉となる。二次三角ゲージの四成分W（各16次元）と、三角形の純粋成分を持つ二成分V（各17次元）も確定した。割線型の半単純重複ブロックは、水平二次式の平方も含め、ゲージ次数を仮定せずZ_CT/D/Wへの全帰属を証明した。従って半単純TかつT²非スカラーの全域が既知成分へ入る。水平残余三次が滑らかなら分離型であり、非分離な場合は特異な水平三次式に限定できる。既知成分は四十二で、全体の尽性は未証明。未知成分があれば一般階数四・非SNCであり、両純粋成分はそれぞれ可約・非被約・零のいずれかでなければならない。今後はこの残る範囲へ主力を移す。元の全次数6模型の目標を維持し、Fl(3)の五成分と三重積の八成分の監査は保持する。階数二以下の閉部分概型自体の全既約分解・交叉・冪零構造は、全Poisson概型の一般階数二成分の分類とは別に扱う。

## 現在の到達点と確実性

以下の「証明」は原稿にある数学的証明と厳密有限計算を指し、形式証明・新規性の確定を意味しない。四次元積の混合階数（8×8行列）、Fl(3)のGaussian階数（8×8反対称行列）、多様体上での点ごとのPoisson階数を区別する。

| 対象 | 確定した主張 | 所在・検証 |
|---|---|---|
| S6 | Poisson概型はA7 | 主原稿 prop:surface |
| (P1)^3 | 被約八成分、次元13,10,10,10,9,9,9,9。各一般点は滑らか | nc-birat-3folds の commit 6887c8af698515785ae5da06bbb70f0abe75879b、cube:th:classification。尽性の独立読解、有理数接空間計算、印刷された八小行列式を再現。GIT・量子化は監査対象外 |
| Fl(3) | 被約五成分R,B,P−,P+,A、次元13,10,8,8,7。全て一般点で滑らか。Gaussian rank8なし、rank6の核は可換 | thm:flag-complete。支持分類・零因子分類・接ベクトル場・ガロア被覆と三次不変因子による尽性。独立論理点検済み |
| Fl(3)の概型 | Jacobi ideal Iは非根基。Pfaffian P∈sqrt(I)\I、三次共変式Cはsqrt(I)、15P+tr(bC)∈I | thm:flag-cubic-reduction, cor:flag-nonreduced。QQ行列1397×600の階数579→580と264乗数の恒等式を検証 |
| 切断への延長 | 三重積・Fl(3)の固定滑らかな次数6曲面への一意延長。Fl(3)の特殊部分は二重点 | thm:extension, thm:flagunique |
| P²×P²の成分 | **少なくとも四十二成分**。S20、Z_CC/Z_CT/Z_TC各17、Z_TT18、N_x/N_y各22、E_2,x/E_2,y各20、E_−1,x/E_−1,y各16、M19、K_s/K_vee各17、H_x/H_y各19、R_△19、P_net19、C17、L_CT/L_TC各16、J19、A_MP/A_PM各16、Q_sr/Q_rs各16、B_x/B_y各17、D_x/D_y/D_x^res/D_y^res各16、T_x/T_y/U_x/U_y各16、W_1,x/W_1,y/W_2,x/W_2,y各16、V_x/V_y各17 | cor:product-components。実際のPoisson族、群軌道微分、整数JD=0と非零小行列式から成分性を証明 |
| 二次曲線・割線の四成分 | A_MP/A_PMは混合rank2、Q_sr/Q_rsは混合rank3、全て16次元・一般rank4・一般点で滑らか。各対は因子交換で入れ替わる。Qの両接線境界も滑らか16次元 | thm:product-affine-secant-components、thm:product-conic-log-components。全Jacobi恒等式、整数JD=0、68/16証明書、支持のLie型。独立検算・読解済み |
| 四次元可解支持の二成分 | B_x/B_yは各17次元・一般mixed4・rank4、一般点で滑らか。G×C*の開軌道を持ち、混合rank2の滑らかな境界を含む | thm:product-borel-secant-components。全一次族Jacobi、67/17証明書、Heisenberg導来商の固有値、r=0境界の明示同値。独立検算・読解済み |
| 非対数的ブロックと可解支持の八成分 | D_x/D_yはmixed4、D_x^res/D_y^resとT_x/T_y/U_x/U_yはmixed3。全て16次元・一般rank4・一般点で滑らか | thm:product-block-components、thm:product-translation-components、thm:product-weighted-solvable-components。全Jacobi・68/16証明書・支持と閉条件による相異性。独立検算・読解済み |
| 二次三角ゲージと三角形型の六成分 | Wの四成分は各16次元・mixed2・G軌道14、Vの二成分は各17次元・mixed4・G×C*の開軌道。全て一般rank4で一般点は滑らか | thm:product-quadratic-block-components、thm:product-triangle-four-components。全Jacobi、相補的68/16・67/17証明書、純粋因子型・最小冪零支持・トレース比。独立読解・厳密検算 |
| 半単純重複ブロックの尽性 | 割線型、射影モノドロミーdiag(1,λ,λ)、λ²≠1なら、残余二次式の平方も含めZ_CT∪D_x∪W_1,x∪W_2,xで尽くす。既証C-logと合わせ半単純T・T²非スカラーの全域を処理 | thm:product-scalar-block-exhaustive、cor:product-semisimple-nonscalar-square。原始水平因子・二重極の排除・平方の局所付値から全ゲージを制約。Jordan・接線型は対象外 |
| ブロック成分の通常交叉 | p=2π_{−1/2,0}の全完備局所環はC[[z1,…,z15,u,v]]/(uv)。局所枝はD_xとD_x^resだけ、交叉は滑らか15次元 | prop:product-block-node。J67・全族17・添加障害68の証明書、形式的消去と二つの実族。因子交換でも成立 |
| 接線型C-logの全帰属 | 独立共通核はQ_srの接線点、残りのrank4は三つの共鳴とupper Jordan例外を含め割線型へ変形 | thm:product-tangent-conic-log-exhaustive。全線型三次式と普遍Poisson変形。非対数的な接線型の尽性とは区別 |
| 水平残余三次による制約 | 滑らかな残余三次ならΩ=0。非自明Jordan型の不変三次式と有限な因子双次数を決定 | prop:product-conic-line-smooth-residual-exclusion、prop:product-conic-line-residual-monodromy。Smith四型・極係数・P1から楕円曲線への写像。独立読解・記号検算済み |
| 割線型C-logの全帰属 | 一方のpureが二次曲線Cと割線Lの和で、接続がCに対数的な全rank4分岐を五標準形へ分類。S/Z_CC/Z_CT/L_CT/C/A_PM/B_y/Q_srへ全て帰属 | thm:product-secant-conic-log-normalforms、prop:product-secant-conic-log-known-membership。全行列関係、十変数線型三次式、共鳴・Jordan型・明示変形を尽くす |
| 二次曲線＋直線の一般接続の還元 | A¹×G_m上のLaurentゲージで定数留数へ。T²の異なる固有値群は定数ブロック。単純スペクトルなら混合rank≤1。定数2+1分解を持たない枝の射影型は五つ | prop:product-tangent-conic-laurent-gauge、prop:product-tangent-conic-monodromy-blocks。Fuchs方程式とHartogsによる証明。ゲージ次数上界・全帰属は未解決 |
| 共点三直線の冪単残余 | 非自明J2⊕1かつ残余三次が被約なら、非対数rank4は明示接線族(0,0,2)だけ。割線型では空 | cor:product-unipotent-squarefree-nonlog-normalform。Poisson pencil・二定数線の全二次式、012の全16代表と48変数線型系、唯一残る解の自明モノドロミー。接線族の成分帰属は未解決 |
| 半単純対称性の開切片 | α1・q s≠0の全閉点はC/P_net/J/H_x/E_2,y/E_−1,y/Q_rsの七型で尽くす。CとB_yへの三つの境界帰属も確定 | thm:product-semisimple-open-exhaustive、prop:product-minimal-minimal-conic-boundary、prop:product-borel-semisimple-boundaries。QQ ideal等号、明示座標同値と実際の変形。切片全体の尽性とは区別 |
| P²×P²のSNC部分 | SNC log symplectic軌跡の閉包はS,Z_CC,Z_CT,Z_TC,Z_TTの五成分で尽くす | thm:product-snc-closure。Chern指標、平面三次曲線E/C/T、対数接束。五成分は一般点で滑らか |
| P²×P²の一般二重構造 | N_x,N_yの一般閉点の完備局所環はC[[t1,…,t22,z]]/(z²) | thm:product-double。普遍的横断一次変形＋非零二次障害。二つの独立記号展開・論理監査済み。他の四十成分は一般点で滑らか |
| P²×P²の零因子切片 | s_Qτ_NがPoisson ⇔ adj(N)∈C Q。固定Q≠0の九次元切片のJacobi idealは八二次式で生成 | thm:product-adjugate。全行列変数の恒等式、概型としての同値も独立監査 |
| 二つの対角作用の成分 | K_s,K_veeは各17次元、一般混合rank8・一般点rank4。退化因子は三つの(1,1)因子で、行列rankは前者が全て2、後者が全て3 | thm:product-same-casimir-component、thm:product-dual-casimir-component。普遍括弧・Pfaffian恒等式とJ/Dの67/17証明書。閉因子条件で相異性を証明 |
| 滑らかな三次曲線を伴う成分 | H_yはA=0でBの全三次形式空間を支配し、一般fiber9次元。H_xは因子交換。各19次元・一般混合rank8・一般点rank4 | thm:product-elliptic-components。多項式族の普遍Jacobi、65/19証明書、三次形式射影rank10。固定三次式上のPGL3商は一般に一次元 |
| 全滑らか三次ファイバー | H_yのB≠0部分は滑らかな19次元、b0≠0座標はG_m×Mat3²。全ての滑らかなB上の概型ファイバーはPic⁰(E)∖{O_E}上のPGL3主束、滑らかな既約9次元 | thm:product-determinantal-chart。余因子一形式の自然性、明示逆写像、閉埋込みと既知成分の次元による同定。Beauvilleの族の最小分解を入力。一般Bでの三等分点による混合rank層別はthm:product-relative-picard |
| 三次接続成分J | Jは19次元、一般点で全Poisson概型は滑らか。一般Poisson階数4・混合階数8、両純粋零曲線は滑らかで同型。因子交換で不変。勾配からの十次元線型Poisson族を境界に含む | thm:product-cubic-connection-component、prop:product-cubic-gradient-boundary。Moore行列N=adj(M_t)M_−2tの普遍Jacobi・右Maurer–Cartan恒等式、Jacobi微分/族微分の65/19証明書、勾配境界の一次jetを厳密検証 |
| 滑らかな純粋成分上の全帰属 | Aの零曲線が滑らかならS∪P_net∪H_x∪J、Bが滑らかならS∪P_net∪H_y∪Jに属する。特にA=0、B滑らか、rank4なら必ずH_y | thm:product-smooth-pure-exhaustive。中心モノドロミー、有理ゲージの次数1/2/3、旗の次数d+e=9と双対像排除、次数三の行列式分解・Picard群の−2対応、他方pureの一意性。全分岐を複数の独立読解で確認 |
| 被約既約純粋成分上の全帰属 | 滑らか・節点・尖点の全てでS∪P_net∪対応するH∪Jに属する。次数三なら他方pureも同型な被約既約三次。片側pureが零で他方が被約既約、rank4ならHのみ | thm:product-integral-pure-exhaustive。導手補正式d+e=9+a−b−ℓ≤9、二次像の偶数次数障害、双対化一形式の比例、一般化Picard群と明示Weierstrass族による全被覆。複数の独立読解・普遍恒等式の厳密検算済み |
| Jの節点・尖点上の局所構造 | Weierstrass族・勾配族の各節点/尖点代表で全Poisson概型は滑らか19次元、pure射影は劣沈、固定pureファイバーは滑らか9次元。各明示族の稠密開部分でも成立 | prop:product-singular-cubic-smooth-points。Jacobi微分/固定pure微分の階数65/65、Weierstrass族微分19、pure方向10の厳密証明書。全特異ファイバーの概型構造を尽くしたとはしない |
| 両純粋成分を持つ階数二成分 | R_△は19次元の有理成分、一般混合rank4、両純粋零曲線は三角形。因子交換で不変。固定半単純場に接する全不変構造は11次元線型空間、一般の群軌道は15次元 | thm:product-triangle-ranktwo-component、prop:product-triangle-invariant-slice。J/D階数65/19、制約核次元11と自己同型次元1の厳密証明書、独立論理点検 |
| 一方純粋成分零のrank2全帰属 | A=0、B≠0ならS∪Z_TC∪Z_TT∪N_y∪E_2,x∪E_−1,x∪R_△、A=B=0ならZ_TT∪N_x∪N_y∪R_△∪K_s。Bの零曲線が被約かつ既約ならR=0 | thm:product-ranktwo-onepure-exhaustive、prop:product-puremixed-ranktwo、prop:product-irreducible-pure-ranktwo。全九曲線型の核と定階数変形、点ごとrank1の構造補題 |
| 両純粋成分非零の構造 | detF=O、零因子なし、全偏極で半安定。一方の純粋三次形式が既約なら全偏極で安定。接大域場があれば[Z,π]=cπ、両純粋成分はZの各成分で割れる | prop:product-bipure-semistable、prop:product-bipure-tangent-fields。c=0は一般には成立しない。R_△の明示的接葉層分解は保持 |
| 安定なネット成分 | P_net≅Gr(3,9)のアフィンPlücker錐、19次元有理成分、一般点は全Poisson概型で滑らか、混合rank8、点ごとrank2。両純粋三次は一般に滑らかで同型 | thm:product-net-component。Gaussian 84同型、J/D 65/19、両三次Jacobian idealのrank15。一般葉は次数6 del Pezzo曲面から反標準楕円曲線を除いたもの。π_sもP_netに属する。安定な双純粋rank2の全てがネットに属する |
| 全安定rank2のネット尽性 | A,B≠0、π²=0、接葉層が安定なら必ずP_net。純粋曲線は被約・三重直線・二重直線＋別線の全型を含む。安定なら代数可積分・射影モノドロミー有限 | thm:product-stable-ranktwo-net-exhaustive。Druel定理6.1/命題8.4と訂正文、対数格子、最高次行列の全分岐、明示一次行列。複数の独立読解・厳密計算済み |
| 全階数二の帰属と一般階数二八成分 | 全rank≤2点は既知成分に属する。全Poisson概型の一般rank2成分は正確に八つ、次元22,22,20,20,16,16,19,19 | cor:product-all-ranktwo-membership、cor:product-eight-ranktwo-components。既約性と成分の極大性から未知成分は必ず一般rank4。rank≤2閉概型自体の成分数ではない |
| 三重直線の安定rank2全分類と非被約ネット | 片側三重直線なら全てP_netの一軌道・定数倍。両側非被約の安定ネットはG×C*で四代表、全点で階数二概型は局所的にネット | thm:product-stable-triple-line-exhaustive、prop:product-net-stable-double-lines。最高次行列の全分岐、共通核の57×24系の一様minor4κ⁸、四点のJ₂/D 65/19証明書。独立読解済み |
| 厳密半安定rank2の全帰属 | A,B≠0、h⁰F>0ならR_△∪Z_TT∪C∪L_CT∪L_TC。h⁰F=1ではR_△、h⁰F=2ではF=O²と二次元Lie作用 | thm:product-bipure-tangent-dichotomy、thm:product-bipure-strict-semistable-exhaustive。全接線空間の四次元商、固有値比較、冪零対の変形、可換・affine作用の全型 |
| affine作用からの三成分 | Cは17次元・一般混合rank8、L_CT/L_TCは各16次元・一般混合rank2。三成分とも一般点はrank4で滑らか | thm:product-conic-component、thm:product-conic-triangle-components。普遍JacobiとJ/D階数67/17・68/16。純粋曲線型と閉条件による相異性 |
| 一般階数二の高混合階数部分 | π²=0、一方の純粋成分零、混合rank≥4なら、A=B=0で標準×標準Casimir π_sの群軌道・非零スカラー倍に限る。混合rankは8 | thm:product-ranktwo-highmixed。像の飽和・直線束次数・JacobiからQP=tIを導く幾何的証明。独立読解・全行列括弧検算済み |
| 双対Casimir点 | 混合rank8、接空間29。全二次障害は零、内在的三次障害は非零。K_vee,H_x,H_yの少なくとも三成分を通る | prop:product-casimir-obstruction、thm:product-elliptic-components。全通過成分は未決。接空間の線型切片は修正CYBE概型×A1だが、全局所変形とは同一視しない |

四次元積の証明本文は主原稿から読む [papers/sections/product_classification.tex](papers/sections/product_classification.tex)。主原稿は引き続き `papers/poisson-dp6.tex` で、独立した別論文ではない。混合階数二の全支持を、外積非零のLie型と外積零の放射型に分けた必要十分条件・線形解表もここに収録する。これは全成分の尽性とは区別する。

## 残る核心と次の具体的な着手

1. **両純粋成分が可約・非被約・零である一般階数四を尽くす。** 全rank2、片側の被約既約pure、割線・接線のC-log、滑らかなhorizontal residualは解決済みとして再探索しない。割線型の半単純TでT²非スカラーの全域は、一般ブロックの次数制約と既知C-logにより解決した。残るブロックは二次元内のJordan部分と接線型である。非ブロックのJ2型でhorizontal cubicが相異なる三直線なら、(1,1,1),(0,1,1)をPoisson pencilにより排除した。(0,1,2)標準形も16代表の全線型計算と自明モノドロミーにより排除した。残った非対数unipotent接線族は全てG×C*の一軌道であり、次はu=A0=κ=1の代表一点の成分帰属を決める。重複水平線、J3型、符号付きJordan型は別に扱う。半単純対称性のα1・q s≠0開チャートは七型で尽くしたので、切片探索はq≠0,s0とq=s0へ移る。α=±2,±1/2の共鳴と対称性のない点も残る。三角形・共点三直線・二重直線＋別線・三重直線というsource pure型、およびA0のco-Higgs条件も区別する。原始ゲージ次数4のBを含むため、既約三次の次数≤3や単一行列式因子を無条件に仮定しない。四十二を全成分数の予想として固定しない。
2. **既知成分の特異境界と相対概型を整理する。** Jの被約既約pure上の次数三分岐は全て、Pic⁰(E)から非自明二等分点を除いたパラメーターで記述される。節点ではG_m、尖点ではG_aであり、自明線束は勾配族に対応する。全帰属の証明と、固定pure上の全概型の交叉・冪零構造は別問題である。特異三次に対するHの行列式ファイバー、Jの可約三次への退化、K_s/K_veeの三つの(1,1)因子、M・C・Lの非SNC因子を比較し、残る範囲の標準形と閉条件を作る。
3. **Casimir局所構造と境界を詰める。** π_sにはK_sとP_net、双対CasimirにはK_vee,H_x,H_yが通ることは確定した。線型切片の修正CYBE記述を全局所変形と混同せず、三次Kuranishi写像で他の通過成分を制約する。これら以外の通過成分とMとの境界関係も残る。全放射支持h_p⊗h_qがR_△に入ることは解決したので再探索しない。固定双一次零因子切片とSNC部分も解決済み。
4. **Fl(3)の概型構造・文献整理。** 五成分の尽性は再探索せず、Pfaffianの冪零指数、交叉と埋め込まれた成分を後続課題とする。全モデルの新規性の調査、特異切断、商・量子化は主分類の進展に応じて進める。

## 先行研究と入力の範囲

Kuznetsov–Prokhorov Theorem 1.2(vi)を模型分類に用いる。Fl(3)の尽性にはLPT2013 Theorem 1.1、Lemma 2.5、Theorems 1.2/3.2/3.3を各仮定を確認して用いる。Picard数1のTheorem 9.1を直接適用しない。Kuster arXiv:2503.14446v3, Theorem 5.7にはprimitive三族R,B,Aの先行する分類主張があり、その三族の新規性は主張しない。本稿の尽性はこの定理に依存しない。適用範囲の注意とExample 5.6の補足記述に対する明示例は本文とノートに保持する。

四次元積のSNC部分で使うのはPym2018 Proposition 5.14の一般公式。Okumura2020 Theorem 1.2とPym Exercise 5.17の因子次元≥3という仮定をP²へ拡張しない。モノポール初期点はFKMM1999 §1.2（訂正版v6、SL2）とPym Example 5.7に由来する既知構成。対称余随伴軌道のKKSとr行列のpencilはDonin–Gurevich1995、Gurevich–Panyushev1994の既知構成で、GSV2012 Proposition3.1・§5.2のr行列分類は全Poisson構造の尽性を意味しない。構成の既知性と、射影積上の成分認定・追加変形を区別する。Beauville2000 Propositions3.1,3.3、Remark3.4の滑らかな曲線の線型行列式表示を相対商に用いる。特異既約曲線での三次ゲージの分解には、同論文の一般ACM層に対するProposition1.11を適用する。後者の一次資料と消滅仮定を確認し、滑らかさを仮定した命題を無条件に拡張しない。Weierstrass行列Mのu=0はIshitsuka2016 Remark4に掲載されたGalinatの既知表示であり、出版元原式と書誌を確認した。既知の表示と、本研究の接続・Jacobi・全被覆の論証を区別する。Buchweitz–Pavlov2024 Theorem A (1.3)、Remark1.4(b)、Theorem2.3と§§2.5–2.7は、Moore行列による全表示、次数九の三倍写像、核・余核の群法則を与える既知入力であり、出版元の原本を確認した。この対応の既知性と、Poisson族Jの普遍Jacobi・成分認定・滑らかな純粋成分上の尽性を区別する。CPV2009 Theorem1.2と§§1.5,4–5は射影空間の有理写像由来の余次元q葉層を扱う既知研究であり、積上のGaussian同型や階数四への変形を含む全Poisson概型での成分性を直接与えない。Nori1983 p307、§6 Proposition6.5/Example6.7は被約既約三次補集合の基本群Z/3を与える既知入力である。本稿のネット尽性と滑らかな純粋成分上の還元は、これに残差行列・Smith指数・格子の旗を組み合わせる。安定分岐の代数可積分性にはDruel2018 Theorem6.1/Proposition8.4を用い、著者訂正文も確認した。定理の仮定と本研究の追加論法を区別する。Hua–Polishchukの鎖・複体モジュライの一次資料も比較し、次数差3,3の固定線束二矢印鎖の標準括弧が零でJとは異なることを、研究ノートの明示零ホモトピーで確認した。別のモジュライ問題による同定は未確認。四十二成分、Jの構成、被約既約純粋成分上の尽性、一般二重構造・相対ファイバー・切片・還元定理・三次障害の文献上の新規性は未確認。書誌と参照箇所はIntroduction、`papers/references.bib`、研究ノートに集約する。

## 再現・組版・正本

Python 3.12.16 / SymPy 1.14.0。check_product.py --full-model は標準Pythonのみで84基底・160 Jacobi二次式・2480項と既存成分の証明書を再生成する。今回ブロック・平行移動・主冪零方向を持つ可解支持の三つの成分checkerで八成分の全Jacobi・Pfaffian・支持、整数JD=0と68/16証明書を検証した。ブロック交点のJ67・全族17・添加障害68から通常交叉の全局所環を証明し、形式的消去を独立読解した。接線C-logの全帰属と水平残余三次の制約を、対応する二つのcheckerと複数の論理読解で確認した。既存の被約既約pure尽性、Weierstrass/Moore族、導手・Picard・全rank2の結果と文献監査を保持し、今回の再実行とはしない。原稿上の証明・独立点検・厳密計算を区別し、形式証明器は未使用、新規性の全確認は未了である。実行コード一覧と再現手順はREADME。

先のLuaLaTeX実行は、formatが欠落して本文読み込み前に停止した。LuaTeX-jaの欠落も確認済み。v0.22の本文組版は未確認で、PDF・SyncTeXは未生成。通常環境では `latexmk papers/poisson-dp6.tex`、出力先 `build/`。ラベル・参照・引用・環境・inputの静的整合を確認し、VS Code設定とソースを維持する。著者欄は空。

正本は `uedakazushi/poisson-dp6/main`。2026-12-06のcollaborator照会ではshinnosukeokawaはpublic repoのreadのみで、共同編集権限の証拠とは扱わない。権限・著者情報は変更しない。区切りに本repoを保存した後、最新hubの対応項目だけを更新する。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（重要性、新規性、理解、応用、正確性、実現性）により優先度を変更でき、重要な変更理由・元の目標の既解決点と残課題を現行方針へ簡潔に統合する。証明済み・条件付き・未完成・予想・計算観察を分け、既知結果と研究成果、今回の論理点検・計算・形式証明を混同しない。一次資料を確認し、Introductionで仮定と新規性の関係を説明し、未確認事項を推測しない。公表論文は現在有効な証明を完全に保持し、研究ノートは未公表の着想・障害を整理し、会話ログや更新履歴を蓄積しない。旧版や重複・再生成可能な中間物を残さず、現行一式だけで研究再開できるようにする。

GitHub管理を開始したため、このrepoの `main` を正本とし、区切りごとにユーザーの追加承諾なく通常コミットとpushを行ってよい。force pushやGitHub Actionsの追加・起動はしない。他の作業者の変更を保持し、15〜30分程度を目安に保存する。Libraryへの定常二重保存やZIP作成は不要で、push失敗時の緊急保存または明示指示時に利用する。既存Library資料は明示指示なく削除しない。PDFは原則Git管理せずソースと検証に必要な最小限の再現資産を保持する。保存前に参照、必要な組版・検算を可能な範囲で確認し、生成・証明検証・計算・組版・push・hub更新の状態を区別する。

研究の区切りでは対象repoの現行方針・ノート・本文・READMEを先に保存してから、最新のresearch-hubを確認し主要到達点、主張の確実性、未解決の核心、次の一手、依存、正本・実際の確認日をhubの該当項目へ通常コミットで更新する。詳細todoや証明をhubへ重複させない。hub更新ができなければ対象成果を保存し、未反映理由を報告する。ルートAGENTS.mdも同じ義務を規定する。
