# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-08 / v0.42。入口は [research-hub](https://github.com/uedakazushi/research-hub)。再開時は本書 → [AGENTS.md](AGENTS.md) → 必要な[研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)の順に読む。**正本は `uedakazushi/poisson-dp6/main`** であり、旧会話・旧bundleは再開の前提にしない。

## 研究固有の目標と達成基準

複素数上の滑らかな次数6 del Pezzo多様体、とくに **P²×P²のPoisson概型の被約既約成分を完全分類する**。全成分の構成・次元・一般点の局所構造・相異性と、既知成分の和が全閉点を覆う尽性を証明することが達成基準である。自己同型商、成分交叉の全構造、量子化は主分類を支える範囲から進める。特異・錐型は現段階の対象外。

**P²×P²で認定した成分は少なくとも七十四。全体の尽性は未完である。** 次元別には22×2、20×3、19×8、18×4、17×17、16×37、15×3。一般階数二成分は正確に八つ、既知の一般階数四成分は六十六。N_x,N_y、N_x^(4),N_y^(4)、N_x^ham,N_y^ham、N_x^dl,N_y^dlの八成分は一般横断二重構造を持ち、残る六十六成分は一般点で滑らかである。七十四を総数の予想として固定しない。全rank≤2点の既知成分への帰属と、rank≤2閉部分概型自体の最小素イデアル・冪零構造は別の問題である。両pureを零に固定した部分概型P0の成分数も、全Poisson概型の成分数とは区別する。

## 主要到達点と証明の入口

以下の「証明済み」は原稿の数学的証明と必要な厳密有限計算を指す。形式証明・文献上の新規性の確定とは区別する。全成分の表と再現コマンドは [README](README.md) に置く。

| 範囲 | 現行の確定結果 | 主原稿の参照 |
|---|---|---|
| 七十四成分 | S、Z四成分、N二成分、E四成分、M、K二成分、H二成分、R_△、P_net、C、L二成分、J、A_MP/A_PM/A_MM、Q二成分、B二成分、D四成分、T/U四成分、W四成分、V二成分、Y二成分、X、N^(4)二成分、N^ham二成分、N^dl二成分、F3/F4、Y^△二成分、Y^(△,4)二成分、L^△二成分、G二成分、O^△二成分、K^△、P^△二成分、I二成分、Q^△二成分、C_conc、B^△、D^△ | cor:product-components |
| 最小定数境界のB^△/D^△と全対角切片 | 交換不変の17/16次元成分、一般mixed5・rank4・滑らか。対角gradingの18式は零係数・全共鳴を含め全帰属。立方補正三枝と17線型被覆を、全係数同定と実conic変形で処理。非対角H／非半単純gradingは残る | thm:product-triangle-minimal-affine-components、thm:product-triangle-minimal-diagonal-exhaustive |
| 零境界の全半単純アフィン切片 | A=a、U0=0、M6=M7=0、D半単純の全構造を帰属。零・重複固有値・全共鳴・B=0を含む。非正則は固有値／判別式、D=0は曲線型安定化とN^ham/N^dlで処理。非半単純と最高次非零は残る | thm:product-doubleline-log-all-semisimple |
| 最小境界のO_x^△/O_y^△ | 各16次元、一般mixed3・rank4、一般点滑らか。両pure三角形、片側非Lie・Lie包絡4次元で旧Y^△の5次元と区別。全Jacobi68・実族16、半単純共鳴t=0の全切片はF3∪O_y^△へ帰属 | thm:product-triangle-minimal-components、prop:product-triangle-minimal-zero-resonance |
| 片側の固定四次元アフィン直和支持 | 片側がembedded aff1⊕aff1へ射影内共役な全mixed4純混合構造は、他方も同じ支持型となり全P0_4へ帰属。全32係数の相手支持を保持し、二共線平面の可換性から証明 | thm:product-puremixed-one-sided-affine-support |
| 共通核成分K^△と全定数二境界 | K^△は16次元・mixed4・rank4・交換不変、Jacobi68・群尺度16。A=ab、U=aA0+P、V=bH+Qの全切片を零・比例・非半単純も含め帰属。一般交差一次項M4,M5は別課題 | thm:product-triangle-common-kernel-component、thm:product-triangle-constant-two-boundaries |
| 混合階数五のP_x^△/P_y^△ | 各16次元・一般rank4・一般点滑らか、稠密G×C*軌道、両pure三角形。Jacobi68・群尺度16。交換対は純粋係数比で区別 | thm:product-triangle-mixed-five-components |
| O^△の二通常交叉 | r=1/2,1で全完備局所環C[[t1,…,t15,u,v]]/(uv)。実族6ω_(r+u)+vδ_rと像外二次障害による。全通過成分は順にO_y/P_xとO_y/K。ω_0の被約三枝と全局所表示は下記 | thm:product-triangle-minimal-nodes |
| 二重直線最小境界のI_x/I_y | 各17次元・mixed4・rank4・一般点滑らか。最小境界束の五入力を尽くし、共通核型の六パラメーター族を構成。非被約pureの側で交換対を区別。共通核全補完は下記の五族で完了 | prop:product-doubleline-minimal-five-inputs、thm:product-doubleline-minimal-components |
| 正則定数境界のQ_x^△/Q_y^△ | 各16次元・mixed5・rank4・一般点滑らか。全Jacobi68・群尺度16。三境界の階数{0,1,2}でP対と区別。S=0,Q正則の全切片は二直線と五軌道で尽くし全帰属 | thm:product-triangle-regular-affine-components、thm:product-triangle-one-cross-regular-exhaustive |
| 共通核全補完とC_conc | A=a,U0=E10+bE20の全閉点はI,C1,C2,S0,S1の五族。S0/S1は交換不変な18次元C_conc、一般mixed8・rank4・両pure共点三直線、全Jacobi66・実族18。入力全体の帰属完了 | thm:product-common-kernel-concurrent-component、thm:product-doubleline-common-kernel-completion |
| 共通像の九正常族を全帰属 | O→K_vee、K/K_(1,0)/K_(1,1)→B^△、K_2→J、他は既存有限和。Ξ0を通る実Poisson曲線の全係数射影同定により最後の全特殊値も解決。新成分は加えない | thm:product-doubleline-image-completion、thm:product-doubleline-image-memberships、thm:product-doubleline-image-final-membership |
| Ξ0の局所次元と二形式枝 | 全接空間21、局所次元17。真の三次初項と実二変数族で上下一致。B^△上の二つの滑らかな17次元形式枝、交叉は滑らか15次元。四次初項は接錐を三平面＋一直線へ抑えるが、全枝・冪零層は未決 | thm:product-doubleline-image-local-bound、prop:product-doubleline-image-plus-lift |
| ω0の全局所構造 | 被約完備環は滑らか13×Gamma0/Gamma1/Gamma3の和。全通過成分O_y^△/F3/B^△（16/17/17）、二者交叉15/13/16・三重13。9変数全局所イデアルとD≠0,D²=0を決定。全準素分解・冪零層は未決 | thm:product-triangle-zero-three-branches、cor:product-triangle-zero-intersections |
| 一般純混合支持と中間階数 | 任意S,Tに括弧像・外積核の必要十分条件。7次元支持の括弧像は全sl3、6次元で像不足なら非正則Zの中心化代数を含むLagrangian逆像。mixed5/6/7のrank4実例を保持 | prop:product-puremixed-support-jacobi、prop:product-puremixed-large-support-bracket、prop:product-puremixed-intermediate-ranks |
| 三角形の混合階数四の四成分 | Y_x^(△,4)/Y_y^(△,4)とL_x^△/L_y^△は各16次元、一般mixed4・rank4、両pure三角形。前者は片側非Lie、後者は両側Lieで導来二平面の共通像・共通核を区別。全Jacobi68・実族16、各対は因子交換 | thm:product-triangle-one-boundary-components |
| 二重直線・共点三直線のG_x/G_y | 各18次元、一般mixed4・rank4、一般点滑らか。五パラメーター族と尺度・群作用の実微分18、全Jacobi66で成分性を認定。非被約pureとなる側で二成分を区別 | thm:product-doubleline-triangular-components |
| 固定pure零部分概型P0 | 少なくともM、P0_2、P0_4、P0_8の四成分。次元19/16/16/9、一般mixed8/2/4/8、いずれも一般点滑らか。Mの固定pure零Jacobi45・実族19。一般SS点の滑らかさ16、Casimirの滑らかさ9と局所剛性を保持。尽性は未証明 | thm:product-puremixed-three-components、prop:product-puremixed-monopole-component |
| 三角形の二成分F3/F4 | 各17次元、一般mixed3/4・rank4、各々因子交換不変。六パラメーター線型空間の全Jacobiイデアルは(w(u−v))、二枝の実微分17・Jacobi67で認定。一般SS点の全局所環はC[[t1,…,t16,r,s]]/(rs)、通過成分は正確にF3/F4 | thm:product-puremixed-ss-components |
| 三角形・非Lie支持Y_x^△/Y_y^△ | 各16次元、一般mixed3・rank4、両pure三角形。片側のみ非Lie、因子交換で入れ替わる。G軌道14・scale添加15・実パラメーター添加16と全Jacobi68で成分認定。非対数型全体の尽性ではない | thm:product-triangle-nonlie-components |
| 共点三次とHamilton支持のN_x^ham,N_y^ham | 各19次元、一般mixed2・rank4。A=P(a)、B=β、R=∂b∧(X+aY)、X,YはアフィンHamilton場。中心とtarget直線の基底4次元・線型ファイバー15次元。普遍横断接方向、全Jacobi64・実族19・余剰方向付加20・二次障害付加65により一般完備局所環C[[t1,…,t19,z]]/(z²) | thm:product-concurrent-hamiltonian-components |
| 共点三直線・二重直線のN_x^dl/N_y^dl | 各17次元、一般mixed2・rank4。h_dl=〈c∂c,∂d,c∂d〉による全十一次元族。全Jacobi66・実族17・普遍横断方向付加18・二次障害付加67から、一般全完備局所環C[[t1,…,t17,z]]/(z²)。既存成分と交換対の相異性も証明 | thm:product-doubleline-hamiltonian-components |
| 一般階数四の二重成分N_x^(4),N_y^(4) | 各15次元、一般mixed4・rank4。ζ_x=(b−a²,−c+ad,−2d,1−3ac+bd,c−3ad,2d²)と因子交換のG軌道閉包。全Jacobi68・軌道15・横断方向を加えた階数16・Jacobi像への二次障害添加69を認証。全完備局所環はC[[t1,…,t15,z]]/(z²) | thm:product-rankfour-double-components |
| 非Lie支持Y_x/Y_y | 各16次元、一般mixed3・rank4、G×C*の稠密軌道。第一支持がLieでないY_xと因子交換Y_y。全Jacobi68／実軌道16の相補証明書により全概型で滑らか、他成分との相異性も証明済み | thm:product-nonlie-support-components |
| 十五次元成分X | 一般mixed6・rank4、両pureは滑らかな二次曲線と接線。全Jacobi69／実軌道15の相補証明書と整数JD=0、mod101のminor33/80。一般点は全概型で滑らか、因子交換不変。標準代表ξの定義されるアフィンチャートA⁴は、四次元可解Lie代数の線型Lie–Poisson空間と多項式同型 | thm:product-double-flag-component、prop:product-double-flag-linear-model |
| 有限型の被約三直線 | 自明型は共点・非共点を合わせ全帰属。位数二の三角形も全帰属し、接線sourceの共点三線は射影の次数仮定なしに全帰属。後者の非対数型はD_x^res/B_y/C、射影のL極次数は二以下 | cor:product-trivial-reduced-lines-exhaustive、thm:product-order-two-triangle-exhaustive、thm:product-order-two-tangent-concurrent-exhaustive |
| 位数二の滑らかな水平二次曲線＋割線 | 全帰属。次数零・rank3一次行に加え、rank2直線束の四入力を全係数で解いた。割線sourceの非対数型はD_x^res/B_y/C、接線sourceは全てC-log | cor:product-order-two-smooth-secant-exhaustive、cor:product-order-two-tangent-smooth-logarithmic |
| 被約既約な水平残余 | 滑らか・節点・尖点を全てS∪H_x∪V_x∪B_x∪Jへ帰属。次数三Kの最後の入力は、直線境界の二次元定数核と、二境界の接線条件を満たす二次列の空間の次元0/1との矛盾で不存在。射影モノドロミーの自明性も結論であり追加仮定ではない | thm:product-integral-cubic-point-exclusion、cor:product-integral-residual-exhaustive |
| 一次水平点の全帰属 | rank3の二正常族はWeierstrass退化、65次minorと既約性により全J。rank2の全六代表も全係数と境界スペクトルで尽くし、残る二正常族はPoisson退化により全J | thm:product-integral-linear-point-fullrank-membership、thm:product-integral-pencil-point-exhaustive |
| 自明型の三重線と接線二次曲線残余 | 三重水平線は両sourceで整数n正常形に尽くされ、全てZ_CC。割線sourceで水平残余が滑らかな二次曲線＋接線なら分離型S | thm:product-trivial-triple-line-exhaustive、thm:product-trivial-tangent-conic-residual-split |
| 自明型の滑らかな二次曲線＋割線残余 | 両sourceで全帰属。最後の零指数k3の十配分は、定数ℓ二配分、定数Q四配分、一次Q三配分、一次ℓ・二次Q一配分に分けて尽くした。帰属または不存在を区別し、各配分の全実現は主張しない | thm:product-trivial-secant-conic-exhaustive |
| 最小・最小支持A_MM | 交換不変な16次元成分。代表は (ab−1)∂ab+(cd+1)∂cd+h_x∧h_y+∂a∧∂d。mixed2、一般rank4、全概型の一般点で滑らか | thm:product-minimal-minimal-component |
| 全階数二 | 安定な双pure分岐は全曲線型でネット。一方pure零・厳密半安定も全帰属。一般rank2はN二つ、E四つ、R_△、P_netの正確に八成分 | cor:product-all-ranktwo-membership、cor:product-eight-ranktwo-components |
| 一方pureが被約既約 | 滑らか・節点・尖点の全構造がS/P_net/対応するH/Jへ入る。次数三分岐では両pureは同型な被約既約三次 | thm:product-integral-pure-exhaustive |
| 二次曲線＋直線の純粋型 | 少なくとも一方の純粋零曲線が滑らかな二次曲線と直線の和である全構造を帰属。割線・接線を含み、階数・モノドロミー・水平残余の重複度・ゲージ次数の追加仮定なし | thm:product-conic-line-pure-exhaustive |
| 自明型の二重水平線 | 両sourceで全帰属。割線型は完全微分の非零留数障害からZ_CT。接線非対数型は定数重複行がW_1,x/A_MM、定数単純行がD_x、両一次行は不存在 | thm:product-trivial-double-exhaustive |
| 接線sourceの接線付き二次残余 | 定数Qは全帰属。正次数の十六必要入力は、一次Q六入力、e≥2・定数ℓ七入力、二次Q・一次ℓ三入力に分けて全て解決。帰属と不存在を区別する | prop:product-trivial-tangent-residual-finite-input、thm:product-trivial-tangent-constant-metric |
| 一次Qの全分類 | u=0ではd=0不存在、d=1はV_x、d=2はJ。u=1ではd=0,2不存在、d=1はH_xの一軌道。第二h族は全hが同じG軌道で、Jの滑らかな19次元点 | thm:product-trivial-tangent-linear-metric-exhaustive、thm:product-trivial-tangent-linear-determinant-exhaustive、prop:product-tangent-degree-two-J-family |
| 定数ℓ・e≥2の全分類 | u=0はe=2がN_x^(4)、e=3不存在。u=1はe=2がT_x、e=3不存在。u=3はe=2,3とも不存在。u=4,e=3の全正常族はH_x | thm:product-tangent-constant-line-zero、thm:product-tangent-constant-line-odd、thm:product-trivial-tangent-constant-line-four-exhaustive |
| 二次Q・一次ℓの全分類 | u=0は全h正常族がJ。h=0の65次証明書・滑らかさと族の既約性を使う。u=1は全k≠0正常族が一次D_kによりH_x。u=3は全四行型で不存在 | thm:product-tangent-quadratic-zero-exhaustive、thm:product-tangent-quadratic-one-exhaustive、thm:product-tangent-quadratic-three-exhaustive |
| 未分類構造の純粋三次式 | 未知点があれば一般rank4で、両純粋三次式はそれぞれ零または三一次式の積（重複可）。非零曲線型は三角形・相異なる共点三直線・二重直線＋別線・三重直線 | cor:product-conic-line-refined-remainder |
| pure零・混合階数三の全帰属 | A=B=0、mixed3、一般rank4の全八正常族はF3∩F4へ入る。n→a、b→s、全係数AA→SSの実Poisson変形により、被約な当該層はSS型を稠密に含む十五次元既約多様体。mixed≥4は未完 | thm:product-puremixed-three-common-closure、cor:product-puremixed-three-membership |
| 純粋三角形の有限接続系 | A=abの全64混合・全10第二pureを、10個の跡零行列方程式と8個の三次式へ必要十分に還元。三境界の非対数係数は冪零空間の一次元二型・二次元五型で覆われ、全境界対数型は可換二行列と不変第二pureへ帰着。非対数全解・全帰属は未完 | thm:product-triangle-pure-finite-reduction |
| 純粋三角形の全対数型 | 全rank・B=0・非半単純可換対を含めS∪Z_TT∪Z_TCへ全帰属。可換二平面五型と一生成元全Jordan型の不変三次式を同時に三角形または二次曲線＋割線へ変形する | thm:product-triangle-log-exhaustive |
| 三角形の全一境界型 | 高々一境界が非対数的な全構造を帰属。境界空間の二次元・正則一次元・最小一次元を全て扱い、gradingの非半単純二型も実Poisson変形でF3へ入る。最小半単純共鳴からO^△二成分を得る。複数非対数境界は未完 | thm:product-triangle-one-boundary-complete、prop:product-triangle-minimal-zero-resonance |
| 位数二の接線型の二重線入力 | 定数原始行の全分岐に加え、両一次行も全帰属。非対数極係数Qの恒等式と全64混合係数の消去でr=1/2の一軌道に限り、全六係数の射影同定でCへ帰属 | lem:product-double-linear-pole-coefficient、thm:product-order-two-both-linear-exhaustive |
| 冪単対数と全J2/J3 | 水平log(T_u)は大域的な定数冪零行列。J3全体はZ_CC。J2⊕1はC-logまたはW1/W2で尽くし、接線非対数型は二重・三重水平線も含めW1∩W2。符号付きJ2⊕(−1)はZ_CT∪L_CT | prop:product-conic-line-constant-nilpotent、thm:product-regular-unipotent-exhaustive、cor:product-unipotent-J2-exhaustive、thm:product-signed-jordan-exhaustive |
| 二重線の正則冪零開切片 | M2=N、M3=H、m7≠0の全閉点はρ_r^±。規格化後の全Jacobi切片環C[u,v,w]/(x²y,xy²)、x=u+3v、y=4u−12v+9w²。負符号族は全C、正符号族は全J、共通点ρ0はJ∩C。全Poisson局所環の主張ではない | thm:product-doubleline-regular-open、prop:product-doubleline-regular-chart、prop:product-doubleline-regular-plus-membership |
| 二重線の正則冪零閉切片 | m7=0の全閉点を五正常族で尽くし全帰属。二つの非零重み族はY_y^△/L_TC、五パラメーター族はG_x、第四族は実二次Poisson変形により全B_x、第五族は実三次Poisson変形により全C。正則冪零正常化の開・閉切片全体の帰属が完了。閉切片の非被約概型構造と全局所環は別問題 | thm:product-doubleline-triangular-closed、prop:product-doubleline-triangular-weight-membership、prop:product-doubleline-triangular-fourth-membership、prop:product-doubleline-triangular-fifth-membership |
| α1半単純切片 | A=ab−1、[h_x+h_y,π]=0の全閉点を、七開型・十片辺零族・二十両辺零族で覆い、二十の既知成分へ全帰属 | cor:product-semisimple-slice-exhaustive |
| 全局所環 | N一般点はC[[t1,…,t22,z]]/(z²)、N^ham一般点はC[[t1,…,t19,z]]/(z²)、N^dl一般点はC[[t1,…,t17,z]]/(z²)、N^(4)の開軌道ではC[[t1,…,t15,z]]/(z²)。DとD^resの共鳴点はC[[z1,…,z15,u,v]]/(uv)。非対数J2接線点τはC[[z1,…,z15,u,v]]/(v(v−u²))、局所枝は正確にW1/W2 | thm:product-double、thm:product-concurrent-hamiltonian-components、thm:product-rankfour-double-components、prop:product-block-node、thm:product-unipotent-tacnode |
| H/JとCasimir | Hの全滑らか三次ファイバーはPic⁰(E)∖{O_E}上のPGL3主束。Jは19次元でMoore/Weierstrass表示と節点・尖点の局所証明書を持つ。双対Casimirの二次障害は零、三次障害は非零 | thm:product-determinantal-chart、thm:product-cubic-connection-component、prop:product-singular-cubic-smooth-points、prop:product-casimir-obstruction |
| 他の次数6模型 | S6はA7。Fl(3)は被約五成分13,10,8,8,7で全体は非被約。(P1)^3は指定既存版の八成分13,10×3,9×4を独立監査。滑らかな曲面切断への一意延長も保持 | prop:surface、thm:flag-complete、cor:flag-nonreduced、thm:extension |

四次元積の入口は [papers/sections/product_classification.tex](papers/sections/product_classification.tex) で、主原稿から読み込む同一論文の一部である。主たる本文ファイルは必ず `papers/poisson-dp6.tex` とし、索引だけで代用しない。既知の有効な成果・証明・反例は本文またはノートに保持する。

## 残る核心と優先順位

未知成分があれば一般rank4・非SNCであり、両純粋三次式はそれぞれ零または三一次式の積（重複可）である。全rank2、被約既約pure、二次曲線＋直線pureは帰属済み。三角形の全一境界型と全定数二境界切片、二重直線の正則冪零正常化は全帰属した。残る一般境界条件の解には新成分が現れ得るため、新成分構成と全帰属を並行する。pure零・mixed3・一般rank4は全F3∩F4、片側の所定アフィン直和支持を持つmixed4は全P0_4へ帰属済み。mixed5/6/7は実在するので、非Lie支持を保持して分類を進める。完全分類という目標を維持し、七十四を総数の予想として固定しない。

1. **一般三角形境界と、二重直線の残る入力を解く。** 三角形ではA=abの10行列＋8三次式を正本とする。R=S=0、S=0かつQ正則冪零、およびQ最小冪零の全対角grading切片は帰属済み。t=0,H20≠0はκ=1/4,r=1の一軌道だけが未帰属と厳密還元した。次はこの一軌道、t=0,1の残る非対角Hと二つの非半単純gradingを、同じ六行列・六三次式から全係数で解く。その後R,Sが共に非零の順序付き四係数を扱う。二重直線では正則冪零正常化・最小共通核・最小共通像入力の全補完を帰属した。零境界は最高次零かつD半単純（D=0を含む）を解決済みであり、次は非半単純D、M6/M7非零、定数／一次の最小境界E10、bE10の全補完を扱う。共点・三重直線型の尽性も残る。N^dl二成分は零留数の帰属に用いるが、この純粋型全体の尽性ではない。解決済み切片へ戻らず、零枝と純粋係数比を保持する。帰属は全係数同定・実Poisson変形・閉性、成分性と非被約性は実族の幾何・全Jacobi微分・普遍横断方向で証明する。

2. **固定pure零部分概型P0の一般支持を分類する。** 現在少なくとも四成分M（19次元）、P0_2/P0_4（各16次元）、P0_8（9次元）がある。mixed≤3・一般rank4層は正確にCartan側16次元とSS側15次元の二成分。mixed4では片側が所定のembedded aff1⊕aff1へ共役なら全P0_4となる。次は支持対S,Tの括弧像・外積核の必要十分条件から、他の埋込み型を求める。mixed5/6/7の実例があるためその層を排除しない。特にmixed7の両支持は必ず非Lie。dim6で括弧像が不足する場合は、Z=diag(1,1,−2)またはE01の中心化代数を含むLagrangian逆像を入力にできる。P0の尽性、F4純混合部分の全境界、F3∩F4全体、特殊SS点は未完。Oのt=1/2,1は全局所通常交叉と通過二成分を決定済み。ω0でも全三枝と被約完備局所環、実際の平方零元を決定した。Ξ0はB^△へ帰属し、局所次元17と同じ大域成分上の二形式枝を得た。次は必要に応じてω0の全準素分解と冪零層、Ξ0の残る全枝を調べる。Ξ0の真の四次初項による残余平面P0／直線Lは接錐の上界であり、実枝として数えない。CasimirでP0は滑らか9次元だが、全Poissonの局所環・全通過成分は別課題。一方だけpure零の場合は他方の三直線型と全相対係数を保持する。
3. **分類を支える境界と相対概型。** H/Jの特異三次ファイバー、可約三次への退化、Casimir全通過成分を調べる。双対CasimirにはK_vee/H_x/H_yが通るが全分解は未決。Mの一般Pfaffianには純粋因子が残らないため、初期点の因子だけで非包含性を主張しない。Dの通常交叉とτのtacnodeは全局所環まで確定済みである。

4. **公表に向けた一次文献比較。** 全モデルの新規性、Fl(3)の冪零指数・成分交叉、量子化と商は主分類の進展に応じて扱う。既存構成の再発見と本稿の成分性・尽性・局所概型の結果を分ける。

## 先行研究・依存関係

模型分類はKuznetsov–Prokhorov Theorem1.2(vi)。Fl(3)ではLPT2013の一般的な葉層定理を使うがPicard数1のTheorem9.1は直接適用しない。Kusterのprimitive三族は先行する主張として引用し、本稿の尽性はそれに依存しない。三重積の外部入力は `nc-birat-3folds` の commit `6887c8af698515785ae5da06bbb70f0abe75879b`、`monograph/classification_cube.tex` の `cube:th:classification`。この指定版の尽性・一般正則性・八つの小行列式まで監査し、GIT・量子化は監査範囲外である。

MPS2021 Theorems1.2–1.4／§3.1の正規交叉近傍の変形とP^4の40成分を一次本文で確認した。N^dlの一般非被約Pfaffianに直接適用せず、最小Q切片との具体的比較も未確認である。四次元積ではPym2018の一般公式とモノポール例、FKMMのSL2構成、既存r行列構成を引用する。Okumura2020 Theorem1.2とPymの積に関する因子次元≥3の仮定をP²へ拡張しない。Nori1983 Proposition6.5/Example6.7の基本群、Druel2018 Theorem6.1/Proposition8.4と訂正文、BeauvilleのACM層・行列式表示、Buchweitz–PavlovのMoore行列、Ishitsuka Remark4のWeierstrass表示を、明記した仮定のもとで使う。Compoint–Corel2013 §4.2 Proposition52/Lemma54（pp.332–333）の対数格子と留数安定旗は既知の局所入力であり、冪単対数の延長には独立の有限次元Jordan分解の証明も付す。大域定数性とPoisson分岐の尽性をこの入力と区別する。書誌・定理番号・確認箇所・既知結果との比較の正本はIntroduction、[references.bib](papers/references.bib)、ノートの文献節とする。七十四成分・尽性・局所概型の文献上の新規性は未確認である。Hua–Polishchukの固定線束二矢印鎖の標準括弧は本研究のJとは異なることをノートに保持し、別モジュライ同定は未確定とする。

## 確認状態・再現・保存先

Python3.12.16 / SymPy1.14.0。今回の検証対象は doubleline_hamiltonian、triangle_minimal_diagonal、doubleline_log_semisimple、doubleline_image_local、doubleline_image_final。N^dlの全十一次元族・普遍横断方向と66/17/18/67証明書、最小Qの全対角切片の閉点被覆・全係数同定・実conic変形、零を含む全半単純留数の必要十分式を厳密確認した。Ξ0では実二変数族とB^△への全パラメーター射影同定、局所次元17と二形式枝、真の三次／四次初項による上界を、原稿の証明と併用して確認した。新しい各証明は別担当による独立読解とchecker再実行でも点検した。既存全成分の全計算を今回再実行したとは主張しない。七十四は成分数の下界であり、形式証明器は未使用、文献上の新規性は未確定である。

通常の組版は `latexmk papers/poisson-dp6.tex`、LuaLaTeX・LuaTeX-ja・latexmk・BibTeXを用い、出力PDFとSyncTeXは `build/` に置く。既存VS Code LaTeX Workshop設定を維持する。現行v0.42はLuaLaTeXで438頁に組版した。未定義参照・引用、重複ラベル、欠字、はみ出しはなく、新節の主要頁と成分一覧の表示を確認した。著者欄は空。2026-12-08のcollaborator照会ではshinnosukeokawaは公開repoのreadのみであり、共同編集権限の根拠とはしない。権限・著者情報は変更しない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（数学的重要性、新規性、理解の深化、応用、正確性、実現可能性）から目標と優先度を柔軟に改める。重要な変更では理由と、元の目標の既解決部分・残課題を簡潔に示し、履歴を積み上げず現行方針を書き直す。証明済み・追加仮定付き・未完成・予想・計算観察を区別し、主要主張の仮定・依存・証明箇所・未解決点を明記する。原稿上の証明、今回の独立読解、計算、形式証明、新規性を混同せず、誤りは依存先・本文・要約・方針・hubまで訂正する。

公表論文は日本語LuaLaTeXを原則とし、重要な先行研究は一次資料で仮定・適用範囲・書誌を確認してIntroductionで具体的に比較する。未確認の文献内容は推測しない。他研究の入力には定理・仮定・版・出典を付す。研究価値と論理的まとまりから分割・統合を判断し、主原稿は `papers/poisson-dp6.tex` に本文を置く。新規原稿・組版整備ではresearch-hubの `papers/paper-template.tex` と `papers/README.md` を参照する。価値ある成果と十分な証明は現行論文に保持し、研究ノートは着想・反例・障害・計算・文献比較を整理する。日誌、全試行履歴、旧原稿の保存で代用せず、本文の証明を全文重複させない。

現在の研究を理解・再開・検算できる方針・ノート・論文と最小限のコード・入力・証明書・再現手順を保持する。日付・版・記法・参照・実行依存を整合させ、旧ZIP・旧版・バックアップ・ログ・キャッシュ・組版中間物は現行一式に含めない。再取得困難な有用情報は簡潔に保存し、数学的内容や検証可能性を固定容量へ合わせて削らない。Git履歴の改変は行わない。

GitHub管理開始済みなので、このrepoの **mainを正本** とし、区切りごとに追加承諾なく通常コミットとpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。他者・並行変更を保持し、force pushとGitHub Actionsの追加・起動はしない。Libraryへの定常二重保存やZIP作成は不要。push不能時の緊急保存または別途指示時のみLibraryを使える。既存Library資料は明示指示なく削除しない。GitHub移行前の研究では区切りごとに最新bundleとPDFを承諾なくLibraryへ保存し、移行時は有効な内容と再現資産の反映を確認してからmainを正本にする。PDFはGitで原則追跡しない。

保存前に必要な検算・組版・参照・欠落を可能な範囲で確認する。research-hubのlatexmk・VS Code設定を参照し、原稿移動時はinput・文献・README・方針・ビルド/エディタ参照を一緒に直す。生成、証明検証、計算、組版、GitHub反映、Library保存、hub更新は別の状態として、実際に確認したことだけ報告する。

**研究の区切りには、まず対象repoの原稿・ノート・方針・READMEを更新してmainへ保存し、その結果に基づきresearch-hubの該当項目も更新する。** hubの最新READMEとAGENTS.mdを読み、他研究・並行変更を保持して通常コミットでmainへ反映する。対象は主要到達点・確実性・未解決の核心・次の一手・依存・正本/再開先・実際の確認日で、詳細todo・証明・履歴は重複させない。実質的変化がなければ日付だけを更新しない。対象保存とhub更新の成否を別々に確認し、hubが更新できなければ成果を保存して未反映内容と理由を報告する。対象repoのAGENTS.mdにもこの保存方針とhub義務を具体的に保持する。
