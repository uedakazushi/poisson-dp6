# Poisson structures on degree-six del Pezzo varieties

2026-12-08 / v0.42（P²×P²は少なくとも七十四成分、一般横断二重は八成分、共通像九族・最小対角切片・零を含む半単純留数を全帰属）

**再開：** [研究方針](00_research_plan.md) → [AGENTS.md](AGENTS.md) → [研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)。

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を分類する。**最優先目標はP²×P²の完全分類。現在認定した成分は少なくとも七十四で、全体の尽性は未証明である。** 全rank2点と、一方の純粋零曲線が被約既約である全構造の帰属は証明済み。一般rank2成分は正確に八つで、既知の一般rank4成分は六十六である。

**少なくとも一方の純粋零曲線が滑らかな二次曲線＋直線である全Poisson構造を、認定済み成分へ帰属した。** 直線は割線・接線の双方を含み、Poisson階数、射影モノドロミー、水平残余の重複度、初期ゲージ次数に追加仮定はない（thm:product-conic-line-pure-exhaustive）。被約既約な純粋三次式と全rank2の既証結果を合わせると、未分類点が存在する場合、その一般階数は四で、両純粋三次式はそれぞれ **零または三つの一次式の積（重複を許す）** に限られる（cor:product-conic-line-refined-remainder）。

接線sourceの最後の三入力(e,d)=(2,1)、u=0,1,3は、一次ℓの四標準型から全64混合係数と全10第二純粋係数を解き、それぞれJ、H_x、不存在と決定した。u=0は滑らかな純粋三次式へのPoisson変形と全局所次元から、u=1は一次行列式構成との全六係数同定から全帰属を得る。これで定数Q、一次Q、定数ℓと合わせ、接線付き水平二次曲線の全十六必要入力を尽くした。既証の全非自明モノドロミー、被約既約水平残余、三直線・重複線の分類と合わせた結論である。七十四成分の下界、一般横断二重構造を持つ八成分、SNC尽性、全rank2、局所通常交叉・tacnode、および他の次数6模型の成果は保持する。

**三角形純粋成分の全対数型を帰属：** A=abの全64混合係数＋全10第二pure係数は、十個のsl3行列方程式と八個の三次式へ必要十分に還元される。全境界で対数的な型は可換な二行列M0,M1と不変三次式に一致し、可換二平面の五型・全一生成元Jordan型を尽くして **S∪Z_TT∪Z_TCへ全帰属**した（thm:product-triangle-log-exhaustive）。B=0、非半単純行列、低いPoisson階数も含む。共通像・共通核の型は三角形への同時Cartan変形、正則冪零型は滑らかな二次曲線と割線への変形で処理する。証明は [全対数型の帰属](papers/sections/product_triangle_log_membership.tex)。非対数型では三境界の係数が冪零行列束を張り、一次元二型・二次元五型へ還元済みである。一境界だけ非対数的な場合は下記の通り全帰属し、複数非対数境界の全整合条件が残る（[三角形の有限接続系](papers/sections/product_triangle_pure_reduction.tex)）。行列束の基底変更係数と双因子間の純粋係数比を保持する。

**両純粋成分零・混合階数三を全帰属：** 一般Poisson階数四の全構造を覆う八正常族は、支持を変形して全てSS型の共通閉包へ入る。当該被約層は十五次元既約で、滑らかな十五次元SS層が稠密である（thm:product-puremixed-three-common-closure）。SS型は新しい二つの十七次元成分F3,F4の双方に入り、閉性から **八族の全点がF3∩F4に属する**（cor:product-puremixed-three-membership）。証明は [全正常族の変形と帰属](papers/sections/product_puremixed_degeneration.tex)。一般SS点の全局所環は `C[[t1,…,t16,r,s]]/(rs)` で、通過する全成分はF3とF4の二つだけである。局所交叉の次元は16であり、十五次元の純混合層と同一視しない。純混合階数四以上、および一方だけの純粋成分が零となる残余三直線型の全分類は未完である。

pure零・mixed≤3・一般rank4の被約局所閉層は、正確に二つの既約成分（16次元のCartan側、15次元のSS側）を持つ（cor:product-puremixed-lowrank-components）。これは全Poisson概型の成分数と区別する。

**二重直線の正則冪零境界を全帰属：** A=a、M2=N、M3=H、m7≠0を定数変換で規格化した全Jacobi切片は C[u,v,w]/(x²y,xy²)、x=u+3v、y=4u−12v+9w²である。全閉点は二正常族ρ_r^±へ移り、負符号族は全C、正符号族は全J、共通点ρ0はJ∩Cへ帰属する。m7=0の全閉点は五正常族で尽くされ、帰属先は順に **Y_y^triangle、L_TC、G_x、B_x、C** である。第四族は全(k,t)の二次Poisson変形Ξを作り、全族の左支持が固定四次元空間に含まれること、17次元滑らか認証点、一般支持の固有値比較から全B_xへ帰属させる（prop:product-doubleline-triangular-fourth-membership）。第五族は全(k,t)の三次Poisson変形を作り、その像がCの滑らかな17次元点を通ることと既約性・閉性で全Cへ帰属させる（prop:product-doubleline-triangular-fifth-membership）。これで正則冪零正常化の開閉両切片の全閉点帰属が完了した。境界像が最小冪零のみの場合は下記の五入力へ還元したが、その全補完の帰属と全対数枝の尽性は別課題である。固定pure切片の埋込み構造を全Poisson局所環と同一視しない。証明は [正則冪零開切片](papers/sections/product_doubleline_regular.tex) と [三角閉切片の全帰属](papers/sections/product_doubleline_triangular.tex)。

**三角形の全一境界型を帰属：** A=abで少なくとも二境界が対数的なら、U=aA0+P+bQ、V=bHの全係数系へ必要十分に還元される。境界行列束が二次元、正則冪零を含む場合に加え、最小冪零一次元型も全て解いた。比例するP,Qが共に非零ならrank2となることを示し、rank4ではP=E01,Q=0へ帰着する。grading行列の半単純な全特殊値と非半単純二型を保持し、後者は実Poisson変形でF3へ帰属する。**第二pureの非零性・混合階数・半単純性の追加仮定なしに、全一境界型の成分帰属が完了した。** 証明は [全一境界型の尽性](papers/sections/product_triangle_minimal_exhaustion.tex)（thm:product-triangle-one-boundary-complete）。複数境界が非対数的な場合は未完である。

**最小冪零境界の二つの十六次元成分：** ω_t=(ab,−c(at+c),−2atd−cd+c,−bc,0,−tcd) と因子交換の群・尺度掃引閉包をO_y^triangle,O_x^triangleとする。一般mixed3・rank4・両pure三角形であり、3ω_2で全Jacobi微分68・実族微分16、整数JD=0、mod101小行列式23/56を認証した。非Lie支持のLie包絡は4次元で、正則冪零型Y^triangleの5次元と異なる。全既存成分との相異性も証明済みである。証明は [最小冪零境界の二成分](papers/sections/product_triangle_one_boundary.tex)（thm:product-triangle-minimal-components）。一般の滑らかさに加え、下記でt=1/2,1の全局所環を決定する。t=0の全局所表示・被約三枝・平方零元は下記を参照。

**両pureを零に固定した部分概型P0：** 少なくとも四成分M、P0_2、P0_4、P0_8があり、次元は19、16、16、9、一般mixedは8、2、4、8である。Mは既知の全Poisson成分で、全体がP0に含まれる。初期点で固定pure零Jacobi45・実族19、minor82/95を認証した。Cartan掃引・F4のu=v=0掃引・双対Casimirの軌道閉包に関する既存証明、一般SS点の滑らかさ16とCasimir点の滑らかさ9・固定pure局所剛性も保持する。**この整理は全Poisson成分の総数を増やさない。** P0の尽性は未証明。証明は [固定純粋零部分概型](papers/sections/product_puremixed_components.tex) と [一般支持と中間階数](papers/sections/product_puremixed_support_reduction.tex)。

**純混合の片側aff1⊕aff1支持：** mixed4で左右の少なくとも一方が d=〈a∂a,b∂a,a∂a+b∂b,b(a∂a+b∂b)〉に定数射影共役なら、他方も同じembedded支持となり、全構造はP0_4に入る（thm:product-puremixed-one-sided-affine-support）。任意の相手側32係数を保持したJacobi条件から、相互に可換な二つの共線二平面が強制される。抽象Lie代数の同型だけでは仮定を代用しない。一般支持には括弧像と外積核の必要十分条件を与え、七次元支持の括弧像は必ずsl3全体と証明した。純混合のmixed5・6・7のrank4点は実在し、mixed7の両支持は必ず非Lieとなる。全支持分類は未完である。

**定数二境界切片と共通核成分K^triangle：** A=ab、U=aA0+P、V=bH+Qの全切片を、零・比例・正則冪零・共通像・共通核の全枝を保持して帰属した。新しい交換不変成分K^triangleは16次元、一般mixed4・rank4、両pure三角形、両導来二平面は共通核型である。代表σ=ω_1+c∂b∧∂dでJacobi68・群尺度16、minor92/4を確認した。交差する一次係数M4,M5が非零となる一般二境界型は未完。証明は [定数二境界切片](papers/sections/product_triangle_two_boundaries.tex)。

**混合階数五の二成分と二つの全局所通常交叉：** δ_(1/2)=(a+2c)∂b∧∂d、δ_1=c∂b∧∂dとする。6ω_(1/2)+δ_(1/2)の群尺度軌道閉包P_x^triangleと因子交換P_y^triangleは、相異なる16次元成分、一般mixed5・rank4である。Jacobi68・群尺度16、minor86/81を認証した。r=1/2,1で実二枝の族6ω_(r+u)+vδ_rはPoisson条件uv=0を持ち、全Jacobi67・実node接方向17・群尺度15・像外二次障害から、全完備局所環をC[[t1,…,t15,u,v]]/(uv)と決定した。通過成分は順にO_y^triangle/P_x^triangle、O_y^triangle/K^triangleである。ω_0の全局所表示と被約三枝は下記の通り決定した。全準素分解・冪零層全体は未決。証明は [特殊点の二通常交叉](papers/sections/product_triangle_resonant_crossings.tex)。

**二重直線の最小境界とI_x/I_y：** 正則冪零を含まない境界束M2+bM4を、零・定数最小・一次最小・共通像・共通核の五入力へ還元した。共通核型に全六パラメーターPoisson族を構成し、その掃引閉包I_xと交換I_yを17次元成分と認定した。一般mixed4・rank4、一方pureは二重直線＋別線、他方は被約な共点三直線である。代表(a,1,b+3ac,c,d+4a,2−2c²)でJacobi67・実族17を確認した。共通核入力の全補完は下記の五族分類で完了した。残る入力は別課題である。証明は [二重直線の最小境界](papers/sections/product_doubleline_minimal.tex)。

**正則定数境界からのQ_x^triangle/Q_y^triangle：** A=ab、U=aA0+P+bR、V=bH+QでQが正則冪零となる全切片を解いた。全8係数のRと全10係数のBを保持し、q=0の二直線とq≠0の五軌道へ還元する。新しいQ対は各16次元・mixed5・rank4、全Jacobi68・群尺度16、minor39/98。P対との区別は三境界の法線行列の階数{0,1,2}と{0,1,1}による。残る四軌道も既存定理または実Poisson変形で全帰属する。[全片側アフィン切片](papers/sections/product_triangle_affine_boundaries.tex)。

**共通核の全補完とC_conc：** A=a、U|_(a=0)=E10+bE20の全64混合＋10第二pure係数を解き、零枝を含む五正常族I,C1,C2,S0,S1で全閉点を尽くした。S0/S1は一つの新しい18次元成分C_concに入り、一般mixed8・rank4、両pureは相異なる共点三直線、因子交換不変である。全Jacobi66・実族18、minor4/71。共通核入力は全帰属済み。[全共通核補完](papers/sections/product_doubleline_kernel_completion.tex)。

**共通像の九正常族を全帰属：** A=a、U|a=0=E10+bE12の全補完は、共鳴値と全零枝を保持した九正常族で覆われ、その全点が認定済み成分に属する。O→K_vee、K/K_(1,0)/K_(1,1)→B^triangle、K_2→Jであり、L/N/K_−/K_(1/2)は既知有限和へ帰属する。最後の代表Ξ0=(-1,b+d,c+1,−c,−b−d,−c)には、k=0で正則な実Poisson曲線Γ_kを構成し、k≠0,1,−2の全点をB^triangleの標準族へ全六係数で射影同定した。閉性と因子交換不変性からK_(1,1)の全特殊値も含まれる。この帰属は局所障害解析に依存せず、新成分は加えない。[九正常族](papers/sections/product_doubleline_image_completion.tex)・[八族の帰属](papers/sections/product_doubleline_image_membership.tex)・[最後の実Poisson退化](papers/sections/product_doubleline_image_final.tex)。

**Ξ0の局所次元と二つの形式枝：** 全接空間21、群・尺度軌道15に対し、真の三次初期方程式と実二変数族から全局所次元を17と決定した。横断六変数では `I_+=(z0−z3,z1−z2,z4,z5+2z2²)` と `I_−=(z0+z3,z1+z2,z4,z5−2z2²)` が被約完備環の異なる極小素イデアルであり、双方は同じ大域成分B^triangle上の滑らかな17次元形式枝である。二枝の概型論的交叉は滑らかな15次元。真の四次初項は横断接錐の被約台を三つの二平面と一直線の和へ抑えるが、この上界を全接錐や全枝との等号とはしない。残る枝の尽性・全完備局所環・冪零層は未決。[局所次元と実変形](papers/sections/product_doubleline_image_local.tex)。

**ω0の被約完備局所環・全三枝・特殊な非被約性：** 全接空間22・全局所次元17。群・尺度の13変数を除いた被約完備局所環は、3次元線型錐Gamma0、3×2階数一錐Gamma1、2×2行列式錐×直線Gamma3の和であり、通過成分は正確にO_y^triangle、F3、B^triangle（局所次元16,17,17）である。二次障害に現れた第四錐Gamma2の余分な部分は実際の三次初項で除かれる。全9変数の局所イデアルも有理式で表示し、その商環でD=z0z3−z1z2≠0、D²=0となる元を認定した。被約成分の二者交叉の次元は15,13,16、三重交叉は13。一般に二重となる八成分とは別の、特殊点での非被約性である。全準素分解・冪零層全体は未決。[二次障害](papers/sections/product_triangle_zero_obstruction.tex)・[全三枝と平方零元](papers/sections/product_triangle_zero_lifting.tex)。

**最小定数境界の対角grading切片を全帰属：** Q=E01、A0=−D_t、H=diag(h,k,−h−k)の全切片は、零係数・複数非零係数・全共鳴を含め認定済み成分の和に属する。立方補正f/g/jが非零の三場合は定数二境界または滑らかな二次曲線＋割線へ帰着し、f=g=j=0では全閉点を17の線型パラメーター族で覆う。B^triangle/D^triangle、標準Casimir K_s、Q_y^triangle、P_y^triangleへの全係数同定と、四つの実conic変形を用いる。17は切片被覆の族数であり、新成分数ではない。t=0,1の非対角H、非半単純grading、一般二境界の尽性は残る。[最小定数境界の二成分](papers/sections/product_triangle_minimal_affine.tex)・[全対角切片の帰属](papers/sections/product_triangle_minimal_diagonal.tex)。

**零境界アフィン切片の全半単純留数を帰属：** A=a、U|a=0=0、M6=M7=0、D=M0半単純の全構造を帰属した。零行列・重複固有値・全共鳴・B=0を含む。正則半単純の場合の三角形変形に加え、非正則非零ではB=cq(d)、随伴固有値条件が非零枝に判別式(q)=λ²を強制し、第二pure三角形の全一境界型へ帰着する。D=0ではB安定化代数を曲線型で分け、可換対の同時Cartan変形、既存の被約既約／二次曲線型、N^ham/N^dlで全帰属する。非半単純Dおよび最高次M6/M7非零は残る。[正則半単純の場合](papers/sections/product_doubleline_log_affine.tex)・[零を含む全半単純の場合](papers/sections/product_doubleline_log_semisimple.tex)。

**共点三直線・二重直線の二つの十七次元二重成分：** h_dl=〈c∂c,∂d,c∂d〉とし、degP≤3、β∈C、X,Y∈h_dlに対する全十一次元線型族 `Π=P(a)∂a∧∂b+∂b∧(X+aY)+βc∂c∧∂d` を考える。群掃引閉包N_x^dlと因子交換N_y^dlは相異なる17次元成分、一般mixed2・rank4で、一般pureは共点三直線／二重直線＋別線となる。代表 `P=a³+a+1, X=c∂c, Y=(c+1)∂d, β=1` で全Jacobi66・実族17・普遍横断方向付加18・二次障害付加67、mod101小行列式50/4/24/37を認証した。滑らかな掃引族全体の普遍横断方向と非零二次障害により、一般点の全完備局所環は `C[[t1,…,t17,z]]/(z²)` となる。特殊点の全交叉と、この純粋型全体の尽性は未決。[二重直線を持つ一般二重成分](papers/sections/product_doubleline_hamiltonian.tex)。

## P²×P²：少なくとも七十四の既約成分

| 族 | 個数 | アフィン次元 | 一般混合階数 | 一般点の概型構造 |
|---|---:|---:|---:|---|
| 分離S |1|20|0|滑らか |
| C×C, C×T, T×C |3|17|1|滑らか |
| T×T |1|18|2|滑らか |
| 可換放射型N_x,N_y |2|22|2|**横断二重点** |
| 共鳴λ=2、因子交換 |2|20|3|滑らか |
| 共鳴λ=−1、因子交換 |2|16|3|滑らか |
| モノポール構成を含むM |1|19|8|滑らか |
| 標準対角作用K_s、双対対角作用K_vee |2|17|8|滑らか |
| 滑らかな三次曲線を伴う射影型H_x,H_y |2|19|8|滑らか |
| 両純粋成分を持つ階数二型R_△ |1|19|4|滑らか |
| 双一次ネットP_net≅Gr(3,9)のPlücker錐 |1|19|8|滑らか |
| 二次曲線対C |1|17|8|滑らか |
| 二次曲線・三角形型L_CT,L_TC |2|16|2|滑らか |
| 滑らかな純粋三次曲線を二つ持つ三次接続J |1|19|8|滑らか |
| 最小・主冪零affine支持A_MP,A_PM |2|16|2|滑らか |
| 最小・最小冪零支持A_MM（交換不変） |1|16|2|滑らか |
| 半単純・三次元可解支持Q_sr,Q_rs |2|16|3|滑らか |
| 四次元可解支持B_x,B_y |2|17|4|滑らか |
| 二次行列式ブロックD_x,D_y |2|16|4|滑らか |
| ブロックの共鳴成分D_x^res,D_y^res |2|16|3|滑らか |
| 可解な平行移動支持T_x,T_y |2|16|3|滑らか |
| 主冪零方向を持つ可解支持U_x,U_y |2|16|3|滑らか |
| 二次三角ゲージW_1,x/W_1,y/W_2,x/W_2,y |4|16|2|滑らか |
| 三角形の純粋成分を持つV_x,V_y |2|17|4|滑らか |
| 非Lie混合支持を持つY_x,Y_y |2|16|3|滑らか |
| 両純粋曲線が接線型の交換不変成分X |1|15|6|滑らか |
| 一般階数四の二重成分N_x^(4),N_y^(4) |2|15|4|**横断二重点** |
| 共点三直線・Hamilton支持N_x^ham,N_y^ham |2|19|2|**横断二重点** |
| 共点三直線・二重直線N_x^dl,N_y^dl |2|17|2|**横断二重点** |
| 三角形型F3（因子交換不変） |1|17|3|滑らか |
| 三角形型F4（因子交換不変） |1|17|4|滑らか |
| 三角形型の非Lie支持Y_x^triangle,Y_y^triangle |2|16|3|滑らか |
| 一境界非対数・混合階数四Y_x^(triangle,4),Y_y^(triangle,4) |2|16|4|滑らか |
| 一境界非対数・Lie支持L_x^triangle,L_y^triangle |2|16|4|滑らか |
| 二重直線・共点三直線型G_x,G_y |2|18|4|滑らか |
| 最小冪零境界・非Lie支持O_x^triangle,O_y^triangle |2|16|3|滑らか |
| 両導来共通核K^triangle（因子交換不変） |1|16|4|滑らか |
| 正則定数境界Q_x^triangle/Q_y^triangle |2|16|5|滑らか |
| 共点三直線C_conc（因子交換不変） |1|18|8|滑らか |
| 混合階数五P_x^triangle,P_y^triangle |2|16|5|滑らか |
| 二重直線最小境界I_x,I_y |2|17|4|滑らか |
| 最小定数境界B^triangle（交換不変） |1|17|5|滑らか |
| 共鳴最小定数境界D^triangle（交換不変） |1|16|5|滑らか |

Cは滑らかな二次曲線と割線、Tは三角形。Sと最初の四つの混合成分が**SNC log symplectic軌跡の閉包を尽くす**。七十四成分全体の尽性は未証明。混合階数はsl3⊗sl3の8×8係数行列の階数で、多様体上の点ごとの階数と異なる。**全Poisson概型の一般階数二成分は、N_x,N_y、四つの共鳴型E、R_△、P_netの八つで尽くされる。** 残る既知六十六成分の一般階数は四であり、両純粋三次式がそれぞれ三一次式の積または零となる非SNC部分の尽性が主課題である。これはrank≤2閉部分概型自体の成分数を八とする主張ではない。N_x,N_y、N_x^(4),N_y^(4)、N_x^ham,N_y^ham、N_x^dl,N_y^dlの計八成分は一般横断二重構造を持ち、残る六十六成分は全Poisson概型の一般点で滑らかである。次元別には22×2、20×3、19×8、18×4、17×17、16×37、15×3となり、16次元以上は七十一成分である。

**二重直線・共点三直線型の十八次元二成分：** G_xは五パラメーターの三角族τ(σ,α,κ,κ,0,γ,δ)のG×C*掃引閉包で、G_yは因子交換である。点(σ,α,κ,γ,δ)=(3,1,2,4,5)で全Jacobi階数66・実族微分18、小行列式78/97 mod101を厳密QQ計算とJD=0で認証した。一般mixed4・rank4・全概型で一般滑らか。G_xの第一pureは非被約二重線＋別線という閉条件を持ち、一般第二pureは被約共点三直線であるため交換族とは異なる。既存18次元Z_TTともmixed階数で異なる。証明は thm:product-doubleline-triangular-components。

**両純粋三角形・非Lie支持の二つの十六次元成分：** 六係数を `π_t=(ab,2tac+d−c²,tad−cd,−bc,−2bd,−tcd)` とする。全tで大域Poisson構造であり、Pfaffianは `bd(2tac−c²+2d)` となる。t≠0ではmixed3で、左支持は〈a∂a,b∂b,∂a〉というLie代数、右支持は〈diag(−1,1,0),diag(1,0,−1),E01+E12〉という非Lie空間である。G×C*による全t族の掃引閉包をY_y^triangle、因子交換をY_x^triangleとする。t=3で全JacobiのQQ階数68・実族(t＋群作用＋スカラー)微分のQQ階数16、非零mod101小行列式24/52、整数JD=0を認証し、全概型で滑らかな十六次元点と二成分性を得た。G軌道だけの次元は14であり、スカラーを加えると15、t方向を加えると16となる。既存Y_x/Y_yとは両pureが三一次式の積という閉条件で、他の同次元mixed3成分とは支持のLie閉性または一般Poisson階数で区別する。証明は [三角形と非Lie支持の二成分](papers/sections/product_triangle_nonlie_components.tex)（thm:product-triangle-nonlie-components）。一境界の非対数枝からの成分構成であり、全非対数型の尽性は未完である。

**三角形型の二つの十七次元成分F3/F4：** E_x=a∂a+b∂b、E_y=c∂c+d∂dとし、π0=(λac+μbd)∂a∧∂c+κE_x∧E_y、Δx=ab∂a∧∂b+bc∂b∧∂c、Δy=cd∂c∧∂d−ad∂a∧∂d、Θ=(bE_x)∧(dE_y)と置く。全六パラメーター族Π=π0+uΔx+vΔy+wΘのJacobiイデアルは正確に `(w(u−v))` である。w=0の掃引閉包F3とu=vの掃引閉包F4は、全Jacobi微分67・実族微分17の相補証明書から各十七次元成分となる。一般mixed3/4、一般rank4、一般の両pureは三角形であり、双方とも因子交換で保たれる。SS点π0(2,3,5)では全Jacobi66、実node族の接方向18、二次障害添加67を厳密認証した。実node族から得るイデアル包含と非零二次障害により、全完備局所環を `C[[t1,…,t16,r,s]]/(rs)` と決定する。これは二次接錐だけからの推測ではない。証明は [SS点と二成分の全局所環](papers/sections/product_puremixed_ss.tex)（thm:product-puremixed-ss-components）。全ての特殊SS点やF3∩F4の全体の概型構造はまだ決定していない。

**共点三直線・Hamilton支持の二つの十九次元二重成分：** 五次元のアフィンHamilton場のLie代数をh_hamとする。degP≤3、β∈C、X,Y∈h_hamに対して `Π=P(a)∂a∧∂b+∂b∧(X+aY)+β∂c∧∂d` は全十五パラメーターでPoissonであり、X,Yの可換性は不要である。そのG掃引閉包N_x^hamと因子交換N_y^hamは相異なる十九次元成分、一般mixed2・rank4となる。一般の純粋零曲線は共点三直線／三重直線。代表 `P=a(a−1), β=1, X=d∂c+2c∂d, Y=(c+d+1)∂c+(c−d)∂d` で全Jacobi階数64、族・群作用微分19、横断方向添加20、二次障害添加65を厳密QQ階数とmod101小行列式13/4/89/9で認証した。族全体で定義され、稠密開集合で横断的な一次変形εが存在し、非零二次障害と合わせ、稠密開集合の全完備局所環は `C[[t1,…,t19,z]]/(z²)` となる。一点の接空間だけによる一般非被約性の推測ではない。証明は [共点三直線・Hamilton支持の節](papers/sections/product_concurrent_hamiltonian.tex)（thm:product-concurrent-hamiltonian-components）。共点三直線を持つ全構造の尽性は主張しない。

**一般階数四の二つの十五次元横断二重成分：** f=b−a²とし、六係数を ζ_x=(f,−c+ad,−2d,1−3ac+bd,c−3ad,2d²) とする。G軌道の閉包N_x^(4)とその因子交換N_y^(4)は相異なる十五次元成分で、一般mixed4・rank4。全Jacobi微分の階数68、実G軌道の階数15、軌道に独立な接方向を加えた階数16、全Jacobi微分にその方向の二次障害を加えた階数69を、厳密QQ計算とmod101の非零小行列式91/4/37/10で認証した。全Poisson概型の代表点での完備局所環は `C[[t1,…,t15,z]]/(z²)` であり、通過する被約既約成分はそれぞれ一つだけである。Pfaffianは(c+ad)²−2d。全形式的局所環と成分性・相異性の証明は [零付値・定数水平直線の節](papers/sections/product_trivial_tangent_constant_line_zero.tex)（thm:product-rankfour-double-components）。同じ十五次元のXは一般mixed6なので、これら二成分と異なる。

**十五次元の交換不変成分X：** 接線sourceの位数二・二重水平線を全係数で調べると、第一純粋成分b−a²、第二純粋成分c²/2−4dを持つ点ξが現れる。混合係数は u=(c/2+2a, ac+3d/2+b)、v=(2ac+d+6b, bc+2ad) である。Pfaffianは3(ac+d+2b)²/2、同次退化因子は第一・第二の無限遠直線と二重の(1,1)因子。全Jacobi微分69と実軌道微分15の相補性、整数JD=0とmod101で33/80の非零小行列式から、全概型の滑らかな十五次元点と成分性を得る。一般mixed6・rank4で、両純粋曲線は滑らかな二次曲線と接線の和。因子交換は同じ成分を保つため、追加される成分は一つである（thm:product-double-flag-component）。 全安定化群はGaで、開軌道はG/Ga。A=a、F=b−a²、T=c+4a、H=ac+d+2bによる多項式座標変換で、非零括弧は{A,F}=F、{A,T}=T/2、{A,H}=3H/2、{F,T}=Hとなる。従って標準代表ξを定義するP²×P²のアフィンチャートA⁴は、四次元可解Lie代数の線型Lie–Poisson空間と同型である（prop:product-double-flag-linear-model）。この非線型変換を積の射影自己同型とはみなさない。

**移動射影子からの二つの十六次元成分：** Y_xの整数代表は、h_x=a∂a−b∂bとして `2(ab−1)∂ab−3cd∂cd+h_x∧(3c∂c+d∂d)+2∂b∧c∂d−(a²∂a+(ab−2)∂b)∧∂d`。Y_yは因子交換であり、双方G×C*の軌道閉包である。全Jacobi微分Jの68次小行列式と実際の軌道・スカラー微分Dの16次小行列式、整数等式JD=0から、全概型の滑らかな16次元点と成分性を得る。左支持は〈a∂a−b∂b, ∂b, a²∂a+(ab−2)∂b〉で、後二者の括弧a∂bを含まない。この非Lie性により既存の同次元・同階数成分と区別する。純粋曲線は第一が二次曲線＋割線、第二が三角形。射影モノドロミーは位数二で、非定数の一次水平射影を持つ。これら二成分も有限モノドロミーの全分類に必要である。

**二次曲線と割線を持つ四つの十六次元成分：** A_MP/A_PMでは混合支持の導来直線が最小冪零／主冪零、Q_sr/Q_rsでは支持がsl2／三次元可解代数となる。各対は因子交換で入れ替わる。全てG×C*の一軌道の閉包で、全Jacobi微分の階数68・軌道微分の階数16を整数恒等式と非零小行列式から認定した。Qには両側の割線を接線へ移す一次Poisson族q_tがあり、接線点q_0も滑らか16次元で、軌道は15次元である。純粋曲線の型だけでは成分を識別できないことを示す。証明は thm:product-affine-secant-components、thm:product-conic-log-components。

**最小・最小冪零支持の交換不変成分：** μ_p,z=(ab−1)∂ab+(cd+z)∂cd+h_x∧h_y+p∂a∧∂d は全パラメーターでPoissonで、pz≠0は一つのG軌道である。そのG×C*軌道閉包A_MMは16次元・一般mixed2・rank4の成分で、全Poisson概型の一般点は滑らか（thm:product-minimal-minimal-component）。両側の支持の導来直線は最小冪零であり、A_MP/A_PMや他の既知成分と異なる。Pfaffianは(ab−1)(cd+z)−pbc、両pureは一般に二次曲線と割線。68/16証明書・支持・因子交換不変性はaffine_secant節と同checkerに収める。

**四次元可解支持の二つの十七次元成分：** B_x/B_yは混合rank4で、左右の支持の導来代数はともにHeisenberg代数である。その中心による商上の作用の固有値が相異なるか重なるかによって二成分を区別する。全Jacobi微分67・G×C*軌道微分17を認証した。混合rank2の滑らかな境界も明示する。一般退化因子の双次数はB_xが(1,0)+(2,3)、B_yが(0,1)+(3,2)。B_xには原始有理ゲージの次数が四となる表示があり、既約純粋三次曲線での次数三以下という制約は可約型へ移せない。

**非対数的なブロックと三次元可解支持の八成分：** D_x/D_yは混合rank4・G軌道14次元の族、D_x^res/D_y^resは混合rank3・G軌道15次元の共鳴族で、全て16次元成分である。二パラメーター表示のJacobi条件は正確に `(2r+1)k=0`。交点 `2π_{−1/2,0}` で全Jacobiの階数67、実族の接空間17、交差二次障害の添加後の階数68を認証し、全完備局所環を `C[[z1,…,z15,u,v]]/(uv)` と決定した。その点を通る局所枝は二つだけで、交叉は滑らかな15次元である。T_x/T_yとU_x/U_yは左右がともに三次元可解支持を持つ16次元成分で、一般mixed3。Tの退化因子の双次数は(1,0)+(0,1)+(2,2)、U_xは(0,1)+(1,1)+(2,1)で、U_yはその交換である。支持の共通完全旗と因子次数の閉条件で全八成分を既出成分から区別する。

**二次三角ゲージと三角形型の六成分：** W_1,x/W_1,y/W_2,x/W_2,yは各16次元・一般mixed2で、両支持の導来直線は最小冪零型となる。次数j=1,2は二次曲線側の支持のトレース不変量2/j²で区別する（thm:product-quadratic-block-components）。V_x/V_yは各17次元・一般mixed4で、G×C*の稠密開軌道を持つ（thm:product-triangle-four-components）。全六成分で一般Poisson階数は四、一般点の全概型は滑らかである。二次曲線と割線／三角形という純粋曲線型の順序、混合階数、支持の冪零型とトレース不変量により、相互および既出成分から区別する。

**平方に複数の固有値を持つモノドロミーの全帰属：** 第一純粋曲線が滑らかな二次曲線と直線の和で、T²に少なくとも二つの異なる固有値があれば、割線型・接線型の双方で全ての階数四構造は既知成分に入る（cor:product-conic-line-multiple-square-eigenvalues）。射影diag(1,λ,λ)、λ²≠1の半単純ブロックは、割線型ではZ_CT∪D_x∪W_1,x∪W_2,x、接線型ではZ_CT∪D_x∪W_1,xで尽くされる。水平二次式の平方・非平方の双方を含み、初期ゲージ次数の仮定は不要。非自明二次元Jordanブロック1⊕λJ2、λ²≠1も両source型で全てC-logとなり、Z_CTに帰属する。固有値が符号だけ異なる半単純ブロックも、Tの単純スペクトルから既証C-log分類へ入る。非半単純な場合、この条件を「T²が非スカラー」と言い換えてはいけない。平方が単一固有値となる非半単純三型も、下記の定数中心化環と局所Fuchs計算で全帰属を証明した。

**半単純対称性切片の全閉点の帰属：** A=ab−1、[h_x+h_y,π]=0を満たす全Poisson閉点を、二十個の既知成分の和集合へ帰属させた（cor:product-semisimple-slice-exhaustive）。二辺非零の七型に加え、一辺非零を十本、両辺零を二十族で覆う。元28式からの消去は非零定数だけを用い、残余理想をQQ上で厳密照合した。全族のJacobi恒等式、net・行列式表示、射影座標同値、対数的正常形と既知の唯一の滑らかな通過成分により、特殊パラメーターも含めて全帰属を証明した。零辺の一族が新成分A_MMを与える。これは固定した半単純対称性切片の閉点分類であり、対称性を持たない構造や切片自体の非被約構造の尽性とは区別する。

**冪単モノドロミーと非対数接線点の全局所環：** 非自明J2⊕1かつ水平残余が相異なる三直線なら、非対数rank4は接線型の一つのG×C*軌道で尽くされ、割線型では空である（cor:product-unipotent-squarefree-nonlog-normalform）。pencil補題、二定数線の全式、最後の012型の全十六代表から証明した。代表点τは二つの明示Poisson変形によりW_1,x∩W_2,xへ入り、その全完備局所環は `C[[z1,…,z15,u,v]]/(v(v−u²))`（thm:product-unipotent-tacnode）。局所枝は正確にこの二つの滑らかな16次元成分で、十五の軌道方向に横断して二次の接触を持つ。全局所環は被約だが、二枝の概型的交叉は `C[[z1,…,z15,u]]/(u²)` となる。J67・全接方向17・非零二次障害と、二つの実族の一次jet一致・二次jet差を組み合わせて全局所環を決定した。

**二次曲線に沿う対数分岐の全帰属：** 一方の純粋曲線が二次曲線Cと割線Lの和で、対応する接続がCに沿って対数的なら、全階数四構造は五つの行列標準形で尽くされる。第一因子を固定した向きでは、帰属先はS、Z_CC、Z_CT、L_CT、C、A_PM、B_y、Q_srの和である。例外共鳴r=0,1/4も、明示的なPoisson変形と射影座標変換で処理した。接線型も、三つの共鳴値と非半単純な例外を含めて割線型への明示Poisson変形で尽くした。独立な共通核型はQ_srの接線点となる。非対数的な分岐も、非自明モノドロミーの分類と以下の自明型の各残余分類を合わせて全帰属する。

**二次曲線と直線の全非半単純モノドロミー：** 横断Fuchs接続の冪単モノドロミーの対数は元の正則格子へ延長する。CとLのmeridianがTとT⁻²であることから、水平log(T_u)はP²上の一定冪零行列Nとなり、接続はNの中心化環に入る（prop:product-conic-line-constant-nilpotent）。局所格子の入力はCompoint–Corel2013の既知結果の帰結で、本文では有限商上のJordan分解から直接証明した。J3では中心化環が可換なのでΩ=M dlog fとなり、全てZ_CCへ帰属する（thm:product-regular-unipotent-exhaustive）。J2⊕1では中心化環の捩れ閉一形式の全解から整数共鳴r=±1だけが非対数候補となる。正負双方の全三次式を解き、C-log型またはW_1,x∪W_2,xへ帰属した（cor:product-unipotent-J2-exhaustive）。接線型の非対数部分は全てW_1,x∩W_2,xに入り、二重・三重水平線とB=0を含む。J2⊕(−1)は階数二Fuchs接続の唯一の共鳴を平坦性が消すためC-logとなり、Z_CT∪L_CTへ帰属する（thm:product-signed-jordan-exhaustive）。

**割線sourceの位数二モノドロミーを全帰属：** 第一純粋曲線が滑らかな二次曲線と割線、一般rank4、射影T=diag(1,1,−1)なら、水平残余の重複度・初期ゲージ次数の追加仮定なしで全て認定済み成分に入る（thm:product-order-two-secant-exhaustive）。滑らかな水平二次曲線＋割線は、原始因子のsource次数(0,2),(0,3),(1,2)と水平射影P=vℓへ還元した後、最後のrank2直線束を全64混合係数・全10第二pure係数で解いた。この滑らかな水平残余型では、割線sourceの非対数型はD_x^res∪B_y∪Cに入り、接線sourceは全てC-log。三角形は既証の全分類、共点三線と二重線は下の完全微分の障害、三重線は極係数の単項式の不一致で処理した。自明モノドロミーも各水平残余の分類で尽くされ、割線source全体の帰属が確定している。

**位数二の共点三線を移動射影まで全帰属：** 割線sourceの共点三線・二重線は、完全微分dw=ω_A/rと非零留数の不適合によりC-logである。接線sourceの共点三線では、原始行ℓ,mからΦ=λℓ(m²+κf^(2r)ℓ²)を得て、余因子の付値と最高次数比較によりr=1/2、degℓ=0,1だけを残す。degℓ=1は標準行対ℓ=(1,a,0), m=(a,a²−b/2,1)の全64係数を解いてCの一軌道へ同定した。degℓ=0は二つの線型ブロックの全16平行移動係数を解き、D_x^res/B_yへ全帰属する。従って接線の共点三線の非対数型はD_x^res∪B_y∪C、水平射影のL極次数は二以下である（thm:product-order-two-tangent-concurrent-exhaustive）。射影の定数性や初期ゲージ次数は仮定していない。

**接線sourceの位数二を全帰属：** Φ=λℓm²の定数原始行の全分岐に加え、degℓ=degm=1も全てCへ帰属した（thm:product-order-two-both-linear-exhaustive）。f=b−a²に沿う非対数極係数Qは、Q=−(λ/r)(ℓ_C^t×m_C^t)m_Cである。ℓの三標準行と最高次数から得る五入力を全64混合係数で解き、半整数rを1/2に制限する。唯一のG×C*軌道をΠ(1,−1)の射影変換と全六係数で同定した。これで全水平残余型を通じて接線sourceの位数二も尽くす（cor:product-order-two-tangent-exhaustive）。

**二次曲線型の全帰属と未分類範囲：** 割線付き二次曲線pureに続き、接線付き二次曲線pureも全帰属した（thm:product-conic-line-pure-exhaustive）。未知点があれば、両純粋三次式はそれぞれ零または三一次式の積である。非零の場合の零曲線の型は、三角形、相異なる共点三直線、二重直線＋別線、三重直線に限られる（cor:product-conic-line-refined-remainder）。曲線の型に加えて係数比や三角形型のスカラーも保持して次の全係数分類を行う。これらの残余範囲の尽性は未証明であり、72を総成分数とは主張しない。

**自明型の二重水平線を全帰属：** 三次元Smith格子の全整数指数を極係数と比較し、非対数型ではdw=ω_A/r、r∈Z\{0}とΦ=λℓm²、degℓ+2degm≤3を得る。割線sourceでは完全微分の留数零とω_Aの非零留数が矛盾し、対数正常形だけとなって全Z_CTへ入る。接線sourceの定数重複行は全整数を保持したアフィン消去からW_1,x/A_MMへ、定数単純行は両source各八代表の全64混合係数からD_xへ入る。両一次行は、C上に基点を持つ第四代表も含め全て不存在。r=1の重複固有値とr=−1の純粋定数項は保持している（thm:product-trivial-double-exhaustive）。

**接線付き水平二次曲線の全有限入力：** 接線sourceの非対数型ではΦ=κL^αℓq、detQ=cC^uL^(3e−2u)、u=0,1,3,4、d+e+α=3となる。ここでe=degQ、d=degℓ。水平スカラー係数は跡からu/3とu/3−1に決まり、自由整数は不要。e=0は全帰属し、B=0の唯一正常形も実際のPoisson変形で既知成分へ入る。正次数の十六必要入力（prop:product-trivial-tangent-residual-finite-input）は、一次Qの六入力、e≥2・定数ℓの七入力、二次Q・一次ℓの三入力に分け、全て次の通り解決した。「不存在」は当該原始次数を持つ非対数入力が空であることを表す。

| 水平二次形式・直線の次数 | 行列式付値u | 全分類・帰属 | 証明 |
|---|---|---|---|
| e=1、d=0,1,2 | 0 | d=0は不存在、d=1はV_x、d=2はJ | [一次Q・定数行列式](papers/sections/product_trivial_tangent_linear_metric.tex) |
| e=1、d=0,1,2 | 1 | d=0,2は不存在、d=1はH_xの一軌道 | [一次Q・二次曲線行列式](papers/sections/product_trivial_tangent_linear_determinant.tex) |
| d=0、e=2,3 | 0 | e=2はN_x^(4)の開軌道、e=3は不存在 | [零付値の定数ℓ](papers/sections/product_trivial_tangent_constant_line_zero.tex) |
| d=0、e=2,3 | 1 | e=2はT_x、e=3は不存在 | [奇数付値の定数ℓ](papers/sections/product_trivial_tangent_constant_line.tex) |
| d=0、e=2,3 | 3 | 両次数とも不存在 | [奇数付値の定数ℓ](papers/sections/product_trivial_tangent_constant_line.tex) |
| d=0、e=3 | 4 | 全正常族がH_x | [付値四の定数ℓ](papers/sections/product_trivial_tangent_constant_line_four.tex) |
| e=2、d=1 | 0 | 階数三のℓを持つ一パラメーター族に尽くされ、全てJ | [二次Q・付値零](papers/sections/product_trivial_tangent_quadratic_zero.tex) |
| e=2、d=1 | 1 | 階数三のℓを持つk≠0の全正常族がH_x | [二次Q・付値一](papers/sections/product_trivial_tangent_quadratic_one.tex) |
| e=2、d=1 | 3 | 全四標準行で不存在 | [二次Q・付値三](papers/sections/product_trivial_tangent_quadratic_three.tex) |

**二次Q・一次ℓの三入力の証明：** [共通還元](papers/sections/product_trivial_tangent_quadratic_metric.tex)では一次ℓの四型を被覆し、水平式の後にPfaffianのℓ可除性が線型となることを証明する。二つの基点型は、可除性がu=2を要求するため、今回のu=0,1,3では排除される。残る階数三型と接点型は、それぞれ19・22係数の全Jacobiイデアルで解く。u=0ではh=0の点を滑らかな第一pureを持つPoisson族へ動かし、全Jacobi微分のQQ階数65・mod101の65次minor45とdimJ=19から唯一の通過成分がJであることを示す。正常族の像の閉包の既約性により全hがJへ入る。ここで全hの同一軌道性や滑らかさは仮定しない。u=1では一次行列D_k=[[-a,−b,b],[1,0,bk−a],[0,1,−ak]]、detD_k=b−a²から全六係数をH_xへ同定する。u=3は階数三型で二次形式が完全平方となり、接点型でもadjQ(0,1)の第一行が全Jacobiイデアル上で消えるため、非退化二次曲線は存在しない。全パラメーターと特殊枝を保持している。

**自明型の水平三直線と三重線：** 被約な三直線は共点・非共点を合わせてS∪H_x∪Z_CT∪D_x∪W_1,x∪W_2,xへ全帰属した（cor:product-trivial-reduced-lines-exhaustive）。三重線は局所の三乗極と混合極の単項式の不一致からC-logとなり、Ω=diag(0,n,−n)dlog f、n∈Z、B=κ∂cd、κ≠0という全正常形を得た。割線・接線sourceとも全てZ_CCへ入る（thm:product-trivial-triple-line-exhaustive）。二重線＋別線は thm:product-trivial-double-exhaustive で別に尽くす。

**一次水平二次形式の全分類と滑らかな点：** 接線source・自明型の(u,e,d)=(0,1,1)は、実際のPoisson変形と射影座標変換によりV_xへ帰属する点に尽くされる。全Jacobi微分のQQ階数67とdimV_x=17から、全概型の滑らかな17次元点で通過成分はV_xだけである（prop:product-tangent-degree-one-V-boundary）。(0,1,2)のh族は全hが同じG軌道に属し、滑らかな第一pureを持つPoisson変形により全てJへ帰属する。全Jacobi微分の階数65とdimJ=19から、全hで全概型の滑らかな19次元点となり、唯一の通過成分はJである。実G軌道は16次元、mixed6（prop:product-tangent-degree-two-J-family）。(1,1,1)の唯一正常形も、一次行列式の余因子表示による全六係数同定からH_xに入り、全概型の滑らかな19次元点である。一次Qの全正常化と全係数の消去により、これら以外のe=1入力は存在しない。

**自明型の滑らかな二次曲線残余：** 割線sourceで水平残余が二次曲線＋接線ならS、接線sourceで二次曲線＋割線ならZ_CCへ全帰属する。割線sourceの二次曲線＋割線残余も、原始接線枠の行次数和≤9から四入力へ絞り、全て尽くした（thm:product-trivial-secant-conic-exhaustive）。正指数二型はA_MM/B_x/H_x、零指数k2はH_x∪T_x∪D_y^resへ入る。最後の零指数k3では、定数ℓの(0,2,4)はB_xの一軌道、(0,3,3)は不存在。定数Qの四配分は直交支持から因子交換後のC-log分類へ入る。一次Qの三配分(1,1,4),(1,2,3),(2,2,3)は、それぞれV_x,J,J。最後の(1,3,3)は、接線比の対数微分・C*の単元・一次行列式の全比較によって半単純切片のJ型へ全帰属する。十配分全ての実現を主張するものではなく、各配分の帰属と不存在を区別する。

**被約既約な水平残余の全帰属：** 非零混合接続の次数表では、次数二の一行はH_x、他の一行は不存在、次数四はV_x∪B_x、次数三の一次水平点は全Jである。最後の次数三・detN=C³L³・両境界Smith(0,1,2)・L像が滑らかな入力も不存在と証明した（thm:product-integral-cubic-point-exclusion）。L上の階数一分解が二次元の定数核を与える一方、そこから得る二次列で二境界の接線条件を満たす空間は節点型で次元零、尖点型で次元一となり矛盾する。滑らかな残余も合わせ、第一pureが二次曲線＋直線で水平残余が被約既約なら全てS∪H_x∪V_x∪B_x∪Jに属する（cor:product-integral-residual-exhaustive）。射影モノドロミー自明は仮定ではなく結論である。水平残余と第二pureの零曲線は区別する。

**一次水平点の全帰属：** 係数階数三ではK=(1,a,b)、B=f(c,d)となり、全64混合係数から割線sourceのG_m×A¹族と接線sourceのA²族を得る。Weierstrass三次接続の多項式退化で各族の一点をJへ入れ、全Jacobi65次小行列式とdimJ=19からその点の全概型での滑らかさを認定し、既約性によって両族全体をJへ帰属した（thm:product-integral-linear-point-fullrank-membership）。係数階数二もsourceごとの三標準行を全係数・両境界スペクトルで調べ、残る二つのG_m×A³族を実際のPoisson退化と同じ局所次元論で全てJへ帰属した（thm:product-integral-pencil-point-exhaustive）。一次点の帰属と、K次数三の別行の不存在証明は独立した手順である。

N_x,N_yの一般点では、全Poisson概型の完備局所環が `C[[t1,…,t22,z]]/(z²)` となる。普遍的な横断一次変形と非零二次障害の両方を用いて証明した。Casimir点では接空間29、全二次障害は消えるが、内在的三次障害は非零。固定双一次因子上で零となる全構造は `adj(N)∈C Q` という八二次式で概型として記述する。

K_sとK_veeの一般退化因子は三つの(1,1)因子で、各因子の行列階数は前者で2、後者で3。H_yはA=0で全三次形式空間A10を支配する19次元成分、H_xは因子交換。**被約成分H_yのB≠0の部分は滑らかで、BのY0³係数が非零の座標はG_m×Mat3²となる。任意の滑らかな零曲線Eを持つB上の全概型ファイバーは、Pic⁰(E)∖{O_E}上のPGL3_x主束であり、滑らかな既約9次元である。** 余因子一形式 (dD adjD)_0 の変換則で第二因子の座標変更との自然性も証明した。一般の固定Bでは混合rank8の商はPic⁰(E)∖Pic⁰(E)[3]、非零三等分点8個の上はrank7となる。**A=0、Bが滑らか、一般Poisson階数四という条件の下では、全解がH_yに属することも証明した。** Aを自由にすると同じ滑らかなB上にS、P_net、Jの構造も存在する。B=0境界の全記述、特異三次ファイバー、全Poisson概型の交点での滑らかさは未決である。線型行列式表示とPicard群の対応にはBeauvilleの既知定理を用いる。双対Casimir点にはK_vee,H_x,H_yの少なくとも三成分が通る。

**三次接続成分と被約既約純粋成分上の全帰属：** JはMoore行列からの三次ゲージ `N=adj(M_t)M_{−2t}` による19次元成分で、一般混合rank8・点ごとrank4、両純粋零曲線は一般に滑らかで同型である。三次式の勾配による互換な10次元線型族もJに含まれる。**Aの零曲線が被約既約なら全構造はS∪P_net∪H_x∪J、Bの零曲線が被約既約ならS∪P_net∪H_y∪Jに属する。滑らか・節点・尖点の全てで成立する。** 証明は、単純極接続の射影モノドロミー、ゲージ次数1・2・3、他方pureの一意性に加え、節点・尖点の導手補正式 `d+e=9+a−b−ℓ≤9`、二次像の偶数次数障害、双対化一形式の極の比較を用いる。次数三の像は元の曲線と同型な三次埋込みとなり、線型行列式表示と一般化Picard群からJへ帰属する。節点ではPic⁰=G_mの非自明二等分点を除いた全パラメーター、尖点ではPic⁰=G_aの全パラメーターを、明示Weierstrass族と勾配族で覆う。次数三では他方pureも同型な被約既約三次となる。**従って一方pureが零、他方が被約既約、一般rank4なら対応するHに属する。** 全体の完全分類は、両純粋三次式がそれぞれ三一次式の積または零となる範囲で未完成である。

**特異三次の局所証明書：** Weierstrass族と勾配族の節点・尖点各代表で、全Jacobi微分と固定pure微分の階数は65/65である。全Poisson概型はその点で滑らか19次元、pure三次形式への射影は劣沈、固定pureファイバーは滑らか9次元となる。四パラメーター族の普遍Jacobi、正規化上の像、他方pureの型も厳密恒等式で検証する。これは表示した点と各族の稠密開部分の局所結果であり、固定pure上の全概型構造の分類とは区別する。

**一方の純粋成分が零の階数二構造の全帰属：** π=A+R+B、π²=0、A=0なら、B≠0の場合は S∪Z_TC∪Z_TT∪N_y∪E_2,x∪E_−1,x∪R_△ に属し、B=0の場合は Z_TT∪N_x∪N_y∪R_△∪K_s に属する。因子交換でも成立する。Bの零曲線が被約かつ既約（滑らか・節点・尖点）ならR=0である。可約・重複曲線は全共鳴核と定階数変形で処理した。混合rank≥4の場合はA=B=0かつ標準×標準Casimir π_sに限られ、実際の混合rankは8。その葉は(ℓ×ℓ)∖Δ。π_sはK_sとP_netの交点に属する。全放射支持の13次元族h_p⊗h_qはR_△に含まれる。

**両純粋成分を持つ二つの階数二成分：** R_△は反対重みの半単純場に接する11次元の不変切片から得られる19次元有理成分で、一般接葉層は厳密半安定。その長さ1の分解と非局所自由曲線を本文に保持する。一方、P_netは三本の双一次形式から得られる19次元のPlücker錐で、一般の両純粋零曲線は滑らかで互いに同型。接葉層は全偏極で安定、一般葉は次数6 del Pezzo曲面から反標準楕円曲線を除いたものになる。一般G軌道は16次元、有理商次元は3。**少なくとも一方の純粋零曲線が被約既約なら、全てネットに属する。滑らか・節点・尖点を含む。** **さらに安定なら、一方の純粋零曲線が被約である全範囲がネットで尽くされる。** 安定分岐の代数可積分性と有限モノドロミーは被約性なしで成立する。三重直線を持つ安定分岐も全てネットに分類した。両純粋零因子が2L+M（L≠M）となる最後の分岐も、最高次行列の独立・従属・零の三場合を通じて解決した。したがって **両純粋成分非零の安定な階数二構造は、全てP_netに属する。**

**三重直線の完全分類と非被約ネットの局所結果：** 一方の純粋零因子が三重直線で、両純粋成分非零・階数二・接葉層安定なら、全て f=(1+ac,c+ad+b,d−bc) のG作用と非零定数倍に属する。これはネット内だけの分類ではない。最高次行列の従属・共通像・共通核の全分岐を処理した。さらに、両純粋零因子が非被約な安定ネットはG×C*で四代表（三重直線一つ、二重直線＋別の直線が三つ）で尽くされ、全ての点で階数二以下Poisson概型は滑らかな19次元で局所的にネットに一致する。二重直線の三代表の混合階数は8,4,4で、後二つは因子交換される。全Poisson概型の接空間とは区別し、全安定rank2の尽性により、ネット外の安定な双純粋rank2点は存在しない。

**厳密半安定な双純粋rank2の全帰属：** 接大域場が存在する全域は R_△∪Z_TT∪C∪L_CT∪L_TC に含まれる。接葉層の大域切断が一次元ならR_△、二次元なら接葉層はO²で二次元Lie代数作用から来る。可換作用はZ_TT、affine作用のprincipal–principal型はC、principal–minimal型はL_CTまたはL_TC、minimal–minimal型はR_△へ帰属する。

Cはprincipal–principal affine作用の点を滑らかな点として含む17次元成分で、一般の両純粋曲線は二次曲線と割線、混合rank8・点ごとrank4。L_CT,L_TCは各16次元で、一般純粋曲線は二次曲線と割線／三角形、混合rank2・点ごとrank4。これら三成分は、階数二のLie作用の分類だけでは全Poisson変形の成分を判定できないことを示す。

完全な証明と基底は主原稿から読み込む [四次元積の本文](papers/sections/product_classification.tex)。これは独立論文ではなく、主原稿は引き続き `papers/poisson-dp6.tex`。各成分の構成・Jacobi微分・族の微分・非零小行列式は再現コードで検証できる。成分定理と概型構造の文献上の新規性は未確認。

## Fl(3)の完全分類：被約既約成分

| 被約成分 | アフィン次元 | 一般Gaussian階数 | 幾何的表示 |
|---|---:|---:|---|
| R | 13 | 2 | Gr(2,8)のpencil錐 |
| B | 10 | 4 | 二つの平面のpencilの積 |
| P−, P+ | 8,8 | 6 | 各Segre P²×P⁵錐、二次形式×pencil |
| A | 7 | 6 | 正則冪零元を含む二次元affine Lie代数作用の軌道閉包 |

**この五成分で尽くされ、各成分の一般点はPoisson概型で滑らかである。** 証明は主原稿 `thm:flag-complete`。Gaussian階数は8×8反対称行列の階数で、三様体上の双ベクトルの点ごとの階数とは異なる。

- 階数四の支持概型はP²×P²で、階数四以下はR∪Bで尽くされる。
- 零因子を持つ全非零解はP±。Gaussian階数は二次形式の階数の二倍。
- 大域ベクトル場に接する解、零因子のない閉有理形式の分岐を分類した。
- 残る安定な有理第一積分は、両射影のP¹上のガロア被覆と垂直不変因子の次数≤3によりHのpencilに限られる。
- 従って階数八の解は存在せず、階数六では支持の跡直交補空間が常に可換である。

**全Poisson概型は非被約である。** Jacobi idealをI、8×8 PfaffianをPとするとP∈sqrt(I)\I。八つの三次共変式Cは被約台上で消え、15P+tr(bC)∈I。四次斉次部分の有理数線型代数でP∉Iを確認する。冪零指数・成分交叉・埋め込まれた成分の全記述は未了。

Kuster, [arXiv:2503.14446v3](https://arxiv.org/abs/2503.14446v3), Theorem 5.7にはprimitive葉層の三成分R,B,Aが既に記載される。本稿はその尽性定理を入力にせず独立に証明し、零因子を持つ二成分と非被約性を併せて扱う。三族の新規性は主張しない。文献比較・適用範囲と補足記述の点検は本文とノートに記す。

## 他の模型と切断

| 対象 | 現在の結果 | 残ること |
|---|---|---|
| 次数6曲面S6 | Poisson概型はA7 | 商・相対問題は後続課題 |
| (P¹)³ | 八成分、次元13,10,10,10,9,9,9,9。[指定commit](https://github.com/uedakazushi/nc-birat-3folds/blob/6887c8af698515785ae5da06bbb70f0abe75879b/monograph/classification_cube.tex)の尽性・一般正則性を独立監査し8小行列式を再現。固定滑らかな曲面への一意延長 | Jacobi ideal全体の根基性、GIT・量子化は別課題 |
| Fl(3) | 五成分の尽性・非被約性、滑らかな偏極切断への一意延長と特殊二重点 | 成分交叉と冪零構造の詳細、特異切断 |
| P²×P² | 七十四成分、一般横断二重の八成分、SNC尽性、全rank2の帰属・一般rank2八成分の尽性、被約既約または二次曲線＋直線の純粋零曲線を持つ全構造の帰属、Hの全滑らか三次ファイバー | 両純粋三次式が三一次式の積または零である一般rank4型、特異三次・B=0境界と相対概型構造 |

## 再現と確認状態

Python 3.12.16 + SymPy 1.14.0で、ルートから各スクリプトを実行する。四次元積とflagの計算には外部データは不要。cube監査だけは下記の固定commitの入力を用いる。

| コード | 検証内容 |
|---|---|
| `python computations/check_product_doubleline_hamiltonian.py --certificates` | N^dl二成分の全十一次元族・普遍横断方向・大域性、66/17/18/67のQQ階数、50/4/24/37 mod101小行列式。SymPy使用 |
| `python computations/check_product_triangle_minimal_diagonal.py` | 全18式の立方補正三枝、17線型族の完全閉点被覆、K_s/P_y/Q_y全六係数同定、四つの実conic変形。SymPy使用 |
| `python computations/check_product_doubleline_log_semisimple.py` | 非正則半単純の全中心化・全B、随伴固有値と判別式、二つの共鳴正常形、D=0全Jacobiと曲線型安定化。SymPy使用 |
| `python computations/check_product_doubleline_image_local.py --degree 4` | Ξ0の63/15・商六方向、真の二次／三次／四次初項、実二変数族・全大域性・形式枝座標、滑らかな確認点。SymPy使用 |
| `python computations/check_product_doubleline_image_final.py` | Γ0=Ξ0、全kの二段射影同定、九正常族の最後のB^triangle帰属、8Ωの全Jacobi67・minor97 mod101。SymPy使用 |
| `python computations/check_product_triangle_zero_lifting.py` | ω0の62変数の厳密消去、9変数表示、三次障害、全三枝の被約完備環、D≠0/D²=0と交叉の証明を支える恒等式・実族・QQ階数。SymPy使用 |
| `python computations/check_product_doubleline_image_membership.py` | 共通像八族の全帰属、Casimir縮約、B変形、J/二次曲線型への帰属、最後のΞ0単一軌道への正常化・63/15証明書。SymPy使用 |
| `python computations/check_product_triangle_minimal_affine.py --certificates` | B/Dの普遍Jacobi・大域性、67/17・68/16とmixed5の証明書、因子交換・Theta/局所Gamma3同定、対角gradingの18式と元イデアルの等号。全最小Q切片の尽性とは区別する。SymPy使用 |
| `python computations/check_product_doubleline_log_affine.py` | 零境界・最高次零・正則半単純留数の全Jacobi表示、全十B係数、source剪断と三角形への実変形。SymPy使用 |
| `python computations/check_product_triangle_two_boundaries.py --certificates` | 全定数二境界の係数イデアルと全特殊枝の正常化、Kの68/16証明書・交換、一般二境界の六行列・六三次式。SymPy使用 |
| `python computations/check_product_triangle_affine_boundaries.py --certificates` | Q対の68/16・mixed5、全R/Bイデアル、零枝と五軌道、全三境界不変量、実conic変形。SymPy使用 |
| `python computations/check_product_doubleline_kernel_completion.py --certificates` | 全74係数から五正常族への閉点被覆、C_concの66/18・mixed8・交換不変、S0/S1の全帰属。SymPy使用 |
| `python computations/check_product_triangle_zero_obstruction.py` | ω0の62/13・商9、二次障害の四錐、局所次元17。全局所環の認定ではない。SymPy使用 |
| `python computations/check_product_doubleline_image_completion.py` | 共通像の全係数消去・境界保存正常化、九族の閉点被覆、全特殊値と根基等号、普遍Jacobi・大域性。SymPy使用 |
| `python computations/check_product_triangle_resonant_crossings.py --certificates` | P対の68/16・mixed5、二つの実uv=0族、全Jacobi67・実node17・群尺度15・像外二次障害68。SymPy使用 |
| `python computations/check_product_doubleline_minimal.py --certificates` | 最小境界五入力の補助恒等式、I対の全六パラメーターJacobi/Pfaffianと67/17証明書。全補完の尽性は主張しない。SymPy使用 |
| `python computations/check_product_puremixed_support_reduction.py --certificates` | 片側支持の全32係数Jacobi、Mの固定pure零45/19証明書、Casimir二変数族の混合階数表、Mのmixed6/7点・支持。SymPy使用 |
| `python computations/check_flag.py` | Gaussian/Jacobi次元、R,B,P±の微分、延長式、torus固定ideal |
| `python computations/check_support.py` | 階数4支持の全9固定点と接空間・矩形射微分 |
| `python computations/check_affine.py` | 7次元成分、rank6、核、Jacobi微分21・軌道微分7、全作用写像比較とrank1 nilpotent Lie型 |
| `python computations/check_rank6_supports.py` | 可換核五型、局所化ideal等式、principal nilpotentの全軌道表示 |
| `python computations/check_tangent_symmetries.py` | 非正則接ベクトル場二型でのPfaffian ideal包含・二乗包含 |
| `python computations/check_divisorial.py` | adjugate恒等式、放物型の二次形式表示とGaussian恒等式 |
| `python computations/check_cubic_obstruction.py` | 四次重み零行列の階数579/580、15P+tr(bC)の264乗数証明書 |
| `python computations/check_foliation_examples.py` | 代数的可積分だがpencilでないprimitive rank4例、affine型のnon-Kupka点 |
| `python computations/check_product.py --full-model` | 84基底、独立160 Jacobi二次式、2480項、十一の追加成分の証明書、一般二重の二次障害。標準Pythonのみ |
| `python computations/check_product_supports.py` | 混合rank2支持の線形全解表、affine一変数例外、共鳴λ=2,−1の核 |
| `python computations/check_product_puremixed_ss.py` | 六パラメーターのJacobi ideal w(u−v)、二成分の67/17証明書、SS点66/18と非零二次障害、全SSの射影剪断。`--certificates`で非零小行列式を再生成。SymPy使用 |
| `python computations/check_product_puremixed_degeneration.py` | 三つの支持共役、八正常族の全係数Poisson変形、AA→SS変形の行列式・特殊値、SS支持の正規化代数次元。SymPy使用 |
| `python computations/check_product_triangle_nonlie_components.py --certificates` | 両pure三角形の全t族の大域84・Jacobi・Pfaffian、混合階数と左右支持、J68/実族16の厳密QQ階数とmod101小行列式24/52、G14/Gscale15と交換。SymPy使用 |
| `python computations/check_product_doubleline_regular.py` | 全係数開切片xy(x,y)、二正常族、負符号全C・正符号全Jの実pencil、定数両因子同定、全r尺度恒等式、QQ階数と小行列式。`--research-inputs`で共通点の二次障害も再現。SymPy使用 |
| `python computations/check_product_doubleline_triangular.py` | 閉切片の全五正常族、全係数イデアル等号、非零重みの定数変換と帰属、G_x/G_yの66/18証明書・交換相異性。第四族の全B_x帰属を支える二次Poisson変形・固定左支持4・67/17証明書とminor100/52、第五族の全C帰属を支える三次変形・67/17証明書とminor16/69を検証。`--certificates`で小行列式。SymPy使用 |
| `python computations/check_product_triangle_one_boundary.py` | 二次元・正則型と最小冪零共鳴型の全係数分類、六成分の普遍Jacobi/Pf・68/16証明書・Lie包絡、F3への同定。SymPy使用 |
| `python computations/check_product_triangle_minimal.py` | 最小冪零一次元型の全grading、比例二係数、全対角・非半単純係数イデアル、F3への実Poisson変形、全一境界型の尽性。SymPy使用 |
| `python computations/check_product_puremixed_components.py` | 固定pure部分概型の三成分、SS点、Casimir点の64列Jacobiと実族の相補証明書48/16・55/9、指定aff1⊕aff1支持の全16係数分類。`--certificates`で小行列式。SymPy使用 |
| `python computations/check_product_triangle_log_membership.py` | 可換二平面五型・一生成元全Jordan型の三次不変核、四Cartan同時変形、全順序付き係数、正則冪零型の割線変形と非退化性。SymPy使用 |
| `python computations/check_product_concurrent_hamiltonian.py` | 全十五パラメーターのPoisson族と普遍横断一次変形、全84基底、64/19/20/65のQQ階数・mod101小行列式、純粋型・混合階数・Pfaffian。SymPy使用 |
| `python computations/check_product_triangle_pure_reduction.py` | 全64混合＋10第二pure係数のJacobiと十行列・八三次式の恒等的一致、三境界冪零束、五正常空間、全対数型と重み式。複数非対数境界の全解は未完。SymPy使用 |
| `python computations/check_product_puremixed_rankthree.py` | 四支持の中心・括弧・外積核、八正常族の全Jacobi・Pfaffian・混合階数。`--tangent-spaces`で全Jacobiと族・群作用の微分、`--ss-obstruction`でSS代表の横断二次障害を厳密計算。一般SS点の全局所環と八族の全帰属は上記SS・degenerationの二checkerと本文で処理。SymPy使用 |
| `python computations/check_product_double.py` | 任意関数としての普遍横断一次変形の全四恒等式を独立検証 |
| `python computations/check_product_divisor.py` | 全行列変数による余因子・Jacobi・Pfaffian恒等式、Gaussian rank36、monopole resultantと一般族の純粋因子排除 |
| `python computations/check_casimir_obstruction.py` | imJ=対角∧³sl3のQQ前像、全二次障害消失、非零三次障害 |
| `python computations/check_product_casimir_components.py` | K_s/K_veeの普遍括弧・Pfaffian、J/Dの67/17証明書、混合rank8。標準Pythonのみ |
| `python computations/check_product_elliptic.py` | H_yの普遍Jacobiの厳密補間、65/19証明書、射影rank10、トレース不変量と楕円曲線の普遍恒等式。標準Pythonのみ |
| `python computations/check_product_ranktwo.py` | 一般行列P,Qの括弧恒等式、π_sの大域表示とdet=−3、三角形放射型の共鳴核 |
| `python computations/check_product_triangle_ranktwo.py` | R_△の普遍Jacobi・階数二・65/19証明書・因子交換、三角形分岐と共鳴成分への変形。標準Pythonのみ |
| `python computations/check_product_bipure.py` | 固定半単純場の全11次元切片、接大域場・無限小自己同型の次元1。標準Pythonのみ |
| `python computations/check_product_conic_component.py` | C17の四次多項式族、普遍Jacobi・無限小対称性、67/17証明書、mixedrank8。標準Pythonのみ |
| `python computations/check_product_affine_secant_components.py` | A_MP/A_PMとA_MMの全Jacobi・68/16証明書、Pfaffian、最小/主冪零支持、A_MMの交換不変性。標準Pythonのみ |
| `python computations/check_product_borel_secant_components.py` | B_x/B_y17の一次Poisson族、67/17証明書、支持の固有値型、r=0境界と二つの半単純境界の射影座標同値。標準Pythonのみ |
| `python computations/check_product_block_connections.py` | 二次行列式四成分の普遍Jacobi・Pfaffian、68/16証明書、共鳴交点の67/17と非零二次障害。標準Pythonのみ |
| `python computations/check_product_translation_components.py` | 平行移動型二成分の全Jacobi・68/16証明書、可解支持、Pfaffian。標準Pythonのみ |
| `python computations/check_product_weighted_solvable_components.py` | 主冪零方向を持つ可解支持二成分の全Jacobi・68/16証明書、支持とPfaffian因子。標準Pythonのみ |
| `python computations/check_product_quadratic_block_components.py` | W四成分の68/16証明書と支持、両source型の半単純・Jordan二次元ブロックの全係数条件、Z_CT/D/Wへの普遍Poisson変形と座標同値。SymPy使用 |
| `python computations/check_product_triangle_four_components.py` | Vの二成分の普遍一次族、Pfaffian、67/17証明書、G×C*の開軌道と滑らかな境界。標準Pythonのみ |
| `python computations/check_product_tangent_conic_log.py` | 接線C-logの全型・共鳴核と割線への普遍変形、upper Jordan例外の持上げ。SymPy使用 |
| `python computations/check_product_residual_monodromy.py` | 水平三次式の不変核、滑らかな残余三次のSmith四型と極係数。SymPy使用 |
| `python computations/check_product_regular_unipotent.py` | 主冪零中心化環、三次不変核、J3全正常形と割線・接線sourceの普遍SNC変形の全Jacobi・Pfaffian。SymPy使用 |
| `python computations/check_product_nilpotent_centralizer.py` | 捩れ閉一形式の全共鳴、階数一中心化環、正負整数共鳴の全三次条件、W1/W2への普遍変形と射影座標同値。SymPy使用 |
| `python computations/check_product_signed_monodromy.py` | 階数二Fuchs接続の非対数項・唯一の共鳴の消滅、C-log横断ゲージ、符号付きJordanのSNC変形、位数二の射影・判別式恒等式。SymPy使用 |
| `python computations/check_product_order_two_degenerate.py` | Y_x/Y_yの全パラメーターJacobi・ゲージ・射影、68/16の整数相補証明書と支持括弧、水平三角形の全一次中心・定数像。`--certificate`で行・列添字も再生成。SymPy使用 |
| `python computations/check_product_order_two_finite.py` | 位数二の鋭い因子次数、三線型ブロックの全16変数アフィン拡張、B_y/Cへの座標同値。SymPy使用 |
| `python computations/check_product_order_two_linear_pair.py` | 移動一次線のrank3係数型。全64混合係数の消去、非零変数だけをpivotとする全特殊点、割線型Cへの同定と接線型の排除。SymPy使用 |
| `python computations/check_product_order_two_pencil_secant.py` | 割線sourceのrank2直線束の全係数。全非零ρ・全zを保持した消去、全Jacobiイデアル、唯一の対数的族。SymPy使用 |
| `python computations/check_product_order_two_pencil_tangent.py` | 接線sourceの十一代表への全軌道還元、64混合係数と10純粋係数、全イデアル等号、全残余二次式の退化。SymPy使用 |
| `python computations/check_product_order_two_concurrent.py` | 共点三線/二重線の一般極係数とdw=ω_A/r、非定数接線例の水平射影・モノドロミーの局所入力・Cへの全六係数同定。SymPy使用 |
| `python computations/check_product_order_two_nonreduced.py` | 三重線の極係数矛盾、全rの平方ブロック、定数射影の接線共点三線の普遍変形とD_x^res/B_yへの全六係数同定。SymPy使用 |
| `python computations/check_product_trivial_monodromy.py` | 自明共点三線のH_x同定・W交叉族・有理水平座標、三角形原始行の留数線型性、CL行列式の余因子表示と第二pureの一意性。SymPy使用 |
| `python computations/check_product_trivial_conic_residual.py` | 接線二次曲線残余の完全微分と安定化代数、両sourceの有界接線枠恒等式、五付値型、固定枠のアフィン線型性。留数の明示的絞り込みは下記finite checker。SymPy使用 |
| `python computations/check_product_trivial_nonreduced.py` | 任意Smith指数の三乗極の矛盾、三重線の全整数正常形、両sourceのZ_CCへの普遍Poisson変形。SymPy使用 |
| `python computations/check_product_trivial_double_residue.py` | 全Smith指数の二重線極、完全微分の三恒等式、対数正常形とZ_CTへのPoisson変形。SymPy使用 |
| `python computations/check_product_trivial_double_constant_repeated.py` | 定数重複行の全整数共鳴・アフィン拡張・全Jacobiイデアル、W_1,x/A_MMへの変形と六係数同定。SymPy使用 |
| `python computations/check_product_trivial_double_constant_simple.py` | 定数単純行の両source各八代表、全64混合係数、全平坦性/Pfaffianイデアル、D_xへの同定。SymPy使用 |
| `python computations/check_product_trivial_double_both_linear.py` | 両一次行の四代表、r=1を含む極恒等式、基点付き代表の全二分岐と単位イデアル。SymPy使用 |
| `python computations/check_product_trivial_tangent_residual.py` | 接線二次残余の付値・当初の16必要入力、水平式、定数QのB=0正常形、一次Qの二族の全Jacobiと枠、第一例のV_x同定、第二h族のG同値・JへのPoisson変形と滑らかなpure。SymPy使用 |
| `python computations/check_product_trivial_tangent_residual.py --tangent-spaces` | 二例の全Jacobi微分67/65・実G軌道15/16・mixed4/6の厳密QQ階数、非零mod101小行列式、第二例のh方向。帰属と既知成分の次元を合わせて全概型での滑らかさを得る。SymPy使用 |
| `python computations/check_product_trivial_tangent_linear_metric.py` | u=0,e=1の五正常Qの全被覆、全64混合係数、特殊パラメーターを含む全消去、d=0排除・d=1のV_xとd=2のJ。SymPy使用 |
| `python computations/check_product_trivial_tangent_linear_determinant.py` | detQ=cfの一次対称表示、平坦性の三枝、次数二以下の全原始行、唯一正常形とH_xの全六係数同定、65次minor。SymPy使用 |
| `python computations/check_product_trivial_tangent_constant_line.py` | 定数ℓの階数一因子分解、奇数付値の全水平式・平坦性・第二pure、u=1,e=2のT_x同定と他の奇数入力の排除。SymPy使用 |
| `python computations/check_product_trivial_tangent_constant_line_zero.py` | u=0の定数ℓの全分類、N_x^(4)代表、全Jacobi・軌道・横断方向・二次障害の68/15/16/69証明書、Pfaffianと混合階数。SymPy使用 |
| `python computations/check_product_trivial_tangent_constant_line_four.py` | u=4,e=3の二標準行、全16平行移動・全10第二pure係数、Pfaffianによる一型排除、非退化全正常族とH_xの全六係数同定。SymPy使用 |
| `python computations/check_product_trivial_tangent_quadratic_metric.py` | 一次ℓ四型の全64係数、Pfaffian可除性の線型化、二次Q復元、detQと接線余因子の微分恒等式、二基点型の普遍障害。SymPy使用 |
| `python computations/check_product_trivial_tangent_quadratic_zero.py` | u=0の全Jacobiイデアル、接点型二枝の排除、全h正常族の原始次数・有理水平枠、滑らかなpureへのPoisson変形と65次証明書。SymPy使用 |
| `python computations/check_product_trivial_tangent_quadratic_one.py` | u=1の全イデアルと全特殊枝、k≠0正常族の原始次数・接線条件・有理水平枠、一次D_kによるH_xの全六係数同定。SymPy使用 |
| `python computations/check_product_trivial_tangent_quadratic_three.py` | u=3の階数三型の完全平方、接点型22→17係数の厳密行操作、全Jacobiイデアルにおける三余因子の零剰余と全排除。SymPy使用 |
| `python computations/check_product_order_two_moving_rankone.py` | 共点三線の階数一平方と次数排除、全64係数・全16平行移動係数のイデアル等号、C/B_yへの全六係数同定、二重線の必要次数入力。pencil_tangent checkerの大域基底とconic_componentの族を参照。SymPy使用 |
| `python computations/check_product_integral_residual_degrees.py` | 特異点の随伴ベクトルの局所恒等式、全整数次数・六Smith型、水平点の重み。全解と帰属・不存在は下記のconstant_point、linear_membership、pencil_point、cubic_pointと本文で処理。SymPy使用 |
| `python computations/check_product_trivial_conic_finite.py` | C留数の六整数候補、C/L次数から四入力への絞り込み、両成分・両節点の対数微分、接線sourceの全正常形とZ_CCへの変形。SymPy使用 |
| `python computations/check_product_integral_low_degree.py` | 定数核の横断接線条件、節点正規化、指数二の場合の全九係数の階数九と非零小行列式。SymPy使用 |
| `python computations/check_product_integral_constant_point.py` | 次数二の第二pureの一意性、五ブロックの全20共鳴拡張係数、全線型系の階数16/17、V_x/B_xへの座標同定と接線変形。SymPy使用 |
| `python computations/check_product_integral_linear_point.py` | K=(1,a,b)の全64混合係数、19→11自由係数、全Jacobiイデアル等号、両sourceの二パラメーター正常形。pencil_tangent checkerの基底を参照。成分帰属は下記linear_membershipで検証。SymPy使用 |
| `python computations/check_product_integral_linear_membership.py` | 二正常族へのWeierstrass多項式退化、大域性・全Jacobi・全六係数同定、全Jacobi65次minor。SymPy使用 |
| `python computations/check_product_integral_pencil_point.py` | 一次水平点rank2の全六代表、64混合＋10純粋係数、両境界スペクトルとの全イデアル等号、二正常族のJへのPoisson退化と局所証明書。SymPy使用 |
| `python computations/check_product_trivial_conic_frames.py` | m1の全重み条件とA_MM/B_x同定、m2の全16アフィン＋6純粋係数のイデアル等号とH_xの随伴行列表示。SymPy使用 |
| `python computations/check_product_order_two_linear_double.py` | 定数単純行の半整数全共鳴・全16アフィン係数、新Xの全Jacobi・Pfaffian・射影・交換不変性、69/15相補証明書、全加法安定化群と多項式Lie–Poisson同定。`--certificates`でminor添字を再生成。SymPy使用 |
| `python computations/check_product_integral_cubic_point.py` | 最後の次数三Kの接線条件、節点の非零5次行列式・尖点の4次小行列式と次元0/1、残余自己同型による自明モノドロミー。SymPy使用 |
| `python computations/check_product_order_two_both_linear.py` | 両一次行の全64混合係数、特殊枝の排除、Tr局所化イデアルの等号、r=1/2の唯一軌道、全JacobiとCへの全六係数同定。SymPy使用 |
| `python computations/check_product_trivial_conic_zero_frames.py` | k2の全次数・全重み・二正常族とH_x/T_x/D_y^res帰属、k3の十必要行次数配分。SymPy使用 |
| `python computations/check_product_symmetric_pencil.py` | 非零定数行列式を持つ一次対称行列の全正常形を支える自己随伴・跡・定数合同・固定接点の恒等式。SymPy使用 |
| `python computations/check_product_trivial_conic_constant_line.py` | 定数ℓの全16平行移動＋6第二pure係数、全共鳴、(0,3,3)排除、(0,2,4)枠・普遍族とB_xへの退化・全六係数同定。SymPy使用 |
| `python computations/check_product_trivial_conic_constant_metric.py` | 直交支持の外積同型、全Jacobiの一階jet分解、第二pureの二次因子と因子交換後の対数性。零pure排除・全帰属は本文の幾何的証明。SymPy使用 |
| `python computations/check_product_trivial_conic_moving_data.py` | 一次Qの全正常化、全64混合係数・全平坦性/Jacobiイデアル、三配分のV_x/J同定、全λ族と枠、2ρ0のJacobi65次minor。SymPy使用 |
| `python computations/check_product_trivial_conic_linear_line.py` | 最後(1,3,3)の全一次系・行列式、指数二の排除、原始枠・大域接続・全Jacobi・J切片への全六係数同定。SymPy使用 |
| `python computations/check_product_order_two_double_moving.py` | 接線位数二・二重線の定数重複行、全16平行移動係数と三共鳴値、U_x/Y_xと割線sourceへの普遍Poisson変形。SymPy使用 |
| `python computations/check_product_integral_residual.py` | 節点・尖点残余の全局所重み型と記号的Smith指数p、C-log残余因子、安定化核、双対化・接錐の一形式。SymPy使用 |
| `python computations/check_product_semisimple_open.py` | α=1・二辺非零開切片の八変数消去、QQ分岐イデアル、七型全帰属、Cの最小冪零境界。SymPy使用 |
| `python computations/check_product_unipotent_lines.py --certificate` | 冪単残余の全十六代表・一軌道規格化、τからW1/W2への二族、一次/二次jetと17次元接空間、68次添加障害、tacnodeの整数証明書。SymPy使用 |
| `python computations/check_product_semisimple_zero.py` | 零辺切片の原28式からの定数消去、QQ理想等号、10+20族の全Jacobiと全帰属、境界J67、鏡像とA_MMの一致。SymPy使用 |
| `python computations/check_product_semisimple_slice.py --alpha 1 --chart both_zero` | 半単純対称性の小Jacobi切片を再生成。α=1全切片の全帰属はopen/zeroの二checkerと本文で証明済み。SymPy使用 |
| `python computations/check_product_conic_line_connections.py` | 割線C-logの全標準形・例外重み・三次式の一意性・成分への座標同値、B_xの次数四ゲージ。SymPy使用 |
| `python computations/check_product_conic_log_components.py` | Q_sr/Q_rs16の一次Poisson族、全Pfaffian恒等式、支持代数、割線点と接線境界の68/16証明書。標準Pythonのみ |
| `python computations/check_product_conic_triangle.py` | L_CT/L_TC16の線型Poisson族、68/16証明書、PM境界のLie指数恒等式。標準Pythonのみ |
| `python computations/check_product_tangent_reduction.py` | 全NN切片11次元、反対半単純への変形、共役型別の接性・固有値条件。標準Pythonのみ |
| `python computations/check_irreducible_pure_net.py` | 残差行列の全型、node/cusp/Fermatの射影安定化群、尖点対数形式の非閉性、二次曲線＋割線／接線の対数接続。SymPyを使用 |
| `python computations/check_product_plucker.py` | 全Plücker二次関係1050次元、226重量ブロックのQQ階数と既約表現分解。標準Pythonのみ |
| `python computations/check_product_net_covariants.py` | 18変数chart上の二次共変量消滅、affine非net点、三角型での接場抽出の障害。SymPyを使用 |
| `python computations/check_product_tripleline_reduction.py` | 三重直線の最高次共通像・従属・零の還元と射影場括弧。SymPyを使用 |
| `python computations/check_product_tripleline_kernel.py` | 一般A=s0+s1a+s2bの共通核全解、21次minor4κ⁸、下位式、detN=Aの一次展開行列。SymPyを使用 |
| `python computations/check_product_doubleline_independent.py` | 二重直線の独立最高次還元に使う残差固有値、adの固有値−1の排除。SymPyを使用 |
| `python computations/check_product_doubleline_dependent.py` | 従属最高次の二方向、階数10の線型全解と低次全分岐、二つの明示net。SymPyを使用 |
| `python computations/check_product_doubleline_zero_highest.py` | 零最高次の28×16系rank14/minor−2、普遍Jacobi・PfaffianとGaussian84係数一致。SymPyを使用 |
| `python computations/check_product_double_line_net.py` | 三つの二重直線安定ネット、混合rank8/4/4、階数二局所尽性の65/19証明書。標準Pythonのみ |
| `python computations/check_ranktwo_net_boundary.py` | 安定な三重直線ネットでのJacobi＋Pfaffianの階数65、net微分19、局所尽性。SymPyを使用 |
| `python computations/check_semisimple_covariant_slice.py` | 反対半単純切片の共変量零理想、Gr(3,5)の五式、h⁰F=1の非net反例。SymPyを使用 |
| `python computations/check_product_net.py` | Gaussian同型84、Plücker錐成分の65/19証明書、両純粋三次の滑らかさ、接場なし、既約三次の安定性、π_sのネット表示。標準Pythonのみ |
| `python computations/check_product_determinantal_chart.py` | 一般18行列変数で全八列・逆写像・左右変換則を厳密検証。SymPyを使用 |
| `python computations/check_smooth_pure_degreeone.py` | 滑らかな純粋成分を持つ接続の次数一をA=0で排除する、18行列変数の普遍外積恒等式。SymPyを使用 |
| `python computations/check_product_moore_family.py` | Jの普遍Jacobi、Moore接続の分子恒等式、三次式の勾配ゲージへの境界を有理関数体上で検証。SymPyを使用 |
| `python computations/check_product_cubic_connection_component.py --certificates` | JのMoore行列を厳密微分し、整数JD=0、65/19証明書、mixedrank8、非零Pfaffianを検証。SymPyを使用 |
| `python computations/check_product_singular_cubic_connection.py` | 四パラメーターWeierstrass族の行列式・単純極・普遍Jacobi、節点/尖点の正規化像とB変換、四代表のJacobi/固定pure階数65/65、族の微分とpure射影。`--certificates`で全minor添字 |
| `python computations/check_product_ranktwo_core.py` | 既約純粋三次の無限小Poisson自己同型が零、全放射支持の剪断恒等式。SymPyを使用 |
| `python computations/check_product_cubic_ranktwo.py` | 三次曲線の各型の全共鳴核、重複直線を含む変形と定階数持上げ。SymPyを使用 |
| `python computations/check_product_relative_quotient.py` | 次数3の作用と八列の同時共役、線型行列式表示、零三次曲線との射影Poisson同型。SymPyを使用 |
| `python computations/check_cube_certificates.py /path/to/nc-birat-3folds` | HEAD=6887c8af698515785ae5da06bbb70f0abe75879bを確認し、印刷8小行列式を再現 |

Python3.12.16 / SymPy1.14.0。今回の検証対象は doubleline_hamiltonian、triangle_minimal_diagonal、doubleline_log_semisimple、doubleline_image_local、doubleline_image_final。N^dlの全十一次元族・普遍横断方向と66/17/18/67証明書、最小Qの全対角切片の閉点被覆・全係数同定・実conic変形、零を含む全半単純留数の必要十分式を厳密確認した。Ξ0では実二変数族とB^△への全パラメーター射影同定、局所次元17と二形式枝、真の三次／四次初項による上界を、原稿の証明と併用して確認した。新しい各証明は別担当による独立読解とchecker再実行でも点検した。既存全成分の全計算を今回再実行したとは主張しない。七十四は成分数の下界であり、形式証明器は未使用、文献上の新規性は未確定である。

階数二分類を支える既存の厳密検証も保持する。一般アフィン純粋成分の57×24系の一様minor4κ⁸、二つの19×16系のrank10、28×16系のminor−2と全解、残る非線形条件とGaussian像の一致を検証済みである。被約・三重直線・二重直線の全分岐、座標変更での定数項、零パラメータと相対方向を複数の担当が独立読解し、全安定分岐の尽性と一般階数二八成分の系を確認した。Druel原本と訂正文、Noriの一次資料、既存成分の証明書も保持する。以前の実行を今回の再実行とは混同しない。

`check_product_semisimple_zero.py --certificates`, `check_product_semisimple_open.py --certificates`, `check_product_quadratic_block_components.py --certificates`, `check_product_triangle_four_components.py --certificates`, `check_product_block_connections.py --certificates`, `check_product_translation_components.py --certificates`, `check_product_weighted_solvable_components.py --certificates`, `check_product_borel_secant_components.py --certificates`, `check_product_affine_secant_components.py --certificates`, `check_product_conic_log_components.py --certificates`, `check_product.py --certificates`, `check_product_casimir_components.py --certificates`, `check_product_elliptic.py --certificates`, `check_product_triangle_ranktwo.py --certificates`, `check_product_bipure.py --certificates`, `check_product_net.py --certificates`, `check_product_conic_component.py --certificates`, `check_product_conic_triangle.py --certificates`, `check_ranktwo_net_boundary.py --certificates`, `check_product_tripleline_kernel.py --certificates`, `check_product_double_line_net.py --certificates`, `check_product_doubleline_dependent.py --certificates`, `check_product_doubleline_zero_highest.py --certificates` は小行列式の行・列を出力する。cube入力の元コードも同じ固定commitで `python /path/to/nc-birat-3folds/computations/check_jacobi.py` を実行する。入力原稿の証明と独立監査範囲は研究ノートを参照。低階数支持、接ベクトル場への還元、有限étale被覆によるflagの尽性、四次元積のSNC・一般二重・支持・切片・成分認定を独立に論理点検した。証明と計算を形式証明器で検証したわけではない。文献上の新規性の全確認は未了。

組版はTeX Live（LuaLaTeX、LuaTeX-ja）、latexmk、BibTeXを用い、`latexmk papers/poisson-dp6.tex`。PDFとSyncTeXの出力は `build/`、生成物をGit追跡しない。現行v0.42はLuaLaTeXで438頁に組版した。未定義参照・引用、重複ラベル、欠字、はみ出しはなく、新節の主要頁と成分一覧の表示を確認した。VS Codeでは既存LaTeX Workshopレシピを使用する。今回の実行環境ではLuaTeX-ja等を補ったTEXMFとLuaLaTeX形式を用いた。再生成には日本語関連パッケージ・フォントを含むTeX Live環境を準備する。VS CodeのUI操作は今回確認していない。

正本はこのrepoのmain。通常コミットで保存後、[research-hub](https://github.com/uedakazushi/research-hub)の当該項目を更新する。GitHub Actionsは追加・実行しない。
