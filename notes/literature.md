# 先行研究・適用範囲・明示的な比較

2026-12-10 / v0.67。確認済みの一次資料の箇所と未確認の同定を区別する。書誌情報の正本は references.bib。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

## 記録の読み方

このノートの「確認済み」は、記載した版・定理・式を一次資料で確認した範囲を指す。本稿の成分性・尽性・局所概型の文献上の新規性を確定した意味ではない。対角型と正規交叉型の既存成分定理の適用範囲も確認するが、全先行研究との網羅的同定は未完である。[参考文献](../papers/references.bib)と主原稿Introductionを併せて使う。外部研究の固定commitと三重積の独立監査範囲は[模型ノート](models_and_flag.md)に保持する。

## Fl(3)の先行分類と明示反例

Kuster, *Codimension-one foliations on adjoint varieties*, [arXiv:2503.14446v3](https://arxiv.org/abs/2503.14446v3), 2026-07-28, §5.2.1、Theorem 5.7（PDF p.26）はprimitive葉層のR,B,A三成分を記載する。Proposition 5.3はn≥3を仮定する一方、§5.2.1ではn=2へ引用される。続くLemma 5.8とPropositions 5.9–5.11は接する一次元葉層・群作用を仮定しており、安定な有理葉層の分岐を別に処理する必要がある。本稿はこの点を独立に解決した。先行する分類主張と今回の証明を区別し、分類自体の新規性は主張しない。

**代数的可積分な二重対数型がpencilとは限らない。** 本文rem:flag-log-counterexampleの
ω=4c da−2a dc=γ(3e2∧e5−e1∧e3)、f=a²/cはprimitive、Gaussian rank4、一般ファイバー類(2,1)、r(f)=2。従ってB\Rに属する。Kuster Example 5.6の交叉についての補足記述に対する反例であり、Theorem 5.7そのものの反例ではない。高次元版Proposition 5.4の論証でも、一般葉Zの射影ファイバーとの交叉が葉の一つだけとは限らない点に注意する。

**affine型のnon-Kupka点。** p=([1:0:0],[0:0:1])ではX_A=X_N=0。そのためω_aff=ι_(X_A∧X_N)volは二次以上で消え、ω_aff(p)=dω_aff(p)=0。Example 5.6のnon-Kupka点が無いという文は文字通りには成り立たないが、これだけで成分性・剛性の結論を否定しない。本稿の成分性はJacobi微分21・軌道微分7で直接証明している。両明示例の検算は `check_foliation_examples.py`。

LPT2013の一次資料は [arXiv:1112.3871v3](https://arxiv.org/abs/1112.3871v3)。全Poisson分類Theorem 9.1やProposition 3.5はPicard数1限定であり、Fへの適用根拠にしない。BFM2023, arXiv:2209.06487v2のTheorem BのcominusculeリストにもFは入らない。必要な書誌情報・DOIは `papers/references.bib` に集約する。

## 四次元積の一次資料と適用範囲

### 高混合階数・co-Higgs条件・三重被覆

2026-12-10にMiranda, *Triple Covers in Algebraic Geometry*, American Journal of Mathematics 107(5) (1985),1123–1158、DOI [10.2307/2374349](https://doi.org/10.2307/2374349)、[著者掲載の一次PDF](https://www.math.colostate.edu/~miranda/preprints/TripleCoversInAG.pdf)のTheorems 1.1,3.6、§2の局所乗法、Propositions 3.3,3.5を確認した。跡零階数2束Eと Sym³E→det E による三次代数の記述は既知である。導入の既約性仮定を非被約例へそのまま適用せず、現行原稿では四係数の全結合性を直接証明・検算する。本研究の追加部分は純混合階数7/8から E=Ω¹ と忠実な自明階数3加群を構成し、零補助三次式をCasimir二型へ分類することにある。この補助三次式は、零に固定したPoissonのpure成分とは異なる。

Hitchin, *Generalized holomorphic bundles and the B-field action*, Journal of Geometry and Physics61 (2011),352–362、DOI [10.1016/j.geomphys.2010.10.014](https://doi.org/10.1016/j.geomphys.2010.10.014)、[arXiv:1010.0207](https://arxiv.org/abs/1010.0207)の一次本文§2・§3.2を同日に確認した。End(E)⊗Tの場の可換性はco-Higgs積分可能条件であり、スペクトル的構成も既知である。本稿で必要な自明階数3・P²上の全加群分類や両側Jacobiの尽性をこの文献から引用したわけではない。片側条件だけでは反対側のJacobiは保証されない。Cartan三形式によるrank7支持一型還元、零スペクトル三次式のPoisson帰属、および同表現Casimir pencil全体のM帰属の先行性は未確認である。

Hồng Vân Lê, *Geometric structures associated with a simple Cartan 3-form*, Journal of Geometry and Physics70 (2013),205–223、DOI [10.1016/j.geomphys.2013.03.028](https://doi.org/10.1016/j.geomphys.2013.03.028)、[arXiv:1103.1201v3](https://arxiv.org/abs/1103.1201v3)のTheorem2.2(1)（一次原稿pp.3–4、2013-03-24版）を2026-12-10に確認した。複素単純Lie代数で次元>3のときCartan三形式の安定化群がAut(g)×μ3となる結果は既知である。本稿はsl3の場合を56×64無限小作用行列とSchurの補題からも直接証明する。追加する内容は、片側Jacobi解の二つの19次元成分と、両側条件を括弧核・quasicentroidへ還元することによる全mixed8帰属である。このPoisson分類への適用および固定P0の追加成分障害の先行性は未確認である。

### 支持の制約と既存のPoisson構成

六次元支持の構造定理は `thm:product-puremixed-ranksix-membership`。任意六平面の跡直交pencil、共線中心の退化曲線、外積像の次数別下界、実支持の超平面障害を用いる。最初からLie部分代数を分類する既知結果から任意のPoisson支持への還元を推定しない。証明は本文に記し、全パラメーター恒等式を二つの専用checkerで確認した。この構造定理・帰属の文献上の先行性は未確認であり、新規性の確定には別途一次資料の調査が必要である。

Douglas–Repka, *The subalgebras of A2*, J. Pure Appl. Algebra 220(6) (2016), 2389–2413、DOI [10.1016/j.jpaa.2015.11.011](https://doi.org/10.1016/j.jpaa.2015.11.011)、[著者一次原稿 arXiv:1509.00932v2](https://arxiv.org/abs/1509.00932v2)（2024-08-18改訂）のTheorems 5.2・6.8・6.9（PDF pp.5, 26–32）を2026-12-10に確認した。複素sl3の部分代数を内部自己同型まで分類しており、本稿で使う四・五次元Lie部分代数の実埋込み分類は既知である。五次元では、Borelとsl2⋉C²の点型・直線型の二つの埋込みが該当し、本稿は必要部分の独立証明も載せる。これに対し、任意のPoisson支持は最初からLieとは仮定できない。全mixed4のP0^4∪M帰属、任意mixed5支持の片側Borel還元とM帰属、任意mixed6支持の片側最大放物還元とM帰属、片側Borelの全40係数からの二正常族、Casimirのmixed5境界のK_s∩M帰属は別のPoisson主張であり、文献上の先行性は未確認である。書誌キーは `DouglasRepka2016`。改訂本文を使い、2016年刊行時の本文と同一内容と推定しない。

Lombardo–Mikhailov, *Reduction Groups and Automorphic Lie Algebras*, Commun. Math. Phys. 258 (2005), 179–202、DOI [10.1007/s00220-005-1334-5](https://doi.org/10.1007/s00220-005-1334-5)、[著者公開の刊行版PDF](https://eprints.maths.manchester.ac.uk/892/1/Reduction_groups.pdf)のTheorem 2.3（p.183、PDF p.6）を2026-12-10に確認した。sl(N,C), N>2 の自己同型は共役または負転置と共役の合成である。この既知記述を、括弧像三次元の五平面から得られる対合自己同型へ適用し、固定空間三次元なら対称跡零行列型へ帰着する。本稿は根空間による短い説明も収録する。PDF表紙の2007年はMIMS公開版の識別であり、論文の刊行年2005年とは区別する。書誌キーは `LombardoMikhailov2005`。任意五平面の括弧像のgap、外積像の下界、およびそれらのPoisson支持への適用の新規性は別途未確認である。

Pym, *Constructions and classifications of projective Poisson varieties*, Lett. Math. Phys.108(2018),573–632、[出版社一次本文](https://link.springer.com/article/10.1007/s11005-017-0984-5)、DOI10.1007/s11005-017-0984-5、Proposition2.2・§2.2・Figure2を確認した。2026-12-10に[arXiv一次本文](https://arxiv.org/pdf/1701.08852)の同命題とFigure2を再照合した。平面Poisson構造と三次曲線の対応、古典的な九つの曲線型は既知の背景である。本稿の二重直線＋別線の尽性と、境界のPoisson性を仮定しない三角形pureの全構造の帰属は、P²×P²の混合係数と他方の全pureを含む補完の帰属であり、この曲線型の分類から直接従うものではない。Z_x/y^(△,5)の混合階数5・滑らかな16次元開軌道成分の先行性も未確認である。共鳴値−3,3/2,2の六成分と一般局所環の先行性は未確認。検索で直接一致する結果が見つからないことを新規性の証明としない。

Losik–Michor–Popov, *On polarizations in invariant theory*, J. Algebra 301 (2006), 406–424、DOI [10.1016/j.jalgebra.2005.07.008](https://doi.org/10.1016/j.jalgebra.2005.07.008)、[著者の一次PDF](https://www.mat.univie.ac.at/~michor/polariz.pdf)のTheorem 3.16の証明・式(49)（pp.422–423）とCorollary 3.17（p.424）を2026-12-10に確認した。式(49)は本稿と同じ `〈E01+E12,E10−E21〉` を掲載し、全元の冪零性と非三角化可能性を示す。従ってこの行列束の存在は既知である。本稿の追加部分は、三角形境界としてこの束を持つ全64混合＋10第二pure系の補完を尽くし、実Poisson pencilで既認定成分の和へ帰属させることにある。一次元正則束と二つの三角化可能正則束の全補完も含め、このPoisson帰属定理の文献上の先行性は未確認である。書誌キーは `LosikMichorPopov2006`。

局所格子の入力はCompoint–Corel, *Stable flags, trivializations and regular connections*, Pacific J. Math.263(2)(2013),283–352、DOI10.2140/pjm.2013.263.283。[出版社PDF](https://msp.org/pjm/2013/263-2/pjm-v263-n2-p.pdf)の§4.2、Proposition52・Lemma54（pp.332–333）を確認した。対数格子と留数安定旗の対応、半単純部分と冪零部分それぞれへの安定性は既知入力である。本稿は必要な冪単対数の延長を有限商上のJordan分解から直接証明し、CとLのmeridianがT,T⁻²であることからP²上の一定中心化環へ還元する。そのPoisson分類への適用と全帰属は別の論証であり、新規性の網羅的確認は未了である。

明示Weierstrass行列Mのu=0の場合は既知である。Ishitsuka, *An algorithm to obtain linear determinantal representations of smooth plane cubics over finite fields*, JSIAM Letters8(2016),69–72、DOI10.14495/jsiaml.8.69、[出版元PDF](https://www.jstage.jst.go.jp/article/jsiaml/8/0/8_69/_pdf)、Remark4（pp70–71）にGalinatの表示として掲載される。原式と巻頁・DOIを確認した。余核とηの符号は本稿の列ベクトル規約で直接決め、既知の行列式表示と今回の単純極接続・Jacobi恒等式・全帰属を区別する。

特異既約曲線の線型行列式分解には、Beauville, *Determinantal Hypersurfaces*, Michigan Math. J.48(2000),39–64、[著者PDF](https://math.univ-cotedazur.fr/u/beauvill/pubs/det.pdf)、Proposition1.11を用いる。この命題は一般ACM層に対するもので、特異曲線上の線束にも適用できる。非自明次数零線束のH⁰/H¹消滅と、曲線の場合のACM条件を確認した。Proposition3.1の滑らかさを外したと見なすのではない。

Okumura, *SNC Log Symplectic Structures on Fano Products*, Canadian Mathematical Bulletin63(4)(2020),891–900、DOI [10.4153/S0008439520000120](https://doi.org/10.4153/S0008439520000120)、[出版社一次PDF](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/C63844DFDB98B80EC154ECF7F059B60B/S0008439520000120a.pdf/snc_log_symplectic_structures_on_fano_products.pdf)のTheorem1.2（p.892）を2026-12-10に確認した。同定理は各Fano因子のPicard数1・次元3以上と、全退化因子が被約SNCであることを仮定する。P²×P²は因子次元の仮定を満たさず、一方のpureが三角形という条件だけでは全退化因子のSNC性も保証しない。本稿の `thm:product-triangle-pure-exhaustive` は他方pure・混合係数・全退化因子にその仮定を置かない全閉点帰属であり、この既知SNC定理の直接適用ではない。五正常形と全補完の尽性の先行性はなお未確認である。

直接使う一次資料はPym2018 Proposition 5.14 / Example 5.7、Okumura2020 Theorem 1.2の仮定、FKMM1999 §1.2と2015訂正。Pym・Okumuraの原文と適用範囲は確認済みである。Pymのmonopole例の次元表記は使わず、[モノポール構成](product_elliptic_and_casimir.md#bilinear-divisor)の簡約で四次元の式を直接導出する。Gotoの原論文の書誌はDOI 10.1090/conm/309/05342（2002、Contemporary Mathematics 309、69–84）で確認したが本文は未取得。

関連するcompatible rational brackets：Faybusovich–Gekhtman, Physics Letters A272(4) (2000),236–244, DOI 10.1016/S0375-9601(00)00445-X、arXiv:nlin/0006045, Proposition3.1。k=0はAtiyah–Hitchin括弧。weighted k>0が固定s=0の簡約へ降りることや、今回の追加三方向との同一性は未確認。

対角作用についてはDonin–Gurevich, *Quantum orbits of R-matrix type*, Lett.Math.Phys.35(1995),263–276、DOI10.1007/BF00761298、arXiv:hep-th/9411034v1の§1式(2)、§2 Proposition2を確認。対称余随伴軌道のKKSとr行列のpencilは既知構成。Gurevich–Panyushev, Duke Math.J.73(1994),249–255の [MPI/93-38原稿](https://archive.mpim-bonn.mpg.de/3605/1/preprint_1993_38.pdf) §2式(7)、§3 Theorem1/Proposition3の対称性判定を確認した。Gekhtman–Shapiro–Vainshtein, Moscow Math.J.12(2012),293–312、arXiv:1101.0015v2 Proposition3.1と§5.2は非零修正項を持つr行列とSL3のCremmer–Gervais式を記す。これらの分類を全XのPoisson概型分類に読み替えない。 三つの二次元平方零境界束の全補完は、現行原稿の `thm:product-triangle-three-two-dimensional-boundaries` と共通像・共通核の二定理でK_vee/K_sへ実射影同定した。これは境界条件から既存族を認識する結果であり、Casimir族自体の新規構成とはしない。この認識・尽性の先行性は未確認。

Gerstenhaber–Giaquinto, *Boundary Solutions of the Classical Yang–Baxter Equation*, Letters in Mathematical Physics 40 (1997),337–353、DOI [10.1023/A:1007363911649](https://doi.org/10.1023/A:1007363911649)、[arXiv:q-alg/9609014v1](https://arxiv.org/abs/q-alg/9609014v1)の§4 Definition 4.2・§5 Proposition 5.1（一次原稿pp.12–13）と出版社書誌を2026-12-10に確認した。冪零共役による修正CYBE解から境界CYBE解への退化は既知の方法である。本稿は共点の独立共通核から得られたπ_tについて具体的なr′_tと全tの標準r行列縮約を証明し、四正常族・零枝証明書と合わせて全帰属する。三重直線の六変数族Φ0についても、動く共役基底N_Tと係数TU,3T²による同表現Casimir族の全係数縮約を作り、アフィンSL2の支配性によって全K_s帰属を示す。これは既存の境界退化の考え方に属し、具体的な全パラメーター認識・尽性と16次元境界部分族の先行性は未確認。一般のr行列分類を全P²×P²のPoisson概型分類に読み替えない。書誌キーは `GerstenhaberGiaquinto1997`。

Lima–Pereira, *A characterization of diagonal Poisson structures*, [arXiv:1312.3596v2](https://arxiv.org/abs/1312.3596v2)（2014-12-08版、出版DOI 10.1112/blms/bdu074）の一次本文Theorems 1–2を確認した。Theorem 1は偶数次元4以上・Picard群が巡回のFano多様体と被約SNC退化因子を仮定し、Theorem 2はP^n（n≥3）の対角型の成分性を述べる。P²×P²の全成分分類や、ここで得た重複退化因子を持つ六成分への直接の適用ではない。検索で同一結果が見つからなかったことを新規性の証明とせず、新規性未確認を保持する。

Matviichuk–Pym–Schedler, A local Torelli theorem for log symplectic manifolds, arXiv:2010.08692v2（2021-07-15）を一次本文で確認した。Theorems1.2–1.3（pp.4–5）は正規交叉極因子近傍の形式変形と共鳴時の単項式方程式、Theorem1.4（p.7）はP^4のSNC軌跡と交わる40成分。§3.1（p.14）のSNC極因子仮定に対し、N^dlおよびC^tr・E^tr・E^dl・Q^(3)・Q^(4)の一般Pfaffianは重複直線因子を持つため直接の適用対象ではない。Z_x/y^(△,3/4)の一般Pfaffianにも既約な(2,1)因子があり、指定点の最低次項が二重一次式となるので正規交叉ではない（原稿 `rem:product-triangle-zero-pure-degeneracy`）。2026-12-08に同一次本文§1.2の正規交叉極因子近傍という適用範囲を再確認したが、同理論による近接成分との同定は未確認である。最小Qの18式・17閉点被覆との具体的同定、およびN^dl二成分に直接一致する先行結果はこの照合では確認できず、新規性未確認を維持する。識別子・版と引用はMPS2021、[一次資料](https://arxiv.org/abs/2010.08692v2)。

MPS v2の **Example 6.25（§6.4.3、PDF pp.55–56）** は、Z=C³の指定超平面配置に対する非コンパクト六次元の対数余接束X=T*Z(log∂Z)で、固定周期形式変形ファイバーの方程式 `ab^(n+1)=0` を与える。2026-12-10に[一次本文](https://arxiv.org/html/2010.08692v2#S6.SS4.SSS3)を再確認した。n≥1なら非被約であり、n=0の `ab=0` は被約である。この式からaを単元とする枝に一変数高冪の横断環が現れると推論できるため、今回のT_dl^(3)の環 `C[[z]]/(z³)` という形自体を新規とはしない。本稿のT_dl^(3)は固定P²×P²の全84変数Jacobi概型における16次元成分と一般全局所環の結果であり、同例の固定周期ファイバーとは対象が違う。固定P0のD0に沿う長さ6の横断環も別の対象であり、D0の一般Poisson階数は2、Pfaffianは恒等的に零なのでlog symplectic仮定を満たさない。T_dl^(3)・O^dc,(2)の一般Pfaffianは重複因子を持つ。R_ccは局所式 `uv[Fv²+2uv−eu²+(1+eF)u²v²]` により一般に余次元二で四枝が会合する（原稿 `rem:product-concurrent-concurrent-nonnc`）。従ってこれらの一般点へNC仮定を直接適用しない。具体的出現の先行性と既知構成との同定は未確認である。

Jelisiejew, *Classifying local Artinian Gorenstein algebras*, Collectanea Mathematica 68 (2017),101–127、DOI [10.1007/s13348-016-0183-1](https://doi.org/10.1007/s13348-016-0183-1)、[著者一次原稿 arXiv:1511.08007v3](https://arxiv.org/html/1511.08007v3)の **§2.3、Proposition 2.14・Example 2.15 (quadrics)** を2026-12-10に確認した。局所Artin Gorenstein環の同型と逆系の軌道の対応、および非退化二次形式の場合は既知である。今回のA6は直接計算により `Apolar(y0 y2−y1 y3)` と同定され、Hilbert関数(1,4,1)・長さ6の環の抽象型自体を新規とはしない。本研究で決定したのは、これが固定P0の13次元D0に沿う全一般横断環として現れることであり、この具体的出現の新規性は未確認である。証明は[放射成分の全局所環](../papers/sections/product_puremixed_radial_local.tex)の `thm:product-puremixed-radial-local-ring`、再現は [check_product_puremixed_radial_local.py](../computations/check_product_puremixed_radial_local.py)。書誌キーは `Jelisiejew2017`。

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

関連する一般非被約moduli：Raphael Constant da Costa–Ruben Lizarbe–Jorge Vitório Pereira, *Codimension one foliations of degree three on projective spaces*, Bulletin des Sciences Mathématiques174(2022),103092、[DOI](https://doi.org/10.1016/j.bulsci.2021.103092)、[arXiv:2102.10608v2](https://arxiv.org/abs/2102.10608v2)（2021-12-10版）。一次本文Introduction §1.3（arXiv版p.2）は、有理第一積分を持たない一般元を持つ18成分のうち12が一般被約、6が一般非被約であることを述べる。2026-12-08に同箇所を確認し、巻・年・記事番号は出版社ページおよび[著者の業績一覧](https://w3.impa.br/~jvp/artigos.html)と照合した。対象はPnの次数三・余次元一葉層であり、P²×P²の全Poisson概型へ直接適用しない。本稿ではQ^(3)の横断環C[[z,w]]/(z,w)²とQ^(4)のC[[z,w]]/(z²,w²)を決定しているが、一般非被約成分の存在一般を新規性とはしない。百六成分、長さ2・3・4の一般構造、全ファイバー・切片・構造定理・三次障害の文献上の新規性は未確認。三角形／零pureのZ_x/y^(△,3/4)四成分は全Jacobi微分と実族により認定したが、既存の対数変形・r行列構成との同定と先行性の網羅的確認は未了である。E_x/y^nsの非分離Pfaffian・一般二重構造、O_x/y^dcの開軌道についても本研究内の成分認定を得たが、文献上の先行性は未確認。MPSの正規交叉極因子の一般点への直接適用は、E^nsの重複因子により行わない。2026-12-08にMPSのarXiv:2010.08692v2の概要とMatviichukのarXiv:2310.05284の適用対象を再確認したが、これを網羅的な新規性調査の完了とはしない。引用キーは `daCostaLizarbePereira2022`。

R_ccの対称表示Σ_(u,v,k)と磁気項を持つ余接束表示は、同じ成分の明示的な理解を与える。余接束の標準括弧や底の二形式による磁気項そのものを新規な構成とは扱わない。本稿の主張は、具体的な大域多項式族、全Poisson概型での成分性と他の認定済み成分との相異性である。既知のLie・r行列・対数変形構成との具体的同定と文献上の新規性の最終確認は未了。表示の証明は [追加枝と共点対](../papers/sections/product_doubleline_highest_exceptional.tex) に置く。

定数最小境界のO_x/y^(dc,J)についても、本研究内で証明したのは全Poisson概型における16次元の滑らかな開軌道成分性と、他の認定済み成分との相異性である。bE10の全補完のrank2還元、半単純Cの共鳴枝、Jordan型の明示族を既存文献の分類と網羅的に照合したとは主張しない。半整数共鳴の第一族は本研究内の既存E_x^nsと全係数で同定したので、独立した新成分として数えない。これらの文献上の先行性・新規性は未確認である。
