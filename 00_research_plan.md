# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-06 / v0.18。再開時は本書、[AGENTS.md](AGENTS.md)、必要な[主原稿](papers/poisson-dp6.tex)・[研究ノート](notes/research_notes.md)の順に読む。全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 研究固有の目標と達成基準

基礎体は C。滑らかな次数6のdel Pezzo多様体（曲面S6、三重積(P1)^3、旗三様体Fl(3)、四次元積P2×P2）上の **Poisson概型の被約既約成分の完全分類を最優先** とする。全成分の構成、次元、尽性、非包含性、一般点の局所構造を証明した後、交叉・冪零構造・自己同型商・相対問題・量子化へ進む。特異・錐型は現段階の対象外。

**最優先はP²×P²の完全分類である。階数二全体と、片側の純粋三次曲線が滑らかな全軌跡の尽性は解決した。** 全Poisson概型の一般階数二成分はN_x,N_y,E_2,x,E_2,y,E_−1,x,E_−1,y,R_△,P_netの八つで尽くされる。両純粋成分非零で接葉層が安定なら、純粋三次曲線の全型を通じて双一次ネットに属する。さらに滑らかな純粋成分上では、平坦接続の有理ゲージを次数一・二・三に制限し、ネット・行列式成分H・新しい三次接続成分Jへの全帰属を証明した。Jは十九次元、一般階数四・混合階数八で、両純粋曲線は滑らかで同型である。既知成分は二十二となったが、全体の尽性は未証明。未知成分があれば一般階数四・非SNCであり、両純粋成分はそれぞれ特異三次式または零でなければならない。節点・尖点を含む被約既約三次曲線でも、中心モノドロミー、ゲージ次数1/2/3、他方pureの一意性まで延長した。混合項が非零のrank4でHに属さないものは次数三に限られる。今後はこの特異な次数三・可約・零の分岐へ主力を移す。元の全次数6模型の目標を維持し、Fl(3)の五成分と三重積の八成分の監査は保持する。階数二以下の閉部分概型自体の全既約分解・交叉・冪零構造は、全Poisson概型の一般階数二成分の分類とは別に扱う。

## 現在の到達点と確実性

以下の「証明」は原稿にある数学的証明と厳密有限計算を指し、形式証明・新規性の確定を意味しない。四次元積の混合階数（8×8行列）、Fl(3)のGaussian階数（8×8反対称行列）、多様体上での点ごとのPoisson階数を区別する。

| 対象 | 確定した主張 | 所在・検証 |
|---|---|---|
| S6 | Poisson概型はA7 | 主原稿 prop:surface |
| (P1)^3 | 被約八成分、次元13,10,10,10,9,9,9,9。各一般点は滑らか | nc-birat-3folds の commit 6887c8af698515785ae5da06bbb70f0abe75879b、cube:th:classification。尽性の独立読解、有理数接空間計算、印刷された八小行列式を再現。GIT・量子化は監査対象外 |
| Fl(3) | 被約五成分R,B,P−,P+,A、次元13,10,8,8,7。全て一般点で滑らか。Gaussian rank8なし、rank6の核は可換 | thm:flag-complete。支持分類・零因子分類・接ベクトル場・ガロア被覆と三次不変因子による尽性。独立論理点検済み |
| Fl(3)の概型 | Jacobi ideal Iは非根基。Pfaffian P∈sqrt(I)\I、三次共変式Cはsqrt(I)、15P+tr(bC)∈I | thm:flag-cubic-reduction, cor:flag-nonreduced。QQ行列1397×600の階数579→580と264乗数の恒等式を検証 |
| 切断への延長 | 三重積・Fl(3)の固定滑らかな次数6曲面への一意延長。Fl(3)の特殊部分は二重点 | thm:extension, thm:flagunique |
| P²×P²の成分 | **少なくとも二十二成分**。S20、Z_CC/Z_CT/Z_TC各17、Z_TT18、N_x/N_y各22、E_2,x/E_2,y各20、E_−1,x/E_−1,y各16、M19、K_s/K_vee各17、H_x/H_y各19、R_△19、P_net19、C17、L_CT/L_TC各16、J19 | cor:product-components。実際のPoisson族、群軌道微分、整数JD=0と非零小行列式から成分性を証明 |
| P²×P²のSNC部分 | SNC log symplectic軌跡の閉包はS,Z_CC,Z_CT,Z_TC,Z_TTの五成分で尽くす | thm:product-snc-closure。Chern指標、平面三次曲線E/C/T、対数接束。五成分は一般点で滑らか |
| P²×P²の一般二重構造 | N_x,N_yの一般閉点の完備局所環はC[[t1,…,t22,z]]/(z²) | thm:product-double。普遍的横断一次変形＋非零二次障害。二つの独立記号展開・論理監査済み。他の二十成分は一般点で滑らか |
| P²×P²の零因子切片 | s_Qτ_NがPoisson ⇔ adj(N)∈C Q。固定Q≠0の九次元切片のJacobi idealは八二次式で生成 | thm:product-adjugate。全行列変数の恒等式、概型としての同値も独立監査 |
| 二つの対角作用の成分 | K_s,K_veeは各17次元、一般混合rank8・一般点rank4。退化因子は三つの(1,1)因子で、行列rankは前者が全て2、後者が全て3 | thm:product-same-casimir-component、thm:product-dual-casimir-component。普遍括弧・Pfaffian恒等式とJ/Dの67/17証明書。閉因子条件で相異性を証明 |
| 滑らかな三次曲線を伴う成分 | H_yはA=0でBの全三次形式空間を支配し、一般fiber9次元。H_xは因子交換。各19次元・一般混合rank8・一般点rank4 | thm:product-elliptic-components。多項式族の普遍Jacobi、65/19証明書、三次形式射影rank10。固定三次式上のPGL3商は一般に一次元 |
| 全滑らか三次ファイバー | H_yのB≠0部分は滑らかな19次元、b0≠0座標はG_m×Mat3²。全ての滑らかなB上の概型ファイバーはPic⁰(E)∖{O_E}上のPGL3主束、滑らかな既約9次元 | thm:product-determinantal-chart。余因子一形式の自然性、明示逆写像、閉埋込みと既知成分の次元による同定。Beauvilleの族の最小分解を入力。一般Bでの三等分点による混合rank層別はthm:product-relative-picard |
| 三次接続成分J | Jは19次元、一般点で全Poisson概型は滑らか。一般Poisson階数4・混合階数8、両純粋零曲線は滑らかで同型。因子交換で不変。勾配からの十次元線型Poisson族を境界に含む | thm:product-cubic-connection-component、prop:product-cubic-gradient-boundary。Moore行列N=adj(M_t)M_−2tの普遍Jacobi・右Maurer–Cartan恒等式、Jacobi微分/族微分の65/19証明書、勾配境界の一次jetを厳密検証 |
| 滑らかな純粋成分上の全帰属 | Aの零曲線が滑らかならS∪P_net∪H_x∪J、Bが滑らかならS∪P_net∪H_y∪Jに属する。特にA=0、B滑らか、rank4なら必ずH_y | thm:product-smooth-pure-exhaustive。中心モノドロミー、有理ゲージの次数1/2/3、旗の次数d+e=9と双対像排除、次数三の行列式分解・Picard群の−2対応、他方pureの一意性。全分岐を複数の独立読解で確認 |
| 特異既約純粋成分の還元 | 節点・尖点でも射影モノドロミーは自明、原始ゲージは次数1/2/3、一般Smith型001/011/012。非零混合項と一方pureを固定すると他方pureは一意。次数1はnet、次数2はH | thm:product-smooth-cubic-gauge-degree、thm:product-singular-irreducible-rankfour-reduction。一般点の格子・大域可除性とHartogs延長だけを使う。特異点での型の一定性、次数三の全帰属は未証明 |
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

1. **両純粋成分が特異または零である一般階数四を尽くす。** 階数二と片側smooth pureの全帰属は解決したため再探索しない。最初は節点・尖点を持つ既約三次式を片側に固定し、次数三・一般Smith型012のゲージを調べる。次数1/2/3への上界、次数1のnet帰属、次数2のH帰属は解決した。未解決なのは特異点での局所格子と、正規化上の旗の零次元補正である。原始行列の基点と余核の局所型を明示し、滑らかな場合のd+e=9に代わる式、像曲線の次数、二つの線型行列への分解が成立する範囲を決める。次に被約可約・非被約・純粋零へ進む。A=0ではco-Higgs条件と残るBの線型適合式を併用する。二十二を全成分数の予想として固定しない。
2. **新成分Jと既存階数四成分の特異境界を整理する。** 滑らかな純粋成分上の全構造はS/net/H/Jで尽くした。JのMooreパラメーターが二等分点へ近づく極限、三次式が節点・尖点・可約へ退化する極限を、H_x/H_yの特異行列式表示と比較する。K_s/K_veeの三つの(1,1)因子、Mの一般退化因子、CとLの非SNC因子も用い、残る特異純粋成分上での閉条件・標準形を作る。既証の全rank2帰属を境界の制約として使う。
3. **Casimir局所構造と境界を詰める。** π_sにはK_sとP_net、双対CasimirにはK_vee,H_x,H_yが通ることは確定した。線型切片の修正CYBE記述を全局所変形と混同せず、三次Kuranishi写像で他の通過成分を制約する。これら以外の通過成分とMとの境界関係も残る。全放射支持h_p⊗h_qがR_△に入ることは解決したので再探索しない。固定双一次零因子切片とSNC部分も解決済み。
4. **Fl(3)の概型構造・文献整理。** 五成分の尽性は再探索せず、Pfaffianの冪零指数、交叉と埋め込まれた成分を後続課題とする。全モデルの新規性の調査、特異切断、商・量子化は主分類の進展に応じて進める。

## 先行研究と入力の範囲

Kuznetsov–Prokhorov Theorem 1.2(vi)を模型分類に用いる。Fl(3)の尽性にはLPT2013 Theorem 1.1、Lemma 2.5、Theorems 1.2/3.2/3.3を各仮定を確認して用いる。Picard数1のTheorem 9.1を直接適用しない。Kuster arXiv:2503.14446v3, Theorem 5.7にはprimitive三族R,B,Aの先行する分類主張があり、その三族の新規性は主張しない。本稿の尽性はこの定理に依存しない。適用範囲の注意とExample 5.6の補足記述に対する明示例は本文とノートに保持する。

四次元積のSNC部分で使うのはPym2018 Proposition 5.14の一般公式。Okumura2020 Theorem 1.2とPym Exercise 5.17の因子次元≥3という仮定をP²へ拡張しない。モノポール初期点はFKMM1999 §1.2（訂正版v6、SL2）とPym Example 5.7に由来する既知構成。対称余随伴軌道のKKSとr行列のpencilはDonin–Gurevich1995、Gurevich–Panyushev1994の既知構成で、GSV2012 Proposition3.1・§5.2のr行列分類は全Poisson構造の尽性を意味しない。構成の既知性と、射影積上の成分認定・追加変形を区別する。Beauville2000 Propositions3.1,3.3、Remark3.4の線型行列式表示と非有効な次数零直線束の対応を相対商と三次ゲージの分解に用いる。Buchweitz–Pavlov2024 Theorem A (1.3)、Remark1.4(b)、Theorem2.3と§§2.5–2.7は、Moore行列による全表示、次数九の三倍写像、核・余核の群法則を与える既知入力であり、出版元の原本を確認した。この対応の既知性と、Poisson族Jの普遍Jacobi・成分認定・滑らかな純粋成分上の尽性を区別する。CPV2009 Theorem1.2と§§1.5,4–5は射影空間の有理写像由来の余次元q葉層を扱う既知研究であり、積上のGaussian同型や階数四への変形を含む全Poisson概型での成分性を直接与えない。Nori1983 p307、§6 Proposition6.5/Example6.7は被約既約三次補集合の基本群Z/3を与える既知入力である。本稿のネット尽性と滑らかな純粋成分上の還元は、これに残差行列・Smith指数・格子の旗を組み合わせる。安定分岐の代数可積分性にはDruel2018 Theorem6.1/Proposition8.4を用い、著者訂正文も確認した。定理の仮定と本研究の追加論法を区別する。Hua–Polishchukの鎖・複体モジュライの一次資料も比較し、次数差3,3の固定線束二矢印鎖の標準括弧が零でJとは異なることを、研究ノートの明示零ホモトピーで確認した。別のモジュライ問題による同定は未確認。二十二成分、Jの構成、滑らかな純粋成分上の尽性、一般二重構造・相対ファイバー・切片・還元定理・三次障害の文献上の新規性は未確認。書誌と参照箇所はIntroduction、`papers/references.bib`、研究ノートに集約する。

## 再現・組版・正本

Python 3.12.16 / SymPy 1.14.0。check_product.py --full-model は標準Pythonのみで84基底・160 Jacobi二次式・2480項と既存成分の証明書を再生成する。三次接続成分の厳密検証では check_smooth_pure_degreeone.py、check_product_moore_family.py、check_product_cubic_connection_component.py を実行した。十八個の独立行列変数での次数一Jacobi簡約、Moore族の全パラメーターに関する六十四Jacobi恒等式・右Maurer–Cartan表示・勾配極限の一次jet、およびJの65/19接空間証明書を厳密に確認した。新しい証明は、中心モノドロミー、局所graded格子とSmith型一定性、次数1/2/3、旗の次数と被覆の全場合、二行列分解・Picard対応、他方pureの一意性、全滑らか軌跡の帰属まで複数の独立読解を経た。節点・尖点への拡張では一般点の議論と有限点で使えない議論を分離し、原稿を独立読解した。新しい大規模計算を行ったわけではない。これらの原稿上の証明と厳密計算を、形式証明器による証明とは区別する。形式証明器は未使用であり、新規性の文献調査も未完了である。既存の階数二全分類・非被約net四型・Plücker関係・共変量・二十一成分の証明書は保持し、今回再実行したとは扱わない。Nori・Druelの原本と訂正文の既確認を保持し、今回はBuchweitz–Pavlovの一次資料と適用仮定も確認した。実際の実行コード一覧はREADME。

先のLuaLaTeX実行は、formatが欠落して本文読み込み前に停止した。LuaTeX-jaの欠落も確認済み。v0.18の本文組版は未確認で、PDF・SyncTeXは未生成。通常環境では `latexmk papers/poisson-dp6.tex`、出力先 `build/`。ラベル・参照・引用・環境・inputの静的整合を確認し、VS Code設定とソースを維持する。著者欄は空。

正本は `uedakazushi/poisson-dp6/main`。2026-12-06のcollaborator照会ではshinnosukeokawaはpublic repoのreadのみで、共同編集権限の証拠とは扱わない。権限・著者情報は変更しない。区切りに本repoを保存した後、最新hubの対応項目だけを更新する。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（重要性、新規性、理解、応用、正確性、実現性）により優先度を変更でき、重要な変更理由・元の目標の既解決点と残課題を現行方針へ簡潔に統合する。証明済み・条件付き・未完成・予想・計算観察を分け、既知結果と研究成果、今回の論理点検・計算・形式証明を混同しない。一次資料を確認し、Introductionで仮定と新規性の関係を説明し、未確認事項を推測しない。公表論文は現在有効な証明を完全に保持し、研究ノートは未公表の着想・障害を整理し、会話ログや更新履歴を蓄積しない。旧版や重複・再生成可能な中間物を残さず、現行一式だけで研究再開できるようにする。

GitHub管理を開始したため、このrepoの `main` を正本とし、区切りごとにユーザーの追加承諾なく通常コミットとpushを行ってよい。force pushやGitHub Actionsの追加・起動はしない。他の作業者の変更を保持し、15〜30分程度を目安に保存する。Libraryへの定常二重保存やZIP作成は不要で、push失敗時の緊急保存または明示指示時に利用する。既存Library資料は明示指示なく削除しない。PDFは原則Git管理せずソースと検証に必要な最小限の再現資産を保持する。保存前に参照、必要な組版・検算を可能な範囲で確認し、生成・証明検証・計算・組版・push・hub更新の状態を区別する。

研究の区切りでは対象repoの現行方針・ノート・本文・READMEを先に保存してから、最新のresearch-hubを確認し主要到達点、主張の確実性、未解決の核心、次の一手、依存、正本・実際の確認日をhubの該当項目へ通常コミットで更新する。詳細todoや証明をhubへ重複させない。hub更新ができなければ対象成果を保存し、未反映理由を報告する。ルートAGENTS.mdも同じ義務を規定する。
