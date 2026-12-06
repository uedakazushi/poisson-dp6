# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-06 / v0.11。再開時は本書、[AGENTS.md](AGENTS.md)、必要な[主原稿](papers/poisson-dp6.tex)・[研究ノート](notes/research_notes.md)の順に読む。全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 研究固有の目標と達成基準

基礎体は C。滑らかな次数6のdel Pezzo多様体（曲面S6、三重積(P1)^3、旗三様体Fl(3)、四次元積P2×P2）上の **Poisson概型の被約既約成分の完全分類を最優先** とする。全成分の構成、次元、尽性、非包含性、一般点の局所構造を証明した後、交叉・冪零構造・自己同型商・相対問題・量子化へ進む。特異・錐型は現段階の対象外。

**最優先はP²×P²の完全分類である。** Fl(3)の五成分と三重積の既存八成分の監査を保持し、四次元積に集中する。現在は十六成分を確定したが、それらの尽性は未証明。SNC部分の五成分に加え、二種類の対角作用と滑らかな零三次曲線を持つ平面への射影を伴う成分が実在する。従ってSNC族や放射支持だけによる尽性は成立しない。一般階数二では、一方の純粋成分が零かつ混合階数四以上の分岐を完全に処理した。固定した一般三次形式上では、明示族が支配する商成分の楕円性と次数三の同種写像を確定した。残る支持・両純粋成分非零の場合と、一般階数四の全構造を優先する。全次数6模型を通じた元の目標は維持する。

## 現在の到達点と確実性

以下の「証明」は原稿にある数学的証明と厳密有限計算を指し、形式証明・新規性の確定を意味しない。四次元積の混合階数（8×8行列）、Fl(3)のGaussian階数（8×8反対称行列）、多様体上での点ごとのPoisson階数を区別する。

| 対象 | 確定した主張 | 所在・検証 |
|---|---|---|
| S6 | Poisson概型はA7 | 主原稿 prop:surface |
| (P1)^3 | 被約八成分、次元13,10,10,10,9,9,9,9。各一般点は滑らか | nc-birat-3folds の commit 6887c8af698515785ae5da06bbb70f0abe75879b、cube:th:classification。尽性の独立読解、有理数接空間計算、印刷された八小行列式を再現。GIT・量子化は監査対象外 |
| Fl(3) | 被約五成分R,B,P−,P+,A、次元13,10,8,8,7。全て一般点で滑らか。Gaussian rank8なし、rank6の核は可換 | thm:flag-complete。支持分類・零因子分類・接ベクトル場・ガロア被覆と三次不変因子による尽性。独立論理点検済み |
| Fl(3)の概型 | Jacobi ideal Iは非根基。Pfaffian P∈sqrt(I)\I、三次共変式Cはsqrt(I)、15P+tr(bC)∈I | thm:flag-cubic-reduction, cor:flag-nonreduced。QQ行列1397×600の階数579→580と264乗数の恒等式を検証 |
| 切断への延長 | 三重積・Fl(3)の固定滑らかな次数6曲面への一意延長。Fl(3)の特殊部分は二重点 | thm:extension, thm:flagunique |
| P²×P²の成分 | **少なくとも十六成分**。S20、Z_CC/Z_CT/Z_TC各17、Z_TT18、N_x/N_y各22、E_2,x/E_2,y各20、E_−1,x/E_−1,y各16、M19、K_s/K_vee各17、H_x/H_y各19 | cor:product-components。実際のPoisson族、群軌道微分、整数JD=0と非零小行列式から成分性を証明 |
| P²×P²のSNC部分 | SNC log symplectic軌跡の閉包はS,Z_CC,Z_CT,Z_TC,Z_TTの五成分で尽くす | thm:product-snc-closure。Chern指標、平面三次曲線E/C/T、対数接束。五成分は一般点で滑らか |
| P²×P²の一般二重構造 | N_x,N_yの一般閉点の完備局所環はC[[t1,…,t22,z]]/(z²) | thm:product-double。普遍的横断一次変形＋非零二次障害。二つの独立記号展開・論理監査済み。他の十四成分は一般点で滑らか |
| P²×P²の零因子切片 | s_Qτ_NがPoisson ⇔ adj(N)∈C Q。固定Q≠0の九次元切片のJacobi idealは八二次式で生成 | thm:product-adjugate。全行列変数の恒等式、概型としての同値も独立監査 |
| 二つの対角作用の成分 | K_s,K_veeは各17次元、一般混合rank8・一般点rank4。退化因子は三つの(1,1)因子で、行列rankは前者が全て2、後者が全て3 | thm:product-same-casimir-component、thm:product-dual-casimir-component。普遍括弧・Pfaffian恒等式とJ/Dの67/17証明書。閉因子条件で相異性を証明 |
| 滑らかな三次曲線を伴う成分 | H_yはA=0でBの全三次形式空間を支配し、一般fiber9次元。H_xは因子交換。各19次元・一般混合rank8・一般点rank4 | thm:product-elliptic-components。多項式族の普遍Jacobi、65/19証明書、三次形式射影rank10。固定三次式上のPGL3商は一般に一次元 |
| 固定三次形式上の商成分 | 明示族が支配する9次元fiber成分のPGL3_x有理商Zは、滑らかな射影モデルが楕円曲線。C=E/μ3からC→Z→E_invの合成は次数3 | prop:product-elliptic-parameter-curve。二次・三次トレース不変量と極の次数、Riemann–Hurwitz。Z=CかE_invか、全fiberの幾何的既約性は未決。独立読解と普遍恒等式の厳密検算済み |
| 一般階数二の高混合階数部分 | π²=0、一方の純粋成分零、混合rank≥4なら、A=B=0で標準×標準Casimir π_sの群軌道・非零スカラー倍に限る。混合rankは8 | thm:product-ranktwo-highmixed。像の飽和・直線束次数・JacobiからQP=tIを導く幾何的証明。独立読解・全行列括弧検算済み |
| 双対Casimir点 | 混合rank8、接空間29。全二次障害は零、内在的三次障害は非零。K_vee,H_x,H_yの少なくとも三成分を通る | prop:product-casimir-obstruction、thm:product-elliptic-components。全通過成分は未決。接空間の線型切片は修正CYBE概型×A1だが、全局所変形とは同一視しない |

四次元積の証明本文は主原稿から読む [papers/sections/product_classification.tex](papers/sections/product_classification.tex)。主原稿は引き続き `papers/poisson-dp6.tex` で、独立した別論文ではない。混合階数二の全支持を、外積非零のLie型と外積零の放射型に分けた必要十分条件・線形解表もここに収録する。これは全成分の尽性とは区別する。

## 残る核心と次の具体的な着手

1. **一般階数二の残る分岐を尽くす。** 一方の純粋成分が零の場合、高い混合階数はπ_s一軌道へ還元済み。残る混合階数一・放射支持を共鳴表から既知成分へ帰属させ、両純粋成分非零の場合の接分布を調べる。三角形型の三共鳴直線とその16次元族は有用な未処理入力であり、追加成分とはまだ数えない。
2. **一般階数四を幾何的に分類する。** 純粋成分A,Bの零曲線の型を使い、H_x,H_yの三次形式空間への射影が残る一般構造を捕捉するかを調べる。固定した一般の滑らかな三次式上では、構成した商成分Zの楕円性は証明済み。C=E/μ3→Z→E_invの次数対(1,3)/(3,1)を決め、全fiberの幾何的既約性を調べる。I4とdetRもE_invへ降りるので、低次トレース以外の軌道再構成または共変量が必要である。K_s,K_veeの三つの双一次退化因子とMの非SNC退化因子を併せて比較する。十六という下界を全成分数の予想として固定しない。
3. **Casimir局所構造と境界を詰める。** K_vee,H_x,H_yの三成分が通ることは確定した。線型切片の修正CYBE記述を全局所変形と混同せず、三次Kuranishi写像で他の通過成分を制約する。π_sがK_s以外のどの成分に属するか、Mとの境界関係も残る。混合rank2支持表、接線型conic+line、13次元のh_p⊗h_q族を使う。固定双一次零因子切片とSNC部分は解決済みなので再探索しない。
4. **Fl(3)の概型構造・文献整理。** 五成分の尽性は再探索せず、Pfaffianの冪零指数、交叉と埋め込まれた成分を後続課題とする。全モデルの新規性の調査、特異切断、商・量子化は主分類の進展に応じて進める。

## 先行研究と入力の範囲

Kuznetsov–Prokhorov Theorem 1.2(vi)を模型分類に用いる。Fl(3)の尽性にはLPT2013 Theorem 1.1、Lemma 2.5、Theorems 1.2/3.2/3.3を各仮定を確認して用いる。Picard数1のTheorem 9.1を直接適用しない。Kuster arXiv:2503.14446v3, Theorem 5.7にはprimitive三族R,B,Aの先行する分類主張があり、その三族の新規性は主張しない。本稿の尽性はこの定理に依存しない。適用範囲の注意とExample 5.6の補足記述に対する明示例は本文とノートに保持する。

四次元積のSNC部分で使うのはPym2018 Proposition 5.14の一般公式。Okumura2020 Theorem 1.2とPym Exercise 5.17の因子次元≥3という仮定をP²へ拡張しない。モノポール初期点はFKMM1999 §1.2（訂正版v6、SL2）とPym Example 5.7に由来する既知構成。対称余随伴軌道のKKSとr行列のpencilはDonin–Gurevich1995、Gurevich–Panyushev1994の既知構成で、GSV2012 Proposition3.1・§5.2のr行列分類は全Poisson構造の尽性を意味しない。構成の既知性と、射影積上の成分認定・追加変形を区別する。十六成分・一般二重構造・楕円商・切片・還元定理・三次障害の文献上の新規性は未確認。書誌と参照箇所はIntroduction、`papers/references.bib`、研究ノートに集約する。

## 再現・組版・正本

Python 3.12.16 / SymPy 1.14.0。`check_product.py --full-model` は標準Pythonのみで84基底・160 Jacobi二次式（独立性も確認）・2480項と成分の証明書を再生成する。v0.11では新しい三本 `check_product_casimir_components.py`, `check_product_elliptic.py`, `check_product_ranktwo.py` と、入力の `check_product.py --full-model`, `check_casimir_obstruction.py` を実行し、全assert成功。新しい三本は独立担当による再実行と証明読解も終えた。楕円商の証明も独立監査し、トレース不変量とWeierstrass式を厳密補間で確認、三次不変量は独立な全変数記号展開でも照合した。残る既存検算・外部cube監査の固定commitと実行方法はREADME・ノートを参照。以前のflag等の実行記録を今回の再検証とは読み替えない。形式証明器は未使用。

v0.11でLuaLaTeXを実行したが、formatが欠落して本文読み込み前に停止した。LuaTeX-jaの欠落も確認済み。PDF・SyncTeXは未生成で、原稿由来の組版エラーの有無は未確認。通常環境では `latexmk papers/poisson-dp6.tex`、出力先 `build/`。ラベル・参照・引用・環境・inputの静的整合を確認し、VS Code設定とソースを維持する。著者欄は空。

正本は `uedakazushi/poisson-dp6/main`。2026-12-06のcollaborator照会ではshinnosukeokawaはpublic repoのreadのみで、共同編集権限の証拠とは扱わない。権限・著者情報は変更しない。区切りに本repoを保存した後、最新hubの対応項目だけを更新する。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（重要性、新規性、理解、応用、正確性、実現性）により優先度を変更でき、重要な変更理由・元の目標の既解決点と残課題を現行方針へ簡潔に統合する。証明済み・条件付き・未完成・予想・計算観察を分け、既知結果と研究成果、今回の論理点検・計算・形式証明を混同しない。一次資料を確認し、Introductionで仮定と新規性の関係を説明し、未確認事項を推測しない。公表論文は現在有効な証明を完全に保持し、研究ノートは未公表の着想・障害を整理し、会話ログや更新履歴を蓄積しない。旧版や重複・再生成可能な中間物を残さず、現行一式だけで研究再開できるようにする。

GitHub管理を開始したため、このrepoの `main` を正本とし、区切りごとにユーザーの追加承諾なく通常コミットとpushを行ってよい。force pushやGitHub Actionsの追加・起動はしない。他の作業者の変更を保持し、15〜30分程度を目安に保存する。Libraryへの定常二重保存やZIP作成は不要で、push失敗時の緊急保存または明示指示時に利用する。既存Library資料は明示指示なく削除しない。PDFは原則Git管理せずソースと検証に必要な最小限の再現資産を保持する。保存前に参照、必要な組版・検算を可能な範囲で確認し、生成・証明検証・計算・組版・push・hub更新の状態を区別する。

研究の区切りでは対象repoの現行方針・ノート・本文・READMEを先に保存してから、最新のresearch-hubを確認し主要到達点、主張の確実性、未解決の核心、次の一手、依存、正本・実際の確認日をhubの該当項目へ通常コミットで更新する。詳細todoや証明をhubへ重複させない。hub更新ができなければ対象成果を保存し、未反映理由を報告する。ルートAGENTS.mdも同じ義務を規定する。
