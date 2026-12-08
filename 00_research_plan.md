# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-08 / v0.52。正本は [uedakazushi/poisson-dp6 の main](https://github.com/uedakazushi/poisson-dp6)。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。本書と [AGENTS.md](AGENTS.md) を読み、下表から今回扱う課題だけを選ぶ。旧会話・旧bundle・ノート全体の通読は再開条件にしない。

## 1. 目標と現在地

**最優先目標は、複素数上の P²×P² の Poisson 概型の被約既約成分の完全分類。** 各成分の構成・次元・一般点の局所構造・相異性と、既知成分の和が全閉点を覆う尽性を証明する。自己同型商、量子化、全ての特殊点の局所環は、主分類への寄与に応じて扱う。滑らかな次数6模型を対象とし、特異・錐型は現段階の対象外。

認定済み成分は **少なくとも98**。一般Poisson階数2の成分は正確に8、認定済みの一般階数4成分は90。一般点で滑らかな成分は77、一般横断二重は16、横断長3は3、長4は2成分である。17次元の成分は30、16次元は48。98を総数の予想として固定しない。全rank≤2点の帰属、rank≤2閉部分概型そのものの成分・冪零構造、両pureを零に固定した部分概型P0の成分数は別の主張である。

未知成分があれば一般rank4・非SNCで、両純粋三次式は各々「零または三一次式の積（重複可）」となる範囲に限られる。全rank2、被約既約pure、二次曲線＋直線pureは帰属済み。これを使って探索範囲を絞る。

## 2. 次に解く課題と着手方法

| 優先 | 入力・最初の作業 | 達成基準と再開先 |
|---|---|---|
| 1 | 二重直線の定数最小境界 `U|a=0=E10`。半単純 `(c,σd)` の残余と平行移動 `(c,1)` を、全48混合・10pure係数から解く。Jordan `(c+d,d)` は全帰属済み | 全例外値を保持した帰属または新成分認定。半整数共鳴・全Jordan・半単純w≠0は再探索しない。半単純の二変数Z族・w=t=0残余と平行移動型の入力は[境界ノート](notes/product_line_boundaries.md#doubleline-minimal-boundary)を参照 |
| 2 | 三角形のR,S同時非零：無限遠が対数的な六行列・六三次式で、P=Q=0も保持し、R,Sの比例・独立可換・非可換を分ける | 全係数解を既知成分へ帰属させるか、実族と全Jacobi微分で新成分を認定する。片側が零の全切片は再探索しない。[具体入力](notes/product_line_boundaries.md#triangle-next)、原稿 `cor:product-triangle-one-affine-exhaustive` |
| 3 | P0の一般支持：mixed6では両側の括弧像が全sl3となる非Lie型を扱う。mixed7では最小冪零以外の跡直交元をJordan型で分ける | 最大放物支持を持つ全mixed6はMへ帰属済み。余次元一障害と外積核で残る支持対を絞る。mixed4/5の残部も保持する。[純混合ノート](notes/product_pure_zero.md#general-support)、原稿 `thm:product-puremixed-parabolic-membership` |

二重直線の零境界は最高次係数を含め全帰属した。最高次束の相互積零・四入力への還元、Pの全正常化、正則Pの有限表と全例外枝を合わせた結論であり、最高次を零に固定した切片だけの主張ではない。A0はF4、C主部はB^triangleへ実射影退化で帰属する。一変数三重T_dl^(3)、二重開軌道対O_x/y^dc,(2)、滑らかな共点対R_ccと、その対称表示・磁気余接束表示も保持する。

非零最小一次境界bE10では、全補完が二つの正常族に尽くされ、最高次K=L=0と一般rank2が全式から従う。従って全rank2の既存帰属定理で完了し、残る最小境界を定数E10に絞った。定数境界のJordan型からは16次元・一般mixed4・一般rank4の滑らかな開軌道対O_x/y^(dc,J)を認定した。第一pureの単純線がPoisson不変でないことにより、同じ純粋型の旧O_x/y^dcと区別する。全境界共通の十行列式・八純粋式と最高次束の冪零性を新しい解析の入口とし、零境界固有の相互積零性は流用しない。

定数E10の半単純Cでは十九変数の必要十分切片を用いる。σ=0でcd²項が非零の枝、σ=1でc²項が非零の枝、σ=1/2でd³項が非零の全枝は帰属済み。半整数共鳴の二正常族は全パラメーターで I⊂E_x^ns、II⊂R_cc となる。IIの代表点ϑからR_ccの対称正常形へ移る実Poisson直線と合法な射影変換を構成した。全接空間19・実軌道16に対し、四次までの真の初項から局所次元は正確に17、横断接錐の台は一本の直線となる。全完成局所環や通過成分の一意性は未決である。

Jordan C=(c+d,d) は r=0 も含め全閉点の帰属を完了した。r≠0のz=0枝は既存Q_y^(3)、z≠0はO_x^(dc,J)。r=0の最後の二変数族にはC_x^trへの実Poisson pencilを与え、独立境界束と零境界の既存尽性を合わせた。半単純の残部 u=v=F3=0 ではw≠0を全帰属し、w=0,t≠0も既帰属枝と具体的有限残余へ絞った。次は二変数Z_(j,σ)、w=t=0の残余、平行移動C=(c,1)を扱う。これらが残るため全定数型の尽性はまだ主張しない。

三角形の一般三境界、共点・三重直線型の尽性も残る。各入力では零係数・共鳴値・純粋係数比を保持する。成分認定には実族の幾何・全Jacobi微分・相異性を使う。非被約局所環には族全体に沿う横断変形と余核障害を合わせ、固定点での補正の失敗を真の障害と混同しない。全体の尽性は未完であり、98を総数と予想しない。

局所環は分類を助ける特殊点から調べる。ω0の全三枝・被約完備環・非零平方零元、Ξ0の局所次元17・同じB^△上の少なくとも二形式枝は確定済み。ω0の全準素分解、Ξ0の残る枝と冪零層、Casimir全局所環は未完。Ξ0の接錐上界の残余平面・直線は実枝として数えない。[局所構造ノート](notes/product_local_geometry.md) を参照する。

## 3. 確定結果を使う入口

詳細な成分一覧と証明は主原稿が正本。ここでは探索を省ける範囲と主題への入口だけを記す。原稿の定理・式番号は節再編で変わり得るため、再開には安定したTeXラベルを用いる。

| 範囲 | 確定したこと | 参照先 |
|---|---|---|
| 全成分の下界と一般局所環 | 98成分。一般滑らか77、一般二重16、長3はQ^(3)交換対とT_dl^(3)の3成分、長4はQ^(4)交換対。長3の二種類の環を区別する | [原稿案内](papers/README.md)、`cor:product-components` |
| 全rank2 | 一般rank2の8成分の尽性。全rank2点の既知成分への帰属 | [rank2ノート](notes/product_rank_two.md)、`cor:product-eight-ranktwo-components` |
| 一方pureが被約既約 | 滑らか・節点・尖点を含め全帰属。Hの全滑らか三次ファイバーとJの構成 | [楕円・Casimirノート](notes/product_elliptic_and_casimir.md)、`thm:product-integral-pure-exhaustive` |
| 二次曲線＋直線pure | 割線・接線、全モノドロミー・水平残余を含め全帰属 | [二次曲線ノート](notes/product_conic_reduction.md)、`thm:product-conic-line-pure-exhaustive` |
| 三角形境界 | 全一境界、全定数二境界、S=0またはR=0の全片側アフィン切片を帰属。最小Qの全gradingを含む | [直線境界ノート](notes/product_line_boundaries.md) |
| 二重直線境界 | 正則境界、最小共通核・共通像の全補完、最高次を含む零境界の全閉点を帰属。bE10の全補完はrank2。定数E10の全尽性は未完 | [直線境界ノート](notes/product_line_boundaries.md)、`thm:product-doubleline-zero-boundary-exhaustive`、`thm:product-doubleline-minimal-linear-completion` |
| 定数境界のJordan型 | 全48+10係数・全閉点を帰属。O_x/y^(dc,J)の四変数族、J1⊂Q_y^(3)、r=0の実pencilを含む | [Jordan型の全帰属](papers/sections/product_doubleline_minimal_constant_exceptional.tex)、`thm:product-doubleline-constant-jordan-exhaustive` |
| 半整数共鳴の第二正常族 | 全II⊂R_cc。代表点ϑの局所次元17、横断接錐の台は一本の直線。全局所環は未決 | [実変形と四次障害](papers/sections/product_doubleline_constant_half_geometry.tex)、`prop:product-doubleline-constant-half-second-membership`、`thm:product-doubleline-constant-half-local` |
| 零境界からの新しい成分 | T_dl^(3)は16次元・一変数三重、O_x/y^dc,(2)は16次元二重開軌道、R_ccは17次元滑らか・両pure共点三直線。E_x/y^nsとO_x/y^dcも保持 | [三次障害](papers/sections/product_doubleline_highest_cubic.tex)、[追加枝の成分](papers/sections/product_doubleline_highest_exceptional.tex) |
| 三角形／零pureの成分 | Z_x/y^(△,3)、Z_x/y^(△,4)は16次元・一般点滑らか・一般rank4。比例最高次の残余ρ、χはその二重直線境界 | [成分の構成](papers/sections/product_triangle_zero_pure_components.tex)、`thm:product-triangle-zero-pure-components` |
| P0と特殊点 | P0は少なくとも4成分。所定の片側aff1⊕aff1のmixed4を帰属。mixed6の最大放物支持は全てMへ帰属し、Mは因子交換不変。mixed7の跡直交元は非最小冪零。特殊点の局所構造は上記 | [純混合](notes/product_pure_zero.md)・[局所構造](notes/product_local_geometry.md) |
| 他の次数6模型 | 曲面S6はA7。Fl(3)は被約5成分13,10,8,8,7で全体は非被約。三重積は指定外部版の8成分を監査 | [模型・旗ノート](notes/models_and_flag.md) |

## 4. 正本の役割・依存・確認状態

- [主原稿](papers/poisson-dp6.tex)：主張の正確な仮定と十分な証明。本文を持つ主原稿であり、分割ソースも同じ論文の一部。
- [研究ノート入口](notes/research_notes.md)：具体入力、着想、障害、例・反例から主題別ノートへ進む。原稿の証明を全文複製しない。
- [計算案内](computations/README.md)：各検証の主題・対応結果・実行コマンド・依存・確認範囲。必要な群を選び、全検証の再実行は具体的な理由がある場合に限る。
- [文献ノート](notes/literature.md) と [BibTeX](papers/references.bib)：一次資料の確認箇所、仮定、新規性の未確認点。Introductionで本研究との関係を説明する。

三重積の外部入力は `nc-birat-3folds` の commit `6887c8af698515785ae5da06bbb70f0abe75879b`、`monograph/classification_cube.tex` の `cube:th:classification`。指定版の尽性・一般正則性・八つの小行列式まで監査済みで、GIT・量子化は範囲外。未公表他研究の結果を無条件に使わず、必要な版・仮定を模型ノートで確認する。

本版ではIIの全帰属を与える十変数族・実直線・全パラメーター座標変換と、ϑの全84方向のJacobi微分・真の四次初項を検証した。Jordan全閉点の有限場合分け、J1とQ_y^(3)の普遍同定、残る二変数族からC_x^trへの実pencil、半単純w≠0とw=0,t≠0の有限還元を点検した。帰属・局所次元の論証と厳密QQ計算を合わせ、固定切片の閉点還元から全概型の根基性は推測しない。全既存定理・計算の一括再検証、形式証明器による確認はしていない。全体の尽性と文献上の新規性は未確定。

検証入口の構文・CLI・import依存・文書リンクの静的監査、組版と数学的検証の詳しい状態は[原稿案内](papers/README.md)と[計算案内](computations/README.md)に記す。通常の組版は `latexmk papers/poisson-dp6.tex`、LuaLaTeX・LuaTeX-ja・latexmk・BibTeXを用い、PDFとSyncTeXは `build/`。日本語パッケージとフォントを含むTeX Live環境が必要。著者欄は空。2026-12-08のcollaborator照会でshinnosukeokawaは公開repoのreadのみと確認し、共同編集権限の根拠とはしない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（数学的重要性、新規性、理解の深化、応用、正確性、実現可能性）から目標と優先度を柔軟に改める。重要な変更では理由と、元の目標の既解決部分・残課題を簡潔に示し、履歴を積み上げず現行方針を書き直す。証明済み・追加仮定付き・未完成・予想・計算観察を区別し、主要主張の仮定・依存・証明箇所・未解決点を明記する。原稿上の証明、今回の独立読解、計算、形式証明、新規性を混同せず、誤りは依存先・本文・要約・方針・hubまで訂正する。

公表論文は日本語LuaLaTeXを原則とし、重要な先行研究は一次資料で仮定・適用範囲・書誌を確認してIntroductionで具体的に比較する。未確認の文献内容は推測しない。他研究の入力には定理・仮定・版・出典を付す。研究価値と論理的まとまりから分割・統合を判断し、主原稿は `papers/poisson-dp6.tex` に本文を置く。新規原稿・組版整備ではresearch-hubの `papers/paper-template.tex` と `papers/README.md` を参照する。価値ある成果と十分な証明は現行論文に保持し、研究ノートは着想・反例・障害・計算・文献比較を整理する。日誌、全試行履歴、旧原稿の保存で代用せず、本文の証明を全文重複させない。

現在の研究を理解・再開・検算できる方針・ノート・論文と最小限のコード・入力・証明書・再現手順を保持する。日付・版・記法・参照・実行依存を整合させ、旧ZIP・旧版・バックアップ・ログ・キャッシュ・組版中間物は現行一式に含めない。再取得困難な有用情報は簡潔に保存し、数学的内容や検証可能性を固定容量へ合わせて削らない。Git履歴の改変は行わない。

GitHub管理開始済みなので、このrepoの **mainを正本** とし、区切りごとに追加承諾なく通常コミットとpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。他者・並行変更を保持し、force pushとGitHub Actionsの追加・起動はしない。Libraryへの定常二重保存やZIP作成は不要。push不能時の緊急保存または別途指示時のみLibraryを使える。既存Library資料は明示指示なく削除しない。GitHub移行前の研究では区切りごとに最新bundleとPDFを承諾なくLibraryへ保存し、移行時は有効な内容と再現資産の反映を確認してからmainを正本にする。PDFはGitで原則追跡しない。

保存前に必要な検算・組版・参照・欠落を可能な範囲で確認する。research-hubのlatexmk・VS Code設定を参照し、原稿移動時はinput・文献・README・方針・ビルド/エディタ参照を一緒に直す。生成、証明検証、計算、組版、GitHub反映、Library保存、hub更新は別の状態として、実際に確認したことだけ報告する。

**研究の区切りには、まず対象repoの原稿・ノート・方針・READMEを更新してmainへ保存し、その結果に基づきresearch-hubの該当項目も更新する。** hubの最新READMEとAGENTS.mdを読み、他研究・並行変更を保持して通常コミットでmainへ反映する。対象は主要到達点・確実性・未解決の核心・次の一手・依存・正本/再開先・実際の確認日で、詳細todo・証明・履歴は重複させない。実質的変化がなければ日付だけを更新しない。対象保存とhub更新の成否を別々に確認し、hubが更新できなければ成果を保存して未反映内容と理由を報告する。対象repoのAGENTS.mdにもこの保存方針とhub義務を具体的に保持する。
