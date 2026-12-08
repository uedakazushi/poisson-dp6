# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-08 / v0.48。正本は [uedakazushi/poisson-dp6 の main](https://github.com/uedakazushi/poisson-dp6)。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。本書と [AGENTS.md](AGENTS.md) を読み、下表から今回扱う課題だけを選ぶ。旧会話・旧bundle・ノート全体の通読は再開条件にしない。

## 1. 目標と現在地

**最優先目標は、複素数上の P²×P² の Poisson 概型の被約既約成分の完全分類。** 各成分の構成・次元・一般点の局所構造・相異性と、既知成分の和が全閉点を覆う尽性を証明する。自己同型商、量子化、全ての特殊点の局所環は、主分類への寄与に応じて扱う。滑らかな次数6模型を対象とし、特異・錐型は現段階の対象外。

認定済み成分は **少なくとも92**。一般Poisson階数2の成分は正確に8、認定済みの一般階数4成分は84。一般点で滑らかな成分は74、一般横断二重は14、横断長3と長4は各2成分である。17次元の成分は29。92を総数の予想として固定しない。全rank≤2点の帰属、rank≤2閉部分概型そのものの成分・冪零構造、両pureを零に固定した部分概型P0の成分数は別の主張である。

未知成分があれば一般rank4・非SNCで、両純粋三次式は各々「零または三一次式の積（重複可）」となる範囲に限られる。全rank2、被約既約pure、二次曲線＋直線pureは帰属済み。これを使って探索範囲を絞る。

## 2. 次に解く課題と着手方法

| 優先 | 入力・最初の作業 | 達成基準と再開先 |
|---|---|---|
| 1 | 二重直線零境界の正則P=∂c+c∂d。全34係数を解いた有限表から、A族のα=r=0追加枝、B族、C族を扱う。まずAの追加枝と、B/Cの一般二重直線pureの正常形を既存成分へ同定する | 全例外値を保持した帰属または新成分認定。半単純Pと垂直最小Pは全帰属、水平最小Pはこの正則型の掃引閉包へ還元済み。[具体入力](notes/product_line_boundaries.md#doubleline-highest)、`prop:product-doubleline-regular-p-closed-point-table` |
| 2 | 三角形のR,S同時非零：無限遠が対数的な六行列・六三次式で、P=Q=0も保持し、R,Sの比例・独立可換・非可換を分ける | 全係数解を既知成分へ帰属させるか、実族と全Jacobi微分で新成分を認定する。片側が零の全切片は再探索しない。[具体入力](notes/product_line_boundaries.md#triangle-next)、原稿 `cor:product-triangle-one-affine-exhaustive` |
| 3 | P0の一般支持：mixed6では両側の括弧像が全sl3となる非Lie型を扱う。mixed7では最小冪零以外の跡直交元をJordan型で分ける | 最大放物支持を持つ全mixed6はMへ帰属済み。余次元一障害と外積核で残る支持対を絞る。mixed4/5の残部も保持する。[純混合ノート](notes/product_pure_zero.md#general-support)、原稿 `thm:product-puremixed-parabolic-membership` |

全最高次束は相互積零となり、正則最高次と独立共通核は不存在、比例L≠0と独立共通像は全帰属した。L=0、最小Kの非比例P四型も全34係数から解き、半単純型と垂直最小型を全帰属、水平最小型を正則Pの掃引閉包へ移した。正則PのL三枝を正則・共通核境界へ、A主枝をF4へ帰属した。このため零境界の残る帰属問題を、正則Pの有限表へ集約する。新たなE_x/y^nsは17次元・一般二重・mixed3でPfaffianが両因子に分離しない。O_x/y^dcは16次元・一般点滑らか・mixed4の開軌道成分で、一般pureが二重直線／共点三直線となる。全体の尽性は未完であり、92を総数と予想しない。

二重直線の最小境界E10/bE10の全補完、三角形の一般三境界、共点・三重直線型の尽性も残る。各入力では零係数・共鳴値・純粋係数比を保持する。成分認定には実族の幾何・全Jacobi微分・相異性を使い、非被約局所構造には実族全体の普遍横断方向と相対二次障害を合わせる。有限体の階数だけから有理数上の上界を推測しない。

局所環は分類を助ける特殊点から調べる。ω0の全三枝・被約完備環・非零平方零元、Ξ0の局所次元17・同じB^△上の少なくとも二形式枝は確定済み。ω0の全準素分解、Ξ0の残る枝と冪零層、Casimir全局所環は未完。Ξ0の接錐上界の残余平面・直線は実枝として数えない。[局所構造ノート](notes/product_local_geometry.md) を参照する。

## 3. 確定結果を使う入口

詳細な成分一覧と証明は主原稿が正本。ここでは探索を省ける範囲と主題への入口だけを記す。原稿の定理・式番号は節再編で変わり得るため、再開には安定したTeXラベルを用いる。

| 範囲 | 確定したこと | 参照先 |
|---|---|---|
| 全成分の下界と一般局所環 | 92成分。N、N^(4)、N^ham、N^dl、E^tr、E^dl、E^nsの交換対14成分は一般二重。Q^(3)、Q^(4)の交換対は横断長3・4。残る74成分は一般点滑らか | [原稿案内](papers/README.md)、`cor:product-components` |
| 全rank2 | 一般rank2の8成分の尽性。全rank2点の既知成分への帰属 | [rank2ノート](notes/product_rank_two.md)、`cor:product-eight-ranktwo-components` |
| 一方pureが被約既約 | 滑らか・節点・尖点を含め全帰属。Hの全滑らか三次ファイバーとJの構成 | [楕円・Casimirノート](notes/product_elliptic_and_casimir.md)、`thm:product-integral-pure-exhaustive` |
| 二次曲線＋直線pure | 割線・接線、全モノドロミー・水平残余を含め全帰属 | [二次曲線ノート](notes/product_conic_reduction.md)、`thm:product-conic-line-pure-exhaustive` |
| 三角形境界 | 全一境界、全定数二境界、S=0またはR=0の全片側アフィン切片を帰属。最小Qの全gradingを含む | [直線境界ノート](notes/product_line_boundaries.md) |
| 二重直線境界 | 正則境界、最小共通核・共通像の全補完、最高次零・比例L≠0・独立共通像を全帰属。L=0では半単純Pと垂直最小Pを全帰属、水平最小Pを正則Pの掃引閉包へ還元 | [直線境界ノート](notes/product_line_boundaries.md)、正則Pの `eq:product-doubleline-regular-p-zero-conditions` |
| 非分離二重・開軌道成分 | E_x/y^nsは17次元の一般二重、O_x/y^dcは16次元の一般滑らか開軌道。全概型の成分性と既出成分との相異性を証明 | [非分離二重成分](papers/sections/product_doubleline_highest_mixed_double.tex)、[正則Pと開軌道](papers/sections/product_doubleline_highest_regular_p.tex) |
| 三角形／零pureの成分 | Z_x/y^(△,3)、Z_x/y^(△,4)は16次元・一般点滑らか・一般rank4。比例最高次の残余ρ、χはその二重直線境界 | [成分の構成](papers/sections/product_triangle_zero_pure_components.tex)、`thm:product-triangle-zero-pure-components` |
| P0と特殊点 | P0は少なくとも4成分。所定の片側aff1⊕aff1のmixed4を帰属。mixed6の最大放物支持は全てMへ帰属し、Mは因子交換不変。mixed7の跡直交元は非最小冪零。特殊点の局所構造は上記 | [純混合](notes/product_pure_zero.md)・[局所構造](notes/product_local_geometry.md) |
| 他の次数6模型 | 曲面S6はA7。Fl(3)は被約5成分13,10,8,8,7で全体は非被約。三重積は指定外部版の8成分を監査 | [模型・旗ノート](notes/models_and_flag.md) |

## 4. 正本の役割・依存・確認状態

- [主原稿](papers/poisson-dp6.tex)：主張の正確な仮定と十分な証明。本文を持つ主原稿であり、分割ソースも同じ論文の一部。
- [研究ノート入口](notes/research_notes.md)：具体入力、着想、障害、例・反例から主題別ノートへ進む。原稿の証明を全文複製しない。
- [計算案内](computations/README.md)：各検証の主題・対応結果・実行コマンド・依存・確認範囲。必要な群を選び、全検証の再実行は具体的な理由がある場合に限る。
- [文献ノート](notes/literature.md) と [BibTeX](papers/references.bib)：一次資料の確認箇所、仮定、新規性の未確認点。Introductionで本研究との関係を説明する。

三重積の外部入力は `nc-birat-3folds` の commit `6887c8af698515785ae5da06bbb70f0abe75879b`、`monograph/classification_cube.tex` の `cube:th:classification`。指定版の尽性・一般正則性・八つの小行列式まで監査済みで、GIT・量子化は範囲外。未公表他研究の結果を無条件に使わず、必要な版・仮定を模型ノートで確認する。

本版では、非比例Pの四型の全係数還元、半単純・垂直最小型の全帰属、水平最小型の正則型への実変形、および新しい二対四成分を証明した。四つの数学的単位を独立読解し、対応する四checkerを厳密実行した。E^nsでは普遍横断核と66/17/18/67の証明書から全一般完備局所環を決定し、O^dcでは全Jacobi階数68と実軌道次元16の一致から滑らかな成分性を証明する。固定切片の冪零構造、全閉点還元、全概型での成分帰属を区別する。全既存定理・計算の一括再検証、形式証明器による確認はしていない。全体の尽性と文献上の新規性は未確定。

検証入口の構文・CLI・import依存・文書リンクの静的監査、組版と数学的検証の詳しい状態は[原稿案内](papers/README.md)と[計算案内](computations/README.md)に記す。通常の組版は `latexmk papers/poisson-dp6.tex`、LuaLaTeX・LuaTeX-ja・latexmk・BibTeXを用い、PDFとSyncTeXは `build/`。日本語パッケージとフォントを含むTeX Live環境が必要。著者欄は空。2026-12-08のcollaborator照会でshinnosukeokawaは公開repoのreadのみと確認し、共同編集権限の根拠とはしない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（数学的重要性、新規性、理解の深化、応用、正確性、実現可能性）から目標と優先度を柔軟に改める。重要な変更では理由と、元の目標の既解決部分・残課題を簡潔に示し、履歴を積み上げず現行方針を書き直す。証明済み・追加仮定付き・未完成・予想・計算観察を区別し、主要主張の仮定・依存・証明箇所・未解決点を明記する。原稿上の証明、今回の独立読解、計算、形式証明、新規性を混同せず、誤りは依存先・本文・要約・方針・hubまで訂正する。

公表論文は日本語LuaLaTeXを原則とし、重要な先行研究は一次資料で仮定・適用範囲・書誌を確認してIntroductionで具体的に比較する。未確認の文献内容は推測しない。他研究の入力には定理・仮定・版・出典を付す。研究価値と論理的まとまりから分割・統合を判断し、主原稿は `papers/poisson-dp6.tex` に本文を置く。新規原稿・組版整備ではresearch-hubの `papers/paper-template.tex` と `papers/README.md` を参照する。価値ある成果と十分な証明は現行論文に保持し、研究ノートは着想・反例・障害・計算・文献比較を整理する。日誌、全試行履歴、旧原稿の保存で代用せず、本文の証明を全文重複させない。

現在の研究を理解・再開・検算できる方針・ノート・論文と最小限のコード・入力・証明書・再現手順を保持する。日付・版・記法・参照・実行依存を整合させ、旧ZIP・旧版・バックアップ・ログ・キャッシュ・組版中間物は現行一式に含めない。再取得困難な有用情報は簡潔に保存し、数学的内容や検証可能性を固定容量へ合わせて削らない。Git履歴の改変は行わない。

GitHub管理開始済みなので、このrepoの **mainを正本** とし、区切りごとに追加承諾なく通常コミットとpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。他者・並行変更を保持し、force pushとGitHub Actionsの追加・起動はしない。Libraryへの定常二重保存やZIP作成は不要。push不能時の緊急保存または別途指示時のみLibraryを使える。既存Library資料は明示指示なく削除しない。GitHub移行前の研究では区切りごとに最新bundleとPDFを承諾なくLibraryへ保存し、移行時は有効な内容と再現資産の反映を確認してからmainを正本にする。PDFはGitで原則追跡しない。

保存前に必要な検算・組版・参照・欠落を可能な範囲で確認する。research-hubのlatexmk・VS Code設定を参照し、原稿移動時はinput・文献・README・方針・ビルド/エディタ参照を一緒に直す。生成、証明検証、計算、組版、GitHub反映、Library保存、hub更新は別の状態として、実際に確認したことだけ報告する。

**研究の区切りには、まず対象repoの原稿・ノート・方針・READMEを更新してmainへ保存し、その結果に基づきresearch-hubの該当項目も更新する。** hubの最新READMEとAGENTS.mdを読み、他研究・並行変更を保持して通常コミットでmainへ反映する。対象は主要到達点・確実性・未解決の核心・次の一手・依存・正本/再開先・実際の確認日で、詳細todo・証明・履歴は重複させない。実質的変化がなければ日付だけを更新しない。対象保存とhub更新の成否を別々に確認し、hubが更新できなければ成果を保存して未反映内容と理由を報告する。対象repoのAGENTS.mdにもこの保存方針とhub義務を具体的に保持する。
