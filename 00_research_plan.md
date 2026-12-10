# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-10 / v0.67。正本は [uedakazushi/poisson-dp6 の main](https://github.com/uedakazushi/poisson-dp6)。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)、共同研究の入口は [research-hub-okawa](https://github.com/uedakazushi/research-hub-okawa)。本書と [AGENTS.md](AGENTS.md) を読み、今回扱う課題だけを選ぶ。旧会話・旧bundle・ノート全体の通読は再開条件にしない。

## 1. 目標と達成基準

**最優先目標は、複素数上の P²×P² の Poisson 概型の被約既約成分の完全分類。** 各成分の構成・次元・一般局所構造・相異性と、認定済み成分の和が全閉点を覆う尽性を証明する。自己同型商、量子化、全特殊点の局所環は主分類への寄与に応じて扱う。滑らかな次数6模型を対象とし、特異・錐型は現段階の対象外。

現在は少なくとも106成分。一般Poisson階数2の成分は正確に8、認定済み一般階数4は98。一般滑らか83、横断二重16、長さ3が5、長さ4が2である。**106は下界であり、総数の予想として固定しない。** 全体の尽性と文献上の新規性は未確定。

全rank≤2点、一方pureが被約既約三次・滑らかな二次曲線＋直線・二重直線＋別線・三角形となる全構造は帰属済み。三角形の尽性は [統括定理](papers/sections/product_triangle_exhaustiveness.tex) `thm:product-triangle-pure-exhaustive` にまとめた。他方pure、最高次混合係数、境界直線のPoisson性、一般Poisson階数に追加仮定を置かない。未帰属点があれば一般rank4・非SNCであり、各pureは**零・相異なる共点三直線・三重直線の三型**に限る（`cor:product-remaining-pure-three-types`）。これは全閉点の帰属であり、固定pure切片の概型構造の決定ではない。

両pure零のP0では、混合階数4の全閉点がP0^4∪Mへ帰属し、左右支持はいずれもLie部分代数となる（`thm:product-puremixed-rankfour-membership`、`cor:product-puremixed-rankfour-both-lie`）。混合階数5の全閉点もMに帰属し、少なくとも一方の支持がBorel部分代数となる（`thm:product-puremixed-rankfive-membership`）。混合階数6の全閉点もMに帰属し、少なくとも一方の支持は最大放物部分代数となる（`thm:product-puremixed-ranksix-membership`）。階数5・6では他方が非Lieとなる例がある。さらに混合階数7の支持を正則半単純一型へ還元し、全Jacobi解を既約な固有基底トーラス束として記述して全M帰属を証明した（`thm:product-puremixed-rankseven-membership`）。この層は既約18次元である。混合階数8は開Cartan軌道の片側解二成分と反対側Jacobiの剛性によりM∪P0_8へ全帰属する（`thm:product-puremixed-rankeight-membership`）。従って両pure零の全閉点は全Poisson概型の既知成分へ帰属済みである。

固定P0の被約既約成分も正確に五つと分類した（`thm:product-puremixed-five-components`）。M・P0_2・P0_4・D0・P0_8の次元は順に19,16,16,13,9である。D0は両側共線三空間の支持を持ち、一般Poisson階数2・mixed3となる。低階数の片側共線冪零支持族Nx,Nyは、Mからの一径数退化と19次元滑らかな通過点を使って全てMへ帰属する。D0に沿う一般完備局所環は13個の滑らかな変数と長さ6の横断環A6の完備テンソル積である。A6はHilbert関数(1,4,1)、埋込み次元4のGorenstein環で、完全交叉ではなく極大イデアルの三乗は零となる（`thm:product-puremixed-radial-local-ring`）。全成分交叉と開軌道外の局所構造は未決である。この結果は全Poisson概型の成分数106という下界を増やさない。

**共点三直線と第二pure零の全閉点を帰属した。** 非零の共点対は既存の全帰属を使い、零対の境界二平面に残る従属入力も全て処理した。非共鳴四変数族は普遍Poisson pencilと実射影同定で全I_yへ入り、共鳴八変数二式の主閉包は滑らかな通過点を介して全C_x^trへ入る。二つの例外六変数族も二重直線へのpencilで全帰属する。従って共点型の未帰属点はR=L=0かつB≠0に限る。両側が共点三直線で両共点対が零ならπ_ac=0を証明し、残る全解を16変数16二次式と任意双一次H0へ還元した。**三重直線の最高次独立共通核型も全閉点を帰属した。** 六変数族Φ0は標準r行列の実縮約と六次行列式32/9の支配性により全K_s、四変数族Φ1は全C_concへ入る。Φ0の群・尺度による掃引閉包はK_s内の16次元既約境界部分族である。残る最高次入力は零・比例・独立共通像の三型である。全体の尽性は未完で、106は成分数の下界である。証明の入口は[共点・三重直線章](papers/chapters/product_concurrent_triple_boundaries.tex)。

## 2. 再開する入力と優先順位

| 優先 | 入力・最初の作業 | 達成基準・入口 |
|---|---|---|
| 1 | 共点三直線 A=a(a−1)、R=L=0、B≠0。両共点零対の16変数16二次式を三境界の零・非零で層別し、相手が三重直線の場合も全係数で解く | 型全体の帰属。[零対の再開入力](notes/product_line_boundaries.md#concurrent-zero-center)、検索ID `concurrent_lines`。非零対と共点三直線／零pureは全帰属済み。R=L=0だけでU=0としない |
| 2 | 三重直線 A=1。残る零・比例・独立共通像の三最高次入力を全係数で補完する。独立共通核は全帰属済み | 型全体の帰属。[三重直線入力](notes/product_line_boundaries.md#tripleline-input)、検索ID `triple_line`。Φ0の全K_s帰属を実縮約とSL2⋉A2の支配性で再利用する。接次元20と実族微分16の差を新成分の根拠にしない |
| 3 | 固定P0の五成分交叉とD0の開軌道外を、混合階数と支持の退化で層別する | 一般横断環A6は確定済み。[純混合ノート](notes/product_pure_zero.md)と[局所構造](notes/product_local_geometry.md)から特定の交叉を選ぶ。全体の尽性への寄与に応じて扱う副課題 |

最初の具体作業はB≠0の零対である。両共点では、相手の非零対を因子交換で既存定理へ帰属した後、π_ac=0の定理と `prop:product-concurrent-both-zero-finite-input` の16変数16二次式を使う。F=0またはG=0は全Z_TT、AB+FG=0は全rank≤2へ帰属するので、残部ではF,G,AB+FGを非零多項式として保持する。三境界へのF,Gの制限は一次式であり、実S3で零・非零を層別する。相手が三重直線なら最高次の未完三入力を併用する。解決した従属四変数族のI_y pencil、共鳴入力の三既約片とC_x^trの滑らかな通過点は、再利用する構成として本文とノートに保持する。

三角形pure・両pure零・共点三直線／零pureの全帰属が閉じたため、主入力を非零pureをもつ共点三直線・三重直線へ移す。元の全成分尽性は、因子交換を除き、零／三重直線、共点／共点、共点／三重直線、三重直線／三重直線の四型に残る。固定P0の被約五成分とD0の一般横断環は確定したので、残る交叉・特殊点局所構造を副課題に置く。

純混合の再利用可能な証明経路は `thm:product-puremixed-rankseven-support` → `thm:product-puremixed-rankseven-gl3-normalform` → `thm:product-puremixed-rankseven-membership` と `thm:product-puremixed-rankeight-membership` である。mixed7は固定支持の3×3正常形、三次超曲面 t³+n0n1n2=1 と固有基底束により全解を記述する。全rank7層は既約18次元。mixed8は11次元三形式空間と開GL8軌道の逆像が持つ二成分を用い、反対側Jacobiを括弧核とquasicentroidへ還元する。支持のLie閉性を仮定しない。

高階数の三次代数束 O⊕Ω¹、補助スペクトル三次式、零三次式の二Casimir型、同表現pencil全体のM帰属も現行原稿に保持する。補助三次式は元のpure係数とは異なる。一般の忠実加群の全記述やスペクトル曲面との同定は未決であり、直線成分を持つ三次式の場合に有限平坦被覆を入射曲面と無条件に同一視しない。片側Jacobiだけでは不十分である明示的反例は引き続き有効である。

固定P0では、D0内の明示点の接空間17次元とdim M=19、P0_4の導来支持の共通核に関する閉条件、mixed階数および開軌道の次元を用いて既知四成分を排除する。全閉点の七閉族被覆とNx,Nyの全M帰属によりD0の成分性・13次元・五成分尽性を証明し、滑らかな被約開軌道と17次元接空間の比較で一般非被約性を得る。一般横断環は、全160係数に対する四横断方向と九独立二次障害、形式横断切片、三次式の生成とNakayamaの補題から決定した。接空間の次元だけから長さを推測したものではない。

各入力で零係数・全共鳴値・相対係数を保持する。三角形のK=L=0切片の可換性を別の全系へ流用せず、rank2の外積条件をrank4へ流用しない。成分認定には実族の幾何・全Jacobi微分・相異性を合わせる。

特殊点の全局所環は[局所構造ノート](notes/product_local_geometry.md)と検索ID `special_local_rings`から必要な点だけを選ぶ。ϑの局所次元と接錐台、Ξ0の同一成分上の二形式枝、ω0の被約三枝と平方零元を、全形式枝・全準素分解・全冪零層の決定と混同しない。曲面S6・旗Fl(3)・三重積は[模型ノート](notes/models_and_flag.md)に分ける。

## 3. 分類・成分・検算を探す手順

[分類地図](notes/classification_map.md)に全帰属の適用条件、残るpure型の対応表、主要な依存と証明方法を集約する。証明は原稿、具体入力は主題別ノート、実行コマンドは計算案内が正本である。

| 探すもの | 入口・コマンド |
|---|---|
| 条件付きの全帰属と未解決入力 | `python computations/research_index.py routes`、`route pure_zero`。三角形の完了範囲は `route triangle_pure` |
| 106成分の一般不変量・構成定理 | `python computations/research_index.py components --dimension 16 --mixed-rank 5`、`component z_triangle_5_x` |
| 定理の正確な所在 | `python computations/research_index.py proof thm:product-triangle-pure-exhaustive`。安定TeXラベルを使う |
| 84有理数係数の新候補を診断 | `python computations/inspect_product_candidate.py --example zeta5 --linearization --candidates`。任意入力は同CLIのJSON形式 |
| 共通コードを変更した影響 | `python computations/run_checks.py --affected check_product_triangle_one_boundary.py`。既定はコマンド表示のみ |
| 索引・原稿・コードの整合性 | `python computations/run_checks.py --audit`。数学checkerは実行しない |

[成分索引](computations/component_catalogue.json)は個別成分の検索用であり、主原稿の成分表と機械照合する。`components` は一般値の一致検索、候補診断の `--candidates` は特殊化を許す必要条件による絞込みである。後者は帰属証明でも未知成分の排除でもない。因子交換の像や零恒等式が索引で未確認なら推測せず空欄の意味を保持する。

現在の共通計算核と主題別checkerを再利用し、同じJacobi・座標変換を別実装へ複製しない。必要な証明と影響範囲を選んで実行する。主原稿の大規模分割は、中心結果の論理的まとまりに実益がある時に再検討する。

## 4. 正本・依存・確認状態

- [主原稿](papers/poisson-dp6.tex)と[読む順](papers/README.md)：十分な証明と主張の仮定。本文のある日本語LuaLaTeX原稿を維持する。
- [研究ノート入口](notes/research_notes.md)：具体入力、着想、例・反例、障害。原稿の証明を重複させない。
- [計算案内](computations/README.md)：主題別コマンド、共通核、実行範囲、入力形式と診断の限界。
- [文献ノート](notes/literature.md)と[BibTeX](papers/references.bib)：一次資料・仮定・新規性の未確認点。

三重積の外部入力は `nc-birat-3folds` の commit `6887c8af698515785ae5da06bbb70f0abe75879b`、`monograph/classification_cube.tex` の `cube:th:classification`。指定版の尽性・一般正則性・八つの小行列式の監査を保持する。GIT・量子化は範囲外。

現行版では106成分と既存の一般局所環・純混合五成分分類を保持し、共点三直線・三重直線の全係数還元と上記の帰属・排除を原稿へ統合する。D0の一般横断環も長さ6と確定した。全160係数の二次障害と形式切片の高次項を検証し、既知の非退化二次形式のapolar環との関係をJelisiejewの一次資料で確認した。抽象環の型自体は既知で、固定Poisson層での具体的出現の新規性は未確認である。必要十分方程式の恒等的一致、定数pivotによる消去、全パラメーターの正常形と射影同定、共点／零pureの二入力の全帰属、両共点零対の16変数系、三重直線Φ0の実Casimir縮約と六次支配性行列式を検算した。既存の指定三次式を持つCartan退化と三重直線例外束の有理多項式証明書も保持する。本文の証明、別担当のAIによる独立読解、厳密計算、静的監査、組版は別々に[原稿案内](papers/README.md#現行版の確認状態)と[計算案内](computations/README.md)へ記す。全既存証明・数学計算の一括再検証や形式証明ではない。Miranda、Hitchin、Lêの一次資料に基づく比較は保持するが、Poisson側の還元・成分帰属の文献上の新規性は未確認である。

通常の組版は `latexmk papers/poisson-dp6.tex`。LuaLaTeX・LuaTeX-ja・latexmk・BibTeXと日本語フォントを用い、PDFとSyncTeXは `build/` に出力する。著者欄は空。2026-12-10のcollaborator再照会でshinnosukeokawaのwriteを確認した。READMEに記載された大川・植田の共同研究として、現行の公開範囲を維持し、研究内容の保存後に共有hubを更新する。個々の論文の著者や公表合意を権限から推定しない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（数学的重要性、新規性、理解の深化、応用、正確性、実現可能性）から目標と優先度を柔軟に改める。重要な変更では理由と、元の目標の既解決部分・残課題を簡潔に示し、履歴を積み上げず現行方針を書き直す。証明済み・追加仮定付き・未完成・予想・計算観察を区別し、主要主張の仮定・依存・証明箇所・未解決点を明記する。原稿上の証明、今回の独立読解、計算、形式証明、新規性を混同せず、誤りは依存先・本文・要約・方針・hubまで訂正する。

公表論文は日本語LuaLaTeXを原則とし、重要な先行研究は一次資料で仮定・適用範囲・書誌を確認してIntroductionで具体的に比較する。未確認の文献内容は推測しない。他研究の入力には定理・仮定・版・出典を付す。研究価値と論理的まとまりから分割・統合を判断し、主原稿は `papers/poisson-dp6.tex` に本文を置く。新規原稿・組版整備ではresearch-hubの `papers/paper-template.tex` と `papers/README.md` を参照する。価値ある成果と十分な証明は現行論文に保持し、研究ノートは着想・反例・障害・計算・文献比較を整理する。日誌、全試行履歴、旧原稿の保存で代用せず、本文の証明を全文重複させない。

現在の研究を理解・再開・検算できる方針・ノート・論文と最小限のコード・入力・証明書・再現手順を保持する。日付・版・記法・参照・実行依存を整合させ、旧ZIP・旧版・バックアップ・ログ・キャッシュ・組版中間物は現行一式に含めない。再取得困難な有用情報は簡潔に保存し、数学的内容や検証可能性を固定容量へ合わせて削らない。Git履歴の改変は行わない。

GitHub管理開始済みなので、このrepoの **mainを正本** とし、区切りごとに追加承諾なく通常コミットとpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。他者・並行変更を保持し、force pushとGitHub Actionsの追加・起動はしない。Libraryへの定常二重保存やZIP作成は不要。push不能時の緊急保存または別途指示時も、両者が認めた保存先・共有範囲に限る。利用できなければ未保存範囲と制約を報告する。既存Library資料は明示指示なく削除しない。GitHub移行前の研究では合意された共有範囲内の保存先へ区切りごとに最新bundleとPDFを承諾なく保存し、移行時は有効な内容と再現資産の反映を確認してからmainを正本にする。PDFはGitで原則追跡しない。

保存前に必要な検算・組版・参照・欠落を可能な範囲で確認する。research-hubのlatexmk・VS Code設定を参照し、原稿移動時はinput・文献・README・方針・ビルド/エディタ参照を一緒に直す。生成、証明検証、計算、組版、GitHub反映、Library保存、hub更新は別の状態として、実際に確認したことだけ報告する。

共有資料だけを扱い、個人の会話・私的評価・第三者の非公開情報は移さない。通常の研究改善と保存は委任範囲で行うが、共有範囲・権限・大幅な目標変更・著者・公表・投稿・外部配布の決定は合意を要する。共同研究者の確認を推測せず、個人hubの管理義務を共同研究者へ課さない。

**研究の区切りには、まず対象repoの原稿・ノート・方針・READMEを更新してmainへ保存し、その結果に基づきresearch-hub-okawaの該当項目も更新する。** hubの最新READMEとAGENTS.mdを読み、他研究・並行変更を保持して通常コミットでmainへ反映する。対象は主要到達点・確実性・未解決の核心・次の一手・依存・正本/再開先・実際の確認日で、詳細todo・証明・履歴は重複させない。実質的変化がなければ日付だけを更新しない。対象保存とhub更新の成否を別々に確認し、hubが更新できなければ成果を保存して未反映内容と理由を報告する。対象repoのAGENTS.mdにもこの保存方針とhub義務を具体的に保持する。
