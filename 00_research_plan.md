# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-10 / v0.57。正本は [uedakazushi/poisson-dp6 の main](https://github.com/uedakazushi/poisson-dp6)。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)、共同研究の入口は [research-hub-okawa](https://github.com/uedakazushi/research-hub-okawa)。本書と [AGENTS.md](AGENTS.md) を読み、今回扱う課題だけを選ぶ。旧会話・旧bundle・ノート全体の通読は再開条件にしない。

## 1. 目標と達成基準

**最優先目標は、複素数上の P²×P² の Poisson 概型の被約既約成分の完全分類。** 各成分の構成・次元・一般局所構造・相異性と、認定済み成分の和が全閉点を覆う尽性を証明する。自己同型商、量子化、全特殊点の局所環は主分類への寄与に応じて扱う。滑らかな次数6模型を対象とし、特異・錐型は現段階の対象外。

現在は少なくとも106成分。一般Poisson階数2の成分は正確に8、認定済み一般階数4は98。一般滑らか83、横断二重16、長さ3が5、長さ4が2である。**106は下界であり、総数の予想として固定しない。** 全体の尽性と文献上の新規性は未確定。

全rank≤2点、一方pureが被約既約三次・滑らかな二次曲線＋直線・二重直線＋別線となる全構造は帰属済み。三角形では少なくとも一本の境界直線の逆像がPoisson因子なら全帰属した。さらに、いずれかの境界束が正則冪零元を含む全構造を帰属した。三つの平方零境界束が全て二次元なら共通像・共通核の独立配置だけが可能で、それぞれK_vee・K_sに全帰属する。一次元平方零束の両端が非零な場合も全帰属した。三角形の残部は、三束が非零かつ平方零で、一次元束に零端点がある場合に限る。さらにP=E02、R=0の下でLが非零な全補完も帰属し、残部はR=L=0である。未帰属点があれば一般rank4・非SNCで、各pureは零・三角形・相異なる共点三直線・三重直線の四型に限る。

## 2. 再開する入力と優先順位

| 優先 | 入力・最初の作業 | 達成基準・入口 |
|---|---|---|
| 1 | 三角形の零端点を持つ一次元平方零束。実変換でA=ab、P=E02、R=L=0、K非零。tr(PK)=0よりPK=0またはKP=0。QはE02の冪零中心化元、Hは[H,E02]=E02の全grading。A0,S,Kと第二pureの全係数を保つ | 全係数解の帰属または新成分認定。[具体入力](notes/product_line_boundaries.md#triangle-next)、検索ID `triangle_three_nonlog` |
| 2 | P0の一般支持。mixed4/5、両側の括弧像がsl3のmixed6、跡直交元Z²≠0のmixed7を扱う。Zの冪零性は仮定しない | [支持の必要十分条件](notes/product_pure_zero.md#general-support)、検索ID `pure_zero`。片側最大放物mixed6はMへ帰属済み。mixed8の既知例・成分も全層の尽性とは区別する |
| 3 | 共点三直線と三重直線。A=ab(a−b)、A=1の全64+10係数から、pure型を保つ実射影変換で境界束を正常化する | 型全体の帰属。[境界の比較](notes/product_line_boundaries.md#doubleline-next)、検索ID `concurrent_lines`、`triple_line` |

三つの二次元平方零束は、従属配置と混在を排除し、二つのCasimir族への全係数同定で処理した。一次元束の両端非零部分も帰属したため、優先入力をP=E02、R=0の零端点へ絞る。LがPと独立な全入力、およびL=λPでλ非零な全入力も帰属した。R=L=0ではtr(PK)非零が全純粋式と平坦性に矛盾することも証明した。次はPK=0またはKP=0の二分岐と、Qの共通像・共通核分岐を分け、零係数とHの共鳴値を保って全方程式を解く。具体的な41係数の必要条件と再開入力は[境界ノート](notes/product_line_boundaries.md#triangle-next)にある。

各入力で零係数・全共鳴値・相対係数を保持する。K=L=0の三角形切片の可換性を全系へ流用せず、rank2の外積条件をrank4へ流用しない。成分認定には実族の幾何・全Jacobi微分・相異性を合わせる。

特殊点の全局所環は[局所構造ノート](notes/product_local_geometry.md)と検索ID `special_local_rings`から必要な点だけを選ぶ。ϑの局所次元と接錐台、Ξ0の同一成分上の二形式枝、ω0の被約三枝と平方零元を、全形式枝・全準素分解・全冪零層の決定と混同しない。曲面S6・旗Fl(3)・三重積は[模型ノート](notes/models_and_flag.md)に分ける。

## 3. 分類・成分・検算を探す手順

[分類地図](notes/classification_map.md)に全帰属の適用条件、残るpure型の対応表、主要な依存と証明方法を集約する。証明は原稿、具体入力は主題別ノート、実行コマンドは計算案内が正本である。

| 探すもの | 入口・コマンド |
|---|---|
| 条件付きの全帰属と未解決入力 | `python computations/research_index.py routes`、`route triangle_three_nonlog` |
| 106成分の一般不変量・構成定理 | `python computations/research_index.py components --dimension 16 --mixed-rank 5`、`component z_triangle_5_x` |
| 定理の正確な所在 | `python computations/research_index.py proof cor:product-components`。安定TeXラベルを使う |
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

現行版では106成分と既存の一般局所環を保持し、三つの二次元平方零境界束の全帰属を加えた。混在配置の双対型は負転置をPoisson対称性とせず、実際のtarget変換後の三次式で別々に排除する。共通像型はK_vee、共通核型はK_sの全線型族へ実射影同定し、両成分の因子交換不変性も証明した。一次元平方零束の両端非零部分は、二次元商の反対gradingと全十B係数の恒等式から帰属する。零端点でL独立の全分岐と、L=λP・λ非零の全共鳴値も帰属した。残るR=L=0の入力を現行資料だけから再開できる形にした。今回の論理点検・厳密計算・索引監査・組版の状態は[原稿案内](papers/README.md)と[計算案内](computations/README.md)に記す。全既存証明・数学計算の一括再検証や形式証明ではない。

通常の組版は `latexmk papers/poisson-dp6.tex`。LuaLaTeX・LuaTeX-ja・latexmk・BibTeXと日本語フォントを用い、PDFとSyncTeXは `build/` に出力する。著者欄は空。2026-12-10のcollaborator再照会でshinnosukeokawaのwriteを確認した。READMEに記載された大川・植田の共同研究として、現行の公開範囲を維持し、研究内容の保存後に共有hubを更新する。個々の論文の著者や公表合意を権限から推定しない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（数学的重要性、新規性、理解の深化、応用、正確性、実現可能性）から目標と優先度を柔軟に改める。重要な変更では理由と、元の目標の既解決部分・残課題を簡潔に示し、履歴を積み上げず現行方針を書き直す。証明済み・追加仮定付き・未完成・予想・計算観察を区別し、主要主張の仮定・依存・証明箇所・未解決点を明記する。原稿上の証明、今回の独立読解、計算、形式証明、新規性を混同せず、誤りは依存先・本文・要約・方針・hubまで訂正する。

公表論文は日本語LuaLaTeXを原則とし、重要な先行研究は一次資料で仮定・適用範囲・書誌を確認してIntroductionで具体的に比較する。未確認の文献内容は推測しない。他研究の入力には定理・仮定・版・出典を付す。研究価値と論理的まとまりから分割・統合を判断し、主原稿は `papers/poisson-dp6.tex` に本文を置く。新規原稿・組版整備ではresearch-hubの `papers/paper-template.tex` と `papers/README.md` を参照する。価値ある成果と十分な証明は現行論文に保持し、研究ノートは着想・反例・障害・計算・文献比較を整理する。日誌、全試行履歴、旧原稿の保存で代用せず、本文の証明を全文重複させない。

現在の研究を理解・再開・検算できる方針・ノート・論文と最小限のコード・入力・証明書・再現手順を保持する。日付・版・記法・参照・実行依存を整合させ、旧ZIP・旧版・バックアップ・ログ・キャッシュ・組版中間物は現行一式に含めない。再取得困難な有用情報は簡潔に保存し、数学的内容や検証可能性を固定容量へ合わせて削らない。Git履歴の改変は行わない。

GitHub管理開始済みなので、このrepoの **mainを正本** とし、区切りごとに追加承諾なく通常コミットとpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。他者・並行変更を保持し、force pushとGitHub Actionsの追加・起動はしない。Libraryへの定常二重保存やZIP作成は不要。push不能時の緊急保存または別途指示時も、両者が認めた保存先・共有範囲に限る。利用できなければ未保存範囲と制約を報告する。既存Library資料は明示指示なく削除しない。GitHub移行前の研究では合意された共有範囲内の保存先へ区切りごとに最新bundleとPDFを承諾なく保存し、移行時は有効な内容と再現資産の反映を確認してからmainを正本にする。PDFはGitで原則追跡しない。

保存前に必要な検算・組版・参照・欠落を可能な範囲で確認する。research-hubのlatexmk・VS Code設定を参照し、原稿移動時はinput・文献・README・方針・ビルド/エディタ参照を一緒に直す。生成、証明検証、計算、組版、GitHub反映、Library保存、hub更新は別の状態として、実際に確認したことだけ報告する。

共有資料だけを扱い、個人の会話・私的評価・第三者の非公開情報は移さない。通常の研究改善と保存は委任範囲で行うが、共有範囲・権限・大幅な目標変更・著者・公表・投稿・外部配布の決定は合意を要する。共同研究者の確認を推測せず、個人hubの管理義務を共同研究者へ課さない。

**研究の区切りには、まず対象repoの原稿・ノート・方針・READMEを更新してmainへ保存し、その結果に基づきresearch-hub-okawaの該当項目も更新する。** hubの最新READMEとAGENTS.mdを読み、他研究・並行変更を保持して通常コミットでmainへ反映する。対象は主要到達点・確実性・未解決の核心・次の一手・依存・正本/再開先・実際の確認日で、詳細todo・証明・履歴は重複させない。実質的変化がなければ日付だけを更新しない。対象保存とhub更新の成否を別々に確認し、hubが更新できなければ成果を保存して未反映内容と理由を報告する。対象repoのAGENTS.mdにもこの保存方針とhub義務を具体的に保持する。
