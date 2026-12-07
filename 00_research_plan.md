# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-07 / v0.29。入口は [research-hub](https://github.com/uedakazushi/research-hub)。再開時は本書 → [AGENTS.md](AGENTS.md) → 必要な[研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)の順に読む。**正本は `uedakazushi/poisson-dp6/main`** であり、旧会話・旧bundleは再開の前提にしない。

## 研究固有の目標と達成基準

複素数上の滑らかな次数6 del Pezzo多様体、とくに **P²×P²のPoisson概型の被約既約成分を完全分類する**。全成分の構成・次元・一般点の局所構造・相異性と、既知成分の和が全閉点を覆う尽性を証明することが達成基準である。自己同型商、成分交叉の全構造、量子化は主分類を支える範囲から進める。特異・錐型は現段階の対象外。

**P²×P²で認定した成分は少なくとも四十六。全体の尽性は未完である。** 次元別には22×2、20×3、19×6、18×1、17×10、16×23、15×1。一般階数二成分は正確に八つ、既知の一般階数四成分は三十八。N_x,N_yは一般横断二重構造を持ち、残る四十四成分は一般点で滑らかである。四十六を総数の予想として固定しない。全rank≤2点の既知成分への帰属と、rank≤2閉部分概型自体の最小素イデアル・冪零構造は別の問題である。

## 主要到達点と証明の入口

以下の「証明済み」は原稿の数学的証明と必要な厳密有限計算を指す。形式証明・文献上の新規性の確定とは区別する。全成分の表と再現コマンドは [README](README.md) に置く。

| 範囲 | 現行の確定結果 | 主原稿の参照 |
|---|---|---|
| 四十六成分 | S、Z四成分、N二成分、E四成分、M、K二成分、H二成分、R_△、P_net、C、L二成分、J、A_MP/A_PM/A_MM、Q二成分、B二成分、D四成分、T/U四成分、W四成分、V二成分、Y二成分、X | cor:product-components |
| 非Lie支持Y_x/Y_y | 各16次元、一般mixed3・rank4、G×C*の稠密軌道。第一支持がLieでないY_xと因子交換Y_y。全Jacobi68／実軌道16の相補証明書により全概型で滑らか、既存43成分と相異なる | thm:product-nonlie-support-components |
| 十五次元成分X | 一般mixed6・rank4、両pureは滑らかな二次曲線と接線。全Jacobi69／実軌道15の相補証明書と整数JD=0、mod101のminor33/80。一般点は全概型で滑らか、因子交換不変。標準アフィン開集合は四次元可解Lie代数の線型Lie–Poisson空間と多項式同型 | thm:product-double-flag-component、prop:product-double-flag-linear-model |
| 有限型の被約三直線 | 自明型は共点・非共点を合わせ全帰属。位数二の三角形も全帰属し、接線sourceの共点三線は射影の次数仮定なしに全帰属。後者の非対数型はD_x^res/B_y/C、射影のL極次数は二以下 | cor:product-trivial-reduced-lines-exhaustive、thm:product-order-two-triangle-exhaustive、thm:product-order-two-tangent-concurrent-exhaustive |
| 位数二の滑らかな水平二次曲線＋割線 | 全帰属。次数零・rank3一次行に加え、rank2直線束の四入力を全係数で解いた。割線sourceの非対数型はD_x^res/B_y/C、接線sourceは全てC-log | cor:product-order-two-smooth-secant-exhaustive、cor:product-order-two-tangent-smooth-logarithmic |
| 水平特異既約三次 | 次数二C²L²はH_x、次数二C³は不存在、次数四はV_x∪B_x。次数三K一次も係数階数二・三を合わせ全J。未知は次数三detN=C³L³・両境界Smith(0,1,2)、L像が滑らかでK次数三となる一型。節点冪指数は±1のみ | thm:product-integral-constant-point-exhaustive、thm:product-integral-linear-point-fullrank-membership、thm:product-integral-pencil-point-exhaustive |
| 一次水平点の全帰属 | rank3の二正常族はWeierstrass退化、65次minorと既約性により全J。rank2の全六代表も全係数と境界スペクトルで尽くし、残る二正常族はPoisson退化により全J | thm:product-integral-linear-point-fullrank-membership、thm:product-integral-pencil-point-exhaustive |
| 自明型の三重線と接線二次曲線残余 | 三重水平線は両sourceで整数n正常形に尽くされ、全てZ_CC。割線sourceで水平残余が滑らかな二次曲線＋接線なら分離型S | thm:product-trivial-triple-line-exhaustive、thm:product-trivial-tangent-conic-residual-split |
| 自明型の滑らかな二次曲線＋割線残余 | 接線sourceは全Z_CC。割線sourceのm1はA_MM/B_x、m2はH_xへ全帰属。未知は次数九以下の接線枠で(u,k,m,n)=(0,3,0,0),(1,2,0,0)の二入力のみ | thm:product-trivial-conic-positive-frames、cor:product-trivial-conic-two-inputs |
| 最小・最小支持A_MM | 交換不変な16次元成分。代表は (ab−1)∂ab+(cd+1)∂cd+h_x∧h_y+∂a∧∂d。mixed2、一般rank4、全概型の一般点で滑らか | thm:product-minimal-minimal-component |
| 全階数二 | 安定な双pure分岐は全曲線型でネット。一方pure零・厳密半安定も全帰属。一般rank2はN二つ、E四つ、R_△、P_netの正確に八成分 | cor:product-all-ranktwo-membership、cor:product-eight-ranktwo-components |
| 一方pureが被約既約 | 滑らか・節点・尖点の全構造がS/P_net/対応するH/Jへ入る。次数三分岐では両pureは同型な被約既約三次 | thm:product-integral-pure-exhaustive |
| 二次曲線＋直線の未分類範囲 | 割線sourceの位数二は全帰属。未知点は割線sourceならT自明、接線sourceならT自明、または位数二・二重線＋別線・非定数射影だけ。初期ゲージ次数の仮定なし | thm:product-order-two-secant-exhaustive、thm:product-order-two-tangent-concurrent-exhaustive、cor:product-conic-line-refined-remainder |
| 位数二の接線型の二重線入力 | Φ=λℓm²でm定数の全四次数型は帰属済み。さらにℓ定数・m一次も既知成分とXへ全帰属。未解決は(degℓ,degm)=(1,1)のみ、一次mの四標準行から始める。この両一次行のr∈1/2+Zは未有限化 | thm:product-order-two-double-constant-row-exhaustive、thm:product-order-two-constant-simple-row |
| 冪単対数と全J2/J3 | 水平log(T_u)は大域的な定数冪零行列。J3全体はZ_CC。J2⊕1はC-logまたはW1/W2で尽くし、接線非対数型は二重・三重水平線も含めW1∩W2。符号付きJ2⊕(−1)はZ_CT∪L_CT | prop:product-conic-line-constant-nilpotent、thm:product-regular-unipotent-exhaustive、cor:product-unipotent-J2-exhaustive、thm:product-signed-jordan-exhaustive |
| α1半単純切片 | A=ab−1、[h_x+h_y,π]=0の全閉点を、七開型・十片辺零族・二十両辺零族で覆い、二十の既知成分へ全帰属 | cor:product-semisimple-slice-exhaustive |
| 全局所環 | N一般点は C[[t1,…,t22,z]]/(z²)。DとD^resの共鳴点は C[[z1,…,z15,u,v]]/(uv)。非対数J2接線点τは C[[z1,…,z15,u,v]]/(v(v−u²))、局所枝は正確にW1/W2 | thm:product-double、prop:product-block-node、thm:product-unipotent-tacnode |
| H/JとCasimir | Hの全滑らか三次ファイバーはPic⁰(E)∖{O_E}上のPGL3主束。Jは19次元でMoore/Weierstrass表示と節点・尖点の局所証明書を持つ。双対Casimirの二次障害は零、三次障害は非零 | thm:product-determinantal-chart、thm:product-cubic-connection-component、prop:product-singular-cubic-smooth-points、prop:product-casimir-obstruction |
| 他の次数6模型 | S6はA7。Fl(3)は被約五成分13,10,8,8,7で全体は非被約。(P1)^3は指定既存版の八成分13,10×3,9×4を独立監査。滑らかな曲面切断への一意延長も保持 | prop:surface、thm:flag-complete、cor:flag-nonreduced、thm:extension |

四次元積の入口は [papers/sections/product_classification.tex](papers/sections/product_classification.tex) で、主原稿から読み込む同一論文の一部である。主たる本文ファイルは必ず `papers/poisson-dp6.tex` とし、索引だけで代用しない。既知の有効な成果・証明・反例は本文またはノートに保持する。

## 残る核心と優先順位

未知成分があれば、その一般点は **rank4・非SNC、両pureがそれぞれ可約・非被約・零** である。全rank2・被約既約pure・C-log・α1全切片・二次曲線型の全非半単純モノドロミーは解決済みである。有限モノドロミーからY_x/Y_yとXが実際に現れたため、既成分への帰属だけを目指さず、新成分の検出と尽性の証明を同時に進める。完全分類という目標を維持し、四十六を総数の予想として固定しない。

1. **自明モノドロミーの残る二次曲線枠と次数三水平点を解く。** 滑らかな水平二次曲線＋割線では、接線sourceと割線sourceの正のm二型は全帰属済みなので再探索せず、割線sourceの(u,k,m,n)=(0,3,0,0),(1,2,0,0)を解く。原始接線枠の行次数和は九以下であり、m=n=0の水平ゲージ、CでのSmith旗、Lでの行留数を併用する。特異既約残余は次数二・四と次数三の一次水平点を全て処理したので、原始N次数三・detN=C³L³・両境界Smith(0,1,2)、L像が滑らかでK次数三となる一型に集中する。節点の冪指数は±1、尖点の像写像は次数一である。これらの上界は残余型の仮定に依存し、他の型へ流用しない。

2. **接線sourceの位数二・二重線＋別線の両一次行を処理する。** 共点三線、m定数、ℓ定数の全場合は帰属済みであり、後者から十五次元成分Xが現れた。残る未知候補は非定数射影を持ち、Φ=λℓm²の次数対が(1,1)となる場合だけである。mの四代表(1,a,b),(1,a,0),(1,b,0),(a,b,0)から原始行のスカラー水平式、平坦性、全Jacobiを解く。この範囲では半整数rにまだ有限上界がないため、特殊値を落とさず制約する。自明型の二重線＋別線、および接線sourceで自明型の水平二次曲線＋接線も未完である。三重水平線は自明型・位数二型とも帰属済みである。

3. **残る純粋曲線型と共鳴切片。** α=±2,±1/2、α=0の対称性切片、対称性を持たない一般点、三角形・共点三直線・二重直線＋別線・三重直線・pure零を区別する。α1全切片の三十零辺族は再探索不要。有限体の順位下界だけを成分認定に使わず、実族の微分と全Jacobi微分の相補性を確認する。
4. **分類を支える境界と相対概型。** H/Jの特異三次ファイバー、可約三次への退化、Casimir全通過成分を調べる。双対CasimirにはK_vee/H_x/H_yが通るが全分解は未決。Mの一般Pfaffianには純粋因子が残らないため、初期点の因子だけで非包含性を主張しない。Dの通常交叉とτのtacnodeは全局所環まで確定済みである。
5. **公表に向けた一次文献比較。** 全モデルの新規性、Fl(3)の冪零指数・成分交叉、量子化と商は主分類の進展に応じて扱う。既存構成の再発見と本稿の成分性・尽性・局所概型の結果を分ける。

## 先行研究・依存関係

模型分類はKuznetsov–Prokhorov Theorem1.2(vi)。Fl(3)ではLPT2013の一般的な葉層定理を使うがPicard数1のTheorem9.1は直接適用しない。Kusterのprimitive三族は先行する主張として引用し、本稿の尽性はそれに依存しない。三重積の外部入力は `nc-birat-3folds` の commit `6887c8af698515785ae5da06bbb70f0abe75879b`、`monograph/classification_cube.tex` の `cube:th:classification`。この指定版の尽性・一般正則性・八つの小行列式まで監査し、GIT・量子化は監査範囲外である。

四次元積ではPym2018の一般公式とモノポール例、FKMMのSL2構成、既存r行列構成を引用する。Okumura2020 Theorem1.2とPymの積に関する因子次元≥3の仮定をP²へ拡張しない。Nori1983 Proposition6.5/Example6.7の基本群、Druel2018 Theorem6.1/Proposition8.4と訂正文、BeauvilleのACM層・行列式表示、Buchweitz–PavlovのMoore行列、Ishitsuka Remark4のWeierstrass表示を、明記した仮定のもとで使う。Compoint–Corel2013 §4.2 Proposition52/Lemma54（pp.332–333）の対数格子と留数安定旗は既知の局所入力であり、冪単対数の延長には独立の有限次元Jordan分解の証明も付す。大域定数性とPoisson分岐の尽性をこの入力と区別する。書誌・定理番号・確認箇所・既知結果との比較の正本はIntroduction、[references.bib](papers/references.bib)、ノートの文献節とする。四十六成分・尽性・局所概型の文献上の新規性は未確認である。Hua–Polishchukの固定線束二矢印鎖の標準括弧は本研究のJとは異なることをノートに保持し、別モジュライ同定は未確定とする。

## 確認状態・再現・保存先

Python3.12.16 / SymPy1.14.0。今回の新規checkerは、Weierstrass多項式退化と全Jacobi65次minor、一次水平点の係数階数二の全代表・全イデアル、正のm二つの接線枠の全係数解、位数二二重線の定数単純行の全共鳴と新Xの69/15相補証明書を厳密検証する。新しい証明は担当外の独立読解とcheckerの再実行で点検した。任意ゲージ次数の還元、既約族の一意成分への帰属は本文の証明である。残る次数三K、m=n=0の二枠、両一次行を尽くしたとはしない。従来の45成分認定・Yの68/16証明書・全rank2・被約既約pure・局所環は保持するが、今回全て再実行したわけではない。形式証明器は未使用、文献上の新規性は未確定。コマンドと依存はREADMEに集約する。

通常の組版は `latexmk papers/poisson-dp6.tex`、LuaLaTeX・LuaTeX-ja・latexmk・BibTeXを用い、出力PDFとSyncTeXは `build/` に置く。既存VS Code LaTeX Workshop設定を維持する。LuaTeX-jaを含む補完環境で組版を進め、既存本文の構文誤記を修正中である。完成PDFの組版・表示はまだ未確認。ソースの静的整合確認と組版成功を混同しない。著者欄は空。2026-12-07のcollaborator照会ではshinnosukeokawaは公開repoのreadのみであり、共同編集権限の根拠とはしない。権限・著者情報は変更しない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（数学的重要性、新規性、理解の深化、応用、正確性、実現可能性）から目標と優先度を柔軟に改める。重要な変更では理由と、元の目標の既解決部分・残課題を簡潔に示し、履歴を積み上げず現行方針を書き直す。証明済み・追加仮定付き・未完成・予想・計算観察を区別し、主要主張の仮定・依存・証明箇所・未解決点を明記する。原稿上の証明、今回の独立読解、計算、形式証明、新規性を混同せず、誤りは依存先・本文・要約・方針・hubまで訂正する。

公表論文は日本語LuaLaTeXを原則とし、重要な先行研究は一次資料で仮定・適用範囲・書誌を確認してIntroductionで具体的に比較する。未確認の文献内容は推測しない。他研究の入力には定理・仮定・版・出典を付す。研究価値と論理的まとまりから分割・統合を判断し、主原稿は `papers/poisson-dp6.tex` に本文を置く。新規原稿・組版整備ではresearch-hubの `papers/paper-template.tex` と `papers/README.md` を参照する。価値ある成果と十分な証明は現行論文に保持し、研究ノートは着想・反例・障害・計算・文献比較を整理する。日誌、全試行履歴、旧原稿の保存で代用せず、本文の証明を全文重複させない。

現在の研究を理解・再開・検算できる方針・ノート・論文と最小限のコード・入力・証明書・再現手順を保持する。日付・版・記法・参照・実行依存を整合させ、旧ZIP・旧版・バックアップ・ログ・キャッシュ・組版中間物は現行一式に含めない。再取得困難な有用情報は簡潔に保存し、数学的内容や検証可能性を固定容量へ合わせて削らない。Git履歴の改変は行わない。

GitHub管理開始済みなので、このrepoの **mainを正本** とし、区切りごとに追加承諾なく通常コミットとpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。他者・並行変更を保持し、force pushとGitHub Actionsの追加・起動はしない。Libraryへの定常二重保存やZIP作成は不要。push不能時の緊急保存または別途指示時のみLibraryを使える。既存Library資料は明示指示なく削除しない。GitHub移行前の研究では区切りごとに最新bundleとPDFを承諾なくLibraryへ保存し、移行時は有効な内容と再現資産の反映を確認してからmainを正本にする。PDFはGitで原則追跡しない。

保存前に必要な検算・組版・参照・欠落を可能な範囲で確認する。research-hubのlatexmk・VS Code設定を参照し、原稿移動時はinput・文献・README・方針・ビルド/エディタ参照を一緒に直す。生成、証明検証、計算、組版、GitHub反映、Library保存、hub更新は別の状態として、実際に確認したことだけ報告する。

**研究の区切りには、まず対象repoの原稿・ノート・方針・READMEを更新してmainへ保存し、その結果に基づきresearch-hubの該当項目も更新する。** hubの最新READMEとAGENTS.mdを読み、他研究・並行変更を保持して通常コミットでmainへ反映する。対象は主要到達点・確実性・未解決の核心・次の一手・依存・正本/再開先・実際の確認日で、詳細todo・証明・履歴は重複させない。実質的変化がなければ日付だけを更新しない。対象保存とhub更新の成否を別々に確認し、hubが更新できなければ成果を保存して未反映内容と理由を報告する。対象repoのAGENTS.mdにもこの保存方針とhub義務を具体的に保持する。
