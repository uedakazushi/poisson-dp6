# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-07 / v0.25。入口は [research-hub](https://github.com/uedakazushi/research-hub)。再開時は本書 → [AGENTS.md](AGENTS.md) → 必要な[研究ノート](notes/research_notes.md)・[日本語LuaLaTeX主原稿](papers/poisson-dp6.tex)の順に読む。**正本は `uedakazushi/poisson-dp6/main`** であり、旧会話・旧bundleは再開の前提にしない。

## 研究固有の目標と達成基準

複素数上の滑らかな次数6 del Pezzo多様体、とくに **P²×P²のPoisson概型の被約既約成分を完全分類する**。全成分の構成・次元・一般点の局所構造・相異性と、既知成分の和が全閉点を覆う尽性を証明することが達成基準である。自己同型商、成分交叉の全構造、量子化は主分類を支える範囲から進める。特異・錐型は現段階の対象外。

**P²×P²で認定した成分は少なくとも四十五。全体の尽性は未完である。** 次元別には22×2、20×3、19×6、18×1、17×10、16×23。一般階数二成分は正確に八つ、既知の一般階数四成分は三十七。N_x,N_yは一般横断二重構造を持ち、残る四十三成分は一般点で滑らかである。四十五を総数の予想として固定しない。全rank≤2点の既知成分への帰属と、rank≤2閉部分概型自体の最小素イデアル・冪零構造は別の問題である。

## 主要到達点と証明の入口

以下の「証明済み」は原稿の数学的証明と必要な厳密有限計算を指す。形式証明・文献上の新規性の確定とは区別する。全成分の表と再現コマンドは [README](README.md) に置く。

| 範囲 | 現行の確定結果 | 主原稿の参照 |
|---|---|---|
| 四十五成分 | S、Z四成分、N二成分、E四成分、M、K二成分、H二成分、R_△、P_net、C、L二成分、J、A_MP/A_PM/A_MM、Q二成分、B二成分、D四成分、T/U四成分、W四成分、V二成分、Y二成分 | cor:product-components |
| 非Lie支持Y_x/Y_y | 各16次元、一般mixed3・rank4、G×C*の稠密軌道。第一支持がLieでないY_xと因子交換Y_y。全Jacobi68／実軌道16の相補証明書により全概型で滑らか、既存43成分と相異なる | thm:product-nonlie-support-components |
| 有限型の被約三直線 | 自明モノドロミーでは共点・非共点を合わせ全てS/H_x/Z_CT/D_x/W_1,x/W_2,xへ帰属。位数二では水平三角形を全帰属し、接線sourceは全てC-log | cor:product-trivial-reduced-lines-exhaustive、thm:product-order-two-triangle-exhaustive |
| 位数二の滑らかな水平二次曲線＋割線 | C非対数型のsource因子次数は(0,2),(0,3),(1,2)。定数水平線はD_x^res/B_y/Cへ全帰属。移動一次線の係数行列がrank3なら割線sourceでCへ帰属し、接線sourceには存在しない。未分類はrank2の直線束のみ | prop:product-order-two-sharp-degrees、thm:product-order-two-constant-line-exhaustive、thm:product-order-two-fullrank-line |
| 水平特異既約三次 | 自明型で割線×尖点、接線×節点は分離型。残る接線×尖点の非対数写像は次数一、割線×節点では冪写像 | thm:product-integral-residual-type-compatibility、cor:product-integral-residual-map-degrees |
| 最小・最小支持A_MM | 交換不変な16次元成分。代表は (ab−1)∂ab+(cd+1)∂cd+h_x∧h_y+∂a∧∂d。mixed2、一般rank4、全概型の一般点で滑らか | thm:product-minimal-minimal-component |
| 全階数二 | 安定な双pure分岐は全曲線型でネット。一方pure零・厳密半安定も全帰属。一般rank2はN二つ、E四つ、R_△、P_netの正確に八成分 | cor:product-all-ranktwo-membership、cor:product-eight-ranktwo-components |
| 一方pureが被約既約 | 滑らか・節点・尖点の全構造がS/P_net/対応するH/Jへ入る。次数三分岐では両pureは同型な被約既約三次 | thm:product-integral-pure-exhaustive |
| 二次曲線＋直線 | 割線・接線双方で、未分類のrank4は射影モノドロミーが自明または位数二の場合に限る。T²に複数の異なる固有値がある全域と全非半単純型は既知成分へ帰属。水平因子の重複度・初期ゲージ次数の追加仮定なし | cor:product-conic-line-finite-monodromy-reduction |
| 冪単対数と全J2/J3 | 水平log(T_u)は大域的な定数冪零行列。J3全体はZ_CC。J2⊕1はC-logまたはW1/W2で尽くし、接線非対数型は二重・三重水平線も含めW1∩W2。符号付きJ2⊕(−1)はZ_CT∪L_CT | prop:product-conic-line-constant-nilpotent、thm:product-regular-unipotent-exhaustive、cor:product-unipotent-J2-exhaustive、thm:product-signed-jordan-exhaustive |
| α1半単純切片 | A=ab−1、[h_x+h_y,π]=0の全閉点を、七開型・十片辺零族・二十両辺零族で覆い、二十の既知成分へ全帰属 | cor:product-semisimple-slice-exhaustive |
| 全局所環 | N一般点は C[[t1,…,t22,z]]/(z²)。DとD^resの共鳴点は C[[z1,…,z15,u,v]]/(uv)。非対数J2接線点τは C[[z1,…,z15,u,v]]/(v(v−u²))、局所枝は正確にW1/W2 | thm:product-double、prop:product-block-node、thm:product-unipotent-tacnode |
| H/JとCasimir | Hの全滑らか三次ファイバーはPic⁰(E)∖{O_E}上のPGL3主束。Jは19次元でMoore/Weierstrass表示と節点・尖点の局所証明書を持つ。双対Casimirの二次障害は零、三次障害は非零 | thm:product-determinantal-chart、thm:product-cubic-connection-component、prop:product-singular-cubic-smooth-points、prop:product-casimir-obstruction |
| 他の次数6模型 | S6はA7。Fl(3)は被約五成分13,10,8,8,7で全体は非被約。(P1)^3は指定既存版の八成分13,10×3,9×4を独立監査。滑らかな曲面切断への一意延長も保持 | prop:surface、thm:flag-complete、thm:flag-nonreduced、thm:extension |

四次元積の入口は [papers/sections/product_classification.tex](papers/sections/product_classification.tex) で、主原稿から読み込む同一論文の一部である。主たる本文ファイルは必ず `papers/poisson-dp6.tex` とし、索引だけで代用しない。既知の有効な成果・証明・反例は本文またはノートに保持する。

## 残る核心と優先順位

未知成分があれば、その一般点は **rank4・非SNC、両pureがそれぞれ可約・非被約・零** である。全rank2・被約既約pure・C-log・α1全切片・二次曲線型の全非半単純モノドロミーは解決済みである。有限モノドロミーからY_x/Y_yが実際に現れたため、既成分への帰属だけを目指さず、新成分の検出と尽性の証明を同時に進める。完全分類という目標を維持し、四十五を総数の予想として固定しない。

1. **二次曲線＋直線の有限射影モノドロミーを尽くす。** 残る型はIとdiag(1,1,−1)。位数二で水平残余が滑らかな二次曲線＋割線の場合、Cに非対数的なら(ℓ,q)のsource次数は(0,2),(0,3),(1,2)に限る。前二者と、最後のℓの係数行列がrank3の全場合は帰属済みなので、次はrank2の移動直線束を扱う。P=vℓ、ℓとvは一次以下、ℓv=1。Ω=(V da−U db)/fに対しℓV=fℓ_a、ℓU=−fℓ_b、Vv=−fv_a、Uv=fv_bという線型条件から、斉次恒等式ℓ_h v_h=L²から基点はL上に限る。ℓ=(1,h,0)とし、割線sourceではh=a,a−b、接線sourceではh=a,bの四型、v=(1−ρh,ρ,σ0+σ1a+σ2b)^tの四係数を具体的な入力として、平坦性・全Jacobi・因子の滑らかさを解く。三角形残余は自明型・位数二型とも全帰属済みで、自明型の共点三線も尽くした。位数二で二本が交換される共点三線、自明型の滑らかな二次曲線＋割線／接線、両有限型の二重線・三重線、自明型の割線×節点／接線×尖点が別途残る。原始ゲージ次数4のB_xがあるので、既約純粋三次の次数≤3を流用しない。

2. **残る純粋曲線型と共鳴切片。** α=±2,±1/2、α=0の対称性切片、対称性を持たない一般点、三角形・共点三直線・二重直線＋別線・三重直線・pure零を区別する。α1全切片の三十零辺族は再探索不要。有限体の順位下界だけを成分認定に使わず、実族の微分と全Jacobi微分の相補性を確認する。
3. **分類を支える境界と相対概型。** H/Jの特異三次ファイバー、可約三次への退化、Casimir全通過成分を調べる。双対CasimirにはK_vee/H_x/H_yが通るが全分解は未決。Mの一般Pfaffianには純粋因子が残らないため、初期点の因子だけで非包含性を主張しない。Dの通常交叉とτのtacnodeは全局所環まで確定済みである。
4. **公表に向けた一次文献比較。** 全モデルの新規性、Fl(3)の冪零指数・成分交叉、量子化と商は主分類の進展に応じて扱う。既存構成の再発見と本稿の成分性・尽性・局所概型の結果を分ける。

## 先行研究・依存関係

模型分類はKuznetsov–Prokhorov Theorem1.2(vi)。Fl(3)ではLPT2013の一般的な葉層定理を使うがPicard数1のTheorem9.1は直接適用しない。Kusterのprimitive三族は先行する主張として引用し、本稿の尽性はそれに依存しない。三重積の外部入力は `nc-birat-3folds` の commit `6887c8af698515785ae5da06bbb70f0abe75879b`、`monograph/classification_cube.tex` の `cube:th:classification`。この指定版の尽性・一般正則性・八つの小行列式まで監査し、GIT・量子化は監査範囲外である。

四次元積ではPym2018の一般公式とモノポール例、FKMMのSL2構成、既存r行列構成を引用する。Okumura2020 Theorem1.2とPymの積に関する因子次元≥3の仮定をP²へ拡張しない。Nori1983 Proposition6.5/Example6.7の基本群、Druel2018 Theorem6.1/Proposition8.4と訂正文、BeauvilleのACM層・行列式表示、Buchweitz–PavlovのMoore行列、Ishitsuka Remark4のWeierstrass表示を、明記した仮定のもとで使う。Compoint–Corel2013 §4.2 Proposition52/Lemma54（pp.332–333）の対数格子と留数安定旗は既知の局所入力であり、冪単対数の延長には独立の有限次元Jordan分解の証明も付す。大域定数性とPoisson分岐の尽性をこの入力と区別する。書誌・定理番号・確認箇所・既知結果との比較の正本はIntroduction、[references.bib](papers/references.bib)、ノートの文献節とする。四十五成分・尽性・局所概型の文献上の新規性は未確認である。Hua–Polishchukの固定線束二矢印鎖の標準括弧は本研究のJとは異なることをノートに保持し、別モジュライ同定は未確定とする。

## 確認状態・再現・保存先

Python3.12.16 / SymPy1.14.0。今回の五つの新checkerを実行した。Yの普遍Jacobi・有理ゲージ・水平射影・相補的な68/16証明書、位数二の全16変数アフィン拡張、三角形の全一次中心と定数像、独立な三係数を持つ一次線の全64混合係数、自明三直線のH_x/W同定、特異既約残余の任意Smith指数の極係数を厳密計算した。Yの代表を別に組み直して全Jacobi・JD=0・小行列式を照合し、局所格子・原始行次数・留数写像・三角形の全還元を独立読解した。係数消去では非零と明示した変数のみを分母にして、特殊点を落とさない。以前の全非半単純型、A_MM、tacnode、α1切片等の検証は保持し、今回全て再実行したとはしない。形式証明器は使用していない。コマンドと依存はREADMEに集約する。

通常の組版は `latexmk papers/poisson-dp6.tex`、LuaLaTeX・LuaTeX-ja・latexmk・BibTeXを用い、出力PDFとSyncTeXは `build/` に置く。既存VS Code LaTeX Workshop設定を維持する。実行環境ではLuaLaTeX formatとLuaTeX-jaの欠落を確認済みで、本文組版は未確認、PDF・SyncTeXは未生成。ソースの静的整合確認と組版成功を混同しない。著者欄は空。2026-12-07のcollaborator照会ではshinnosukeokawaは公開repoのreadのみであり、共同編集権限の根拠とはしない。権限・著者情報は変更しない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（数学的重要性、新規性、理解の深化、応用、正確性、実現可能性）から目標と優先度を柔軟に改める。重要な変更では理由と、元の目標の既解決部分・残課題を簡潔に示し、履歴を積み上げず現行方針を書き直す。証明済み・追加仮定付き・未完成・予想・計算観察を区別し、主要主張の仮定・依存・証明箇所・未解決点を明記する。原稿上の証明、今回の独立読解、計算、形式証明、新規性を混同せず、誤りは依存先・本文・要約・方針・hubまで訂正する。

公表論文は日本語LuaLaTeXを原則とし、重要な先行研究は一次資料で仮定・適用範囲・書誌を確認してIntroductionで具体的に比較する。未確認の文献内容は推測しない。他研究の入力には定理・仮定・版・出典を付す。研究価値と論理的まとまりから分割・統合を判断し、主原稿は `papers/poisson-dp6.tex` に本文を置く。新規原稿・組版整備ではresearch-hubの `papers/paper-template.tex` と `papers/README.md` を参照する。価値ある成果と十分な証明は現行論文に保持し、研究ノートは着想・反例・障害・計算・文献比較を整理する。日誌、全試行履歴、旧原稿の保存で代用せず、本文の証明を全文重複させない。

現在の研究を理解・再開・検算できる方針・ノート・論文と最小限のコード・入力・証明書・再現手順を保持する。日付・版・記法・参照・実行依存を整合させ、旧ZIP・旧版・バックアップ・ログ・キャッシュ・組版中間物は現行一式に含めない。再取得困難な有用情報は簡潔に保存し、数学的内容や検証可能性を固定容量へ合わせて削らない。Git履歴の改変は行わない。

GitHub管理開始済みなので、このrepoの **mainを正本** とし、区切りごとに追加承諾なく通常コミットとpushを行う。長時間作業では15〜30分を目安に切りのよいところで保存する。他者・並行変更を保持し、force pushとGitHub Actionsの追加・起動はしない。Libraryへの定常二重保存やZIP作成は不要。push不能時の緊急保存または別途指示時のみLibraryを使える。既存Library資料は明示指示なく削除しない。GitHub移行前の研究では区切りごとに最新bundleとPDFを承諾なくLibraryへ保存し、移行時は有効な内容と再現資産の反映を確認してからmainを正本にする。PDFはGitで原則追跡しない。

保存前に必要な検算・組版・参照・欠落を可能な範囲で確認する。research-hubのlatexmk・VS Code設定を参照し、原稿移動時はinput・文献・README・方針・ビルド/エディタ参照を一緒に直す。生成、証明検証、計算、組版、GitHub反映、Library保存、hub更新は別の状態として、実際に確認したことだけ報告する。

**研究の区切りには、まず対象repoの原稿・ノート・方針・READMEを更新してmainへ保存し、その結果に基づきresearch-hubの該当項目も更新する。** hubの最新READMEとAGENTS.mdを読み、他研究・並行変更を保持して通常コミットでmainへ反映する。対象は主要到達点・確実性・未解決の核心・次の一手・依存・正本/再開先・実際の確認日で、詳細todo・証明・履歴は重複させない。実質的変化がなければ日付だけを更新しない。対象保存とhub更新の成否を別々に確認し、hubが更新できなければ成果を保存して未反映内容と理由を報告する。対象repoのAGENTS.mdにもこの保存方針とhub義務を具体的に保持する。
