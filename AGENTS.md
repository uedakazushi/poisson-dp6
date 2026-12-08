# poisson-dp6 作業指示

2026-12-09 / v0.3。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。再開時は [00_research_plan.md](00_research_plan.md) と本ファイルを読み、今回扱う課題を選ぶ。[notes/research_notes.md](notes/research_notes.md)、[原稿案内](papers/README.md)、[計算案内](computations/README.md) から必要な主題だけを確認する。ノート・原稿の全通読や全計算の再実行を毎回の再開条件にしない。

この公開repoの `main` が正本。主たる公表用LuaLaTeX原稿は必ず `papers/poisson-dp6.tex` に置く。本文の無い索引では代用しない。独立論文を追加するときは内容による名称と役割をREADME・方針に書く。他研究（特に共同研究nc-birat-3folds）の証明や著者情報を無条件に移管しない。共同研究と判定するにはcollaborator権限等を確認する。

## 原則（研究固有の目標とは区別）

数学的重要性、新規性、理解、応用、正確性、実現可能性から価値を最大化し、有効な研究方針は変更理由と現時点の残課題を反映して書き換える。証明済み・条件付き・未完成・予想・計算観察を区別し、既知結果・独自成果・原稿上の証明・今回の検算/論理点検・形式証明・文献上の新規性を混同しない。主張ごとに仮定、依存、証明の所在、未解決点を示す。誤りが発見されたら依存先も訂正する。

先行研究は重要なものほど一次資料と定理番号を確かめ、公表用原稿のIntroductionで仮定と研究成果の関係を記す。未確認情報・著者・書誌・新規性を推測しない。論文は日本語LuaLaTeXを原則とし、[research-hubの論文テンプレート](https://github.com/uedakazushi/research-hub/blob/main/papers/paper-template.tex) および [導入手順](https://github.com/uedakazushi/research-hub/blob/main/papers/README.md) を参照する。現在有効な成果の十分な証明を保持し、経緯を追記する体裁にしない。研究ノートは未公表の有用な構成・障害・反例・文献比較を保存し、日誌・旧版や論文の証明の重複を避ける。

現行研究一式だけで再開できるよう研究方針、ノート、論文、必要最小限の検算コードと入力、再生成手順を維持する。旧ZIP・履歴文書・キャッシュ・中間出力・Git追跡PDFは置かない。日付・版・記法・文献・入力・ファイル名を整合させる。研究成果と再現可能性を軽量化のために損なわない。

## 分類索引と計算の再利用

[分類地図](notes/classification_map.md)と `computations/research_index.py` から、指定条件の全帰属・未完入力・成分・安定TeXラベル・既存checkerへ進む。主張と証明は原稿が正本であり、`component_catalogue.json` と `classification_routes.json` は検索用索引として同期する。成分表の変更時は個別ID、一般不変量、証明ラベル、因子交換、確認済みのpure零恒等式も更新し、`python computations/run_checks.py --audit` で照合する。IDを不要に改名しない。

新しい84有理数係数の入力は `inspect_product_candidate.py` で既存 `check_product.py` の計算核を再利用する。一般不変量の一致検索と、特殊化を許す必要条件による候補除外を区別し、候補一致を帰属証明に使わない。`--affected` と `--changed-since` は変更影響のコマンド表示のみで、実行は対象を確認して明示的に選ぶ。import依存と数学的証明依存、静的監査と数学検算も区別する。

## 保存・組版・hub更新

READMEと研究方針は短い入口とし、全成分の表や詳細な証明を重複させない。数学的主張と証明は論文、具体入力・着想・障害・例は主題別ノート、実行コマンドと計算依存は計算案内を正本とする。成果は該当する論理単位へ統合し、本文末尾や概要へ経緯順に追記しない。論文の節を移すときは安定したTeXラベルを保持し、ソースへのリンクと案内も更新する。既存検証コードは相互importと証明依存を調べてから整理し、未参照に見えることだけで削除しない。

GitHub管理開始済みのため、区切りごとに追加承諾なく `main` へ通常コミット/pushを行ってよい。長時間なら15–30分程度で区切る。並行変更を保持し、force pushやGitHub Actionsの追加・実行はしない。Libraryへの定常的二重保存・ZIP化は不要。push不能時の緊急保存と明示指示時にLibraryを利用できる。既存Libraryファイルは明示指示なく消さない。

LuaLaTeX+latexmk+VS Code LaTeX Workshopを使い、research-hubの `.latexmkrc`, `.vscode/settings.json`, `.vscode/extensions.json` を参照する。出力先は `build/`、PDFとSyncTeXを同居させる。主原稿の移動・改名時はinput、文献、root、README、方針、ビルド設定も更新する。可能な範囲で組版、計算、欠落・参照切れ、生成物を確認し、未実行は未実行と報告する。

**研究の区切りの必須順序：** まず本repoの研究方針・研究ノート・主原稿・READMEを現状に更新し `main` へ保存する。次にhubの最新READMEとAGENTS.mdを確認して、新しい主要到達点・確実性・未解決の核心・次の一手・他研究との依存・正本・実際の資料確認日を該当項目に反映し、hub `main` に通常コミットする。詳細todoや証明はhubへ重複させない。hubの並行変更を保護し、実質的な変更がなければ形式的更新をしない。対象repoとhubの保存成否を別々に確認し、失敗なら未反映と理由を報告する。
