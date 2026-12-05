# poisson-dp6 作業指示

2026-12-06 / v0.1。研究全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。再開時は [00_research_plan.md](00_research_plan.md) を最初に読み、本ファイル、[notes/research_notes.md](notes/research_notes.md)、必要な論文と検証入力を確認する。

この公開repoの `main` が正本。主たる公表用LuaLaTeX原稿は必ず `papers/poisson-dp6.tex` に置く。本文の無い索引では代用しない。独立論文を追加するときは内容による名称と役割をREADME・方針に書く。他研究（特に共同研究nc-birat-3folds）の証明や著者情報を無条件に移管しない。共同研究と判定するにはcollaborator権限等を確認する。

## 原則（研究固有の目標とは区別）

数学的重要性、新規性、理解、応用、正確性、実現可能性から価値を最大化し、有効な研究方針は変更理由と現時点の残課題を反映して書き換える。証明済み・条件付き・未完成・予想・計算観察を区別し、既知結果・独自成果・原稿上の証明・今回の検算/論理点検・形式証明・文献上の新規性を混同しない。主張ごとに仮定、依存、証明の所在、未解決点を示す。誤りが発見されたら依存先も訂正する。

先行研究は重要なものほど一次資料と定理番号を確かめ、公表用原稿のIntroductionで仮定と研究成果の関係を記す。未確認情報・著者・書誌・新規性を推測しない。論文は日本語LuaLaTeXを原則とし、[research-hubの論文テンプレート](https://github.com/uedakazushi/research-hub/blob/main/papers/paper-template.tex) および [導入手順](https://github.com/uedakazushi/research-hub/blob/main/papers/README.md) を参照する。現在有効な成果の十分な証明を保持し、経緯を追記する体裁にしない。研究ノートは未公表の有用な構成・障害・反例・文献比較を保存し、日誌・旧版や論文の証明の重複を避ける。

現行研究一式だけで再開できるよう研究方針、ノート、論文、必要最小限の検算コードと入力、再生成手順を維持する。旧ZIP・履歴文書・キャッシュ・中間出力・Git追跡PDFは置かない。日付・版・記法・文献・入力・ファイル名を整合させる。研究成果と再現可能性を軽量化のために損なわない。

## 保存・組版・hub更新

GitHub管理開始済みのため、区切りごとに追加承諾なく `main` へ通常コミット/pushを行ってよい。長時間なら15–30分程度で区切る。並行変更を保持し、force pushやGitHub Actionsの追加・実行はしない。Libraryへの定常的二重保存・ZIP化は不要。push不能時の緊急保存と明示指示時にLibraryを利用できる。既存Libraryファイルは明示指示なく消さない。

LuaLaTeX+latexmk+VS Code LaTeX Workshopを使い、research-hubの `.latexmkrc`, `.vscode/settings.json`, `.vscode/extensions.json` を参照する。出力先は `build/`、PDFとSyncTeXを同居させる。主原稿の移動・改名時はinput、文献、root、README、方針、ビルド設定も更新する。可能な範囲で組版、計算、欠落・参照切れ、生成物を確認し、未実行は未実行と報告する。

**研究の区切りの必須順序：** まず本repoの研究方針・研究ノート・主原稿・READMEを現状に更新し `main` へ保存する。次にhubの最新READMEとAGENTS.mdを確認して、新しい主要到達点・確実性・未解決の核心・次の一手・他研究との依存・正本・実際の資料確認日を該当項目に反映し、hub `main` に通常コミットする。詳細todoや証明はhubへ重複させない。hubの並行変更を保護し、実質的な変更がなければ形式的更新をしない。対象repoとhubの保存成否を別々に確認し、失敗なら未反映と理由を報告する。
