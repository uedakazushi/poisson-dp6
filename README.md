# Poisson structures on degree-six del Pezzo varieties

2026-12-08 / v0.45。日本語LuaLaTeXの研究草稿と、その証明・計算を再開するための現行資料です。正本はこのリポジトリの `main`。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、今回扱う課題を選んでください。** 主題ごとの証明・研究ノート・検証へ進める構成です。

## 研究の現在地

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を研究しています。最優先目標は **P²×P²の完全分類** です。

| 対象 | 確定した範囲 | 残ること |
|---|---|---|
| P²×P² | 少なくとも80成分。一般Poisson階数2は正確に8成分、認定済み一般階数4は72成分。12成分は一般横断二重、他の68成分は一般点滑らか | 全成分の尽性、特殊点の全局所構造 |
| 曲面S6 | Poisson概型はA7 | 本分類の範囲では完了 |
| 旗三様体Fl(3) | 被約5成分、次元13,10,8,8,7。全概型は非被約 | 冪零層と成分交叉の全構造 |
| 三重積(P1)^3 | 指定外部版の8成分、次元13,10×3,9×4を独立監査 | 外部入力と監査範囲は模型ノートに固定 |

P²×P²では全rank2、一方のpureが被約既約、または滑らかな二次曲線＋直線となる全構造の帰属を証明済みです。未知成分があれば一般rank4で、両pureがそれぞれ零または三一次式の積となる範囲に限られます。**80は下界であり、総成分数ではありません。** 文献上の新規性の最終確認も未了です。

## 目的別の入口

| 読む目的 | 正本・入口 |
|---|---|
| 目標、確定範囲、次に解く入力を選ぶ | [00_research_plan.md](00_research_plan.md) |
| 論文を読む、定理と証明を探す | [papers/README.md](papers/README.md) → [poisson-dp6.tex](papers/poisson-dp6.tex) |
| 具体例、未解決入力、障害を使って研究する | [notes/research_notes.md](notes/research_notes.md) → 主題別ノート |
| 必要な検証だけを再実行する | [computations/README.md](computations/README.md) |
| 既知結果の仮定と本研究の貢献を比較する | [notes/literature.md](notes/literature.md)、[references.bib](papers/references.bib) |

二重直線の最小留数から、**十七次元の六成分**を認定しました。C^trの交換対は一般点で滑らか、E^tr・E^dlの交換対は一般横断二重です。ν≠0の全七パラメーター族と、ν=0,T=0の全切片が帰属済みです。純混合階数六では、片側が最大放物支持である全構造をモノポール成分Mへ帰属させ、Mの因子交換不変性も証明しました。

次の最優先課題は、[最小留数のν=0,T≠0の有限共鳴表](notes/product_line_boundaries.md#doubleline-minimal-residue)です。三角形の片側アフィン切片は全帰属済みで、両側交差係数の残部、およびP0の両側非Lie支持は[研究方針](00_research_plan.md)から再開できます。

## 組版と計算

リポジトリ直下で実行します。

```sh
latexmk papers/poisson-dp6.tex
python computations/run_checks.py --list
```

組版はLuaLaTeX・LuaTeX-ja・latexmk・BibTeXを使い、PDFとSyncTeXは `build/` に出力します。VS Codeでは既存のLaTeX Workshop設定を使います。必要な環境と詳しい手順は [原稿案内](papers/README.md)、計算の依存・実行範囲は [計算案内](computations/README.md) を参照してください。

定理・式の番号は節構成に伴って変わるため、研究再開には原稿のTeXラベルとソースへのリンクを使います。数学的主張と十分な証明は論文、補足的な研究知識は主題別ノート、実行コマンドは計算案内にまとめています。

## 確認と運用

新しい三主題の証明と厳密検算を原稿へ統合し、それぞれ独立読解・再実行を完了しました。全139checker・140コマンドの参照・CLI・依存を静的監査しています。全体の尽性、固定切片の閉点分類、概型構造、形式証明、新規性確認は別々の状態として、[研究方針](00_research_plan.md)と各案内で範囲を示します。

通常コミットで `main` に保存し、研究の区切りにresearch-hubへ確定内容と再開先を反映します。PDF・キャッシュ・組版中間物は追跡しません。旧版や作業履歴を現行資料へ追加しない運用は [AGENTS.md](AGENTS.md) に記載しています。
