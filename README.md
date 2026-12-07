# Poisson structures on degree-six del Pezzo varieties

2026-12-08 / v0.44。日本語LuaLaTeXの研究草稿と、その証明・計算を再開するための現行資料です。正本はこのリポジトリの `main`。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、今回扱う課題を選んでください。** 主題ごとの証明・研究ノート・検証へ進める構成です。

## 研究の現在地

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を研究しています。最優先目標は **P²×P²の完全分類** です。

| 対象 | 確定した範囲 | 残ること |
|---|---|---|
| P²×P² | 少なくとも74成分。一般Poisson階数2は正確に8成分、認定済み一般階数4は66成分。8成分は一般横断二重、他の66成分は一般点滑らか | 全成分の尽性、特殊点の全局所構造 |
| 曲面S6 | Poisson概型はA7 | 本分類の範囲では完了 |
| 旗三様体Fl(3) | 被約5成分、次元13,10,8,8,7。全概型は非被約 | 冪零層と成分交叉の全構造 |
| 三重積(P1)^3 | 指定外部版の8成分、次元13,10×3,9×4を独立監査 | 外部入力と監査範囲は模型ノートに固定 |

P²×P²では全rank2、一方のpureが被約既約、または滑らかな二次曲線＋直線となる全構造の帰属を証明済みです。未知成分があれば一般rank4で、両pureがそれぞれ零または三一次式の積となる範囲に限られます。**74は下界であり、総成分数ではありません。** 文献上の新規性の最終確認も未了です。

## 目的別の入口

| 読む目的 | 正本・入口 |
|---|---|
| 目標、確定範囲、次に解く入力を選ぶ | [00_research_plan.md](00_research_plan.md) |
| 論文を読む、定理と証明を探す | [papers/README.md](papers/README.md) → [poisson-dp6.tex](papers/poisson-dp6.tex) |
| 具体例、未解決入力、障害を使って研究する | [notes/research_notes.md](notes/research_notes.md) → 主題別ノート |
| 必要な検証だけを再実行する | [computations/README.md](computations/README.md) |
| 既知結果の仮定と本研究の貢献を比較する | [notes/literature.md](notes/literature.md)、[references.bib](papers/references.bib) |

三角形では **S=0またはR=0の片側アフィン二境界切片全体** を、最小Qの非対角・非半単純gradingも含めて帰属させました。二重直線の最高次零の零境界では、未帰属点を最小冪零留数D=∂dの三つの多項式恒等式へ還元しました。純混合では任意の支持の余次元一部分空間に対する括弧像の次元差が高々2であることを証明し、mixed6/7の支持候補を絞りました。

次の最優先課題は、[最小留数のν≠0七パラメーター族](notes/product_line_boundaries.md#doubleline-minimal-residue)の全帰属です。三角形の両側交差係数、P0の残る支持も[研究方針](00_research_plan.md)から再開できます。

## 組版と計算

リポジトリ直下で実行します。

```sh
latexmk papers/poisson-dp6.tex
python computations/run_checks.py --list
```

組版はLuaLaTeX・LuaTeX-ja・latexmk・BibTeXを使い、PDFとSyncTeXは `build/` に出力します。VS Codeでは既存のLaTeX Workshop設定を使います。必要な環境と詳しい手順は [原稿案内](papers/README.md)、計算の依存・実行範囲は [計算案内](computations/README.md) を参照してください。

定理・式の番号は節構成に伴って変わるため、研究再開には原稿のTeXラベルとソースへのリンクを使います。数学的主張と十分な証明は論文、補足的な研究知識は主題別ノート、実行コマンドは計算案内にまとめています。

## 確認と運用

新しい三主題の証明と厳密検算を原稿へ統合し、それぞれ独立読解・再実行を完了しました。全136checker・137コマンドの参照・CLI・依存を静的監査しています。全体の尽性、固定切片の閉点分類、概型構造、形式証明、新規性確認は別々の状態として、[研究方針](00_research_plan.md)と各案内で範囲を示します。

通常コミットで `main` に保存し、研究の区切りにresearch-hubへ確定内容と再開先を反映します。PDF・キャッシュ・組版中間物は追跡しません。旧版や作業履歴を現行資料へ追加しない運用は [AGENTS.md](AGENTS.md) に記載しています。
