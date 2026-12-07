# Poisson structures on degree-six del Pezzo varieties

2026-12-08 / v0.43。日本語LuaLaTeXの研究草稿と、その証明・計算を再開するための現行資料です。正本はこのリポジトリの `main`。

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

次の優先課題は、三角形の最小Qで残った非対角枝、二重直線の非半単純留数・最高次非零の枝、P0の一般混合支持です。最初の具体入力は t=0,H20≠0 から残った κ=1/4,r=1 の一軌道で、[直線境界ノート](notes/product_line_boundaries.md) に式と着手方法を置いています。

## 組版と計算

リポジトリ直下で実行します。

```sh
latexmk papers/poisson-dp6.tex
python computations/run_checks.py --list
```

組版はLuaLaTeX・LuaTeX-ja・latexmk・BibTeXを使い、PDFとSyncTeXは `build/` に出力します。VS Codeでは既存のLaTeX Workshop設定を使います。必要な環境と詳しい手順は [原稿案内](papers/README.md)、計算の依存・実行範囲は [計算案内](computations/README.md) を参照してください。

定理・式の番号は節構成に伴って変わるため、研究再開には原稿のTeXラベルとソースへのリンクを使います。数学的主張と十分な証明は論文、補足的な研究知識は主題別ノート、実行コマンドは計算案内にまとめています。

## 確認と運用

v0.43は論文と資料の構成整理です。数学的到達点は上記の74成分と確定済みの帰属・局所構造を保持しています。定理・証明等978環境の内容と順序、既存977ラベルと133本の数学コードの保持を照合し、参照・CLI監査を通した。LuaLaTeXで439頁に組版し、概要・目次・導入・主要節・成分表の表示を確認した。数学の計算・独立読解・形式証明・新規性確認は [研究方針](00_research_plan.md) と各案内で区別します。

通常コミットで `main` に保存し、研究の区切りにresearch-hubへ確定内容と再開先を反映します。PDF・キャッシュ・組版中間物は追跡しません。旧版や作業履歴を現行資料へ追加しない運用は [AGENTS.md](AGENTS.md) に記載しています。
