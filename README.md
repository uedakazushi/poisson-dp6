# Poisson structures on degree-six del Pezzo varieties

**共同研究プロジェクト：大川新之介・植田一石。** 個々の論文の著者は別途確定する。

2026-12-10 / v0.58。日本語LuaLaTeXの研究草稿と、研究を継続・検証するための現行資料。正本はこのリポジトリの `main`。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、[分類地図](notes/classification_map.md)から今回扱う領域を選んでください。** 定理・成分・検算は安定したIDとTeXラベルで検索できます。

## 現在の到達点

| 対象 | 確定した範囲 | 残ること |
|---|---|---|
| P²×P² | 少なくとも106成分。一般階数2は正確に8、認定済み一般階数4は98。一般滑らか83、横断二重16、長さ3が5、長さ4が2 | 全成分の尽性、特殊点の全局所構造 |
| 曲面S6 | Poisson概型はA7 | 本分類の範囲では完了 |
| 旗三様体Fl(3) | 被約5成分、次元13,10,8,8,7。全概型は非被約 | 冪零層と成分交叉の全構造 |
| 三重積(P1)^3 | 指定外部版の8成分、次元13,10×3,9×4を独立監査 | 外部入力と監査範囲は模型ノートに固定 |

P²×P²では全rank≤2に加え、一方のpureが被約既約三次、滑らかな二次曲線＋直線、二重直線＋別線、または**三角形となる全構造**を帰属させています。[三角形の統括定理](papers/sections/product_triangle_exhaustiveness.tex)は、他方pure・最高次混合係数・境界直線のPoisson性・一般Poisson階数に追加仮定を置きません。最終的な零端点入力は、平方零行列対の五正常形を尽くして処理しました。[成分表](papers/sections/product_component_catalogue.tex)の106成分と一般局所環は保持します。

**106は下界であり、総成分数の予想ではありません。** 未帰属点の各pureは**零・相異なる共点三直線・三重直線の三型**に限られます。全体の尽性と文献上の新規性の網羅的確認は未了です。次は[P0の一般支持](notes/product_pure_zero.md#general-support)を調べます。

## 目的別の入口

| 目的 | 入口 |
|---|---|
| 研究の優先順位・達成基準・保存方針 | [00_research_plan.md](00_research_plan.md) |
| 分類済み領域・残部・証明方法を選ぶ | [classification_map.md](notes/classification_map.md)、[21領域の索引](computations/classification_routes.json) |
| 106成分を不変量で検索し、定理・検算へ進む | [成分索引](computations/component_catalogue.json)、[検索CLI](computations/research_index.py) |
| 新候補のJacobi・階数・軌道を診断する | [候補診断CLI](computations/inspect_product_candidate.py)、[使い方](computations/README.md#candidate-inspection) |
| 公表用原稿・証明を読む | [papers/README.md](papers/README.md) → [poisson-dp6.tex](papers/poisson-dp6.tex) |
| 具体入力・構成・障害・例を使う | [notes/research_notes.md](notes/research_notes.md) |
| 必要な検証だけを選んで実行する | [computations/README.md](computations/README.md) |
| 先行研究の仮定と貢献を比較する | [notes/literature.md](notes/literature.md)、[references.bib](papers/references.bib) |

## 再開時のコマンド

リポジトリ直下で実行します。索引の表示・静的監査は数式計算を起動しません。

```sh
python computations/research_index.py route pure_zero
python computations/research_index.py component z_triangle_5_x
python computations/run_checks.py --audit
```

新候補の診断例と組版は次です。

```sh
python computations/inspect_product_candidate.py --example zeta5 --linearization --candidates
latexmk papers/poisson-dp6.tex
```

成分の一般不変量の一致検索と、特殊化を許す候補絞込みを区別します。診断による候補は帰属証明ではありません。分類地図の依存辺は主要な適用関係であり、全証明を形式化したグラフではありません。

## 確認と保存

v0.58では、三角形の最後の零端点入力を全係数で解き、三角形pure全体の全閉点帰属を証明しました。非可換二型の定数矛盾、比例型の全補完、共通像型のPoisson境界、共通核型の第二pureの幾何を使います。三つの新checkerと独立した座標計算を照合し、確認の範囲を[原稿案内](papers/README.md)と[計算案内](computations/README.md)に記します。全既存数学計算の一括再実行や形式証明ではありません。

LuaLaTeX・latexmk・既存のLaTeX Workshop設定を使用し、PDFとSyncTeXは `build/` に出力します。通常コミットで `main` に保存し、研究の区切りにはresearch-hub-okawaを更新します。PDF・キャッシュ・中間物をGitで追跡せず、現行資料へ旧版や作業履歴を追加しません。
