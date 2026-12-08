# Poisson structures on degree-six del Pezzo varieties

2026-12-08 / v0.48。日本語LuaLaTeXの研究草稿と、その証明・計算を再開するための現行資料です。正本はこのリポジトリの `main`。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、今回扱う課題を選んでください。** 主題ごとの証明・研究ノート・検証へ進める構成です。

## 研究の現在地

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を研究しています。最優先目標は **P²×P²の完全分類** です。

| 対象 | 確定した範囲 | 残ること |
|---|---|---|
| P²×P² | 少なくとも92成分。一般Poisson階数2は正確に8成分、認定済み一般階数4は84成分。一般点滑らか74、横断二重14、横断長3と長4が各2成分 | 全成分の尽性、特殊点の全局所構造 |
| 曲面S6 | Poisson概型はA7 | 本分類の範囲では完了 |
| 旗三様体Fl(3) | 被約5成分、次元13,10,8,8,7。全概型は非被約 | 冪零層と成分交叉の全構造 |
| 三重積(P1)^3 | 指定外部版の8成分、次元13,10×3,9×4を独立監査 | 外部入力と監査範囲は模型ノートに固定 |

P²×P²では全rank2、一方のpureが被約既約、または滑らかな二次曲線＋直線となる全構造の帰属を証明済みです。未知成分があれば一般rank4で、両pureがそれぞれ零または三一次式の積となる範囲に限られます。**92は下界であり、総成分数ではありません。** 文献上の新規性の最終確認も未了です。

## 目的別の入口

| 読む目的 | 正本・入口 |
|---|---|
| 目標、確定範囲、次に解く入力を選ぶ | [00_research_plan.md](00_research_plan.md) |
| 論文を読む、定理と証明を探す | [papers/README.md](papers/README.md) → [poisson-dp6.tex](papers/poisson-dp6.tex) |
| 具体例、未解決入力、障害を使って研究する | [notes/research_notes.md](notes/research_notes.md) → 主題別ノート |
| 必要な検証だけを再実行する | [computations/README.md](computations/README.md) |
| 既知結果の仮定と本研究の貢献を比較する | [notes/literature.md](notes/literature.md)、[references.bib](papers/references.bib) |

二重直線の最小留数では、ν≠0とν=0の全共鳴枝を帰属させ、**零境界かつ最高次係数零の全閉点の帰属**を完了しました。C^trの交換対は一般点で滑らか、E^tr・E^dlの交換対は一般横断二重、Q^(3)・Q^(4)の交換対はそれぞれ横断長3・4です。最後の二対の一般横断環は `C[[z,w]]/(z,w)^2`、`C[[z,w]]/(z^2,w^2)` と異なります。これらは全て17次元成分です。純混合階数六の片側最大放物支持の全M帰属と、Mの因子交換不変性も保持しています。

最高次束の全元は冪零であり、全Poisson条件からK²=L²=KL=LK=0が従います。正則冪零型と独立な共通核型は存在しません。最高次が比例しL≠0の全閉点は帰属済みで、残余二族は**三角形／零pureの滑らかな16次元四成分Z_x/y^(△,3)、Z_x/y^(△,4)**の境界となります。[構成と成分性](papers/sections/product_triangle_zero_pure_components.tex)には全パラメーターの実変形と厳密な接空間証明書があります。

独立共通像型に加え、L=0の半単純Pと垂直最小Pも全帰属しました。水平最小Pは正則P=∂c+c∂dの掃引閉包へ移るため、正則PのL三枝とA主枝も帰属したため、次の最優先課題は**残るAの追加枝、B、Cの帰属**です。零係数・例外値を含む[具体入力](notes/product_line_boundaries.md#doubleline-highest)から再開できます。三角形のR,S同時非零、およびP0の両側非Lie支持も[研究方針](00_research_plan.md)に保持しています。

**E_x/y^nsは17次元の一般二重成分、O_x/y^dcは16次元の一般滑らかな開軌道成分**です。前者の一般Pfaffianは両因子に分離せず、後者の一般pureは二重直線／共点三直線です。成分性・相異性の証明は[非分離二重成分](papers/sections/product_doubleline_highest_mixed_double.tex)と[正則Pの全閉点表・開軌道](papers/sections/product_doubleline_highest_regular_p.tex)にあります。

## 組版と計算

リポジトリ直下で実行します。

```sh
latexmk papers/poisson-dp6.tex
python computations/run_checks.py --list
```

組版はLuaLaTeX・LuaTeX-ja・latexmk・BibTeXを使い、PDFとSyncTeXは `build/` に出力します。VS Codeでは既存のLaTeX Workshop設定を使います。必要な環境と詳しい手順は [原稿案内](papers/README.md)、計算の依存・実行範囲は [計算案内](computations/README.md) を参照してください。

定理・式の番号は節構成に伴って変わるため、研究再開には原稿のTeXラベルとソースへのリンクを使います。数学的主張と十分な証明は論文、補足的な研究知識は主題別ノート、実行コマンドは計算案内にまとめています。

## 確認と運用

非比例P四型の全係数還元と帰属、正則型への実変形、新二対四成分について、四つの数学的単位を独立読解し、四checkerを厳密実行しました。E^nsでは普遍核方向と二次障害、O^dcでは全Jacobi階数68と実軌道次元16、全パラメーターの大域Poisson恒等式を確認しました。全既存計算の一括再実行や形式証明器による確認ではありません。静的監査・組版・新規性の状態は、[研究方針](00_research_plan.md)と各案内で範囲を示します。

通常コミットで `main` に保存し、研究の区切りにresearch-hubへ確定内容と再開先を反映します。PDF・キャッシュ・組版中間物は追跡しません。旧版や作業履歴を現行資料へ追加しない運用は [AGENTS.md](AGENTS.md) に記載しています。
