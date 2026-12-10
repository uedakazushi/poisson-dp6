# Poisson structures on degree-six del Pezzo varieties

**共同研究プロジェクト：大川新之介・植田一石。** 個々の論文の著者は別途確定する。

2026-12-10 / v0.67。日本語LuaLaTeXの研究草稿と、研究を継続・検証するための現行資料。正本はこのリポジトリの `main`。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、[分類地図](notes/classification_map.md)から今回扱う領域を選んでください。** 定理・成分・検算は安定したIDとTeXラベルで検索できます。

## 現在の到達点

| 対象 | 確定した範囲 | 残ること |
|---|---|---|
| P²×P² | 少なくとも106成分。一般階数2は正確に8、認定済み一般階数4は98。一般滑らか83、横断二重16、長さ3が5、長さ4が2 | 全成分の尽性、特殊点の全局所構造 |
| P²×P²の固定純混合層P0 | 被約5成分、次元19,16,16,13,9。13次元成分D0の一般横断環は長さ6・Hilbert(1,4,1)のGorenstein環、一般接空間17次元 | 五成分の全交叉、D0開軌道外の局所環 |
| 曲面S6 | Poisson概型はA7 | 本分類の範囲では完了 |
| 旗三様体Fl(3) | 被約5成分、次元13,10,8,8,7。全概型は非被約 | 冪零層と成分交叉の全構造 |
| 三重積(P1)^3 | 指定外部版の8成分、次元13,10×3,9×4を独立監査 | 外部入力と監査範囲は模型ノートに固定 |

P²×P²では全rank≤2に加え、一方のpureが被約既約三次、滑らかな二次曲線＋直線、二重直線＋別線、または**三角形となる全構造**を帰属させています。[三角形の統括定理](papers/sections/product_triangle_exhaustiveness.tex)は、他方pure・最高次混合係数・境界直線のPoisson性・一般Poisson階数に追加仮定を置きません。最終的な零端点入力は、平方零行列対の五正常形を尽くして処理しました。[成分表](papers/sections/product_component_catalogue.tex)の106成分と一般局所環は保持します。

両pureが零の層では、**混合階数4の全構造が既知の P0^4∪M に属する**ことを証明しました。左右の支持は、この階数ではともにLie部分代数になります。**混合階数5の全構造もMに属し、少なくとも一方の支持がBorel部分代数となる**ことを証明しました。[全階数4帰属定理](papers/sections/product_puremixed_resonant_support.tex)と[全階数5の構造・帰属定理](papers/sections/product_puremixed_rankfive_structure.tex)を参照してください。**混合階数6の全構造もMに属し、少なくとも一方の支持が最大放物部分代数となる**ことを証明しました。[全階数6の構造・帰属定理](papers/sections/product_puremixed_ranksix_geometry.tex)は、跡直交二平面の退化曲線と外積像の制約を用います。階数5・6では他方の支持が非Lieとなる例があります。P0^4は固定pure零部分概型の16次元成分であり、全Poisson概型の成分数へ追加しません。

**106は下界であり、総成分数の予想ではありません。** 未帰属点の各pureは**零・相異なる共点三直線・三重直線の三型**に限られます。全体の尽性と文献上の新規性の網羅的確認は未了です。**両pureが零となる全Poisson閉点の、全Poisson概型の既知成分への帰属を完了しました。** **混合階数7の左右支持は、跡直交元が tr(Z²)=0・det Z≠0 となる一つの射影共役型に限られる**ことを証明しました。[Cartan三形式による支持定理](papers/sections/product_puremixed_rankseven_cartan.tex)に続き、共通支持上の全Jacobi系をGL3の正常形と固有基底のトーラス束へ還元し、**混合階数7の全構造もMに属する**ことを証明しました。[全階数7帰属定理](papers/sections/product_puremixed_rankseven_jacobi.tex)により、この層は既約18次元です。高階数には[三次可換代数束とスペクトル三次式](papers/sections/product_puremixed_spectral_cubic.tex)も構成しました。この補助三次式が零なら混合階数8の同表現・双対Casimir二型に限られ、既存成分へ帰属します。同表現Casimirの純混合pencil全体もMに属します。**混合階数8の全構造もMまたは双対Casimir成分P0_8へ帰属する**ことを[開Cartan軌道による定理](papers/sections/product_puremixed_rankeight_cartan.tex)で証明しました。次の主課題は共点三直線・三重直線を持つ残部です。

固定pure零部分概型P0の被約既約成分も、**正確に五つ、次元19,16,16,13,9**と分類しました。[五成分の尽性定理](papers/sections/product_puremixed_five_components.tex)は、低階数の片側冪零支持族をモノポール成分Mへ退化させ、両側共線支持の十三次元族D0が残る唯一の追加成分であることを示します。D0の一般混合階数は3、一般Poisson階数は2です。D0に沿う一般完備局所環は、13個の滑らかな変数と[長さ6の横断環](papers/sections/product_puremixed_radial_local.tex)の完備テンソル積です。横断環は四変数・九二次関係、Hilbert関数(1,4,1)のGorenstein環で、完全交叉ではありません。五成分の全交叉と開軌道外の局所構造は未決です。この固定層の五成分を全Poisson概型の成分数へ加算せず、106という下界を保持します。

**共点三直線と第二pure零の全閉点を帰属した。** 非零の共点対は既存の全帰属を使い、零対の境界二平面に残る従属入力も全て処理した。非共鳴四変数族は普遍Poisson pencilと実射影同定で全I_yへ入り、共鳴八変数二式の主閉包は滑らかな通過点を介して全C_x^trへ入る。二つの例外六変数族も二重直線へのpencilで全帰属する。従って共点型の未帰属点はR=L=0かつB≠0に限る。両側が共点三直線で両共点対が零ならπ_ac=0を証明し、残る全解を16変数16二次式と任意双一次H0へ還元した。**三重直線の最高次独立共通核型も全閉点を帰属した。** 六変数族Φ0は標準r行列の実縮約と六次行列式32/9の支配性により全K_s、四変数族Φ1は全C_concへ入る。Φ0の群・尺度による掃引閉包はK_s内の16次元既約境界部分族である。残る最高次入力は零・比例・独立共通像の三型である。全体の尽性は未完で、106は成分数の下界である。証明の入口は[共点・三重直線章](papers/chapters/product_concurrent_triple_boundaries.tex)。

## 目的別の入口

| 目的 | 入口 |
|---|---|
| 研究の優先順位・達成基準・保存方針 | [00_research_plan.md](00_research_plan.md) |
| 分類済み領域・残部・証明方法を選ぶ | [classification_map.md](notes/classification_map.md)、[分類領域の索引](computations/classification_routes.json) |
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

v0.67では、共点三直線／零pureの全閉点帰属を完了しました。従属四変数族の全I_y帰属、共鳴入力の全帰属、両共点零対の16変数還元、三重直線Φ0の全K_s帰属を本文へ統合しました。全パラメーターの変形・実射影同定・全Jacobi微分、定数pivotの消去、縮約と支配性の行列式を検算しました。現行方針は残る四pure型組合せへ進みます。固定P0のD0の長さ6一般横断環を含む既存成果も保持しています。独立読解、数学checker、静的監査、組版の状態は[原稿案内](papers/README.md#現行版の確認状態)に集約します。全既存数学計算の一括再実行や形式証明ではありません。

LuaLaTeX・latexmk・既存のLaTeX Workshop設定を使用し、PDFとSyncTeXは `build/` に出力します。通常コミットで `main` に保存し、研究の区切りにはresearch-hub-okawaを更新します。PDF・キャッシュ・中間物をGitで追跡せず、現行資料へ旧版や作業履歴を追加しません。
