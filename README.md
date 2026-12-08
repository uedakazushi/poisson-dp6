# Poisson structures on degree-six del Pezzo varieties

2026-12-08 / v0.52。日本語LuaLaTeXの研究草稿と、その証明・計算を再開するための現行資料です。正本はこのリポジトリの `main`。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、今回扱う課題を選んでください。** 主題ごとの証明・研究ノート・検証へ進める構成です。

## 研究の現在地

複素数上の滑らかな次数6のdel Pezzo多様体のPoisson概型を研究しています。最優先目標は **P²×P²の完全分類** です。

| 対象 | 確定した範囲 | 残ること |
|---|---|---|
| P²×P² | 少なくとも98成分。一般Poisson階数2は正確に8成分、認定済み一般階数4は90成分。一般点滑らか77、横断二重16、横断長3が3成分、長4が2成分 | 全成分の尽性、特殊点の全局所構造 |
| 曲面S6 | Poisson概型はA7 | 本分類の範囲では完了 |
| 旗三様体Fl(3) | 被約5成分、次元13,10,8,8,7。全概型は非被約 | 冪零層と成分交叉の全構造 |
| 三重積(P1)^3 | 指定外部版の8成分、次元13,10×3,9×4を独立監査 | 外部入力と監査範囲は模型ノートに固定 |

P²×P²では全rank2、一方のpureが被約既約、または滑らかな二次曲線＋直線となる全構造の帰属を証明済みです。未知成分があれば一般rank4で、両pureがそれぞれ零または三一次式の積となる範囲に限られます。**98は下界であり、総成分数ではありません。** 文献上の新規性の最終確認も未了です。

## 目的別の入口

| 読む目的 | 正本・入口 |
|---|---|
| 目標、確定範囲、次に解く入力を選ぶ | [00_research_plan.md](00_research_plan.md) |
| 論文を読む、定理と証明を探す | [papers/README.md](papers/README.md) → [poisson-dp6.tex](papers/poisson-dp6.tex) |
| 具体例、未解決入力、障害を使って研究する | [notes/research_notes.md](notes/research_notes.md) → 主題別ノート |
| 必要な検証だけを再実行する | [computations/README.md](computations/README.md) |
| 既知結果の仮定と本研究の貢献を比較する | [notes/literature.md](notes/literature.md)、[references.bib](papers/references.bib) |

**二重直線の零境界 `A=a, U|a=0=0` は、最高次係数を全て残したまま全閉点の帰属を完了しました。** 正則Pの全表では、Aの主枝・追加枝がF4、Aの共鳴枝がO_x^dc、Bの主部がT_dl^(3)、s=2追加部がO_x^dc,(2)、Cの主部がB^triangle、μ=−1追加部がR_ccへ入ります。水平最小Pへの還元を逆向きに使わず、循環のない証明で零境界全体を覆います。[全帰属の証明](papers/sections/product_doubleline_highest_membership.tex)を参照してください。

零境界から得た四成分は、**16次元・一般横断環 `C[[z]]/(z³)` の交換不変成分T_dl^(3)**、**16次元・一般二重の開軌道対O_x/y^dc,(2)**、**17次元・一般点滑らか・両pure共点三直線の交換不変成分R_cc**です。長さ三のT_dl^(3)は、既存Q_x/y^(3)の `C[[z,w]]/(z,w)^2` と埋込み次元・Gorenstein性が異なります。証明と全パラメーターの再現資産は[三次横断障害](papers/sections/product_doubleline_highest_cubic.tex)・[追加枝の成分](papers/sections/product_doubleline_highest_exceptional.tex)にまとめました。

R_ccには全パラメーターで同値な対称三変数表示Σ_(u,v,k)があり、因子交換は(u,v,k)↦(v,u,−k)となります。稠密開集合では磁気項を持つ余接束の括弧として表せます。C主部の全パラメーターを保つ射影退化と、B主部の自由係数を移す明示剪断も現行の証明・検証器へ統合しています。

**非零最小一次境界 `U|a=0=bE10` の全補完は一般rank2です。** 境界を保つ座標変換の後に二つの正常族で尽くされ、最高次K=L=0も全Jacobi式から従います。[全補完の証明](papers/sections/product_doubleline_minimal_linear.tex)により、この入力の帰属は完了しました。

定数境界E10のJordan型からは、**16次元・一般点滑らかの開軌道対O_x/y^(dc,J)** を認定しました。一般pure型は二重直線／共点三直線ですが、単純境界がPoisson不変でないため、旧O_x/y^dcとは相異なります。成分数98のうち、この二成分も一般rank4・mixed4です。[四変数族・成分性・相異性の証明](papers/sections/product_doubleline_minimal_constant_exceptional.tex)を参照してください。

**定数E10のJordan型は、r=0の例外枝も含めて全閉点の帰属を完了しました。** z=0の五変数族は既存Q_y^(3)と同じ掃引閉包を持ち、最後の二変数族はC_x^trへの実Poisson pencilで帰属します。半整数共鳴の第二正常族IIも、特殊値を含め全てR_ccへ帰属しました。[実直線と射影正常化](papers/sections/product_doubleline_constant_half_geometry.tex)により代表点ϑを既知成分へ移し、四次までの真の初項から局所次元17と横断接錐の台一本を証明しています。成分数の下界は98のままで、局所環の被約性・形式枝の一意性は未決です。

次は**定数最小境界 `U|a=0=E10` の半単純残部と平行移動型**を扱います。[具体入力](notes/product_line_boundaries.md#doubleline-minimal-boundary)ではCの三つの正常型と全係数式、既帰属部分を区別しています。三角形のR,S同時非零、P0の両側非Lie支持も[研究方針](00_research_plan.md)に保持しています。

## 組版と計算

リポジトリ直下で実行します。

```sh
latexmk papers/poisson-dp6.tex
python computations/run_checks.py --list
```

組版はLuaLaTeX・LuaTeX-ja・latexmk・BibTeXを使い、PDFとSyncTeXは `build/` に出力します。VS Codeでは既存のLaTeX Workshop設定を使います。必要な環境と詳しい手順は [原稿案内](papers/README.md)、計算の依存・実行範囲は [計算案内](computations/README.md) を参照してください。

定理・式の番号は節構成に伴って変わるため、研究再開には原稿のTeXラベルとソースへのリンクを使います。数学的主張と十分な証明は論文、補足的な研究知識は主題別ノート、実行コマンドは計算案内にまとめています。

## 確認と運用

IIの全値同定・実Poisson直線・ϑの真の四次初項、Jordan型の全帰属、半単純残部の有限還元について、証明を点検し、対応する厳密計算を実行しました。ϑの局所次元17は、既知成分への実帰属による下界と全Jacobi概型の初項による上界を合わせた結論です。生成・計算・組版・GitHub反映は別の確認状態です。全既存計算の一括再実行や形式証明器による確認ではありません。詳しい実行・組版状態は各案内に記します。

通常コミットで `main` に保存し、研究の区切りにresearch-hubへ確定内容と再開先を反映します。PDF・キャッシュ・組版中間物は追跡しません。旧版や作業履歴を現行資料へ追加しない運用は [AGENTS.md](AGENTS.md) に記載しています。
