# Poisson structures on degree-six del Pezzo varieties

2026-12-09 / v0.54。日本語LuaLaTeXの研究草稿と、その証明・計算を再開するための現行資料です。正本はこのリポジトリの `main`。

**最初に [研究方針](00_research_plan.md) と [AGENTS.md](AGENTS.md) を読み、今回扱う課題を選んでください。** 主題ごとの証明・研究ノート・検証へ進める構成です。

## 研究の現在地

最優先目標は、複素数上の **P²×P²のPoisson概型の完全分類** です。

| 対象 | 確定した範囲 | 残ること |
|---|---|---|
| P²×P² | 少なくとも106成分。一般Poisson階数2は正確に8成分、認定済み一般階数4は98成分。一般点滑らか83、横断二重16、横断長3が5成分、長4が2成分 | 全成分の尽性、特殊点の全局所構造 |
| 曲面S6 | Poisson概型はA7 | 本分類の範囲では完了 |
| 旗三様体Fl(3) | 被約5成分、次元13,10,8,8,7。全概型は非被約 | 冪零層と成分交叉の全構造 |
| 三重積(P1)^3 | 指定外部版の8成分、次元13,10×3,9×4を独立監査 | 外部入力と監査範囲は模型ノートに固定 |

P²×P²では全rank2に加え、一方のpureが被約既約三次、滑らかな二次曲線＋直線、または**二重直線＋別線**となる全構造を認定済み成分へ帰属させました。二重直線の結論は、他方のpure、最高次混合係数、単純境界のPoisson性に追加仮定を置きません。[全帰属の総括](papers/sections/product_doubleline_exhaustiveness.tex)が証明の入口です。

従って未知成分があれば一般rank4で、両pureはそれぞれ **零・相異なる非共点三直線・相異なる共点三直線・三重直線** の四型に限られます。**106は下界であり、総成分数の予想ではありません。** 文献上の新規性の網羅的確認も未了です。

## 三角形のPoisson境界と混合階数5の交換対

**三角形の三本の境界直線のうち、少なくとも一本の逆像がPoisson因子になる全構造を帰属させました。** 無限遠をその境界に選んだ一般入力 `U=aA+P+bR, V=bH+Q+aS` で、R,Sの同時非零も含む結論です。正則冪零・非可換な交差対を排除し、残る可換な最小対を全係数の八正常族と二次曲線型へ還元しました。

共鳴例外軸から **Z_x/y^(△,5)** の二成分を認定しました。各16次元、一般mixed5・Poisson階数4、一般点滑らかで、群と尺度の軌道が開です。一般pureは三角形／零とその交換であり、既存の16次元mixed5成分と異なります。[全帰属と新しい交換対の証明](papers/sections/product_triangle_cross_membership.tex)が入口です。これで認定数は106となりますが、三本すべてが非対数的な三角形は未解決です。

## 二重直線型の成分と局所構造

定数境界 `U|a=0=E10` の半単純・平行移動・Jordanの三型は、全48混合係数と全10第二pure係数を保って全閉点の帰属を完了しました。半単純型の三つの共鳴値では、次の六成分を認定しています。いずれも16次元、一般mixed4・Poisson階数4です。

| 留数 | 成分 | 一般点の構造 |
|---|---|---|
| σ=−3 | O_x/y^(dc,−3) | 滑らか。PGL3×PGL3軌道が開 |
| σ=3/2 | O_x/y^(dc,3/2) | 滑らか。PGL3×PGL3軌道が開 |
| σ=2 | O_x/y^(dc,2,(3)) | 横断環 `C[[u,v]]/(u²,uv,v²)`。群と尺度の軌道が開 |

滑らかな二対の証明は[半単純型](papers/sections/product_doubleline_constant_semisimple_remainder.tex)、長さ三の対は[共鳴値2の局所環](papers/sections/product_doubleline_constant_resonant_cubic.tex)、平行移動型の全帰属は[その全係数解析](papers/sections/product_doubleline_constant_translation.tex)にあります。長さ三の新しい対は、既存の一変数三重成分T_dl^(3)と埋込み次元・Gorenstein性が異なります。

Jordan型の滑らかな開軌道対、零境界の一変数三重・二重開軌道・共点三直線成分、半整数共鳴の全帰属も現行原稿に保持しています。半整数共鳴の代表点ϑの局所次元17と横断接錐の台は確定していますが、全局所環・被約性・形式枝の一意性は未決です。

## 目的別の入口と次の課題

| 読む目的 | 正本・入口 |
|---|---|
| 目標、確定範囲、次に解く入力を選ぶ | [00_research_plan.md](00_research_plan.md) |
| 論文を読む、定理と証明を探す | [papers/README.md](papers/README.md) → [poisson-dp6.tex](papers/poisson-dp6.tex) |
| 具体例、未解決入力、障害を使う | [notes/research_notes.md](notes/research_notes.md) → 主題別ノート |
| 必要な検証だけを再実行する | [computations/README.md](computations/README.md) |
| 既知結果の仮定と本研究の貢献を比較する | [notes/literature.md](notes/literature.md)、[references.bib](papers/references.bib) |

次は **三本すべてが非対数的な三角形境界** を、三つの順序付き行列束と全64混合＋10第二pure係数を保って解析します。[具体入力](notes/product_line_boundaries.md#triangle-next)から再開できます。P0の両側非Lie支持、共点・三重直線の全尽性も研究方針に保持しています。

## 組版・確認・運用

リポジトリ直下で実行します。

```sh
latexmk papers/poisson-dp6.tex
python computations/run_checks.py --list
```

組版はLuaLaTeX・LuaTeX-ja・latexmk・BibTeXを使い、PDFとSyncTeXは `build/` に出力します。VS Codeでは既存のLaTeX Workshop設定を使います。環境と確認状態は[原稿案内](papers/README.md)、計算の依存と実行範囲は[計算案内](computations/README.md)に記します。

全係数の場合分け・実Poisson変形・成分性・局所環の証明を点検し、対応する厳密計算と独立な座標計算を行っています。全既存計算の一括再実行や形式証明器による確認ではありません。生成、証明点検、計算、組版、GitHub反映は別の確認状態です。

通常コミットで `main` に保存し、研究の区切りにresearch-hubへ確定内容と再開先を反映します。PDF・キャッシュ・組版中間物は追跡しません。旧版や作業履歴を現行資料へ追加しない運用は [AGENTS.md](AGENTS.md) に記載しています。
