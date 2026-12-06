# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-06 / v0.8。再開時は本書、[AGENTS.md](AGENTS.md)、必要な[主原稿](papers/poisson-dp6.tex)・[研究ノート](notes/research_notes.md)の順に読む。全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 研究固有の目標と達成基準

基礎体は C。滑らかな次数6のdel Pezzo多様体（曲面S6、三重積(P1)^3、旗三様体Fl(3)、四次元積P2×P2）上の **Poisson概型の被約既約成分の完全分類を最優先** とする。全成分の幾何的構成、次元、網羅性、非包含性、一般点の局所構造を証明した後、交叉・非被約構造・自己同型商・相対モジュライ・量子化へ進む。特異・錐型は現段階の対象外。

**Fl(3)の五成分の尽性を独立に証明したため、主課題を四次元積P2×P2の全分類へ移す。** 元の全次数6模型の分類という目標は維持する。三重積8成分の既存証明の独立監査を並行課題とし、Fl(3)では概型の非被約性までを確定した上で、その詳細を後続課題とする。

## 現在の到達点と確実性

以下の「本文に証明」は形式証明・文献的新規性の確定を意味しない。Gaussian階数は8次元空間W上の反対称行列の階数で、三様体上の双ベクトルの点ごとの階数とは異なる。

| 対象 | 現在の主張 | 証明・検証の所在 |
|---|---|---|
| S6 | Poisson概型はアフィン空間A7 | 本文 prop:surface。曲面ではJacobi恒等式が自明、Riemann–RochとKodaira消滅 |
| Fl(3)の被約台 | **ちょうど五成分R,B,P−,P+,A、次元13,10,8,8,7、一般Gaussian階数2,4,6,6,6。全成分で一般点が滑らか** | thm:flag-complete。成分構成・接空間計算に、接ベクトル場・閉形式・安定な有理第一積分の尽性を統合 |
| Fl(3)の最後の幾何的分岐 | primitiveな第一積分で可約ファイバーの余剰成分数r(f)≤1なら一般ファイバー類H、従ってpencil | lem:flag-ruling-galois, prop:flag-rational-stable-pencil。有限étale被覆の二つの可換推移的モノドロミー、垂直不変因子の次数≤3。今回複数の独立論理点検 |
| Fl(3)の概型 | Jacobi ideal Iは非根基。四次Pfaffian Pはsqrt(I)\I。八つの三次共変式Cはsqrt(I)に属し、15P+tr(bC)はIに属する | thm:flag-cubic-reduction, cor:flag-nonreduced。有理数行列1397×600、階数579→580、264非零乗数の恒等式を再実行 |
| Fl(3)の階数≤4 | 支持概型Gr(4,W)∩P(ker L)≅P²×P²。R∪Bで尽くす | thm:flag-support-four。9固定点、全接空間4、矩形微分4、独立論理点検と厳密再計算 |
| Fl(3)の零因子 | 零因子を持つ全非零解はP±。各被約成分はSegre P²×P⁵錐、q×pencil、Gaussian rank=2 rank(q) | thm:flag-divisorial。adjugate恒等式、対称Q恒等式を検算 |
| Fl(3)の階数6 | 可換な二平面K=(im η)^⊥の五型を計算し、rank6はP±とaffine軌道で分類。完全分類により全rank6でKは可換、rank8は存在しない | prop:flag-abelian-kernel, thm:flag-complete。局所化ideal等式、非正則接性のPfaffian包含も実行 |
| 切断への延長 | 三重積の固定滑らかな(1,1,1)曲面への一意Poisson延長。Fl(3)も集合として一意、特殊な一次元部分上だけ延長ファイバーが二重点 | thm:extension, thm:flagunique。延長公式を基底ごとに記号確認 |
| P²×P² | 双ベクトル84=10+64+10、Jacobi値域80+80。incidence一般制限核9、分離20次元成分、混合階数1の必要十分条件 | prop:84, prop:product-jacobi, thm:separable, prop:rankone。全成分の尽性は未了 |
| (P1)^3 | 8成分（13が1、10が3、9が4）、一般点の被約性 | [nc-birat-3foldsの既存原稿](https://github.com/uedakazushi/nc-birat-3folds/blob/main/monograph/classification_cube.tex)を明示的入力とする。本研究での全証明の独立監査は未了 |

## 残る核心と次の着手

1. **四次元積の完全分類。** π=A+R+Bの純粋10・混合64・純粋10変数を使う。本文prop:product-jacobiの二式 2[A,R]+[R,R]_(2,1)=0、2[B,R]+[R,R]_(1,2)=0 を有理数座標で実装する。Rを8×8行列としてrank strataで調べ、まず混合階数2に対して両因子の支持二平面・Lie括弧と純粋三次形式を同時に正規化する。20次元分離成分以外の候補構成・接空間・網羅性を区別する。
2. **三重積の既存入力の独立監査。** 指定原稿の8成分の定義、尽性の依存先、境界、一般点の被約性を具体箇所ごとに確認する。他研究の著者情報・公開範囲・変更を保持し、必要な現行証明だけを参照する。
3. **Fl(3)の概型構造。** 五成分の尽性は解決済みなので再探索しない。全Jacobi idealが非根基であることを出発点に、Pfaffianの冪零指数、八つの三次共変式の根基所属証明書、成分交叉と埋め込まれた成分を求める。全構造の決定と形式証明は未了。
4. **文献・境界・公表整理。** Kusterの三成分分類と本稿の独立証明・零因子・非被約性の関係を精査し、新規性を確定する。特異切断への延長、自己同型商・量子化は全模型の分類後に進める。

## 先行研究と主張の位置づけ

一次資料：Kuznetsov–Prokhorov Theorem 1.2(vi)、Pym概説、Lu–Mouquinの特定旗Poisson族、Benedetti–Faenzi–Muniz Theorem A/B・§6。

Loray–Pereira–Touzet (2013), arXiv:1112.3871v3 のTheorem 1.1、Lemma 2.5、Theorems 1.2/3.2、3.3を用いる。各仮定をF上で確認し、Picard数1の全分類Theorem 9.1やProposition 3.5は適用しない。

Kuster, arXiv:2503.14446v3（2026-07-28）, Theorem 5.7にはprimitive葉層の三成分R,B,Aが既に記載される。三族や三成分という主張自体を新規とはしない。同稿§5.2.1のProposition 5.3の仮定範囲と、安定分岐の尽性の依存箇所を確認した。本稿の完全分類証明はこの定理を入力とせず、上記Galois補題と三次式の次数評価で独立に閉じる。Example 5.6の補足記述に対する明示例は本文rem:flag-log-counterexampleとノートに置く。分類定理そのものへの反例とは扱わない。書誌・参照箇所は `papers/references.bib` と本文Introduction。文献上の新規性の全調査は未完。

## 再現・検証と組版

Python 3.12.16 + SymPy 1.14.0で、READMEの八つの `computations/check_*.py` を個別に実行できる。有限計算は厳密な有理数・記号計算で実行済み。最新のaffine作用比較、四次恒等式、葉層の明示例も実行し全assert成功。モノドロミー・重複度・次数評価は本文の数学的証明であり、複数の独立論理点検を行った。乱数探索や数値近似は尽性の証明に使わない。形式証明器は未使用。

主原稿のラベル・相互参照・引用文献と環境の整合を静的に確認した。LuaLaTeX組版はv0.8で実行したが、実行環境にlualatex formatとLuaTeX-jaが欠落し、本文読み込み前に失敗した。PDF・SyncTeXは未生成で、原稿由来の組版エラーの有無は未確認。通常環境ではルートで `latexmk papers/poisson-dp6.tex`、出力は `build/`。VS Code設定とソースを保持し、著者欄は空とする。

## 正本と再開

正本は `uedakazushi/poisson-dp6/main`。主原稿は `papers/poisson-dp6.tex`、ノートは `notes/research_notes.md`。Fl(3)の被約成分分類を完了した現在の成果を保持し、四次元積から全模型の分類を続ける。区切りに本repoを保存した後、最新hubの対応項目だけを更新する。2026-12-06のcollaborator照会はshinnosukeokawaについてpublic repoのreadであり、共同編集権限の証拠とはしない。権限・著者情報は変更しない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（重要性、新規性、理解、応用、正確性、実現性）により優先度を変更でき、重要な変更理由・元の目標の既解決点と残課題を現行方針へ簡潔に統合する。証明済み・条件付き・未完成・予想・計算観察を分け、既知結果と研究成果、今回の論理点検・計算・形式証明を混同しない。一次資料を確認し、Introductionで仮定と新規性の関係を説明し、未確認事項を推測しない。公表論文は現在有効な証明を完全に保持し、研究ノートは未公表の着想・障害を整理し、会話ログや更新履歴を蓄積しない。旧版や重複・再生成可能な中間物を残さず、現行一式だけで研究再開できるようにする。

GitHub管理を開始したため、このrepoの `main` を正本とし、区切りごとにユーザーの追加承諾なく通常コミットとpushを行ってよい。force pushやGitHub Actionsの追加・起動はしない。他の作業者の変更を保持し、15〜30分程度を目安に保存する。Libraryへの定常二重保存やZIP作成は不要で、push失敗時の緊急保存または明示指示時に利用する。既存Library資料は明示指示なく削除しない。PDFは原則Git管理せずソースと検証に必要な最小限の再現資産を保持する。保存前に参照、必要な組版・検算を可能な範囲で確認し、生成・証明検証・計算・組版・push・hub更新の状態を区別する。

研究の区切りでは対象repoの現行方針・ノート・本文・READMEを先に保存してから、最新のresearch-hubを確認し主要到達点、主張の確実性、未解決の核心、次の一手、依存、正本・実際の確認日をhubの該当項目へ通常コミットで更新する。詳細todoや証明をhubへ重複させない。hub更新ができなければ対象成果を保存し、未反映理由を報告する。ルートAGENTS.mdも同じ義務を規定する。
