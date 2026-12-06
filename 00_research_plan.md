# 研究方針：次数6のdel Pezzo多様体上のPoisson構造

2026-12-06 / v0.7。再開時は本書、[AGENTS.md](AGENTS.md)、必要な[主原稿](papers/poisson-dp6.tex)・[研究ノート](notes/research_notes.md)の順に読む。全体の入口は [research-hub](https://github.com/uedakazushi/research-hub)。

## 研究固有の目標と達成基準

基礎体は C。滑らかな次数6のdel Pezzo多様体（曲面S6、三重積(P1)^3、旗三様体Fl(3)、四次元積P2×P2）上の **Poisson概型の被約既約成分の完全分類を最優先** とする。全成分の幾何的構成、次元、網羅性、非包含性、一般点の局所構造を証明した後、交叉・非被約構造・自己同型商・相対モジュライ・量子化へ進む。特異・錐型は現段階の対象外。

Fl(3)で低階数の尽性に続いて高階数の具体的成分・条件付き尽性を得たため、まず同三様体の全分類を詰める。全次数6模型の分類という元の目標は維持し、四次元積の混合部分と三重積の既存証明の独立監査も残す。

## 現在の到達点と確実性

以下の「本文に証明」は形式証明・文献的新規性の確定を意味しない。Gaussian階数は8次元空間W上の反対称行列の階数で、三様体上の双ベクトルの点ごとの階数とは異なる。

| 対象 | 現在の主張 | 証明・検証の所在 |
|---|---|---|
| Fl(3)の座標 | ∧²W≅H0(∧²TF)、dim W=8。Jacobiは27独立二次式 L(η²)=0、dim ker L=43 | 本文 thm:flaggauss, prop:plucker。整数係数・有理数計算 |
| Fl(3)の階数≤4 | 支持概型 Gr(4,W)∩P(ker L)≅P²×P²。13次元pencil Rと10次元二重pencil Bで集合として尽くす | thm:flag-support-four。9固定点、全接空間4、矩形微分4。今回論理点検とコード再実行 |
| Fl(3)の放物型 | P±は各8次元の被約既約成分、Segre P²×P⁵のアフィン錐。q×pencilで表示、Gaussian rank=2 rank(q)。零因子を持つ全非零Poisson構造はこの二族 | thm:parabolic, thm:flag-divisorial。一般Bのadjugate恒等式、接空間・対称Q恒等式を厳密検算 |
| Fl(3)のaffine型 | A=diag(1,0,-1), N=E01+E12からのX_A∧X_Nの軌道閉包は7次元既約成分。Gaussian rank6、核〈N,N²〉。既知4成分と異なる | thm:flag-affine。Jacobi微分21、軌道微分7、小行列式mod101=41,85 |
| Fl(3)の条件付き階数6 | K=(im η)^⊥が可換ならP±と7次元affine軌道の3型で尽くす。非正則大域ベクトル場に接する全Poisson構造も既知五成分に属する | prop:flag-abelian-kernel, prop:flag-nonregular-tangent。Q上Gröbner剰余、局所化ideal等式、Pfaffian二乗包含を実行 |
| 切断への延長 | 三重積の固定滑らかな(1,1,1)曲面への一意Poisson延長。Fl(3)も集合として一意、特殊な一次元部分上だけ延長ファイバーが二重点 | 本文 §2, thm:flagunique。延長公式を基底ごとに記号確認 |
| P²×P² | 双ベクトル空間84=10+64+10、incidenceへの一般制限核9。分離20次元族が一般点で滑らかな成分、混合階数1は両純粋項の保存ベクトル場で判定 | 本文 §3。制限核とPoisson接性を区別 |
| (P1)^3 | 8成分（13が1、10が3、9が4）、一般点の被約性 | [nc-birat-3foldsの既存原稿](https://github.com/uedakazushi/nc-birat-3folds/blob/main/monograph/classification_cube.tex)に証明あり。本研究での全証明の独立監査は未了 |

Fl(3)で確定した五成分の次元は **13,10,8,8,7**。すべて一般点で滑らかだが、無条件の五成分尽性はまだない。非放物型階数6は実在するので、放物型だけの尽性を目標にしない。

## 残る核心と次の着手

1. **Fl(3)の無条件尽性。** Gaussian階数8の不存在と、階数6でのKの可換性を証明するか、反例・追加成分を構成する。K可換の五型の支持計算は完了しているので繰り返さない。大域ベクトル場に接する場合の分類を葉層の構造定理と組み合わせる。零因子を持たない葉層の半安定性、閉有理一形式の分岐、安定な有理第一積分の分岐を区別する。特にPicard数2では二成分の可約特殊ファイバーが一つ残り、その部分的重複を見落とさない。詳細は研究ノート。
2. **四次元積の完全分類。** 84変数を純粋10・混合64・純粋10に分け、混合テンソル階数と純粋三次曲線の型で層別化する。20次元分離成分以外の候補の構成・接空間・網羅性を別々に扱う。
3. **既存入力・文献と境界。** 三重積8成分の証明を具体箇所ごとに監査。Fl(3)特異切断への延長と成分交叉は尽性後に進める。全Jacobi idealの根基性・形式検証・網羅的新規性調査は未了。

## 文献と検証の現在地

一次資料：Kuznetsov–Prokhorov Theorem 1.2(vi)（模型分類）、Pym概説、Lu–Mouquinの特定旗Poisson族、Benedetti–Faenzi–Muniz Theorem A/B・§6。今回Loray–Pereira–Touzet (2013), arXiv:1112.3871v3 のTheorem 1.1, Lemma 2.5, Theorem 9.1を確認した。Theorem 9.1の全分類はPicard数1限定でFl(3)に直接適用できない。書誌は `papers/references.bib`。検索でFl(3)全分類を発見していないことは新規性の証明ではない。

Python 3 + SymPyで `computations/check_flag.py`, `check_support.py`, `check_affine.py`, `check_rank6_supports.py`, `check_tangent_symmetries.py`, `check_divisorial.py` を再現する。新しい有限計算は有理数・記号計算で検証済み。乱数探索は証明に使わない。

LuaLaTeX組版を実行したが、実行環境にlualatex formatとLuaTeX-jaが欠落し、本文読み込み前に失敗した。PDF・SyncTeXは未生成。通常環境ではルートで `latexmk papers/poisson-dp6.tex`、出力は `build/`。VS Code設定とソースは保持する。著者欄は空。

## 正本と再開

正本は `uedakazushi/poisson-dp6/main`。主原稿は `papers/poisson-dp6.tex`、ノートは `notes/research_notes.md`。全分類論文は未完成。研究の区切りに本repoを保存した後、最新のhubの対応項目だけを更新する。2026-12-06のcollaborator照会はshinnosukeokawaについてpublic repoのreadであり、共同編集権限の証拠とはしない。権限・著者情報は変更しない。

## 一般の研究運営原則と保存許可（研究固有方針とは別）

研究価値（重要性、新規性、理解、応用、正確性、実現性）により優先度を変更でき、重要な変更理由・元の目標の既解決点と残課題を現行方針へ簡潔に統合する。証明済み・条件付き・未完成・予想・計算観察を分け、既知結果と研究成果、今回の論理点検・計算・形式証明を混同しない。一次資料を確認し、Introductionで仮定と新規性の関係を説明し、未確認事項を推測しない。公表論文は現在有効な証明を完全に保持し、研究ノートは未公表の着想・障害を整理し、会話ログや更新履歴を蓄積しない。旧版や重複・再生成可能な中間物を残さず、現行一式だけで研究再開できるようにする。

GitHub管理を開始したため、このrepoの `main` を正本とし、区切りごとにユーザーの追加承諾なく通常コミットとpushを行ってよい。force pushやGitHub Actionsの追加・起動はしない。他の作業者の変更を保持し、15〜30分程度を目安に保存する。Libraryへの定常二重保存やZIP作成は不要で、push失敗時の緊急保存または明示指示時に利用する。既存Library資料は明示指示なく削除しない。PDFは原則Git管理せずソースと検証に必要な最小限の再現資産を保持する。保存前に参照、必要な組版・検算を可能な範囲で確認し、生成・証明検証・計算・組版・push・hub更新の状態を区別する。

研究の区切りでは対象repoの現行方針・ノート・本文・READMEを先に保存してから、最新のresearch-hubを確認し主要到達点、主張の確実性、未解決の核心、次の一手、依存、正本・実際の確認日をhubの該当項目へ通常コミットで更新する。詳細todoや証明をhubへ重複させない。hub更新ができなければ対象成果を保存し、未反映理由を報告する。ルートAGENTS.mdも同じ義務を規定する。
