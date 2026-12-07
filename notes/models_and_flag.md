# 他の次数6模型とFl(3)

2026-12-08 / v0.43。模型ごとの証明入力、再利用できる座標、概型上の注意をまとめる。

[ノート入口](research_notes.md) · [研究方針](../00_research_plan.md) · [論文の読む順](../papers/README.md) · [計算索引](../computations/README.md)

## 模型と依存の入口

曲面 S6 の Poisson 概型は A7（`prop:surface`）。Fl(3) の被約台は R、B、P−、P+、A の五成分、次元13、10、8、8、7で尽くされる（`thm:flag-complete`）。三重積の八成分は、下記の固定 commit における外部定理を入力とする。P²×P² の現状と次の入力は[ノート入口](research_notes.md)に分けた。

Fl(3)の尽性の外部入力はLPT2013 Theorem 1.1（半安定・Kfol=0の構造）、Lemma 2.5（閉形式の対数変形）、Theorem 1.2/3.2（安定の場合r(f)≤ρ−1）、Theorem 3.3（単連結Kähler上の多重ファイバー高々二つ）。各仮定は本文で検証した。Kuster2026 Theorem 5.7は先行する同じ三成分分類の主張として引用し、尽性の証明の入力にはしない。

## 制限写像の区別

四次元積からincidence因子への一般双ベクトル制限は9次元核を持つ（prop:kernel）。これはFをPoisson部分多様体にする接性条件もJacobi条件も課していない。従ってPoisson延長の9次元の曖昧さという意味ではない。

一方、固定滑らかな曲面SへのPoisson延長は、三重積では一意で7次元線型族をなす。Fl(3)では全双ベクトル延長が接触形式による一次元の余地を持つが、Poisson延長は集合として一意である。特殊なトーラス不変反標準切断の一次元部分上だけ延長ファイバーが二重点となる。証明と全式はthm:extension、thm:flagunique。固定Sに関する一意性を周囲の全Poisson分類と混同しない。

## Gaussian座標と支持分類の参照

F={yx=0}、H=O(1,1)、W=H0(H)≅sl3、dim W=8。
γ:∧²W→H0(Ω¹_F(2H))は同型、Jacobiは27独立二次式L(η²)=0。
L:∧⁴W→H0(2H)は全射でker Lは43次元。
チャートx=(1,a,b), y=(−b−ac,c,1)の基底は
`[b, ac, c, 1, -ab-a²c, a, -b²-abc, bc]`。
Gaussian階数はη:W*→Wの行列階数である。

階数4支持概型Y=Gr(4,W)∩P(ker L)はP²×P²に同型（thm:flag-support-four）。9個のトーラス固定点の接空間次元4と矩形族の微分階数4を厳密計算し、射影固定点存在・正則性・有限étale次数1で概型同型を証明する。固定点検査を高階数の非射影開集合に直接適用してはならない。

可換核K=(im η)^⊥の五型とrank6の結果はprop:flag-abelian-kernel。Cartan型と混合半単純Jordan型ではPf6∈Jacobi idealでrank6なし。二つの冪零根基は二次形式族P±、正則冪零中心化代数はaffine軌道Aを与える。完全分類により全rank6でKは可換と分かったので、この有限型検査を一般のKの可換性の根拠として逆用する必要はない。

## 五成分の幾何と尽性の核心

P±はq×pencilで、各被約成分がSegre P²×P⁵のアフィン錐、Gaussian階数は2 rank(q)、P+∩P−={0}。零因子を持つ全非零解はここに属する（thm:flag-divisorial）。

A=diag(1,0,−1), N=E01+E12、[A,N]=Nから得られるaffine型の整数Gaussian表示は
η_A=3e0∧e4+3e0∧e7+3e1∧e7+e2∧e6−e5∧e6。
これは2X_A∧X_Nに対応し、rank6、K=〈N,N²〉。Jacobi微分21・軌道微分7により7次元成分を確定する。N²≠0のため放物型の核と異なる（thm:flag-affine）。このaffine族自体はKuster2026にも記載される。

primitive葉層の半安定性は接触列のkernel O(2,−1)⊕O(−1,2)から従う。厳密半安定なら大域ベクトル場に接する。非正則場は二型の有限計算、正則場は有限零点とKoszul列から二次元Lie作用へ帰着する。閉有理形式は極因子総類(2,2)を保って対数形式へ変形し、R∪Bに属する（本文sec:flag-foliation-reduction）。

残る安定な有理第一積分ではr(f)≤1。完全な証明はsec:flag-rational-pencilsに置く。再開に必要な核心は次の二点。

- 各射影の垂直接束への制限は基底の非零三次式。零曲線と第一積分の基点像を除くと、(π,f)はB×(P¹\S)上の有限étale被覆になる。二つの基本群因子の像は可換で、rulingの連結性と一般葉の既約性から両方推移的、従って正則。一般ruling上の第一積分はガロア被覆で、各値の分岐指数は一様。
- 唯一の可約ファイバーmU+nVに重複度の差があれば、両射影を使ってU=(a,0), V=(0,b)を強制する。不変性から各因子が対応する三次式を割るのでa,b≤3。二つの他の純粋多重ファイバーがある場合、normal式2H=U+V−cD（c=1−1/p−1/q>0）はa,b>2を与え、a=b=3からm=nとなり矛盾する。

多重ファイバーの最大公約数条件と、部分的に重複するファイバーは区別する。r=0、r=1で他の多重ファイバー数k=0,1,2を全て扱うとD=Hだけが残る。有限群の分類・Hurwitz空間・平面三次曲線補集合の基本群の分類には依存しない。単にp,q,m,nの数値条件を調べる方法では例えば(p,q,m,n)=(2,3,2,3), U=(3,0), V=(0,4)が残るが、これは四次の不変垂直因子を要求するため排除される。数値候補はPoisson解の存在例ではない。

## 全概型の非被約性と次の代数計算

Jacobi idealをIとする。固定した基底・体積・跡双対でP=Pf8、b=交換子写像、C=η³/3!の体積双対の交換子を定義する（thm:flag-cubic-reduction）。

- 15P+tr(bC)∈I。有理数係数行列1397×600の階数579、264個の非零二次乗数を再構成して全係数を照合する。
- Pを追加すると階数580。Pは重み零の四次式なので、これはP∉Iの厳密証明。
- 幾何的完全分類からC∈sqrt(I)、P∈sqrt(I)。従ってPの剰余類は非零冪零元で、Poisson概型全体は非被約。一般点の滑らかさと矛盾しない。

Pの冪零指数、冪零部分の台、全埋め込まれた成分、sqrt(I)の生成系は未計算。Cの定義とPfaffian恒等式は `check_cubic_obstruction.py` から再生成できる。巨大な展開出力やキャッシュは不要。幾何的根基所属と、明示的なC_i^n∈Iの計算証明書とは区別する。

零因子分類の補助計算にも概型上の注意がある。Ω¹(2,1)のFrobenius式はx^t adj(B)x。sym(adj B)=0とrank B≤1は閉点では同値だが、六式のidealはrank≤1の被約idealとは同じでない。B=diag(1,0,0)における接空間は前者が6、後者が5。零点集合の分類をideal等式へ強めない。

## 三重積の八成分分類の独立監査の範囲

外部入力の固定版は [nc-birat-3folds commit 6887c8af698515785ae5da06bbb70f0abe75879b](https://github.com/uedakazushi/nc-birat-3folds/tree/6887c8af698515785ae5da06bbb70f0abe75879b)。同外部repoの `monograph/classification_cube.tex` にあるラベル `cube:th:classification` と `cube:prop:res`、冒頭から「成分の極大性と一般点での被約性」までを独立に点検した。これらは本repoのTeXラベルではない。Gaussian像のpencil判定、symplectic selfadjoint operator、判別式不一致からrank≤2への還元、rank2排除、rank1の非共鳴/共鳴と零辺の場合分けを追跡し、具体的gapは見つからなかった。GIT商・del Pezzo制限・量子化の後続部分は監査対象外。形式証明・新規性確定とは異なる。

| 型 | QQ Jacobi rank | 接空間次元 | 軌道次元 | 印刷Jacobi minor mod101 | 印刷orbit minor mod101 |
|---|---:|---:|---:|---:|---:|
| pencil R |14|13|9|96|52|
| single edge S23 |18|9|6|57|82|
| toric T |18|9|6|74|92|
| logarithmic L2 |17|10|7|52|75|

元の `computations/check_jacobi.py` をQQで再実行し、上の八小行列式を独立な実装で照合した。他の四成分は因子置換で得られる。再現は外部repoを上記commitに読取専用checkoutし、`python /path/to/nc-birat-3folds/computations/check_jacobi.py`、続いて `python computations/check_cube_certificates.py /path/to/nc-birat-3folds`。後者は入力HEADの一致を確認し、入力を変更しない。外部原稿の全文を本repoへ重複移管していない。
