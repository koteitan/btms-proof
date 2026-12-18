# バシク三角行列システム (BTMS) の数式的定義

[BashicuHyudora「BMSの拡張と三角行列」](https://googology.fandom.com/ja/wiki/%E3%83%A6%E3%83%BC%E3%82%B6%E3%83%BC%E3%83%96%E3%83%AD%E3%82%B0:BashicuHyudora/BMS%E3%81%AE%E6%8B%A1%E5%BC%B5%E3%81%A8%E4%B8%89%E8%A7%92%E8%A1%8C%E5%88%97?oldid=68127) のバシク三角行列数 (Bashicu triangular matrix number) の定義（2024/11/27 版、oldid=68127）を、数式だけで書いたものです。
書式は [Koteitan「バシク行列の数式的定義」](https://googology.fandom.com/ja/wiki/%E3%83%A6%E3%83%BC%E3%82%B6%E3%83%BC%E3%83%96%E3%83%AD%E3%82%B0:Koteitan/%E3%83%90%E3%82%B7%E3%82%AF%E8%A1%8C%E5%88%97%E3%81%AE%E6%95%B0%E5%BC%8F%E7%9A%84%E5%AE%9A%E7%BE%A9) の BM4 の式に合わせています。
2025/05/28 の最新版 (oldid=70316) でも、この定義のコードは変わっていません。

## バシク三角行列数(Bashicu Triangular matrix number)

$$
\begin{aligned}
\text{巨大数:}~K &= \mathrm{Btm}^{100}(99)\\
\text{巨大関数:}~\mathrm{Btm}(n) &= \mathrm{expand}(\boldsymbol{T}^{(n)}[n])\\
\text{初期行列:}~\boldsymbol{T}^{(n)} &= \boldsymbol{T}_0\boldsymbol{T}_1\cdots\boldsymbol{T}_{n-1}\\
\text{初期行列の列:}~\boldsymbol{T}_x &= (x,x-1,\cdots,1)\\
\text{発展ルール:}~\mathrm{expand}([n]) &= n\\
\mathrm{expand}(\boldsymbol{S}[n]) &= \begin{cases}
\mathrm{expand}(\boldsymbol{S}_0\cdots\boldsymbol{S}_{X-2}[f(n)]) & (\text{if}~\forall y~S_{(X-1)y}=0)\\
\mathrm{expand}(\boldsymbol{G}\boldsymbol{B}^{(0)}\boldsymbol{B}^{(1)}\boldsymbol{B}^{(2)}\cdots\boldsymbol{B}^{(f(n))}[f(n)]) & (\text{otherwise})
\end{cases}\\
\text{活性化関数:}~f(n) &= n^n\\
\text{行列:}~\boldsymbol{S} &= \boldsymbol{S}_0\boldsymbol{S}_1\cdots\boldsymbol{S}_{X-1}\\
\text{列:}~\boldsymbol{S}_x &= (S_{x0},S_{x1},S_{x2},\cdots)\\
\text{良い部分:}~\boldsymbol{G} &= \boldsymbol{S}_0\boldsymbol{S}_1\cdots\boldsymbol{S}_{r-1}\\
\text{悪い部分:}~\boldsymbol{B}^{(a)} &= \boldsymbol{B}_0^{(a)}\boldsymbol{B}_1^{(a)}\cdots\boldsymbol{B}_{X-2-r}^{(a)}\\
\text{悪い部分の列:}~\boldsymbol{B}_x^{(a)} &= (B_{x0}^{(a)},B_{x1}^{(a)},B_{x2}^{(a)},\cdots)\\
\text{悪い部分の要素:}~B_{xy}^{(a)} &= S_{(r+x)y}+a\Delta_y A_{xy}\\
\text{上昇量:}~\Delta_y &= \begin{cases}
S_{(X-1)y}-S_{ry} & (\text{if}~y<t)\\
0 & (\text{if}~y\geq t)
\end{cases}\\
\text{上昇行列:}~A_{xy} &= \begin{cases}
1 & (\text{if}~\kappa_y(r+x)\leq q)\\
0 & (\text{otherwise})
\end{cases}\\
\text{非零最下行:}~t &= \max\{y\mid S_{(X-1)y}>0\}\\
\text{bad root:}~r &= c_k\\
\text{bad root の番号:}~k &= \begin{cases}
1 & (\text{if}~S_{(X-1)t}>1)\\
\max\{j\leq m\mid M_2\land M_3\land\cdots\land M_j\} & (\text{if}~S_{(X-1)t}=1)
\end{cases}\\
\text{調べた候補の数:}~q &= \begin{cases}
1 & (\text{if}~S_{(X-1)t}>1)\\
\min\{k+1,m\} & (\text{if}~S_{(X-1)t}=1)
\end{cases}\\
\text{一致条件:}~M_j &\iff \forall x\leq X-1-c_1~\forall y\leq t~\left(S_{(c_j+x)y}=S_{(c_1+x)y}-\delta_{xy}^{(j)}\right)\\
\text{ずらし量:}~\delta_{xy}^{(j)} &= \begin{cases}
S_{c_l y}-S_{c_j y} & (\text{if}~y<t\land l=\kappa_y(c_1+x)\leq j)\\
0 & (\text{otherwise})
\end{cases}\\
\text{候補番号:}~\kappa_y(x) &= \min\{l\mid \exists d\geq 0~(c_l=(P_y)^d(x))\}\quad(\min\emptyset=\infty)\\
\text{bad root の候補:}~\{c_1,c_2,\cdots,c_m\} &= \begin{cases}
\{p\mid S_{pt}<S_{(X-1)t}\land\exists d>0~(p=(P_{t-1})^d(X-1))\} & (\text{if}~t>0)\\
\{p\mid S_{p0}<S_{(X-1)0}\land p<X-1\} & (\text{if}~t=0)
\end{cases}\quad(c_1>c_2>\cdots>c_m)\\
S_{xy}~\text{の親:}~P_y(x) &= \begin{cases}
\max\{p\mid S_{py}<S_{xy}\land\exists d>0~(p=(P_{y-1})^d(x))\} & (\text{if}~y>0)\\
\max\{p\mid S_{py}<S_{xy}\land p<x\} & (\text{if}~y=0)
\end{cases}
\end{aligned}
$$

## バシク三角行列システム(BTMS)

$$
\begin{aligned}
\text{発展ルール:}~\mathrm{expand}(\varnothing,n) &= n\\
\mathrm{expand}(\boldsymbol{S},n) &= \begin{cases}
\mathrm{expand}(\boldsymbol{S}_0\cdots\boldsymbol{S}_{X-2},f(n)) & (\text{if}~\forall y~S_{(X-1)y}=0)\\
\mathrm{expand}(\boldsymbol{G}\boldsymbol{B}^{(0)}\boldsymbol{B}^{(1)}\boldsymbol{B}^{(2)}\cdots\boldsymbol{B}^{(f(n))},f(n)) & (\text{otherwise})
\end{cases}\\
\text{活性化関数:}~f &: \mathbb{N}\to\mathbb{N}~(\text{任意の関数})\\
\text{行列:}~\boldsymbol{S} &= \boldsymbol{S}_0\boldsymbol{S}_1\cdots\boldsymbol{S}_{X-1}\\
\text{列:}~\boldsymbol{S}_x &= (S_{x0},S_{x1},S_{x2},\cdots)\\
\text{良い部分:}~\boldsymbol{G} &= \boldsymbol{S}_0\boldsymbol{S}_1\cdots\boldsymbol{S}_{r-1}\\
\text{悪い部分:}~\boldsymbol{B}^{(a)} &= \boldsymbol{B}_0^{(a)}\boldsymbol{B}_1^{(a)}\cdots\boldsymbol{B}_{X-2-r}^{(a)}\\
\text{悪い部分の列:}~\boldsymbol{B}_x^{(a)} &= (B_{x0}^{(a)},B_{x1}^{(a)},B_{x2}^{(a)},\cdots)\\
\text{悪い部分の要素:}~B_{xy}^{(a)} &= S_{(r+x)y}+a\Delta_y A_{xy}\\
\text{上昇量:}~\Delta_y &= \begin{cases}
S_{(X-1)y}-S_{ry} & (\text{if}~y<t)\\
0 & (\text{if}~y\geq t)
\end{cases}\\
\text{上昇行列:}~A_{xy} &= \begin{cases}
1 & (\text{if}~\kappa_y(r+x)\leq q)\\
0 & (\text{otherwise})
\end{cases}\\
\text{非零最下行:}~t &= \max\{y\mid S_{(X-1)y}>0\}\\
\text{bad root:}~r &= c_k\\
\text{bad root の番号:}~k &= \begin{cases}
1 & (\text{if}~S_{(X-1)t}>1)\\
\max\{j\leq m\mid M_2\land M_3\land\cdots\land M_j\} & (\text{if}~S_{(X-1)t}=1)
\end{cases}\\
\text{調べた候補の数:}~q &= \begin{cases}
1 & (\text{if}~S_{(X-1)t}>1)\\
\min\{k+1,m\} & (\text{if}~S_{(X-1)t}=1)
\end{cases}\\
\text{一致条件:}~M_j &\iff \forall x\leq X-1-c_1~\forall y\leq t~\left(S_{(c_j+x)y}=S_{(c_1+x)y}-\delta_{xy}^{(j)}\right)\\
\text{ずらし量:}~\delta_{xy}^{(j)} &= \begin{cases}
S_{c_l y}-S_{c_j y} & (\text{if}~y<t\land l=\kappa_y(c_1+x)\leq j)\\
0 & (\text{otherwise})
\end{cases}\\
\text{候補番号:}~\kappa_y(x) &= \min\{l\mid \exists d\geq 0~(c_l=(P_y)^d(x))\}\quad(\min\emptyset=\infty)\\
\text{bad root の候補:}~\{c_1,c_2,\cdots,c_m\} &= \begin{cases}
\{p\mid S_{pt}<S_{(X-1)t}\land\exists d>0~(p=(P_{t-1})^d(X-1))\} & (\text{if}~t>0)\\
\{p\mid S_{p0}<S_{(X-1)0}\land p<X-1\} & (\text{if}~t=0)
\end{cases}\quad(c_1>c_2>\cdots>c_m)\\
S_{xy}~\text{の親:}~P_y(x) &= \begin{cases}
\max\{p\mid S_{py}<S_{xy}\land\exists d>0~(p=(P_{y-1})^d(x))\} & (\text{if}~y>0)\\
\max\{p\mid S_{py}<S_{xy}\land p<x\} & (\text{if}~y=0)
\end{cases}
\end{aligned}
$$

ここで $\varnothing$ は列が 0 個の行列です。
前章の $\mathrm{expand}(\boldsymbol{S}[n])$ は、この章の $\mathrm{expand}(\boldsymbol{S},n)$ で $f(n)=n^n$ としたものです。

## 補足

### 記法

- 添字は BM4 の式と同じく 0 から数えます。$x$ が列の番号、$y$ が行の番号です。
- 列 $\boldsymbol{S}_x$ は、有限個を除いて 0 の無限列です。書くときは末尾の 0 を省きます。零列は $(0)$ と書きます。
- 初期行列は $\boldsymbol{T}^{(4)}=(0)(1)(2,1)(3,2,1)$ のように、列が 1 つ右へ進むごとに長さが 1 増える三角形です。
- $\boldsymbol{B}^{(a)}$ の $a$ は悪い部分の何番目のコピーかを表し、$(P_y)^d$ の $d$ は親を何回たどるかを表します。

### 前提

この定義は、次の 2 条件を満たす行列を対象にしています。

1. 列 0 は零列：$\forall y~S_{0y}=0$
2. 各列の正の成分は先頭に詰まっている：$S_{xy}>0 \Rightarrow S_{x(y-1)}>0~(y>0)$

初期行列 $\boldsymbol{T}^{(n)}$ はこの 2 条件を満たし、展開でもこの 2 条件は保たれます。
展開で 0 から正に変わる成分は、候補 $c_l$ 自身の行 $y<t$ の成分だけです。そこにはすべての行 $y<t$ で $\Delta_y>0$ が足されるので、条件 2 は崩れません。
この前提のもとで、次のことが成り立ちます。

- コードでは $t$ を $\min\{y\mid S_{(X-1)y}>0\land S_{(X-1)(y+1)}=0\}$ として求めていますが、これは上の $\max\{y\mid S_{(X-1)y}>0\}$ と一致します。
- コードで $\Delta_y$ を計算する条件 $S_{(X-1)(y+1)}>0$ は、$y<t$ と一致します。
- $P_t(X-1)$ は必ず存在し、これが $c_1$ です。したがって $m\geq 1$ です。（コードでは候補が 1 つも無いと最終列を消すだけになりますが、この前提のもとではそれは起きません。）

### BM4 との違い

1. バシク三角行列数の活性化関数は $f(n)=n^n$ です（BM4 の巨大数では $n^2$）。
2. $S_{(X-1)t}>1$ のときは $k=q=1$ です。このとき $r=c_1=P_t(X-1)$ であり、$A_{xy}=1 \iff \exists d\geq 0~(r=(P_y)^d(r+x))$ となるので、展開は BM4 と同じです。
3. $S_{(X-1)t}=1$ のときは、bad root の候補 $c_2, c_3, \cdots$ を左へ順に調べ、一致条件 $M_j$ が成り立つ間は bad root を $c_j$ まで左へ移します。
   $M_j$ は、「$c_j$ から始まる長さ $X-c_1$ の区間が、区間 $[c_1, X-1]$ の各成分を $\delta^{(j)}_{xy}$ だけ下げたものに一致する」という条件です。
   $\delta^{(j)}_{xy}$ は、成分 $S_{(c_1+x)y}$ が行 $y$ でどの候補 $c_l$ の子孫かによって決まり、その候補と $c_j$ との値の差です。
4. 上昇行列 $A_{xy}$ は、「$r$ の子孫か」ではなく、「調べた候補 $c_1,\cdots,c_q$ のどれかの子孫か」で決まります。
   $M_{k+1}$ が不成立で止まったとき ($q=k+1$) は、採用されなかった候補 $c_{k+1}$ の子孫も上昇します。
   $q$ を $k$ に替えると展開結果が変わる標準形があります。列 7 個以下の標準形 4952 個のうち 35 個で、$[1]$ の結果が変わりました。最小の例は次のとおりです。
   - $(0)(1)(2,1)(3,2,1)(4,1)(3,2,1)[1]$ は、$q$ 版で $(0)(1)(2,1)(3,2,1)(4,1)(3,2)(4,3,1)(5,2)$、$k$ 版と BM4 で $(0)(1)(2,1)(3,2,1)(4,1)(3,2)(4,3,1)(5,1)$ になります。
   - ここでは $k=1$, $q=2$, $(c_1,c_2)=(2,1)$ です。列 4 の行 1 は $c_2$ の子孫なので、$q$ 版では上昇します。
   - 以前この節に「初期行列から到達できる 13322 個では変わらなかった」と書いていましたが、その 13322 個にはこの例が含まれていませんでした。

   前提を満たすランダムな行列でも変わる例があり、たとえば $(0)(1,3)(4,2,1)(3,4,1)[1]$ は $q$ 版で $(0)(1,3)(4,2,1)(3,4)(6,3,1)[1]$、$k$ 版で $(0)(1,3)(4,2,1)(3,4)(6,2,1)[1]$ になります。

### 例

$n=1$ とします（$f(1)=1$ なので、悪い部分は $\boldsymbol{B}^{(0)}\boldsymbol{B}^{(1)}$ の 2 個です）。

1. $(0)(1)(2,1)(3,2,1)(4,3)(4,3)[1]$
   - $t=1$, $S_{(X-1)t}=3>1$ なので $k=q=1$、$r=c_1=P_1(5)=3$ です。
   - $\Delta_0=4-3=1$, $\boldsymbol{B}^{(0)}=(3,2,1)(4,3)$ で、行 0 の 2 成分がともに上昇します。
   - 展開結果は $(0)(1)(2,1)(3,2,1)(4,3)(4,2,1)(5,3)[1]$ です。
2. $(0)(1)(2,1)(3)(4,1)[1]$
   - $t=1$, $S_{(X-1)t}=1$ で、候補は $(c_1,c_2,c_3)=(3,1,0)$ です。
   - $M_2$：$(1)(2,1)$ は $(3)(4,1)$ の行 0 を $S_{c_1 0}-S_{c_2 0}=2$ 下げたものに一致します。成立です。
   - $M_3$：$S_{11}=0\neq 1=S_{41}$ なので不成立です。
   - よって $k=2$, $r=c_2=1$, $q=3$, $\Delta_0=4-1=3$ です。
   - 展開結果は $(0)(1)(2,1)(3)(4)(5,1)(6)[1]$ です。
   - BM4 の規則（$r=c_1=3$）なら $(0)(1)(2,1)(3)(4)[1]$ になります。

### コードとの対応

| コード | この定義 |
|---|---|
| `B[D2,D3]` | $S_{(D_2-1)(D_3-1)}$ |
| `A` | $n$（`A=pow(A,A)` の後は $f(n)$） |
| `D4` | $X$（最終列の番号を 1 から数えたもの） |
| `D5` | $t+1$ |
| `D6` | $X-1-p$（$p$ は調べている列） |
| `D8` | $X-1-c_1$ |
| `D9`, `C2[l]` | 見つけた候補の数、$X-1-c_l$ |
| `B2[x,y]` | $\kappa_{y-1}(x-1)$（印のある成分のみ） |
| `D18` | $\delta^{(j)}_{xy}$ |
| `D20` | $X-1-r$ |
| `C[y]` | $\Delta_{y-1}$ |

### 検証

ブログのコードを手順どおり Python に書き写したものと、この定義を別に実装したものとで、1 ステップの展開結果を比べました。次のすべてで一致しました。

- 初期行列から展開を繰り返して到達した 13322 個の (行列, ブラケット)
- 上の前提を満たすランダムな行列 30000 個
- ブログに載っている展開例 6 組

標準形とは、ある初期行列 $\boldsymbol{T}^{(i)}$（$i \in \mathbb{N}$）から展開 $\boldsymbol{S} \mapsto \boldsymbol{S}[n]$ を有限回適用して得られる行列です。ブラケット $n \in \mathbb{N}$ は各ステップで自由に選べます。[test_btms.py](test_btms.py) で、乱数を使わずに次の 2 点を確かめました。行列の大小は 1 行表記の辞書式順序で比べます。

- 単調減少：$\boldsymbol{S}[n] < \boldsymbol{S}$。次の 2 つの集合で違反はありませんでした。
  - 標準形 730 個と $n = 0, \dots, 4$ の組 3650 組。
  - 前提を満たす小さい行列（非標準を含む）と $n = 0, \dots, 4$ の組 37220 組。
- 閉包性：$\boldsymbol{S}$ が標準形なら、$\boldsymbol{S}[n]$ を標準形判定器 [btms.py](btms.py) に入力すると受理され、判定器が返す導出列を再生すると $\boldsymbol{S}[n]$ に到達する。上の 3650 組（$\boldsymbol{S}[n]$ は最大 30 列）で違反はありませんでした。定義から標準形は展開で閉じているので、これは判定器が定義と矛盾しないことの確認です。

分岐の網羅は次のとおりです。

- 単調減少を確かめた入力（非標準を含む）は、この定義の全分岐とコードの全分岐（各 if の真偽とループ）を通りました。
- 閉包性を確かめた入力（標準形）は、次の 1 つを除く全分岐を通りました。
  - 一致条件 $M_j$ のセルで $y<t$ かつ $j < \kappa_y(c_1+x) < \infty$ となる場合。
  - この場合は、次のどちらの標準形でも現れませんでした。
    - 初期行列 $\boldsymbol{T}^{(0)}, \dots, \boldsymbol{T}^{(9)}$ からブラケット $0, \dots, 3$ で到達でき、途中も 12 列以下の標準形 615973 個（すべて）。
    - 初期行列 $\boldsymbol{T}^{(0)}, \dots, \boldsymbol{T}^{(10)}$ からブラケット $0, \dots, 3$ で到達でき、途中も 14 列以下の標準形のうち、深さ優先探索で調べた 7892699 個。
  - 標準形で起こりえないことはまだ証明していません。$y=0$ では起こりません。$t \ge 1$ なので $c_1 = (P_0)^d(X-1)$（$d>0$）です。よって $c_1 < z \le X-1$ の各 $z$ で $S_{z0} > S_{c_1 0}$ が成り立ち、$z$ から $P_0$ をたどると必ず $c_1$ に着く（$\kappa_0(z)=1$）からです。
