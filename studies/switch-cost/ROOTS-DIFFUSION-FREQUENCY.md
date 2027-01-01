# 無理回転で押さえられる周波数と、残る周波数

[場所と角度を限った移動の誤差](ROOTS-DIFFUSION-LOCAL.md)の仮定と記号を使う。特に

$$
      N=\lceil s^{-5/47}\rceil,\quad p=N^{-4},\quad D=N^{-94/25},
      \quad B=N^{-9/4},\quad \epsilon=s(1+|\log s|),\qquad
                     V=N^{-329/50}.
$$

$V$ はここでは隣接中心間の移動の二乗誤差の上限の次数である。中心 0 の角度を葉の向きに揃える。

## 1　目的

$Z=r e^{i\theta},\ T=(t+iw)e^{2i\theta}$、$a=1-r,\ b=4r-t-3$ とする。固定の滑らかな関数 $0\le\chi(r)\le1$ を、$r\le 4/5$ でゼロ、$r\ge 9/10$ で 1 として

$$
        A=\chi a,\qquad b^\circ=\chi b,\qquad W=\chi w .
$$

ここでの $W$ は実一列であり、関連証明の写像とは別である。三列とも $(Z,T)$ の滑らかな関数で回転に不変である。符号を保つ切り詰めを

$$
                      [u]_T=\max(-T,\min(u,T))
$$

と書く。添字の $T$ は幅を示す正数である。以下、$\langle g\rangle_i=\int I_i g\,d\pi$ であり、添字なしは中心 0 とする。

$$
   \alpha=2\pi(\sqrt2-1),\qquad
       \delta_k=|1-e^{ik\alpha}|,\qquad
       \mathcal S=\{1\le k\le N:\delta_k<N^{-2/5}(k/N)^{1/2}\}.
$$

$1\le k\le N$ を $K\le k<2K$ の区間に分ける。$K$ は 2 のべき。各区間で $\mathcal S$ の要素があるとき

$$
         m_K=1+K^{3/2} N^{-9/10},\qquad T_K=N^{-109/100}K^{-2}.
$$

以下を証明する。定数は全ての候補に共通である。

$$
 \boxed{\displaystyle
   \langle[b^\circ]_B\rangle
       \le C p+C\sum_K\sum_{\substack{k\in\mathcal S\\K\le k<2K}}
                       |\langle[b^\circ]_{T_K} e^{ik\theta}\rangle| .} \qquad\text{(1)}
$$

一つの区間の残りの周波数の個数は $C m_K$ 以下であり、$K\ge c N^{3/5}$ が必要になる。この稿では色を変える辺を使い、残った和を同色の辺に渡す。

## 2　角度の周波数を運ぶ

$0\le\psi(r)\le1$ は滑らかで、$\chi\ne0$ の所で 1、$r\le 3/4$ でゼロとする。 $P_k=\psi(r)e^{ik\theta}$。固定の滑らかな係数と掛けて、微分一回当たり $O(1+|k|)$ の上限を使える。

一方向に四辺を一周すると角度が $\alpha$ だけ変わる。向きはこの符号になるように選ぶ。角度を揃えた各辺では、[関連証明](ROOTS-DIFFUSION-LOCAL.md)第 2 節により周辺と条件付き一次モーメントの誤差に

$$
                   C(\sqrt s\|g\|_2+\epsilon\|g\|_\infty)          \qquad\text{(2)}
$$

を使える。周辺は $c_i I_i\,d\pi$ と比較し、角度を揃えた一次モーメントでは $X_y-X_x$ を使う。ここで $X=(Z,T)$。$\int|X_y-X_x|^2dm_{ij}\le C V$ もある。

### 角度だけの分布

固定の滑らかな $\psi$ 又は $\psi^2$ について、$1\le |k|\le 2N$ で

$$
         \delta_k |\langle P_k\rangle_i|
                              \le C(|k|\sqrt s+k^2 V).            \qquad\text{(3)}
$$

実際、各辺の始点で一次まで展開し、(2) と二乗誤差を使う。各中心の積分には $c_i$ を掛けておき、一周分を足せば (3) になる。中心はどこから始めてもよい。

$\delta_k\ge c/|k|$ は二次無理数であることから直接従う。実際、$j$ を $k(\sqrt2-1)$ に最も近い整数とすれば、非ゼロ整数 $2k^2-(k+j)^2$ を二つの因子に分けて得る。従って絶対値 $2N$ 以下の異なる次数に対応する角度は $c/N$ 以上離れる。特に

$$
 \sum_{1\le k\le 2N}\delta_k^{-1}\le C N(1+\log N),\qquad
 \sum_{1\le k\le N,\ k\notin\mathcal S}\delta_k^{-2}
                                                    \le C N^{7/5}. \qquad\text{(4)}
$$

区間 $K\le k<2K$ の角度の間隔は $c/K$ 以上である。同区間の $\mathcal S$ の外で $\delta_k\ge z=N^{-2/5}\sqrt{K/N}$ なので、逆二乗の和は $C K/z=C N^{9/10}\sqrt K$ 以下。$z<1/K$ でも $CK^2$ の上限から分かる。区間について足して第二式を得る。同じ間隔の議論から $\mathcal S$ の個数は $C(1+Kz)$ 以下で、含まれるには $Kz\ge c$ が必要である。

(3)、(4) から $\psi^2$ の 0 以外の周波数 $2N$ までの絶対値の和は有界である。従って係数 $u_k$ を持つ任意の次数 $N$ 以下の三角多項式 $P=\sum u_k e^{ik\theta}$ について

$$
                        \langle\psi^2 |P|^2\rangle_i
                                       \le C\sum |u_k|^2 .         \qquad\text{(5)}
$$

実際、$|P|^2$ の各係数は $\sum|u_k|^2$ 以下である。

## 3　折れ目を含む関数を運ぶ

$g=g(X)$ は固定の滑らかな実関数で回転不変、$r\le4/5$ でゼロとする。$f=\phi(g)$ で $\phi(0)=0$、$\phi$ は傾きが有界な凸関数の固定個の和と差とする。各凸関数の傾きの絶対値の和を $v(g)$ 以下に取る。有界範囲しか使わないので近傍の外へは必要に応じて線形に延長する。折れ目では以下の不等式に使う劣勾配を一つ選べばよい。

任意の係数 $u_k,\ 1\le k\le N$、$U_1=\sum|u_k|$ について

$$
 \begin{split}
  \left|\sum_k u_k(1-e^{ik\alpha})\langle f e^{ik\theta}\rangle_i\right|
  \le C\{&
    \sqrt s\,\max_{j,\beta}\langle v(g)^2\psi^2 |P(\theta+\beta)|^2
                                                   \rangle_j^{1/2}\\
    &+U_1[ N\sqrt s\max_j\|I_j f\|_2+N\epsilon
                              +(N+N^2\|f\|_\infty)V]\}.           \qquad\text{(6)}
 \end{split}
$$

この不等式の $\|f\|_\infty$ は全中心での上限、$P$ は当該係数の多項式である。定数は傾きと固定関数の微分の上限に依存してよい。

### 証明

各辺で $\psi P$ に角度のずれを組み入れ、始点に揃えた関数を $Q(X)$ と書く。$fQ=fP$。周辺の置換の費用は (2) でよい。辺の差は

$$
          \delta(fQ)=f_x\delta Q+Q_x\delta f+\delta f\,\delta Q .
$$

第一項は $Q$ の微分に (2) を使い、二次以上は $C U_1 N^2\|f\|_\infty V$ 以下。第三項は Lipschitz 性から $C U_1 N V$ 以下である。$Q_x\delta f$ は $Q_x$ の実部と虚部を正負に分け、各凸関数ごとに扱う。正の重みの場合

$$
        \phi'(g_x)\delta g
             \le\delta\phi(g)\le\phi'(g_y)\delta g .
$$

終点で傾きを使う側では $Q_x$ の該当する正又は負の部分を $Q_y$ のそれに替える。差の費用は $C U_1 N V$ 以下。これで $\delta g$ を、選んだ側の微分と $\delta X$ の内積に替え、余りに $C U_1 V$、一次項には正又は逆方向の (2) を使える。負の重みでは不等号の向きが入れ替わる。両側の誤差は (6) に含まれる。一周して差を足せば (6) を得る。折れ目を丸める幅の逆数は使っていない。

### 小さい集合での角度の分布

$N^{-309/100}/C_0\le T\le C_0 N^{-3/2}$ とする。固定 $C_0$ は $T_K,B$ がこの範囲に入るように取る。次が成り立つ。

$$
       \left\langle\min\big((b^\circ)^2/T,T\big)|P|^2\right\rangle_i
                                          \le C D\sum |u_k|^2 .    \qquad\text{(7)}
$$

実際、$f=\min((b^\circ)^2/T,T)$ として $v\le C\min(|b^\circ|/T,1)$ とできる。これは $\phi$ の傾きの正負の変動を原点から両方向に積分してもよく、直接 $u^2/T$ を $|u|>T$ で線形に延長した凸関数から $2(|u|-T)_+$ を引いてもよい。各中心で $\langle f\rangle_i\le CD,\ \|I_i f\|_2\le C\sqrt{TD},\ \|I_i v\|_2\le C\sqrt{D/T}$。単独の周波数に (6) を $2N$ まで適用して (4) で足すと、0 以外の絶対値の和は

$$
       C N(1+\log N)\{\sqrt{sD/T}+N\sqrt{sTD}
                            +N\epsilon+(N+N^2T)V\}\le C' D .
$$

両端の $T$ を入れると最大の項も $O(N^{-4}(1+\log N))$ 以下である。これで (5) と同様に (7) を得る。

## 4　一方向の観測から平均を取り出す

次数 $N$ 以下の非負の三角多項式 $J_N$ を偶関数で、角度の一様確率に対して積分 1 とし、次の性質を持たせる。

$$
        0\le J_N(\theta)\le C N (1+N|\theta|)^{-24},
                          \qquad -\pi\le\theta\le\pi .
$$

例えば $m=\lfloor N/12\rfloor$ として $|\sum_{j=0}^{m-1}e^{ij\theta}|^{24}$ を正規化すればよい。幾何級数の式から分子は $C\min(m,|\theta|^{-1})^{24}$ 以下で、原点の長さ $c/m$ の区間で $c'm^{24}$ 以上になる。$0\le q\le 20$ で $(1-\cos\theta)^{q/2}J_N$ の各係数は $O(N^{-q})$ である。以下では偶数の $q$ のみ多項式として使い、奇数の絶対値は Cauchy–Schwarz で扱う。$J_N\sin2\theta$ は定数項がゼロで、各係数が $O(N^{-1})$。

(6) に $f=|A|,\ |b^\circ|,\ W,\ (|W|-L)_+$ を使う。ここで $L=N^{-3/2}$。全て $\|I_i f\|_2\le C\sqrt D$、傾きの上限も一様である。従って周波数を一つずつ運ぶだけで

$$
   \sum_{1\le |k|\le 2N}|\langle f e^{ik\theta}\rangle|
      \le C N(1+\log N)(\sqrt s+N\sqrt{sD}+N\epsilon+N^2 V)
      \le C' N^{-3}.                                              \qquad\text{(8)}
$$

特に $\langle |A|\rangle\le C N^{-3},\ \langle|b^\circ|\rangle\le CD,\ \langle (|W|-L)_+\rangle\le C D L^{-1/3}\le C N^{-3}$ なので、$J_N$ や $J_N (1-\cos\theta)$ を掛けたこれら三つの非負関数の積分はそれぞれ $O(N^{-3}),O(N^{-5})$。$W$ そのものは $\langle W J_N\sin2\theta\rangle=O(N^{-4})$ である。

中心 0 の二番目の葉の負の部分を二倍して $\chi$ を掛けたものを $e\ge0$ とする。関連証明 (1) と (5) により

$$
      \langle J_N e\rangle\le C(\sqrt{sN}+\epsilon N)\le C p .
$$

ここでは $e$ がゼロの外で $\psi=1$、$\sum|\widehat J_N(k)|^2\le C N$ を使った。角度を実際の向きのまま二番目の葉の式を展開すると、$h=1-\cos\theta$ に対して

$$
       b^\circ\le e+C\{(|A|+|b^\circ|)h+\psi h^2\}-W\sin2\theta .
$$

右辺の最後だけは符号がある。従って

$$
 [b^\circ]_B\le e+C\{(|A|+|b^\circ|)h+\psi h^2\}
               -W\sin2\theta+(|W\sin2\theta|-B)_+ .
$$

最後の誤差は

$$
                  (|W|-L)_+|\sin2\theta|+
                            C\psi B^{-7} L^8 h^4
$$

以下である。実際、$(x-B)_+\le x^8/B^7$ を使い、$W\ne0$ では $\psi=1$ である。$J_N$ を掛けて積分すれば、第一項は先ほどの二つの評価と Cauchy–Schwarz から $O(N^{-4})$、第二項は (3)、(4) から $O(B^{-7} L^8 N^{-8})=O(N^{-17/4})$。同じく $\langle\psi h^2 J_N\rangle=O(N^{-4})$。これで

$$
                          \langle [b^\circ]_B J_N\rangle\le Cp .   \qquad\text{(9)}
$$

## 5　残す周波数の選択

$J_N$ の定数項は 1、他の各係数の絶対値も 1 以下である。従って (9) から (1) を得るために、次の二つを示せばよい。負の周波数は共役なので正だけを使う。

### 回転の前後で十分変化する次数

$$
              \sum_{1\le k\le N,\ k\notin\mathcal S}
                 |\langle [b^\circ]_B e^{ik\theta}\rangle|\le Cp . \qquad\text{(10)}
$$

(6) で $\phi(u)=[u]_B=u-(u-B)_++(-u-B)_+$、$v\le3$ とする。各次数の係数に位相を付け、$1-e^{ik\alpha}$ で割って左辺を絶対値の和にする。$U_1\le C N(1+\log N)$、第一項のノルムは (5)、(4) により $C N^{7/10}$ 以下である。$\sqrt s\le C N^{-47/10}$ なので第一項は $O(p)$。第二項には $\|I_i f\|_2\le C\sqrt D$、$\|f\|_\infty\le B$ を使えば十分である。

### 残った次数では幅を狭める

一つの区間の $k\in\mathcal S$ について (6) に $\phi(u)=[u]_B-[u]_{T_K}$ を使う。二種類の折れ目の差なので、$v\le C1_{\{|u|\ge\min(B,T_K)\}}$。第二項には $B+T_K$ の上限が使える。今度は一つずつの次数で (6) を用い、逆数を掛けて全ての区間について足せば

$$
 \begin{split}
  &\sum_K\sum_{\substack{k\in\mathcal S\\K\le k<2K}}
               |\langle([b^\circ]_B-[b^\circ]_{T_K}) e^{ik\theta}\rangle|\\
  &\quad\le C N(1+\log N)
       \{\sqrt{sD N^{309/100}}+N\sqrt{sD}+N\epsilon+NV\}\le Cp .
 \end{split}
$$

実際、第一項の $N$ の指数は $1-4.7-1.88+1.545=-4.035$ である。以上で (1) を得た。

### より細かく調べる場合に残る問題

目標を $N=\lceil s^{-1/9}\rceil$ とし、$\delta_k<N^{-1/2}$ のみを残す選び方では、(10) の第一項に対する上限が $\sqrt s N^{3/4}$ となる。必要な $\sqrt s N^{1/2}$ より大きい。そこで本稿では $N=\lceil s^{-5/47}\rceil$ を使い、区間の大きさごとに残す個数と幅を選んだ。より大きい $N$ に進むには、同色の移動から処理できる周波数を増やすか、回転時の一次モーメントの誤差の角度依存性を強く抑える必要がある。
