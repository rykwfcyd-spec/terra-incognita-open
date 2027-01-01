# 短い経路の構成

## 2　経路と振幅

[関連証明第 1 節](ROOTS-DIFFUSION-ARCS.md)の $U,V,A,D,\Delta$ を使う。これは補助点の間で既に与えた角度を伴う移動と、各補助点内でなお必要な角度だけの減衰を表す。必要なのは同稿 (2) で $F=p$ とした三条件

$$
     c\le A_i,D_i\le C,\qquad \Delta_i=4A_i-D_i\ge c p,\qquad
                            \sum_j c_{ij}/\mu_i\le C/p .           \qquad\text{(1)}
$$

$c_{ij}$ は対称な重み、$\mu_i$ は未正規化の質量である。

小さい固定数 $\eta>0,\ \rho>0$ と、さらに十分小さい固定数 $b_*>0$ を取る。選び方は第 3 節で指定する。大きい整数 $n$ について

$$
 b_0=0,\qquad b_i=b_*(1+\rho)^{i-n}\quad(1\le i\le n),\qquad p=b_1 .
$$

点 $0,\ldots,n$ を順に、それぞれ角度が正負に進む二本の経路で結ぶ。最後の点 $n$ にはさらに $R$ を結ぶ。$h=2\pi/m\asymp\sqrt p$ とし、例えば $m=\lceil 2\pi/\sqrt p\rceil$ とする。角度の格子 $M$ は十分大きな $m$ の倍数を後で取る。

### 一つの区間

区間 $i$ は $i$ と $i+1$ を結ぶ。添字を省略して

$$
 \begin{gathered}
 b=b_{i+1},\quad d=(b-b_i)/b,\qquad
 \gamma=\begin{cases}5&i=0,\\ \eta&i\ge1,\end{cases}\\
 N=\lceil b^{1/8}/h\rceil,\qquad H=1/N,\qquad \lambda=N h,\quad
              \lambda\asymp b^{1/8},\qquad H\le C b^{3/8}.
 \end{gathered}
$$

一つの経路は $N$ 辺で、順方向に毎回 $h$ だけ角度を進める。もう一つでは $-h$ だけ進め、係数を複素共役にする。経路は両端の点だけを共有する。途中の $k$ 番目の点で $x=kH$ と書き、

$$
   \chi(x)=x(1-x)^2,\qquad
   a_k=b(1-d+dx)+\gamma\,\frac b{\lambda^2}\chi(x),\qquad
               l_k=1+a_k,\qquad X_k=1/l_k,\quad Y_k=f_k/l_k .      \qquad\text{(2)}
$$

$a_k$ は一次の振幅を指定する数であり、場所に掛かる時計とは別である。端点では $a_0=b_i,\ a_N=b$ となる。区間の内側では $\chi$ が左右非対称であることが重要である。

### 二次の係数

$f_0=1-2b_i,\ f_N=1-2b$ として、途中では次の線形方程式で $f_k$ を定める。

$$
 e^{2ih} f_{k+1}+e^{-2ih}f_{k-1}
       =\left(8\cos h-3\frac{l_{k+1}+l_{k-1}}{l_k}-h^4\right)f_k .
                                                                    \qquad\text{(3)}
$$

各辺の重みは $K_i l_k l_{k+1}$ とする。$K_i$ は第 5 節で選ぶ。方程式の解の存在、非消失、端点での振る舞いを先に証明する。

## 3　線形方程式の一様な評価

$$
                       f_k=1-3a_k+b q_k+i\,\frac b\lambda v_k
$$

と置く。$q_0=1-d,\ q_N=1,\ v_0=v_N=0$ である。次の実関数を考える。上線は $[0,1]$ での積分を表す。

$$
 \begin{split}
    v_*'&=12\gamma(\chi-\bar\chi),& v_*(0)&=0,\\
    q_*'&=d+4(v_*-\bar v_*),& q_*(0)&=1-d .
 \end{split}                                                       \qquad\text{(4)}
$$

反対側の端点でも所定の値である。区間に依存しない定数で

$$
    \|q-q_*\|_{1,H}+\|v-v_*\|_{1,H}\le C b^{1/4}.                  \qquad\text{(5)}
$$

ここで連続関数は格子に制限し、ノルムは値の最大絶対値と、隣の値の差を $H$ で割ったものの最大絶対値の和とする。解は一意である。

### 証明

$D_1 u=(u_{k+1}-u_{k-1})/(2H)$、$D_2 u=(u_{k+1}-2u_k+u_{k-1})/H^2$ とする。$C_h=\cos2h,\ S_h=\sin2h$ と書くと (3) は

$$
 C_h D_2 f+\frac{2i S_h}{H}D_1 f+
             3\frac{D_2 a}{1+a} f+\omega f=0,\qquad
       \omega=\frac{4(1-\cos h)^2+h^4}{H^2}=O(h^2\lambda^2).
$$

従って実部と虚部はそれぞれ

$$
 \begin{split}
 0={}&C_h D_2 q-\frac{2S_h}{H\lambda}D_1 v
       +\frac{3D_2 a}{b}\left(\frac{1-3a+bq}{1+a}-C_h\right)
                             +\frac{\omega}{b}(1-3a+bq),\\
 0={}&C_h D_2 v+\frac{2\lambda S_h}{H}(D_1 q-3D_1 a/b)
                             +3\frac{D_2 a}{1+a}v+\omega v .
 \end{split}                                                       \qquad\text{(6)}
$$

$a,D_1 a,D_2 a=O(b/\lambda^2)$、$D_1 a/b=d+\gamma D_1\chi/\lambda^2$。$h^2\le C b$ を使うと

$$
 \begin{split}
 \|D_2 q-4D_1 v\|_\infty+\|D_2 v-12\gamma D_1\chi\|_\infty
     &\le C(\lambda^2+b/\lambda^4)
                         (1+\|q\|_{1,H}+\|v\|_{1,H})\\
     &\le C' b^{1/4}(1+\|q\|_{1,H}+\|v\|_{1,H}) .
 \end{split}
$$

二解の差に対しては定数項が消える。両端ゼロの列では $\|u\|_{1,H}\le C\|D_2u\|_\infty$。実際、一階差商の平均はゼロで、その変動は二階差商の最大絶対値以下である。従って左辺の二つの作用素を、まず $v$、次に $q$ の順で解けば、両端ゼロでの逆作用素は一様有界である。十分小さい $b_*$ により差の評価を吸収すれば、同次問題の核はゼロ。有限次元の正方系なので解がある。(4) の格子への制限の差分誤差は $O(H)$ 以下だから、同じ吸収で (5) を得る。

特に $|f_k-1|\le C b/\lambda^2$ でありゼロにはならない。さらに

$$
 \bar v_*=12\gamma\int_0^1(1/2-x)\chi(x)\,dx=\gamma/10,\qquad
 q_*'(0)=q_*'(1)=d-2\gamma/5 .
$$

$i\ge1$ で $3/4\le q_*\le5/4$ となるよう $\eta$ を小さく、次に $d=\rho/(1+\rho)<\eta/5$ となるよう $\rho$ を小さく固定する。最初は $d=1,\gamma=5$。どちらの場合も

$$
            c_i^0=2\gamma/5-d\ge c>0,\qquad
  \frac{q_1-q_0}{H},\ \frac{q_N-q_{N-1}}{H}
                         =-c_i^0+O(b^{1/4}) .                     \qquad\text{(7)}
$$

最初の区間以外で $1/2\le q_k\le3/2$ である。両端の導関数の主項が同じで負になるのが、短い経路にした後も関連証明の符号を保てる理由である。

## 4　途中の点と端点での厳密な計算

途中での $U,V$ は

$$
   U_k=K_i l_k^2\{2(\cos h-1)-H^2 D_2a_k/l_k\},\qquad
   4U_k-V_k=K_i l_k^2 h^4 .
$$

これは $X_k,Y_k$ の式と (3) から直接従う。どちらも実数である。$H^2 D_2 a=O(h^2 b/\lambda^4)=O(h^2 b^{1/2})$ なので

$$
               \mu_k=4 K_i l_k^2 h^2
$$

とすれば (1) が成立する。実際 $A_k=3/4+O(b^{1/2}+h^2),\ \Delta_k=h^2/4$、辺の率は $O(h^{-2})$ である。

端点では二本を合算して虚部を消す。区間 $i$ からの寄与だけを $U^{(i)},V^{(i)}$ とすると

$$
 \begin{split}
 (4U^{(i)}-V^{(i)})_{\rm 左}&= 2K_i b H ( c_i^0+O(b^{1/4})),\\
 (4U^{(i)}-V^{(i)})_{\rm 右}&= 2K_i b H (-c_i^0+O(b^{1/4})),\\
            |U^{(i)}|&\le C K_i(h^2+H b/\lambda^2).
 \end{split}                                                       \qquad\text{(8)}
$$

左端で第一式の左辺を $2K_i l_0^2$ で割った値は

$$
 \begin{split}
  &4\cos h-3-\cos2h
    +3(a_1-a_0)(\cos2h/f_0-1/l_0)\\
  &\hspace{35mm} -b\cos2h\,(q_1-q_0)/f_0
                    +b\sin2h\,v_1/(\lambda f_0).
 \end{split}
$$

第一項の組は $-2(1-\cos h)^2$、第二項は $O(H b(b+h^2)/\lambda^2)$、最後は $O(b H^2)$。それぞれ $bH$ で割っても $O(b^{1/4})$ 以下である。ここで (5) から $|v_1|\le C H$ を使った。残る項に (7) を使えば第一式になる。右端では隣への $q$ の差が逆符号であり、他の誤差の評価は同じである。最後の式は $U^{(i)}=2K_i l_0^2(\cos h-l_1/l_0)$ 又は右端での同じ式から得られる。

## 5　接続と質量の選択

各区間の $\lambda,H,b$ に必要なら添字 $i$ を付ける。$b$ は常に右の点の $b_{i+1}$ である。

$$
 \begin{gathered}
       L_0=1,\qquad L_i=L_{i-1}(1+C_* b_{i+1}^{1/4})\quad(1\le i<n),\\
 K_i=\frac{p L_i}{2 c_i^0 b H},\qquad
          m_i=K_i h^2/H\asymp p\lambda^2/b\asymp p b^{-3/4}.
 \end{gathered}                                                     \qquad\text{(9)}
$$

$C_*$ は (8) の誤差の係数と $\min c_i^0$ から十分大きく固定する。その後で $b_*$ を十分小さく固定する。$\sum_{i<n} b_{i+1}^{1/4}$ は等比級数で一様有界なので $1\le L_i\le C$。必要なら $b_*$ を小さくして $C=2$ としてもよい。$m_i$ は二本の経路の途中の質量の合計と同じ次数である。

点 0 の質量は 1、それ以外の共通の端点 $1\le i<n$ では $\mu_i=m_{i-1}+m_i$ とする。(8)、(9) により

$$
     4U_0-V_0\asymp p,\qquad
          4U_i-V_i\ge c p b_{i+1}^{1/4}\quad(1\le i<n).
$$

実際、共通の点での主項は $p(L_i-L_{i-1})$、誤差は
$C p(L_i+L_{i-1}) b_{i+1}^{1/4}$ 以下であり、固定した $C_*$ で抑えられる。よって共通の端点で $\Delta_i\ge c b_{i+1}\ge cp$、同じ計算から $\Delta_i\le C b_{i+1}$ でもある。さらに各区間の端で

$$
              |U^{(i)}|/m_i\le C(H+b/\lambda^4)
                          \le C(b^{3/8}+b^{1/2}) .
$$

$m_0=O(p^{1/4})$ だから点 0 を含めて $A_i,D_i$ に固定の正の下限がある。辺の率も $K_i/m_i=H/h^2\le C/p$ から足りる。

最後の点 $n$ には $X_R=1/2,\ Y_R=-1+b_*$ の点 $R$ を角度を変えずに重み $C_R p$ で結ぶ。単位重みあたり点 $n$ に増す $4U-V$ は

$$
      2(1+b_*)+\frac{1-b_*^2}{1-2b_*}-3>0 .
$$

点 $R$ でも $4X_n/X_R-Y_n/Y_R-3>0$。従って固定の $C_R$ を十分大きく選べば両方で $4U-V\asymp p$。最後の区間では $b=b_*$ が固定されており $m_{n-1}=O(p)$ だから $|U|+|V|=O(p)$ である。$\mu_n=\mu_R=C' p$ として $C'$ を十分大きくすれば (1) が全ての点で成立する。

第 2 節で参照した角度だけの対称な動きを加えて、二つの固有関数が所定の固有値を持つようにする。最大退出率は $O(1/p)$ で、生成行列は角度の平行移動と可換である。

## 6　二乗平均の補正

ここから経路上の $i$ という虚数単位と添字の混同を避け、二次の係数の分子の虚部を $w=(b/\lambda)v_k$ と書く。第 3 節より各区間で

$$
        |a|\le C b^{3/4},\quad |w|\le C b^{7/8},\quad |q_k|\le C .
$$

$\sum m_i\le C p^{1/4}$ なので質量の総和は $1+O(p^{1/4})$。正規化した確率での平均を $\mathbb E$ とする。

$$
 \begin{split}
   \mathbb E(|X|^2-1)&=O(np),\qquad
   \mathbb E(|Y|^2-1)=O(np),\\
   \mathbb E(|Y|^2-4|X|^2+3)&=O(p).                               \qquad\text{(10)}
 \end{split}
$$

実際、点 0 では最初の二つの差はゼロで、点 $n,R$ の質量は $O(p)$。残る点では区間ごとに最初の二つに $O(m_i b^{3/4})=O(p)$ を払う。最後の式は $X=1/(1+a)$、$Y=(1-3a+bq_k+iw)/(1+a)$ から、分母を払うと $a$ の一次の項が消えて $O(b+a^2+w^2)$ となる。従って $\sum m_i b\le C p\sum b_{i+1}^{1/4}\le C' p$ である。

$X,Y$ にそれぞれ $1+u_1,1+u_2$ を掛けて二乗平均を 1 にする。(10) と $n^2p^2=o(p)$ から

$$
                    |u_1|+|u_2|\le C np,\qquad
                    |u_2-4u_1|\le C p .                           \qquad\text{(11)}
$$

これが、全ての誤差に一律に $np$ を払う必要がない理由である。各列の一斉の定数倍なので固有値は変わらない。

## 7　三枚の葉

[関連証明第 5 節](ROOTS-DIFFUSION-ARCS.md)と同じ $B_j$ を、今は正規化後の係数に対して計算する。$d_0,d_\pi$ を $\beta$ から $0,\pi$ までの距離とすると

$$
        B_1\ge c d_0^2-Cnp,\qquad B_2\ge c d_0^4-Cp,\qquad
        B_3\ge c d_\pi^2-Cnp .                                    \qquad\text{(12)}
$$

以下、点 $R$ 以外で計算する。正規化の前には

$$
 \begin{split}
 (1+a)B_1&=1-\cos\beta+a,\\
 2(1+a)B_2&=2(1-\cos\beta)^2+3a(1-\cos2\beta)
                                +bq_k\cos2\beta-w\sin2\beta,\\
 2(1+a)B_3&=7+6\cos\beta-\cos2\beta+a(7+3\cos2\beta)
                                -bq_k\cos2\beta+w\sin2\beta .
 \end{split}
$$

第一式は $a\ge0$ だけでよい。第三式では最初の区間以外で $a\ge(1-d)b$ かつ $q_k\le3/2$。さらに $|w|d_\pi\le \epsilon d_\pi^2+C_\epsilon b^{7/4}$ であり、$b_*$ を小さくしたので所定の下限が出る。最初の区間では $b=p$ の誤差を許す。この二式は正規化で $O(np)$ だけ変化する。

第二式で 0 から離れれば一様な正の下限がある。0 の小近傍では $\cos2\beta\ge1/2$ とし、

$$
                 |w|d_0\le\epsilon d_0^4+C_\epsilon b^{7/6}
$$

を使う。最初の区間以外では $q_k\ge1/2$ なので、所定の四次の項と $c b$ が残る。最初は $O(p)$ の誤差を許す。正規化での変化は (11) により

$$
                O\{p+np(d_0^2+|a|+b+|w|)\}.
$$

$np\,d_0^2\le\epsilon d_0^4+C_\epsilon n^2p^2$ であり、$np\, b^{3/4}/b\le n p^{3/4}\to0$ なので、最初の区間以外で $cb$ を使って吸収できる。点 $R$ では正規化前の $B_1,B_3$ は一様に正で、$B_2=(1-\cos\beta)(2+\cos\beta)+(b_*/2)\cos2\beta$ にも固定の正の下限がある。$b_*>0$ を固定したまま $np\to0$ なので、この点でも (12) が従う。

以上から各点で葉の負の部分の二乗を積分すれば

$$
                  S\le C\{(np)^{5/2}+p^{9/4}\}\le C' p^{9/4}.     \qquad\text{(13)}
$$

実際、二次のゼロには高さ $O(np)$、幅 $O(\sqrt{np})$、四次のゼロには高さ $O(p)$、幅 $O(p^{1/4})$ で足りる。$n=O(1+|\log p|)$ を使った。
