# 同じ色の間の角度の流れと、二次の虚部

[回転で残った周波数](ROOTS-DIFFUSION-FREQUENCY.md)の評価のうち、同じ色の辺に関する部分を証明する。中心 0 を固定する。場所を制限せず、[場所別の評価 (8)](ROOTS-DIFFUSION-LOCAL.md)の保存的な対称生成行列 $L$ を使う。中心 0 の二列を $Z,T$ とし、

$$
     \|LZ+Z\|_1+\|LT+4T\|_1\le C\sqrt s,\qquad
     N=\lceil s^{-5/47}\rceil,\quad D=N^{-94/25},\quad p=N^{-4}.
$$

$Z=r e^{i\theta},T=(t+iw)e^{2i\theta},\ a=1-r,\ b=4r-t-3$ とする。関連証明の滑らかな切り替えで $A=\chi a,\ b^\circ=\chi b,\ W=\chi w,\ P_k=\psi e^{ik\theta}$。以後 $\int$ は全体の $\pi$ に関する積分、$\Phi_{xy}=\pi_x L_{xy}\ (x\ne y)$、

$$
   \mathcal E(g)=\tfrac12\sum\Phi|\delta g|^2,\qquad
             Q_x=\tfrac12\sum_{y\ne x} L_{xy}|\delta Z|^2
$$

とする。$Q_x$ は非負の実数であり、最大値の制限はない。

## 1　使うエネルギー

$R=r^2,\ U=T-Z^2$ について

$$
 \begin{split}
     &\int |U|^2\le CD,\qquad
       \mathcal E(R)+\mathcal E(U)+\sum\Phi|\delta Z|^4\le CD,\\
     &\int (R-1)^2 Q\le CD,\qquad
       \mathcal E(A)+\mathcal E(b^\circ)+\mathcal E(W)\le CD,\\
     &\int (1+Q)(A^2+|b^\circ|+|W|^{4/3})\le CD,\qquad
                        \int(1+Q)|A|\le C N^{-3}.                 \qquad\text{(1)}
 \end{split}
$$

まず、場所 0 の内側には[場所別の評価](ROOTS-DIFFUSION-LOCAL.md)の (4)、(5) を使う。他の場所での $|Z|^2+|T|^2$ の積分は $O(s(1+|\log s|))$。これで $\int |U|^2$ と最後の行の 1 に関する部分が出る。四乗恒等式をここでは

$$
 2\mathcal E(R)+\mathcal E(U)+\tfrac12\sum\Phi|\delta Z|^4
                                          =4\int |U|^2+O(\sqrt s)
$$

の形で使う。実振幅の下限の式と同じ展開であり、誤差は $LZ+Z,LT+4T$ を固定の有界な列と掛けて積分する量だけである。

任意の有界な実列 $f$ に対して

$$
        \int f Q=\int f R+\tfrac12\int f LR
                                     +O(\sqrt s\,\|f\|_\infty) .  \qquad\text{(2)}
$$

$f=(R-1)^2$ なら $R(R-1)^2$ の積分は $O(D)$ であり、エネルギーの Cauchy–Schwarz で第二の行の最初の式が出る。さらに

$$
 \sum_{\min(r_x,r_y)<9/10}\Phi_{xy}(|\delta Z|^2+|\delta T|^2)
                                                              \le CD . \qquad\text{(3)}
$$

実際、$Z$ は直前の評価で足り、$T$ は $U+Z^2$ とする。以後、両端の $r\ge9/10$ の辺を「内側の辺」と呼び、それを表すときは $\sum'$ を使う。内側の辺で

$$
    |\delta r|\le C|\delta R|,\quad
    |\delta(t+iw)|\le C(|\delta R|+|\delta U|+|U_x|\,|\delta Z|).
$$

$\int |U|^2 Q\le CD$ は (2) を $f=|U|^2$ に使えばよい。従って内側の辺の評価と (3) から第二の行が出る。最後の行の $Q$ を伴う部分にも (2) が使える。絶対値と $4/3$ 乗はいずれも使う有界区間で Lipschitz である。

## 2　極座標での生成行列

内側の辺で $\varphi=\theta_y-\theta_x,\ h=1-\cos\varphi,\ j=\sin\varphi$ とする。$\sum'_y$ は固定の $x$ から内側の辺に沿った率 $L_{xy}$ を掛けての和とし、$r_x<9/10$ ならゼロである。内側では $h\le C|\delta Z|^2$。次の表示で $O_1$ は $L^1(\pi)$ の誤差を示す。

$$
 \begin{split}
  Lb^\circ={}&4\,1_{\{r\ge9/10\}}(t-r)
     +\sum'_y\{4(r_y-t_y)h+2t_y h^2
                 -2(w_y-w_x r_y/r_x)j+2w_y h j\}+O_1(D),\\
  LW={}&-4\,1_{\{r\ge9/10\}}w
       +\sum'_y\{ w_y(4h-2h^2)
                      -2(t_y-t_x r_y/r_x)j+2t_y h j\}+O_1(D),\\
  LP_k={}&P_k\sum'_y(e^{ik\varphi}-1-ik(r_y/r_x) j)+O_1(k^2D),
                                                        \quad k\ge1. \qquad\text{(4)}
 \end{split}
$$

各式は滑らかな関数 $F(X)$、$X=(Z,T)$ に対する

$$
      LF=dF_X(LX)+\sum_{y\ne x}L_{xy}
                   \{F(X_y)-F(X_x)-dF_{X_x}(X_y-X_x)\}
$$

により得る。(3) で外の辺での二次の余りを抑える。外の点で微分がゼロでない場合は $3/4\le r<9/10$ であり、この質量は $O(D)$。内側で $d\theta(\delta Z)=r_y j/r_x$、$\delta r-dr(\delta Z)=r_y h$ である。$t+iw=e^{-2i\theta}T$ の微分にもこの $d\theta$ を使う。角度に関して線形の項を先に除いたので、外の辺の率の総和を使っていない。

## 3　切り詰めによる誤差

$0<\lambda,\tau\le1$ とし $W_\lambda=[W]_\lambda,\ g_\tau=[b^\circ]_\tau$ とする。

$$
 \begin{split}
   \mathcal E(W_\lambda)&\le CD\lambda^{1/3},\\
   \|LW_\lambda-LW\|_1
                 &\le C(D^{3/4}+D\lambda^{-2/3}),\\
   \mathcal E(g_\tau)&\le C(\tau N^{-3}+D\tau^{5/8}),\\
   \|Lg_\tau-Lb^\circ\|_1
                 &\le C(N^{-3}+D\tau^{-3/8}).                     \qquad\text{(5)}
 \end{split}
$$

実列 $u$ では切り詰めの単調性と Lipschitz 性から

$$
   \mathcal E([u]_v)\le\int |[u]_v|\,|Lu|,\qquad
   \|L[u]_v-Lu\|_1\le 2\int_{\{|u|\ge v\}} |Lu| .                 \qquad\text{(6)}
$$

第二式は $(u-v)_+,(-u-v)_+$ を別々に扱う。例えば $L(u-v)_+\ge 1_{\{u>v\}}Lu$ で、左辺の積分はゼロだから負の部分の積分で全絶対値を評価できる。

(4) の $LW$ で、任意の $0\le f\le1$ に対して

$$
 \int f |LW|\le C\left\{\int f |W|(1+Q)
               +\sqrt D\left(\int f^2 Q\right)^{1/2}+D\|f\|_\infty\right\}.
                                                                    \qquad\text{(7)}
$$

ここで $w_y$ は $w_x+\delta w$ とし、$|\delta w|h$、$(|\delta r|+|\delta t|)|j|$、$h|j|$ の各和に (1) と Cauchy–Schwarz を使った。$f=|W_\lambda|$ では $f|W|\le C\lambda^{2/3}|W|^{4/3}$、$f^2\le\lambda^{2/3}|W|^{4/3}$。$f=1_{\{|W|\ge\lambda\}}$ では $\int f^2Q\le CD\lambda^{-4/3}$、$\int |W|(1+Q)\le C D^{3/4}$ である。これで (5) の前半を得る。

$Lb^\circ$ では

$$
          \int f|Lb^\circ|\le C N^{-3}\|f\|_\infty+
                                  C\sum'\Phi f_x|\delta w|\,|j| . \qquad\text{(8)}
$$

実際、$|r-t|\le3|a|+|b|$ であり、$h^2, |w_x\delta r\,j|, |w_y h j|$ の積分は (1) の各二乗評価で $O(D)$。最後の和を $\max(|w_x|,|w_y|)$ が $l/2$ と $l$ の間の辺に分ける。$l$ は 2 のべきで、一様な上限を持つ。そこで $\sum'\Phi|\delta w|^2\le C D l^{1/3}$ は $W_l$ の結果による。$l>1$ なら (1) でもよい。$f=|g_\tau|$ なら同じ辺について

$$
              \sum'\Phi f_x^2 j^2
                       \le C D\min(\tau,\tau^2 l^{-4/3}).
$$

第一項は $f^2\le\tau|b^\circ|$ による。第二項は端点の少なくとも一方の $|w|\ge l/2$ と (1) による。従って (8) の和の各部分は

$$
                      C D\min(\tau^{1/2} l^{1/6},\tau l^{-1/2})
$$

以下。$l=\tau^{3/4}$ の両側で等比級数を足せば $C D\tau^{5/8}$ 以下である。$f=1_{\{|b^\circ|\ge\tau\}}$ なら $f\le |g_\tau|/\tau$ を使う。これで (6) が (5) の後半を与える。

この計算から、後で使う

$$
           \sum'\Phi|\delta(W-W_\lambda)|\,|j|
                                         \le C D\lambda^{-1/2}     \qquad\text{(9)}
$$

も出る。実際、$l\ge\lambda$ の部分だけで、各項は $C D l^{-1/2}$ 以下である。

## 4　回転方向に沿った差を移す

全ての辺で $J_{xy}=\Im(\bar Z_x Z_y)$ と置く。これは反対向きで符号を変え、内側では $r_x r_y j$。各点での和は $\Im(\bar Z LZ)$ なので

$$
             \left\|\sum_{y\ne x} L_{xy} J_{xy}\right\|_1
                                                  \le C\sqrt s .  \qquad\text{(10)}
$$

内側だけにこの式を適用してはいけない。全ての辺で向きを入れ替えると

$$
        \sum\Phi P_k(x)\delta u\,J_{xy}
           =-\sum\Phi u_x\,\delta P_k\, J_{xy}+O(\sqrt s)
$$

となる。$u$ は一様有界とした。もし $\mathcal E(u)\le CD$ なら、左の外の辺を捨てる費用は (3) により $O(D)$、右の外は $O(kD)$ である。左の内側で $J_{xy}$ を $j$ に替えても、$|1-r_xr_y|\le C(|a_x|+|a_y|)$ と (1) で $O(D)$ で足りる。従って

$$
  \left|\sum'\Phi P_k(x)\delta u\,j\right|
                \le C k\left(D+\int |u|Q\right).                 \qquad\text{(11)}
$$

### 虚部の生成行列に掛ける

$$
                 \left|\int P_k LW\right|
                            \le C(D^{3/4}+k N^{-3}).              \qquad\text{(12)}
$$

(4) の第二式の $|w|$ の項と $|w_y|h$ の項は (1) で $O(D^{3/4})$。内側で

$$
    t_y-t_x r_y/r_x=-3\delta a-\delta b+(t_x/r_x-1)\delta a .
$$

最後の項に $j$ を掛けた総絶対値は (1) で $O(D)$。最初の二つには (11) を $u=A,b^\circ$ として使う。$t_y h j$ の和は向きを入れ替えたものと平均すると

$$
          C\sum'\Phi (k|j|+ k h+|\delta t|)h|j|\le C' k D
$$

以下である。ここで $|e^{ik\varphi}-1|\le Ck\sqrt h$ と四乗評価を使った。

### 実振幅の差に掛ける

$\lambda=k^{-2}$ とする。

$$
          \left|\int P_k L b^\circ\right|
           \le C\left(N^{-3}+kD+
                         k\left|\int P_k W_\lambda Q\right|\right). \qquad\text{(13)}
$$

(8) の前に捨てた項は $O(N^{-3})$ である。残った $\delta w\,j$ の項では符号を保ち、(9) で $w$ を $W_\lambda$ に替える誤差は $O(kD)$。(10) の直後の等式で差を $P_k$ に移す。内側で

$$
 \delta P_k=ikP_k(x)j+P_k(x)(\cos(k\varphi)-1)
                         +iP_k(x)(\sin(k\varphi)-k j).
$$

最後の括弧は $C k^3 h^{3/2}$ 以下なので、$J_{xy}$ と $W_{\lambda,x}$ を掛けた和は $O(k^3\lambda D)=O(kD)$。余弦の項は向きを入れ替えて平均すれば、絶対値は

$$
       C k^2\sum'\Phi\{|\delta W_\lambda|+\lambda k\sqrt h\}h^{3/2}
                                                       \le C' k D.
$$

実際、$\mathcal E(u)\le CD,\ |u|\le v$ なら

$$
     \sum'\Phi|\delta u| h^{3/2}
          \le C v^{1/2}\mathcal E(u)^{1/4}D^{3/4}
          \le C' v^{1/2} D                                       \qquad\text{(14)}
$$

である。これは $|\delta u|\le(2v)^{1/2}|\delta u|^{1/2}$ と Hölder による。主項では $j J_{xy}=r_x r_y(2h-h^2)$ と $|\delta Z|^2=(\delta r)^2+2r_xr_y h$ の差の和が $O(D)$ であり、外の辺も (3) で加えられる。これで (13) が従う。

## 5　角度の二乗の重みが付いた係数

$|u|\le v$、$\mathcal E(u)\le C D$ のとき

$$
 \begin{split}
 \left|\int P_k Q u\right|\le{}&
    k^{-2}\left|\int P_k L u\right|\\
   &+C\left\{v(N^{-3}+k^2 D+k^{-1}\sqrt D)
                  +k v^{1/2}\mathcal E(u)^{1/4}D^{3/4}\right\}.     \qquad\text{(15)}
 \end{split}
$$

実際 $\int P_k Lu=\int u LP_k$ に (4) の第三式を使う。$\cos k\varphi-1=-k^2 h+O(k^4h^2)$ による余りを $k^2$ で割れば $C v k^2 D$ 以下。$h$ を $|\delta Z|^2/2$ に替える費用は (1) と (3) から $C v(N^{-3}+D)$。虚部のうち $k(1-r_y/r_x)j$ は $C v\sqrt D/k$ である。残りは反対向きと平均することで

$$
      C k\sum'\Phi(|\delta u|+v k\sqrt h) h^{3/2}
$$

となり、(14) の第一の上限で足りる。以上の展開は $\varphi$ の大きさを制限しない。例えば $|k\varphi|\ge1$ なら、$\varphi\in[-\pi,\pi]$ として三次以上の余りに粗い一様上限を使える。

$\lambda=k^{-2}$ として (15) をまず $u=W_\lambda$ に使う。(5)、(12) により

$$
   \frac1k\left|\int P_k Q W_\lambda\right|
       \le C\left(\frac{D^{3/4}}{k^3}
                  +\frac{N^{-3}}{k^2}+\frac D k
                  +\frac{\sqrt D}{k^4}\right).                    \qquad\text{(16)}
$$

ここで $D\lambda^{-2/3}/k^3=D k^{-5/3}\le D/k$ であり、(15) の最後は $\lambda^{1/2}=1/k$ を使う。

次に (15) を $u=g_\tau$ に使い、(5)、(13)、(16) を合わせる。$H_\tau=\tau N^{-3}+D\tau^{5/8}$ とすると

$$
 \begin{split}
  \left|\int P_k Q g_\tau\right|\le C\bigg\{&
     \frac{N^{-3}}{k^2}+\frac{D\tau^{-3/8}}{k^2}
       +\frac{D^{3/4}}{k^3}+\frac D k+\frac{\sqrt D}{k^4}\\
     &+\tau(N^{-3}+k^2 D+k^{-1}\sqrt D)
                         +k\tau^{1/2}H_\tau^{1/4}D^{3/4}\bigg\}.    \qquad\text{(17)}
 \end{split}
$$

この式では切り詰めに伴う項 $D\tau^{-3/8}/k^2$ が大きい。第 3 節で虚部の差を大きさごとに分けたのはこの指数を得るためである。残っている $Q$ は実際の定常重みへの換算で外す必要がある。
