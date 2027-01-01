# 二色の記録に必要な跳躍数の最適な次数

[元の二色の記録](../switch-resolution/DIFFUSION.md)を全時刻で正確に出す、任意の有限状態の定常連続時間マルコフ連鎖を考える。隠れた状態数にも、観測に現れない自由度にも、同じ固有値の重複にも制限を置かない。散逸率が $s$ 以下という条件の下で、単位時間当たりの平均跳躍数の下限を $A(s)$、最大退出率の下限を $B(s)$ とする。十分小さい $s>0$ に対して

$$
                  \boxed{c\,s^{-4/9}\le A(s)\le B(s)\le C\,s^{-4/9}.} \qquad\text{(1)}
$$

下からの評価は色を変えない跳躍だけで成り立つ。従って元の観測の法則を厳密に保存して散逸率をゼロへ近付けるとき、観測の間にどれほど速い運動が必要かが定数倍まで決まる。

上からの評価は[短い経路による実現](ROOTS-DIFFUSION-SHORT.md)にある。ここでは一般の下限を示す。前の下限 $20/47$ を途中で使う。以下の指数で有限小数は全て正確な有理数である。

## 1　必要な平均

[同じ色の中の移動](ROOTS-DIFFUSION-CURRENT.md)と[角度の重み](ROOTS-DIFFUSION-WEIGHT.md)の記号を使う。特に中心 0 の列

$$
 Z=r e^{i\theta},\quad T=(t+iw)e^{2i\theta},\quad
      a=1-r,\quad b=4r-t-3,\quad u=\chi b,\quad g_v=[u]_v
$$

について、$\langle\ \rangle$ は中心 0 の定常確率による積分。$t,w$ は実数であり、$w=0$ は仮定しない。

$$
 \begin{split}
 N&=\lceil s^{-1/9}\rceil,\quad p=N^{-4},\quad B=N^{-9/4},\\
 E&=p+\langle a^2+b^2+w^2\rangle,\quad
    D=N^{-3.805},\quad D_*=N^{-3.795},\quad
     V=\sqrt{sD},\quad \epsilon=s(1+|\log s|).
 \end{split}
$$

$B$ はここでは切り詰めの幅である。[前の下限](ROOTS-DIFFUSION-SUM.md)より $E\le C N^{-3.82}$。[絶対値の評価](ROOTS-DIFFUSION-MAGNITUDE.md)より全中心での $a^2+|b|+|w|^{4/3}$ の積分には $C D$ が使える。[場所別の評価 (6)、(7)](ROOTS-DIFFUSION-LOCAL.md)をこの尺度で使うと

$$
    \langle (b-B)_+\rangle
            \le C(B^{-1}\sqrt{sD}+B^{-1/2}\epsilon)\le C'p
$$

であり、中心間の移動での二乗誤差は $C V$ 以下になる。
$G=|T|^2-4|Z|^2+3$ とすれば $\langle G\rangle=O(\epsilon)$ であり、[前の下限 (6)](ROOTS-DIFFUSION-SUM.md)の点ごとの不等式から

$$
                        E\le C_3 p+C_4\langle g_B\rangle .          \qquad\text{(2)}
$$

従って右辺に残ってよいのは、$O(p)$ と、$E$ の十分小さい倍数だけである。

### 観測される向きでの検査

$f$ を $(-1/2,1/2)$ に台を持つゼロでない実の偶の滑らかな関数とし、

$$
       J_N(\theta)=\frac{|\sum_j f(j/N)e^{ij\theta}|^2}
                             {\sum_j f(j/N)^2}
                    =\sum_{|k|\le N} a_k e^{ik\theta} .
$$

$J_N\ge0,\ a_0=1,\ |a_k|\le1$。任意の固定した整数 $j\ge0$ で

$$
       |\Delta^j a_k|\le C_j N^{-j},\qquad
                J_N(\theta)\le C_j N(1+N|\theta|)^{-j}
                     \quad (|\theta|\le\pi).                       \qquad\text{(3)}
$$

前者は二つの $f$ の積和の一方に有限差分を掛ける。後者は分子の和に部分和分を繰り返し、分母が $N$ の固定倍以上であることを使う。

[周波数の評価](ROOTS-DIFFUSION-FREQUENCY.md)第 4 節の証明により

$$
                           \langle g_B J_N\rangle\le C p .          \qquad\text{(4)}
$$

その稿と $N$ が異なるので、使う次数を確かめておく。角度だけの非定数係数の和は $C N(1+\log N)(N\sqrt s+N^2 V)=o(1)$。同稿 (8) の上限は $C N(1+\log N)(\sqrt s+N\sqrt{sD}+N\epsilon+N^2 V)\le C'N^{-3}$。$L_0=N^{-3/2}$ としたとき $D L_0^{-1/3}\le N^{-3}$。観測された葉の負の部分には $C(\sqrt{sN}+\epsilon N)\le C'p$ が使える。最後に $B^{-7} L_0^8 N^{-8}=N^{-17/4}$。よって (3) と同稿の葉の不等式に必要な条件がそろう。

## 2　次数と回転角の双方を滑らかに選ぶ

$K=1,2,4,\ldots,\ K\le2N$ とし、正の次数を滑らかな関数 $\omega(k/K)$ で分ける。例えば $[0,1]$ で 1、$[2,\infty)$ で 0 の滑らかな減少関数 $\xi$ で $\omega(y)=\xi(y)-\xi(2y)$ とすれば、$1\le k\le N$ で和は 1 になる。各区間の係数 $d_k=a_k\omega(k/K)$ は $K/2\le k\le2K$ のみで、任意の固定の $j$ について $|\Delta^j d_k|\le C_j K^{-j}$。

$\alpha=2\pi(\sqrt2-1),\ \delta_k=|1-e^{ik\alpha}|$。$0\le \rho\le1$ を滑らかな偶関数で $[-1,1]$ 上 1、$[-2,2]$ の外で 0 とする。$0<z<1/4$ に対して $\rho_z(\beta)=\rho(\beta/z)$ を $[-\pi,\pi]$ から周期的に延長する。小さい固定の $c_0>0$ に対し

$$
                  z=c_0(K/N)^{0.999}.
$$

まず $d_k(1-\rho_z(k\alpha))$ を回転だけで扱う。残った $d_k\rho_z(k\alpha)$ が一つでも非ゼロなら $\delta_k\ge c/K$ により $Kz\ge c'$、従って $K\ge c N^{0.499}$。残った個数は $C m,\ m=1+Kz$ 以下である。これらは[周波数の評価 (4)](ROOTS-DIFFUSION-FREQUENCY.md)の間隔の議論で、定数は $c_0$ に依存しない。

$K>N^{0.92}$ では $z'=N^{1/2}/K$ を使い、残りを

$$
       d_k(\rho_z(k\alpha)-\rho_{z'}(k\alpha)),\qquad
       d_k\rho_{z'}(k\alpha)
$$

に分ける。十分大きな $N$ では $2z'<z$ である。第一の組と、分けなかった $K\le N^{0.92}$ の残りを通常の区間とし、第二の組を狭く選んだ区間とする。後者では $m=1+N^{1/2}$ とする。各組の係数を $c_k$ と書く。

### 角度の重みで抑えられること

各組について $P=\psi(r)\sum c_k e^{ik\theta}$ とすれば、[同色の流量による評価 (1)](ROOTS-DIFFUSION-FLUX.md)が $c_0$ と独立の定数で成り立つ。実際、固定の整数 $-2\le l\le1$ について、部分和分により

$$
   \left|\sum_k (k/K)^l d_k e^{ik\beta}\right|
                       \le C K(1+K^2\sin^2(\beta/2))^{-4}.
$$

$\rho_z$ の $j$ 番目の Fourier 係数は積分を繰り返して $C z/(1+|j|z)^8$ 以下になる。従って $\beta=\theta+j\alpha$ として足せば、[角度の重み (3)](ROOTS-DIFFUSION-WEIGHT.md)の $F_K$ がそのまま使える。二つの $\rho$ の差のときは二つの重みの和を使う。

## 3　色を変える移動の評価

[周波数の評価 (5)、(6)](ROOTS-DIFFUSION-FREQUENCY.md)をこの $N,D,V$ で使う。各区間での最大次数には $2K$ を使える。各中心で

$$
     \langle 1_{\{|u|\ge v\}}\psi^2 |Y|^2\rangle_i
                          \le C(D_*/v)\sum |y_k|^2                 \qquad\text{(5)}
$$

も使える。ここで $c N^{-3.21}\le v\le C N^{-1.2}$、$Y=\sum y_k e^{ik\theta}$ は次数 $2N$ 以下。実際、[角度の重み (4)](ROOTS-DIFFUSION-WEIGHT.md)の $g_v^2/v$ の証明は各中心で次数 $4N$ までの定数項と非定数項の絶対値の和が $C D_*$ 以下であることを示す。各中心で自身の列から $u$ を作れば同じ証明でよい。$1_{\{|u|\ge v\}}\le g_v^2/v^2$ と、$|Y|^2$ の各係数が $\sum |y_k|^2$ 以下であることから (5) を得る。

### 回転で十分大きく動く次数

$d_k(1-\rho_z(k\alpha))$ の部分は $\delta_k\ge c z$ である。その係数を $1-e^{ik\alpha}$ で割って前掲 (6) を $g_B$ に用いる。逆二乗の和は $C K/z$ 以下、逆数の和は $C K(1+\log N)$ 以下。傾きの項は前掲 (5) の角度分布により

$$
             C\sqrt{sK/z}\le C' c_0^{-1/2}p(K/N)^{0.0005}.
$$

$K$ は二倍ずつ変えるので、この和は $C(c_0)p$ 以下となる。

### 残った次数で幅を替える

通常の区間で $\tau=N^{0.79}K^{-4}$、狭く選んだ区間で $\tau=N^{-0.71}K^{-2}$ とし、$g_B-g_\tau$ の寄与に前掲 (6) を用いる。二つの切り詰めの差なので、傾きの絶対値の和は $C1_{\{|u|\ge v\}}$、$v=\min(B,\tau)$ と取れる。よって (5) で、傾きの項は

$$
             C\sqrt{sD_*/v}\left(\sum_{c_k\ne0}\delta_k^{-2}\right)^{1/2}.
$$

括弧の平方根は一般に $C K$。通常の区間で $K>N^{0.92}$ のときは $\delta_k\ge c z'$ により $C K N^{-1/4}$ となる。$K=N^x,\ \tau=N^{-t_0}$ と書けば、傾きの項の指数は

$$
       -6.3975+x+\tfrac12\max(2.25,t_0)
           -\tfrac14\,1_{\{\text{通常の区間で }x>0.92\}} .
$$

$x\le0.92$ では $-4.0325$ 以下。$x>0.92$ では通常の区間と狭く選んだ区間のどちらも $-4.0425$ 以下である。

これまでの二つの回転の評価で、傾きの項以外は各区間で

$$
       C K(1+\log N)
          \{K\sqrt{sD}+K\epsilon+(K+K^2 N^{-1.2})V\}
$$

以下でよい。実際、使った列の各中心での二乗ノルムは $C\sqrt D$ 以下で、絶対値は $C N^{-1.2}$ 以下である。この項も和が $O(p)$ 以下になる。以上で (4) と定数項 $a_0=1$ から、負の次数に共役を使って

$$
          \langle g_B\rangle\le C(c_0)p+
                      2\sum_{\text{残った組}}|\langle g_\tau P\rangle| .
                                                                    \qquad\text{(6)}
$$

$\psi=1$ が $g_\tau\ne0$ の範囲で成り立つので、$P$ への $\psi$ の挿入には費用が掛からない。

## 4　色を変えない移動と最後の吸収

[同色の流量による評価 (2)](ROOTS-DIFFUSION-FLUX.md)により、(6) の和の各項は

$$
                   C_1 E\,m/K+C_2(c_0) E N^{-0.0005}
$$

以下である。$C_1$ は $c_0$ に依存しない。通常の区間では

$$
      \sum m/K\le\sum_{K\ge c N^{0.499}} K^{-1}
                   + c_0\sum_{K\le2N}(K/N)^{0.999}
                       \le C N^{-0.499}+C' c_0 .
$$

狭く選んだ区間では $\sum m/K\le C N^{-0.42}$。いずれも二倍ずつ変えた $K$ についての和である。第 3 節で生じた $c_0^{-1/2}$ は $p$ の係数にのみ入る。この結果を (2) に入れると

$$
                     E\le C(c_0)p+
                        \{C_5 c_0+o_{N\to\infty;c_0}(1)\}E .
$$

最初に $C_5 c_0<1/4$ とし、それから $N$ を十分大きくする。これで $E\le C p$ が出る。特に

$$
               \int |T-Z^2|^2\le C p,\qquad
               \sum\Phi|\delta Z|^4\le C p .                      \qquad\text{(7)}
$$

第一式は $t-r^2=-2a-a^2-b$ と中心 0 の外での二乗の評価、第二式は[四乗恒等式](ROOTS-DIFFUSION-CURRENT.md)による。

$\sum\Phi|\delta Z|^2=2\int |Z|^2+O(\sqrt s)\ge c'>0$ である。従って Cauchy–Schwarz により $\sum\Phi\ge c''/p$。この $\Phi$ は元の同色の辺での正逆の定常流量の幾何平均を固定の時計で割ったものである。算術平均はそれ以上なので元の同色の平均跳躍数が $c s^{-4/9}$ 以上となる。平均数は最大退出率以下であり、冒頭の構成と合わせて (1) を得る。

ここで決めたのは次数である。定数の最適値や、この速度を実現するための最小状態数は (1) からは決まらない。
