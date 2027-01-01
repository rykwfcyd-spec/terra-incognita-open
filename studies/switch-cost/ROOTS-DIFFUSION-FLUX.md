# 周波数の符号を保って同色の流量を使う

[角度の重み](ROOTS-DIFFUSION-WEIGHT.md)、[切り詰めの折れ目](ROOTS-DIFFUSION-CORNER.md)と同じ尺度と記号を使う。$u=\chi b,\ g=[u]_\tau,\ W_l=[\chi w]_l$ とする。ここでの $\int$ は全体の定常確率による積分、$\langle\ \rangle$ は中心 0 での積分である。

## 1　どの和を評価するか

関連証明第 1 節のどちらかの区間で、$k\asymp K$ の正の整数のうち $C m$ 個以下を使う。$P_k=\psi(r)e^{ik\theta}$ として

$$
     P=\sum c_k P_k,\qquad
     P_*=\sum (K/k)^2 c_k P_k,\qquad
                     P_1^*=K^{-1}\partial_\theta P_* .
$$

ここで $P_1^*$ は次数 1 の列を表す記号ではない。係数は一様に有界で、三つの列 $Y=P,P_*,P_1^*$ とも

$$
                 |Y|+K^{-1}|\partial_\theta Y|\le C F_K          \qquad\text{(1)}
$$

を満たすものとする。これらの仮定の定数を $c_0$ と独立に取る。このとき

$$
 \boxed{\displaystyle
                |\langle g P\rangle|
                  \le C_1 E\,m/K+C_2(c_0) E N^{-0.0005}.}         \qquad\text{(2)}
$$

$C_1$ は $c_0$ に依存しない。一つずつの係数の絶対値を足す主張とは異なり、(1) を使っている。

以下、$E\ge p=N^{-4}$ である。係数に $E^\beta\ (0\le\beta\le1)$ を持つ項を $E$ と比較するには $E=p$ としてよい。指数の代入では $K=N^x,\ m\le C N^q,\ \tau=N^{-t_0}$ と書く。通常の区間は

$$
       0.499\le x\le 1,\qquad q=2x-0.999,\quad t_0=4x-0.79,
$$

狭く選んだ区間は $0.92<x\le1,\ q=0.5,\ t_0=2x+0.71$。固定倍のずれは許す。

## 2　定常確率と角度の二乗による重み

$$
 \left|\langle g P\rangle-\int QgP\right|
 \le C\{m\epsilon+m\tau(N^{-3}+\sqrt s)+m K^2\tau E
                                   + K\sqrt{E m D_* \tau}\}.      \qquad\text{(3)}
$$

[同色の辺 (2)](ROOTS-DIFFUSION-CURRENT.md)を $gP$ に使う。場所外の差には $C m\epsilon$、$R-1$ の項には $C m\tau N^{-3}$ でよい。$LR$ の項は対称性で辺の差に直し、

$$
        \delta(gP)=P_y\delta g+g_x\delta P
$$

とする。第一項は $|P_y|^2\le C m F_K(y)$ と関連証明 (2) から $C K\sqrt{E m D_* \tau}$ 以下である。第二項は $Z_x$ のまわりで $P$ を一次まで展開し、余りの積分は
$C m K^2\tau\sum\Phi|\delta R|\,|\delta Z|^2\le C' m K^2\tau E$ 以下。一次の項では $g_x\ne0$ なら $\psi=1,\ r_x>4/5$ であり、(1) と関連証明 (9) から

$$
         C K\sqrt{E m\int Q F_K g^2}\le C' K\sqrt{E m D_* \tau}.
$$

これで (3) が出る。最後の項を $E$ で割ると
$C N^{(2x+q+4-3.795-t_0)/2}\le C N^{-0.002}$。他の項も含めて (3) の右辺は $C E N^{-0.002}$ 以下である。

### 二乗の重みのまま生成行列へ移す

[同色の辺 (15)](ROOTS-DIFFUSION-CURRENT.md)の展開により

$$
 \begin{split}
 \left|\int QgP+K^{-2}\int P_* Lg\right|
    \le C m\{&\tau(N^{-3}+K^2 E)+K^{-1}\sqrt{E D\tau}\\
                  &+K\sqrt\tau\, H(\tau)^{1/4} E^{3/4}\}.         \qquad\text{(4)}
 \end{split}
$$

主項の符号は $\cos k\varphi-1=-k^2 h+O(k^4h^2)$ から出る。同稿でエネルギーと四乗に使った量を $E$ とし、$k(1-r_y/r_x)j$ には

$$
          C K^{-1}\sqrt E\,\Big(\int Q g^2\Big)^{1/2}
                                      \le C' K^{-1}\sqrt{E D\tau}
$$

を使った。三次の余りを正逆で平均した後は同稿 (14) の第一の評価を $\mathcal E(g)\le C H(\tau)$ と使う。従って (4) は各次数の誤差を絶対値で足して成立する。

(4) の右辺は $C E N^{-0.09}$ 以下である。例えば最後の項に $H(\tau)=\tau N^{-3}+\sqrt{JD}\,\tau^{3/4}$ を入れ、$E=p$ とすれば、二つの指数は

$$
  q+x-3t_0/4-3.75,\qquad
  q+x-11t_0/16-3-(10/3+3.805)/8 .
$$

いずれも $-4.09$ 以下である。さらに関連証明 (1) と $|P_*|\le C F_K$ により

$$
       \left|K^{-2}\int P_* (Lg-Lu)\right|
                                   \le C(c_0) E N^{-0.0005}.      \qquad\text{(5)}
$$

ここで切り詰めの折れ目を処理し終えた。

## 3　一次のずれに掛かる係数

内側の辺を $\sum'$、$h=1-\cos\varphi,\ j=\sin\varphi$ と書く。$H_0=\chi(t-r)=-3A-u$ と置くと

$$
   \int P_* Lu=4\int P_* H_0(1-Q)
                      -2\sum'\Phi P_*(x)\delta w\,j+O(m E).        \qquad\text{(6)}
$$

[同色の辺 (4)](ROOTS-DIFFUSION-CURRENT.md)の第一式から従う。$h^2,\ |w_y|h|j|,\ |w_x\delta r\,j|$ は積分が $O(E)$。$h$ の係数を始点に戻す費用も
$C\sum'\Phi (|\delta r|+|\delta t|)h\le C' E$ を使える。さらに

$$
      |\delta Z|^2=(\delta r)^2+2r_x r_y h,\qquad
          |1-r_xr_y|\le C(|a_x|+|a_y|)
$$

であり、$|H_0(x)|$ を掛けた $h$ と $|\delta Z|^2/2$ の差の和も $O(E)$。これは $Q$ 付きの $H_0^2,A^2$ の積分で足りる。外の辺の二乗の積分と $4/5<r<9/10$ の質量も $O(E)$ である。

第一項は

$$
                     \left|\int P_* H_0(1-Q)\right|\le C m K E . \qquad\text{(7)}
$$

実際、同稿 (2) で $1-R$ との積は $O(m E)$、$LR$ の項には

$$
 |\delta(P_* H_0)|\le C m|\delta H_0|+C m K |H_0(x)|\,|\delta Z|,
 \qquad
       \mathcal E(H_0)+\int Q H_0^2\le C E
$$

を使えばよい。$1-Q$ を分けて絶対値を取ると $m N^{-3}$ が残るので、ここでは両方を合わせてから評価した。

## 4　二次の虚部が大きい側

$\lambda=K^{-2}$ とする。最初に

$$
   K^{-2}\sum'\Phi |P_*(x)|\,|\delta(W-W_\lambda)|\,|j|
                                                 \le C E N^{-0.03} \qquad\text{(8)}
$$

を示す。定数は $c_0$ に依存してよい。$\max(|w_x|,|w_y|)\le\lambda$ なら差はゼロである。

$l_1=\max(\lambda,N^{-1.1})$ とする。大きい方が $l_1$ を越える辺を一度に扱う。$|\delta(W-W_\lambda)|\le|\delta W|$、$\int Q|W|^{4/3}\le C D$ から、寄与は

$$
           C m K^{-2}\sqrt{E D}\,l_1^{-2/3}.
$$

$E=p$ のとき指数は $q-2x-3.9025+1.1(2/3)\le-4.16$ である。

残りがあれば $l_1=N^{-1.1}$ から半分ずつ狭め、$l/2<\max(|w_x|,|w_y|)\le l$ の辺に分ける。$\lambda\le l\le N^{-1.1}$。[角度の重み (9)](ROOTS-DIFFUSION-WEIGHT.md)と同じ議論で、$B_l=\min(E,J l^{2/3})$ とすれば、各区間で (8) の左辺への寄与は

$$
 \begin{split}
 &C K^{-2}\sqrt{m B_l}
           \big(Dl^{-4/3}+m l^{-1}\sqrt{E B_l}+m K^2 E\big)^{1/2}\\
 &\qquad\le C\big(K^{-2}\sqrt{m JD}\,l^{-1/3}
         +m K^{-2} E^{1/4}J^{3/4}
         +(m/K)\sqrt{E J}\,l^{1/3}\big) .
 \end{split}
$$

第一項の和は $C K^{-4/3}\sqrt{m JD}$ 以下、第二項には $O(1+\log N)$ を掛ければよい。$E=p$ なら指数はそれぞれ $-4.23,-4.49$ 以下。第三項の和は

$$
       C(m/K)\sqrt{E J}\,N^{-1.1/3}\le C' E N^{-1/30}
$$

である。最後は $m/K\le C,\ \sqrt{J/E}\le N^{1/3}$ による。これで (8) が出た。$B_l\le E$ だけを使って同じ費用を全ての区間で払うと、$m E/K$ に余分な対数が掛かってしまう。

## 5　二次の虚部が小さい側

### 差を移す

$$
 \sum'\Phi P_*(x)\delta W_\lambda\,j
                  = -2K\int Q W_\lambda P_1^*+O(m K E).           \qquad\text{(9)}
$$

[同色の辺 (10)〜(14)](ROOTS-DIFFUSION-CURRENT.md)の計算を使う。すなわち内側で $j$ を $J_{xy}=\Im(\bar Z_x Z_y)$ に替え、外の辺を加えて差を移す。全ての辺での各点からの $J_{xy}$ の和の $L^1$ ノルムは $O(\sqrt s)$。内側のみに戻すと、これまでの誤差は $O(m K E)$ 以下である。

各次数について $\delta P_k$ の $ik P_k(x)j$ 以外の寄与を評価する。正弦の三次の余りに対し $C K^3\lambda E$、余弦の二次の項には向きを反転したものとの平均で

$$
    C K^2\sum'\Phi (|\delta W_\lambda|+\lambda K\sqrt h)\,h^{3/2}
                    \le C' K^2(\lambda^{1/2}+\lambda K)E .
$$

いずれも $O(K E)$。最後に $jJ_{xy}=r_xr_y(2h-h^2)$ を $|\delta Z|^2$ に替え外の辺を加えれば、係数 $ik$ の和が $K P_1^*$ になり (9) が出る。

### 定常確率へ戻す

まず

$$
                     K^{-1}|\langle W_\lambda P_1^*\rangle|
                                                           \le Cp N^{-0.3}.
                                                                    \qquad\text{(10)}
$$

[回転の評価 (6)](ROOTS-DIFFUSION-FREQUENCY.md)を $f=W_\lambda$ に一つずつの次数で使う。全中心で $\|I_i f\|_2\le C\sqrt D$ であり、切り詰めの傾きは一様に有界。逆数の和が $C K(1+\log N)$ 以下なので、(10) の左辺は

$$
   C(1+\log N)\{\sqrt s+K\sqrt{sD}+K\epsilon+(K+K^2\lambda)V\}
$$

以下である。ここでは $V=C\sqrt{sD}$ とする。

次に $Y=P_1^*,\ Z_\lambda=\int F_K Q W_\lambda^2$ として

$$
 \begin{split}
 K^{-1}\left|\int Q W_\lambda Y-\langle W_\lambda Y\rangle\right|
  \le C\{&m K^{-1}(\epsilon+\lambda N^{-3}+\lambda\sqrt s)
        +m E/K + m K\lambda E+\sqrt{E m Z_\lambda}\}.             \qquad\text{(11)}
 \end{split}
$$

(3) の証明で、$\delta W_\lambda$ の項には $\mathcal E(W_\lambda)\le C E$ と $|Y|\le C m$ を使い、$\delta Y$ の一次の項だけに (1) を使ったものである。[角度の重み (7)](ROOTS-DIFFUSION-WEIGHT.md)により

$$
           Z_\lambda\le C(D\lambda^{2/3}+m\lambda E+m K^2 E\lambda^2).
$$

従って (11) の最後は

$$
          C\sqrt{E m D}K^{-2/3}+C m E/K .
$$

第一項は $E=p$ のとき $q/2-3.9025-2x/3\le-4.06$ の指数である。以上から (9) の右辺を $K^2$ で割った絶対値は $C m E/K+C' E N^{-0.06}$ 以下となる。

## 6　区間ごとの結論

(6) の右辺を (7)、(8)、(9)〜(11) で評価し、(3)〜(5) に戻せば (2) が出る。$m E/K$ を持つのは (7)、(9) の角度の流れの移し替え、(11) のうち二乗の重みを外す費用とその中の $Z_\lambda$ の評価である。これらには (1) の定数、[角度の重み (3)、(5)](ROOTS-DIFFUSION-WEIGHT.md)の一様な定数とエネルギーの上限しか使っていない。従って $C_1$ は $c_0$ と独立に選べる。
