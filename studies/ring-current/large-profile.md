# 中間の速度で有限環から連続な密度を導く

[共通の証明](large-ring.md)の記号で、$A,\gamma$ はそれぞれ $(0,\infty)$ のコンパクト区間にあり、$m$ は零と 1 から離れているとする。以下の誤差定数はその範囲で一様である。

## 目標となる周期解

次の式で $u$ と定数 $c$ を決める。

$$
 r u'+r'u(1-u)+\gamma u=c,\qquad
 0<u<1,\quad u(x+2\pi)=u(x),\qquad \langle u\rangle=m.\qquad\text{(1)}
$$

まず $0<c<\gamma$ を固定する。微分方程式は $u=0,1$ で区間の内側に向くので一周期の写像は不動点を持つ。$z=r u/(1-u)$ とすると

$$
 (\log z)'=\frac c z+\frac{2c-\gamma}{r}
             -\frac{(\gamma-c)z}{r^2}.
$$

右辺は $z$ に関して厳密に減り、$c$ に関して厳密に増える。よって同じ $c$ の異なる二つの周期解は存在せず、$c$ を大きくすれば周期解は全点で増える。後者は二つの対数の差の最小点で微分を比較すればよい。$c=0,\gamma$ の極限ではそれぞれ $u=0,1$ だけが $[0,1]$ 内の周期解である。内部解がないことは対数の式の符号による。境界に触れる場合は元の式の一意性または境界での導関数を使う。解の連続依存性は微分方程式と一意性から従う。従って平均を指定して一意に選べる。パラメータ範囲のコンパクト性で $u$ は零と 1 から離れ、必要な各階微分も一様有界。

証明するのは次の評価である。

$$
 S_N=\langle r'u^2\rangle+O(q^{1/4})
     =\gamma m-c+O(q^{1/4}).\qquad\text{(2)}
$$

二番目の等号は (1) の積分である。(1) を $(1-u)^2$ で割ると最初の二項が $(ru/(1-u))'$ になるため

$$
 \frac c\gamma=\frac{\langle u/(1-u)^2\rangle}{\langle 1/(1-u)^2\rangle}>m .
$$

$u$ は非定数で重みが $u$ の厳密な増加関数だからである。連続依存性から指定したコンパクト範囲で差には正の下限があり、(2) から十分大きな有限環の流れは厳密に負となる。

## 積み上げた占有の試験関数

$b=\gamma+r'(1-2u)$ とし、正の周期関数 $\psi$ と定数 $J$ を

$$
 (r\psi)'-b\psi=J
$$

で取る。具体的には $r(x)\psi(x)=\int_x^{x+2\pi}\exp[-\int_x^y b(v)/r(v)\,dv]dy$ とすればよい。$w=\psi'/\psi$ と書くと

$$
 rw+2r'u=\gamma+J/\psi .\qquad\text{(3)}
$$

$y_i=x_i+q/2$ を辺の位置とし、$\bar u_i=q^{-1}\int_{y_{i-1}}^{y_i}u(x)\,dx$ とする。$U_i$ は

$$
 U_i-U_{i-1}=q(\eta_i-\bar u_i),\qquad \langle U\rangle_N=0
$$

を満たすように取れる。$\langle\bar u\rangle_N=m$ だからである。$|U_i|\le 2\pi$。$\eta$ を止めて位相を動かすと $\partial_\theta U_i=u(y_i)-\langle u(y_j)\rangle_N$。粒子が辺 $i$ を右へ跳ぶと $U_i$ だけが $q$ 減り、さらに全成分に同じ定数が足される。左向きは逆である。

$\alpha>A_{\max}$ を固定し、$\beta=\alpha,-\alpha$ の二つを使う。

$$
 Z_\beta=\sum_i\psi(y_i)e^{\beta U_i},\qquad
 P_i^\beta=\frac{\psi(y_i)e^{\beta U_i}}{Z_\beta},\qquad
 \Phi=\log Z_\alpha+\log Z_{-\alpha}.
$$

$\Phi$ は $U$ 全体に定数を加えても変わらない。$P_i=P_i^\beta$ は $c_1/N\le P_i\le c_2/N$ を満たす。以下で添字 $i$ の付いた滑らかな関数は、特に指定しない限り $x_i$ で評価する。$h_i=\eta_i-u_i$ とする。

## 生成行列の展開

$\beta$ ごとに計算し、両方を足すときに消える $U$ の中心化に伴う共通項は省く。位相微分からの寄与は

$$
 \sum_i P_i(-\gamma w_i+\beta\gamma u_i)+O(q).
$$

右への一回の移動での対数の変化は $\log[1+P_i(e^{-\beta q}-1)]$。左へは $\beta$ を反転すればよい。従って跳躍の寄与は

$$
 -\beta\sum_i P_i j_i/q+
 \frac{\beta^2}2\sum_i P_i
 [r_i\eta_i(1-\eta_{i+1})+r_{i+1}\eta_{i+1}(1-\eta_i)]+O(q).
$$

三次以上の寄与は $q^{-2}O(q^3)\sum P_i$、対数の二次補正で残る部分は $O(\sum P_i^2)$ である。

$P_{i-1}/P_i=1-q(w_i+\beta h_i)+O(q^2)$。従って滑らかな周期関数 $g$ に対し

$$
 \sum_i P_i(g'_i+w_i g_i+\beta g_i h_i)=O(q). \qquad\text{(4)}
$$

これは前進差分を部分積分した式である。同様に $\sum_i P_i g_i(\eta_{i+1}-\eta_i)=O(q)$。

$j_i$ の単点部分を部分積分すると

$$
 -\beta\sum_i P_i(r_i\eta_i-r_{i+1}\eta_{i+1})/q
 =-\beta\sum_i P_i r_i\eta_i(w_i+\beta h_i)+O(q).
$$

$\eta_i^2=\eta_i$ と二次の跳躍項を合わせる。位相微分も加えた寄与は

$$
 \sum_i P_i\left[-\gamma w_i+\beta\gamma u_i
 -\beta(r_i w_i\eta_i+r_i' C_i)
 -\beta^2 r_i(C_i-u_i\eta_i)\right]+O(q).\qquad\text{(5)}
$$

揺らぎに由来する二次項を落とすとこの式は得られない。

滑らかな係数と $P_i$ を掛けて足す限り、$C_i$ を $u_i^2+2u_i h_i+h_i h_{i+1}$ に替える誤差は $O(q)$。定数項のうち $\beta(\gamma u-rwu-r'u^2)$ は (1) から $\beta[c-(ru)'-wru]$ となる。(4) に $g=ru$ を入れると、$\beta c$ のほかに $\beta^2 r u h$ の重み付き和が出て (5) の一次項の一部と消える。残りの定数項と一次項は

$$
 \sum_i P_i[-\gamma w_i-\beta(r_i w_i+2r_i'u_i)h_i]
 =\sum_i P_i[-\gamma w_i-\beta(\gamma+J/\psi_i)h_i]=O(q).
$$

(3) と (4) に $g=\gamma+J/\psi$ を入れた式による。$\beta c$ は二つの符号で消える。従って各配置で一様に

$$
 (\gamma\partial_\theta+L)\Phi
 =-\sum_i W_i h_i h_{i+1}+O(q),\qquad
 W_i=\sum_{\beta=\pm\alpha}P_i^\beta(\beta^2 r_i+\beta r_i').\qquad\text{(6)}
$$

$|r'|\le A_{\max} r$ なので $c_3/N\le W_i\le c_4/N$。定常性から $\mathbb E\sum W_i h_i h_{i+1}=O(q)$。

## 隣接対を少し離れた二地点へ移す

$l=\lceil q^{-1/2}\rceil$、$B_i=\{i,\dots,i+l-1\}$、$H_i=l^{-1}\sum_{j\in B_i}h_j$ とする。共通の証明の (3),(7) を一様配置について使う。区間内の高々二交換で $i,i+1$ を指定の異なる二地点に移し、その選び方を平行移動すると、占有変数を移す期待値の誤差は $i$ 平均で $O(lq)$。ここで $NW_i$ は一様有界であり、交換に伴うその変化は $O(q)$ である。実際、一交換で中心化前の積み上げた占有は一つの弧で高々 $q$ 変わるだけである。さらに区間内で $u_i$ の変化は $O(lq)$。よって二地点を区間内で平均し、同じ点を二度選ぶ $O(1/l)$ の誤差も入れて

$$
 \mathbb E\sum W_i H_i^2=O(q+lq+1/l),\qquad
 \mathbb E\langle H_i^2\rangle_N=O(q^{1/2}).
$$

決定論的な滑らかな係数を掛けて $h_i$ を平均するときは、係数の変化 $O(lq)$ の誤差で $H_i$ に替えられる。その期待値は Cauchy–Schwarz により $O(q^{1/4})$。同じく $h_i h_{i+1}$ の滑らかな重み付き平均の期待値は上と同じ交換を使えば $O(q^{1/2})$ である。従って $S_N=\mathbb E\langle\nabla_q r_i C_i\rangle_N$ で $C_i$ を $u_i^2$ に替える誤差は $O(q^{1/4})$。角度も平均して (2) を得た。
