# 大きな環で速い波の流量を一様に求める

記号と仮定は[共通の証明](large-ring.md)に従う。$0<A\le A_{\max}$ とし、$N\to\infty,\ \gamma\to\infty$ のとき

$$
 \gamma S_N=-2b\langle(r')^2\rangle+
 O_{A_{\max}}(A^2(q+\gamma^{-1/2})),\qquad
 b=\frac{M(M-1)(N-M)}{N(N-1)(N-2)} .\qquad\text{(1)}
$$

$m$ が零と 1 から離れていれば $b$ は正の下限を持つ。$\langle(r')^2\rangle\ge A^2 e^{-2A_{\max}}/2$ なので、振幅が零に近づいても十分大きな $N,\gamma$ で符号は厳密に負。

## 離れた対を補助的に使う

$R(x)=q^{-1}\int_0^q(r(x+u)-1)du$ とする。$R'=\nabla_q r$ であり、$R$ と必要な各階微分は $O(A)$。$1\le l<N/2$ について

$$
 F_l(\eta,\theta)=\frac1{Nl}\sum_i\sum_{d=1}^l R_i\eta_i\eta_{i+d}.
$$

$F_l'$ は $R$ を $R'$ に替えたもの。定常性から $\gamma\mathbb E F_l'=\mathbb E L F_l$ であり、$S_N=\mathbb E F_1'$。

一様配置を比較分布として、交換 $a,b$ による任意の有界量 $V$ の期待値の差は $C\|V\|_\infty d_{ab}(\theta)$ 以下。これは平方根の差と和に分解するだけで得られる。$i+1$ と $i+d$ を交換して $i$ で平均し、共通の証明の (3),(7) から

$$
 \gamma|\mathbb E(F_l'-F_1')|\le C A^2 lq . \qquad\text{(2)}
$$

## 平均した対への生成行列の作用

$\delta_i F_l=(\eta_{i+1}-\eta_i)H_i$ であり、$H_i$ は両端以外の占有変数の一次式。その係数の絶対値の和は

$$
 \frac{C A}N(q+1/l)
$$

以下である。一方の端で始まる対と他方の端で始まる対では、相手が共通なら $R_i-R_{i+1}$ が残る。相手が共通でないのは端の項だけである。二地点が対の後ろ側にある場合は共通項がそのまま消える。両端を同時に含む対は交換で変わらない。

$L$ の各辺を対称部と残りに分ける。対称部は $q^{-2}(r_i+r_{i+1})\delta_i/2$、残りは $q^{-2}(r_i-r_{i+1})(\eta_i-\eta_{i+1})\delta_i/2$ である。

対称部の一様配置平均は零。$\delta_i F_l$ は交換で符号が逆になるので、実際の期待値の絶対値は交換の評価により、全辺を足して

$$
 C q^{-2} A(q+1/l)d\le C A^2(1+1/(lq))/\gamma
$$

となる。残りの部分は $\big(q+1/l\big) A^2/(Nq)$ の定数倍までの係数和を持つ各辺の三次以下の多項式。各単項式は高々三地点の占有だけを見る。異なる地点の組を一様な別の組へ移すには高々三回の交換で足りる。各交換の期待値の差は $CNd_\theta$ で抑えられ、移す先を全て平均すれば固定粒子数の一様配置での値になる。従って残りの部分の一様配置平均からの差も全辺で $C A^3(1+1/(lq))/\gamma$ 以下。$A\le A_{\max}$ より

$$
 \mathbb E L F_l=\mathbb E_{\pi^0} L F_l+
 O\!\left(A^2(1+1/(lq))/\gamma\right). \qquad\text{(3)}
$$

$\mathbb E_{\pi^0}$ は位相も一様に平均する。

## 主項

異なる地点 $i,j$ に対し

$$
 E_{\pi^0} L(\eta_i\eta_j)=b(\Delta_q r_i+\Delta_q r_j).
$$

片方の占有を変え他方を占有のままにする各辺に、指定した二占有一空きの確率 $b$ が現れる。両地点が隣接しても内部の辺の二つの差は対消滅する。従って

$$
 \mathbb E_{\pi^0} L F_l
 = b\left\langle R(x)\left(\Delta_q r(x)+
 \frac1l\sum_{d=1}^l\Delta_q r(x+dq)\right)\right\rangle
 =-2b\langle(r')^2\rangle+O(A^2 l q).
$$

最後に $\langle(r-1) r''\rangle=-\langle(r')^2\rangle$ を用いた。$l=\lceil1/(q\sqrt\gamma)\rceil$ とすれば極限で $l<N/2$ を満たす。(2),(3) から (1) を得る。隣接対に直接 $L$ を作用させて見積もると生じる $1/(q\gamma)$ の誤差は、この平均操作で回避できる。
