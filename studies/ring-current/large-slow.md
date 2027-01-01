# 大きな環の低速側と小振幅側

[共通の証明](large-ring.md)の記号と仮定を使う。特に $m$ は零と 1 から離れている。$N\to\infty$ とする。

## $\gamma\to0$ で振幅も動かす場合

[二次式の補題](large-quadratic.md)で $\pi=\pi^*$ とし、$u_i=z_\theta/(r_i+z_\theta)$ とする。

$$
 a_i=\frac{1}{(1-u_i)(1-u_{i+1})},\qquad
 B_i=\frac{a_i}{\langle a\rangle_N}.
$$

瞬間流 $j_i$ を $h_i=\eta_i-u_i$ で展開する。定数項は零で、$a_i$ を掛けた一次項は

$$
 \frac{r_i h_i}{(1-u_i)^2}-
 \frac{r_{i+1} h_{i+1}}{(1-u_{i+1})^2}
$$

となる。従って任意の配置で

$$
 \langle B_i j_i/q\rangle_N=\langle B_i\nabla_q r_i\,h_i h_{i+1}\rangle_N .
$$

瞬時平衡の下では各辺の平均流が零。共通の証明の (8) と二次式の補題を $w_i=B_i\nabla_q r_i/A,\ e_N=A\gamma$ に用いれば

$$
 \mathbb E\langle B_i j_i/q\rangle_N=o(A^2\gamma). \qquad\text{(1)}
$$

### 重みなしの流れへの変換

各位相で $\nabla_q\phi_i=B_i-1,\ \langle\phi\rangle_N=0$ を解く。右辺の和は零で解は一意、位相について滑らかで周期的である。$\dot\phi_i=\partial_\theta\phi_i$ とする。定常性を $\langle\phi_i\eta_i\rangle_N$ に適用して (1) を使うと

$$
 \frac{S_N}{\gamma}=\mathbb E\langle\dot\phi_i\eta_i\rangle_N+o(A^2). \qquad\text{(2)}
$$

連続な重みを

$$
 u(x)=\frac{z}{r(x)+z},\qquad \langle u\rangle=m,\qquad
 B(x)=\frac{(1-u(x))^{-2}}{\langle(1-u)^{-2}\rangle}
$$

と定める。次の一様評価が使える。

$$
 u_i=u(x_i)+O(Aq),\qquad
 \dot\phi_i=1-B(x_i)+O(Aq). \qquad\text{(3)}
$$

実際、$z,z_\theta$ は正の共通のコンパクト区間にある。$u$ の各正階空間微分は $O(A)$ であり、円周平均と格子平均の差は一次微分の上限の $q$ 倍以下。平均を指定する方程式の $z$ 微分は正の下限を持つため $z_\theta-z=O(Aq)$。同じ方程式を $\theta$ で微分し、固定 $z_\theta$ での空間微分の円周平均が零であることを使うと $\partial_\theta z_\theta=O(Aq)$ も得る。この二つの評価から $\partial_\theta B_i=-B'(x_i)+O(Aq)$。よって $\dot\phi_i$ と $1-B(x_i)$ の差はその前進差分と格子平均の双方が $O(Aq)$ であり、(3) が従う。

$\dot\phi_i=O(A)$ だから (2) の期待値を瞬時平衡で置き換える誤差は共通の証明の (4),(8) より $O(A^2\gamma)$。$\langle\dot\phi\rangle_N=0$ により占有確率から $m$ を引ける。[二次式の補題](large-quadratic.md)の (2) により平衡の占有確率は $u(x_i)+O(Aq)$ で、$u(x_i)-m=O(A)$。従って

$$
 \frac{S_N}{\gamma}
 =\left\langle(1-B)(u-m)\right\rangle+o(A^2)
 =-\frac{\mathrm{Cov}(u,(1-u)^{-2})}
 {\langle(1-u)^{-2}\rangle}+o(A^2). \qquad\text{(4)}
$$

共分散は一様な角度に関するもの。$u$ は非定数で $(1-u)^{-2}$ はその厳密な増加関数。さらに $u$ は零と 1 から一様に離れるため、$u$ を $\cos x$ の関数と見たときの微分の絶対値は $A u(1-u)\ge cA$。二つの独立な角度の差を用いる分散の公式から $\mathrm{Var}(u)\ge c' A^2$、共分散も $A^2$ の正の定数倍以上である。(4) は振幅が零に近づく場合にも厳密な負の符号を与える。

## $A\to0$ で $\gamma$ が正のコンパクト区間にある場合

今度は一様配置 $\pi^0$ を使い、$h_i=\eta_i-m$ とする。共通の証明の (7) から $Nd=O(A)$。$\phi(x)$ として $\cos x,\sin x$ を考える。共通の証明の (2) を一様配置からの差で整理すると

$$
 \gamma\mathbb E\langle\phi_i' h_i\rangle_N
 =\mathbb E\langle\phi_i'' h_i\rangle_N+
 A m(1-m)\langle\cos x\,\phi''(x)\rangle+o(A).\qquad\text{(5)}
$$

具体的には、$r-1$ が付く項と $\nabla_q r$ が付く項を一様配置の期待値に替える誤差は共通の証明の (4) で $O(A^2)$。一様配置での単点平均は $m$、二点平均は $M(M-1)/(N(N-1))$。差分の部分積分でその差に $\langle r\Delta_q\phi\rangle$ を掛ける形になる。$\Delta_q\phi$ を $\phi''$ に替える際、$h_i$ が付く項の誤差も (4) で $O(Aq^2)$ である。

$\phi$ 二つの連立式を解くと

$$
 \mathbb E\langle(\sin x_i) h_i\rangle_N
 =\frac{A m(1-m)\gamma}{2(1+\gamma^2)}+o(A).
$$

$S_N$ の式に $C_i=m^2+m(h_i+h_{i+1})+h_i h_{i+1}$ を入れる。定数項は消える。二次項は比較分布での平均が零であり、$w_i=\nabla_q r_i/A,\ e_N=A$ とした二次式の補題から $o(A^2)$。一次項では $\nabla_q r_i+\nabla_q r_{i-1}=-2A\sin x_i+O(A^2+Aq^2)$ で、誤差の寄与は再び (4) によって $o(A^2)$。以上より

$$
 S_N=-\frac{A^2 m^2(1-m)\gamma}{1+\gamma^2}+o(A^2)<0
$$

が十分大きな $N$ で従う。この式は[固定した環での弱駆動展開](identities.md)と整合する。ここでは展開の有効半径が環の大きさによらないという仮定を置いていない。
