# 四地点二粒子で速度または振幅の端を切り落とす

[本問](question.md)の $N=4,\ M=2$ に対して、[配置の五変数](fourtwo.md)と同じ記号を使う。$Q=Q_{\rm edge},\ \delta=k/\omega,\ \tau=1/(2\delta),\ R=A/\sqrt2,\ z=\theta-\pi/4$ とする。$L=\tanh(R\cos z),\ K=-\tanh(R\sin z),\ ds=\delta H\,dz$、$d$ は $s$ での四分の一周期である。

$$
 \Lambda=\delta\int_{-\pi}^{\pi} e^{A\cos t}\,dt=2d .
$$

以下では振幅が小さい場合、波が速い場合、波が遅い場合を順に扱う。各条件は単独で十分である。

## $R\le 1/10$

$\|\cdot\|_\infty$ を以下の上界では省略する。$U=\|f\|_\infty=\|g\|_\infty$ とする。減衰率が一定の一次方程式の周期解は、外力の上限を減衰率で割った値以下。$0\le S\pm W\le2,\ |D|\le1$ より

$$
 U\le2R,\quad |D|\le R^2+RU,\quad |W|\le2RU,\quad
 |S-4/3|\le(2RU+2R^2\|D\|_\infty)/3 .
$$

これを $f$ の式に一度戻すと $U\le R(2/3+5.7R^2)\le0.73R$。従って

$$
 |D|\le1.74R^2,\quad |W|\le1.46R^2,\quad |S-4/3|\le0.50R^2.
$$

$L_0=R\cos z,\ K_0=-R\sin z,\ b=H/2$ と置く。$x^2+y^2=2R^2$ と双曲線余弦の級数から $0\le b-1\le0.51R^2$。$|L-L_0|,|K-K_0|\le R^3/3$。よって

$$
 (1+\tau\partial_z)f=2L_0/3+E,\qquad
 E=L(S+W-4/3)/2+KD+\tfrac23(L-L_0)+(b-1)[-f+L(S+W)/2+KD]
$$

で $|E|\le 4R^3$ である。一次近似とそれから計算した流量は

$$
 f_0=\tfrac23R\frac{\cos z+\tau\sin z}{1+\tau^2},\qquad
 Q_0=-\frac{\pi R^2}{3(1+\tau^2)}.
$$

$\tau\le1$ では $2Q=-\oint h\,df,\ h=K(1-w)$ を使う。$w_*=(L^2-K^2)/(2-L^2-K^2)$ は各象限で単調で $|w_*|\le R^2/1.99$。$w$ は $\int\lambda\,ds$ の時計で $w_*$ の未来向きの指数平均なので、全変動も最大絶対値も増えない。$\mathrm{TV}(K-K_0)\le4R^3/3$ は $a-\tanh a$ の単調性から従う。従って

$$
 \mathrm{TV}(h-K_0)\le4R^3/3+(4+8)R^3/1.99\le8R^3 .
$$

部分積分と $\|f-f_0\|_\infty\le4R^3$ から

$$
 |2(Q-Q_0)|\le 4R\cdot4R^3+8R^3 U\le22R^4<2|Q_0|.
$$

$\tau\ge1$ では角度の一周平均による $L^2$ ノルムを使う。$f,f-f_0,W$ は平均零。各非零 Fourier モードで $|(1+in\tau)^{-1}|\le1/\tau$ なので

$$
 \|f-f_0\|_2\le4R^3/\tau,\qquad
 \|f\|_2\le(\sqrt2/3+0.04)R/\tau\le0.52R/\tau .
$$

さらに $\|W\|_2\le\|\partial_z W\|_2=\|b(-W+Lf-Kg)\|_2/\tau\le9R^2/\tau$。回転対称性から

$$
 4Q=\tau^{-1}\oint b(2Kf-LKW)\,dz .
$$

$4Q_0$ は $b=1,K=K_0,f=f_0,W=0$ を代入した値にも等しい。$|bK-K_0|\le0.85R^3$ を用いると

$$
 \tfrac4{2\pi}|Q-Q_0|\le[2\cdot0.85\cdot0.52+8+1.006\cdot9]R^4/\tau^2
 <20R^4/\tau^2< R^2/(3\tau^2)\le \tfrac4{2\pi}|Q_0| .
$$

## $\Lambda\le 1/10$

$-\pi/2\le z\le0$ の区間で $\ell=\int L\,ds=\int K\,ds$ とする。時計の反射対称性と回転対称性により連続する各象限で $|L|,|K|$ の積分はともに $\ell\le d$。$a(s+T)=-a(s)$ なら $\|a\|_\infty\le\frac12\int_0^T|a'|\,ds$。$f$ で $T=2d$、$W,D$ で $T=d$ として

$$
\begin{aligned}
 U&\le dU+2\ell\le 2.11\ell,\\
 \|W\|_\infty&\le d\|W\|_\infty/2+\ell U\le2.17\ell^2,\\
 \|D\|_\infty&\le d\|D\|_\infty+\ell U+\ell\le1.17\ell,\\
 \|S-4/3\|_\infty&\le(2U+2\|D\|_\infty)/3\le2.2\ell .
\end{aligned}
$$

$F'=L,\ F(s+2d)=-F(s)$ とする。$z=-\pi/2,0$ での $F$ は順に $-\ell,0$。この象限では $K$ が減少し $L$ が増加するため、$\int K(t)\int_t^d L(u)\,du\,dt\ge\ell^2/2$ である。ここだけ $s$ の原点を象限の始点に取った。二重積分の三角形とその転置を比較すればよい。反射、半周期の対称性を使うと $-\oint KF\,ds\ge2\ell^2$。また

$$
 \|f-2F/3\|_\infty\le dU+\ell\|S-4/3+W\|_\infty/2+\ell\|D\|_\infty\le4.6d\ell .
$$

よって $4Q=\oint(2Kf-LKW)ds\le(-8/3+8\cdot4.6d+4\cdot2.17d)\ell^2<0$。

## $\delta\ge64\max(1,A)$

率を固定した六配置の生成行列を $k$ で割る。その負の非零固有値の絶対値は全て 1 を超える。実際、五変数の式の同次部分の行列を $B_0$ とすれば、確率の和を固定した差の空間ではこの生成行列の転置は $HB_0$ と同じ固有値を持つ。$u=X-1,\ v=Y-1$ とすると

$$
\begin{aligned}
 \det(-HB_0-I)={}&32u^3v^2+16u^3v+32u^2v^3+80u^2v^2+64u^2v+8u^2\\
 &+16uv^3+64uv^2+84uv+20u+8v^2+20v+15>0.
\end{aligned}
$$

展開には $LK=(X-Y)/H,\ L^2+K^2=2-4(1+XY)/H^2$ が使える。可逆性から固有値は実数であり、$A=0$ では $-2,-2,-2,-4,-6$。従って連続性から主張が従う。

瞬時平衡 $\pi$ の規格化前の対数重みは $0,0,\pm(x+y),\pm(x-y)$。角度微分の絶対値が $\sqrt2 A$ 以下なので $\|(\log\pi)'\|_\infty\le2\sqrt2 A,\ \|(\log\pi)'\|_{L^2(\pi)}\le\sqrt2 A$。ここから[二乗誤差の最大値での評価](strong.md)の外力を Cauchy–Schwarz で抑えると

$$
 \|p-\pi\|_1\le\sqrt2 A/(\delta-\sqrt2 A).
$$

$w_*=[\cosh(x+y)-\cosh(x-y)]/[2+\cosh(x+y)+\cosh(x-y)]$ は絶対値 1 以下の変数の Gibbs 平均と書ける。従って共分散から $|\partial_z w_*|\le\sqrt2 A$。$\lambda H=4(1+XY)/H\ge4$ より $\|w-w_*\|_\infty\le\sqrt2 A/(4\delta)$。$\kappa=\tanh R$ とすれば $\mathrm{TV}(K(1-w))\le16\kappa$。また[平衡での単調性](fourtwo.md)から $\mathrm{TV}(f_*)\le4$。$Q_*=-\frac12\oint K(1-w_*)df_*$ と置き、$f-f_*$ の項で部分積分すると

$$
 |Q-Q_*|\le 8\kappa\frac{\sqrt2 A}{\delta-\sqrt2 A}+\frac{\kappa\sqrt2 A}{2\delta}.
$$

$z\in[\pi/4,3\pi/4]$ とその半周期移動では $1-w_*\ge1,\ |K|\ge\tanh(A/2)$。他の部分でも $K\,df_*\ge0$。従って

$$
 -Q_*\ge2\tanh(A/2)\frac{\sinh A}{1+2\cosh A}
 =\frac{2\cosh A-2}{1+2\cosh A}\ge\frac{A^2}{3+A^2}.
$$

仮定の $\delta$ なら誤差は $0.20\min(A^2,1)$ 以下であり、$Q<0$ が従う。
