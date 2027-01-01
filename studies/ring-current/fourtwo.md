# 四地点二粒子の全流量を一つの偏りで表す

[本問](question.md)。$N=4,M=2$ とする。時刻 $\theta=\omega t$ とし、$x=A\cos\theta,\ y=A\sin\theta$、$X=\cosh x,\ Y=\cosh y,\ H=X+Y$。$ds=kH\,dt$ により時計を替え、四分の一周期を $d$ とする。以下の微分は $s$ による。

偶数の地点 $0,2$ に符号 $u=+1,-1$、奇数の地点 $1,3$ に符号 $v=+1,-1$ を振る。偶数二点を占有する確率を $B$、奇数二点なら $C$、偶奇一点ずつなら各 $p_{uv}$ と書く。

$$
 H p_{uv}'=e^{-ux}B+e^{-vy}C-(e^{ux}+e^{vy})p_{uv},\quad
 H B'=\sum_{u,v}e^{vy}p_{uv}-4XB,\quad
 H C'=\sum_{u,v}e^{ux}p_{uv}-4YC .
$$

$$
 L=\tanh((x+y)/2),\quad K=\tanh((x-y)/2),\quad
 L(s+d)=K(s),\quad K(s+d)=-L(s).
$$

$D=B-C,\ S=1+B+C,\ W=\sum uv p_{uv}$,
$f=p_{--}-p_{++},\ g=p_{-+}-p_{+-}$ と定義すると $g(s)=f(s+d),\ W(s+d)=-W(s),\ D(s+d)=-D(s)$。$(X-Y)/H=LK$ に注意して上の式を足し引きすれば

$$
\begin{aligned}
 f'&=-f+L(S+W)/2+KD,\\
 g'&=-g+K(S-W)/2+LD,\\
 W'&=-W+Lf-Kg,\\
 D'&=-2D-LKS+Kf+Lg,\\
 S'&=4-3S-Lf-Kg-2LKD.
\end{aligned}
$$

各隣接配置 $uv$ の右向き流は $uv(e^{vy}-e^{ux})/H$。全辺の和を $j$ とすると

$$
 j=Kf-Lg-LKW=-K f'+L g'-(L^2-K^2)D,\qquad
 D'=-(2-L^2-K^2)D-K f'-L g'.
$$

$\lambda=2-L^2-K^2$ とし、$-w'+\lambda w=L^2-K^2$ の周期解を取る。未来の $(L^2-K^2)/\lambda$ の正の重み付き平均なので $|w|<1$。さらに $w(s+d)=-w(s)$。$D$ の式に掛けて部分積分し、四分の一周期の対称性を使うと

$$
 4 Q_{\rm edge}=\oint j\, ds=-2\oint K(1-w) f'\, ds.
$$

この恒等式で $w$ は率から決まる。$1-w$ の正値性だけでは $K f'$ が変号する可能性を除けない。

## 低速側での符号

$\nu=\omega/k\downarrow0$、$A>0$ は固定とする。$R=A/\sqrt2,\ z=\theta-\pi/4,\ u=2R\cos z,\ v=-2R\sin z$ とおく。瞬時平衡では

$$
 f_*=\frac{\sinh u}{1+\cosh u+\cosh v}.
$$

$\partial_z f_*$ の分子は

$$
 v[1+(1+\cosh v)\cosh u]+u\sinh u\sinh v
$$

である。従って $K=\tanh(v/2)$ と同符号で、$v\ne0$ のとき厳密である。

周期解で $f=f_*+O_A(\nu)$ であることは[静的な緩和速度の評価](strong.md)から従う。$w_*=(L^2-K^2)/\lambda$ とすると $w=w_*+O_A(\nu)$。実際、$w-w_*$ の逆時間の正の減衰率は $\lambda$、外力は $w_*'$ であり、後者は $s$ に関する微分なので $O_A(\nu)$。これを元の式に戻すと $dw/dz$ は有界。積分 $\oint K(1-w)df$ で一度部分積分して $f$ を $f_*$ に替え、再び部分積分してから $w$ を $w_*$ に替えれば

$$
 Q_{\rm edge}=-\tfrac12\oint K(1-w_*)\partial_z f_*\,dz+O_A(\nu)<0
$$

が十分小さい $\nu$ で成立する。

## 配置確率同士の面積に関する別の恒等式

$f,g$ の方程式を交差させ、$W,D$ の式を使うと

$$
 S j=2(fg'-gf')+W D'-2D W'.
$$

$W,D$ を省くと右辺が $f,g$ の符号付き面積だけになる。しかし実際には残る項と $1/S$ の時間変化があるので、それでは向きが決まらない。

## 全速度の判定

[振幅・速度の端の解析評価](four-bounds.md)、[大振幅の明示境界](four-strong.md)、[残る閉領域の誤差保証付き証明](four-cert.md)を合わせると、四地点二粒子は正の全パラメータで $Q_{\rm edge}<0$ となる。
