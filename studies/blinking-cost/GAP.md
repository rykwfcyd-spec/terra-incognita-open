# 解析的下限と真の下限の間にも正の差がある

[一滞在の評価](PROOF.md)を極限について強める。状態数に一様な正の差を証明するには、各有限模型での厳密性だけでは足りない。以下の見積もりは差の存在の証明を優先したもので、数値的な幅の改善は小さい。

## 等号に近いと入口・出口が二群に分かれる

本編の記号を使い、$`a=1+b,\ d=1-b,\ L=\log(a/d)`$、

```math
 C_0=4\varphi(b)+2k,\qquad D=(\mathcal C-C_0)/4
```

とおく。$`\Delta=\mathbb E_t\varphi(z)-\varphi(b)`$ とする。$`R\le k`$ なら $`J\ge k/2`$ より $`\Delta\le D`$。$`R>k`$ なら $`\Delta\ge R-k,\ J\ge k/2-(R-k)/4`$ なので、どちらでも $`\Delta\le4D/3`$。

$`w_i=\sqrt{1-z_i^2}`$、$`\psi(w)=\varphi(\sqrt{1-w^2})`$ とする。$`\psi'(c)=-1/c-c\mathrm{atanh}(b)/b\le-2`$、$`\psi''\ge2/3`$。後者は本編の二階微分をべき級数に展開すれば従う。$`\mathbb E_t w\le c`$ と合わせ

```math
 2(c-\mathbb E_t w)+\tfrac13\mathbb E_t(w-c)^2\le\Delta,\qquad
 \sum_i\mu_i(t_i w_i/\mu_i-c)^2=2c(c-\mathbb E_t w).
```

二つ目の等式には初期密度 $`f(0)=c^2`$ を使った。これから

```math
 \|t-\mu\|_1\le (2+2\sqrt{c/3})\sqrt D/c,\qquad
 \mathbb E_t\big||z|-b\big|\le 2(1+c)\sqrt D/b .
```

後者には $`\big||z|-b\big|\le |w-c|(1+c)/b`$ を用いた。$`\xi_i`$ を $`z_i\ge0`$ で $`+1`$、残りは $`-1`$ とし、$`I_\pm`$ は各群の指示列とする。成分ごとの積を用いて

```math
 \max\{\|p-\mu(1+b\xi)\|_1,\|q-\mu(1-b\xi)\|_1\}
 \le T_b\sqrt D,\quad
 T_b=\frac{a(2+2\sqrt{c/3})}c+\frac{2(1+c)}b. \qquad\text{(1)}
```

従って費用を $`C_0`$ 近くまで下げようとすると、暗い占有時間で測った入口と出口の重みはほぼ二通りになる。

## 有限の観測率で内部流を測る

率 $`\nu>0`$ の独立な Poisson 観測を一滞在に施し、時刻を消して状態列だけを残す。$`P=\nu(\nu I-Q)^{-1}`$ とする。空列も含めた一滞在あたりの期待流量は、入口が $`pP`$、内部が $`\nu\mu_iP_{ij}`$、出口が $`\mu_i(Py)_i`$。これは期待観測回数が $`\nu\mu_i`$、吸収確率が $`Py/\nu`$ であることによる。経路の相対エントロピーは観測で増えず、空列は寄与しない。

$`*`$ から $`+`$、$`+`$ から $`-`$、$`-`$ から $`*`$ の三方向にこれらの流量を足したものを $`X`$、反対方向を $`Y`$ とする。経路が Markov 鎖である段階で流量表示にし、その後で群ごとに対数和不等式を使えば

```math
 \mathcal C\ge (X-Y)\log(X/Y)
 \ge (L+1-d/a)X+(-L+1-a/d)Y . \qquad\text{(2)}
```

最後は比 $`a/d`$ での接平面。

ここで、二つの行と二つの列を

```math
 D_+=(p-d\mu)/(2b),\quad D_-=(a\mu-p)/(2b),\qquad
 H_+=(a\mathbf1-y)/(2b),\quad H_-=(y-d\mathbf1)/(2b)
```

とする。負の成分も許す。$`\mu I_\pm`$ を群ごとに制限した行の略記とすると、(1) より

```math
 \|D_\pm-\mu I_\pm\|_1\le e,\qquad
 \sum_i\mu_i|H_{\pm,i}-I_{\pm,i}|\le e,\qquad
 e=T_b\sqrt D/(2b).
```

流量に現れる $`\mu I_\pm`$ と $`I_\pm`$ をそれぞれ $`D_\pm`$ と $`H_\pm`$ で置き換える。置換後の流量は三状態環における観測流量に厳密に等しい。実際、置換後の全項は次の四つだけで計算できる。

```math
 pP\mathbf1=r_\nu,\quad \mu P y=r_\nu,\quad
 \mu P\mathbf1=1-r_\nu/\nu,\quad pP y=\nu(1-r_\nu),\quad
 r_\nu=1-\hat f(\nu).
```

これらは $`P\mathbf1=\mathbf1-Py/\nu,\ \mu P=\mu-pP/\nu`$ から従う。三状態環では $`D_\pm=\mu I_\pm,\ H_\pm=I_\pm`$ なので比較先が定まる。

置換の誤差は $`pP\le\nu\mu,\ Py\le\nu\mathbf1,\ \mu P\le\mu`$ によって抑えられる。入口と出口の各辺は $`\nu e`$ 以下。内部辺は例えば

```math
 |\nu(\mu I_+)P I_- - \nu D_+ P H_-|
 \le\nu e\left(1+\frac{\nu+a}{2b}\right).
```

従って $`X,Y`$ は各々、環に対する値から高々 $`\nu e[3+(\nu+a)/(2b)]`$ だけずれる。

## 極限でも消えない差

環では $`\Omega=(\nu+2)^2-ad`$ として $`P`$ の二行が $`\nu(\nu+2,a)/\Omega`$ と $`\nu(d,\nu+2)/\Omega`$。従って比較先の値は

```math
 X_0=\frac{\nu(3a\nu+4a+2d^2)}{2\Omega},\qquad
 Y_0=\frac{\nu(3d\nu+4d+2a^2)}{2\Omega}.
```

次を置く。

```math
 G_\nu=(L+1-d/a)X_0+(-L+1-a/d)Y_0-C_0,\qquad
 K_\nu=(2L+a/d-d/a)\frac{\nu T_b}{2b}\left(3+\frac{\nu+a}{2b}\right).
```

$`\nu\to\infty`$ で $`G_\nu\to 3bL-C_0=2b(\mathrm{atanh}b-b)>0`$。従って $`G_\nu>0`$ となる有限の $`\nu`$ を選べる。これを固定して (2) を使うと $`4D+K_\nu\sqrt D\ge G_\nu`$。状態数に関係なく

```math
 \boxed{\displaystyle V\ge C_0+
 4\left(\frac{2G_\nu}{K_\nu+\sqrt{K_\nu^2+16G_\nu}}\right)^2>C_0 .}
```

観測率を先に固定する順序が重要である。各模型に応じて観測率を無限大へ送ると、誤差係数も大きくなり、この一様な差は出ない。
