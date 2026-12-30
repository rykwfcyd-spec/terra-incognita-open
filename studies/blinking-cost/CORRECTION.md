# 小さな補正を有限の双方向過程に変える

[明滅の本問](PROOF.md)の補題。ここでのコストは一回の暗い滞在中の離散経路と、それを逆順にした経路との相対エントロピー。開始点と終了点も含む。対数は自然対数。

## 補題

非負整数の確率分布が

```math
w_n=D u^n(1+\ell L^n z),\qquad
D>0,\quad 0\lt u<1,\quad
\|L\|_\infty\le\rho<1,\quad
\|\ell\|_1\le1,\quad \|z\|_\infty\le B,\quad B\ge1
```

と書け、全ての $`n`$ で $`1+\ell L^n z\ge\eta`$、$`0<\eta\le1`$ とする。$`L`$ は実 $`m`$ 次正方行列で、ノルムは絶対行和の最大値。$`\ell`$ は行、$`z`$ は列。$`N_*\ge\sum n w_n`$ を与える。

```math
H=\frac{D(1+2B)}{1-u},\qquad
\beta=\frac{\eta(1-\rho)}{64(1+B)(1+H)}.
```

このとき有限の過渡行列 $`R`$ と初期分布 $`\alpha`$ があり、$`a=\mathbf1-R\mathbf1`$ として $`w_n=\alpha R^n a`$。全状態で入口と出口が正、内部の遷移の台も双方向にできる。コストは次を超えない。

```math
\mathcal B(D,u,\rho,B,\eta,N_*)=
 \log\frac{2(1+2B)}{\eta}
 +\log\frac1{\beta(1-u)}
 +N_*\left(\log\frac2\beta+\log\frac1u\right)
 +\frac{\log(1/u)}{1-u}+1.
```

状態数自体は大きくてよい。大切なのは、この上界に $`m`$ が入らないこと。

## 収縮する軌道の手前を往復可能にする

確率の総和から $`H\ge1`$。$`t=(1+\rho)/2`$ とし、

```math
T_0=I,\quad T_1=(L-\beta I)/(1-\beta),\qquad
T_{i+1}=(LT_i-\beta T_{i-1})/(1-\beta)
```

とおく。$`(\rho+\beta/t)/(1-\beta)\le t`$ なので帰納的に $`\|T_i\|_\infty\le t^i`$。また初回も含め $`\|T_{i+1}-LT_i\|_\infty\le4\beta`$。差の漸化式を足せば

```math
\|T_i-L^i\|_\infty\le4\beta/(1-\rho).
```

整数 $`J\ge2`$ を十分大きくとり、$`2Bt^J\le1/8`$ とする。後で期待費用からもう一つの条件を課す。状態は $`0,\ldots,J`$ と、立方体の頂点 $`z_s\in\{-1/2,1/2\}^m`$ に対応する $`M=2^m`$ 個。明状態はこれらの外に置く。補助分布を

```math
\pi_0=1-\beta,\qquad
\pi_i=\beta(1-u)u^{i-1}\quad(1\le i\le J),\qquad
\pi_s=\beta u^J/M
```

とする。$`G=\sum_{i=0}^J\pi_i T_i`$ は $`\|G-I\|_\infty\le2\beta`$。したがって $`z_0=G^{-1}z`$ があり、$`\|z_0\|_\infty\le2B,\ \|z_0-z\|_\infty\le4\beta B`$。$`z_i=T_i z_0`$ を $`J+1`$ まで定義する。最後は補助点。立方体の平均は原点なので全状態の $`\pi`$ 加重平均は $`z`$。列上では

```math
\|z_i-L^i z\|_\infty\le4\beta B+4\beta B/(1-\rho)\le\eta/2.
```

従って頂点も含め全状態で $`\eta/2\le 1+\ell z_i\le1+2B`$。

次状態の点の条件付き平均を $`Lz_i`$ とする確率行列 $`P`$ を作る。

- $`0`$ 行では確率 $`\beta`$ で留まり、残りで $`1`$ へ進む。
- $`1`$ から $`J-1`$ の各行では確率 $`\beta`$ で一つ戻り、残りで一つ進む。
- $`J`$ 行では確率 $`\beta`$ で一つ戻り、残りを平均 $`z_{J+1}`$ の頂点分布にする。
- 頂点 $`s`$ では確率 $`\beta`$ で $`J`$ へ移り、残りを平均 $`(Lz_s-\beta z_J)/(1-\beta)`$ の頂点分布にする。

最後二つの平均は最大ノルムが $`(1-\beta)/2`$ 以下。実際、後者は $`(\rho/2+\beta/8)/(1-\beta)`$ 以下である。各分布の $`\beta`$ を頂点一様分布に割き、残りは指定平均を $`1-\beta`$ で割った点を平均とする独立な二点分布の積にできる。各頂点への正の遷移確率は $`\beta/(2M)`$ 以上。前半の行の平均は $`T_i`$ の漸化式そのものである。

## 終点での重みを吸収確率に変換する

$`d_i=D(1+\ell z_i)`$、$`h=(I-uP)^{-1}d`$ とおく。$`0<D\eta/[2(1-u)]\le h_i\le H`$。次の変換で経路の重みが望む形になる。

```math
\alpha_i=\pi_i h_i,\qquad R_{ij}=uP_{ij}h_j/h_i,\qquad a_i=d_i/h_i.
```

$`R\mathbf1+a=\mathbf1`$ で、$`R`$ は $`uP`$ に相似。状態列 $`i_0,\ldots,i_n`$ の確率は

```math
\pi_{i_0}u^n P_{i_0 i_1}\cdots P_{i_{n-1}i_n} d_{i_n}.
```

条件付き平均を反復すると長さ別の総和は $`D u^n(1+\ell L^n z)=w_n`$。全て足せば $`\alpha\mathbf1=1`$ も分かる。

## 頂点が多くても期待費用を抑える

列上の番号を位置とし、頂点は全て位置 $`J+1`$ と数える。初期位置を $`I_0`$、一度でも頂点に触れる事象を $`C`$ と書く。終点位置は $`I_0+n`$ 以下。したがって

```math
-\log\pi_{i_n}\le\log\frac1{\beta(1-u)}
 +(I_0+n)\log(1/u)+\mathbf1_C\log M.
```

初期法則 $`\alpha`$ では $`\mathbb E I_0\le H\beta/(1-u)\le1/(1-u)`$。経路確率の順逆比の対数では、終端重みの寄与は $`\log[2(1+2B)/\eta]`$ 以下、$`\log\pi_{i_0}\le0`$。遷移の寄与は $`n\log(2/\beta)+n\mathbf1_C\log M`$ 以下。

$`C`$ には $`I_0+n\ge J+1`$ が必要である。先の経路確率で $`d_{i_n}`$ を上から押さえ、$`\pi`$ の裾を使うと

```math
\log M\,\mathbb E[(n+1)\mathbf1_C]\le
D(1+2B)\log M
 \sum_{n\ge0}(n+1)u^n\min(1,u^{J-n}).
```

和は $`u^J(J+1)(J+2)/2+\sum_{n>J}(n+1)u^n`$ で、固定した $`m,u`$ に対し零へ行く。右辺全体が $`1`$ より小さくなるまで $`J`$ を大きくすればよい。必要な二条件はともに有限手順で満たせる。以上を足すと主張した $`\mathcal B`$ を得る。
