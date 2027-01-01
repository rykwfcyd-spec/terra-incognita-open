# 振幅が有界で粒子と空きの比率が正なら、大きな環で全速度の向きを決められる

[本問](question.md)について得た結論は次である。

任意の $A_{\max}<\infty,\ 0<m_0<1/2$ に対し、ある $N_0$ が存在し、

$$
 N\ge N_0,\qquad m_0\le M/N\le 1-m_0,\qquad
 0<A\le A_{\max},\qquad k,\omega>0
 \quad\Longrightarrow\quad Q_{\rm edge}<0 .
$$

速度は環の大きさに応じて任意に選んでよい。振幅が零に近づく場合も含む。$N_0$ の具体値は与えていない。

証明を分けて記す。ここでは有限環の交換の評価を作り、続く各節で極限を求める。

- [速い波](large-fast.md)では、隣接対を少し離れた対まで平均してから時間発展の式を使う。
- [遅い波と小さな振幅](large-slow.md)では、配置確率全体が平衡に近いと仮定せず、必要な二次式に限って誤差を評価する。[二次式の補題](large-quadratic.md)を使う。
- [中間の速度と振幅](large-profile.md)では、占有数を積み上げた変数の指数関数を用いて、有限環の流れと微分方程式の解の差を抑える。

排他過程で局所平均を用いる一般的な考え方には [Kipnis と Landim の教科書](https://link.springer.com/book/10.1007/978-3-662-03752-2) がある。以下では外部の流体力学極限定理や、粒子間の独立性は仮定しない。

## 動く座標での定常性

$q=2\pi/N,\ m=M/N,\ s=k q^2 t,\ \gamma=\omega/(k q^2)$ とし、$\theta=\gamma s$、$x_i=iq-\theta,\ r(x)=e^{A\cos x},\ r_i=r(x_i)$。角度を一様に取り、その角度における周期定常分布 $p_\theta$ から配置 $\eta$ を取る。これで位相と配置を合わせた定常分布ができる。$\mathbb E$ はこの期待値、$\langle a\rangle_N=N^{-1}\sum_i a_i$、$\langle f\rangle$ は関数の円周平均とする。

$\eta^i$ は地点 $i,i+1$ の交換、$\delta_i F=F(\eta^i)-F(\eta)$ とする。空間の生成行列を

$$
 L F=q^{-2}\sum_i [r_i\eta_i(1-\eta_{i+1})+
 r_{i+1}\eta_{i+1}(1-\eta_i)]\,\delta_i F
$$

と書く。任意の周期的な滑らかな試験関数について $\mathbb E[(\gamma\partial_\theta+L)F]=0$。

$\nabla_q f_i=(f_{i+1}-f_i)/q,\ \Delta_q f_i=(f_{i+1}+f_{i-1}-2f_i)/q^2,\ C_i=\eta_i\eta_{i+1}$ と置く。この一連の文書では $C_i$ を確率にする前の指示変数とする。

$$
 j_i=r_i\eta_i-r_{i+1}\eta_{i+1}+(r_{i+1}-r_i)C_i,
 \qquad S_N=\mathbb E\langle j_i/q\rangle_N
 =\mathbb E\langle\nabla_q r_i\, C_i\rangle_N,
 \qquad \frac{Q_{\rm edge}}{N}=\frac{S_N}{\gamma}.\qquad\text{(1)}
$$

$\phi_i=\phi(x_i)$ について

$$
 \gamma\mathbb E\langle \phi_i'\eta_i\rangle_N
 =\mathbb E\langle (\nabla_q\phi_i)j_i/q\rangle_N
 =\mathbb E\langle r_i\Delta_q\phi_i\,\eta_i
     +\nabla_q r_i\,\nabla_q\phi_i\, C_i\rangle_N .\qquad\text{(2)}
$$

プライムは空間変数 $x$ の微分である。

## 交換と期待値の差

比較分布 $\pi_\theta$ は配置の一様分布 $\pi^0$、または瞬時平衡

$$
 \pi^*_\theta(\eta)=Z_\theta^{-1}\prod_i r_i^{-\eta_i}
$$

のいずれか。$\pi$ とだけ記したときはその一つを固定する。$f_\theta=p_\theta/\pi_\theta$ とし

$$
 d_i(\theta)^2=E_{\pi_\theta}(\sqrt{f_\theta(\eta^i)}-\sqrt{f_\theta(\eta)})^2,\quad
 d_\theta^2=\langle d_i(\theta)^2\rangle_N,\quad
 d^2=\int d_\theta^2\,\frac{d\theta}{2\pi}.
$$

以下の定数は $A_{\max}$ に依存してよい。位相を固定した期待値には $E$ を用いる。

任意の二点 $a,b$ の交換にも同じ定義で $d_{ab}$ を付ける。長さ $l$ の弧に沿って一つの値を端まで移し、途中の値を隣接交換で戻せば、弧上の各辺を高々二度用いて両端を交換できる。途中の任意の置換で平衡の重みは高々 $\exp(2l q A_{\max})$ 倍。一回の隣接交換の対数比が高々 $q A_{\max}$ だからである。三角不等式で

$$
 d_{ab}(\theta)\le C\sum_{i\ {\rm on\ arc}} d_i(\theta)
 \le C N d_\theta.\qquad\text{(3)}
$$

長さ $l$ の同じ型の弧を平行移動して平均する場合は $C l d_\theta$ で抑えられる。

$F$ の任意の一交換による変化の絶対値を $B/N$ 以下とする。このとき

$$
 |E_{p_\theta}F-E_{\pi_\theta}F|\le C B N d_\theta .\qquad\text{(4)}
$$

証明には補助的な交換過程を使う。$\lambda_i=1$ または $r_i$ を比較分布に合わせ、任意の占有点 $a$ から任意の空き点 $b$ に率 $\lambda_a/N$ で動く生成行列を $K$ とする。$\pi_\theta$ は可逆である。一交換で異なる二配置の食い違いを $a,b$ とする。共通の空き点への $a,b$ からの移動を小さい方の率まで合わせ、共通の占有点から $b,a$ への移動を合わせる。これらと直接の $a,b$ 間の移動では二配置が合流する。他の共通移動は同じにし、余った率での移動でも一交換の差を保つ。合流率は少なくとも $\min_i\lambda_i\ge e^{-A_{\max}}=\kappa$。従って $P_t=e^{tK}$ に対し

$$
 \|\delta_{ab} P_t F\|_\infty\le e^{-\kappa t}B/N
$$

であり、$G=\int_0^\infty(P_t F-E_\pi F)dt$ は $-KG=F-E_\pi F$ を満たす。

可逆性で交換の両向きをまとめ、$f(\eta^{ab})-f(\eta)$ を平方根の差と和に分けて Cauchy–Schwarz を使うと

$$
 |E_p F-E_\pi F|
 \le \frac C N\sum_{a<b} d_{ab}(\theta)
       \big(E_p|\delta_{ab}G|^2\big)^{1/2}. \qquad\text{(5)}
$$

和の二乗を評価する際、交換で $\pi$ の重みの比は有界で $|\delta_{ab}G|$ は不変である。(3) と $\|\delta_{ab}G\|_\infty\le B/(N\kappa)$ を使えば (4) が従う。この証明は $\theta$ ごとに $F$ を変えても使える。

## 一様配置からのずれ

ここでは $\pi=\pi^0$。一周期で $\sum_\eta p_\theta\log p_\theta$ の変化は零。各辺の二配置を $10,01$ の順に並べ、その確率を $a,b$、率を $u,v$ とする。$\log x\le 2(\sqrt{x}-1)$ により

$$
 (ua-vb)\log(b/a)
 \le -(u+v)(\sqrt a-\sqrt b)^2+(v-u)(a-b).
$$

辺と角度で足すと

$$
 d^2\le C q^2\,\mathbb E\langle\Delta_q r_i\,\eta_i\rangle_N.\qquad\text{(6)}
$$

右の差の項が $\sum_i(r_{i+1}-r_i)(\eta_i-\eta_{i+1})$ の期待値になることを使った。一様配置でこの期待値は零、$\|\Delta_q r\|_\infty\le CA$ なので (4) から $d\le CAq$。

さらに $U'=\Delta_q r$ かつ円周平均零の原始関数 $U$ を (2) に代入する。右辺の一様配置での角度平均は零。実際 $U$ は奇、$r$ は偶で、差分の積についても和の部分積分で同じことが言える。右辺の一交換の変化は高々 $CA/N$ なので (4),(6) により

$$
 d(\pi^0)\le CA q \min(1,\gamma^{-1}). \qquad\text{(7)}
$$

## 瞬時平衡からのずれ

今度は $\pi=\pi^*$。相対エントロピー $\sum_\eta p_\theta\log(p_\theta/\pi_\theta)$ の一周期の変化も零。可逆性、率の下限、$(a-b)\log(a/b)\ge4(\sqrt a-\sqrt b)^2$ から

$$
 d^2\le C q^2\gamma
 \left|\mathbb E\left[N^{-1}\partial_\theta\log\pi_\theta(\eta)\right]\right| .
$$

角度ごとに $\partial_\theta\log\pi_\theta$ の $\pi_\theta$ 平均は零で、$N$ で割ったものの一交換の変化は高々 $2A/N$。(4) を使って

$$
 d(\pi^*)\le CA q\gamma .\qquad\text{(8)}
$$

## 結論をつなぐ手順

定理に反する $N\to\infty$ の列があれば、部分列で $m\to m_*\in[m_0,1-m_0]$、$A\to A_*\in[0,A_{\max}]$、$\gamma\to\gamma_*\in[0,\infty]$ とする。$\gamma_*=\infty$ は高速側、$\gamma_*=0$ は低速側、$0<\gamma_*<\infty$ で $A_*=0$ は小振幅側、両方正で有限なら中間の証明を適用する。それぞれ正の量で割った流れの極限が厳密に負となるので、どの部分列もあり得ない。
