# 二つの位相のずれと、符号を消した誤差を小さくする

[前の下限](ROOTS-DIFFUSION-SUM.md)は、実振幅のずれの符号付きの平均を使った。ここでは同じ二色の記録の任意の有限実現で、絶対値の平均と、二次の列の虚部の $4/3$ 乗の平均も改善する。

## 1　主張と尺度

この稿から

$$
     N=\lceil s^{-1/9}\rceil,\qquad D=N^{-3.6},\qquad
                  E=N^{-3.82},\qquad P=N^{-3.81}.
$$

有限小数の指数は正確な有理数である。$N$ の選び方は関連証明とは異なる。関連証明の結論 $O(s^{20/47})=O(N^{-180/47})$ は $O(E)$ を含む。$D$ は[平均絶対誤差の評価](ROOTS-DIFFUSION-ABSOLUTE.md)での $s^{2/5}$ の次数である。

[場所別の評価](ROOTS-DIFFUSION-LOCAL.md)と[同色の辺の評価](ROOTS-DIFFUSION-CURRENT.md)の記号を使う。$Z=r e^{i\theta},T=(t+iw)e^{2i\theta},a=1-r,b=4r-t-3$。中心 0 での積分を $\langle\ \rangle$ とし、全体の積分を $\int$ とする。示すのは

$$
 \boxed{\displaystyle
        \langle a^2+|b|+|w|^{4/3}+M(Z,T)\rangle
                               \le C P(1+\log N)\le C' N^{-3.805}.} \qquad\text{(1)}
$$

ここで $M$ は全角度での二番目の葉の負の部分の最大の二倍。他の中心にも同じ上限が成り立つ。

$A=\chi a,\ b^\circ=\chi b,\ W=\chi w,\ P_k=\psi e^{ik\theta}$ は前掲二稿と同じ切り替えを使う。$Q_x=\frac12\sum_{y\ne x}L_{xy}|\delta Z|^2$。まず既に得た評価をまとめる。

$$
 \begin{split}
   \langle a^2+b^2+w^2\rangle+\mathcal E(r^2)
                   +\mathcal E(T-Z^2)+\sum\Phi|\delta Z|^4&\le C E,\\
   \int (1+Q)(|b^\circ|+|W|^{4/3})&\le C D,\\
   \int(1+Q)|A|&\le C N^{-3}.                                    \qquad\text{(2)}
 \end{split}
$$

第一行は[前の下限](ROOTS-DIFFUSION-SUM.md)の第 4 節と四乗恒等式。第二、第三行は[同色の辺の評価 (1)](ROOTS-DIFFUSION-CURRENT.md)であり、$N^{-3}$ はここでも $s^{1/3}$ の次数である。第三行の $Q$ を伴う分には同稿 (2) が使える。

## 2　虚部の移動で一次のずれを二つに分ける

正の $l\le1$ で $W_l=[W]_l$ とする。次を証明する。

$$
                       \mathcal E(W_l)\le C N^{-3.2} l^{2/3}.      \qquad\text{(3)}
$$

ここでは第一行の $E$ を $D$ に弱めてもよい。[同色の辺の評価](ROOTS-DIFFUSION-CURRENT.md)第 2〜4 節を使う。$X=\mathcal E(W_l)$ として $X\le-\int W_l LW$。同稿 (4) の $LW$ からの項を評価する。

- $w$ の項、$w_y h$ の項には $C D l^{2/3}$ で足りる。実際 $|W_l W|\le l^{2/3}|W|^{4/3}$ で、両端が異なる場合も $\min(|w_x|,l)|w_y|\le C l^{2/3}(|w_x|^{4/3}+|w_y|^{4/3})$ を使える。ここで $h=1-\cos\varphi,\ j=\sin\varphi$ とする。
- $t_y h j$ の項は正逆を平均する。$t$ の差からの分は $O(lD)$、$W_l$ の差からの分は同稿 (14) により $C l^{1/2}X^{1/4}D^{3/4}$ 以下。従って任意に小さい固定倍の $X$ と $O(D l^{2/3})$ で足りる。
- $t_y-t_x r_y/r_x$ は $u=-3A-b^\circ$ の差と、$(t_x/r_x-1)\delta a$ の和。後者を $W_l j$ と組み合わせた寄与は $O(lD)$ である。前者については $\int(1+Q)|u|\le C N^{-3}$、$\mathcal E(u)\le C D$。

最後の $u$ を $u_v=[u]_v$ と残りに分ける。内側の辺の $j$ を $J_{xy}=\Im(\bar Z_x Z_y)$ に替え、全辺に広げる費用は同稿 (10)、(11) の証明により $O(lD)$。小さい側の $u_v$ では差を $W_l$ に移す。この項は

$$
                   C\sqrt X\sqrt{v N^{-3}}+C l(D+\sqrt s)
$$

以下である。実際 $\int Q u_v^2\le C v N^{-3}$ を使う。大きい側の差は少なくとも一端で $|u|>v$ のときだけで、$Q$ を掛けたその集合の質量は $C N^{-3}/v$ 以下。従ってこちらは $C l\sqrt{D N^{-3}/v}$ 以下となる。以上を合わせて

$$
                 X\le C(D l^{2/3}+vN^{-3}+l\sqrt{D N^{-3}/v}).
$$

$v=(l^2 D N^3)^{1/3}$ とすれば (3) を得る。

## 3　正の部分と負の部分を別々に運ぶ費用

$0<\tau\le1$ に対し

$$
   \int 1_{\{|b^\circ|\ge\tau\}}|L b^\circ|
                                \le C(N^{-3}+N^{-3.4}\tau^{-1/4}),\qquad
   \mathcal E([b^\circ]_\tau)\le C(\tau N^{-3}+N^{-3.4}\tau^{3/4}).
                                                                    \qquad\text{(4)}
$$

[同色の辺の評価 (8)](ROOTS-DIFFUSION-CURRENT.md)で $f=|[b^\circ]_\tau|$ を使う。両端で大きい方の $|w|$ が $l/2$ と $l$ の間にある辺では、(3) により $|\delta w|^2$ の積分を $C N^{-3.2}l^{2/3}$ で抑えられる。従って $\sum'\Phi f_x|\delta w|\,|j|$ のこの部分は

$$
                   C N^{-3.4}\min(\sqrt\tau\,l^{1/3},
                                             \tau\,l^{-1/3})
$$

以下。$l=\tau^{3/4}$ を境に幾何級数を足せば (4) が従う。

$T_0=N^{-9/4}$ とする。符号を一つ固定して

$$
  F_\tau=\min\big((\pm b^\circ-P)_+,(\tau-P)_+\big).
$$

ここでは $P<\tau$ の場合だけ必要である。$F_\tau$ は $[b^\circ]_\tau$ の 1-Lipschitz 関数であり、$(\pm b^\circ-P)_+-(\pm b^\circ-\tau)_+$ と書ける。従って (4) と[同色の辺の評価 (6)](ROOTS-DIFFUSION-CURRENT.md)から

$$
 \begin{split}
   \mathcal E(F_\tau)&\le C H_\tau,\qquad
                H_\tau=\tau N^{-3}+N^{-3.4}\tau^{3/4},\\
   \|L F_\tau\|_1&\le C(N^{-3}+N^{-3.4}P^{-1/4})
                                                 \le C N^{-2.4475}. \qquad\text{(5)}
 \end{split}
$$

正負どちらの符号にも同じ定数が使える。ここでは $P$ より小さい部分の高階の微分は使っていない。

## 4　角度分布の一様性を符号別に使う

両方の符号で

$$
                 \sum_{1\le k\le 2N}
                          |\langle F_{T_0} e^{ik\theta}\rangle|
                                                     \le C P .     \qquad\text{(6)}
$$

[周波数の評価](ROOTS-DIFFUSION-FREQUENCY.md)の (2)、(3)、(5)、(6) は、この場合の $N$ について $V=\sqrt{sD}=O(N^{-6.3})$ として成立する。実際、[場所別の評価](ROOTS-DIFFUSION-LOCAL.md)の証明は $N$ に関わらず使え、角度だけの分布の (3) を逆数で足した誤差も $C N(1+\log N)(N\sqrt s+N^2 V)=o(1)$。また $c N^{-2.9}\le\tau\le C N^{-2}$ に対し、[周波数の評価 (7)](ROOTS-DIFFUSION-FREQUENCY.md)の右辺も $C D\sum |u_k|^2$ のままである。同稿 (7) の証明の末尾の和はこの場合 $O(N^{-3.85}(1+\log N))$ 以下である。

区間 $K\le k<2K$ で、$\delta_k=|1-e^{ik\alpha}|< K N^{-1.37}$ の次数だけを残す。回転だけで扱える他の次数の逆二乗の和は一区間ごとに $O(N^{1.37})$。従って同稿 (6) と (5) を全区間で一緒に使えば、一次の誤差は

$$
           C\sqrt s\,N^{1.37/2}\sqrt{1+\log N}
                        \le C' N^{-3.815}\sqrt{1+\log N}\le C'' P .
$$

残りの項は $F_{T_0}\le T_0,\ \|I_iF_{T_0}\|_2\le C\sqrt D$ と同稿 (6) から $O(P)$ である。

残した次数があるとき

$$
       c N^{0.685}\le K\le 2N,\quad
       m=1+K^2 N^{-1.37},\quad \tau=N^{-0.9}K^{-2}.
$$

残した個数は $C m$ 以下。$F_{T_0}$ を $F_\tau$ に替える費用は、二つの折れ目の差に同稿 (6) を使い、一次の誤差を $\sqrt{sD/\min(\tau,T_0)}$ とすることで
$O(N^{-3.85}(1+\log N))$ 以下で足りる。この評価には全次数の逆数の和を使った。

### 同色内の評価の適用

[同色の辺の評価 (15)](ROOTS-DIFFUSION-CURRENT.md)で $u=F_\tau,v=\tau$ として (5) を使う。さらに[定常確率に戻す計算 (2)](ROOTS-DIFFUSION-SUM.md)の $g_\tau$ を $F_\tau$ に替える。$F_\tau^2\le [b^\circ]_\tau^2$ なので、同稿 (3) の右辺は同じ $C D\tau m$。そこでの吸収条件は

$$
          m\sqrt{H_\tau/D}\le C,\qquad m\tau K^2\le C
$$

であり、ここでも成立する。$R=r^2$ のエネルギーには (2) の $E$ を使う。このとき、区間内で残した次数の和は次で抑えられる。

$$
 \begin{split}
 C m\{&
    \epsilon+\tau(N^{-3}+\sqrt s)+\sqrt{E H_\tau}
           +\tau K^2 D + K\sqrt{E D\tau/m}\\
       &+N^{-2.4475}/K^2+\tau\sqrt D/K
                                  +K\sqrt\tau\,H_\tau^{1/4}D^{3/4}\}.
 \end{split}
$$

$H_\tau\le C N^{-3.4}\tau^{3/4}$ である。最大の項の一つは $mN^{-2.4475}/K^2\le C N^{-3.8175}$。また $K\sqrt{m E D\tau}\le C N^{-3.845}$、$m\tau K^2 D\le C N^{-3.87}$。最後の項は $C N^{-3.91375}$ 以下で、残る項も $O(N^{-3.8175})$ 以下となる。これで区間の数を掛けても $O(P)$ であり、(6) を得た。

## 5　葉を調べる角度を虚部の大きさに合わせる

ある $d\in[3.6,3.81]$ について

$$
                    \langle |w|^{4/3}\rangle\le C N^{-d}
$$

を仮定する。初めは $d=3.6$ が使える。次の二つを順に示す。

$$
 \begin{split}
       \langle |b|\rangle &\le C(P+N^{-1-3d/4}),\\
       \langle |w|^{4/3}\rangle
              &\le C'(1+\log N)(P+\langle |b|\rangle).            \qquad\text{(7)}
 \end{split}
$$

### 正の側を原点で調べる

[周波数の評価](ROOTS-DIFFUSION-FREQUENCY.md)第 4 節の非負の核 $J_N$ を使う。$F_{T_0}$ を正の側で使うと (6) により

$$
        \langle F_{T_0}\rangle\le \langle J_N F_{T_0}\rangle+C P .
$$

$T_0$ を越える正の部分は[場所別の評価 (6)](ROOTS-DIFFUSION-LOCAL.md)で $O(N^{-4.05})$ 以下。実際、この場合の尺度では $T_0^{-1}\sqrt{sD}\le C N^{-4.05}$ となる。切り替えにより失う部分は $r<9/10$ の質量 $O(E)$ による。従って $\langle b_+\rangle$ を抑えるには右の $J_N$ を伴う項だけでよい。

前掲第 4 節の葉の不等式で、$-W\sin2\theta$ の代わりに $|W|\,|\sin2\theta|$ を使う。この式の右辺は非負だから $F_{T_0}$ の上限にもなる。$f=|A|,|b^\circ|,|W|$ に同稿 (8) の証明を使うと、非定数係数の和は $C N^{-3.3}(1+\log N)$ 以下である。従って

$$
        \langle J_N |W|\,|\sin2\theta|\rangle
            \le C N^{-1}(N^{-3d/4}+N^{-3.3}(1+\log N)).
$$

実際、$\langle J_N |W|\rangle$ と $\langle J_N(1-\cos\theta)|W|\rangle$ に同じ評価を入れて Cauchy–Schwarz を使える。残りは同稿の通り $O(N^{-4})$ 以下となる。これで $\langle b_+\rangle\le C(P+N^{-1-3d/4})$。$\langle G\rangle=O(\epsilon)$ と $G=12a^2-2b+8ab+b^2+w^2$ に (2) を使うと $|\langle b\rangle|\le C E$ なので、(7) の第一式が従う。

### 虚部を正負別に調べる

$l$ を 2 のべきとし、$P^{3/4}\le l\le C$ とする。符号を一つ選び、$r\ge9/10,\ l\le\pm w\le2l$ の点を数える。実列 $W$ の関数 $f_l$ を、$\pm W\in[l,2l]$ で $l^{4/3}$、$[l/2,3l]$ の外でゼロ、間では線形とする。傾きの絶対値の上限は $C l^{1/3}$。この稿では $J$ をある角度へ平行移動したものも使う。

十分小さな固定 $c_0>0$ を取り、選んだ符号の側の $|\theta|\in[c_0 l^{1/3},2c_0 l^{1/3}]$ を調べる。$f_l>0$ のとき $W\sin2\theta\ge c l^{4/3}$ で、四次の項は $c_0$ を小さくしてこの半分にできる。第 4 節で参照した二番目の葉の不等式を $\chi$ 付きで用い、$e$ をその $\chi$ 付きの負の部分の二倍と書けば、この区間で

$$
        f_l\le C\{ e+\min(|b^\circ|,l^{4/3})+l^{2/3}|A|\}.       \qquad\text{(8)}
$$

$f_l\le l^{4/3}$ を使って最小を入れた。最後の項は Young の不等式で $C A^2$ に替えてもよい。実際、$f_l>0$ のとき得ているのは $f_l$ より大きい $l^{4/3}$ 自体への評価なので、$l^{4/3}$ の小さい倍数を吸収できる。

区間の中心に置いた $J_K$ を使う。$K=\lceil C_0 l^{-1/3}\rceil$ として固定の $C_0$ を十分大きくする。すると $K\le N$ が十分大きな $N$ で成立する。中心からの角度を $\beta$ とすれば、$J_K$ に

$$
                       1-c_1 K^2(1-\cos\beta)
$$

を掛けた多項式は、固定の十分小さい $c_1>0$ で一様角度平均が $1/2$ 以上である。さらに $C_0$ の選び方から区間の外では非正で、全ての係数は有界である。従ってこの多項式を $f_l$ に掛けて積分すれば、(8) の右辺には通常の非負の $J_K$ だけを使えばよい。左辺は $\langle f_l\rangle/2-O(P)$ 以上。実際、[回転の評価 (6)](ROOTS-DIFFUSION-FREQUENCY.md)の証明では関数の傾きに比例する項で $l^{1/3}$ が使え、角度の微分の項に $l^{4/3}$ が使える。$K\asymp l^{-1/3}$ なので次数 $2K$ までの非定数係数の和は

$$
    C(1+\log N)\{K l^{1/3}\sqrt s+K^2 l^{4/3}\sqrt s+
                      K^2 l^{1/3} V+K^3 l^{4/3}V\}\le C'P .
$$

$\epsilon\le C\sqrt s$ も使った。

右辺の $e$ には $C(\sqrt{s K}+\epsilon K)\le C P$ が使える。残りを二つに分ける。
- $l^{4/3}\le T_0$ なら $\min(|b^\circ|,l^{4/3})\le2P+F_{T_0}^++F_{T_0}^-$。ここで上付きは第 3 節の符号を表す。(6) から $J_K$ を掛けた積分は $C(P+\langle|b|\rangle)$ 以下。$l^{2/3}|A|$ は $C T_0^{1/2}N^{-3}$ で足りる。
- $l^{4/3}>T_0$ なら $K\le C N^{9/16}$。このとき $|b^\circ|,A^2$ の非定数係数の和は回転だけで $C K(1+\log N)(\sqrt s+K\sqrt{sD}+K^2 V)\le C' P$ 以下。従って最後の項を $C A^2$ に替えた (8) と (2) が使える。

これで $\langle f_l\rangle\le C(P+\langle |b|\rangle)$ である。二つの符号と $O(1+\log N)$ 個の大きさを足す。調べなかった小さい $w$ では $|w|^{4/3}\le C P$、$r<9/10$ の質量は $O(E)$。従って (7) の第二式を得る。

## 6　反復と他の中心

$d=3.6$ から (7) の両式で $d=3.69$ に進める。次いで $3.76,3.81$ の順に進む。実際 $1+3(3.76)/4=3.82>3.81$ で、最後は (7) の右辺の $P$ が残る。このときの結論は $O(P(1+\log N))$ であり、$d=3.81$ の入力を再使用する必要はない。従って (1) のうち $M$ を除く結論が出た。

各点で $M\le C(a^2+|b|+|w|^{4/3})$ である。角度の四次の正の項に $|a|\theta^2, |w||\theta|$ を吸収すればよく、係数の一様有界性で原点から離れた部分も同様である。よって (1) が出る。$M$ は回転に不変な凸 Lipschitz 関数なので、[場所別の評価](ROOTS-DIFFUSION-LOCAL.md)の各辺での一次モーメントを使って他の中心にも $O(\sqrt s)$ の誤差で運べる。[円周までの距離の評価 (2)](ROOTS-DIFFUSION-DEFICIT.md)により各中心での残る項も同じ評価となる。
