# 特定の角度に集まる移動の評価

[符号を消した評価](ROOTS-DIFFUSION-MAGNITUDE.md)の後を扱う。次の尺度を最後まで使う。

$$
    N=\lceil s^{-1/9}\rceil,\quad p=N^{-4},\quad
    D=N^{-3.805},\qquad D_*=N^{-3.795},\qquad
    E=p+\langle a^2+b^2+w^2\rangle .
$$

$\langle\ \rangle$ は中心 0 の定常確率での積分、$\int$ は全体での積分。$E$ は未知のままとし、$p\le E\le C N^{-3.82}$ が[前の下限](ROOTS-DIFFUSION-SUM.md)から使える。有限小数は全て正確な有理数である。

## 1　使う評価

[同色の辺の評価](ROOTS-DIFFUSION-CURRENT.md)の記号、すなわち $R=r^2,\ U=T-Z^2,\ Q_x=\frac12\sum_{y\ne x}L_{xy}|\delta Z|^2,\ A=\chi a,\ W=\chi w$ を使い、$u=b^\circ=\chi b$ と略す。$L,\Phi,\mathcal E$ は同じ色の辺の対称な保存的生成行列、流量、エネルギーである。$v,l$ が正のとき $g_v=[u]_v,\ W_l=[W]_l$ とする。以後

$$
                         J=E^{1/3}N^{-2},\qquad
                  H(v)=vN^{-3}+\sqrt{JD}\,v^{3/4}.
$$

$J$ はこの稿では数を表す。

$$
 \begin{split}
 \mathcal E(R)+\mathcal E(U)+\mathcal E(A)
         +\mathcal E(u)+\mathcal E(W)+\sum\Phi|\delta Z|^4
                                &\le C E,\\
 \int(1+Q)(|u|+|W|^{4/3})&\le C D,\qquad
 \int (1+Q)|A|\le C N^{-3},\\
 \int(1+Q)(A^2+u^2+W^2)&\le C E,\\
 \mathcal E(W_l)&\le C\min(E,J l^{2/3}),\\
 \mathcal E(g_v)&\le C H(v).
 \end{split}                                                       \qquad\text{(1)}
$$

第一行と第三行は[同色の辺の評価](ROOTS-DIFFUSION-CURRENT.md)第 1 節を二乗に $E$ を使って実行したもの。場所 0 の外で $r>3/4$ の質量は $O(s(1+|\log s|))$。内側の辺以外での $|\delta Z|^2+|\delta T|^2$ の流量積分も $O(E)$。第二行には関連証明の結論と同色の評価 (2) を使う。

第四行は[関連証明第 2 節](ROOTS-DIFFUSION-MAGNITUDE.md)で $\mathcal E(R)$ 等の上限に $E$ を使い、$\int |W|^{4/3}(1+Q)$ に $D$ を使ったもの。そこでの三項は

$$
            C\{D l^{2/3}+v' N^{-3}+l\sqrt{E N^{-3}/v'}\}.
$$

$v'=(l^2 E N^3)^{1/3}$ とし $D\le J$ を使う。第五行は関連証明第 3 節で同様に、$l/2<\max(|w_x|,|w_y|)\le l$ の部分に
$C\sqrt{JD}\min(\sqrt v\,l^{1/3},v l^{-1/3})$ を用いて得る。さらに同じ計算で

$$
 \int 1_{\{|u|\ge v\}} |Lu|
                     \le C\{E+\sqrt{ED/v}+\sqrt{JD}\,v^{-1/4}\}.  \qquad\text{(2)}
$$

ここでは関連証明 (4) の $N^{-3}$ の項を取り直した。[同色の辺の評価 (4)](ROOTS-DIFFUSION-CURRENT.md)の $|r-t|$ の寄与は、(1) の第二、第三行から、$1+Q$ で重み付けた $|u|\ge v$ の部分で $C\sqrt{ED/v}$ 以下。$h=1-\cos\varphi$ を掛けて隣の値を使う項では、両端の違いの費用が $\sum'\Phi (|\delta r|+|\delta t|)h\le C E$ である。ここで $\sum'$ は両端とも $r\ge9/10$ の辺に限る記号である。

## 2　角度の重み

$1\le M\le C N,\ 0<z\le1$ に対し

$$
   F_M(\theta)=\sum_{j\in\mathbb Z}\frac{z}{(1+|j|z)^8}
            \frac{M}{(1+M^2\sin^2((\theta+j\alpha)/2))^4},
   \qquad n_M=1+M z,\qquad \alpha=2\pi(\sqrt2-1).
$$

$z$ が異なる二つの重みを足すことも許す。そのとき $n_M$ は大きい方の $z$ で決める。$\psi$ を[周波数の評価](ROOTS-DIFFUSION-FREQUENCY.md)の切り替えとし、非負の滑らかな関数の二乗として選ぶ。$F_M$ の全点への延長を $F=\psi(r) F_M(\theta)$ とする。

$$
 \begin{gathered}
    \int_{\mathbb T}F_M(\theta)\,\frac{d\theta}{2\pi}\le C,\qquad
    0\le F_M\le C n_M,\qquad
        |F_M^{(a)}|\le C_a M^a F_M\quad(a=1,2),\\
       F_{M_1}\le(M_1/M_2)F_{M_2}\qquad(M_1\ge M_2\ge1).          \qquad\text{(3)}
 \end{gathered}
$$

最後の不等式は係数が表示通りであり、法外な定数は必要ない。最初の行で上限以外は各項から直ちに従う。上限には連続する $\lceil1/z\rceil$ 個の角度が $c z$ 以上離れることを使う。長さ $1/M$ の区間に入る点数はその一組について $C(1+1/(Mz))$ 個以下。区間の番号と組の番号について収束する級数を足せばよい。定数は $z$ の取り方に依存しない。

### 定常確率による角度の分布

各 $F_M$ は、次数 $C M$ 以下で各係数が固定定数以下の非負の三角多項式で上から抑えられる。実際、$m=\lceil M\rceil$ とし

$$
      A_m(\beta)=m^{-1}\left|\sum_{j=0}^{m-1}e^{ij\beta}\right|^2 .
$$

$A_m(\beta)+A_m(\beta+\pi/m)$ は二つの分子に現れる正弦と余弦の二乗の和を使って $c M/(1+M^2\sin^2(\beta/2))$ 以上となる。分母がゼロになる点は連続性でよい。平行移動して重み付けし足せば主張を得る。

次の評価が成り立つ。

$$
 \begin{split}
  \int F g_v^2&\le C D_* v
         &&(c N^{-3.21}\le v\le C N^{-1.2}),\\
  \int F g_v^2&\le C D v
         &&(\text{同じ範囲で } M\le C N^{0.805}),\\
  \int F W_l^2&\le C(D l^{2/3}+M^2 E l^2)
         &&(c N^{-5/2}\le l\le C),\\
  \int F (|A|+|u|)&\le C N^{-3}. &&
 \end{split}                                                       \qquad\text{(4)}
$$

証明する。中心の間の移動の二乗誤差は[場所別の評価](ROOTS-DIFFUSION-LOCAL.md)の (7) の証明により $V=C\sqrt{sD}$ とできる。ここで各中心での二乗のずれに使うのは $D$ で足りる。[周波数の評価 (6)](ROOTS-DIFFUSION-FREQUENCY.md)を一つずつの次数に使い、逆数の和 $C M(1+\log N)$ を使う。非定数係数の和が以下の上限になる。角度の重みの全点への延長で、場所 0 の外に出る費用は各関数の最大値の $C n_M s(1+|\log s|)$ 倍以下なので吸収できる。

- $g_v^2/v$ については同稿 (7) と同じく

$$
      C M(1+\log N)
          \{\sqrt{sD/v}+M\sqrt{sDv}+M\epsilon+(M+M^2v)V\}.
$$

$\epsilon=s(1+|\log s|)$。第一項の指数は $M\le C N$ で高々 $1-4.5-3.805/2+3.21/2=-3.7975$。$M\le C N^{0.805}$ ならさらに $0.195$ 下がる。従って初めの二式が出る。
- $W_l^2$ の傾きの和は $C\min(|W|,l)$ 以下に取れる。二乗ノルムでは傾きに $C\sqrt D l^{1/3}$、関数自体に $C\sqrt D l^{4/3}$ が使える。従って上限は

$$
   C M(1+\log N)\{\sqrt{sD}\,l^{1/3}
          +M\sqrt{sD}\,l^{4/3}+M l\epsilon+(M l+M^2 l^2)V\}.
$$

最後の $M^3 l^2 V$ に対しては $M V(1+\log N)\le C E$ を使う。他の項は $D l^{2/3}$ 以下に収まる。定数項は (1) による。
- $|A|,|u|$ については[周波数の評価 (8)](ROOTS-DIFFUSION-FREQUENCY.md)の証明と (1) でよい。

## 3　移動で重み付けした角度分布

$n=n_M$ と略す。任意の $|f|\le v$ について

$$
  \int F Q f^2\le C\left\{\int F f^2+n v\sqrt{E\mathcal E(f)}
                                             + n M^2 E v^2\right\}. \qquad\text{(5)}
$$

実際、$Y=\sqrt F f,\ X=\int Q Y^2$ と置く。 $\sqrt F$ は $Z$ の関数として $C M\sqrt n$-Lipschitz。従って

$$
   |\delta(Y^2)|\le (|Y_x|+|Y_y|)
                \{C\sqrt n|\delta f|+C M\sqrt n v|\delta Z|\}.
$$

[同色の辺の評価 (2)](ROOTS-DIFFUSION-CURRENT.md)で、$LR$ の項を辺の差に直す。前半には $|Y|\le C\sqrt n v$、後半には $\sum\Phi |Y_x|^2|\delta Z|^2=2X$ を使って

$$
 X\le C\left\{\int F f^2+\sqrt s\,n v^2+
           n v\sqrt{E\mathcal E(f)}+M\sqrt{nE}v\sqrt X\right\}.
$$

これで (5) が出る。同じ式を一乗の $|A|$ と $|u|$ に使うと、$|\delta F|\le C n M |\delta Z|$ と (1)、(4) により

$$
                        \int F Q(|A|+|u|)\le C(N^{-3}+n M E).      \qquad\text{(6)}
$$

実際、積の差で $F$ を掛けた $\delta |A|,\delta|u|$ の項は $C n E$ 以下で、$\delta F$ の項には $\int Q(A^2+u^2)\le C E$ を使える。

(1)、(4)、(5) を合わせると

$$
 \begin{split}
  \int F Q W_l^2&\le C\left\{D l^{2/3}
                   +n l\sqrt{E\min(E,Jl^{2/3})}+n M^2 E l^2\right\},\\
  \int F Q g_v^2&\le C v\left\{D'+ n\sqrt{E H(v)}+ n M^2 E v\right\}.
 \end{split}                                                       \qquad\text{(7)}
$$

$D'=D_*$ とでき、$M\le C N^{0.805}$ なら $D'=D$ とできる。幅の範囲は (4) と同じである。

## 4　角度を限って $Lu$ を測る

$c N^{-3.21}\le v\le C N^{-1.2}$ とし、

$$
                     \int F Q g_v^2\le C v D'
$$

が成立するとき、$D'$ は $D$ 又は $D_*$ として

$$
 \begin{split}
  \int F\min(1,|u|/v)|Lu|
    \le C(1+\log N)\big\{&
         N^{-3}+ n M E+n E^{1/4}J^{3/4}
                            +\sqrt{n D' J}\,v^{-1/4}\big\}.         \qquad\text{(8)}
 \end{split}
$$

[同色の辺の評価 (4)](ROOTS-DIFFUSION-CURRENT.md)の第一式で、$w$ の差に $j=\sin\varphi$ を掛けた項以外は (4)、(6) と (1) で $C(N^{-3}+n M E)$ 以下である。実際、$|r_y-t_y|h$ は始点の係数に戻すときに $C n E$ を使い、$h^2$、$|w_y|h|j|$、$|w_x||\delta r|\,|j|$ は全て $n$ と各二乗の評価で足りる。

内側の辺の $\max(|w_x|,|w_y|)\le l_0=v^{3/4}$ の部分では

$$
 \sum'\Phi F_x\min(1,|u_x|/v)|\delta w|\,|j|
                     \le C\sqrt{n J l_0^{2/3}}\sqrt{D'/v}.
$$

これは $W_{l_0}$ のエネルギーと $g_v$ の仮定を使った。残りを $l/2$ と $l$ の間に大きい方がある辺に分ける。$l\ge l_0\ge cN^{-5/2}$ である。各区間の $\sum'\Phi F_x j^2$ は

$$
              C\{D l^{-4/3}+n l^{-1}\sqrt{E B_l}+n M^2 E\},
                        \qquad B_l=\min(E,Jl^{2/3})                \qquad\text{(9)}
$$

以下となる。始点で $|w_x|\ge l/2$ なら (7) を使い、終点だけで大きいなら
$F_x\le2F_y+C n M^2|\delta Z|^2$ を使って正逆を替える。追加の費用は四乗評価から $C n M^2 E$。従って $w$ の差の項の各区間の上限は、(9) の平方根と $C\sqrt{nB_l}$ の積である。第一項は $C\sqrt{nJD}l^{-1/3}$、第二項は $C n E^{1/4}J^{3/4}$、第三項は $C n M E$ となる。最初の和は等比級数、他は区間数を掛ければよい。これで (8) を得る。

ここで $n$ は角度幅だけから来る $M$ そのものより小さくできる。後で使う $z$ は、無理回転で移動前後の値が近い周波数をどこまで選ぶかを指定する数である。
