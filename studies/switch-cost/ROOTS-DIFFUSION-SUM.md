# 散逸率だけから平均跳躍数の下限を $s^{-20/47}$ に強める

[元の二色の記録](../switch-resolution/DIFFUSION.md)を全時刻で正確に出す任意の有限の定常機械について、散逸率が $s$ 以下なら、色を変えない跳躍の単位時間当たりの平均数が

$$
                              c\,s^{-20/47}
$$

以上である。十分小さい正の $s$ に共通の $c>0$ がある。最大退出率、状態数、見えない固有値の重複、一次と二次の位相の関係について条件を置かない。これで従来の $2/5$ から $20/47$ に上がる。[構成](ROOTS-DIFFUSION-SHORT.md)の $4/9$ にはまだ達しない。

## 1　使う三つの結果

- [場所と角度を限った誤差](ROOTS-DIFFUSION-LOCAL.md)により、中心 0 での一次と二次の列 $Z,T$ を使える。全ての点上で定義し、中心 0 の外での二乗積分は $O(\epsilon)$、$\epsilon=s(1+|\log s|)$。中心 0 での積分を $\langle\ \rangle$、全体での積分を $\int$ とする。
- [無理回転による選択](ROOTS-DIFFUSION-FREQUENCY.md)第 1 節により、$b^\circ=\chi(r)(4r-t-3)$ の切り詰めの平均は、限られた周波数で評価すればよい。$Z=r e^{i\theta},\ T=(t+iw)e^{2i\theta}$ で、位相のずれを表す $w$ はゼロと仮定しない。
- [同色の辺での評価](ROOTS-DIFFUSION-CURRENT.md)の $L,\Phi,Q,R=r^2,P_k=\psi e^{ik\theta}$ を使う。$g_\tau=[b^\circ]_\tau$ とし、同稿 (17) は $Q$ を掛けた周波数の上限を与える。

以下、

$$
   N=\lceil s^{-5/47}\rceil,\quad D=N^{-94/25},\quad
                p=N^{-4},\quad B=N^{-9/4}.
$$

次数 $K\le k<2K$ のうち選んだ正の次数の集合を $\mathcal I$ とし、空でない場合のみ扱う。前掲の選択から

$$
   cN^{3/5}\le K\le N,\qquad |\mathcal I|\le C m,\qquad
       m=1+K^{3/2}N^{-9/10},\qquad \tau=N^{-109/100}K^{-2}.         \qquad\text{(1)}
$$

従って $m\asymp K^{3/2}N^{-9/10}$ である。また $H_\tau=\tau N^{-3}+D\tau^{5/8}\le C D\tau^{5/8}$。最後の不等式は $\tau\le C N^{-229/100}$ による。

## 2　角度の二乗の重みを外す

$P=\sum_{k\in\mathcal I} u_k P_k,\ |u_k|\le1$ とする。重みを外す際の誤差は

$$
 \begin{split}
 \left|\langle P g_\tau\rangle-\int Q P g_\tau\right|
   \le C\{&m\epsilon+m\tau(N^{-3}+\sqrt s)
            +m\sqrt{D H_\tau}\\
          &+m\tau K^2 D+K D\sqrt{\tau m}\}.                      \qquad\text{(2)}
 \end{split}
$$

最後の項で $m$ を平方根に入れることが重要である。

### 多くの周波数を掛けたときの二乗評価

$Y=\sum_{k\in\mathcal I}v_k P_k,\ |v_k|\le1$ とすると

$$
              \int Q |Y g_\tau|^2\le C D\tau m .                 \qquad\text{(3)}
$$

まず $Q$ のない式は[無理回転による評価 (7)](ROOTS-DIFFUSION-FREQUENCY.md)から従う。実際、$g_\tau^2=\tau\min((b^\circ)^2/\tau,\tau)$。$\psi=1$ が $g_\tau\ne0$ の範囲で成立する。中心 0 の外で $g_\tau\ne0$ の集合の質量は $O(\epsilon)$ である。そこからの加算は $C\epsilon m^2\tau^2$ 以下でよい。

$f=Y g_\tau,\ X=\int Q |f|^2$ とする。[同色の評価 (2)](ROOTS-DIFFUSION-CURRENT.md)を $|f|^2$ に使う。$R$ が有界で $\mathcal E(R)\le C D$ である。各辺で

$$
     |\delta |f|^2|\le(|f_x|+|f_y|)\{C m|\delta g_\tau|
                                         +C m\tau K |\delta Z|\}.
$$

第一項には $\|f\|_\infty\le C m\tau,\ \mathcal E(g_\tau)\le C H_\tau$、第二項には $\sum\Phi |f_x|^2|\delta Z|^2=2X$ を使う。従って

$$
       X\le C\{D\tau m+\sqrt s\,m^2\tau^2+
                  m^2\tau\sqrt{D H_\tau}+m\tau K\sqrt{D X}\}.
$$

(1) から $m\tau^{5/16}\le C,\ m\tau K^2\le C$。最後の項の一部を左に吸収すれば (3) が従う。

### 一乗の差

[同色の評価 (2)](ROOTS-DIFFUSION-CURRENT.md)に $P g_\tau$ を入れる。$R$ と 1 の差の項は、$\chi\ne0$ の部分での $|R-1|$ の積分が $O(N^{-3})$ なので $O(m\tau N^{-3})$ である。中心 0 の外の加算は $O(m\epsilon)$。$LR$ の項を辺の差で書き、$\delta(Pg_\tau)=P_y\delta g_\tau+g_{\tau,x}\delta P$ とする。第一項は $C m\sqrt{D H_\tau}$ である。第二項では始点で

$$
     \delta P=dP_{Z_x}(\delta Z)+O(m K^2|\delta Z|^2).
$$

二次の誤差は $\sum\Phi|\delta R||\delta Z|^2\le C D$ により $C m\tau K^2 D$ 以下。一次の項で $g_{\tau,x}\ne0$ なら $r_x\ge4/5,\ \psi=1$ であり、微分に使う列は $K Y$ として $v_k=ik u_k/K$ を取れる。係数の上限は 2 だが (3) の定数を変えるだけでよい。従ってこの寄与は $C\sqrt D K(\int Q|Yg_\tau|^2)^{1/2}\le C K D\sqrt{\tau m}$ となり、(2) が従う。

## 3　区間ごとの和

係数 $u_k$ の位相を選ぶと、(2) と[同色の評価 (17)](ROOTS-DIFFUSION-CURRENT.md)から

$$
 \begin{split}
   \sum_{k\in\mathcal I}|\langle g_\tau e^{ik\theta}\rangle|
       \le C m\bigg\{&
        \epsilon+\tau(N^{-3}+\sqrt s)
        +D\tau^{5/16}+\tau K^2 D+K D\sqrt{\tau/m}\\
      &+\frac{N^{-3}}{K^2}+\frac{D\tau^{-3/8}}{K^2}
        +\frac{D^{3/4}}{K^3}+\frac D K+\frac{\sqrt D}{K^4}\\
      &+\tau\frac{\sqrt D}{K}
                    +K D\tau^{21/32}\bigg\}.                     \qquad\text{(4)}
 \end{split}
$$

ここで $g_\tau P_k=g_\tau e^{ik\theta}$ である。指数を確認する。以下の有限小数は全て正確な有理数である。

最も余裕が小さい項は

$$
    m D\tau^{-3/8}/K^2
       \le C N^{-0.9-3.76+1.09(3/8)} K^{1/4}
       \le C N^{-4.00125}.
$$

次は

$$
       K D\sqrt{\tau m}\le
                  C N^{-3.76-1.09/2-0.45}K^{3/4}\le C N^{-4.005}.
$$

残りも (1) を代入すると、(4) の第一行でこれ以外の項は全て $O(N^{-4.12})$ 以下である。例えば $mD\tau^{5/16}\le C N^{-4.125625}$。第二行の残りは順に $O(N^{-4.2}),O(N^{-4.62}),O(N^{-4.16}),O(N^{-4.28})$。第三行はそれぞれ $O(N^{-4.77}),O(N^{-4.1878125})$ 以下である。これらは $K$ の指数が正なら $K=N$、負なら $K=cN^{3/5}$ を入れたもの。従って区間が $O(1+\log N)$ 個でも右辺の総和は $O(p)$ となる。

## 4　必要な二乗と跳躍数

[無理回転による選択 (1)](ROOTS-DIFFUSION-FREQUENCY.md)から

$$
                   \langle [b^\circ]_B\rangle\le C p .            \qquad\text{(5)}
$$

この上限には符号がある。絶対値を取って同じ主張をしてはいない。そこで

$$
   G=|T|^2-4|Z|^2+3=12a^2-2(4r-3)b+b^2+w^2 .
$$

点ごとに十分小さい $B$ で

$$
   c(a^2+b^2+w^2)
       \le G+2[b^\circ]_B+C(b-B)_++C B|b| .                      \qquad\text{(6)}
$$

実際 $r\le4/5$ なら $G\ge 3-4(4/5)^2>0$ で係数は有界。$4/5<r<9/10$ なら $a^2\ge1/100$、負の $b$ は $G$ を増し、正の $b$ は $B+(b-B)_+$ で抑える。$r\ge9/10$ かつ $|b|\le2B$ では $2[b]_B$ により一次の項が相殺されるか、有利な側に残るか、又は $2(b-B)_+$ の加算で足りる。$8ab$ は $6a^2+C b^2$、$b^2\le2B|b|$ で処理する。$b>2B$ は $(b-B)_+\ge b/2$。$b<-2B$ なら $2(4r-3)|b|-2B\ge |b|/5$。これで (6) が出る。

中心 0 で積分する。場所の圧縮から $\langle G\rangle=O(\epsilon)$。$b\le M$ なので[場所別の評価 (6)](ROOTS-DIFFUSION-LOCAL.md)と同稿 (4) から
$\langle (b-B)_++B|b|\rangle\le C(p+BD)$。従って (5)、(6) により

$$
          \langle a^2+b^2+w^2\rangle\le C p,\qquad
                         \int |T-Z^2|^2\le C p .
$$

最後は $t-r^2=-2a-a^2-b$ と場所の外の二乗評価である。もう一度[四乗恒等式](ROOTS-DIFFUSION-CURRENT.md)を使うと

$$
       \sum\Phi|\delta Z|^4\le C p,\qquad
       \sum\Phi|\delta Z|^2=2\int |Z|^2+O(\sqrt s)\ge c>0.
$$

従って $\sum\Phi\ge c/p$。これは同色の定常流量の幾何平均を中心 0 の固定時計で割った量である。算術平均の和はこの固定倍以上なので、元の機械での平均跳躍数が $c s^{-20/47}$ 以上となる。

## 5　次に残る判定

$4/9$ まで上げるために、上の $N$ を $s^{-1/9}$ に替えるだけでは足りない。回転だけで抑える周波数の逆二乗の和に余分な因子が出る。同色の辺により多くの次数を回すと、今度は (4) の $m D\tau^{-3/8}/K^2$ と $K D\sqrt{\tau m}$ の両方が大きくなる。前者は虚部が動く辺で切り詰めの誤差を取ったこと、後者は角度の二乗の重みから元の定常確率に戻したことによる。ここが一般の最適な次数を決める際の再開箇所である。
