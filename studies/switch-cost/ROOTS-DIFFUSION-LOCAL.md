# 場所と角度を限ったときの移動の誤差

[元の二色の記録](../switch-resolution/DIFFUSION.md)を全時刻で厳密に出す有限の定常連鎖を考える。散逸率を $s$ 以下とする。[平均絶対誤差の評価](ROOTS-DIFFUSION-ABSOLUTE.md)からさらに、まれな部分を調べるときと、多くの周波数を一緒に調べるときに使える形を導く。状態数と最大退出率には制限を置かない。

## 1　二種類の誤差を分ける

[場所の識別](ROOTS-DIFFUSION-LABELS.md)での $\pi,I_i,D_i,J$ と[異色への移動](ROOTS-DIFFUSION-TRANSFER.md)での $W$ を使う。 $\epsilon=s(1+|\log s|)$ とする。この稿で

$$
  e\in\mathcal R\quad\Longleftrightarrow\quad
       e=e_2+e_1,\quad \|e_2\|_2\le C\sqrt s,\quad
                                     \|e_1\|_1\le C\epsilon
$$

と書く。定数は固定した目標に依存してよい。固定個の和、有界な乗算、$L^1,L^2$ の両方で一様有界な作用でこの形は保たれる。列への主張は目標の固定基底の各列について述べる。特に有界な $f$ で

$$
          |\langle f,e\rangle|\le
                  C(\sqrt s\|f\|_2+\epsilon\|f\|_\infty).          \qquad\text{(1)}
$$

全ての場所に対し

$$
             I_iJ-JD_i\in\mathcal R,\qquad
             I_iW-WD_i\in\mathcal R.                              \qquad\text{(2)}
$$

第二式は $W-J=O_2(\sqrt s)$ から従う。第一式には[平均絶対誤差](ROOTS-DIFFUSION-ABSOLUTE.md)第 1 節を次のように強める。

同稿の非負成分の自己随伴な $K$ と、場所別に対角の $M$ について、同稿 (2) で第一の条件を $KJ-JM\in\mathcal R$ とする。他の二条件での $\epsilon$ はそのまま使う。$w=Jf$ は場所 $j\ne i$ の列、倍率は $\lambda>\beta_i$ とする。場所 $i$ で $K1\le b=(\lambda+\beta_i)/2$ の点への乗算を $B$ とする。関連証明と同じく $I_i-B$ の質量は $O(\epsilon)$、他の場所と $i$ を結ぶ総量も $O(\epsilon)$ である。従って

$$
         (\lambda-BKB)Bw=B(\lambda-K)w+BK(1-B)w\in\mathcal R .
$$

第二項は $L^1$ ノルムが $O(\epsilon)$ である。$BKB$ の行和上限と対称性から $L^1,L^2$ の両方でノルムが $b<\lambda$ 以下。逆作用素の等比級数を使って $Bw\in\mathcal R$、従って $I_i w\in\mathcal R$ となる。

まず $e^{L'}$ で待機から本体への漏れにこれを使う。逆向きは同稿第 2 節で使った一回の色の切替 $U'$ と待機への制限 $I_w$ による。$I_w U' I_w$ の総量が $O(\epsilon)$ なので、そこを通る有界な列の寄与は $L^1$ で $O(\epsilon)$、待機の外を通る項は前の方向の結論と $U'$ の有界性により $\mathcal R$ に入る。最後に同稿第 3 節での二種類の積に同じ議論を用いる。実際の待機の集合を使っているので、各因子は二つのノルムで一様有界である。そこでの圧縮と二乗の誤差は既に $\epsilon$ で得ており、(2) が全列について従う。

## 2　中心を移る瞬間

ここから $K$ は[大きい率の切り方](ROOTS-DIFFUSION-CUT.md)の、異なる色の間だけを結ぶ非負成分の自己随伴な行列とする。行和は有界である。

$$
       KW-WF=O_2(\sqrt s),\qquad W^*KW=F+O(s).                    \qquad\text{(3)}
$$

最初は同稿の (5) と $W-J$ を使う。二番目は $W^*F'W=F+O(s)$ から従う。実際、異色の辺での算術平均と幾何平均 $F'$ の総量の差も、$K$ を作るときに切った総量も $O(s)$。$W$ の列は一様有界である。

方向を付けた隣り合う二中心 $i,j$ に対し、定常重み付きの辺を

$$
      dm_{ij}(x,y)=\pi_x I_i(x) K_{xy} I_j(y)
$$

と書く。目標でそこを移る率を $c_i$、逆を $c_j$ とする。いずれも各中心で拡散に掛かる時計である。$Z_i,T_i$ は場所 $i$ の一次、二次の列を $W$ で写したもの。$X=(Z,T)$ と略し、辺の両側で目標の角度の回転を解除した同じ座標を使う。すると次が成り立つ。

1. 周辺の $\pi$ に対する密度は $c_i I_i1,\ c_j I_j1$ とそれぞれ $\mathcal R$ の差である。各始点で $X_j(y)-X_i(x)$ を辺で足したものの $\pi$ に対する密度も $\mathcal R$ に入る。
2. 中心 0 において、角度の原点を[元の記録](../switch-resolution/DIFFUSION.md)の葉の向きに取れば、三枚の補正前の葉の関数

$$
  1-\Re Z_0,\qquad (3-4\Re Z_0+\Re T_0)/2,\qquad
                  (7+6\Re Z_0-\Re T_0)/2
$$

の負の部分に $I_0$ を掛けたものはそれぞれ $\mathcal R$ に入る。

実際、(2)、(3) を固定個の積に使えば、選んだ場所 $j$ の列 $f$ に
$I_i K I_j W f-I_i W F_{ij} f\in\mathcal R$ が成り立つ。定数を使い、$W e_j$ を $I_j1$ に替えて周辺を得る。一次、二次に適用し、始点の値に周辺を掛けたものを引けば第一の主張になる。葉の各定数を使えば $I_0 K I_j1\ge0$ から第二の主張が出る。

## 3　角度と振幅に関する最初の評価

以後

$$
          N=\lceil s^{-5/47}\rceil,\qquad p=N^{-4},\qquad
                     D=N^{-94/25}\asymp s^{2/5}.
$$

$D$ は量で、添字の付いた場所の射影 $D_i$ とは別である。各中心で $Z=r e^{i\theta},\ T=(t+iw)e^{2i\theta}$ とする。$r=0$ では $\theta=0$ としてよい。次を定める。

$$
  a=1-r,\qquad b=4r-t-3,\qquad
     M(X)=\max_{\beta}\{4\Re(e^{-i\beta}Z)-\Re(e^{-2i\beta}T)-3\}_+ .
$$

[平均絶対誤差](ROOTS-DIFFUSION-ABSOLUTE.md)第 4 節での $d'$ の評価と[円周までの距離](ROOTS-DIFFUSION-DEFICIT.md)の (2) は

$$
          \int I_i\{M(X)+a^2+|b|+|w|^{4/3}\}\,d\pi\le C D          \qquad\text{(4)}
$$

を与える。実際、定数の列 $W e_i$ を場所の中で 1 に戻す費用は $O_1(\sqrt s)$。さらに

$$
                        \int I_i |a|\,d\pi\le C N^{-3}.             \qquad\text{(5)}
$$

一番目の葉について、連続する $m$ 周の角度で $(\Re(e^{-i\beta}Z)-1)_+$ の最大を取る。積分は第 2 節の周辺の誤差と一次モーメントの誤差により $O(m\sqrt s)$。実際、各辺で始点の最大に使った一次式を終点にも使い、中心 0 で向き一つを加える費用には葉の評価を使う。角度の最大間隔は $C/m$ だから全角度の最大である $a_-$ との差は $O(m^{-2})$。$m=\lceil s^{-1/6}\rceil$ とする。 $\int I_i(2a-a^2)d\pi=O(\epsilon)$ は (2) の元の二乗評価と圧縮によるので、正の部分も同じ上限となる。

### 大きな正の側だけを先に抑える

$$
                 B=N^{-9/4},\qquad
       \int I_i (M(X)-B)_+\,d\pi\le C p .                          \qquad\text{(6)}
$$

前の最大操作で今度は二番目の葉の全ての一次式から $B/2$ を引く。正の傾き又は非ゼロの劣勾配を使う点は $M\ge B/2$ の部分に限られ、その質量は $O(D/B)$。非負最大そのものもそこにしかない。従って各辺で (1) による費用は $O(\sqrt{sD/B}+\epsilon)$ である。一方向の葉を加える際も同じ集合上で (1) を使える。各一次式の角度の二階微分は一様有界なので $m=\lceil C_0 B^{-1/2}\rceil$ 周で最大の誤差は $B/2$ 以下。先に払った $B/2$ と合わせ

$$
    \int I_i (M-B)_+\,d\pi
         \le C B^{-1/2}(\sqrt{sD/B}+\epsilon)=O(N^{-433/100}) .
$$

回転の最大間隔は $\alpha=2\pi(\sqrt2-1)$ に対する[同じ近似](ROOTS-DIFFUSION-DEFICIT.md)を使っている。

## 4　一辺を運ぶときの二乗誤差

$$
              \int |X_j(y)-X_i(x)|^2\,dm_{ij}(x,y)
              \le C(\epsilon+\sqrt{sD})\le C N^{-329/50}.           \qquad\text{(7)}
$$

目標で回転分を除いているので、両辺の同じ次数の列を $u_i,u_j$ として、交差項は

$$
          \langle I_i u_i,K I_j u_j\rangle
                   =c_i\,\pi_{\rm target}(i)+O(\epsilon).
$$

実際、$I_i,I_j$ の圧縮と二乗誤差、(3) から[場所の識別](ROOTS-DIFFUSION-LABELS.md)の積の評価が使える。両周辺の総量にも同じ式が成り立つ。始点の対角項をその総量と比較すると、差は

$$
     c_i\int I_i(|u_i|^2-1)\,d\pi+
          O\big(\sqrt s\,\|I_i(|u_i|^2-1)\|_2+\epsilon\big).
$$

第一項は圧縮から $O(\epsilon)$、第二項には (4) より $O(\sqrt{sD}+\epsilon)$ が使える。終点も同様である。これを二つの次数で足せば (7) が出る。

## 5　同じ色の内側の保存的な生成行列

$L'$ を幾何平均の同色ブロックとし、$\gamma=-L'1$ とする。各中心の $Z_i,T_i$ を、場所に制限せず全体の列のまま使う。中心の時計 $c_i$ で割って

$$
         L=(L'+\mathrm{diag}\gamma)/c_i,\qquad
   \|LZ_i+Z_i\|_1+\|LT_i+4T_i\|_1\le C\sqrt s .                    \qquad\text{(8)}
$$

$L$ は同じ色の中の、$\pi$ について対称な保存的生成行列である。実際、$\gamma-K1$ は幾何平均への変更と大きい率を切る費用により $O_1(s)$。$K1-\sum_j d_j I_j1\in\mathcal R$ は (2)、(3) から従う。$d_j$ は場所 $j$ の目標の色の退出率である。$W$ の定義から $L'Z_i=-(d_i+c_i)Z_i+O_2(\sqrt s)$ であり、場所の外で $Z_i$ の $L^1$ ノルムは $O(\sqrt s)$。従って (8) が出る。二次も同じである。

ここで $L$ の定義に場所の指示は挟んでいない。これから使う同色の辺では、見えない場所から別の場所へ率の大きい移動がある可能性を残している。
