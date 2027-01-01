# 平衡からのずれのうち隣接二次式に現れる部分

[共通の証明](large-ring.md)の記号で、$\pi=\pi^*$ または $\pi^0$ とする。$r_i$ または 1 をそれぞれ $\lambda_i$ と書き、

$$
 u_i=\frac{z_\theta}{\lambda_i+z_\theta},
 \qquad \langle u_i\rangle_N=m,\qquad h_i=\eta_i-u_i
$$

とする。$z_\theta>0$ は一意。$m$ は零と 1 から離れ、$A\le A_{\max}$。

$N\to\infty$ で $Nd\le C e_N,\ e_N\to0,\ e_N>0$ とする。$w_i(\theta)$ が一様有界なら

$$
 \int(E_{p_\theta}-E_{\pi_\theta})\langle w_i h_i h_{i+1}\rangle_N\,
          \frac{d\theta}{2\pi}=o(e_N).\qquad\text{(1)}
$$

$e_N$ が $1/N$ を下回ってもよい。隣接占有確率そのものを単点確率の積に替えると、この精度は得られない。

## 比較分布の平均と分散

$s_i=E_\pi\eta_i$ とする。異なる二地点の共分散は非正である。実際、二地点以外の重み $\lambda_j^{-1}$ の基本対称式を $E_k$ とすれば、共分散の符号は $E_{M-2}E_M-E_{M-1}^2$ の符号である。係数列の対数凹性は $1+ax$、$a>0$ を掛けるたびに保存される。隣り合う係数の比が非増加なので、$(c_k+a c_{k-1})^2-(c_{k-1}+a c_{k-2})(c_{k+1}+a c_k)$ の定数項、一次項、二次項は全て非負である。支えの外の係数は零とする。

総数固定により $\sum_{j\ne i}|\mathrm{Cov}_\pi(\eta_i,\eta_j)|=s_i(1-s_i)$。また異なる二点を交換したときの重みの比は一様有界なので、各地点が空である確率は全地点の空き率の平均の定数倍以上。占有についても同様。二地点の詳細釣り合いから

$$
 \frac{\lambda_i s_i}{1-s_i}-\frac{\lambda_j s_j}{1-s_j}
 =\frac{(\lambda_i-\lambda_j)\mathrm{Cov}_\pi(\eta_i,\eta_j)}
 {(1-s_i)(1-s_j)}.
$$

従って左辺の第一項はその全地点平均から $O(A/N)$ 以内にある。$z_\theta$ はこれら $N$ 個の値の最小と最大の間にあるから

$$
 \max_i |s_i-u_i|\le CA/N. \qquad\text{(2)}
$$

$B_i$ を $i$ から始まる長さ $l=\lfloor\epsilon N\rfloor$ の連続区間とし、$0<\epsilon<1/4$ は当面固定とする。

$$
 H_i=\frac1l\sum_{j\in B_i}h_j,\qquad V=\max_i |H_i|.
$$

非正の共分散と (2) によって、各 $H_i$ の二乗平均は $O(1/l+A^2/N^2)$。$|H_{i+1}-H_i|\le 2/l$ なので、任意の固定 $\delta>0$ に対し間隔 $\le\delta l$ の位置だけで最大を取る誤差は $2\delta$ 以下。位置の数を $O(1/(\epsilon\delta))$ にできるので、まず $N\to\infty$、次に $\delta\downarrow0$ とすれば

$$
 \sup_\theta E_{\pi_\theta}V\longrightarrow0 .\qquad\text{(3)}
$$

## 局所の対を区間内で平均する誤差

$D_\theta=E_{p_\theta}-E_{\pi_\theta}$ と書く。$B_i$ 内の異なる二地点 $i+a,i+b$ へ $i,i+1$ を写す置換を、区間内の高々二つの交換で作る。$a,b$ は $i$ によらない。置換を $T_i$ とし、$\eta\mapsto T_i\eta$ による $\pi$ の押し出しの密度を $R_i$ とする。$R_i$ は高々四地点だけに依存し、$|R_i-1|\le C lq$。これは $\log\lambda$ が空間変数の一様 Lipschitz 関数であることによる。

$F_i=w_i h_i h_{i+1}$ とすると変数変換で

$$
 D_\theta(F_i\circ T_i-F_i)
 = E_\pi[R_i F_i(f\circ T_i^{-1}-f)]
       +D_\theta((R_i-1)F_i).
$$

第一項の絶対値の $i$ 平均は $C l d_\theta$ 以下。共通の証明の (3) と同じ隣接交換への分解を用い、各辺が全ての区間を通して高々 $O(l)$ 回現れることを使った。第二項は $i$ で平均してから (4) を適用する。一交換で影響する $i$ は固定オフセットの有限個なので変化は高々 $C lq/N$。よってこちらも $O(l d_\theta)$。中心化に使った $u_i,u_{i+1}$ を移動先の $u_{i+a},u_{i+b}$ に替える差も、係数が $O(lq)$ なので同じ評価でよい。

異なる二地点について平均し、角度も平均すると誤差は $O(\epsilon e_N)$。復元抽出に替える際の差は $O(e_N/l)$。実際、対角部分の平均も全体の平均も、一交換で高々 $C/N$ だけ変わり、対角の割合が $1/l$ だからである。これで (1) の左辺で使う関数を

$$
 F=\langle w_i H_i^2\rangle_N
$$

に替えられた。

## 平均した二次式の変化が小さいこと

上の $F$ は

$$
 |\delta_{ab} F(\eta)|\le C N^{-1}(V(\eta)+1/l)
$$

を満たす。影響を受ける区間は高々 $2l$、各平均の変化は高々 $1/l$ だからである。共通の証明の補助過程 $P_t$ とその一交換の結合を使うと、合流前には一交換の差だけが残るため

$$
 |\delta_{ab} P_t F(\eta)|\le \frac C N
 \min(e^{-\kappa t},P_t V(\eta)+1/l).
$$

$V$ の一交換の変化は $1/l$ 以下。$P_t V$ にも同じ上限が成立する。従って共通の証明の (4) から

$$
 \int E_{p_\theta}P_t V\,\frac{d\theta}{2\pi}
 \le\sup_\theta E_{\pi_\theta}V+C(N/l)e_N .
$$

(3) により固定 $\epsilon$ で右辺は零に収束し、$t$ に依存しない。

$G=\int_0^\infty(P_t F-E_\pi F)dt$ とすると

$$
 \sup_{a,b} \int E_{p_\theta}|N\delta_{ab}G|^2\frac{d\theta}{2\pi}=o(1).
$$

これは任意の固定時間まで上の $P_tV$ の評価と $0\le V\le1$ を使い、残りを指数関数で一様に抑えることで従う。共通の証明の (5) を角度平均し、Cauchy–Schwarz と $d_{ab}\le CNd_\theta$ を使うと、平均した二次式の期待値の差は $o(e_N)$ である。

局所の対へ戻す誤差を含めて $e_N$ で割った絶対値の上極限は $C\epsilon$ 以下。置換の誤差の定数は $\epsilon$ に依存しない。$\epsilon\downarrow0$ として (1) を得る。
