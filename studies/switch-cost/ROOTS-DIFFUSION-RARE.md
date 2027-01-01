# 角度の移動をほぼ一つの回転で済ませる五点の補助変数

## 1　五点の行列

小さい $q>0$ で $\tau=q^{-4}$ とする。まず 0,1,2,3 の四点について

$$
 K^0=\begin{pmatrix}
  1-q&q&0&0\\
  0&0&1&0\\
  0&0&0&1\\
  0&0&0&1
 \end{pmatrix},\qquad
 K^1=(1-q^{12})K^0+q^{12}(I+1\,1^{\mathsf T}/4)/2.
$$

$K^1$ は全成分正の確率行列で、十分小さい $q>0$ で可逆である。行列式は $q$ の多項式で、$q=1$ ではゼロでない。

点 3 を二つに分け、到着は等確率にし、出発時の行は両方で共通にする。得た五点の確率行列を $K$ とする。列は特に断らない限り最後の二点で共通の値とし、四点で書く。

$$
             b=(0,-q^4/2,q^2,1)^{\mathsf T},\qquad
             x=Kb,\qquad R=\tau b+Kx.
$$

各点で

$$
 \begin{split}
   x_0&\sim-q^5/2,\qquad x_1\sim q^2,\qquad x_2,x_3\sim1,\\
   R_0&\sim q^3,\quad R_1\sim1/2,\quad R_2\sim q^{-2},\quad
   R_3\sim q^{-4}.
 \end{split}
$$

従って $R_i>0$ で $\max_i|x_i|/R_i=O(q^2)$。

四点で $v_0$ を全体の和が 1 となるように定め

$$
                v_i=-v_0 x_0/(3x_i),\qquad i=1,2,3
$$

とする。点 3 の質量は $3:1$ に分け、五点の行確率も $v$ と書く。$vx=0$、0 以外の総量は $O(q^3)$。$K$ は点 3 に等確率で入るため

$$
       K e=0,\qquad ve\ne0,\qquad
                 e=(0,0,0,1,-1)^{\mathsf T}.                    \qquad\text{(1)}
$$

後でこの差を使い、$K$ への条件を変えずに $v$ への条件を合わせる。

## 2　角度に対する要求

$q$ を固定してから $\eta>0$ を十分小さくし、その後で $\epsilon>0$ を十分小さくする。以下で $z=e^{ik\alpha}$、$k=1,2$。各周波数に共通の実列と行列を

$$
 c=\tau/\eta,\quad g=x+\eta b,\quad
 u=1+\epsilon g,\quad w=1+c\epsilon g,\quad T_0=\mathrm{diag}(w)K
$$

と定める。$K g=Kx+\eta x$ に注意する。

各 $z$ に対して複素列 $s$ と複素行列 $T_z$ を作る。要求は

$$
\begin{split}
 v s&=1,\qquad s=1+\epsilon(1-z)x+\epsilon^2 f,\\
 T_z\bar s&=(z-c)s+c u,\\
 T_z(u-\bar s)&=T_0(u-1)+\eta(1-s) .                              \qquad\text{(2)}
\end{split}
$$

先の補題との違いは最後の $\eta(1-s)$ である。これにより見えない成分を一回で消す条件を緩める。同じ成分だけに小さい倍率で戻すので、商の上の法則には影響しない。

目標は、任意の固定の小さい $q$ の下で

$$
 \frac{(T_z)_{ij}}{(T_0)_{ij}}
       =z\{1+\epsilon [Y_i+o(1)]\},\qquad
                  Y_i=(1-z)x_i+(\bar z-1)R_i .                   \qquad\text{(3)}
$$

ここで誤差は先に $\epsilon\downarrow0$、次に $\eta\downarrow0$ の順にゼロへ行く。任意の精度に対しては $\eta$ を十分小さく決め、それから $\epsilon$ を十分小さく決めて達成する。行と列は有限個である。

$z(1+\epsilon(\bar z-1)R_i)$ は確率 $\epsilon R_i$ で角度を変えず、残りで指定の回転を行う倍率である。残る項は $|x_i|/R_i=O(q^2)$ のためこの少ない確率の中で直せる。

## 3　正確な二式を解く

$f$ は $q,z$ だけで決める。まず

$$
              z K\bar f=Y\,(Kx)-\tau(1-z)x^2,\qquad vf=0 .        \qquad\text{(4)}
$$

積は成分ごとである。右辺は最後の二点で同じなので $K^1$ の可逆性により第一式を解き、(1) で第二式を合わせられる。

行 $i$ での $K$ による期待を $E_i$ と略す。$T_z$ の $ij$ 成分を $w_i K_{ij}p_j$ と置き、二つの複素数 $A_i,B_i$ を使い

$$
           p_j=z\{1+\epsilon(Y_i+A_i+B_i x_j)\} .
$$

(2) の二つの行列の式の代わりに、その和と最後の式を使う。すなわち

$$
\begin{split}
 w_i E_i[p u]&=(z-c)s_i+c u_i+w_i\epsilon(Kg)_i+\eta(1-s_i),\\
 w_i E_i[p(u-\bar s)]&=w_i\epsilon(Kg)_i+\eta(1-s_i).             \qquad\text{(5)}
\end{split}
$$

第一式の両辺の差は $\epsilon$ で、第二式の差は $\epsilon^2$ で割れる。実際、$u-\bar s=\epsilon(\eta b+\bar z x)-\epsilon^2\bar f$ で、第二式の一次の係数は両辺とも $(Kx)_i+z\eta x_i$ である。第一式で $A_i=B_i=0$ と置けば、一次の係数も一致する。これは

$$
        zY=(z-c-\eta)(1-z)x+c(1-z)g+(1-z)Kg
$$

に $g=x+\eta b,\ c\eta=\tau,\ Kb=x$ を代入すれば確認できる。

割った後の $\epsilon=0$ での式は、まず $E_i[A_i+B_i x]=0$、次に

$$
  zE_i[(A_i+B_i x)(\eta b+\bar z x)]
    =z(K\bar f)_i-\eta f_i
       +\tau g_i(1-z)x_i
       -zY_i(\eta x_i+\bar z (Kx)_i).                             \qquad\text{(6)}
$$

ここで第二式の $w_i$ の一次係数から、$c g_i$ と $\eta(1-z)x_i$ の積が現れる。(4) により (6) の右辺は $\eta\to0$ でゼロになる。左辺の二つの式の係数行列は $\eta=0$ で $1,x$ の $K$ の行によるグラム行列であり、全成分正の行確率で $x$ が非定数なので可逆である。

したがってまず小さい $\eta>0$ を固定すれば、十分小さい $\epsilon$ で割った後の二本の複素線形方程式は厳密に解ける。解 $A_i,B_i$ は $\epsilon\to0$ で上の解に近づき、後者は $\eta\to0$ でゼロに近づく。これで (2)、(3) を得た。
