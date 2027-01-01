# 補助点の記法

## 1　各点で必要な量

補助点 $i$ に未正規化の質量 $\mu_i>0$ を与える。角度 $\theta$ は正 $M$ 角形に一様。辺 $i\to j$ の重みを $c_{ij}$、角度増分を $\phi_{ij}$ とし、逆は同じ重みで逆の角度にする。率は $c_{ij}/\mu_i$。辺が複数なら別々に足す。$X_i,Y_i\ne0$ として

$$
 \begin{split}
 U_i&=\sum_j c_{ij}(e^{i\phi_{ij}}X_j/X_i-1),\\
 V_i&=\sum_j c_{ij}(e^{2i\phi_{ij}}Y_j/Y_i-1),\\
 A_i&=1+U_i/\mu_i,\quad D_i=4+V_i/\mu_i,\qquad
            \mu_i\Delta_i=4U_i-V_i .
 \end{split}
$$

全ての $U_i,V_i$ を実数にする。$A_i,D_i$ は同じ補助点の中でさらに必要な角度の減衰である。小さい正数 $F$ に対し

$$
     c\le A_i,D_i\le C,\qquad \Delta_i=4A_i-D_i\ge c F,\qquad
                              \sum_j c_{ij}/\mu_i\le C/F            \qquad\text{(2)}
$$

を示せばよい。実際、左右二種類の角度を使い、$1-\cos\phi$ が $\Delta_i/(2A_i)$ を挟む角度で所定の二つの減衰を正確に作れる。角度の全率は $O(1/F)$ で済む。すると全生成行列 $G_*$ は積確率について対称で角度の平行移動と可換、二つの固有値は厳密に $-1,-4$ になる。

## 5　三枚の葉の定義

$\beta=\theta+\alpha$ とし、二つの係数に対する葉の関数は

$$
       B_1=1-\Re(Xe^{i\beta}),\quad
       2B_2=3-4\Re(Xe^{i\beta})+\Re(Ye^{2i\beta}),\qquad
       B_3=6-B_1-B_2 .
$$
