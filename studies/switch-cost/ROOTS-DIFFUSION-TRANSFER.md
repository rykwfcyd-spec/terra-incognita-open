# 異色への移動で非負性がどれだけ失われるか

[十四の場所の識別](ROOTS-DIFFUSION-LABELS.md)の仮定と記号を使う。$s$ は散逸率の上限、$\epsilon=s(1+|\log s|)$。候補の最大退出率を使わずに、色が変わる瞬間の移動を評価する。

## 1　同色での平均を使って列を選ぶ

候補で $A=I-L',\ R=A^{-1}$、目標で $A_0=I-L,\ R_0=A_0^{-1}$ とし、

$$
                         W=R J A_0 .
$$

この稿の $W$ は写像である。二次の調和関数の値とは区別する。以下のノルムは候補の定常確率 $\pi$ で取る。$\|u\|_A^2=\langle u,A u\rangle$、双対ノルムは $\|\cdot\|_{A^{-1}}$ とする。

$$
 \begin{split}
   &\|W\|_{2\to\infty}\le C,\qquad W-J=O_2(\sqrt s),\\
   &W^*W=I+O(s),\quad W^* A W=A_0+O(s),\quad AW=J A_0,\\
   &W^*F'W=F+O(s),\qquad
            \|F'W-WF\|_{2\to A^{-1}}\le C\sqrt s.               \qquad\text{(1)}
 \end{split}
$$

実際、$R$ は率 1 の指数時間まで色を変えず生き残る作用であり、行和は 1 以下。$R F'R,\ R F'R F'R$ は同じ指数時間までに色をちょうど一回、二回変える作用である。長さにわたり積分するとき、[関連証明第 2 節](ROOTS-DIFFUSION-LABELS.md)の経路比較の上限は長さに比例するので、有限個の独立な指数時間を使っても同節 (2) が $u=s$ で成立する。従って $W$ の最初の二行と $W^*F'W=F+O(s)$ が従う。最後は

$$
              J^*R F'R F'R J=R_0 F R_0 F R_0+O(s)
$$

と、$R,R F'R$ の積についての同じ評価で二乗を展開すればよい。また $|\langle u,F'v\rangle|\le\|u\|_A\|v\|_A$。これは異色への流量の Cauchy–Schwarz と、$A$ の二次形式が異色への退出率の重み付き二乗を含むことから従う。

## 2　同じ色の中で場所の予測が動く費用

同色内だけの対称な辺でのエネルギーを $\mathcal E$ とする。$L'$ の行和を $-\gamma$ とすれば

$$
               \|u\|_A^2=\int (1+\gamma)|u|^2d\pi+\mathcal E(u).
$$

$\gamma$ の平均は目標の色切替率と $O(s)$ の差である。実際、$Q$ と $Q^*$ の算術平均での異色への平均退出率は観測が指定する値である。算術平均から幾何平均に替えたときの全辺での平均の減少は $s/2$ 以下である。経路の比較で失われる質量を時刻ゼロで微分してもよい。従って

$$
          \|1-W1\|_A^2=O(s),\qquad
          \gamma=\sum_i d_i p_i+O_{A^{-1}}(\sqrt s),
             \qquad p_i=W e_i .                                  \qquad\text{(2)}
$$

ここで $e_i=D_i1$、待機の $d_i$ は 1 とする。第一式は $\langle1,A1\rangle=\langle1,A_01\rangle+O(s)$ と (1) を使い、交差項は $AW1=J A_01,\ J1=1$ を使う。第二式は $A1=1+\gamma$ から得る。

$p_i$ と $I_i1$ の差の二乗ノルムは $O(\epsilon)$ である。さらに

$$
                  W^* I_i W=D_i+O(\epsilon).                     \qquad\text{(3)}
$$

実際、$W-J$ は $L^2$ で $O(\sqrt s)$、$J^*(W-J)=O(s)$ で、$I_iJ-JD_i=O_2(\sqrt\epsilon)$ を使える。従って $p_i-I_i1$ の各場所 $j$ での積分も $O(\epsilon)$。ここでは $W1$ と 1 の差があるので、直接には

$$
 \langle I_j1,(W-J)e_i\rangle
    =\langle Je_j,(W-J)e_i\rangle+O(\sqrt{\epsilon s})
$$

と[関連証明 (1)](ROOTS-DIFFUSION-LABELS.md)を使う。これにより $p_i$ たちの固定多項式の積分は、各 $p_i$ を $I_i1$ に替えたものと $O(\epsilon)$ の差である。各場所で定数のまわりに展開し、二次以上には一様有界性と二乗評価を使う。

ここで

$$
             \sum_i\mathcal E(p_i)\le C\epsilon,\qquad
                        \|p_i^2-p_i\|_A^2\le C\epsilon             \qquad\text{(4)}
$$

を示す。まず (1) より

$$
 \mathcal E(p_i)=\langle p_i,-L'p_i\rangle-\langle\gamma,p_i^2\rangle
           =-\langle\gamma,p_i^2-p_i\rangle+O(s).
$$

実際、$\langle\gamma,p_i\rangle=\langle1,-L'p_i\rangle$ は (1) と $J1=1$ で目標値 $d_i\langle e_i,e_i\rangle+O(s)$ である。$\gamma$ の (2) の主要項は固定多項式の評価で $O(\epsilon)$。$u=p_i^2-p_i,\ X=\|u\|_A$ とすると

$$
   X^2\le C\epsilon+C\mathcal E(p_i)+C\sqrt s\,X .
$$

実際、$\int u^2=O(\epsilon)$、$\int \gamma u^2$ には (2) と $\|u^2\|_A\le C X$、同色内のエネルギーには有界区間での Lipschitz 性を使う。前の式も合わせて $\mathcal E(p_i)\le C\epsilon+C\sqrt s\,X$ であるから (4) が得られる。

## 3　場所を指定する正の重み

$a_i=p_i^2$ とする。$W$ の各固有列 $w=Wf,\ -Lf=\rho f$ で、$f$ は一つの場所 $j$ に支えを持つ単位列とする。

$$
       \|(a_i-1_{\{i=j\}})w\|_A^2\le C\epsilon.                  \qquad\text{(5)}
$$

$b=a_i-1_{\{i=j\}}$ と置く。$L^2$ の二乗は (3) と場所の支えの評価から $O(\epsilon)$。積に対する恒等式で

$$
 \|bw\|_A^2
 =\Re\langle b^2 w,Aw\rangle+
   \tfrac12\sum_{x\ne y}\pi_x L'_{xy}\Re(\bar w_xw_y)(b_x-b_y)^2 .
$$

第一項は $Aw=(1+\rho)w+O_2(\sqrt s)$ と $b$ の有界性、第二項は (4) で $O(\epsilon)$ になる。$w$ の代わりにその実部の負の部分を使っても (5) が成り立つ。実際、実列 $g$ について $|b_x||g_x-g_y|\le|b_xg_x-b_yg_y|+|b_x-b_y||g_y|$ であり、$b g_-$ の差は右辺にもう一つ $|b_x-b_y||g_y|$ を足したもので抑えられる。以下、固定個の同じ場所の列の有界な実線形結合 $g$ についても $(1-a_j)g$ と $(1-a_j)g_-$ に同じ評価を使う。$g_-=\max(-g,0)$。

一様有界な実列 $h$、場所 $j$ の有界な目標列 $f_j$ について、$F$ の $i,j$ ブロックを $F_{ij}=D_i F D_j$ として

$$
 \langle a_i h,F' W f_j\rangle=
        \langle a_i h,W F_{ij} f_j\rangle+
                  O(\sqrt\epsilon\,\|h\|_A+\epsilon).               \qquad\text{(6)}
$$

(4) と積の差の式から $\|a_i h\|_A\le C(\|h\|_A+\sqrt\epsilon)$ であり、(1) を適用できる。別の場所 $l$ の $w_l=W f_l$ は $a_i w_l=O_2(\sqrt\epsilon)$ なのでこれを $h$ に掛けた項も誤差の範囲である。$a_i$ を付けずに場所を制限した場合には、この精度は直ちには出ない。

## 4　負の部分を一辺だけ戻す

隣接する中心 $i,j$ を取る。時計の倍率をここでは $c_i,c_j$ と書く。$i\to j$ の移動で目標の列 $f_j$ が $f_i$ に引き戻されるとする。すなわち $F_{ij} f_j=c_i f_i$。両方の列は実で、ノルムは固定上限以下とする。$g_l=W f_l,\ h_l=(g_l)_-$ とする。すると

$$
   c_i\|h_i\|_2^2\le c_j\|h_j\|_2^2+
       C\{\sqrt\epsilon(\|h_i\|_A+\|h_j\|_A)+\epsilon\}.           \qquad\text{(7)}
$$

実際、(6) を $h_i$ に使う。$g_i h_i=-h_i^2$ で、(5) により $\int(1-a_i) h_i^2=O(\sqrt\epsilon\|h_i\|_2)$ である。$F'$ は非負成分だから

$$
        c_i\|h_i\|_2^2\le
              \langle a_i h_i,F' a_j h_j\rangle+
                  O(\sqrt\epsilon\,\|h_i\|_A+\epsilon).
$$

ここで $h_j$ に $a_j$ を掛け直す費用は (5) と $F'$ の双対ノルムの評価で抑えた。右の内積の二倍は

$$
          \langle a_i h_i^2,F'a_j\rangle+
          \langle a_j h_j^2,F'a_i\rangle
$$

以下である。第一項で $a_j$ を $p_j$ に戻し、(6) を $h_i^2$ と $e_j$ に適用すると

$$
          c_i\langle a_i h_i^2,p_i\rangle+
                   O(\sqrt\epsilon\,\|h_i\|_A+\epsilon)
              =c_i\|h_i\|_2^2+O(\sqrt\epsilon\,\|h_i\|_A+\epsilon).
$$

最後は (5) と $\|(p_i-1)g_i\|_2=O(\sqrt\epsilon)$ による。後者は $p_i-I_i1$ と場所の外の $g_i$ の二乗評価から従う。第二項には向きを逆にした式が使える。これで (7) を得る。

最初に $i=0$ の中心と二番目の葉 $j$ を取れば、$f_i=(1-\cos x)^2,\ f_j=6e_j$ とできる。葉では $W f_j$ の代わりに $6a_j$ を使うと (4) だけの費用で非負である。従ってこの出発点では

$$
              c_0\|h_0\|_2^2\le
                           C(\sqrt\epsilon\,\|h_0\|_A+\epsilon).   \qquad\text{(8)}
$$

この後は任意の回数だけ (7) を使える。時計を掛けた二乗ノルムの前の係数が 1 のままなので、一周ずつ固定倍率で誤差を増やす必要がない。

## 5　複数の角度をまとめて運ぶ

中心 $i$ の指示と一次、二次の余弦・正弦の五つの目標列を $W$ で写した五次元の実列を $X_i=(p_i,Z_i,T_i)$ と書く。複素数は二実成分に直す。隣接する $i,j$ について、$j$ の座標を回転して $Y_j$ とし、その目標の五列が $i$ の五列に引き戻されるようにする。固定の有界な座標変換も両方に同じものを使える。

$H$ は五次元の微分可能な凸関数、$H(0)=0,\ |\nabla H|\le C$ とする。**関数の曲率の上限を定数に含めずに**次が成立する。

$$
 c_i\int H(X_i)d\pi\le c_j\int H(Y_j)d\pi+
       C\sqrt\epsilon\,(1+\|(\nabla H)(X_i)\|_A).                 \qquad\text{(9)}
$$

ここでベクトルのノルムの二乗は各列の二乗の和とする。

実際、正の測度 $dm=\pi_x a_i(x) F'_{xy} a_j(y)$ に対し

$$
 H(X_i(x))\le H(Y_j(y))+
      \nabla H(X_i(x))\cdot(X_i(x)-Y_j(y))
$$

を積分する。左の積分は $c_i\int H(X_i)d\pi+O(\sqrt\epsilon)$ である。$a_j$ を $p_j$ に戻して (6) を使う。$H(X_i)$ は一様有界で $A$ ノルムも有界であり、場所 $i$ の外では $L^2$ ノルムが $O(\sqrt\epsilon)$ である。従って残った $a_i p_i$ は積分内で 1 に替えられる。右辺第一項も同じである。

$u=(\nabla H)(X_i)$ とする。点ごとに有界な二つの列の積の $A$ ノルムは、それぞれの一様上限と他方の $A$ ノルムの積の和で抑えられる。従って最後の二項も (5)、(6) からそれぞれ

$$
     c_i\int a_i p_i\,u\cdot X_i\,d\pi,\qquad
                  -c_i\int a_i\,u\cdot X_i\,d\pi
$$

と $O(\sqrt\epsilon(1+\|u\|_A))$ の差である。和の主項も $O(\sqrt\epsilon)$ なので (9) が出る。

また中心 0 で $b=3p_0-4\Re Z_0+\Re T_0$ とし、$H(X_0)=\phi(-b)$ で $\phi(0)=0,\ 0\le\phi'\le C$ の凸関数を使うとき

$$
              c_0\int H(X_0)d\pi
                     \le C\sqrt\epsilon(1+\|\phi'(-b)\|_A).        \qquad\text{(10)}
$$

実際 $\phi(-b)\le -b\,\phi'(-b)$。目標では $F_{0j}(12 e_j)$ が $c_0$ 倍のこの $b$ に対応する。$j$ は二番目の葉である。(6) に $h=\phi'(-b)$ を使い、$12p_j$ を $12a_j$ に替えた後の非負性を使う。左辺の重み $a_0$ の取り外しは (9) と同様である。
