# 場所の平均絶対誤差と、対数を含まない跳躍数の下限

[十四の場所の識別](ROOTS-DIFFUSION-LABELS.md)の $\pi,V,J,I_i,D_i$ を使う。同じ仮定で、$\epsilon=s(1+|\log s|)$。先の二乗ノルムの評価からは平均絶対誤差が $O(\sqrt\epsilon)$ となる。ここではこれを

$$
                    \|I_iJ-JD_i\|_{2\to1}\le C\sqrt s             \qquad\text{(1)}
$$

に強める。長い待機を使うのは既に得た場所割当の性質まででよい。

## 1　ある場所への漏れを一方向だけ抑える原理

非負成分の自己随伴作用 $K$ が一様有界な行和を持ち、目標 $M$ が各場所の各調和列上で対角であるとする。場所 $i$ の定数への倍率を $\beta_i$ とする。

$$
             KJ-JM=O_1(\sqrt s),\qquad J^* K J=M+O(\epsilon),
       \qquad KJ-JM=O_2(\sqrt\epsilon)                             \qquad\text{(2)}
$$

を仮定する。$O_p$ は候補の $L^p(\pi)$ への作用素ノルムである。このとき、場所 $j$ の単位列 $f$ が $M$ の固有列で、固有値 $\lambda>\beta_i$ なら

$$
                         \|I_i Jf\|_1\le C\sqrt s .               \qquad\text{(3)}
$$

実際、[場所の識別 (1)、(2)](ROOTS-DIFFUSION-LABELS.md) の積の評価を $I_i K I_l$ に使うと、$i\ne l$ では $\langle I_i1,K I_l1\rangle=O(\epsilon)$。また場所 $i$ の上で $K1-\beta_i$ の二乗積分が $O(\epsilon)$ である。$w=Jf$ とすると

$$
 \begin{split}
  \lambda\int I_i|w|d\pi
    &\le\int I_i K|w|\,d\pi+C\sqrt s\\
    &\le\int I_i |w|K1\,d\pi+C(\sqrt s+\epsilon)\\
    &\le\beta_i\int I_i|w|d\pi+C'(\sqrt s+\epsilon).
 \end{split}
$$

第二の不等式は正値性、対称性、別の場所への流量と $w$ の一様上限を使う。第三では $i\ne j$ ゆえの $\|I_i w\|_2^2=O(\epsilon)$ も使う。これで (3) が従う。

## 2　待機と本体を一回の切替で結ぶ

$K=e^{L'}$、$M=e^L$ は (2) を満たす。任意の待機の列は倍率 $e^{-1}$ で、全ての本体の定数の倍率より大きい。従って全ての待機の列について、本体全体への漏れの $L^1$ ノルムは $O(\sqrt s)$ である。

逆に本体 $j$ の任意の調和列 $f$ を取る。対応する待機の列 $f^w$ と、[場所の識別第 3 節](ROOTS-DIFFUSION-LABELS.md)の一回だけ切り替わる作用 $U$ について、$U f^w=\nu f$ である。ここで $\nu>0$ は固定である。候補の作用を $U'$、全待機への乗算射影を $I_w$ とすると

$$
               \langle I_w1,U'I_w1\rangle=O(\epsilon).
$$

目標の $U$ は待機から待機へ一回で移れないからである。$U'J-JU=O_2(\sqrt s)$ であり、

$$
     \nu \|I_wJf\|_1\le C\sqrt s+
          \|I_w U'I_w Jf^w\|_1+\|I_w U'(1-I_w)Jf^w\|_1
                             \le C'\sqrt s .
$$

第一の作用項は $Jf^w$ の一様上限と上の総量を、第二の作用項は $U'$ の $L^1$ 有界性と先に示した向きを使った。これで目標の全待機への射影 $P$ に対し $I_wJ-JP=O_1(\sqrt s)$ である。

## 3　同種の場所どうし

[場所の識別第 3 節](ROOTS-DIFFUSION-LABELS.md)の

$$
             e^{tL}U P U e^{tL},\qquad
                       P U e^{2tL} U P
$$

に対応する候補の作用を、今度は $P$ に $I_w$ を使って作る。各因子の $L^1$ ノルムは有界なので、前節から積についても (2) の第一の誤差を得る。残る二つは既に得た積の評価である。時刻ゼロと十分大きい固定時刻で、どの異なる二場所 $i,j$ と $j$ の調和列に対しても (3) に必要な倍率の順序が少なくとも一方で成立する。従って (1) が全ての列について示された。

## 4　角度と跳躍数

[異色の大きい率を切った評価](ROOTS-DIFFUSION-CUT.md)の (6) を $L^1$ で使う。$W-J=O_2(\sqrt s)$、切った行列は $L^1$ 有界であるから、(1) により同式の誤差が $O_1(\sqrt s)$ になる。傾きが有界な凸関数を運ぶときには一次モーメントの $L^1$ 誤差で足りる。従って[円周までの距離の評価](ROOTS-DIFFUSION-DEFICIT.md)の第 3 節で

$$
                 d'=\sqrt s+\sum_i\int M_i\,d\pi
$$

を使える。具体的に、場所の中での $G_i$ の積分は $O(\epsilon)=O(\sqrt s)$、そこでの $|p_i-1|$ と外での五列の長さの積分はともに (1) により $O(\sqrt s)$ である。角度を運ぶ費用も一辺 $O(\sqrt s)$ なので

$$
         d'\le C(N^{-2}\sqrt{d'}+N^{-4}+N\sqrt s).
$$

$N=\lceil s^{-1/10}\rceil$ で $d'\le C s^{2/5}$。こうして

$$
   \||Z_i|-I_i1\|_2^2+\|T_i-Z_i^2\|_2^2\le C s^{2/5},
                     \qquad A(s)\ge c s^{-2/5}.                  \qquad\text{(4)}
$$

最後の換算は跳躍数の評価第 2 節の通りで、そこでの $O(\sqrt\epsilon)$ の誤差は $O(s^{2/5})$ に吸収できる。
