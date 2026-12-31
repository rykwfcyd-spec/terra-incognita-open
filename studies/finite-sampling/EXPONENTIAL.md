# One finite exponential for every gap above a prescribed minimum

[Finite sampling](README.md) · [Fixed-time span](PROOF.md#2-what-fits-inside-one-time-interval) · [Single-letter marginals](MARGINALS.md) · [Finite delay](DELAY.md)

**Theorem.** Under the assumptions of [Theorem 1](PROOF.md#1-statements), for every $`a>0`$ there are a finite set with positive probability masses, a letter at each point and one real matrix $`H`$, self-adjoint in these masses, such that $`H1=0`$ and $`e^{tH}`$ is stochastic for every $`t\ge a`$. These matrices reproduce the probabilities of every word with successive gaps at least $`a`$. In the simple case all entries of $`e^{tH}`$ are strictly positive for $`t\ge a`$.

The matrix can depend on $`a`$. A negative entry of the exponential before $`a`$ is compatible with the theorem.

## 1. From a strict density bound to a finite matrix

Use the simple case by the [invariant partition](PROOF.md#1-statements). Write $`G`$ for the hidden generator, $`P_t`$ for its semigroup, $`U`$ for the isometric inclusion of the finite prediction space $`V`$, $`T_t=e^{tQ}`$ for the action on $`V`$, $`e`$ for the constant unit vector and $`W=UU^*`$. Let $`X`$ be the bounded evaluation column, so $`(Uv)(x)=X(x)^*v`$. Use $`[l,L]=[a/2,3a]`$. A product density is a finite sum of tensor products of bounded functions, interpreted as an operator kernel relative to the underlying measure. All density comparisons are almost everywhere in the spatial variables for each indicated time.

We first give a sufficient condition. It also applies to a probability space with extra atoms. Suppose $`G_0`$ generates a self-adjoint positivity preserving semigroup with norm at most $`e^{Ct}`$ on bounded functions, with generator bounded above. Let $`G_1=G_0+K`$ for a symmetric product density $`K`$. Suppose there is a bounded prediction isometry $`U_1`$ respecting the letter projections with $`U_1 e`$ bounded below by a positive constant and $`G_1 U_1=U_1 Q`$. Suppose
```math
e^{tG_1}-e^{tG_0}\ge c\,1\otimes1
                        \qquad(l\le t\le L),\quad c>0.        \qquad\text{(1)}
```
Then the conclusion holds.

Indeed for small $`\delta>0`$ put $`R_i=(I-\delta G_i)^{-1}`$ and $`A_i=(R_i-I)/\delta`$. Each resolvent averages its semigroup against an exponential wait with mean $`\delta`$. The difference of semigroups has a bounded density of norm at most
```math
e^{Ct}\big(\exp(t\|K\|_{\rm dens})-1\big)
```
by the series of ordered insertions of $`K`$, using self-adjointness on the right. Here the density norm is the essential supremum. The difference $`e^{tA_1}-e^{tA_0}`$ averages the original difference at a sum of independent exponential waits with Poisson count of mean $`t/\delta`$. This random time has mean $`t`$, variance $`2t\delta`$ and exponential moment $`\exp(tb/(1-b\delta))`$ at fixed $`b`$ for small $`\delta`$. Uniformly on $`[a,2a]`$, Chebyshev and Cauchy–Schwarz thus give a lower density bound $`c/2`$. These averages can be taken in pairings against nonnegative functions. Correct $`A_1`$ by the product kernel
```math
U_1[Q-Q(I-\delta Q)^{-1}]U_1^* .
```
Only the action on the reducing subspace changes and the exponential changes by $`O(\delta)`$ in density on the band. Also $`A_1-A_0=R_1 K R_0`$ is a product density. We now have a bounded generator $`A_0+C_1`$ acting as required, with $`C_1`$ a product density and a strict lower bound on the exponential difference from $`A_0`$ on $`[a,2a]`$.

For clarity, compress by conditional averaging $`E`$ on finite letter-respecting partitions. In the exponential series, after taking out the common scalar $`\exp(-t/\delta)`$, approximate only terms with at least one occurrence of $`C_1`$. Their density norms have a summable factorial bound uniform over partitions, by the row and transpose row bounds of $`R_0`$ and the density bound of $`C_1`$. At fixed truncation order approximate each $`R_0^j f`$ uniformly by its cell means for every factor $`f`$ of $`C_1`$ through that order. Also approximate $`U_1`$ uniformly. This is possible by joint quantization. Iteration gives uniform approximation of the corresponding compressed terms since each of them contains a product density. The compressed exponential difference thus retains a positive lower bound. The reference exponential stays nonnegative by positivity of $`E R_0 E`$.

Normalize the averaged columns $`E U_1`$ to an isometry $`U_E`$ by multiplying on the right by the inverse square root of their Gram matrix, which commutes with letter projections and tends to $`I`$. For the compressed matrix $`A`$ the defect $`D=U_EQ-AU_E`$ tends to zero uniformly by the row bounds. Add $`DU_E^*+U_E D^*-U_E(U_E^*D)U_E^*`$, which restores the action exactly since $`U_E^*D`$ is symmetric. This changes the exponential by an arbitrarily small density on the compact interval, again by bounded row and column norms. With $`v=U_E e>0`$, conjugate the result by $`\mathrm{diag}(v)`$ on the right and its inverse on the left, divide evaluations by $`v_i`$ and multiply cell masses by $`v_i^2`$. They sum to one. This gives $`H1=0`$, the required symmetry and strict positivity on $`[a,2a]`$, hence on $`[a,\infty)`$ by composition. Intertwining the waits and masks gives every stated probability.

## 2. What a separating functional would have to satisfy

Suppose the conclusion fails. For a product density $`B`$ put
```math
{\mathcal J}_t(B)=t^{-1}\int_0^t P_s B P_{t-s}\,ds .
```
We will use a symmetric positive normalized linear functional $`m`$ on bounded families of bounded densities indexed by $`t\in[l,L]`$, with the supremum of their density norms. Integrate the time variables inside a family **before** applying $`m`$. Products and time integrals can be formed in $`L^2(\pi\otimes\pi)`$ with the indicated uniform bounds. Put $`Y(B)=m(({\mathcal J}_t(B))_t)`$ and denote $`Y(f\otimes g)`$ by $`Y(f,g)`$. We claim that one such functional satisfies
```math
Y(W)=Y((I-W)B(I-W))=0                           \qquad\text{(2)}
```
for every product density, together with the inequalities below.

Use any finite symmetric matrix $`H`$ with $`e^{tH}`$ strictly positive on the band, any matrix $`M`$ with its columns in individual letter spaces and $`M^*e>0`$, and any bounded columns $`F`$ satisfying
```math
U^*F=QM-MH,\qquad
 \int_0^t P_{t-s}F e^{sH}\,ds\ge c_F\,1
                 \quad(l\le t\le L),\quad c_F>0 .
```
Define
```math
\begin{aligned}
 D&=U(QMM^*-MM^*Q)/2-FM^*,
 \\ B_F&=D U^*+U D^*-U(U^*D)U^*,
 \\ {\mathcal Z}_{H,t}(F)&=\frac1t\int_{\substack{s,r\ge0\\s+r\le t}}
                    P_s F e^{(t-s-r)H} F^* P_r\,ds\,dr .
 \end{aligned}
```
Then the required inequalities are
```math
Y(B_F)+m(({\mathcal Z}_{H,t}(F))_t)\le0 .           \qquad\text{(3)}
```
Here $`U^*D=MHM^*-(QMM^*+MM^*Q)/2`$ is symmetric, so $`B_F U=D`$.

To see the claim, take the linear combinations of the families in (2) after applying $`\mathcal J_t`$ to their arguments, using symmetric $`B`$. Add the conic hull of the families $`\mathcal J_t(B_F)+\mathcal Z_{H,t}(F)`$. Unless some such sum has a strictly positive uniform lower bound, separation from the open positive cone gives $`m`$. Indeed the separating functional is nonnegative on nonnegative families and nonpositive on the indicated cone. Normalize it at the constant family and symmetrize in the endpoints. This also gives (2) for nonsymmetric $`B`$.

We show that a strictly positive sum would suffice for (1). Absorb the square roots of positive conic coefficients into $`M,F`$. Concatenate columns and use the block diagonal $`H`$ of the finitely many tests. Let $`B_*`$ be the sum of their $`B_F`$ and the linear directions $`\theta W+(I-W)B(I-W)`$. On the original space with finitely many new points of unit mass consider
```math
L'=\begin{pmatrix}
 G-\sigma^2\theta I+\sigma^2 B_*&\sigma F
 \\ \sigma F^*&H+\sigma N
 \end{pmatrix},\qquad
 U'=\begin{pmatrix}
 U(I-\sigma^2 MM^*)^{1/2}\\ \sigma M^*
 \end{pmatrix}.
```
The diagonal blocks of $`N`$ are zero. Between distinct tests $`i,j`$ put $`N_{ij}=v_i v_j^*`$ with $`v_i`$ a strictly positive leading eigenvector of $`H_i`$. Such vectors exist by positivity of $`e^{lH_i}`$ and symmetry. Thus the first-order terms of the exponential between distinct tests have strictly positive entries, being integrals of positive scalar multiples of $`v_i v_j^*`$.

The isometry $`U'`$ respects letter projections and $`U'e`$ has a strictly positive lower bound for fixed small $`\sigma>0`$. The upper block of $`R=U'Q-L'U'`$ is $`O_\infty(\sigma^4)`$ by expanding the square root and using $`B_F U=D`$. The lower block is $`O(\sigma^2)`$. Add $`R(U')^*+U'R^*-U'((U')^*R)(U')^*`$ to $`L'`$ to obtain $`G_1 U'=U'Q`$. This product correction is $`O(\sigma^3)`$ on the original square and $`O(\sigma^2)`$ elsewhere.

For $`G_0`$ take $`G-\sigma^2\theta I`$ and the scalar $`-\beta I`$ on the new points, with $`\beta`$ so large that the new diagonal exponential is strictly below every diagonal of $`e^{tH}`$ on the band. In the exponential difference the term on the original square is $`\sigma^2 t`$ times the chosen sum of families, up to $`O(\sigma^3)`$ in density. The double insertion in $`F,F^*`$ gives exactly the triangle above. On the original-to-new rectangle the first-order term is the transfer in the test, times $`\sigma`$. Between different tests the first-order term was just computed, and on each new test block there is a strictly positive difference already at order zero. All remainders are uniform by expansion in bounded product perturbations around the block diagonal evolution with $`G,H`$. Its row and transpose row norms are bounded for $`0\le t\le L`$. In the absence of tests use only the original block. Rescaling the finite total measure to probability and the isometry accordingly gives (1), a contradiction. This proves the claim.

## 3. A bound on shorter cuts

Let $`w(f)=Y(f,1)`$ and
```math
Z(B)=m\left(\left(\frac1t\int_{s,r\ge0,\ s+r\le t}
                                       P_s B P_r\,ds\,dr\right)_t\right).
```
On nonnegative product densities one has
```math
Z(B)\le C(\pi\otimes w+w\otimes\pi+\pi\otimes\pi)(B).
                                                               \qquad\text{(4)}
```
Indeed take $`H=-\lambda`$ a fixed negative scalar with large absolute value, and a letter of positive probability. For bounded $`g\ge0`$ with $`p=\pi(g)>0`$, let $`M=y=C_0 p e_c`$, $`F=f=g-Wg+U(Q+\lambda I)y`$. The transfer of the last term is $`U(T_t-e^{-\lambda t}I)y`$. By fixed-time replacement $`U T_t e_c`$ has a uniform positive lower bound on the band. Also $`\|Wg\|_\infty\le C p`$. Choose $`\lambda`$ and then $`C_0`$ sufficiently large to satisfy the transfer condition. We have $`\|f-g\|_\infty\le C p`$ and $`|Y(B_F)|\le C(pw(g)+p^2)`$. Integrating in $`r`$ gives $`Z(g\otimes1)\le Lw(g)`$. The exponential weight in (3) lies between $`e^{-\lambda L}`$ and one. Thus $`Z(g\otimes g)\le C(pw(g)+p^2)`$. Use the sum of $`g/\pi(g)`$ and $`h/\pi(h)`$ for two nonnegative functions and keep the cross terms. This gives (4) on rectangles, then on all nonnegative product densities by uniform step approximation. All sums of products against $`w`$ have their usual iterated meaning on this space.

## 4. The cut marginal is countably additive

The key point is that the same functional must work for every finite delay in [the entrance construction](DELAY.md). First note the identity
```math
Y(1_A W)=O(\pi(A))                    \qquad\text{(5)}
```
where $`1_A`$ acts by multiplication. To see this, define for any bounded multiplier $`J`$
```math
\Lambda(J)=Y(JW+WJ-WJW).
```
For $`J\ge0`$ replace $`J`$ by $`J E`$ in this expression, where $`E`$ averages on a partition approximating both $`U`$ and $`JU`$ uniformly. By (2) the resulting value is $`Y(JE)\ge0`$ and the projected densities converge uniformly. Hence $`\Lambda`$ is positive, and $`\Lambda(I)=0`$ makes it zero. Symmetry gives $`2Y(1_AW)=Y(W1_AW)`$, proving (5) by boundedness of $`U`$.

Fix $`0<\tau\lt l/16`$ and $`\epsilon>0`$. Partition the evaluation support into finitely many cells of diameter at most $`\epsilon`$, with representatives $`x_i`$ in the support. For each use [the finite delay](DELAY.md), denoting its data by $`H_i,M_i,F_i,a_i`$ with common $`\eta`$ as there. The rates and sizes may differ. For a measurable set $`A`$ let $`f_i`$ be its indicator restricted to the inverse image of cell $`i`$. Then $`\sum_i f_i=1_A`$ almost everywhere. We will let $`\pi(A)`$ tend to zero.

For each $`i`$ separately replace $`F_i`$ by
```math
F_i+R(f_i-Wf_i)a_i^*
```
for fixed $`R>0`$. The projection does not change. For small enough $`\pi(A)`$ this is an admissible test, since $`e^{sH_i}a_i\ge0`$ for $`0\le s\le L`$ and $`\|Wf_i\|_\infty=O(\pi(A))`$. The linear change to $`Y(B_F)`$ is $`-2R Y(f_i,U M_i a_i)+O_R(\pi(A))`$. In the triangle the quadratic term is nonnegative up to $`O_R(\pi(A))`$ because $`a_i^*e^{uH_i}a_i\ge0`$. The cross term divided by $`2R`$ is, up to $`O_R(\pi(A))`$,
```math
C_i=m\left(\left(\frac1t\int_{s,u\ge0,\ s+u\le t}
       P_s f_i\otimes P_{t-s-u} F_i e^{uH_i}a_i\,ds\,du\right)_t\right).
```
Thus (3), after summing, gives
```math
\sum_i C_i\le \sum_i Y(f_i,UM_i a_i)
                             +C_{\epsilon,\tau}/R+O_R(\pi(A)).
                                                               \qquad\text{(6)}
```
The fixed tests determine the constant independent of $`R,A`$.

The first term on the right differs from $`Y(1_AW)`$ by at most $`2\epsilon\|X\|_\infty`$, because $`M_i a_i`$ is within $`2\epsilon`$ of the evaluation at each point of its cell. On the left use the lower bound in (2) of the delay construction. When $`s\le t-2\tau`$, integrating the probability density in $`u`$ gives at least $`1/2`$. The discarded end has relative length at most $`2\tau/l`$. Positivity and $`\sum f_i\le1`$ give
```math
\sum_i C_i\ge
                  \frac{\eta}{2}\big(w(1_A)-2\tau/l\big)-L\epsilon .
```
In this estimate $`\eta`$ depends on $`\tau`$ but not on the partition or $`\epsilon`$. By (5) and (6), taking first the upper limit as $`\pi(A)\to0`$, then $`R\to\infty`$, then $`\epsilon\downarrow0`$ yields
```math
\limsup_{\pi(A)\to0}w(1_A)\le 2\tau/l .
```
Since $`\tau`$ is arbitrary, $`w`$ is uniformly absolutely continuous with respect to $`\pi`$. This gives countable additivity and a density $`\rho\in L^1(\pi)`$ of integral one.

## 5. A countably additive cut marginal is impossible

We use two independent averages of durations. Put $`d_0=l/6`$ and
```math
\Omega(B)=m\left(\left(\frac1{td_0}\int_{d_0}^{2d_0}
                       \int_0^{t-d} P_s B_d P_{t-d-s}\,ds\,dd\right)_t\right).
```
For a nonnegative product density independent of $`d`$ we have $`\Omega(B)\le Z(B)/d_0`$ by a change of variables. Also $`\Omega(f\otimes1)\le w(f)`$ for $`f\ge0`$.

Let $`E`$ be conditional averaging on a partition of evaluation diameter $`\epsilon`$ with at most $`C\epsilon^{-r}`$ cells, $`r=\dim V`$. Remove cells with mass less than $`\epsilon^{r+1}`$ to form $`E'`$ by using zero there. The discarded union has mass $`O(\epsilon)`$. From (2) we get
```math
Y(E)=Y(WE+EW-WEW)=Y(W)+O(\epsilon)=O(\epsilon),
```
since $`EU-U`$ is uniformly small. Translating a cut in the time integral gives
```math
\Omega(P_d E')\le Y(E')\le C\epsilon,\qquad
 Y(P_b E')\le 2\Omega(P_{d+b} E')\qquad (0\le b\le d_0).    \qquad\text{(7)}
```
For the second inequality a cut of total length $`t+b`$ has at least one side of length at least $`d+b`$, since $`2d+b\le5d_0\lt l`$. Use the two sides and symmetry. These inclusions also hold with the $`b`$ integral taken before $`m`$.

### The bounded part

Fix $`T>0`$ and put $`A=\{\rho>T\}`$, $`B=A^c`$, using indicators as multipliers. We claim that for a fixed $`b_0\in(0,d_0)`$ independent of $`T`$,
```math
\Omega\left(1_B\int_0^{b_0}P_{d+b}E'\,db\right)
                          \longrightarrow0 .                \qquad\text{(8)}
```
To prove this, split $`[d_0,2d_0]`$ into $`O(\epsilon^{-n})`$ intervals of length at most $`d_0\epsilon^n`$, with $`n=2r+4`$. Freeze $`d`$ only in the factor $`P_{d+b}`$ at the left endpoint $`d_j`$ of each interval. The corresponding expression before integration in $`b`$ is
```math
F(z)=\sum_{j,C}\frac{\langle v_{jC},P_{d_j+z}1_C\rangle}{\pi(C)},
               \qquad 0\le v_{jC}\le T,                     \qquad\text{(9)}
```
at $`z=b`$. Here the linear functional on the first factor, keeping $`1_C`$ in the second, restricting $`d`$ in $`\Omega`$ to interval $`j`$ and multiplying the first factor by $`1_B`$, has a density $`v_{jC}`$ bounded by $`T`$ because it is dominated by $`1_B w`$. The frozen $`b`$ integral gives exactly the integral of (9), by the same bounded linear functionals on $`L^2(\pi)`$, or by uniform approximation of the time integral in $`L^2`$ with the density bound.

For real $`-d_0/4\le b\le d_0`$ the freezing costs $`O_T(\epsilon^3)`$, also under integration in $`b`$. In fact for $`d_0/2\le u\le4d_0`$ the pointwise supremum of $`|\partial_u P_u 1_C|`$ has bounded $`L^2`$ norm uniformly in $`C`$. Bound it by the absolute derivative at the left endpoint plus the integral of the absolute second derivative. The spectral theorem gives both norm bounds. This uses an absolutely continuous version in $`u`$, obtained by integrating the $`L^2`$ derivatives. Thus a common majorant for the pointwise errors in each first factor has $`L^1`$ norm $`O(\epsilon^n)`$. Use the first marginal bound on $`B`$ (truncating the majorant at 2) and sum over cells with their inverse masses. The same domination justifies the integrated estimate without interchanging $`m`$ with an external integral.

By (7) and the freezing bound, $`F(0)=O_T(\epsilon)`$. For $`\mathrm{Re}z>-d_0/2`$, self-adjoint spectral calculus makes $`F`$ holomorphic with bound $`C T\epsilon^{-n-2r-1}`$. For $`0\lt u\lt v`$ and nonnegative functions $`f,g\in L^2`$, we use
```math
\langle f,P_u g\rangle
 \le\langle f,P_v g\rangle^{u/v}
              \left(\|f\|_2\|g\|_2\right)^{1-u/v}.           \qquad\text{(10)}
```
This follows from [Sağlam, Theorem 1.3](https://arxiv.org/pdf/1808.06717#page=3). For a rational ratio take even integers $`j\lt k`$ with $`j/k=u/v`$. Compress $`P_{v/k}`$ on an increasing sequence of finite partitions generating the sigma field modulo null sets. In the normalized indicator basis each compression is symmetric and entrywise nonnegative. The theorem gives (10) for the two powers on the compressed nonnegative vectors. Strong convergence at fixed powers gives the assertion, and continuity gives real ratios.

Apply (10) to (9) at $`z=-x`$ with $`0\lt x\le d_0/4`$. All norm products are at most $`T`$, so the common smaller exponent $`\alpha=1-x/d_0`$ suffices. Summing by Hölder gives
```math
F(-x)\le F(0)^\alpha
                       (C T\epsilon^{-n-2r-1})^{1-\alpha}.
```
Hence $`F=O_T(\epsilon^{1/2})`$ on a fixed interval $`[-u,0]`$ independent of $`T`$. To propagate this past zero, compose $`F`$ with
```math
z=-u/2+u(\zeta+\zeta^{-1})/4
```
on $`1\le|\zeta|\le2`$, reducing $`u`$ so the image lies in the holomorphic domain. On the inner circle the small bound holds. On the outer circle use the polynomial bound. By the three-circles theorem the bound on $`|\zeta|=\sigma`$, $`1<\sigma<2`$, is
```math
O_T\left(\epsilon^{(1-\log_2\sigma)/2-(n+2r+1)\log_2\sigma}\right).
```
Choose $`\sigma`$ giving a positive exponent. The real images between radii 1 and $`\sigma`$ include a fixed interval $`[0,b_0]`$, shrinking $`b_0`$ if needed. This proves (8).

### Removing the density cutoff

For the other part, bound the integral over $`b`$ by $`\int_{d_0}^{3d_0}P_u E'\,du=K`$, independently of $`d`$. Both row and transpose row sums of $`K`$ are at most $`2d_0`$. Consequently
```math
\Omega\left(1_A\int_0^{b_0}P_{d+b}E'\,db\right)
 \le Z(1_A K)/d_0\le C\{w(1_A)+\pi(A)\} .                   \qquad\text{(11)}
```
Indeed in (4) the term with $`\pi\otimes w`$ is bounded by
```math
\int \rho K^*1_A\,d\pi
 \le 2d_0 w(1_A)+2d_0 T\pi(A)\le4d_0 w(1_A).
```
The extra average in $`b`$ makes it possible to use (4) on a density independent of $`d`$.

Integrate (7) on $`[0,b_0]`$ before applying $`m`$, then use (8) and (11). Sending $`\epsilon`$ to zero and then $`T`$ to infinity gives
```math
\lim_{\epsilon\downarrow0}
                  Y\left(\int_0^{b_0}P_b E'\,db\right)=0 .
```
The limit is $`\int_0^{b_0}Y(U T_b U^*)\,db`$. To see this, apply (2) as in the formula for $`Y(E)`$ above. The columns of $`E'U-U`$ are uniformly bounded and tend to zero in $`L^1(\pi)`$. Applying $`P_b`$ preserves both estimates uniformly. Truncating $`\rho`$ shows convergence in $`L^1(w)`$ too, so all the projected errors vanish. The same argument for each fixed $`b\ge0`$ gives $`Y(U T_b U^*)\ge0`$ by positivity of $`Y(P_b E')`$.

Finally $`Y(U T_b U^*)`$ is a finite sum of real exponentials tending to $`Y(1,1)=1`$ by simplicity. Such a nonnegative analytic function cannot have zero integral on an interval of positive length. This contradiction proves the theorem. $`\square`$
