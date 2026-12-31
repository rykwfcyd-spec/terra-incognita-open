# Prescribing one letter at a time during a wait

[Finite sampling](README.md) · [Common exponential](EXPONENTIAL.md) · [A finite delay](DELAY.md)

Let $`P_t`$ be the equilibrium semigroup, $`U`$ the isometry from the finite prediction space $`V`$, $`Q`$ the generator on $`V`$, $`e`$ the constant unit vector and $`E_c`$ the letter projections. Use the same letter for a projection on either space. Write $`T_t=e^{tQ}`$, $`e_c=E_c e`$, $`\pi_c=\|e_c\|^2`$. Keep only letters of positive probability. We assume $`\ker Q=\mathbb R e`$.

A word on an interval of length $`b`$ is a wait with letter projections at any finite list of times in the interval. A signed word sum uses real coefficients. For a sum $`W`$, write $`W(s,c)`$ for the same sum with one extra projection $`E_c`$ at time $`s`$. Inserting it at an existing time is unambiguous since the projections commute. On $`V`$ these matrices depend continuously on $`s`$. On the hidden space their absolute kernels are dominated by $`C P_s E_c P_{b-s}`$ in backward order, where $`C`$ is the sum of the absolute coefficients. Without the extra projection the bound is $`C P_b`$. The [fixed-time span](PROOF.md#2-what-fits-inside-one-time-interval) gives every matrix on $`V`$ on every interval of positive length.

## 1. A density lemma for scalar marginals

Use backward order in this section, writing the earliest operator on the left. Work on $`V`$. Take all finite sums of pairs
```math
\left(v^*W,\ (v^*W(s,c)e)_c\right),\qquad We=0,
                                                               \qquad\text{(1)}
```
where $`v`$ is arbitrary and $`W`$ can be a signed word sum. Their closure in row norm and uniform norm is exactly the pairs $`(r^*,f)`$ satisfying
```math
r^*e=0,\qquad \sum_c f_c=0,\qquad f_c(0)=0,\qquad
 f_c(b)=r^*e_c,\qquad f_c\in C[0,b].                         \qquad\text{(2)}
```
The row in this approximation can be made exact. For any fixed finite list of pairs one can use fixed approximations and take their linear combinations.

**Proof.** Conditions (2) follow by summing the masks and evaluating the two ends. To prove density, take a continuous linear functional vanishing on (1). By the representation of linear functionals on continuous functions by finite signed measures, it gives a vector $`u`$ and measures $`\mu_c`$ such that
```math
Wu=\sum_c\int W(s,c)e\,d\mu_c(s)
                     \qquad\text{whenever }We=0.           \qquad\text{(3)}
```
Remove atoms at $`0`$ and $`b`$ by (2), adjusting $`u`$ for the latter. We show that the measures on $`(0,b)`$ all agree and the adjusted $`u`$ is scalar times $`e`$.

For any suffix starting at $`0\le t\lt b`$, interpret its times as absolute. There is a matrix $`M_t`$ with
```math
W u-\sum_c\int_{[t,b]} W(s,c)e\,d\mu_c(s)=M_t W e       \qquad\text{(4)}
```
for every signed sum on that suffix. Indeed for $`We=0`$, prepend the free wait $`T_t`$. Every insertion strictly before $`t`$ kills $`We`$, so (3) and invertibility of $`T_t`$ give zero for the left side. The map $`W\mapsto We`$ is onto by the fixed-time span for $`t\lt b`$. At $`t=b`$ only products of letter masks occur. In what follows we use (4) only for $`t\lt b`$.

Adding a mask at $`t`$ on the left in (4) shows $`[M_t,E_c]=0`$ for every $`c`$. Atoms at $`t`$ obey this identity as well. For $`0\le s\lt t\lt b`$, prepend a free wait from $`s`$ to $`t`$ to obtain
```math
M_s T_{t-s}=T_{t-s}M_t-
   \sum_c\int_{[s,t)} T_{v-s} E_c T_{t-v}\,d\mu_c(v).         \qquad\text{(5)}
```
Thus $`T_t M_t T_{-t}`$ has bounded variation with increments given by the conjugated measures. In the interior, in the sense of matrix measures,
```math
dM=[M,Q]\,dt+\sum_c E_c\,d\mu_c.                \qquad\text{(6)}
```
All matrices have the left-continuous convention from (5).

Write $`D=\sum_c E_c Q E_c`$, $`J=Q-D`$. Since $`M`$ is block diagonal, the off-diagonal part of (6) gives $`[M,J]=0`$ almost everywhere, hence throughout the interior by left continuity. Therefore also $`[dM,J]=0`$. For $`K=J_{cd}\ne0`$ we have $`M_c K=K M_d`$ and $`M_d K^*=K^* M_c`$. Take the trace inner product of the $`cd`$ block of $`[dM,J]`$ with $`K`$. The term from $`[M_c,D_c]K`$ gives zero because $`M_c`$ commutes with $`KK^*`$, and the term from $`K[M_d,D_d]`$ gives zero for the same reason with $`K^*K`$. The remaining equation is
```math
\|K\|_{\rm HS}^2(d\mu_c-d\mu_d)=0 .
```
The graph of the nonzero blocks is connected. Otherwise the restrictions of $`e`$ to its different components would be independent null vectors of $`Q`$. The measures thus agree.

In (6) the measure term is now scalar. Consequently $`M_0`$ commutes with every $`T_t E_c T_{-t}`$ in the interior. Products of these span the full matrix algebra by the fixed-time span, so $`M_0`$ is scalar. Equation (4) at zero gives $`Wu`$ equal to a fixed scalar times $`We`$ for every $`W`$. Thus $`u`$ is a multiple of $`e`$ and its contribution on (2) vanishes. Hahn–Banach proves density. To make the row exact, fix word sums for a basis of rows in $`e^\perp`$ using the fixed-time span, for instance by prescribing $`W=e r^*`$ and $`v=e`$. Correct the small remaining row error in this basis. The additional uniform error tends to zero. $`\square`$

## 2. A common final density

From now on words act **forward on columns** with the earliest operation on the right. On the hidden space let $`g_0\ge0`$ be any bounded probability density, $`x=U^*g_0`$. Let $`\tau>0`$ and $`l>\tau`$ be fixed. Put
```math
p_c(s)=e_c^* T_s x,\qquad 0\le s\le\tau .
```
There exist bounded nonnegative densities $`g,g_{s,c}`$ such that
```math
\begin{aligned}
 &\sum_c g_{s,c}=g,\qquad U^*g_{s,c}=T_{\tau-s} E_c T_s x,
 \\ &g\ge\eta\,1,\qquad
 P_{t-\tau+s}g_{s,c}\ge \eta' p_c(s)\,1
           \qquad(t\ge l).                                   \qquad\text{(7)}
 \end{aligned}
```
Here $`\eta,\eta'>0`$ are independent of $`g_0`$. The sum is the same for every choice of $`s`$. Only one prescribed letter at one time is required in each decomposition. In particular $`U^*g=T_\tau x`$ and $`\pi(g_{s,c})=p_c(s)`$.

Split the interval into two halves of length $`b=\tau/2`$. We construct two signed word sums $`D_1,D_2`$ on these halves. We use these names both for their hidden actions and their restrictions. All bounds on their absolute coefficient sums will be independent of $`g_0`$.

### First half

We require $`D_1 x=e`$ and
```math
a_c(s)=e^*D_1(s,c)x\ge k p_c(s)              \qquad\text{(8)}
```
for some fixed $`k>0`$. Start with the free wait. Choose $`D_1`$ by adding terms in the following way. Set $`h=b/2`$. For each pair in (1) on $`[0,h]`$, first use a sum on $`[0,h]`$ with matrix $`v e^*`$, then the transpose of the backward sum $`W`$ on $`[h,b]`$. This transpose has the forward order at the same times by reversibility. The added terminal vector is $`W^*v`$, since $`e^*x=1`$. The extra one-letter mass is zero before $`h`$ by $`We=0`$, and on the second part it is $`v^*W(s-h,c)e`$.

Apply (1)–(2) with row $`(e-T_b x)^*`$ and profiles
```math
f_c(u)=(u/h)\, e_c^*(e-T_{h+u} x)
                      \qquad(0\le u\le h).
```
These sum to zero and have the required endpoints. They interpolate the free probabilities toward $`\pi_c`$. For $`s\ge h`$, $`p_c(s)`$ is bounded below uniformly in the initial density by the [fixed-time replacement](PROOF.md#adding-independent-replacement-at-a-fixed-lag) applied to $`1_c`$. Thus a sufficiently small fixed uniform error gives (8). The row is exact. Uniform coefficient bounds follow by writing the pairs as linear combinations of finitely many fixed pairs over the affine space $`e^*x=1`$ and using boundedness of $`x`$.

### Second half

Use local time $`0\le v\le b`$. We require $`D_2|_V=ee^*`$ and nonnegative functions $`b_c(v)`$ with
```math
\sum_c b_c(v)=1,\quad U^* b_c(v)=D_2(v,c)e,\quad
 P_{t-b+v}b_c(v)\ge k'1\qquad(t\ge l) .                    \qquad\text{(9)}
```
Again start with the free wait. We can change its matrix by $`ee^*-T_b`$ while making the inserted vectors $`D_2(v,c)e`$ approximate
```math
(1-v/h)\pi_c e+(v/h) T_{b-v} e_c
                         \qquad(0\le v\le h)                 \qquad\text{(10)}
```
to arbitrary uniform accuracy. On $`h\le v\le b`$ we can keep them exactly $`T_{b-v}e_c`$.

Indeed use (1) row by row. For a desired row of $`ee^*-T_b`$, use $`W`$ on the first $`h`$ in forward order with time reversed, so the matrix is exactly the backward matrix $`W`$ from (1). Follow it by a word sum with just the chosen row $`v_0^*`$ nonzero, where $`v_0`$ denotes the vector in (1). Its added row is $`v_0^*W`$ and its insertion acting on $`e`$ has just the chosen coordinate $`v_0^*W(h-v,c)e`$ on the first part. On the second part it is zero since $`We=0`$. The desired profiles after subtracting $`T_{b-v}e_c`$ and reversing time satisfy (2). This proves the assertion with exact rows.

For $`0\le v\le h`$ there are functions of sum 1 with projections (10), all bounded below by a fixed positive number. Use the corresponding mixture of the constant $`\pi_c`$ and the fixed-time replacement kernel at lag $`b-v`$ applied to $`1_c`$. The available floor is uniform since $`b-v\ge h`$. Add $`U`$ times the small vector errors to obtain (9), retaining a positive lower bound. The errors sum to zero since $`D_2 e=e`$. On the second part simply take $`b_c(v)=P_{b-v}1_c`$. Then $`P_{t-b+v} b_c(v)=P_t1_c`$ has a uniform positive lower bound. This proves (9).

### Combining the two halves

Let $`D=D_2 D_1`$ and use the sums on the hidden space. Define
```math
\begin{aligned}
 g&=P_\tau g_0-\eta Dg_0+\eta\,1,
 \\ g_{s,c}&=P_{\tau-s}E_c P_s g_0-\eta D(s,c)g_0+
 \eta\begin{cases}
           a_c(s)\,1 & 0\le s\le b,
           \\ b_c(s-b) & b\lt s\le\tau .
       \end{cases}
 \end{aligned}                                               \qquad\text{(11)}
```
For $`\eta>0`$ small enough the first two terms in each line have nonnegative sum by the coefficient bounds. The last terms sum over letters to $`\eta\,1`$. On the first half the projection of $`D(s,c)g_0`$ is $`ee^*D_1(s,c)x=a_c(s)e`$, and on the second half it is $`D_2(s-b,c)e`$ since $`D_1 x=e`$. Thus the projections in (7) hold. The pointwise bounds follow from (8), (9) and $`p_c(s)\le1`$. This proves (7).
