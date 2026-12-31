# A finite delay with a prescribed entrance

[Common exponential](EXPONENTIAL.md) · [Prescribing single letters](MARGINALS.md)

Use the notation of [the marginal lemma](MARGINALS.md). Let $`G`$ generate $`P_t`$. Fix a band $`[l,L]`$ with $`l>0`$, and fix $`0<\tau\lt l/16`$. Write $`X`$ for the column of evaluation coordinates of $`U`$. For any $`x`$ in the support of its law and any $`\epsilon>0`$ we construct the following finite matrices.

The matrix $`H`$ is real symmetric and $`e^{tH}`$ is strictly positive entry by entry on the band. Each column $`y_i`$ of $`M`$ belongs to one letter space and has $`e^*y_i>0`$. The columns of $`F`$ are bounded real functions on the original space. For some $`c>0`$ we have
```math
U^* F=QM-MH,\qquad
 \mathcal T_t F=\int_0^t P_{t-s}F e^{sH}\,ds\ge c\,1
                         \qquad(l\le t\le L) .                \qquad\text{(1)}
```
The inequality holds in each column. There is a column $`a`$ with $`e^{sH}a\ge0`$ for $`0\le s\le L`$ and
```math
\|Ma-x\|<\epsilon,\qquad
 F e^{sH}a\ \ge\ (\eta k_N(s)-\epsilon)\,1
                         \qquad(0\le s\le L),                \qquad\text{(2)}
```
where $`\eta>0`$ depends only on the original representation, the band and $`\tau`$. Here
```math
k_m(s)=\lambda e^{-\lambda s}(\lambda s)^{m-1}/(m-1)!,
                    \qquad \lambda=N/\tau .
```
The integer $`N`$ can be taken arbitrarily large. In particular $`\int_0^{2\tau}k_N(s)\,ds\ge1/2`$, since this probability density has mean $`\tau`$.

## 1. The data for each level of the delay

Take a bounded probability density $`g_0`$ supported on a single letter with $`\|U^*g_0-x\|<\epsilon/3`$. Restrict the stationary law to evaluations close to $`x`$ and normalize. The finitely many letter sets in evaluation space are separated since $`e_c^*X`$ is their indicator. Put $`z_0=U^*g_0`$. For $`0\le j\le N`$ define
```math
B=I+Q/\lambda,\qquad z_j=B^j z_0,\qquad
 p_{jc}=e_c^*z_j,\qquad y_{jc}=E_c z_j/p_{jc}
                        \quad(p_{jc}>0).
```
For large $`N`$ all $`p_{jc}`$ are nonnegative, their sum at each level is 1, and the omitted blocks have $`E_c z_j=0`$. We have $`z_j=\sum_c p_{jc} y_{jc}`$.

To verify the normalization near the initial time, put $`v(s)=E_c T_s z_0=U^* E_c P_s g_0`$. Its norm is bounded by $`\|X\|_\infty e^*v(s)`$ and $`e^*v(s)>0`$ for $`s>0`$ by fixed-time replacement. Let $`d`$ be the order of $`v`$ at zero. The scalar $`e^*v`$ has the same order with positive leading coefficient. For $`j\lt d`$ we have $`E_c z_j=0`$. For $`j\ge d`$ divide its binomial expansion by $`(j)_d/\lambda^d`$, with $`(j)_d`$ the falling factorial. The result is
```math
\sum_{m\ge0}\frac{(j-d)_m}{\lambda^m}
                       \frac{E_c Q^{d+m} z_0}{(d+m)!}.
```
It differs by $`o(1)`$ uniformly from $`v(s)/s^d`$ at $`s=j/\lambda`$, using the continuous value at zero. Each fixed coefficient converges uniformly, and the tail is dominated by the exponential series since $`(j-d)_m/\lambda^m\le\tau^m`$. Consequently the signs above hold, $`p_{jc}=p_c(j/\lambda)+o(1)`$ uniformly, and for included letters
```math
y_{jc}=v(j/\lambda)/(e^*v(j/\lambda))+o(1).
```
Here $`p_c(s)=e_c^* T_s z_0`$. In particular the columns are uniformly bounded. Also $`B^j-T_{j/\lambda}=o(1)`$ uniformly in $`j`$ by the exponential limit.

We need bounded functions $`g`$ and $`g_{jc}`$, for $`0\le j\lt N`$ and the included letters, satisfying
```math
\begin{aligned}
 &g\ge\eta\,1,\quad U^*g=z_N,\quad
   \sum_c p_{jc}g_{jc}=g,\quad U^*g_{jc}=B^{N-j}y_{jc},
 \\ &P_{t-(N-j)/\lambda}g_{jc}\ge c_1\,1
                             \qquad (l\le t\le L).           \qquad\text{(3)}
 \end{aligned}
```
All functions and their images under $`G`$ can be bounded independently of $`N`$ for fixed $`g_0`$. We do not require $`g_{jc}`$ to be nonnegative at time zero.

Start with the common density $`g^0`$ and functions $`g^0_{s,c}`$ of [the marginal lemma](MARGINALS.md#2-a-common-final-density). Use $`s=j/\lambda`$ and divide $`g^0_{s,c}`$ by $`p_c(s)`$ for each included letter. These quotients need not be uniformly bounded as $`s\downarrow0`$. The following modification keeps the bounds uniform.

For $`s\le\tau/2`$ the vectors
```math
T_{\tau-s} E_c T_s z_0/p_c(s)             \qquad\text{(4)}
```
with $`p_c(s)>0`$ are projections of probability densities with a common positive lower bound. Apply the fixed-time replacement at lag $`\tau-s`$ to $`E_c P_s g_0/p_c(s)`$. They also have such lifts with a common finite upper bound. Average those densities on a fixed finite partition with small evaluation diameter. This changes their projections by at most that diameter, since their masses are one. Restore the projections by adding $`U`$ times the errors. The lower bound survives and the upper bound uses the least mass of this one fixed partition.

Let $`c_0`$ be the initial letter. On a sufficiently short initial interval replace the quotients for $`c\ne c_0`$ by the bounded lifts of (4). Choose the remaining quotient for $`c_0`$ by subtracting the new weighted contributions from $`g^0`$ and dividing by $`p_{c_0}(s)`$. This preserves the projections and a positive lower bound because $`p_{c_0}(s)\to1`$ and $`g^0`$ has a fixed floor. Use these replacements for all letters of positive continuous mass, including those later omitted from a discrete level. Outside the initial interval all nonzero continuous masses are bounded below. We now have uniformly bounded quotients with the common weighted sum $`g^0`$ and a uniform positive lower bound after applying $`P_{t-\tau+s}`$.

Smooth the common density and all quotients by the same resolvent $`(I-\delta G)^{-1}`$ for small fixed $`\delta>0`$. This positive average of waits preserves the lower bounds, commutes with the waits and gives bounded generator images. It changes projections by $`O(\delta)`$ because on the prediction space the resolvent is $`(I-\delta Q)^{-1}`$. Restore each desired projection in (3) by adding $`U`$ times its error, of size $`O(\delta)+o(1)`$ by the preceding normalization. Finally add to every included quotient at a given level the same difference between the corrected common density and the new weighted sum. That difference has zero projection and norm $`O(\delta)+o(1)`$, by the uniform bounds and convergence of the weights, including the zero weights. Choosing $`\delta`$ small and then $`N`$ large proves (3). One can take $`\eta`$ to be half the original floor in the marginal lemma.

Set
```math
d_{jc}=g_{jc}-g-U B^{N-j}(y_{jc}-z_j).
```
Thus $`U^* d_{jc}=0`$, $`\sum_c p_{jc}d_{jc}=0`$, and both $`d_{jc}`$ and $`Gd_{jc}`$ are uniformly bounded.

## 2. A triangular matrix

First use matrices with forward motion down the columns, without symmetry. Throughout this construction set
```math
F=U(QM-MH)+F_\perp,\qquad U^*F_\perp=0.
```
For any such matrices,
```math
{\mathcal T}_t F=U T_t M-UM e^{tH}
             +\int_0^t P_{t-s} F_\perp e^{sH}\,ds.           \qquad\text{(5)}
```
This follows by differentiating $`U T_{t-s} M e^{sH}`$. The following states have diagonal entry $`-\lambda`$ in $`H`$.

**Main levels.** At level $`j=0,\ldots,N-1`$ use one state for each included letter, with column $`y_{jc}`$ in $`M`$. The initial level has just one state, denoted by $`o`$. From each main state at level $`j\lt N-1`$ go to the next level with entries $`\lambda p_{j+1,c}`$ in its rows. At level $`N-1`$ set the column of $`F_\perp`$ equal to $`\lambda(g-U z_N+d_{jc})`$. At earlier levels its column is zero.

**Pairs of chains.** Fix a letter with vector $`y_*=e_c/\pi_c`$. For every $`j\lt N-1`$ and included $`c`$ use a separate pair of chains of length $`N-1-j`$ states each. Every column in $`M`$ here is $`y_*`$. The entry to the next state in each chain is $`\lambda`$. The terminal columns of $`F_\perp`$ are $`+\lambda\gamma d_{jc}`$ and $`-\lambda\gamma d_{jc}`$, respectively, for a small fixed $`\gamma>0`$. Other columns in the chains are zero in $`F_\perp`$. From the main state $`(j,c')`$ put entries
```math
\pm\frac{\lambda}{2\gamma}
                         (1_{\{c=c'\}}-p_{jc})
```
to the respective first states of this pair. All unspecified entries are zero.

Let $`H_0`$ denote this matrix, with corresponding $`F_0`$. A unit input at the first state, written $`a_o`$, evolves with nonnegative entries. At level $`j`$ its distribution is $`e^{-\lambda s}(\lambda s)^j p_{jc}/j!`$. The signed entries to the paired chains cancel at every level. Using $`(\lambda+Q)z_j=\lambda z_{j+1}`$, we obtain
```math
F_0 e^{sH_0}a_o=k_N(s)g.                         \qquad\text{(6)}
```
For a unit input at any main state $`(j,c)`$, the subsequent main levels have their indicated proportions and send zero net input to their chains. The starting level sends a difference through its own pairs. Thus the column of $`F_\perp e^{sH_0}`$ is exactly
```math
k_{N-j}(s)(g-U z_N+d_{jc}).
```
Indeed the contributions through its pairs involve $`d_{jc}-\sum_{c'}p_{jc'}d_{jc'}=d_{jc}`$. At the last level the formula follows directly from the specified column.

For any of the bounded functions $`f`$ with uniformly bounded $`Gf`$ used here,
```math
\int_0^t k_m(s)P_{t-s} f\,ds
                =P_{t-m/\lambda} f+o(1)
            \quad (1\le m\le N,\ l\le t\le L)               \qquad\text{(7)}
```
in essential supremum norm. The variance is $`m/\lambda^2\le\tau/\lambda`$, the means stay below $`l`$, and $`\|P_u f-P_v f\|_\infty\le|u-v|\|G f\|_\infty`$ by integration in $`L^2`$. Also $`e^{tH_0}`$ has column sums in absolute value exponentially small in $`N`$ on the band. In the expansion after removing the diagonal, every path has at most $`2N`$ steps and at most one signed link. The sum of absolute weights after $`k`$ steps, divided by $`\lambda^k`$, is at most $`1+2k/\gamma`$ by summing the possible positions of that link. For $`t\ge l`$ the Poisson lower tail through $`2N`$ is exponentially small since $`\lambda l>16N`$.

Equations (5) and (7) show that on main states $`\mathcal T_t F_0`$ equals $`P_{t-(N-j)/\lambda}g_{jc}+o(1)`$, using $`B^{N-j}=T_{(N-j)/\lambda}+o(1)`$. On the paired chains it equals $`U T_t y_*+O(\gamma)+o(1)`$, since the integral of each $`k_m`$ is one. The latter leading term is uniformly positive by fixed-time replacement. Choose $`\gamma`$ small, then $`N`$ large. Thus (1) has a positive margin independent of $`N`$.

## 3. Positivity on the band and symmetry

Order the main states by level and place the chains after them, each in forward order. Insert one state between these two groups, with diagonal $`-\mu`$, column $`y_*`$ in $`M`$ and zero column in $`F_\perp`$. Choose $`\mu`$ fixed and large enough that $`U(T_t-e^{-\mu t}I)y_*`$ has a positive floor on the band. Put a positive entry $`\alpha=\lambda^{-10}`$ from every main state to the inserted state, and from there to every chain state. Call the resulting matrix $`H_1`$.

The added paths preserve (1) and perturb (6) by $`o(1)`$ uniformly on $`[0,L]`$. Indeed with the inserted state isolated the exponential has absolute column sums $`O(1+N)`$ there by the same path bound. The new entries have maximum absolute column sum $`O(N^2\alpha)`$. Duhamel expansion on $`[0,L]`$ bounds the change in the exponential in this norm by $`O((1+N)^2 N^2\alpha)`$, since the successive terms are bounded by the exponential series with argument $`O_L((1+N)N^2\alpha)`$. The column bounds for $`F`$ before the change are $`O(1+\lambda)`$, and the change to $`F`$ is $`O(N^2\alpha)`$. These estimates suffice also for the integrated transfer. As in (5) we recalculate $`F`$ at each change of $`H`$.

Every entry from a main state to a chain state in $`e^{tH_1}`$ is strictly positive on the band. The original contribution is exponentially small. The path with just the two new links contributes at least
```math
\alpha^2\lambda^{-2}e^{-2-\mu L},
```
by taking the first and last waits between zero and $`1/\lambda`$. All paths through the inserted state have positive weights. From the first state the entire column of $`e^{sH_1}`$ is strictly positive for $`s>0`$, since the original signed contributions cancel there and every state is reached by a positive path.

Fix $`N`$ large enough that all the strict bounds hold and the error in (6) is below $`\epsilon/3`$. Replace $`a_o`$ by $`a_o+\xi\mathbf 1`$ for small $`\xi>0`$. Its orbit is strictly positive throughout $`[0,L]`$. Indeed $`e^{sH_1}\mathbf 1`$ is positive near zero by continuity, and on the remaining compact interval the orbit of $`a_o`$ has a positive minimum. The changes to $`Ma_o`$ and to (6) can each be made smaller than $`\epsilon/3`$.

Now add tiny positive entries everywhere strictly below the diagonal within the main group and within the chain group. All entries of the exponential on and below the diagonal are now positive on the band. Within each group this follows from positive paths. The already strict inequalities are preserved by continuity. Finally for each entry $`H_{ji}`$ with $`j>i`$, put $`H_{ij}=\rho^{2(j-i)}H_{ji}`$ with $`\rho>0`$ sufficiently small. Again preserve every strict bound, keeping the total error in (2) below $`\epsilon`$. Set $`D_{ii}=\rho^i`$. Replace
```math
(H,M,F,a)\quad\longmapsto\quad
            (DHD^{-1},MD^{-1},FD^{-1},Da).
```
The new matrix is symmetric. Its exponential has positive entries on and below the diagonal on the band, hence everywhere there. Transfer columns are multiplied by positive scalars, $`e^{sH}a`$ is rescaled by $`D`$, and the two quantities in (2) are unchanged. This proves the assertion.
