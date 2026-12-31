# Trading error in a finite record for time asymmetry

[Overview](README.md)

## 1. Two transformations

Fix a stationary distribution $`p`$ of words of length $`L\ge2`$ on $`m`$ letters. Stationarity of a word distribution means that its prefix and suffix marginals of length $`L-1`$ agree. Use a stationary Markov chain $`P`$ on a standard Borel space with a letter attached to each state. Write $`e(P)`$ for the TV error of the displayed $`L`$-word, $`s(P)`$ for the relative entropy of the stationary edge against its reverse, and $`I_P(n)`$ for the mutual information between the internal states $`n`$ steps apart. Use natural logarithms and the essential worst-start [mixing convention](TRIPLES.md#1-exact-criterion-and-dichotomy).

**Theorem.**

1. If $`p`$ is invariant under reversing the word, every $`P`$ has a reversible replacement $`R`$ on the **same states with the same stationary masses and letters**, satisfying
```math
   \begin{split}
   e(R)&\le e(P)+\tfrac32(L-1)s(P),
   \\ t_{\rm mix}(R)&\le C\, t_{\rm mix}(P),
   \\ I_R(n)&\le I_P(n)+C \qquad (n\ge0).
   \end{split}                                                     \qquad\text{(1)}
```
   Here $`C`$ is universal. The information surcharge tends to zero uniformly when $`n s(P)\to0`$. The mixing and information claims require no observations at all.
2. If $`p`$ gives every word positive probability, take a reversible $`A`$ of sufficiently small TV error $`e`$. There is a stationary $`B`$ with
```math
   \begin{split}
   e(B)&=0,\qquad s(B)\le C_p e,\qquad
        |B|\le |A| + m^{L-1},
   \\ t_{\rm mix}(B)&\le C_p\min(t_{\rm mix}(A),1/e),
   \\ I_B(n)&\le I_A(n)+C_p e\log(1/e)\qquad(n\ge0).
   \end{split}                                                     \qquad\text{(2)}
```
   For zero error take $`B=A`$, interpreting the limits in (2). The extra states are finite even for an infinite starting space. The constants can be poor for words of very small probability.

Thus for a **fixed positive reversal-symmetric** target, reversible approximation and exact observation with small entropy production have the same achievable resource orders up to constant changes in the error budget, a bounded additive number of states, a constant factor in mixing time and bounded additive information. The bounds preserve simultaneous achievements by a single device. No regularity of the optimal resource functions in the budget is assumed. Section 4 applies both directions to [four readings](PROOF.md).

## 2. Making a chain reversible without leaving a slow exceptional set

Let $`P^*`$ be the stationary adjoint, with common stationary measure $`\pi`$. Let $`G(x,dy)`$ be the geometric mean of $`P(x,dy)`$ and $`P^*(x,dy)`$. Use densities relative to their sum. The kernel is substochastic and reversible since its stationary edge is the geometric mean of the two edge measures. Put
```math
 b(x)=1-G1(x),\quad \beta=\int b\,d\pi,\quad
 c=(1+2\beta)^{-1},\qquad \Pi(x,dy)=\pi(dy).
```
Use the kernel
```math
 R(x,dy)= c\left\{G(x,dy)
          +b(x)\pi(dy)+b(y)\pi(dy)+\beta\pi(dy)\right\}.            \qquad\text{(3)}
```
The rows sum to one and stationary edges are symmetric. Think of the last three terms as marked restarts. At least half of the restart probability **from each state** draws directly from $`\pi`$. This will matter for the worst initial state. If $`\beta=0`$ the original chain is reversible up to null sets.

### Record error

Write $`s=s(P)`$. The stationary path measure using $`G`$ for $`n`$ steps is the geometric mean of the two stationary path measures using $`P`$ and $`P^*`$. This follows by taking transition densities relative to their arithmetic mean and multiplying. Its total mass is at least $`\exp(-ns/2)`$ by Jensen applied to the square root likelihood ratio and the chain rule for relative entropy. At $`n=1`$ this gives $`\beta\le s/2`$.

The no-restart path measure of $`R`$ is $`c^n`$ times that geometric mean. It is dominated both by the stationary path measure of $`R`$ and by the arithmetic average of the two original path measures. Its mass is at least
```math
     c^n\exp(-ns/2)\ \ge\ \exp(-3ns/2).
```
At $`n=L-1`$ the observed arithmetic average has error at most $`e(P)`$ by symmetry of $`p`$. The common submeasure proves the first inequality of (1).

### Mixing

Take $`n=t_{\rm mix}(P)<\infty`$. From almost every start $`x`$, let $`a_x=1-c^nG^n1(x)`$ be the probability of at least one restart by step $`n`$. By conditioning on the **first** restart and using stationarity of the direct draw thereafter,
```math
                          R^n(x,\cdot)\ge (a_x/2)\pi.
```
If $`a_x`$ is small, the original and no-restart path laws are close even at this start. In fact the two probability path laws $`F,H`$ with kernels $`P,P^*`$ started at $`x`$ have affinity $`G^n1(x)`$. Cauchy–Schwarz gives
```math
 \int |dF-\sqrt{dF\,dH}|\le \sqrt{2(1-G^n1(x))}.
```
Accounting for the factor $`c^n`$ and the remaining probability $`a_x`$ gives
```math
 \|R^n(x,\cdot)-P^n(x,\cdot)\|_{\rm TV}
                  \le \tfrac12\sqrt{2a_x}+a_x ,
```
since $`1-c^n\le a_x`$. Thus for $`\eta=1/128`$, each row either dominates $`(\eta/2)\pi`$ or lies within $`3/8`$ of $`\pi`$ in TV.

Any two rows have a uniform positive overlap. Two close rows overlap by at least $`1/4`$, two dominating rows by at least $`\eta/2`$, and a mixed pair by at least $`(\eta/2)(1-3/8)`$ by taking the common part with $`\pi`$. The resulting strict contraction of essential oscillation, iterated a universal number of times as in [the triple proof](TRIPLES.md#3-when-does-the-finite-realization-mix), proves the mixing bound. This argument allows the defects $`b`$ to concentrate entirely on states of arbitrarily small stationary mass.

### Information

Consider the stationary two-endpoint measure at any lag $`n`$. Its no-restart part $`N`$ is dominated by the average $`S`$ of the two endpoint laws under $`P`$ and $`P^*`$. Its remainder $`D`$ satisfies
```math
                          D\le 2\,\pi\otimes\pi.                   \qquad\text{(4)}
```
Indeed paths with some direct $`\pi`$ draw from the second or fourth term of (3) contribute at most $`\pi\otimes\pi`$ by stopping at the first such draw. Paths with a third-term draw have the same bound by reversing the marked path. Reversal interchanges the second and third terms and preserves the other two. This proves (4) even if a path contains both kinds of draw.

If $`I_P(n)`$ is finite take densities with respect to $`\pi\otimes\pi`$ and write $`J(F)=\int F\log F`$ also for subprobabilities. Set $`a=\int D=\int(S-N)`$. By convexity and superadditivity of $`x\log x`$ on nonnegative numbers,
```math
       J(N)+a\log a\le J(N)+J(S-N)\le J(S)\le I_P(n).
```
Mixing the normalized measures of $`N,D`$ and using (4) gives
```math
    I_R(n)\le J(N)+J(D)+h(a)
             \le I_P(n)+a\log(2/a)+h(a),
```
with $`h`$ binary entropy and the usual zero conventions. The extra term is bounded and tends to zero with $`a\le 3ns/2`$. The infinite case is automatic. This completes (1).

## 3. Exact correction by short visits to a finite register

Let $`p_*=\min_w p(w)>0`$ for words of length $`L`$, and let $`p_l`$ and $`a_l`$ be the length $`l`$ marginals of the target and the displayed process of $`A`$. For $`0<e\ll1`$ choose
```math
 \delta=16e/p_* \le1/4,\qquad
 \theta=p_*/(64L),\qquad
 r_0=\theta\delta/(1-\delta),\quad r_1=\theta .
```
Give the original chain and a correction chain stationary weights $`1-\delta`$ and $`\delta`$, with disjoint states. At each step in component $`i`$, use its own transition with probability $`1-r_i`$. Otherwise choose a component by a fair coin and draw independently from that component's stationary law. Since $`(1-\delta)r_0=\delta r_1`$, the stationary flow of these restarts is symmetric, and the prescribed mixture is stationary.

### A triangular inversion with positive output

The unmodified correction chain should have stationary word laws $`u_l`$ for $`1\le l\le L`$. For length $`l`$ the new observed law is
```math
      (1-\delta)(1-r_0)^{l-1}a_l
       +\delta(1-\theta)^{l-1}u_l+C_l(u_1,\ldots,u_{l-1}).        \qquad\text{(5)}
```
Here $`C_1=0`$. To compute $`C_l`$, enumerate the choices of the starting component, the restart positions with at least one restart, and the fair coins there, weighting by their probabilities. Concatenate independent words for the successive runs with their respective laws $`a_j`$ or $`u_j`$. Every run then has length $`j<l`$. The mass of $`C_l`$ is at most $`2(l-1)\theta\delta`$ by the stationary restart rate.

Solve (5) equal to $`p_l`$ successively by subtraction and division. At each step the result has sum one. Subtract the same convex combination with each law replaced by $`p_l`$ to obtain
```math
 \|u_l-p_l\|_{\rm TV}\le
     \frac{e+2(l-1)\theta\delta}{\delta(1-\theta)^{l-1}}
                         < p_*/2 .                               \qquad\text{(6)}
```
Here TV for the intermediate signed difference of total mass zero is half its absolute mass. Every entry is at least $`p_*/2`$.

Both end projections of $`u_l`$ are $`u_{l-1}`$. To see this inductively, temporarily use any stationary extension of $`u_{l-1}`$ as the unmodified correction chain. Such an extension exists by the elementary shift rule below, or by independent sampling at $`l-1=1`$. Its mixture has both end projections $`p_{l-1}`$ by construction. Replacing just the length $`l`$ word in (5) by our solution keeps both projections of the mixture equal to $`p_{l-1}`$. The nonzero scalar multiplying the length $`l`$ word gives the assertion.

Finally make the correction chain on $`(L-1)`$-words with stationary law $`u_{L-1}`$. In state $`w`$ append letter $`j`$ with probability $`u_L(wj)/u_{L-1}(w)`$ and discard the first letter. Display the last letter. The two consistent projections prove stationarity and give exactly $`u_L`$ for the unmodified register. Formula (5) now proves exact agreement for the actual mixture. This algorithm uses finitely many arithmetic operations on finite input word probabilities.

### Dissipation, mixing and information

All stationary flows except the internal flow on the correction states are symmetric. Inside the correction component with stationary law $`\mu=u_{L-1}`$ the edge mass from $`x`$ to $`y`$ is at most $`\delta\mu(x)`$ and the reverse mass at least $`\delta(\theta/2)\mu(y)\mu(x)`$. Thus entropy production is at most $`\delta\log(4/(\theta p_*))`$. This includes the reverse edges of the register shifts, which need not exist in the unmodified register.

The component label has second eigenvalue $`\lambda=1-(r_0+r_1)/2\in[0,1-\theta/2]`$. From any state in component $`i`$ the TV error at time $`n`$ is at most
```math
                \lambda^n+(1-r_i)^n d_i(n),
```
where $`d_i`$ is the original component's mixing distance. Indeed, after at least one restart the position within the final component has its stationary law, conditionally on the component and restart history. For $`i=1`$ the second term is at most $`(1-\theta)^n`$. For $`i=0`$ it is small by time $`O(1/e)`$ and also by a fixed multiple of $`t_{\rm mix}(A)`$ when finite. This proves the claimed bound, also when $`A`$ alone fails to mix.

Revealing the starting component costs at most $`h(\delta)`$. Given that label the restart pattern and choices of component are independent of the initial position. At least one restart removes all dependence on that position. Hence
```math
 I_B(n)\le h(\delta)+(1-\delta)(1-r_0)^n I_A(n)
                  +\delta(1-\theta)^n(L-1)\log m.
```
This proves (2), including at $`n=0`$. $`\square`$

## 4. Exact four readings at arbitrarily small positive dissipation

For the [positive four-reading law](PROOF.md#2-the-four-letter-distribution) fix the error allowance at **zero** and allow entropy production at most $`\epsilon`$. Use the [finite grids](MEMORY.md) at accuracy $`c_p\epsilon`$ with a sufficiently small fixed $`c_p`$, then (2). The lower bounds already allow these candidates. Consequently the least state count has order $`\epsilon^{-rd/(2(r+d))}`$, the fastest mixing time has order $`\epsilon^{-r/(r+d)}`$, and the minimum information at lag $`n`$ is
```math
   \left(\frac{rd}{2(r+d)}\log(1/\epsilon)
                    -\frac d2\log(1+n)\right)_++O(1)
```
uniformly in $`n`$. One family attains all these orders simultaneously. At exactly zero dissipation no finite exact chain exists.

More generally give observation and reversal separate budgets $`e,s`$ with $`e+s\downarrow0`$. Substitute $`e+s`$ for $`\epsilon`$ in all three conclusions. For the lower bounds enlarge both allowances to $`e+s`$. For the upper bounds use the larger allowance alone. This assertion uses the power and logarithmic forms specific to the example.

## 5. Relation to earlier methods and boundary conditions

- The geometric mean of a transition kernel and its reverse is classical in reversiblization. See [Wolfer and Watanabe, Section 6](https://arxiv.org/pdf/2106.05669#page=23) for the exponential projection and [Choi and Wolfer](https://arxiv.org/pdf/2303.03650#page=2) for related constructions. [Path comparison](../resource-tradeoffs/PROOF.md#2-what-a-finite-grid-supplies) already gives linear error in entropy production for the arithmetic average. The point of (3) is to fill the deficits while preserving the stationary law and bounding both worst-start mixing and information at all lags.
- For the ordinary stationary word extension see [Pivato, Section 1.1](https://arxiv.org/pdf/math/0108081#page=3). Here the reset terms are essential for finite reversal cost. We solve for the register's input law *after* specifying those terms.
- [Skinner and Dunkel](https://arxiv.org/pdf/2105.08681#page=2) optimize entropy production over hidden dynamics constrained by partial observations. Their continuous-time waiting statistics differ from fixed discrete word probabilities.
- Strict positivity matters. Take the equal mixture of the two constant binary words at length $`L\ge2`$. A small reversible switching rate gives arbitrarily accurate mixing approximations. Exact observation forces a constant visible letter along the whole trajectory, excluding mixing at any entropy budget. No conclusion about exact matching of an infinite family of word lengths follows from (2).
