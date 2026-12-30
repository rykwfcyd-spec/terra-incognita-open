# Three consecutive readings have only two mixing regimes

[Overview](README.md) · [Four readings](PROOF.md)

## 1. Exact criterion and dichotomy

A stationary discrete-time Markov chain on a standard Borel space displays a letter $`Y_t`$ from a finite alphabet as a function of its state $`X_t`$. Reversibility means invariance of the stationary one-step law under swapping its two entries. A random emission made independently given the state can be included in the state with the fresh randomness redrawn at every step. This preserves reversibility.

Use total variation with maximum one. For the internal transition $`P`$ and stationary law $`\pi`$, set

```math
        d(n)=\mathrm*{ess\,sup}_{x\sim\pi}
                    \|P^n(x,\cdot)-\pi\|_{\rm TV},\qquad
        t_{\rm mix}=\inf\{n\ge1:d(n)\le1/4\}.
```

An empty infimum is infinite. A lower bound also holds with the supremum over all starting states. Our upper bounds use finite chains with all states of positive mass.

Let $`p_{abc}`$ be a stationary triple distribution. For each central letter $`b`$ form $`M_b=(p_{abc})_{a,c}`$. Stationarity here means $`\sum_c p_{abc}=\sum_c p_{cab}`$ for each pair $`a,b`$. A matrix is completely positive in the matrix factorization sense if it is a sum of outer products of nonnegative real columns with themselves.

**Theorem.** The target is realizable by a reversible hidden chain if and only if every $`M_b`$ is completely positive. A finite chain suffices, with at most $`m^2(m+1)/2`$ states for an alphabet of size $`m`$.

For such a target form the directed graph whose vertices are the pairs $`ab`$ of positive probability and whose edges are $`ab\to bc`$ with $`p_{abc}>0`$. Consider the infimum of hidden mixing time among chains whose displayed triple distribution is within $`\epsilon`$ in total variation of the target.

- If the graph is strongly connected and aperiodic, one fixed finite reversible chain realizes the target exactly and has finite mixing time.
- Otherwise the infimum has order $`1/\epsilon`$ as $`\epsilon\downarrow0`$, with constants allowed to depend on the target.

These two conclusions hold for the reversible infimum, the unrestricted infimum, and any intermediate class containing all reversible candidates. Thus no intermediate power is possible at three readings for a reversibly realizable target. In particular, this conclusion allows zeros in the target.

## 2. Compressing the middle state

At state $`x`$ write $`u_a(x)=\Pr(Y_1=a\mid X_0=x)`$. In a reversible realization, given the middle state, the preceding and following letters are independent with the same law $`u(x)`$. Therefore

```math
               M_b=\int_{Y(x)=b}u(x)u(x)^*\,d\pi(x).
```

Here $`^*`$ denotes transpose for real vectors. For a positive-mass letter, normalize the integral to a probability average. The range of the outer product on the closed probability simplex is compact, in the affine hyperplane of symmetric matrices with entry sum one. Carathéodory's theorem gives an average of at most $`m(m+1)/2`$ of them. This also follows from the moment principle of [Bayer and Teichmann](https://arxiv.org/abs/math/0502473). Conversely any completely positive decomposition can be normalized in this form by dividing the nonzero columns by their sums and using the squared sums as weights.

Make a state $`x`$ of color $`b`$ for each such term, with mass $`v_x>0`$ including the probability of that color. Denote its vector by $`u(x)`$. Write $`p_{bc}`$ for the two-letter probability. By summing rows or columns and using stationarity and symmetry, $`p_{bc}=p_{cb}`$ and $`\sum_{x:Y(x)=b}v_x u_c(x)=p_{bc}`$. Give a state $`x`$ of color $`b`$ and a state $`y`$ of color $`c`$ joint one-step mass

```math
             J_{xy}=\frac{v_x u_c(x)\ v_y u_b(y)}{p_{bc}}
```

when $`p_{bc}>0`$, zero otherwise. This includes $`b=c`$ and permits $`x=y`$. The mass is symmetric and summing over the second states of color $`c`$ gives $`v_x u_c(x)`$. Thus $`J_{xy}/v_x`$ is the required reversible transition, matching all triples.

## 3. When does the finite realization mix?

For any initial state $`x`$ of color $`a`$ choose $`b`$ with $`u_b(x)>0`$. For a desired terminal state $`y`$ of color $`d`$ choose $`c`$ with $`u_c(y)>0`$. If the pair graph is primitive, for all sufficiently large lengths it admits a path from $`ab`$ to $`cd`$. Each consecutive triple $`ijk`$ on the path permits a positive-mass intermediate state of color $`j`$ with $`u_i u_k>0`$, by its decomposition. Choose one at each intermediate position. The product formula for $`J`$ joins the prescribed endpoints through these states by positive transitions, even for repeated colors. A path of $`l`$ pair edges gives $`l+1`$ transitions. Hence all sufficiently large powers are strictly positive and the finite chain mixes.

Otherwise the graph consists of disjoint strongly connected components with no edges between them. Indeed the edges carry the strictly positive balanced flow $`p_{abc}`$, precluding any intercomponent edge in the acyclic condensation. If there are several components choose a nonempty proper union and mark its vertices. If there is just one component of period $`D>1`$ take one cyclic class. In either case the target mass $`p`$ of the marked set is strictly between zero and one. At every length $`n`$ the initial marked status is recoverable from the final pair on any allowed path. For several components use the same set, and in the periodic case use its prescribed cyclic shift.

Now take **any** stationary Markov candidate at error $`\epsilon`$. With probability at least $`1-n\epsilon`$, all $`n`$ consecutive triples are allowed. The events $`A`$ that $`(Y_0,Y_1)`$ is marked and $`B`$ that $`(Y_n,Y_{n+1})`$ lies in the corresponding final set therefore differ with probability at most $`n\epsilon`$. Each probability differs from $`p`$ by at most $`\epsilon`$. Their covariance is at least $`p(1-p)-O((n+1)\epsilon)`$. By the hidden Markov property the absolute covariance is at most $`d(n-1)`$, conditioning at the end of the first block. Taking $`n`$ a sufficiently small fixed multiple of $`1/\epsilon`$ rounded down gives $`d(n-1)\ge c>0`$.

For clarity, $`d(m)\le1/4`$ implies $`d(jm)\le2^{-j}`$ for integers $`j\ge1`$. Indeed transitions over $`m`$ steps contract the TV norm of a zero-mass signed measure absolutely continuous with respect to $`\pi`$ by a factor at most $`2d(m)`$, by integrating over its two normalized parts. For general spaces, to bound $`d(jm)`$ one may instead iterate the essential oscillation estimate for bounded test functions, since the oscillation contracts by $`2d(m)`$ and null sets have zero transition probability from almost every state. A countable generating algebra suffices to take the TV supremum. Hence a constant multiple of $`1/\epsilon`$ is necessary even when $`c<1/4`$.

For the matching upper bound take the finite reversible chain from Section 2 and replace the next state by a fresh stationary draw with probability $`\epsilon/2`$ per step. This changes the triple law by at most $`\epsilon`$ by coupling the two transitions. Mixing takes $`O(1/\epsilon)`$ steps. $`\square`$

The test concerns three **consecutive** readings at the actual step of a discrete chain. It does not cover three readings at arbitrary real lags of a single continuous generator. Results identifying a specified finite hidden model from three readings also use other hypotheses, for example linearly independent emission laws in [Gassiat, Cleynen and Robin, Theorem 2.1](https://arxiv.org/pdf/1306.4657#page=3). Repeated deterministic letters are allowed throughout here.
