# What the bits alone can detect

[Theorem and upper bound](HORIZON.md) · [Path](FOLD.md)

We give matching lower bounds for (1) of [the horizon theorem](HORIZON.md#1-the-extrapolation-scale). First use countable reversible examples. In Section 5 we make the competitors finite and allow either budget to vanish. Throughout, $`\epsilon=e+s`$ and $`\lambda,\tau,\alpha`$ are as there.

## 1. Decay of correlations

The folded chain of [equation (7)](FOLD.md#5-attainment-and-rigidity) has an absolute spectral gap on stationary $`L^2`$. This can coexist with worst-start distance one. Write $`Z=\sum_{j\ge0}(w_{j-1}+w_j)`$, $`m_j=w_j/Z`$ including $`m_{-1}`$ for the loop, and $`\pi_j=m_{j-1}+m_j`$. For $`i<j`$ we have
```math
             \sqrt{\pi_j/m_i}\le C (0.99)^{(j-i)/2}.
```
Telescope $`f(j)-f(0)`$, multiply by $`\sqrt{\pi_j}`$ and use this bound. The triangle inequality for the sum of translates of the sequence $`\sqrt{m_i}\,|f(i+1)-f(i)|`$ gives
```math
       \sum_j\pi_j|f(j)-f(0)|^2
             \le C\sum_{i\ge0}m_i|f(i+1)-f(i)|^2 .               \qquad\text{(1)}
```
The right side is a constant times the form of $`I-P`$, and the left side dominates the variance. Apply (1) to $`(-1)^j f(j)`$ and use the loop term $`2m_{-1}|f(0)|^2`$ to see that the form of $`I+P`$ controls the full squared norm. Thus on centered functions the operator norm of $`P`$ is at most $`1-c_0`$ for some $`c_0>0`$.

The same argument holds uniformly when symmetric stationary flows and vertex masses change by bounded factors, or when edges are added with vertex masses unchanged and at least half of each old flow retained. In the latter case compare both forms from below. Across these examples two bounded tests of two nonoverlapping blocks with $`l`$ transitions between the closest ends have covariance at most $`(1-c_0)^l`$ times the product of their standard deviations, decreasing $`c_0`$ if needed. Condition on the two nearest endpoint states and apply the operator bound. In particular the variance of the sum of translates of a bounded fixed-length test is $`O(n)`$ for a word of length $`n`$.

## 2. A change invisible to first order until reading five

Take nine independent unnormalized weights $`b_j=w_{j-1}`$, $`0\le j\le8`$, including the loop. All later weights remain fixed. The path uses these weights in both the vertex law and transition probabilities, keeping the displayed bits fixed. Before normalization, the differential of the four-word law has rank at most eight. Indeed at each color $`i`$ we need only the three moments of orders zero through two of the probability $`x`$ of changing color, integrated against vertex mass of that color. The first moments at the two colors are equal by stationarity. In addition one needs three integrals of the product of endpoint predictions $`xx'`$ against edge mass, one for each unordered color pair. To see sufficiency, condition on the two central states. The exterior changes are conditionally independent with these predictions by reversibility. For each ordered pair the mass and the two single integrals follow from the vertex moments by multiplying by $`x`$ or $`1-x`$ for the other central color or the same one. This proves the rank bound including total mass.

The differential of the unnormalized **five**-word law has rank nine. Here are the details of the short integer check in [check.py](check.py). A hidden path contributes the product of its four edge weights divided by the product of the three interior vertex weights $`w_{i-1}+w_i`$ at their visited indices $`i`$. For the derivative in column $`j`$,

- at each of the four edge times add the conditional word law given that directed edge, summed over both directions of edge $`j`$ or just the loop for $`j=0`$,
- at each of the three interior times subtract the conditional word law given each vertex incident to edge $`j`$, counting the loop vertex once.

These formulas follow by differentiating the products, since marginalizing to an edge or a vertex gives exactly the weight that cancels the differentiated denominator in the logarithmic derivative. The conditional past and future are independent walks from the fixed vertex or the two fixed ends. Only finitely many indices can occur in the derivative.

The function tangent_matrix uses the first fourteen predictions with coordinate errors below $`10^{-12}`$ from [interval propagation](CERTIFICATE.md#7-actual-probabilities). Rounding the outgoing probabilities to a grid of step $`10^{-12}`$ including the coordinate error costs at most $`10^{-12}`$ each. Each conditional law uses at most four transitions. Hence every entry of the derivative matrix has error bounded by $`14\cdot4\cdot10^{-12}`$ by coupling. Take the rows whose five-bit words read as binary integers are
```math
                      31,21,2,9,17,19,6,4,3.
```
The function check_rank inverts this rounded minor by rational elimination and bounds its inverse in maximum absolute row sum by $`200000`$. Since $`200000\cdot9\cdot56\cdot10^{-12}<1`$, the true minor is nonsingular.

Choose a fixed nonzero direction $`a`$ in the kernel of the four-word differential. Then the derivative of total mass vanishes, so after normalization some five-word probability still has nonzero derivative $`d`$. For $`b(t)=b+ta`$ the four-word error is $`O(t^2)`$ by smoothness. Take a small fixed interval about zero on which all nine weights are comparable to their original values. We next show
```math
    \|p_n(t)-p_n(0)\|_{\rm TV}\ \ge\ c |t|\sqrt n
           \quad (n\ge5,\ |t|\sqrt n\le c').                    \qquad\text{(2)}
```

Let $`S_t`$ be the derivative of the log likelihood of the hidden $`n`$-path at parameter $`t`$. It consists of the bounded initial score plus a sum of bounded martingale differences, since each row sums to one and all nonzero probabilities have bounded log derivatives on the chosen interval. Uniformly $`\mathbb E_t S_t^2=O(n)`$ and $`\mathbb E_t S_t^4=O(n^2)`$. For the latter, expand the fourth power after each step. The cubic term times the new increment vanishes in expectation, and the remaining increase is bounded by a constant times one plus the previous second moment. The second log derivative is bounded by $`Cn`$. Differentiating the likelihood twice, its second derivative has absolute sum $`O(n)`$ since it is the likelihood times $`S_t^2+\partial_t S_t`$. This also justifies the Taylor expansion in total mass by integrating the pathwise remainder.

Write $`U=\mathbb E_0(S_0\mid\text{observed word})`$. The first derivative of the observed probabilities has absolute sum $`\mathbb E_0|U|`$. Count the occurrences of the five-word chosen above, including overlaps. The count has derivative of expectation $`(n-4)d`$ and variance $`O(n)`$ at zero by Section 1. Its covariance with $`U`$ is that same derivative. Thus $`\mathbb E_0 U^2\ge c n`$, since $`n-4\ge n/5`$. By conditional Jensen $`\mathbb E_0 U^4=O(n^2)`$, so interpolation gives $`\mathbb E_0|U|\ge c\sqrt n`$. Subtracting the $`O(nt^2)`$ remainder proves (2). In particular $`t=c_1\sqrt\epsilon`$ suffices up to any fixed multiple of $`\epsilon^{-\alpha}`$ for small $`\epsilon`$, with arbitrarily small fixed positive $`c_1`$.

## 3. Interchanging distant edges

Let $`k=4K`$ be large and $`H`$ a large fixed multiple of four. For a small fixed $`\theta>0`$ set $`q=\theta m_{k+H}`$. Subtract mass $`q`$ in **each** direction of the edges
```math
                      (k,k+1),\quad(k+H,k+H+1)
```
and add it in each direction of
```math
                      (k,k+H+1),\quad(k+H,k+1).
```
Call traversals of the new edges jumps. Choose $`H`$ large enough for $`m_{k+H}\le m_k`$ by the geometric bound, and $`\theta\le1/2`$. Vertex masses are unchanged. So are the next-color probabilities at every vertex, since corresponding endpoints have the same role.

In the moment description of Section 2 only the edge product integrals change. The difference for one orientation is, up to sign,
```math
                 q (x_k-x_{k+H})(x_{k+1}-x_{k+H+1}).
```
By [the spacing estimate](HORIZON.md#2-the-two-geometric-ratios) the four-word error is $`O(q\tau^{2K})`$. Take $`K`$ by rounding upwards so that $`(\lambda\tau^2)^K`$ is just below a small fixed multiple of $`\epsilon`$. This gives
```math
             q\asymp\epsilon^\alpha,\qquad
                \|p_4-p_4^*\|_{\rm TV}\le c_2\epsilon             \qquad\text{(3)}
```
for any desired small fixed $`c_2>0`$. The constants in the comparison of $`q`$ can depend on these fixed choices.

### A statistic of the bits

Lift the path to integer coordinates $`u`$, folding $`u\ge0`$ to itself and $`u<0`$ to $`-1-u`$. The color on the integers is periodic with pattern $`1,0,0,1`$. At each integer the two neighbors have different colors. Given the first lift, every observed word therefore defines a unique walk taking steps $`\pm1`$. The possible starting lifts differ by translations by multiples of four and reflection $`u\mapsto-1-u`$ or their compositions. By uniqueness the whole reconstructed walks differ only by these same transformations.

The unmodified hidden path itself lifts to a unit walk, crossing between $`-1`$ and $`0`$ on each loop. For the modified path, use this physical lift on ordinary steps, and at each jump stay on the same side of the fold. In the physical lift a jump has length given by its ordinary signed unit step plus $`H`$ or $`-H`$ according to the jump and side. Subtracting the cumulative extra displacements gives precisely a reconstructed walk from the observed bits, since these displacements are multiples of four.

Take the first and last $`\lfloor n/4\rfloor`$ positions. Use the absolute difference of the two medians of the reconstructed walk in these windows, averaging the middle pair for an even count. This test is independent of the choice of starting lift. Fix $`J`$ so that $`\pi(j>J)<1/8`$ and take $`H>4(J+1)+2`$ as well as the earlier requirement. With probability at least $`1-C/n`$, in each window more than half of the physical positions have absolute value at most $`J+1`$. This holds in both models by Section 1 applied to the occupation count of $`j>J`$ and Chebyshev's inequality. In the original model the test therefore exceeds $`H/2`$ with probability at most $`C/n`$. In the modified model it exceeds $`H/2`$ whenever the occupation condition holds and there is exactly one jump, between the windows, and none elsewhere.

### The probability of just one jump

Let $`\ell(x)`$ be the conditional probability to jump from $`x`$ under the modified reversible kernel $`P'`$. It is also the conditional probability of a previous jump given its ending state. Thus $`\pi\ell=4q`$, $`\|\ell\|_\infty\le\theta`$ and two jump events $`j+1`$ steps apart have joint probability
```math
          \langle\ell,(P')^j\ell\rangle_\pi
                  \le 16q^2+4\theta q(1-c_0)^j .
```
For the total number $`B`$ of jumps, $`\mathbb E B(B-1)\le C(n^2q^2+n\theta q)`$ with constants uniform for $`\theta\le1/2`$. The expected number in the middle is at least $`c n q`$ for large $`n`$. Subtract $`\mathbb E B(B-1)`$ to lower bound the probability of exactly one there and none elsewhere. Choose $`\theta`$ fixed small enough and then require $`n q`$ below a sufficiently small fixed constant. The resulting bound on that probability is $`c' n q`$. Combining with the median test gives
```math
                     \|p_n-p_n^*\|_{\rm TV}
                             \ge c'n q-C/n .                      \qquad\text{(4)}
```

## 4. Uniform lower bound and limit one

For $`n\le c_3\epsilon^{-\alpha}`$ take $`c_3`$ small enough to meet the preceding restriction. Use (2) whenever the square root in the theorem is larger. When $`n\epsilon^\alpha\ge\sqrt{n\epsilon}`$ we have $`n\ge\epsilon^{1-2\alpha}`$, and $`n^2\epsilon^\alpha\ge\epsilon^{2-3\alpha}\to\infty`$ since $`\alpha>2/3`$. Thus the last term in (4) can be absorbed uniformly. This proves the claimed lower order in both ranges. Projection onto the first $`\lfloor c_3\epsilon^{-\alpha}\rfloor`$ letters gives a positive constant lower bound from then on.

For the limit one, divide a record into consecutive full blocks of the latter length and ignore the remainder. Look at the fraction of blocks passing the median test. Their two expectations under the two models are separated by a uniform positive amount by the argument for (4). The variance of the fraction is at most $`C`$ divided by the number of blocks by Section 1, summing the covariance bounds for block separations. A threshold midway between expectations distinguishes the models with error tending to zero when $`n\epsilon^\alpha\to\infty`$.

## 5. Finite witnesses even with exact four-word probabilities

Choose $`c_1,c_2`$ sufficiently small to leave four-word error at most $`c_4\epsilon/2`$, where $`c_4`$ can be any fixed small positive constant. In either example cut the ray beyond all modified edges so that the final vertex and the entire deleted tail have stationary mass $`O(\epsilon^2)`$. This takes $`O(\log(1/\epsilon))`$ vertices by the geometric bound. Delete the crossing edge, retain the earlier weights, and renormalize. This changes the stationary law by $`O(\epsilon^2)`$ and changes transitions on retained vertices only at the last one. Coupling until the first visit there costs $`O(n\epsilon^2)`$ in path TV. The finite four-word error is at most $`c_4\epsilon`$ for small $`\epsilon`$.

If $`e\ge s`$, take $`c_4\le1/2`$ and use this example. Otherwise use [the exact finite correction](REPAIR.md#3-exact-correction-by-short-visits-to-a-finite-register) with $`c_4`$ small enough that the reversal cost is at most $`\epsilon/2\le s`$. The stationary correction mass and probability of restarting from the main chain at a step are both $`O(\epsilon)`$, so the additional change in any $`n`$-word law is at most $`O(n\epsilon)`$. Uniformly for $`5\le n\le c_3\epsilon^{-\alpha}`$ this is $`o(\sqrt{n\epsilon})`$ and $`o(n\epsilon^\alpha)`$. The constant lower bound for longer words follows again by projection. To keep the limit one, when $`n\epsilon^\alpha\to\infty`$ first project to
```math
           n'=\min(n,\lfloor\epsilon^{-(1+\alpha)/2}\rfloor).
```
Then $`n'\epsilon^\alpha\to\infty`$ but $`n'\epsilon\to0`$, proving the limit also for finite competitors and arbitrary splits of the budget. $`\square`$

## 6. What is being compared

- [Bian and Abate, Theorems 4–6](https://arxiv.org/pdf/1701.04547#page=9) bound finite-horizon trace distance using approximate bisimulation of states, with sharp examples and a failed converse. Here the hypothesis is a TV bound on a single stationary observed marginal and a reversal budget. We deduce a quantitative approximation of hidden positions, with errors measured in stationary flow.
- [Travers and Crutchfield, Theorem 1](https://arxiv.org/pdf/1011.1581#page=7) study how quickly observations reveal the state of a fixed finite unifilar source. Our proof uses uniqueness of a reconstructed walk after fixing its starting lift, but the initial lift can remain unspecified throughout the test.
- [Han, Jiang and Wu, Theorem 1.1](https://proceedings.mlr.press/v247/han24a/han24a.pdf#page=3) study the risk of predicting the next symbol from a sample, with a prescribed number of hidden states. Here the short distribution is known to a given tolerance and the object compared is a whole longer marginal. No state count is imposed.

The proposed contribution is the two-term uniform bound and the sharp horizon for this one exposed law. The sample size at a given error depends on the comparison constants.
