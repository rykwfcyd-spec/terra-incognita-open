# Sharp logarithmic memory and mixing for the certified binary law

[Exact law](FOLD.md) · [Integer bounds](CERTIFICATE.md)

## 1. Joint conclusion

Let $`p`$ be the unique maximizing four-reading distribution from [the path theorem](FOLD.md). Among stationary Markov realizations give the displayed distribution TV tolerance $`e`$ and allow reversal entropy production $`s`$ per step. As $`\epsilon=e+s\downarrow0`$ with $`\epsilon>0`$,
```math
        \inf\ |\mathcal S|\asymp\log(1/\epsilon),
 \qquad \inf\ t_{\rm mix}\asymp\log(1/\epsilon).
```
One finite machine attains both upper bounds and has bounded stationary entropy. Either allowance can be zero. At both zero, finite realization is impossible and every candidate has worst-start distance one at every finite lag. Indeed all must project onto the same unbounded path of speed at most one. We use the [essential worst-start convention](TRIPLES.md#1-exact-criterion-and-dichotomy).

For this binary law at $`\delta=2/25`$, the upper mixing bound uses the loop at the beginning of the forced path.

## 2. Truncating the path

Retain vertices $`0,\ldots,N`$ with the original weights on edges between them, including the loop at zero. Delete the outward edge at $`N`$. Normalize the remaining incident masses to a stationary probability and use the incident weights as transition proportions. The change of stationary vertex law in TV is $`O(0.99^N)`$ by [the weight bound in Section 5](FOLD.md#5-attainment-and-rigidity). The kernels agree before visiting $`N`$. In stationarity the probability of such a visit during the four observations is $`O(0.99^N)`$. This gives the same order of error and the geometric envelope gives bounded entropy.

The probability of moving in either direction at an untruncated vertex is bounded below by a positive constant. Indeed $`T_j`$ maps the whole core to a fixed positive distance from the ends, and the loop vertex also has both probabilities positive. For $`1\le i\le N`$ the expected time from $`i`$ to $`i-1`$ is the total unnormalized vertex mass from $`i`$ on divided by $`w_{i-1}`$. Sum the first-step equations with the vertex weights to verify this. By geometric decay relative to that edge the quotient is bounded independently of $`i,N`$. Thus from every start the chain reaches zero by time $`C N`$ with probability at least $`1/2`$.

From zero, at any later time its law is bounded above by the stationary law divided by the stationary mass of zero, by stationarity. That mass is bounded below uniformly. Choose a fixed $`J`$ such that the chance of being above $`J`$ at any such time is at most $`1/2`$. By the strong Markov property, at step $`\lceil C N\rceil`$ the chance to be at or below $`J`$ is at least $`1/4`$. In the next $`J`$ steps one can go to zero and stay there on the loop with a uniformly positive probability. Hence the transition rows after this block all contain a common positive multiple of the point mass at zero. Iterating a fixed number of blocks gives $`t_{\rm mix}=O(N)`$ by TV contraction.

Choose $`N=O(\log(1/\epsilon))`$ large enough. If $`e`$ is larger use just the reversible truncation. If $`s`$ is larger use accuracy $`c_p s`$ for a sufficiently small fixed $`c_p`$ and then [exact correction](REPAIR.md#3-exact-correction-by-short-visits-to-a-finite-register), possible by positivity of all words. This preserves the three upper bounds.

## 3. Local errors and interior states

For the lower bounds, [reversiblization](REPAIR.md#2-making-a-chain-reversible-without-leaving-a-slow-exceptional-set) preserves state count, increases mixing by at most a universal factor and gives observation error $`O(\epsilon)`$. It suffices to take a reversible chain with score at least $`M-C\epsilon`$, since the score is linear in the given word law.

Use the assigned outward role and coordinate of [the path proof](FOLD.md#3-choosing-an-outward-role-at-each-vertex), with ties assigned by a fixed convention. The expected nonnegative gap of the edge inequality in Section 4 there is at most $`C\epsilon`$, because any unused charge at an endpoint also has the favorable sign. Call an edge bad when its gap exceeds $`\epsilon^{1/2}`$. In stationarity the probability is $`O(\epsilon^{1/2})`$. All other edges have these properties for small $`\epsilon`$:

- There are no two-outward edges. For a two-inward edge both vertices are in role 2 within $`C\epsilon^{1/4}`$ of $`u_*`$ by the unique quadratic minimum.
- Orient an ordinary edge outward to inward, from $`(j,z)`$ to $`(j+1,y)`$. Then
```math
          \mathrm{dist}(z,I_j)\le C\epsilon^{1/4},\qquad
            |y-T_j([z]_{I_j})|\le C\epsilon^{1/4},               \qquad\text{(1)}
```
  where brackets denote clipping. Indeed [the extension residual](CERTIFICATE.md#5-extension-outside-the-four-core-intervals) is bounded below by a constant times the squared excess beyond $`b_j`$. In the charge inequality it is divided by $`1-g_j z`$, bounded above. The other contribution is the gap in a strongly convex minimization. Its minimizer is Lipschitz in $`z`$ also off the core by strong convexity and clipping at endpoints.

In particular the relation (1) can be followed backwards at a cost of at most a fixed multiplication of position error plus $`C\epsilon^{1/4}`$, by the inverse Lipschitz bound on $`T_j`$ and the first estimate of (1). The term “ordinary” here means that precisely one end is outward.

The stationary probability of a two-inward edge is bounded below uniformly as $`\epsilon\to0`$. To verify, project to colored predictions before the role assignment and take a weak subsequential limit of their edge law. The closed constraints in [Section 1 of the extremum proof](INFINITE.md#1-result-and-a-short-observable-criterion) give an exact maximizing law on the compact space. By the path theorem its projection is unique. No mass is at the role thresholds, since every iterate in the exact path has a fixed positive distance from them. Hence the two-inward edge probability converges to the positive loop mass. The same argument gives convergence of vertex probabilities of regions with null boundary in the exact projection.

## 4. A long segment must be present and slow

Write $`v_n=(j_n,z_n)`$ for the exact path coordinates from (7) of the path proof. All lie in the interior a uniform distance from the threshold and the upper endpoint of the full allowed range. There is a fixed $`\lambda\in(0,1)`$ such that distinct positions of the same role up to index $`2l+1`$ are separated by at least $`c\lambda^{2l+1}`$. Indeed $`z_4-z_0>0`$, each forward map has lower Lipschitz constant $`0.49`$, and all stride differences are positive. Also, no positive-index position in role 2 can use a good two-inward edge when its position error is small, since $`z_4\ge T_1(a_1)>0.08`$.

Start by conditioning on a good two-inward edge ending at time zero, with probability bounded below independently of $`\epsilon`$. Then follow outward edges successively for $`l`$ steps. As long as none is bad, (1) keeps the actual roles equal to the successive prescribed roles and the position error at step $`j`$ bounded by $`C D^j\epsilon^{1/4}`$ for some fixed $`D>1`$. Increase $`D`$ to cover either direction of (1) as well. For sufficiently small fixed $`a>0`$ take
```math
                 l=\lfloor a\log(1/\epsilon)\rfloor.
```
Choose $`a`$ such that $`D^{2l+1}\epsilon^{1/4}=o(\lambda^{2l+1})`$. Then the outward probability at any of these steps, conditional even on the full state, is at least a fixed $`\rho>0`$ by the interior margins. By induction the event of reaching $`l`$ by good outward edges, with the initial conditioning included, has probability at least
```math
                       c\rho^l-C l\epsilon^{1/2}.
```
At each step subtract the unconditional probability of a bad edge using stationarity. Take $`a`$ also small enough that $`l\epsilon^{1/2}=o(\rho^l)`$. On this event all visited roles and coordinates are distinct as pairs by separation. This proves the logarithmic state-count lower bound.

Now condition on this whole event and allow any next $`\lfloor l/2\rfloor`$ steps. The chance of even one bad edge is $`O(l\epsilon^{1/2}/\rho^l)=o(1)`$ by stationarity before conditioning. On the rest of the paths, the positions follow a nearest-neighbor walk in the exact segment between indices $`\lceil l/2\rceil`$ and $`l+\lfloor l/2\rfloor`$, to within $`C D^{2l+1}\epsilon^{1/4}`$. Indeed on an outward step use (1) forward, and on an inward step the inverse estimate applies because a two-inward edge at this distance is excluded.

Each exact stride converges to its supremum, and none reaches it. Choose fixed neighborhoods of the four role limits with total stationary probability below $`1/8`$ and null boundary in the exact projection. This is possible because no role limit is an atom in that role. For large $`l`$ the entire approximate segment lies in those neighborhoods. Their stationary probability in the actual chain is below $`1/4`$ by Section 3. Yet conditional on the selected past event the probability of being there at the final time tends to one. The conditional future uses the original Markov transition from a mixture of starts absolutely continuous with respect to the stationary law. Its TV distance is bounded by the essential worst-start distance. Thus $`t_{\rm mix}>\lfloor l/2\rfloor`$, giving the claimed lower bound. $`\square`$

The law-specific argument uses the quantitative gap in the certified inequality. The separate [small-parameter argument](RATE.md) obtains its lower bounds without knowing whether the optimizing path has a loop.
