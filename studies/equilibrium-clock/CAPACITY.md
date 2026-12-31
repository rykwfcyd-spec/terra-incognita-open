# One lag determines the asymptotic value of the whole interval

[Joint problem](JOINT.md)

## 1. A variational formula with a stationary entropy price

Measure time in units of $`B`$, so the unknown lag belongs to $`[b,1]`$ with $`0<b<1`$. Fix $`k>0`$ and $`s\ge0`$. Let $`n\to\infty`$. Give a finite continuous-time stationary chain the following three budgets.

- Logarithm of the number of states at most $`kn`$.
- Mean jump rate at most $`n`$.
- Stationary entropy production rate at most $`sn`$.

At both times observe the state. Write $`R_n`$ for the smallest possible worst squared error, taking an infimum. For **one fixed finite chain** $`D`$, write $`H_D`$ for the Shannon entropy of its stationary law $`\pi`$, $`r_D`$ for its stationary jump rate and $`e_D`$ for its stationary entropy production per unit time. Use positive masses, at least one moving state and finite entropy production. Put
```math
 F_D(x)=\sum_{i,j:P_x(i,j)>0}\pi_i
                  \frac{(\partial_x P_x(i,j))^2}{P_x(i,j)},
 \qquad
 w_D=\min\{k/H_D,\ 1/r_D,\ s/e_D\},
```
omitting the last constraint if $`e_D=0`$. Here $`P_x`$ is the transition matrix at lag $`x`$.

**Theorem.** In these units
```math
 \boxed{\quad nR_n\longrightarrow \frac1{C(k,s)},\qquad
           C(k,s)=\sup_D w_D F_D(1).\quad}                       \qquad\text{(1)}
```
The same limit holds if the chain is required to have a **uniform** stationary law and every state has exit rate at most $`n`$. It also holds if the log state count is relaxed to stationary entropy at most $`kn`$, with no bound on the finite number of states, and only the mean rate is limited.

In the original units take $`n=AB`$, $`k=K/(AB)`$ and $`s=\sigma/A`$. Multiply the squared error by $`B^2`$. Formula (1) is for fixed $`k,s`$ and includes exact reversibility at $`s=0`$. For $`s>0`$ relative changes $`o(1)`$ in both ratios are harmless by the formula and sandwiching. For the reversible result allow such changes in $`k`$ with $`s=0`$ throughout.

Here $`C`$ is positive by a two-state reversible chain. For $`\psi(z)=2\sqrt z\mathrm{atanh}\sqrt z`$ and $`u(x)^2=\psi^{-1}(x)`$,
```math
                  w_D F_D(1)< u(k+s)^2 \qquad(w_D>0).            \qquad\text{(2)}
```
Indeed use the score of the two observations at lag one as a fixed estimator in [the integrated response inequality](ACTIVITY.md#2-traffic-and-information). Its derivative of mean there and its variance both equal $`F_D(1)`$. The actual entropy available to that inequality is $`H_D-I(X_0;X_1)+e_D`$. The mutual information is strictly positive since an exponential of a finite matrix is invertible. Monotonicity of $`J`$ in both arguments, strict in the entropy argument, gives (2). Thus even in the known equality cases the supremum reaching $`u(k+s)^2`$ needs a sequence of designs.

This removes all estimation and all times except one from the sharp-coefficient question. It leaves a supremum over unbounded finite dimensions. It does not identify that supremum at general noninteger ratios.

## 2. Why the last lag suffices

The joint probability vector $`p(x)=(\pi_i P_x(i,j))_{ij}`$ has fixed support for positive lags. The matrix exponential is invertible and its derivative is nonzero. Thus $`F_D(x)>0`$. The vector curve is injective, since otherwise $`P_y=I`$ at some $`y>0`$, impossible for a nonzero finite jump generator. Moreover $`F_D`$ is nonincreasing. Apply $`P_h`$ to the second observation, holding $`h`$ fixed. This maps $`p(x)`$ to $`p(x+h)`$ and its derivative to the new derivative. Conditional expectation of the score only decreases its second moment.

For the converse take any admissible design including the relaxed ones, and clip the estimator to $`[b,1]`$. It suffices to consider risk $`R=O(1/n)`$, as the construction below permits. The bias is at most $`\sqrt R`$ in absolute value, so the derivative of its mean is at least $`1-o(1)`$ somewhere in $`[1-n^{-1/4},1]`$. At that point $`x`$ the squared derivative is at most $`R F_D(x)`$ by the score identity. Multiply all rates by $`x`$. The resulting finite chain is admissible with the same budgets, has weight at least $`1/n`$ and information at one equal to $`x^2 F_D(x)`$. This proves the lower bound without needing a uniform modulus of continuity across designs.

For the upper bound first take $`m`$ independent copies of a fixed $`D`$. A closest point on the probability curve to the empirical frequencies of $`\lfloor m^{2/3}\rfloor`$ pilot copies gives a preliminary estimate $`y`$. On the compact interval the curve has a Lipschitz inverse on its range, by injectivity and nonzero derivative. Hence uniformly in $`x`$,
```math
                         \mathbb E_x|y-x|^4=O(m^{-4/3})
```
by the fourth moment of the empirical frequencies. With the remaining copies average the individual scores $`\partial_y\log p_Z(y)`$ of the observed pairs $`Z`$, divide by $`F_D(y)`$ and add to $`y`$. Clip the result. All scores and their derivatives used here are bounded on the fixed support over this interval. Before clipping, the conditional bias is $`O(|x-y|^2)`$ by Taylor expansion of $`p(x)`$ at $`y`$. Conditional variance is
```math
              \frac{F_D(x)^{-1}+O(|x-y|)}{m-\lfloor m^{2/3}\rfloor}.
```
This proves a uniform squared risk bound $`(F_D(1)^{-1}+o(1))/m`$. Constants may depend on the fixed design. No uniform efficiency for growing finite experiments was assumed.

## 3. Compressing independent clocks without changing their experiment appreciably

Fix $`\delta>0`$. In the product chain keep the set $`T`$ of configurations $`i`$ with mass $`v_i`$ and exit rate $`r_i`$ satisfying
```math
            -\log v_i\le m(H_D+\delta),\qquad
                 r_i\le m(r_D+\delta).
```
Both quantities are sums of bounded independent variables under stationarity. Thus $`v(T^c)`$ is exponentially small in $`m`$, with constants depending on $`D,\delta`$. The probability of **any** visit to $`T^c`$ up to lag one is bounded by
```math
                 v(T^c)(1+m\max_j r_j^{\,D}),
```
where $`r_j^{\,D}`$ denotes a one-copy exit rate. Indeed incoming stationary traffic to the complement equals outgoing traffic.

We use the process with time outside $`T`$ deleted. Its stationary law is $`v`$ restricted to $`T`$ and normalized, its exit rates only decrease, and its entropy production is at most $`m e_D/v(T)`$. Here are details for the latter claims. Work with unnormalized balanced flows $`a_{ij}=v_i k_{ij}`$. Deleting one state $`z`$ with total outgoing flow $`d_z>0`$ replaces the flows for surviving $`i\ne j`$ by
```math
                         a_{ij}+a_{iz}a_{zj}/d_z.
```
This follows by following a jump to $`z`$ with its next destination, ignoring returns to the same state. Balance persists and outgoing flow at each surviving state cannot increase. Isolated states can simply be omitted. The log-sum inequality bounds the new sum of $`a_{ij}\log(a_{ij}/a_{ji})`$ by the old contribution off $`z`$ plus
```math
              \sum_{i,j\ne z}\frac{a_{iz}a_{zj}}{d_z}
                        \log\frac{a_{iz}a_{zj}}{a_{jz}a_{zi}} .
```
The latter is precisely the old contribution incident to $`z`$, by balance. Omit jointly zero terms. Iterate, then normalize. This argument covers components disjoint from $`T`$ as well. Starting at the normalized restriction, the new experiment can be coupled to the old one at cost exponentially small in $`m`$, by the visit bound and the cost of conditioning the start.

Finally set $`Q=\lceil\exp(m(H_D+2\delta))\rceil`$, write $`w_i=v_i/v(T)`$ on $`T`$, and take $`l_i=\lceil Qw_i\rceil`$ copies of state $`i`$. Multiply its exit rates by $`Qw_i/l_i`$ and split each transition to $`j`$ equally among its $`l_j`$ copies. The new stationary law is uniform by balance. The total flow between groups is the previous flow times $`Q/\sum_i l_i\le1`$. Forward to reverse ratios are unchanged, so entropy production cannot increase. Every multiplier is within $`e^{-m\delta}`$ of one since $`Qw_i\ge e^{m\delta}`$. The projected start differs by $`O(e^{-m\delta})`$ in total variation, and thinning the jumps changes the projected path through lag one with probability at most $`m(r_D+\delta)e^{-m\delta}`$. The number of states is at most $`Q+\exp(m(H_D+\delta))`$.

Use $`m=\lfloor n(1-\epsilon)w_D\rfloor`$ with fixed $`w_D>0`$ and $`0<\epsilon<1`$. Choose $`\delta`$ sufficiently small given this slack. All three original budgets hold for large $`n`$, with the individual exit rate bound, including exact zero dissipation when required. Apply the product estimator to the projected endpoints, extending it arbitrarily within the interval off the original support. Exponentially small coupling errors cost $`o(1/m)`$ in risk. Let $`\epsilon`$ decrease to zero and take the supremum over fixed designs. This proves (1). $`\square`$

## 4. Prior ingredients

Monotonicity of temporal Fisher information in homogeneous relaxation is in [Ito and Dechant, equation (15)](https://arxiv.org/pdf/1810.06832). Here the first reading is an unchanged label. The update of the pilot estimate is the classical one-step score method. Deletion and log-sum control of entropy production are related to [Jia, section on removal of transient states](https://arxiv.org/pdf/1605.03499#page=9), where time-scale separation motivates reduction. Our calculation uses unnormalized stationary flows exactly and accounts for the normalization separately. The same trace elimination and its log-sum estimate already appear in [the resource study, Section K.5](../resource-tradeoffs/PROOF.md#k5-a-trace-chain-removes-rare-visits). The additional point is the simultaneous conversion of the information of a fixed finite experiment and three mean prices into a uniform worst-risk design obeying hard state and rate limits.

## 5. Can independent clocks supply the missing mergers?

For this part use the actual bound on the number of states. Keep $`k>0`$ fixed in the limit, allow stationary entropy production $`o(n)`$, and suppose a product of independent stationary chains with **separate jump times** attains worst risk $`(1+o(1))/(nu(k)^2)`$. The number of factors can grow. Pick a random factor $`f`$ with probability proportional to its stationary jump rate $`r_f`$. This is the distribution seen by a random stationary jump. Write $`K_f=\log M_f`$ with $`M_f`$ the number of its positive-mass states.

**Claim.** In probability over this choice,
```math
     r_f\to\infty,\qquad K_f/r_f\to k,\qquad
     e_f/r_f\to0,\qquad I(X^f_0;X^f_1)/r_f\to0.
```
The [local game](GAME.md) and [route](ROUTES.md) conclusions are necessary **inside** the chosen factor with its own size and traffic. In particular, if $`q=(1+u(k))/(1-u(k))`$ is noninteger, the shortest cycle length in the factor is $`o(r_f)`$ in probability. Assign infinite girth to a forest. Thus the many possible orders in which different components can move do not by themselves provide the required mergers.

To see this, write $`I_f=I(X^f_0;X^f_1)`$ and $`H_f=H(X^f_0)`$. In the stationary directed jump measure up to time one write $`\ell_f`$ for the log flux ratio including the posterior on the initial state and $`z_f=\tanh^2(\ell_f/2)`$ as in [the joint proof](JOINT.md#5-why-an-average-of-different-ratios-is-problematic). A jump of a factor has exactly that ratio in the product because all other likelihoods cancel. Mutual information adds. With $`r=\sum_f r_f\sim n`$, the equality argument there gives
```math
 \sum_f (K_f-H_f+I_f+e_f)=o(n),\qquad
 \sum_{f:r_f>0} r_f\,\mathbb E_f|\psi(z_f)-k|=o(n).
```
Here $`\mathbb E_f`$ uses the normalized jump measure in the factor. The entropy identity $`r_f\mathbb E_f\psi(z_f)=e_f+H_f-I_f`$ gives $`K_f/r_f\to k`$ in mean absolute deviation under the stated random choice, and all nonnegative errors divided by $`r_f`$ tend to zero in probability.

Consider any sequence of selected factors along which all those errors vanish. If $`r_f`$ stayed bounded on a subsequence then $`M_f\ge2`$ would be bounded as well. Pass to a fixed size. The stationary laws tend to uniform since $`K_f-H_f\to0`$, so bounded average rates bound the generators entrywise. Take a convergent subsequence. The limit has $`I_f=0`$, requiring identical transition rows at time one. This contradicts invertibility. Consequently $`r_f\to\infty`$. The proof of [the finite-time game](GAME.md#2-making-a-finite-time-game) needs only this divergence, negligible relative entropy production and concentration of the log ratio. The [path proof](ROUTES.md#2-an-information-identity-uniform-over-the-path) additionally uses $`L^1`$ convergence of $`\psi(z_f)`$, $`K_f/r_f\to k`$ and saturation of $`H_f-I_f`$ relative to $`K_f`$. All were just obtained. Apply both proofs to this sequence. If any of the asserted conclusions failed in probability one could select such a sequence violating it on a subsequence. $`\square`$

The size qualification matters. At the relaxed stationary entropy price one can dilute any large device by using it with tiny stationary probability, otherwise staying at a single isolated state. Information at a fixed lag and traffic both scale by that probability, and the entropy costs just the scaled price plus the entropy of the binary choice. That can keep the average rate of a factor bounded. The full log state count of such a factor does not decrease.
