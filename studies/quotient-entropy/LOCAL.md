# A recurrent pointer and three transient counters

[Interval theorem](RANGE.md) · [Reading the limit](BOUNDARY.md) · [Adding one bit](OBSERVE.md)

## 1. Fixed conventions

Let $`F`$ be free on a finite basis $`S`$ with $`d=|S|\ge2`$. Let $`\mu`$ be a probability whose support generates $`F`$ as a semigroup and whose word length has finite mean. All entropy rates use the same sequence of increments. An increment is spelled by its reduced word in the basis and inverses. The whole path of **letters** includes the intermediate positions within these spells. The entropy clock counts **increments**.

Use the projection

```math
  F\longrightarrow D=\langle r,s\mid r^2=s^2=1\rangle
```

taking the first two generators to $`r,s`$ and the rest to the identity. Denote projection by a bar. The pointer is the current position in $`D`$. Its word graph for $`r,s`$ is a line. The directed port $`(x,a)`$, $`x\in D`$, $`a\in S`$, is traversed positively by reading $`a`$ at $`x`$ and negatively by reading $`a^{-1}`$ at $`x\bar a`$. Even for $`\bar a^2=1`$, the ports $`(x,a)`$ and $`(x\bar a,a)`$ are distinct when $`\bar a\ne1`$. A port with $`\bar a=1`$ is a loop. Let $`N(x,a)`$ record its signed net number of traversals. Keep all these counters as well as the pointer.

For every $`y\in D`$ define an address $`U_y\in\mathbb Z^3`$. Choose three elements $`d_i`$ of $`D`$ so that the pairs $`\{d_i,d_i r\}`$ are disjoint. For the first generator $`a_1`$ take

```math
                      U_y=(N(y d_i,a_1))_{i=1}^3 .
```

Thus in all addresses combined a single letter has total variation at most three in the sum of the $`\ell^1`$ norms.

A local register at $`y`$ belongs to a group $`L`$. Choose elements $`l_{v,a}\in L`$, nonidentity at only finitely many $`v\in D`$, and multiply the register on the right by $`l_{y^{-1}x,a}`$ at positive port $`(x,a)`$ and its inverse at a negative traversal. We always use the **same** rules translated to every $`y`$. Start at identity everywhere. Canceling adjacent inverse letters does not change the resulting data. Concatenation translates the second array by the first pointer before pointwise multiplication. Hence the state, including the counters and the final pointer, is a homomorphic image of $`F`$. In particular it is one group quotient even when every translated register is read simultaneously.

## 2. A line walk that handles nonsymmetric increments

For a walk in $`D`$ with the projected law, both of the following hold.

- At increment boundaries the walk visits every site infinitely often almost surely.
- The expected width of the entire letter path through $`n`$ increments, including intermediate letters, is $`o(n)`$.

Write $`D`$ as $`\mathbb Z\rtimes\{1,-1\}`$ with the sign acting by reflection. An increment has coordinates $`(B_i,\epsilon_i)`$ with integrable $`B_i`$. Until the sign flips, successive translations add in one orientation. Divide the independent increments into blocks ending with the next $`\epsilon_i=-1`$, including it in the block. This event has fixed positive probability, so the blocks are iid with integrable total spelled lengths. For example the expectation of the sum of lengths is obtained by summing the mean length times the probabilities of still needing the next increment. If $`Z_j`$ is the sum of the $`B_i`$ in block $`j`$, the position after each successive pair of blocks adds $`Z_{2j-1}-Z_{2j}`$ with sign now positive. This is a symmetric integrable random walk on the integer line.

For completeness, it returns to zero infinitely often. For its characteristic function $`\phi`$, $`1-\phi(t)=o(|t|)`$ by integrability and symmetry. Fourier inversion for the generating function of the return probabilities gives the integral of $`(1-z\phi(t))^{-1}`$ against normalized Lebesgue measure for $`0< z<1`$. Fatou's lemma near zero gives divergence as $`z\uparrow1`$. The expected number of visits is therefore infinite, implying recurrence by the renewal decomposition. Irreducibility of the original walk on $`D`$ gives the first assertion. For the second, the strong law at the paired block endpoints gives sublinear maximal displacement there. The largest of the first $`n+1`$ block lengths in letters is $`o(n)`$ almost surely by integrability. This proves sublinear width also inside spells, since the line distance is comparable to the absolute integer coordinate up to an additive constant and a fixed factor. For convergence of means, width divided by $`n`$ is bounded by the empirical mean spelled length, a uniformly integrable family.

We will sometimes use a lazy step law $`(\mu+\delta_1)/2`$ and group a fixed number of steps into a block. The block pointer still satisfies the same recurrence conclusion, since its increments generate as a semigroup and have finite mean length. Spelling the steps within each block in turn, without reducing across steps, is allowed. All register data at block ends are unchanged. Laziness here permits padding a prescribed finite word of increments. Deleting the independent holds recovers the original trajectory through increment boundaries and preserves all limiting records.

## 3. Local visits at a fixed address

For each fixed $`y`$, finite set of ports and $`t\in\mathbb Z^3`$, there are almost surely only finitely many letter traversals of these ports with $`U_y=t`$ just before or just after the traversal. This holds even for a finite set of ports very far from $`y`$.

To see it, use lazy blocks as in Section 2. For each $`i`$ there is a word that starts its pointer at $`y`$, travels to $`y d_i`$, reads $`a_1 a_1`$ and undoes the travel word. The pointer returns to $`y`$ and $`U_y`$ changes by the $`i`$-th unit vector. Indeed the journey and its inverse have canceling port counts. The pair in the middle traverses two different positive ports and changes just one of the three selected coordinates. By semigroup generation a fixed number of lazy steps can realize any of the three words as well as identity, all with positive probability. Choose this block length or any larger fixed one.

Cut the path at successive returns of the block pointer to $`y`$, after the almost surely finite initial segment up to its first visit. Cycles are independent with the same law, including consecutive visits one block apart. Their address increments have atoms at zero and each of the three basis vectors. Thus the maximum atom of the address at the beginning of cycle $`j`$ is $`O(j^{-3/2})`$. Indeed in a sum of independent increments separate a fixed positive component uniform on these four atoms. Except with exponentially small probability there are linearly many such terms. The characteristic function of one has modulus strictly less than one off zero on the torus and at most $`\exp(-c|t|^2)`$ near zero by its positive definite covariance. Fourier inversion gives the estimate even after adding the remaining independent terms. One may condition on all component choices first.

The expected number of traversals of any fixed finite list of ports per cycle is finite. The occupation measure up to but excluding return to $`y`$ of the block walk started at $`y`$ is counting measure. Indeed for $`z\ne y`$ sum the probabilities of paths from $`y`$ to $`z`$ avoiding $`y`$ after the first vertex. Reversal with the transposed transition sums the probabilities of first hitting $`y`$ from $`z`$. They sum to one by recurrence of the reversed walk, which has the reflected increment law, and at $`y`$ the count is one by definition. Now sum over starting sites of a block. For each spelled letter of the block and each port, at most one starting site makes that traversal. Independence of the next block gives the bound by the number of ports times the finite expected spelled length of a block.

Condition on the contents of cycle $`j`$. Each traversal in that cycle prescribes a single starting address for the specified before or after value to occur. The starting address is independent of the cycle. Consequently the expected number of selected traversals in cycle $`j`$ is $`O(j^{-3/2})`$. Summing proves the assertion. In particular finite collections of addresses can still be used even though a pointer at a given location by itself returns infinitely often.

## 4. Registers used in the construction

Let $`P`$ be a finite group of order a power of two, including the trivial group, and $`V`$ a finite-dimensional vector space over $`\mathbb F_2`$ with a linear $`P`$-action. Use

```math
        L=V^{(\mathbb Z^3)}\rtimes(\mathbb Z^3\times P).
```

Here the first factor is the direct sum of finitely supported arrays, called lamps, and $`(t,h)`$ acts by $`(t,h)f(z)=h f(z-t)`$. Thus a local state is $`(f,t,h)`$ and an update $`(b,u,k)`$ changes it to

```math
                  (f+(t,h)b,\ t+u,\ hk).
```

The integer component is required to be $`U_y`$, enforced by taking the corresponding port increments in the update. Positive updates use a fixed finite set of addresses for $`b`$, and inverses have the same property. Call these systems, including the counters of Section 1, the register systems. A fixed register system uses a fixed finite set of relative ports. Its quotient group is solvable. Indeed finite 2-groups are solvable, the two additive groups are abelian, and the direct sum over anchors has the same derived-length bound as a single register. The remaining pointer group is soluble as well.

Two facts will be used repeatedly.

- For every fixed $`y`$ and address, the lamp value stabilizes almost surely, even along spelled letters. To affect it the pointer must use one of finitely many ports with one of finitely many values of $`U_y`$. Apply Section 3 and countable intersection.
- $`L`$ is residually a finite 2-group. Reduce addresses and integer positions modulo $`2^k`$, summing lamp values on fibers. This gives a homomorphism to a finite 2-group, separating every prescribed finite set for large enough $`k`$. The shifts and linear action commute with this reduction.

The first fact gives a limiting array on all anchors and addresses, with no finiteness of support assertion for the limit. The second allows finite images of any desired size in the next stage. No change in the three address rules is made between stages.
