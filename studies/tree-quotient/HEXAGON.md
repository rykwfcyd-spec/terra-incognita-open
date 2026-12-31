# The local compatibility rules allow a hexagon

[Derivation of the rules](COMPATIBLE.md) · [Exact certificates](hexagon.py)

## 1. A failed obstruction and a sharp interval

In degree five with two ascending choices, [the word hypothesis excludes a square](COMPATIBLE.md#3-degree-five). The prediction that these local constraints also exclude a hexagon is false.

Use the following finite problem. At each vertex of a six-cycle, observe the signs for one direction around the cycle and a second compatible direction. Impose the change of density for the first marginal along each edge, symmetry in the two directions, the conditional choice rule at the root, and preservation of the pair law on rerooting across disagreement edges.

Choose the root uniformly among the six vertices and the order around the cycle uniformly. The probability $`T`$ that the first direction goes up three times in succession satisfies the sharp bounds
```math
                          17/225\le T\le 2/25.\qquad\text{(1)}
```
Both endpoints are possible for this finite problem. The average over the twelve choices of root and order is part of the claim. With the full pair kernel, [the tail bound below](#4-a-hexagon-forces-a-heavier-tail) gives a further restriction on groups.

## 2. The finite linear system

Encode the signs along the six successive edges by a six-bit integer $`x`$, with the first edge in the least significant bit. A set bit means $`+1`$, and $`\sigma_i(x)`$ denotes the sign at index $`i`$ modulo six. Exactly three bits must be set since the height returns to its starting value. Write $`H(x)`$ for the subset of the two incident labels that ascend at the root. Include the forward label if $`\sigma_0=1`$ and the backward label if $`\sigma_5=-1`$. Let $`R`$ rotate one step forward and $`J`$ reverse the order, negating all signs.

Average the root laws over the twelve choices just described. The resulting probabilities $`W(x,y)`$ obey the following linear rules. Conversely an averaged solution with the stated symmetry gives a local model by using the same distribution at all vertices in their own coordinates.

1. The entries are nonnegative, of sum one, symmetric in $`x,y`$ and invariant under simultaneous $`J`$. Put $`P(x)=\sum_y W(x,y)`$. Then $`P(Rx)=q^{\sigma_0(x)}P(x)`$ with $`q=3/2`$. Indeed moving the root one step reweights the first marginal before rotating the labels.
2. For each possible subset $`h`$ of the two incident labels, $`3\sum_{H(y)=h} W(x,y)=\mathbf1_{\{h\cap H(x)=\varnothing\}}{1+|H(x)|\choose 2-|h|}P(x)`$. Given the first direction, the two ascending choices for the second form a uniform pair among three. Exactly $`1+|H(x)|`$ of these three are outside the two incident labels. The formula therefore remains valid given just $`x`$.
3. If $`\sigma_0(x)\ne\sigma_0(y)`$ then $`W(Rx,Ry)=W(x,y)`$. This is [the preservation law](COMPATIBLE.md#2-determination-by-a-minimum-word). It applies backwards as well.

For a positive entry the two high subsets must be disjoint and have nonempty union. The latter follows because four distinct high labels cannot fit among the other three. Also, in either direction around the cycle, the first edge encountered with equal signs must be descending for both in the direction of travel. Otherwise move across the preceding disagreement edges by rule 3 and violate rule 2. This deletes only forced zeros.

## 3. Two certificates

Run from this directory with Python 3.10 or later, using only the standard library.

    python -B hexagon.py

There are 20 single patterns. The support test leaves 140 ordered pairs. Rule 3, reflection and exchange of the two directions identify variables in 19 orbits. Label each variable by its least pair in lexicographic order. It is the mass of **one** ordered pair, without multiplication by the orbit size. The remaining affine equations have rank 11. Here $`T=P(7)`$ since the first three signs being positive forces the last three negative.

For example, writing $`w_{a,b}`$ for a variable, elimination gives
```math
         225T-17=120w_{21,44}+100w_{21,52}+100w_{21,56}+20w_{22,44}.
```
For $`2-25T`$ the analogous nonnegative combination is given by the twelve entries of the dictionary named upper in [the exact calculation](hexagon.py). Both identities are checked by reducing their augmented coefficient rows against a basis of the equality rows over the rational numbers. Nonnegativity gives (1). The program then substitutes two explicit nonnegative integer vectors divided respectively by 1800 and 100 into every equation, obtaining equality at the respective ends. Convex mixing realizes the intervening values.

## 4. A hexagon forces a heavier tail

Assume the degree-five walk has the two values on its full boundary, **eventual agreement** and a **lower endpoint** for [the common law](LAW.md). Let $`P_n`$ denote the mass at its lowest value plus $`2n`$. Put $`q=3/2`$ and let $`z`$ be the unique root in $`(3/2,2)`$ of
```math
544z^3-198z^2-297z-1039=0 .
```
The polynomial changes sign and is strictly increasing there. Set $`R=q^2/z`$, about $`1.46779`$.

**If a six-cycle exists, then $`P_n\ge c R^{-n}`$ for all sufficiently large $`n`$, for some $`c>0`$.** This also applies to a six-cycle in the graph of starting laws with distinct incident labels. In particular the conclusion excludes a hexagon when $`P_n`$ is bounded by a polynomial in $`n`$ times $`q^{-n}`$.

### Keeping the height of a pair

Use the same uniformly chosen root and order as in the local problem. Draw the two directions independently from the law at this root. For sign patterns $`x,y`$ let $`W_n(x,y)`$ be the joint probability of these patterns and level $`n`$ of the pair kernel. It is symmetric. Write $`P(x)`$ for the probability of the first pattern, and $`h_i(x)`$ for its vertex heights after moving the minimum on this cycle to zero. Subscripts on the cycle are modulo six. Put $`l_i(x)=\min(h_i(x),h_{i+1}(x))`$.

The minimum-level pair law satisfies all the local rules above by [the step formula](LAW.md#3-the-distribution-at-a-specified-step). Indeed the first marginal conditioned on that level is unchanged. There can be no shared ascending label, and each descending label of the first direction is used by the second with probability $`2/3`$. This forces the uniform choice of two of the three. Thus $`T=P(7)\ge17/225`$.

With $`X_i=h_i(x)-h_0(x)`$ and $`Y_i=h_i(y)-h_0(y)`$, changing the root gives
```math
W_{n-(X_i+Y_i)/2}(\mathcal R^i x,\mathcal R^i y)
                   =q^{X_i+Y_i} W_n(x,y),                    \qquad\text{(2)}
```
where $`\mathcal R`$ is the cyclic shift called $`R`$ in the local calculation. Negative levels have weight zero. This follows by changing both densities and subtracting $`X_i+Y_i`$ from the pair kernel. In particular it uses recentering at arbitrary vertices. Define $`D_n`$ as the probability at level $`n`$ for the second direction to ascend on a specified descending step of the first, conditional on the first direction alone. The common-law step formula gives, for an ascending step of the first, mismatch probability $`qD_n`$ at this level. Also
```math
D_n\le P_n,\qquad P_{n+1}\ge (q-1)q^{-2}P_n
```
by the same formula for the probability of sharing an ascent.

### A polynomial inequality on the patterns

For the undirected edge $`i`$ of $`x`$, read the six bits starting at that edge in either direction and take the smaller integer $`j_i(x)`$. Traversing an edge in reverse negates its sign. Write $`D=2z^2+3z+5`$ and use
```math
\begin{aligned}
 b_7&=24z^2(z+1), & b_{11}&=24(z^2+1),
 \\ b_{13}&=-24(z+1), & b_{19}&=0,
 \\ b_{21}&=3D, & b_{25}&=24(z+1),
 \\ b_{28}&=24z(1-z), & b_{37}&=0,
 \\ b_{41}&=14z^2+37z+51, & b_{49}&=-24(z+1).
\end{aligned}
```
Then for every two different patterns and all $`3/2\le z\le2`$,
```math
\sum_{i:\sigma_i(x)\ne\sigma_i(y)}
    z^{\lfloor(l_i(x)+l_i(y))/2\rfloor}
    (b_{j_i(x)}+b_{j_i(y)})\ge0.                            \qquad\text{(3)}
```
It is strictly positive for $`(7,56)`$. For verification, insert $`z=(3+4t)/(2+2t)`$ and multiply by $`(2+2t)^5`$. Each of the six coefficients is nonnegative in all 190 unordered cases, and positive in the indicated case. The function **check_tail** in [the exact calculation](hexagon.py) enumerates them using integers and checks the following orbit sums using rational arithmetic.

Write $`p_x=P(x)q^{-h_0(x)}`$, constant on each orbit of rotations and reflections by the one-direction law. There are four orbits with smallest codes $`7,11,13,21`$. For each orbit $`\mathcal O`$ the sum of $`q^{l_i(x)} b_{j_i(x)}`$ over all six edges of all its members equals
```math
\frac{72}{5}D\sum_{x\in\mathcal O}q^{h_0(x)}
       -9(167+81z+54z^2-32z^3)\mathbf1_{\{7\in\mathcal O\}}.
```
Multiply by the respective $`p_x`$ and use $`p_7=T`$ to get
```math
L=\sum_{x,i}p_x q^{l_i(x)} b_{j_i(x)}
       =\frac{72}{5}D-9(167+81z+54z^2-32z^3)T\le0.           \qquad\text{(4)}
```
At the chosen root $`z`$, the last expression is zero for $`T=17/225`$ and decreasing in $`T`$.

### Truncating the level sum

Suppose along some $`n\to\infty`$ that $`R^nP_n\to0`$. Truncate the sums
```math
F(x,y)=\sum_{j=0}^{n-3}R^j W_j(x,y),\qquad
 d=\sum_{j=0}^{n-3}R^j D_j .
```
For $`x,y`$ fixed the absolute shift in (2) is at most three. Shifting the upper endpoint therefore costs $`o(1)`$ by the lower bound on $`P_{j+1}/P_j`$ above, applied back from $`n`$. At the lower endpoint the missing terms are zero by (2). Consequently
```math
F(\mathcal R^i x,\mathcal R^i y)
             = z^{(X_i+Y_i)/2} F(x,y)+o(1).                \qquad\text{(5)}
```
On a disagreement edge, $`h_i(x)+h_i(y)=l_i(x)+l_i(y)+1`$. The parity of $`l_i(x)+l_i(y)`$ there is fixed by $`h_0(x)+h_0(y)`$. Thus the power in (5) is $`z^{\lfloor(l_i(x)+l_i(y))/2\rfloor}`$ times a strictly positive factor depending only on the unordered pair of patterns.

Sum the left side of (5) over $`y`$ disagreeing at edge $`i`$. By the mismatch probabilities this gives exactly
```math
q\,d\,p_x q^{l_i(x)} .
```
Indeed an ascending sign contributes the extra factor $`q`$, and for a descending sign $`h_i(x)=l_i(x)+1`$. Multiply by $`b_{j_i(x)}`$ and sum over $`x,i`$. This gives $`qdL\le0`$. On the right of (5) group the two orders of each pair using symmetry of $`F`$. By (3) every contribution is nonnegative apart from the vanishing truncation error. One is bounded below by a fixed positive number, since $`\sum_j W_j(7,56)>0`$. For a first direction ascending the three steps to the opposite vertex, every second direction at the minimum descends on that whole path by (2). This forces the pattern $`56`$ at the very same root. The minimum-level probability of $`(7,56)`$ is $`P_0 T>0`$. This contradicts (4).

It follows that $`\liminf_n R^nP_n>0`$, as claimed.
