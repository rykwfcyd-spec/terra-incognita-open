# Equality without a quotient onto a single tree

[Overview](README.md) · [Distributional obstruction](BOX.md)

## 1. The published question

In *Sharp lower bounds for the asymptotic entropy of symmetric random walks*, Groups, Geometry, and Dynamics 9 (2015), 711–735, [Gouëzel, Mathéus and Maucourant, Theorem 1.2](https://ems.press/content/serial-article-files/29744#page=3) give two bounds for symmetric walks. In the case of unit length steps in a word metric they are

```math
         2\sqrt{1-\rho^2}\mathrm{atanh}\,\sqrt{1-\rho^2}\le h,
             \qquad 2\ell\mathrm{atanh}\,\ell\le h .\qquad\text{(1)}
```

Here $`h`$ is asymptotic Shannon entropy in nats per step, $`\ell`$ is speed and $`\rho`$ is the limsup of the $`n`$-th roots of return probabilities. The word metric has step second-moment norm one.

[After Example 2.2, p. 716](https://ems.press/content/serial-article-files/29744#page=6) they conjecture that the situation of their (2.1) is necessary for equality. It involves a group epimorphism onto a group whose Cayley graph is a tree, with the step law projecting to the uniform law on the tree generators and with speed, entropy and spectral radius preserved. The [preprint](https://arxiv.org/pdf/1209.3378#page=5) has the same question.

**Counterexample.** The simple walk on the standard Cayley graph of $`F_2\times F_2`$ has equality in **both** parts of (1). No such epimorphism exists. The proof below even excludes a map of the vertices with the required transition probabilities. It leaves both inequalities and the two-likelihood necessary condition in Proposition 2.4 of that paper intact.

## 2. Calculation

Let $`T_d`$ be the infinite regular tree of degree $`d\ge3`$. Give the Cartesian product of $`m`$ such trees the sum distance. At each step choose coordinate $`i`$ with probability $`\alpha_i>0`$, $`\sum_i\alpha_i=1`$, then a uniform neighbor in that tree only. Write

```math
             b=d-1,\quad u=(d-2)/d,\quad r=2\sqrt b/d .
```

For a group example in every degree take $`m`$ copies of the free product of $`d`$ groups of order two, using the separate generators. For $`d=4`$ one can equally take $`F_2`$ in each coordinate. The walk is symmetric and the word distance is exactly the sum distance. The results are

```math
                  \ell=u,\qquad h=u\log b,\qquad
                  \rho=r,\qquad v=\log b ,\qquad\text{(2)}
```

where $`v`$ denotes exponential volume growth in logarithmic units.

* **Speed.** In a tree, distance from the root goes out with probability $`b/d`$ and in with probability $`1/d`$ away from zero. At zero it goes out. Coupled to free signs by reversing negative signs at zero, the correction is the least even nonnegative integer covering the negative running minimum. Its tail is exponentially bounded uniformly over time, by stopping the martingale $`b^{-\text{free position}}`$. The mean distance after $`k`$ steps is $`uk+O(1)`$. Condition on the counts of coordinate choices and add.
* **Entropy.** Given the vector of distances, the positions are uniform on the product of spheres by independent root symmetries. A sphere at depth $`k`$ has log size $`k\log b+O_d(1)`$, including $`k=0`$. The vector of distances has entropy at most $`m\log(n+1)`$. The entropy chain rule gives (2).
* **Spectral radius.** The transition is $`\sum_i\alpha_i P_i`$ on the product, with $`P_i`$ a single tree transition in coordinate $`i`$. A single transition has operator norm $`r`$. For completeness orient edges toward a fixed end so each vertex has one parent and $`b`$ children. For an undirected edge with parent value $`s`$ and child value $`t`$ use $`2|st|\le b^{-1/2}s^2+b^{1/2}t^2`$. Summation and division by $`d`$ give the upper bound. Truncate $`b^{-\mathrm{dist}(o,x)/2}`$ on increasing balls. The Rayleigh quotients tend to $`r`$ since the transition multiplies this function by $`r`$ off the root and last sphere within the ball, each sphere contributing bounded squared norm and the total diverging. Tensor products of these tests give the same lower bound for the product transition, and the triangle inequality gives the upper bound. For a symmetric transitive walk the norm equals the return exponent. Indeed $`P^{2n}(x,y)\le P^{2n}(o,o)`$ by Cauchy–Schwarz and transitivity, so for every finitely supported unit vector $`f`$, $`|\langle f,P f\rangle|^{2n}\le \langle f,P^{2n} f\rangle\le \|f\|_1^2 P^{2n}(o,o)`$ by the spectral theorem. The converse is immediate from the norm.
* **Growth.** The ball contains a sphere in one factor. The decomposition by depth vectors gives at most $`(n+1)^m`$ terms, each bounded by $`C_d^m b^n`$.

Now $`\sqrt{1-r^2}=u`$ and $`2\mathrm{atanh}\,u=\log b`$. This gives equality in both parts of (1), all three conclusions of Theorem 1.1 in the paper, and $`h=\ell v`$. In the two-free-group example the parameters are $`\ell=1/2`$, $`h=(\log3)/2`$, $`\rho=\sqrt3/2`$.

## 3. Why a projection is impossible

A uniform walk on a tree Cayley graph preserving these parameters must have degree $`d`$ by the single-tree formulas. Finite or line cases have zero entropy. The quotient of a finitely generated group with the stated pushforward has finite degree. Each of the original steps must project to a neighbor, since all have positive weight and the projected law has no holding. The resulting vertex map would send the transition at **each** vertex to the uniform transition at its image.

Here is a local contradiction whenever $`m>1`$. Fix $`x`$ and a neighbor $`y`$ in coordinate $`i`$. Write their images as $`X,Y`$. The total probability from $`x`$ of moves in the other coordinates with image different from $`Y`$ is at least

```math
                     1-\alpha_i-1/d+\alpha_i/d .
```

Each such move to $`z`$ makes a commuting square with $`xy`$. In the target tree the images of $`y`$ and $`z`$ are distinct neighbors of $`X`$. Their only common neighbor is $`X`$. Thus from $`y`$ the corresponding moves must **all** lead to image $`X`$. Together with the return edge they send at least

```math
               1-\alpha_i-1/d+2\alpha_i/d
                 =1/d+(1-\alpha_i)(1-2/d)>1/d
```

to $`X`$, a contradiction. For the unweighted two-factor example, at least four of the eight moves at $`y`$ would lead back to $`X`$, where only two are allowed.

This rules out every choice of kernel or target generators in the conjecture. A quotient that merely forgets one coordinate has holding and loses entropy per unit time. A projection allowed to remember the path is a different operation.

## 4. The group need not split

[Radu, Theorem III(i)](https://arxiv.org/pdf/1712.01091#page=4) gives virtually simple $`(6,6)`$-groups acting freely and transitively on the vertices of $`T_6\times T_6`$ by coordinatewise tree automorphisms. Use the twelve elements taking a chosen vertex to its neighbors. They form a symmetric generating set, since in the orbit identification their Cayley graph is exactly this connected product. Its simple walk has (2) with $`d=6`$. It gives the same counterexample on a group with an infinite simple subgroup of finite index.

Such a group has no finite-index subgroup splitting as a direct product of two infinite groups. In fact every finite-index subgroup contains the infinite simple subgroup, since any action of that simple subgroup on finitely many points is trivial. If a finite-index subgroup split, the intersections of both factors with the simple subgroup would be infinite, normal in that simple subgroup and disjoint except at the identity. This is impossible. In particular a replacement conjecture using only virtual direct products of free groups would still miss the example.

## 5. Scope

The counterexample needs no input from the classification of lattices. The Radu example separates the graph mechanism from an algebraic splitting. The proof uses products of equally branching trees and gives integer $`b`$ throughout. The [distributional theorem](BOX.md) below excludes even nonexpanding maps designed separately at each large observation time, without the group or transition conditions.
