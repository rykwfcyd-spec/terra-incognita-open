# A second direction constructed from the words alone

[Minimum words](OPPOSITE.md) · [Limits on a hexagon](HEXAGON.md)

## 1. A closed relation of constant mass

Assume (1) of [the ascending word theorem](OPPOSITE.md), including the uniform positive lower bound $`c_*`$. We will not use a limiting difference kernel. Say $`\xi,z`$ are **compatible** if every ascending word of either is descending for the other. This is a closed symmetric relation since any failure is witnessed by a finite word. Write $`E_\xi`$ for its section in the second variable.

Then for **every** $`\xi`$,
```math
             \nu(E_\xi)=c_*,\qquad
             \nu(E_\xi\cap C_v^+)=
                 c_* q^{-|v|}\mathbf1_{\{\xi\in C_v^-\}} .\qquad\text{(1)}
```
Here $`|v|`$ counts letters. Furthermore $`\xi\mapsto\mathbf1_{E_\xi}`$ is continuous in $`L^1(\nu)`$ and equal sections modulo null sets are equivalent to equal descending trees. The joint law
```math
                   c_*^{-1}\mathbf1_{\{z\in E_\xi\}}\,d\nu(\xi)d\nu(z)
```
has both marginals $`\nu`$. On every edge on which the two decisions differ, changing the viewpoint preserves this joint law between the two domains of reversal.

## 2. Determination by a minimum word

Let $`W`$ be the conull open set of directions admitting an ascending minimum word. For $`\xi\in C_w^+`$ with $`w`$ minimum, we claim
```math
                               E_\xi=C_w^- .\qquad\text{(2)}
```
Necessity is immediate. Take $`z\in C_w^-`$ and any ascending word $`v`$ for $`z`$. From the endpoint of $`w`$ in direction $`z`$ the word $`w^{-1}v`$ ascends. Thus by inversion $`v^{-1}w`$ is also a possible ascending word. Since $`w`$ is minimum, this left extension has the same weight. By [the prepending formula](OPPOSITE.md#3-a-word-of-minimum-weight) repeated over the letters, $`v`$ descends for **every** direction of $`C_w^+`$.

If $`z`$ itself has an ascending minimum word, that word descends for $`\xi`$. The same argument with the roles interchanged now proves the other half of compatibility. In general approximate $`z`$ by points of $`W`$ in the clopen set $`C_w^-`$. Closedness proves (2).

For arbitrary $`\xi`$, the test against almost every $`z`$ is therefore just whether a minimum word for $`z`$ descends for $`\xi`$. It follows by dominated convergence that the sections vary continuously in $`L^1`$. Their mass $`c_*`$ on $`W`$ extends to the support. This test shows also that the descending tree determines the section.

For a descending step $`s`$ at $`\xi`$ consider $`z`$ ascending on $`s`$. We have, almost everywhere in $`z`$,
```math
                  z\in E_\xi\quad\Longleftrightarrow\quad
                          s^{-1}z\in E_{s^{-1}\xi}.\qquad\text{(3)}
```
Indeed we can suppose that both $`z`$ and $`s^{-1}z`$ admit minimum words. In the forward direction every ascending word of $`s^{-1}z`$ can be prefixed by $`s`$ at $`z`$, so it descends at $`s^{-1}\xi`$. Use (2). In the reverse direction every ascending word of $`z`$ can be prefixed by $`s^{-1}`$ at $`s^{-1}z`$, so it descends at $`\xi`$, and use (2) again.

Since $`s^{-1}\xi`$ goes up along $`s^{-1}`$, every compatible second direction there goes down along that label. Thus (3) maps $`E_\xi\cap C_s^+`$ onto the whole section at $`s^{-1}\xi`$ modulo null sets, multiplying its mass by $`q`$. Iterate along $`v`$ to prove (1). In particular the section recovers every descending test. For the joint-law assertion the two changes of density cancel in (3), and symmetry handles the other order.

When the word bound is obtained from an actual bottom level of $`B`$, pairs at that level are compatible almost surely. We have made no identification of the two relations in the reverse direction.

## 3. Degree five

Now take $`k=2,m=3`$. Conditional on $`\xi`$, the two ascending labels of a compatible random $`z`$ are chosen from the three descending labels at $`\xi`$. Each has inclusion probability $`2/3`$ by (1), so the omitted one is uniform. Consequently the two-element ascending set under $`\nu`$ has stationary law for the walk on two-subsets of five labels that chooses a disjoint two-subset uniformly. This graph is connected. Intersecting distinct pairs have a common disjoint neighbor, and disjoint ones are already adjacent. Its regularity and connectedness imply that all ten pairs have probability $`1/10`$.

For any two-letter string $`st`$ with $`t\ne s^{-1}`$, the probability of both steps ascending is therefore
```math
       \nu(C_{st}^+)=q^{-1}\nu\{H_{s^{-1}}=-1,\ H_t=1\}
                       =\tfrac23(\tfrac25-\tfrac1{10})=\tfrac15 .
```
In particular the graph cannot have a square. If two such paths to the same endpoint start with different labels, going up on one forces both initial labels to be ascending. This has probability at most $`1/10`$. The argument excludes even a square in the graph of laws built from these two paths, provided the initial labels differ.

Three-step paths are subtler. The [six-cycle calculation](HEXAGON.md) proves that the local rules for compatible pairs can hold all around a hexagon.

## 4. A restriction on exceptional directions

Let $`F`$ be the set on which the map from a direction to its descending tree is **not locally constant**, relative to all of $`X`$. This is closed and null by the minimum word theorem. If nonempty, it has the following property at each of its points, now for any $`k,m`$.

* All $`k`$ ascending steps lead back into $`F`$. Otherwise at the new point the descending tree is locally fixed, and the inverse step descends, so its subtree locally fixes the original tree.
* At least $`k`$ descending steps lead back into $`F`$. In fact suppose fewer did. For every other descending label $`s`$ the new tree is constant on the image of a sufficiently small neighborhood. Shrink the neighborhood to keep the original step signs fixed as well. By (3) the section on $`C_s^+`$ is then constant modulo null sets. Any compatible second direction has $`k`$ distinct ascending labels among the original descending labels. At least one of them is among these tested labels. Thus the whole section is constant modulo null sets throughout the neighborhood, contradicting (1).

For $`k=2,m=3`$ the orbit of any exceptional direction therefore stays exceptional on at least four edges at every exceptional vertex. An empty exceptional set would give finitely many descending trees by compactness, hence an integer ratio. The existence of such a nonempty null set remains open.

## 5. The first three steps in degree five

Continue with $`k=2,m=3`$ and the word bound. Every reduced three-letter string can ascend. Its weight is strictly above the minimum. In fact $`c_*\le27/160`$, and the normalized weights satisfy
```math
u(w)/c_*\in\{0,1,2\}\cup[8/3,\infty).
```

To see the gap, fix a possible nonempty ascending word $`w`$ beginning with $`a`$. Write $`M=u(w)/c_*`$. The other ascending label $`i`$ on $`C_w^+`$ has probabilities $`\beta_i/M`$ with
```math
\beta_i=M-u(i^{-1}w)/c_*,\qquad \sum_i\beta_i=M .
```
If $`\beta_i>0`$ and $`j`$ is any other candidate then $`\beta_i+\beta_j\ge1`$. Choose a direction in $`C_w^+`$ ascending on $`a,i`$. A compatible second direction $`z`$ can have as its ascending pair the complement of $`\{a,i,j\}`$, a choice of conditional probability $`1/3`$. This $`z`$ descends on $`w`$. By (1) its compatible directions in $`C_w^+`$ have total mass $`c_*q^{-|w|}`$, and can ascend only on $`\{a,i\}`$ or $`\{a,j\}`$.

If there is more than one possible $`i`$, then $`M\ge2`$. With four candidates add the two inequalities for a partition into two pairs. With fewer, compare each positive $`\beta_i`$ to a zero. For $`M>1`$, extend at unchanged weight to the first strict decrease on one end as in [the finiteness proof](OPPOSITE.md#6-only-finitely-many-word-weights-occur). Reverse and invert the word if necessary so the decrease is on the left. This requires more than one possible $`i`$, proving the gap up to 2. With two candidates $`M`$ is the sum of two positive normalized child weights. With three, $`M\ge3`$. With four, every child has weight strictly above the minimum, since the other three $`\beta`$ values have sum at least $`3/2`$ by adding their pair inequalities. Thus $`3M\ge8`$. This proves the claimed gap. The empty word satisfies it as well since the two-letter weight is $`9/20`$ and a one-letter weight of $`3/5`$ precludes a two-letter minimum by the first gap.

For any reduced $`ab`$, all four possibilities for the other ascending label at the start have positive probability on $`C_{ab}^+`$. In the joint law condition on the first direction ascending on $`a`$. At the root the second direction $`z`$ takes its ascending pair uniformly among the four other labels. After moving along $`a`$ it ascends on the inverse and one further label $`R`$, uniform among the other four by preservation under reversal. For a prescribed candidate $`t`$ at the root, the probability that $`z`$ descends on $`t`$ and $`R\ne b`$ is at least $`1/2-1/4=1/4`$.

Given such a $`z`$, the first direction has probability $`1/2`$ of ascending on $`t`$ and probability $`2/3`$ of ascending on $`b`$ after the move. The latter follows by (3), since after the move every compatible direction there descends on the inverse. The intersection has probability at least $`1/6`$. Thus given $`C_{ab}^+`$ the conditional probability of $`t`$ is at least $`(1/4)(1/6)/(1/2)=1/12`$. All four left extensions other than immediate reversal therefore have positive weight and none is minimum. Applying the four-candidate bound to $`M=(9/20)/c_*`$ proves $`c_*\le27/160`$.

There is also a restriction in the other direction. If two directions have the same descending tree, their compatible sections agree modulo null sets. After a common ascending step the mass of their intersection is at least $`1/q`$ times its former value by (3). Different ascending pairs would allow at most one common compatible pair of labels, giving intersection mass at most $`c_*/3`$. Since $`q^{-2}=4/9>1/3`$, the descending tree determines the ascending labels even after two successive ascending moves.

## 6. Finite exact averages for all descending words

Keep the hypotheses of [the ascending word theorem](OPPOSITE.md). Write $`h`$ for the number of distinct positive weights, $`L=\mathrm{lcm}(1,\dots,m)`$ and $`D=L^{h-1}`$. For **each** possible word $`w`$ there is a list of
```math
D\,u(w)/c_*
```
directions $`\xi_i`$ in $`C_w^+`$, with repetitions allowed, such that for **every** finite word $`v`$,
```math
\frac{|\{i:\xi_i\in C_v^-\}|}{D}=\frac{u(v^{-1}w)}{c_*},
 \qquad
                 \sum_i \mathbf1_{E_{\xi_i}}=D\mathbf1_{C_w^-}.       \qquad\text{(5)}
```
The second identity is in $`L^1(\nu)`$. The list can consist entirely of directions admitting minimum words, in which case it holds pointwise. Alternatively **one prescribed direction** of $`C_w^+`$ can always be included.

In particular the empty word gives a single uniform finite sample for all descending-word probabilities under $`\nu`$. For nonempty $`w`$ the same assertion holds under $`\nu`$ conditioned on $`C_w^+`$. Indeed the conditional probability of descending on $`v`$ is $`u(v^{-1}w)/u(w)`$, by moving the basepoint to the end of $`v`$ in the event that $`v`$ descends and $`w`$ ascends. Only individual word tests are specified. Intersections of incomparable descending tests can encode further information.

### Proof

First use directions admitting minimum words. For a word with weight in position $`r`$ in increasing order, express $`\mathbf1_{C_w^-}`$ as a sum of section indicators with positive coefficients in $`L^{1-r}\mathbb Z`$. Keep all chosen directions in $`C_w^+`$. For the smallest weight use (2), with any direction there.

Otherwise take an ascending continuation ending in a strict decrease. Such a continuation exists by the almost sure minimum-prefix property conditioned on ascending on $`w`$. Stop at the word $`a`$ just before the first decrease. The inclusion $`C_a^-\subset C_w^-`$ and equality of probabilities give equality of these clopen sets. If $`j`$ one-letter continuations of $`a`$ keep the weight, the other positive children give
```math
(m-j)\mathbf1_{C_w^-}
             =\sum_{s:\ 0\lt u(as)\lt u(w)}\mathbf1_{C_{as}^-}.           \qquad\text{(6)}
```
This counts the $`m`$ descending choices on each direction of $`C_a^-`$. Each unchanged child has precisely the same descending event. In particular $`1\le m-j\le m`$. Apply induction to the smaller weights and divide by $`m-j`$. All the new ascending cylinders lie in $`C_w^+`$.

Multiply the resulting identity by $`D`$ and take multiplicities. Integrating gives the list length. Integrating over $`C_v^+`$ and using (1) gives the count in (5), since $`q^{|v|}\nu(C_v^+\cap C_w^-)=u(v^{-1}w)`$ by the same change of basepoint and inversion of the word.

For a prescribed direction admitting a **minimum continuation of $`w`$**, follow that continuation to choose each first decrease, include its child in (6), and select the prescribed direction at the minimum. Directions of this kind are dense in $`C_w^+`$ by the conditional minimum-prefix property. Approximate any prescribed direction by them, put it first in the respective lists, and take a convergent subsequence of the entire lists by compactness. All word tests are clopen, and the section map is continuous in $`L^1`$. This proves (5).

### The next weight and complementary sections

In degree five the smallest weight strictly above $`c_*`$ equals $`2c_*`$. Indeed a one-letter weight is below the empty weight, so the second positive weight occurs at a nonempty word. At its first right split, with $`j`$ unchanged children, all other positive children are minimum. There are at most $`4-j`$ of them because immediate reversal is impossible. Their number exceeds $`3-j`$, hence equals $`4-j`$. The weight divided by $`c_*`$ is $`(4-j)/(3-j)`$, which is at least 2 by Section 5. Thus $`j=2`$.

For every $`w`$ with this weight and every $`\xi\in C_w^+`$ there exists $`\eta\in C_w^+`$ with
```math
\mathbf1_{E_\xi}+\mathbf1_{E_\eta}=\mathbf1_{C_w^-}
                        \quad\text{in }L^1(\nu).                    \qquad\text{(7)}
```
Indeed (6) then has coefficient one and two minimum children. The same approximation argument gives (7) for any prescribed $`\xi`$. Equality of the two section maps in $`L^1`$ determines equality of the descending trees by (1). Thus complementation pairs up the descending trees occurring in $`C_w^+`$ without fixed points. The number of pairs is not determined by (7).
