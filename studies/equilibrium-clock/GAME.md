# An arithmetic obstruction for clocks with few likely destinations

[Joint problem](JOINT.md)

## 1. A finite list for every destination bound

For $`d\ge1`$ let $`\mathcal V_d`$ be the set of values of all finite zero-sum matrix games with at most $`d`$ rows and entries in $`\{0,1\}`$. Use the convention that the row player maximizes. Repeated columns may be deleted, so there are at most $`2^d`$ columns to consider. The set is finite and rational, by the linear program for the value (a finite rational polytope attains its optimum at a rational vertex).

Consider the finite machines in [the joint problem](JOINT.md#1-two-necessary-bounds). Write $`K=\log M`$. Suppose
```math
 \sigma=o(K),\qquad K/(AB)\longrightarrow c\in(0,\infty),
       \qquad u=u(c),\quad q=(1+u)/(1-u),\quad p=1/(1+q).
```
For state $`i`$ with positive exit rate $`r_i`$, let $`\tau_d(i)`$ be one minus the sum of the $`d`$ largest probabilities $`k_{ij}/r_i`$ of its next destination, with zero padding. Draw $`i`$ with probability $`\pi_i r_i/A_*`$, where $`A_*`$ is the actual total stationary rate.

**Theorem.** If the squared risk is asymptotic to $`B/(A u^2)`$, then for each fixed $`d`$ with $`p\notin\mathcal V_d`$ there exists $`\epsilon_d>0`$ such that
```math
                     \Pr\{\tau_d(i)<\epsilon_d\}\longrightarrow0.     \qquad\text{(1)}
```
In particular if $`q`$ is irrational, every fixed destination bound fails, even if it is required only on a positive fraction of the jump traffic and allows vanishing probability of additional destinations. No bound on the maximum exit rate or on the smallest stationary mass is used.

## 2. Making a finite-time game

Under the stated optimality hypothesis, [Section 5 of the joint proof](JOINT.md#5-why-an-average-of-different-ratios-is-problematic) gives $`A_*/A\to1`$. Choose $`t`$ uniformly in $`[0,B]`$, $`i`$ by the traffic law and $`j`$ with conditional probabilities $`a_j=k_{ij}/r_i`$. Let $`\nu_i(s)=\Pr\{X_0=s\mid X_t=i\}`$, and independently of $`j`$ given $`t,i`$ draw $`s`$ according to $`\nu_i`$. For $`t>0`$ these are rows of the reversed semigroup. Within every communicating class all entries there are positive. We discard zero stationary mass and no edge can have positive flow in only one direction at finite entropy production.

Set $`k^*_{ij}=\pi_j k_{ji}/\pi_i`$ for $`j\ne i`$. Its row sum is $`r_i`$. Define
```math
               R_{js}=\frac{k^*_{ij}\nu_j(s)}{k_{ij}\nu_i(s)}.
```
Then $`R_{js}=\exp(-\ell)`$ with the notation of the joint proof. Write $`C_{js}=1`$ for $`R_{js}\ge1`$ and zero otherwise. The necessary concentration there implies
```math
               \mathbb E|R_{js}-q^{-1}-(q-q^{-1})C_{js}|\to0 .        \qquad\text{(2)}
```
Indeed $`|\ell|\to\log q`$ in probability. To check uniform integrability, exchange the directed endpoints under the original joint law. This multiplies the measure by $`R_{js}`$ and replaces the ratio by its reciprocal. Thus
$`\mathbb E[R_{js}1_{\{R_{js}>T\}}]=\Pr(R_{js}<1/T)`$, which has limit zero for each fixed $`T>q`$.

The **row** mean of $`R`$ against $`\nu_i`$ is $`k^*_{ij}/k_{ij}`$. Its mean absolute difference from one under the traffic law is $`o(1)`$. Indeed it equals the $`\ell^1`$ distance of the normalized directed flows from their reversals. By Pinsker this is bounded by $`\sqrt{2\sigma/A_*}=o(1)`$.

The **column** mean against $`a`$ is $`1+\partial_t\nu_i(s)/(r_i\nu_i(s))`$ by the backward equation of the reversed chain. Its mean absolute difference from one at fixed positive $`t`$ is
```math
       \frac{1}{A_*}\sum_i\pi_i\sum_s|\partial_t\nu_i(s)|
                       \ \le\ \frac{1}{\sqrt{t A_*}}.                 \qquad\text{(3)}
```
To see this, run the reversed chain for time $`t`$ starting at stationarity and change every rate by a factor $`1+\theta`$. With $`N_t`$ the jump count, the path score at zero is
$`N_t-\int_0^t r_{X_z}dz`$ from the product of the rates and the survival factors. It has mean zero and second moment $`t A_*`$ by the compensated jump count identity. The derivative of the joint endpoint probabilities is the expectation of this score on each event, and also equals $`t\pi_i\partial_t\nu_i(s)`$ by time scaling. Sum absolute values and use Cauchy–Schwarz. For each finite chain the path differentiation follows from domination by a Poisson count with its own finite maximum rate. No such maximum enters (3). Averaging (3) over time gives at most $`2/\sqrt{B A_*}`$.

Since $`p=(1-q^{-1})/(q-q^{-1})`$, these two estimates and (2) show that the nonnegative error
```math
  E(t,i)=\sum_j a_j\left|\sum_s C_{js}\nu_i(s)-p\right|
              +\sum_s \nu_i(s)\left|\sum_j a_j C_{js}-p\right|
```
has expectation tending to zero. This is approximate equalization in the two players' own weighted mean, without any uniform accuracy assumption.

## 3. Restricting the number of likely rows

If there were games with $`\tau_d+E\to0`$ and fixed $`p\notin\mathcal V_d`$, take a sequence of them. Retain the $`d`$ largest row weights and renormalize. This changes the second error by at most $`2\tau_d`$ and the first is at most its old value divided by $`1-\tau_d`$. Combine columns with identical patterns on the retained rows, adding their probabilities. Pad to $`d`$ rows and $`2^d`$ columns. Pass to a subsequence with constant binary matrix and convergent row and column distributions.

After deleting rows and columns of zero limiting weight every remaining row payoff and every remaining column payoff equals $`p`$. These strategies certify value $`p`$ for that submatrix. This contradicts $`p\notin\mathcal V_d`$. Hence $`\tau_d+E`$ is uniformly bounded below by some positive number depending only on $`p,d`$. Apply this to the games in Section 2 and use $`\mathbb E E\to0`$ to prove (1). $`\square`$

For each rational $`p=k/d\in(0,1/2)`$ the cyclic matrix with $`k`$ consecutive ones in each row and uniform strategies attains the required local value. This says nothing yet about compatibility of the games along a path. [Gouëzel, Mathéus and Maucourant, Proposition 2.4](https://arxiv.org/pdf/1209.3378#page=6) give the related two-likelihood condition on the Poisson boundary of symmetric group walks. Here the columns are the initial states of the actual finite machine, and (3) handles the absence of exact harmonicity at a finite time. The obstruction leaves unrestricted degrees open.

## 4. Infinitely many destinations need not use infinite entropy locally

Call a binary matrix *equalized* at $`p`$ by strategies $`a,b`$ if every positive-weight row has payoff $`p`$ against $`b`$ and every positive-weight column has payoff $`p`$ against $`a`$. Use only their supports.

**Proposition.** For every real $`0<p<1/2`$ there is a symmetric binary matrix on a countable set and the **same** equalizing probability strategy for rows and columns, with exponentially decreasing tail in a suitable ordering. Both entropies satisfy
```math
                       \log(1/p)\le H\le\log(1/p)+C p               \qquad\text{(4)}
```
for an absolute constant $`C`$. The lower bound holds for every equalizer.

For the lower bound, each positive-weight row participates in at least one entry equal to one. Its probability cannot exceed $`p`$ by that column's payoff. Apply the same argument to columns and average the negative logarithm of the atom weights.

For a rational $`r=k/d\in[0,1]`$ use a symmetric game on residues modulo $`d`$ with entry one if the **sum** of the two indices lies in $`\{0,\ldots,k-1\}`$ modulo $`d`$. The uniform probabilities give $`r`$. Complementation of all entries changes a value $`x`$ to $`1-x`$ and keeps the strategy. For a block diagonal game with zeros outside the blocks and positive block values $`v_j`$, the equalized value is $`(\sum_j 1/v_j)^{-1}`$, assigning each block that value divided by $`v_j`$ in probability.

First realize every $`x`$ in $`I=[1/5,1/3]`$ with a uniform tail estimate. Choose a multiple $`a`$ of $`1/4`$ in
```math
                   [1/x-3/2,\ 1/x-5/4].
```
It lies in $`[3/2,15/4]`$. There is $`x'\in I`$ with $`1/x=a+1/(1-x')`$. Take a block with rational value $`1/a`$ and a second block equal to the complement of the recursive game at $`x'`$. The first has at most 15 rows, the second receives mass $`x/(1-x')\le1/2`$. Repeat. This defines a countable matrix since each pair of indices is decided at a finite depth, allowing for the intervening complements. The total mass still unassigned after $`j`$ stages is at most $`2^{-j}`$. Every individual row has the prescribed payoff by the finite calculation from its first block back to the root. The entropy is at most $`2\log 2+\log 15`$, by the geometric bound on the number of binary decisions and the final uniform draw.

Next handle $`x\in[1/3,1/2]`$. Choose a multiple $`r`$ of $`1/10`$ in $`[2x-1/3,2x-1/5]`$, so $`y=2x-r`$ lies in $`I`$ and $`r\in[0,1]`$. Use two blocks of indices with equal mass, each carrying a copy of the game for $`y`$ and an extra independent uniform residue modulo ten. Within blocks ignore the residue and play the game for $`y`$. Between blocks use only the two residues, with payoff one if their sum modulo ten is below $`10r`$. This is symmetric and has value $`(y+r)/2=x`$. The extra entropy is $`\log 20`$.

Finally put $`n=\lfloor1/p\rfloor-2`$ and $`a=1/p-n`$, so $`2\le a<3`$. Use a block diagonal game with $`n`$ singleton blocks of value one and one block of value $`1/a`$. The first $`n`$ indices each have probability $`p`$, and the remaining block has weight $`ap<3p`$ and bounded conditional entropy $`H_0`$. The total entropy is
```math
                  \log(1/p)+ap(H_0-\log a),
```
as required. The ordering by successive finite blocks gives an exponential tail, with the initial segment allowed to depend on $`p`$. $`\square`$

Truncating both strategies to a finite initial segment and renormalizing changes every remaining row and column payoff by at most twice the omitted mass. Thus even when exact **finite** equalization is impossible, exponentially accurate local equalization is compatible with bounded entropy. The construction uses rational blocks in place of the unrestricted partial quotients suggested in the prediction. It answers a question about the necessary conditions at one state only.

The finite ingredients are elementary matrix game facts, including the equalizing-strategy principle and rationality of values via linear programming. See [Sagnol and Borndörfer, lecture notes on matrix games](https://www.zib.de/userpage/sagnol/uploads/games/Lecture2_MatrixGames.pdf).
