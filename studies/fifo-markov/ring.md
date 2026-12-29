# Why the number of pages modulo three changes the miss rate

A FIFO cache holds all but one of the pages on a ring. The requests usually
move a few places clockwise. Occasionally they jump a third of the way
around, rounded down. Two distributions of short steps can agree through
their fifth moment and still exchange places in the ranking of miss rates
when the ring grows by one page.

## From a queue to a hitting time

Use pages modulo $n$. Start with the missing page followed by the queue
(oldest first) in clockwise order. Hits leave this list alone. A miss rotates
it by one position. Immediately after each miss the next missing page is
one step ahead. With independent, identically distributed increments, the
intervals between misses are independent copies of the time to hit page 1
from 0. Write $H$ for its mean. The long-run miss rate is $M=1/H$ by the
law of large numbers. A positive probability of step 1 gives a geometric
tail in blocks of $n$ steps. The order matters. With step 1 alone, reversing
the queue's cyclic order changes the interval from 1 to $n-1$.

For step generating polynomial $P(z)$ put $A(z)=(1-P(z))/(1-z)$.
For this cyclic group, [Zhang’s Theorem 3.6](https://arxiv.org/pdf/2302.01963#page=6)
gives the mean time from $x$ to 1

$$
h(x)=\sum_{z^n=1, z\ne1}\frac{1-z^{x-1}}{1-P(z)}.
$$

Indeed $h(1)=0$ and $h(x)-E h(x+J)=1$ elsewhere for a step $J$, by
summing roots of unity. These equations have a unique solution by the
geometric tail. At zero the summand is $-z^{-1}/A(z)$. The only root
of $P(z)=1$ in the closed unit disk is 1, by the triangle inequality
and the positive mass at step 1. Thus the reciprocal of $A$ has an
absolutely convergent Taylor series there. Restoring the missing root in
the sum picks out exactly the coefficients with index 1 modulo $n$.

$$
H=\frac1{A(1)}-n\sum_{\ell\ge 0}[z^{1+\ell n}]A(z)^{-1}. \qquad\text{(1)}
$$

For steps 1 and 2 with probability $p$ of 2, $A=1+pz$. Hence for $0< p<1$

$$
H=\frac1{1+p}+\frac{np}{1-(-p)^n}.
$$

This is [Tanaka's Theorem 2.2](https://arxiv.org/pdf/2310.16571v3#page=3)
with $N=n$, $\ell=1$ and his probability of step 1 equal to $1-p$.
For $p=c/n$ with fixed positive $c$, the miss rate tends to $1/(1+c)$.
Dropping the exponentially small term gives $(1+p)/(1+c+cp)$, so the
coefficient of $n^{-m}$ for $m\ge1$ is $(-1)^{m-1}c^{2m-1}/(1+c)^{m+1}$.
More generally, for a fixed finite step law the terms with $\ell\ge 1$
decay exponentially by analyticity beyond the unit circle. Only the
mean step and the probability of a step longer than 1 enter the remaining
expression $H=1/EJ+n\Pr(J>1)+O(n\rho^n)$ for some $\rho<1$.

## A long step

Fix finitely many short-step weights $w_s$ for $s\ge2$. Put
$b_i=\sum_s w_s(s-1)^i$, $p=b_0$ with $0< p<1$, and $\mu=1+b_1$.
Give step $S=\lfloor n/3\rfloor$ probability $\beta/S$ with
$0<\beta<\mu$, and put the remaining probability on 1. Take $n$ large
enough that the long step exceeds the short ones and all probabilities
are valid. Compare two laws X and Y with identical $b_0,b_1,b_2$.
Use $\Delta$ for X minus Y and put $d=\Delta w_2$, $e=\Delta w_3$.

For $n=3S+r$ the three limits $L_r=\lim_{S\to\infty} n^4\Delta M$ exist and satisfy

$$
L_1-L_0=\frac{27\beta^3}{p^2}4d,\qquad
L_2-L_0=\frac{27\beta^3}{p^2}\big((16-20p)d+4e\big). \qquad\text{(2)}
$$

The common term $L_0$ is proportional to $\Delta b_3$ at fixed $p,\mu,\beta$.
Thus a split occurs exactly when the probabilities of step 2 or 3 differ.
The effect concerns the fourth-order difference, not the leading miss rate.

## Proof of the split

Write $B=1+\sum_s w_s(z+\cdots+z^{s-1})$, $D=z+\cdots+z^{S-1}$.
Then $A=B+\beta D/S$. The two values of $A(1)$ agree, as do the
coefficients of degree 1 of the reciprocals. Define

$$
G_j(z)=\frac{\Delta(B^{-j-1})}{(1-z)^2},\qquad
g_j=G_j(1)=-\frac{(j+1)\Delta b_3}{6\mu^{j+2}}.
$$

These functions are analytic beyond the unit disk. Indeed $B(1)=\mu$,
$B'(1)=(b_2+b_1)/2$ and $B''(1)=(b_3-b_1)/3$.
Expand the reciprocal in powers of $\beta D/S$. For
$C=\sum_{\ell\ge 1}[z^{1+\ell n}]\Delta(A^{-1})$ the term of order $j$
uses

$$
(-\beta/S)^j D^j(1-z)^2 G_j.
$$

For $j\le2$ even the largest shift is at most $2S$, so exponential
decay of the remaining coefficients makes these terms negligible in $S^3 C$.
At $j=3$ use $D^3(1-z)^2=(z-z^S)^3/(1-z)$.
Only $\ell=1$ contributes in the limit. The first three binomial terms
sample partial sums tending to $g_3$ with weights $1,-3,3$.
The last shift is exactly $3S$, leaving only $r+1$ degrees available.
The contribution to $S^3 C$ is therefore

$$
-\beta^3 g_3+\beta^3 [z^{r+1}] G_3/(1-z).
$$

The three values of the coefficient for $r=0,1,2$ are $0,4d,(16-20p)d+4e$.
This follows by expanding $B^{-4}$ with initial coefficients of $B$
equal to $1,p,p-w_2,p-w_2-w_3$.

For $j\ge4$ write $D^j(1-z)^2=(z-z^S)^2D^{j-2}$.
Let $f_m$ be the density of the sum of $m$ independent uniform variables
on $[0,1]$. For $m\ge2$ and $a/S\to x$,
$[z^a]D^m/S^{m-1}\to f_m(x)$.
For $m=2$ this is the triangular count of pairs. Each further convolution
is a Riemann sum, with uniform convergence by continuity on compact
support. Thus bounded shifts disappear, including the remainder $r$.
Convolving with the absolutely summable coefficients of $G_j$ multiplies
the limit by $g_j$. The resulting formula is

$$
L_0=\frac{27}{p^2}\left(-\beta^3 g_3+
\sum_{j\ge4}(-\beta)^j g_j
\sum_{\ell\ge 1}\sum_{k=0}^2(-1)^k {2\choose k} f_{j-2}(3\ell-k)\right). \qquad\text{(3)}
$$

To justify the infinite sum, use the sum of absolute Taylor coefficients
as a norm. For either short law, $1/B=1/\mu+(1-z)R$ with finite norm
for $R$. Thus $D/(SB)$ has norm at most $1/\mu+O(1/S)$, since
$(1-z)D=z-z^S$. Choose $a>1/\mu$ with $\beta a<1$.
For large $S$ the geometric expansion converges in this norm.
To bound the sampled terms, factor the difference of inverse powers:

$$
G_j=\frac{B_Y-B_X}{(1-z)^2}
\sum_{i=0}^j B_X^{-i-1} B_Y^{-(j-i)-1}.
$$

In each summand pair $j-3$ factors $D/S$ with inverse factors, leaving
four inverse factors of bounded norm. The remaining polynomial after
scaling by $S^3$ is $(z-z^S)^2D$. Its absolute coefficients summed in
any one residue class modulo $n$ are at most four, since each translated
copy of $D$ has length less than $n$. Convolution increases this bound
by at most the norm of the other factor. Hence the bound is a constant
times $(j+1)\beta^j a^{j-3}$, which is summable.

Finally $H/n\to p$ for either law. In (1) the degree-one term gives
$p+\beta/S$ after division by $n$, and all higher sampled coefficients
vanish in sum. For each fixed positive $j$, one factor $D/S$ bounds
the sampled absolute sum by $O(1/S)$ and the rest have bounded norm.
The geometric bound allows summation, and the fixed $j=0$ tail decays
exponentially. Since $\Delta M=nC/(H_X H_Y)$ and $n/S\to3$, this proves
(2) and (3).

The same argument explains the absence of a split for
$S=\lfloor n/4\rfloor$ or $\lfloor 2n/5\rfloor$. The shifts up to
$2S$ still fall short of $n$. The shift $3S$ stays a distance of order
$n$ from every positive multiple of $n$, so its partial sum tends to
either zero or the full sum. The continuous densities in the higher
terms again erase bounded rounding errors.

## A counterexample with matching moments

For $i=0,\ldots,6$ assign step $i+2$ weight $\binom6i/400$ in X for
even $i$ and in Y for odd $i$, with zero on the other parity.
Use $\beta=9/10$. The [sixth finite difference](https://dlmf.nist.gov/26.8.E6) of every polynomial of
degree at most five vanishes, so the two laws agree through moment five.
Here $p=32/400$, $d=1/400$, $e=-6/400$. Equations (2) and (3) give
$L_0=0$, $L_1=30.7546875$, $L_2=-73.81125$ exactly. For every sufficiently
large $S$, X therefore misses more often at $3S+1$ and less often at
$3S+2$, even though the step probabilities have not changed.

A finite example uses the smallest long step above 8, namely $S=9$.
The jump probability is $1/10$ on both rings. On 28 pages X misses
more often, and on 29 pages Y does. The function `exact_rate` in
[ring.py](ring.py) solves the equations for $h$ by rational elimination
and compares the two reciprocals without rounding.

## Why a fit on six step sizes works

If the only short steps above 1 are 2 through 7, the six numbers
$b_0,\ldots,b_5$ determine the six weights. The coefficient matrix is
Vandermonde on the distinct points 1 through 6. Its inverse expresses
$d,e$ as linear combinations of the moment differences. With the first
three moments (orders 0 through 2) fixed, each $L_r$ is therefore
exactly linear in the differences of orders 3 through 5. The coefficients
can depend on $p,\mu,\beta$ and the support.

Allowing step 8 breaks that rule even at the parameter values of the
second example below. Divide the two parity weights above by ten and
add common weights $(633,38,57)/4000$ on steps $(2,4,6)$ to both laws.
Both now have $(b_0,b_1,b_2)=(19,29,74)/100$. Their moments still agree
through order five, yet $d=1/4000$ and $e=-6/4000$. Equation (2) gives
$L_1>0>L_2$.

More generally, for any prescribed moment order $m\ge3$, use the two
parities of row $m+1$ of Pascal's triangle with a common positive scale
small enough that $p<1$. The same finite difference argument gives
agreement through order $m$, but $d$ is the positive scale and
$e=-(m+1)d$. Thus no fixed number of moments determines even the sign
of the difference across all finite supports. Exchanging X and Y
preserves all the specified moments and reverses the sign for remainder 1.

## How the frequency of long jumps affects the prediction

On steps 2 through 7 the same three predictors work throughout
$0<\beta<\mu$. Their coefficients are analytic functions of $\beta$.
Indeed, the inverse Vandermonde matrix depends only on the step sizes.
Equation (2) contributes a cubic in $\beta$. In (3) the integer density
sum has absolute value at most two, as shown below. After factoring
out $\Delta b_3$, the remaining power series is bounded term by term
by a constant times $(j+1)(|\beta|/\mu)^j$. It converges on the open
disk $|\beta|<\mu$.

Changing the shared value of $b_2$ while holding $p$ and $\mu$ fixed
can change which pairs of laws are feasible. It leaves every coefficient
unchanged because neither the inverse matrix nor (2) or (3) uses that
shared value. Equality of $b_2$ within each pair is what cancels the
lower-order term.

For example, take weights $(63,2,2,2,7,0)/400$ and $(64,0,2,4,6,0)/400$
on steps 2 through 7. Equations (2) and (3) give the following limits
in remainder order, rounded to six decimal places.

- At $\beta=1/2$ the limits are 0.253827, −0.681076 and −0.727821.
- At $\beta=7/10$ they are 0.438046, −2.127328 and −2.255597.
- At $\beta=9/10$ they are 0.475628, −4.976727 and −5.249344.

## Evaluating the limits

The first pair has opposite signs for remainders 0 and 1. The second
uses the same first three moments as the modified parity example. Each list gives the
weights of steps 2 through 7 in units of $1/400$, with $\beta=9/10$.

- For X = (47,24,2,0,3,0) and Y = (56,0,20,0,0,0) the limits in
  remainder order are 2.853768, −46.217423 and −15.956856.
- For X = (59,9,1,3,0,4) and Y = (64,0,2,4,6,0) they are
  3.567210, −23.694563 and −30.510006.

For reproducibility, integrating the uniform density repeatedly gives
$`f_m(x)=\sum_{k=0}^m(-1)^k\binom mk(x-k)_+^{m-1}/(m-1)!`$.
Substitution gives the recurrence
$`(m-1)f_m(i)=i f_{m-1}(i)+(m-i)f_{m-1}(i-1)`$ for $m>2$.
Starting at $f_2(1)=1$, the integer samples are nonnegative and sum
to one by induction. The inner sum in (3) weights each positive integer
once by 1 or −2. Thus the absolute tail after term $N$ is bounded by

$$
\frac{54|\Delta b_3|}{6p^2\mu^2}
\sum_{j>N}(j+1)(\beta/\mu)^j.
$$

[The calculation](ring.py) uses rational arithmetic through term 160,
bounds the tail and checks the rounding. It also solves the finite
hitting-time equations directly. For each pair and remainder it fits a line in $1/n$ through $n=720+r$
and $1440+r$. The intercept illustrates convergence.
The limiting values follow from the series.
