# A restriction at stopping times for positive kernels

[Interaction identities](INTERACTION.md) · [Time reversal of the response](RECIPROCITY.md)

## 1. Scope and conclusion

Use the law and the notation of [Section 1 of the interaction calculation](INTERACTION.md#1-a-kernel-common-to-a-range-of-centers-and-lags). Write $`J=[a_0,a_1]`$ with $`a_1>a_0`$. Suppose there is a common $`T`$ satisfying (1) there and impose **one extra hypothesis**. On vectors of mass zero let $`T`$ be positive semidefinite. Both here and in the interaction calculation we can use stationary trials, including holds.

Run the stationary walk over $`[0,L]`$ where $`L=a_1-a_0`$, and write $`a(t)=a_1-t`$ for the remaining lag to the final observation $`V=X_{a_1}`$. Index the trials in the segment by $`i`$, at times $`t_i`$, and orient each such edge from the **new** state $`x_i`$ toward the **old** state $`y_i`$. Form the fixed binary event for that edge at lag $`a(t_i)`$,
```math
  B_i(v)=\mathbf1_{\{P_{a(t_i)}(y_i,v)\ge P_{a(t_i)}(x_i,v)\}}.
```
For $`t_i\le t\le L`$ let $`H_i(t)=P_{a(t)}B_i(X_t)`$, the conditional probability given the path so far. At birth this probability is close to $`p=1/(q+1)`$. Let $`u=1-2p`$, $`\delta=q-1/q`$ and $`c=\delta u`$.

**Theorem.** For every $`0<\epsilon<u/2`$,
```math
 \frac1n\mathbb E\sum_{t_i\le L}
   \mathbf1\{\text{some }t\in[t_i,L]\text{ has }
                 p+\epsilon\le H_i(t)\le 1-p-\epsilon\}\ \to0.       \qquad\text{(1)}
```
This bound allows a different search of the entire later path for each earlier edge. No assumption on degree or on the time needed for the decision is made.

Here is a geometric consequence. Embed the states by vectors $`w_v`$ so that for every zero-mass $`d`$ the function $`(Td)(v)`$ differs by a constant from $`\langle w_v,\sum_j d_j w_j\rangle`$. One can center $`T`$ against any reference probability and take a Gram representation. Let
```math
 m_t=\mathbb E[w_V\mid\mathcal F_t],\qquad
 A_t=\mathrm{Cov}(w_V\mid\mathcal F_t),\qquad
 z_i=m_{t_i}-m_{t_i-}.
```
Here $`\mathcal F_t`$ observes the process through $`t`$, including the trials. For a typical edge $`\|z_i\|^2`$ approaches $`c`$. At the first subsequent crossing by $`H_i`$ above the midpoint $`1/2`$, the jump must have vector **close to $`-z_i`$**. More precisely, excluding $`o(n)`$ edges in expectation for each fixed error tolerance, crossings from the lower side occur by jumps $`j`$ with $`\|z_i+z_j\|`$ below that tolerance. For edges born at least any fixed positive duration before $`L`$, the mean probability of such a crossing is bounded below by $`p-o(1)`$, in the sense of expected counts divided by expected births. Thus (1) has consequences even when a bounded number of further trials typically gives no information.

## 2. A positive matrix process

Use $`\mathbb E_\circ`$ to denote integration over $`t\in[0,L]`$, the stationary state just before time $`t`$ and one trial from there. Write $`A`$ and $`A'`$ for the conditional covariance at the old and new state at that time, $`z`$ for the jump of the conditional mean, and $`D=A'-A`$. Reversibility exchanges the states, negating $`D,z`$. Integrating against $`n\mathbb E_\circ`$ computes expectations of trial sums. Contributions from the extra conditioning on the past below use the same compensator with the trial conditional on the current state.

The covariance matrices have the nonzero eigenvalues of the centered interaction operator. The formulas in [the interaction calculation](INTERACTION.md) give
```math
 \begin{gathered}
 \sup_{t\le L}\mathbb E\mathrm{Tr} A_t^2=o(n),\qquad
 \mathbb E_\circ(\|z\|^2-c)^2=o(1),
 \\ \mathbb E_\circ|z^*Az-c|+\mathbb E_\circ|z^*A'z-c|=o(1),\qquad
 \mathbb E_\circ\|D\|_{\rm HS}^2=O(1).                              \qquad\text{(2)}
 \end{gathered}
```
The last estimate uses positivity in an essential way. The signed trace in equation (6) there is now exactly $`\mathrm{Tr} D^2`$. The matrix process $`A_t`$ has drift
```math
                     -n\mathbb E[zz^*\mid X_{t-}]\,dt,              \qquad\text{(3)}
```
since the conditional second moment is a martingale and the outer product of the conditional mean has the opposite drift.

We first show that the direction of a jump has its spectral weight near one, in the following form for every fixed $`\eta>0`$,
```math
         \mathbb E_\circ z^*(I+A)\mathbf1_{\{|A-I|>\eta\}}z=o(1),   \qquad\text{(4)}
```
and likewise with $`A'`$. Here and below scalar functions of symmetric matrices use the spectral calculus.

To avoid any assumption on the second moment of a likelihood ratio, mix the old and new observation laws in proportions $`1-\theta,\theta`$. The covariance in the embedding is
```math
        A_\theta=A+\theta D+\theta(1-\theta)zz^* .
```
At fixed $`0<\theta<1`$ let $`g`$ be the difference of the laws divided by this mixture. In the notation of [the mixture identity](INTERACTION.md#3-an-eigenvalue-along-a-mixture-of-the-two-laws), let $`U`$ take a function to its covariance with $`w_V`$ under that mixture. Then $`Ug=z`$, $`U^*U`$ is its centered operator and $`UU^*=A_\theta`$. By (5) there, $`g`$ has vanishing mean squared residual for eigenvalue $`1+c\theta(1-\theta)`$ of $`U^*U`$. It has bounded norm for fixed $`\theta`$. In particular
```math
  z^*(I+A_\theta)^{-1}z
            =\frac{\|z\|^2}{2+c\theta(1-\theta)}+o_{L^1}(1).
```
For instance use $`(I+UU^*)^{-1}U=U(I+U^*U)^{-1}`$ and bound the spectral multiplier $`\sqrt v/(1+v)`$. By the resolvent identity the cost of replacing $`A_\theta`$ on the left by $`A`$ is at most $`\theta\|z\|^2(\|D\|_{\rm HS}+\|z\|^2)`$ in absolute value. Use (2) and let $`\theta`$ go to zero. Together with the first moments in (2) this proves
```math
       \mathbb E_\circ z^*\frac{(A-I)^2}{I+A}z=o(1)
```
by polynomial division. This implies (4).

## 3. Controlling excursions of large eigenvalues

Put $`U(A)=(A-I)_+`$. Apply (3) and the jump correction formula to $`\mathrm{Tr} U(A)^2`$. This continuously differentiable function has gradient $`2U(A)`$. The endpoint expectations are $`o(n)`$ by (2), and the contribution of (3) is $`o(n)`$ by (4). Thus the integrated expected jump remainder divided by $`n`$ tends to zero. By reversing the trial,
```math
              \mathbb E_\circ\mathrm{Tr} D(U(A')-U(A))=o(1).
```
Between eigenbases of $`A',A`$ the coefficient of the squared matrix entry of $`D`$ is the divided difference of $`(v-1)_+`$. It is nonnegative, and at least $`\eta/(1+\eta)`$ if one eigenvalue exceeds $`1+\eta`$, since both are nonnegative. Equal eigenvalues give a zero matrix entry of $`D`$ in these bases. With $`P_A=\mathbf1_{\{A>1+\eta\}}`$,
```math
              \mathbb E_\circ(\|D P_A\|_{\rm HS}^2+
                                \|P_{A'}D\|_{\rm HS}^2)=o(1).        \qquad\text{(5)}
```

Choose a smooth real $`f`$ on the nonnegative axis with
```math
    (v-1-3\eta)_+\le f(v)\le (v-1-2\eta)_+ ,
```
zero up to $`1+2\eta`$ and linear of slope one beyond $`1+3\eta`$. One can average the positive parts over a smooth threshold density. Extend to the real line as an affine function plus a smooth compactly supported function. Write $`B_t=f(A_t)`$.

**Drift bound.** The expected integral of the trace norm of the drift of $`B_t`$ is $`o(n)`$. To verify this, write $`df(A)[D]`$ for the matrix derivative. We use the dimension-independent bounds
```math
\begin{aligned}
 \|df(A)[zz^*]\|_1
       &\le C_f\|P_Az\|\,\|z\|,
 \\ \| f(A')-f(A)-df(A)[D]\|_1
       &\le C_f\|D\|_{\rm HS}
                     (\|DP_A\|_{\rm HS}+\|P_{A'}D\|_{\rm HS}).
\end{aligned}                                                       \qquad\text{(6)}
```
Here $`\|\cdot\|_1`$ on matrices denotes trace norm. Integrate the first with (3),(4), the second with (2),(5) by Cauchy–Schwarz. This proves the bound.

For details on (6), in the eigenbasis of $`A`$ the derivative has entries multiplied by $`f^{[1]}(\lambda_j,\lambda_k)`$, the first divided difference. The remainder is the sum over spectral projections
```math
 \sum_{i,j,k} f^{[2]}(\lambda'_i,\lambda_j,\lambda_k)
                       E'_i D E_j D E_k .
```
The latter identity follows by subtracting the first differences in the spectral expansion of $`f(A')-f(A)`$ and using $`E'_i D E_j=(\lambda'_i-\lambda_j)E'_i E_j`$, with continuous divided differences. The derivative formula itself follows first for polynomials and then by smooth approximation, or by differentiating exponentials. Each multiplier is zero if all arguments are at most $`1+\eta`$ on the nonnegative axis. Split according to the first index above that threshold. On each resulting product of spectral sets the multiplier is an integral of products of unit-modulus functions of the single arguments, of bounded total absolute weight depending only on $`f`$. Indeed for the compactly supported part use Fourier inversion and integrate the first or second derivative of an exponential on the segment or the two-simplex of convex combinations of its arguments. The absolute weights are bounded using the first two absolute moments of the Fourier transform. The affine part is immediate. This bounds each derivative term by a product of two vector norms and each remainder term by a product of two Hilbert–Schmidt norms, with at least one of the displayed high projections. This proves (6).

## 4. Testing all older directions at their own stopping times

For each trial $`i`$ choose a stopping time $`\tau_i`$ between $`t_i`$ and $`L`$. An absent trial contributes nothing. We show
```math
                      \mathbb E\sum_i z_i^* B_{\tau_i} z_i=o(n).     \qquad\text{(7)}
```
Only the bounded conditional covariance $`A`$ at each finite $`n`$ and the estimates above are needed. A time integral of a small error per step cannot simply be used separately for every earlier trial.

Keep $`v_i=z_i`$ if $`\|z_i\|^2\le 2c`$, and zero otherwise. By (2) and the positive supermartingale property (3), the cost of the discarded trials in (7) is $`o(n)`$ since $`0\le B\le A`$. Put $`Q_t=\sum_{t_i\le t} v_i v_i^*`$. Then
```math
 \mathbb E\mathrm{Tr} Q_L^2
 \le \mathbb E\sum_i\big[\|v_i\|^4+2 v_i^* A_{t_i} v_i\big]=O(n),   \qquad\text{(8)}
```
because the conditional expectation of all future outer products of actual jumps is at most the current covariance. This follows by (3), or the martingale variance identity for $`m`$.

Use a small fixed $`\alpha>0`$ and define
```math
     R_t=(I+\alpha Q_t)^{-1},\qquad w_i'=R_{t_i-}v_i,\qquad
     J_t=Q_t(I+\alpha Q_t)^{-1}.
```
The inverse formula for a rank-one update gives
```math
 J_{t_i}-J_{t_i-}=\frac{w_i'(w_i')^*}{1+\alpha v_i^*R_{t_i-}v_i}.
```
Consequently on every path $`\sum_i w_i'(w_i')^*\le(1+2c\alpha)I/\alpha`$. Apply the drift bound to the adapted sum of the outer products of these vectors, included just after their births until their respective stops. The martingale integral has expectation zero. Explicitly, the integrand is the predictable sum with indicators $`t_i<t\le\tau_i`$. Thus
```math
 \mathbb E\sum_i (w_i')^* B_{\tau_i}w_i'
          \le \mathbb E\sum_i (w_i')^* B_{t_i}w_i'+o_\alpha(n).       \qquad\text{(9)}
```
Here $`o_\alpha(n)/n\to0`$ for fixed $`\alpha`$.

We next check that the replacement costs little **in the covariance at birth**. First
```math
 \mathbb E\sum_i \|w_i'-v_i\|^2
       \le\alpha\mathbb E\sum_i v_i^* Q_{t_i-} v_i=O(\alpha n)
```
by (8). For the weighted cost, integration by parts with (3) gives
```math
\begin{aligned}
 \mathbb E\sum_i (w_i')^* A_{t_i}w_i'
 &\le (1+2c\alpha)\mathbb E\sum_i
               \mathrm{Tr} A_{t_i}(J_{t_i}-J_{t_i-})
 \\ &=(1+2c\alpha)\mathbb E\left[
        \mathrm{Tr} A_L J_L+\sum_i z_i^* J_{t_i-} z_i\right]
 \\ &\le (1+2c\alpha)\mathbb E\sum_i v_i^* A_{t_i} v_i .
\end{aligned}                                                       \qquad\text{(10)}
```
In the last line replace $`J`$ by $`Q`$ and use the same integration by parts backwards. The distinction between pre- and post-jump values here is important.

By the estimate preceding (4),
```math
   \mathbb E\sum_i (w_i')^*(A_{t_i}-I)v_i=o(n)
```
using Cauchy–Schwarz with weight $`I+A_{t_i}`$ on $`w_i'`$ and (10). The same holds with $`v_i`$ on the left. Thus the cross term in expanding the weighted cost differs from $`\mathbb E\sum_i v_i^* A_{t_i} v_i`$ by at most $`O(\sqrt\alpha\,n)+o(n)`$. We obtain
```math
 \mathbb E\sum_i (w_i'-v_i)^* A_{t_i}(w_i'-v_i)
                       \le O(\sqrt\alpha\,n)+o(n).                  \qquad\text{(11)}
```
The same bound applies at the stopping times by (3), and dominates the corresponding $`B`$ cost at either time. Equations (9),(11), the elementary quadratic bound for a sum of two vectors and (4) now give (7) by sending $`\alpha`$ to zero. All stochastic integrations can be made for the separate finite machines. The number of trials has all moments and all state functions are bounded for each one.

## 5. Crossing the interval

For each trial put $`G_i(v)=-\langle z_i,w_v\rangle`$ plus a constant chosen to give $`(T d_i)(v)`$, where $`d_i`$ is the post-to-pre difference of observation laws (pre minus post). The sign of $`z_i`$ in this formula comes from the chosen orientation. By (1) of [the interaction result](INTERACTION.md),
```math
 \mathbb E\sum_i |G_i(V)-\delta(B_i(V)-1/2)|^2=o(n).                \qquad\text{(12)}
```
At any of the stops, $`z_i^* A_{\tau_i} z_i`$ is the conditional variance of $`G_i(V)`$. Thus
```math
 \mathbb E\sum_i | z_i^* A_{\tau_i} z_i
                    -\delta^2 H_i(\tau_i)(1-H_i(\tau_i)) |=o(n).
```
Use conditional Cauchy–Schwarz, (12) and boundedness of the comparison variable. Since $`A\le (1+3\eta)I+f(A)`$, (2) and (7) imply
```math
 \limsup_n\frac1n\mathbb E\sum_i
       [\delta^2 H_i(\tau_i)(1-H_i(\tau_i))-c]_+\le 3\eta Lc .
```
Send $`\eta`$ to zero. Choose first entrance to the open interval $`(p+\epsilon/2,1-p-\epsilon/2)`$, using $`L`$ in case of no entrance. Right continuity gives the bound for a visit to the indicated closed interval in (1).

For the jump assertion, applying the martingale variance identity to (12) from each birth gives
```math
     \mathbb E\sum_{i\lt j}
          |\delta(H_i(t_j)-H_i(t_j-))+\langle z_i,z_j\rangle|^2=o(n).
                                                                         \qquad\text{(13)}
```
For any fixed tolerance write $`j\in E`$ when $`\|z_j\|^2`$ differs from $`c`$ by more than that tolerance. We also have
```math
              \mathbb E\sum_{i\lt j,\ j\in E}|\langle z_i,z_j\rangle|^2=o(n).
```
Indeed for $`w_i'`$ in place of $`z_i`$ this is at most $`(1+2c\alpha)/\alpha`$ times $`\mathbb E\sum_{j\in E}\|z_j\|^2=o(n)`$ for fixed $`\alpha`$. For the difference, sum over all subsequent jumps, use the conditional bound by $`A_{t_i}`$, then (11) and the discard estimate for $`z_i-v_i`$ in that same covariance. Send $`\alpha`$ to zero. This avoids treating the conditional-mean martingale as a martingale also under time reversal.

Except for $`o(n)`$ births in expectation the initial $`H_i`$ is close to $`p`$. Outside the exceptions in (1) a crossing has to be a jump of size at least $`u-2\epsilon`$. By (13) and the last estimate, except for $`o(n)`$ births, the crossing jump has squared norm close to $`c`$ and its inner product with the birth jump is at most $`-c+2\delta\epsilon`$ up to arbitrarily small fixed error. The birth jump also has squared norm close to $`c`$. This gives the stated reversal by taking the tolerances and $`\epsilon`$ sufficiently small.

Finally, $`H_i(L)`$ is close in mean square to $`B_i(V)`$ on average per birth at $`t_i\le L-d`$ for each fixed $`d>0`$. Indeed use the sign at $`X_L`$ for the reverse edge with lag $`L-t_i`$ as predictor, which works by [interior persistence](RECIPROCITY.md#1-a-binary-decision-that-survives-further-observation-noise). The expected number of these births with $`B_i(V)=1`$ is $`pn(L-d)+o(n)`$ for $`0<d<L`$. This proves the lower bound on crossings. $`\square`$

The resolvent used in Section 4 limits the total weight assigned to previously visited directions without imposing a bound on the number of visits. The proof depends on positivity in (2), (3) and the spectral drift estimate. The general interaction identities on their own do not establish this positivity.
