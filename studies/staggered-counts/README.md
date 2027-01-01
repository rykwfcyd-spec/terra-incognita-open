# Two offset counters leave at most two possible periods

<!-- summary:start -->
**In short.** Two counters record the same events in overlapping time windows. Even with unknown detection probabilities, the joint counts determine the total event rate over a cycle and leave at most two possible periods for the sequence of overlap counts. One well-placed extra window resolves the ambiguity.

`self-checked` · `proof` · `partly known` · [Networks and what observers can see](../../README.md#networks-and-what-observers-can-see) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Can a steady source mimic a periodic one?

Yes. Offset two unit clocks by half a unit and alternate their windows in order of start. Let $x_j$ be the expected true count in the overlap of windows $j$ and $j+1$, and $p_j$ the detection probability in window $j$. Repeat these four entries.

* A varying source has $x=(25,15,9,15)/16$ and constant $p=1/2$.
* A steady source has $x=(1,1,1,1)$ and $p=(5,5,3,3)/8$.

Both have means $(5,5,3,3)/4$ and adjacent covariances $(25,15,9,15)/64$. These determine the full count law under the following assumptions.

## All compatible sources

Allow any fixed offset strictly between zero and one. Disjoint overlaps have independent Poisson counts of positive means. Each event is detected independently across events and counters with $0<p_j\le1$, constant within a window. There are no false positives. The parameters repeat every $2n$ windows for a known positive integer $n$. Keep actual times distinct, including across the repeat boundary.

Write $v_j=x_{j-1}+x_j$. The observed means and adjacent covariances are $m_j=p_jv_j$ and $c_j=p_jp_{j+1}x_j$. For finitely supported $t$, the log of the joint probability generating function at $1+t$ is

$$
\sum_j m_j t_j+\sum_j c_j t_j t_{j+1}.
$$

Indeed each overlap contributes $x_j[(1+p_jt_j)(1+p_{j+1}t_{j+1})-1]$. With aligned windows the mean product divided by the covariance recovers the common input mean, as in [Gadrich and Katriel](https://arxiv.org/abs/1707.00114). With the offset, put $k_j=c_j/(m_jm_{j+1})$. All explanations correspond exactly to

$$
k_{j-1}v_{j-1}+k_jv_{j+1}=1,\quad v_j\ge m_j,\quad
x_j=k_jv_jv_{j+1},\quad p_j=m_j/v_j.
$$

Substitution recovers both the overlap sums and every coefficient above. The cyclic linear system has symmetric matrix $D$, adding both terms even if they address the same index. A difference $w$ between solutions satisfies $Dw=0$, so $w^\top Dv=0$. Thus $\sum_j x_j=\sum_j v_j/2$ over a repeat is determined.

## Which periods remain?

The homogeneous recurrence $w_{j+2}=-k_jw_j/k_{j+1}$ closes on either parity exactly when $n$ is even and the products of $k$ over even and odd indices coincide. Otherwise the only homogeneous solution is zero. When both conditions hold there is one parameter per parity. Intersect each with $v_j\ge m_j$ to obtain two closed bounded intervals since the signs alternate. Perfect detection can collapse either interval.

Let $d$ be the least period of $k$. Every period of $x$ is a period of $v$ and $k$. Average a solution over shifts by $d$ to get a $d$-periodic solution $v^{\ast}$ of the equations. Test feasibility separately since $m$ may have longer period. With zero kernel the unique solution already repeats after $d$.

Otherwise consider shifting a nonzero deviation from $v^{\ast}$ by $d$. For even $d$ this acts on each parity line by a real scalar of finite order, of sign $(-1)^{d/2}$ by the recurrence. For odd $d$ the square acts by $(-1)^d=-1$ on both lines. Thus each nonzero deviation first returns after $\mathrm{lcm}(d,4)$ positions among multiples of $d$. Reconstructing $x$ preserves that return time. Include $d$ if $v^{\ast}$ is feasible and the second candidate if any other feasible point exists, merging equal candidates.

This period counts overlaps. For a constant rate $\lambda$, $k_j$ equals the alternating overlap length divided by $\lambda$. The product condition then requires equal lengths. At any other offset a constant rate, if compatible, is the only explanation.

## Where to put one more window

Add one independent thinning count $R$ per repeat, with disjoint repeats and possibly independent additive background of finite third moment. On each actual overlap $e$ between windows $A_i,B_j$ let $\rho_e$ be its mean capture fraction, zero off the extra window. Allow the intensity on each overlap to scale freely while preserving its internal shape. Write $C_e$ for the original covariance and $T_e$ for the joint third cumulant with $R$. Expanding the event generating function with the third factor gives $T_e=\rho_e C_e$ for the signal. Independent background cancels in mixed cumulants.

With $u_i=1/p_{A_i}$ and $w_j=1/p_{B_j}$ the extra equations are

$$
\sum_{e\subset B_j}T_e u_i=\mathrm{Cov}(B_j,R),\qquad
\sum_{e\subset A_i}T_e w_j=\mathrm{Cov}(A_i,R).
$$

Without the third count the first equation uses $C_e$ instead of $T_e$ and the mean of $B_j$ on the right. A nonzero free change of $u$ has two nonzero cancelling contributions in each such sum. They still cancel exactly when the two fractions agree. Hence one unequal pair inside a B window fixes all A efficiencies, and conversely with A and B exchanged.

There is no extra constraint from the signal mean $\sum_e T_e u_i w_j$. Change one vector at a time and the opposite equations keep this sum constant. All mixed coefficients are now accounted for, and the same background can be added. A window confined to one overlap with positive signal fixes both vectors. The example shows why one additional count per repeat can be necessary.

## Saturation, dependence and a third clock

At every finite saturation level a finite menu of thinning probabilities can [hide a periodic change of mean](binary-counts.md). With independent retention, settings varying separately over open intervals recover finite count generating functions from joint empty probabilities. Compare [repeated views of one sample](same-events.md), [empty windows](empty-windows.md) and [dependent streams](dependent-stream.md).

For two extreme timing offsets the [calibration test](edge-calibration.md) checks which ambiguities survive a finite list of weighted totals. A [label attached to the same event](same-hit-labels.md) supplies different information. Under the density and efficiency bounds, a sinusoidal label with a required nonzero shift gives a [square-root modulus](label-stability.md) in total variation. [Finite samples](label-samples.md) require a separate separation condition.
