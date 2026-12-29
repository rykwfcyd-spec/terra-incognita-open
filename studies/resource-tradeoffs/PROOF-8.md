# Appendices L–O

[Sections 1–8](PROOF.md) · [Sections 9–13](PROOF-2.md) · [Appendices A–D](PROOF-3.md) · [Appendices E–G](PROOF-4.md) · [Appendix H](PROOF-5.md) · [Appendix I](PROOF-6.md) · [Appendices J–K](PROOF-7.md) · **Appendices L–O**

## Appendix L. How many freely spaced readings constrain path error?

A fixed consecutive grid and a bound on the number of times in a joint law are different observation rules. Here we may choose the gaps freely. The number of times needed for exact equilibrium prediction can be smaller by one than the number needed for a path error linear in dissipation. The distinction is present already with four hidden states in the target.

For the target (1) define subspaces of its minimal symmetric representation by

```math
 \begin{gathered}
 A_1=\mathrm{span}\{E_i e\},\quad H_0=\mathrm{span}\{e\},\quad
 H_j=\mathrm{span}_{t\ge0} B(t) A_j,\qquad
 A_{j+1}=\sum_i E_i H_j\quad(j\ge1),\\  m_*=\min\{j:A_j=V\},\qquad
 p_*=2m_*-\mathbf1_{\{H_{m_*-1}=V\}} .
 \end{gathered} \qquad\text{(L1)}
```

The space $A_j$ uses at most $j$ readings including the current colour. In $H_j$ the first reading may instead be delayed. Thus $A_j\subset H_j\subset A_{j+1}$. Each inclusion is strict if its smaller space is still proper. Indeed $A_j$ is invariant under letters, $H_j$ under the semigroup, and equality would give both invariances on a space containing $e$. Hence $m_*\le1+\lceil(r-d)/2\rceil$. To generate $H_j$ one can use $I,Q,\ldots,Q^{r-1}$ on $A_j$, or take times $0,1,\ldots,n-1$ if $Q$ has $n$ distinct eigenvalues. This follows by spectral interpolation. Any open interval of positive times generates the same span by analyticity.

**Theorem P.** Compare finite continuous-time stationary candidates to the target, with no uniform rate or dimension assumption.

1. There is a finite list of schedules with at most $`p_*`$ times each such that errors at most $`\xi`$ in their joint laws and dissipation at most $`s`$ imply $`O_{k,U}(\xi+s)`$ TV error for *any* $`k`$ readings in $`[0,U]`$ at fixed $`k,U`$. Thus exact agreement at equilibrium determines the full law. With exact agreement at **all** schedules of at most $`p_*`$ times, the path error tends to zero as $s\downarrow0$.
2. Exact agreement at all schedules of at most $2m_*$ times gives path error $O_U(s)$. This conclusion uses arbitrarily close times. A finite-precision variant below keeps an additional right derivative.
3. Suppose the target admits a finite equilibrium realization with every off-diagonal rate strictly positive. Then $`p_*`$ is minimal in part 1, even for identification within equilibrium, and $`2m_*`$ is minimal in part 2. If $`p_*=2m_*-1`$, the worst path error under exact agreement at all $`p_*`$ times has order $`\sqrt{s}`$ for each $`U>0`$. The lower bound persists with exact agreement on every word on the unit grid. If $`p_*=2m_*`$ and one omits a reading, the path error can stay positive at equilibrium.
4. Over all targets of given $r\ge d\ge2$, the largest $2m_*$ is $2+2\lceil(r-d)/2\rceil$. The lower examples for this maximum can have all off-diagonal rates positive.

These counts concern how many times are joined in any one probability. They do not bound the total number of distinct times in all schedules or the sample size for estimating probabilities.

### L.1. Prediction at finitely many times

If $`p_*`$ is even, take a word basis of $`A_{m_*}`$ grouped by starting letter and containing the $c_i^0=E_i e$. If it is odd, take a basis of $`H_{m_*-1}`$ including the same indicators and allowing initial delays. Use each pair of basis words as a reversed past and a future with separation $`0,1,2`$ between their reference times. Reference times at which no reading is required cost nothing in this count. In the odd case include also the schedules with separation zero and a single letter at the common reference time. Include the reversals. Coincident readings require a single letter, or give the empty event if incompatible. Each schedule has at most $`p_*`$ readings.

Use the maps $J_\pm,J$ of Section 2.1 for these words and $K_\pm,S$ as in Appendix K. They all send $e$ to one, and the three compressions on the reversible companion, and the forward and reverse compressions, satisfy

$$
 J^*e^{aS}J=B(a)+O(\epsilon),\qquad
 J_\mp^*e^{aK_\pm}J_\pm=B(a)+O(\xi)
 \quad(a=0,1,2),\qquad \epsilon=\xi+s .
 \qquad\text{(L2)}
$$

This is the same gluing argument as (4), with the errors of (5) for the companion. The comparison of conditional path functions gives $J_\pm-J=O_2(\sqrt s)$. The time-factor proof of (5a)–(5b) uses only these compressions and conditional comparison. Thus $e^{tK_\pm}J_\pm-J_\pm B(t)$ has norm $O_2(\sqrt\epsilon)$ and its compression by $J_\mp^*$ is $O(\epsilon)$ on fixed bounded time intervals.

In the even case letter factors have zero residual. In the odd case the additional central reading gives $`J_\mp^*\mathcal E_i J_\pm=E_i+O(\xi)`$ and $`J^*\mathcal E_iJ=E_i+O(\epsilon)`$. Expanding the squared norm with $J^*J=I+O(\epsilon)$ gives $\mathcal E_iJ-J E_i=O_2(\sqrt\epsilon)$. Thus the two oriented maps have the same error bound, and their compression from the other side again has error $O(\epsilon)$. Telescope the entire product as at the end of Section 2.1, now treating projections in exactly the same way as time factors. This proves the finite-list assertion and the equilibrium conclusion.

With exact laws for all schedules of at most $`p_*`$ times, the two-time laws give $`v=v_0`$ by the right derivative at zero of the probability that the letters differ. Here $`p_*\ge2`$. The grid error needed for (K1) is $O(s)$ by the finite-list assertion. Consequently $\mathcal D_U=O_U(\sqrt s)$, proving convergence and the upper part of the odd-case comparison.

### L.2. A derivative criterion for linear path error

We retain $`2m_*`$ readings. Choose the even-case basis as above irrespective of $`p_*`$. For each basis word other than a single letter, average its first gap uniformly over a sufficiently small fixed positive interval around the chosen gap. One may choose the original nontrivial gaps positive since zero gaps can be eliminated. The new vectors remain a basis by continuity. When joining words average the two first gaps independently.

Form $J_\pm,J$ with these averaged words. They preserve the letter projections. Define
$`G(t)=J_-^*e^{tK_+}J_+`$, $`z=v-v_0`$ and $`T=\mathrm{tr}(Q-G'(0+))`$. The matrices $`G(t)`$ are determined in the target coordinates by the joined word probabilities via a fixed basis change, and $`v=-\sum_i\langle c_i^0,G'(0+)c_i^0\rangle`$. If $`\xi`$ bounds $`\|G(a)-B(a)\|`$ at $`a=0,1,2`$, then for some fixed $`a_*>0`$

$$
 \mathcal D_U\le C_U\big[s+\xi+(T+a_* z)_+\big].
 \qquad\text{(L3)}
$$

Thus only an upper bound on the excess in one right derivative is used. Exact agreement for all the $2m_*$-time schedules gives $\xi=T=z=0$ and proves part 2. An error bound on probabilities alone gives no bound on the error of a derivative at zero.

With these averaged words (L2) still holds by linearity and (5). For $J$ the indicators and the other colour vectors are actual averages of bounded conditional probabilities. Equations (K2)–(K4) require only these properties, letter preservation and the three reversible compressions. Use $\epsilon=s+\xi$, $\delta=\epsilon+z_+$. We have $z\ge-C\epsilon$ and (C10) holds with $\delta$.

**Averaging the leading gap.** For a basis word starting at $i$, before restricting to $i$ we have functions

```math
 U_\pm=\frac1{b-a}\int_a^b e^{tK_\pm}w_\pm\,dt,\qquad
 K_\pm U_\pm=\frac{e^{bK_\pm}-e^{aK_\pm}}{b-a}w_\pm
```

with $w_\pm$ the remaining word functions. Use $U_s$ analogously for $S$ and the constant one for a single letter. All these functions and the displayed generator values are uniformly bounded. Both $U_\pm-U_s$ and $K_\pm U_\pm-SU_s$ are $O_2(\sqrt s)$ by the conditional comparison, using the two endpoints for the second bound. Since $`\|A' U_\pm\|_{D^{-1}}\le C\sqrt s`$ by C.4, we obtain $`\|D(U_\pm-U_s)\|_{D^{-1}}\le C\sqrt s`$. Restrict by $\mathcal E_i$ using (C10). Hence

```math
 \|J_\pm-J\|_{V\to D}\le C\sqrt\delta .
 \qquad\text{(L4)}
```

Every letter block of $K_\pm J_\pm-J_\pm Q$ has pointwise bound $C(1+\gamma_\pm)$. Across letters use the bounded columns. Within a letter use $\mathcal E_i K_\pm\mathcal E_i U_\pm=\mathcal E_i K_\pm U_\pm-\mathcal E_i F_\pm(I-\mathcal E_i)U_\pm$ and the endpoint formula.

**Controlling all columns.** For a real orthonormal eigenbasis $Qb_j=-r_j b_j$ set $u_j=Jb_j$ and $`Z_j=\|(S+r_j I)u_j\|_{D^{-1}}`$. For $\lambda\ge0$,

$$
 \lambda-r_j-1+e^{r_j-\lambda}
      \ge c\frac{(\lambda-r_j)^2}{1+\lambda}.
$$

The left side has a double zero at $r_j$, is positive elsewhere and grows linearly at infinity. Integrate on the spectrum of $-S$ at $u_j$ and apply (L2) at zero and one to the constant and exponential terms. Then

$$
 c Z_j^2\le-\langle u_j,(S+r_j I)u_j\rangle+C\epsilon .
$$

Replace the pairing by $\langle J_- b_j,(K_++r_j I)J_+ b_j\rangle$. The error is at most $C(\sqrt\delta Z_j+\delta)$. Indeed (L4) gives the two terms with just one changed column and bounds the product of the two column changes for the symmetric part. For $A'$ its pairing on the same real vector is zero. Pair the differences using (L4), the uniform bounds on all columns and the $D^{-1}$ estimate on $A'$. Summing and using $G(0)=I+O(\xi)$ gives

$$
 \sum_j Z_j^2\le C_1 T+C_2\delta .
$$

Here the positive coefficient $C_1$ is kept the same when absorbing the product terms, since $T$ can be signed. Add $\delta$ on both sides and use $z_+\le z+C\epsilon$. With $`a_*=(C_2+1)/C_1`$ and $`\eta=\epsilon+(T+a_* z)_+`$ this yields $\sum_j Z_j^2+\delta\le C\eta$.

Finally use (L4), the estimate on $A'$ and $`\|Sf\|_{D^{-1}}\le\|f\|_D`$ to get $`\|K_\pm J_\pm-J_\pm Q\|_{V\to D^{-1}}\le C\sqrt\eta`$. The letter blocks satisfy (K5) by the earlier pointwise bound and $D\le2E$. Equations (L2) and K.3 give (K11). Apply K.2 to prove (L3).

### L.3. Why the equilibrium count is minimal

Assume there is a finite equilibrium realization with every off-diagonal rate positive. By the zero-error version of Lemma 1, identify $V$ with its invariant observation subspace there. The generator and the letter projections preserve the orthogonal complement as well by symmetry. In the constructions below $Q$ and the letters act on the full physical space when needed.

If $`H_{m_*-1}\ne V`$, choose a unit $`u\in V\ominus H_{m_*-1}`$. Replace $Q$ by $`Q+\theta uu^*`$ for small nonzero real $`\theta`$. This preserves the unit, stationary law and symmetry, and the rates remain positive. Evolution on $`H_{m_*-1}`$ is unchanged for $`m_*>1`$ by its invariance and for $`m_*=1`$ by the definition of $H_0$. Thus all word vectors of at most $`m_*`$ readings starting at the current letter are unchanged. Up to $`2m_*-1`$ times the probability is the inner product of two such vectors with a common middle reading. Shorter schedules may be padded with repeated times. All agree. At $2m_*$ times two full words can be separated by a variable gap. Taking linear combinations on both sides to give $u$, the derivative at zero changes by $\theta$. Some such probability differs.

If $`H_{m_*-1}=V`$, then $`m_*\ge2`$. Choose a letter $i$ and a unit $`u\in E_i V\ominus E_i A_{m_*-1}`$. Split one physical site of a different letter into two equal-mass copies. The old space consists of functions constant on the pair. Give its normalized contrast $`w`$ an eigenvalue $`-R`$ with $`R`$ larger than the old site's exit rate. The two internal rates are each half the difference of these rates, strictly positive. Other off-diagonal rates remain positive. Call the enlarged generator $`\widetilde Q`$. Rotate by a small nonzero angle $`\theta`$ in the $`u,w`$ plane, with orthogonal operator $`O`$, and take $`O\widetilde Q O^*`$. The unit and the letter indicators are fixed by $O$. This is an equilibrium generator by strict positivity and continuity.

Undo the rotation in the word probabilities. The time evolution is again $e^{t\widetilde Q}$, and the letters are $`O^*E_jO`$. On $`A_{m_*-1}`$ these letters act as before since $O$ fixes this entire space and the space is invariant under the old letters. Every word with at most $`m_*-1`$ readings including its starting letter is unchanged. Indeed before its first projection the column is in $`H_{m_*-2}\subset A_{m_*-1}`$ or is the unit. Pairing two such words across any gap gives agreement through $`2m_*-2`$ readings. With one central reading of $i$ we may instead synthesize $u$ on each side from $H_{m_*-1}=V$. The central pairing becomes $\cos^2\theta$ in place of one. This proves the odd lower bound.

All gaps in the distinguishing schedules can be chosen arbitrarily short, because a word difference is analytic in the gaps, and a nonzero analytic expression cannot vanish on an open box. Thus the lower examples distinguish path laws even on any prescribed positive horizon.

### L.4. Exact short words with a larger error in paths

It remains to prove the lower bound for linear path control in the odd case. In fact assume $`m_*>1`$, take $`q=m_*-1`$ and choose $u\in E_i V\ominus E_i A_q$ of norm one in any letter with a nonzero such subspace. The construction below applies in both parity cases.

In the given positive realization choose a site of a different letter and split **that site** into all the pairs of (K23), using its stationary mass $P$. The target may have additional physical sites of either letter. The block on the old space is now the full physical generator. All formulae in (K23) continue to hold with this $Q$ and $u$. To verify the requirements used in K.8, the old density between distinct sites has a fixed positive minimum and the old diagonal density of the split site is finite. The estimates within the added pairs use just $P$, the old diagonal and the chosen auxiliary matrices. The perturbation bounds use only the fixed norms of $u,Qu$. For the ordinary pair the cross-block asymmetry is still $O(R^{-2})$ in density since $x=y$ and $\mathcal H^*x=\mathcal H y$ there. Thus the positivity and dissipation estimates in K.8 apply. Every unit-grid word agrees exactly. We have $v=v_0$ since $u$ is perpendicular to every letter indicator.

To count arbitrary times write the generator in its original block coordinates via the similarity $D_1$ of (D5), now with $`X=-u x^*`$, $`Y=y u^*`$. A physical letter $E\oplus F$ acts in those coordinates by

```math
 D_1^{-1}(E\oplus F)D_1
 =
 \begin{pmatrix}
 E & EX-XF\\  FY-YE & F+(FY-YE)X
 \end{pmatrix}, \qquad\text{(L5)}
```

because $XY=XFY=0$. The extra space has a single letter. The unit and its adjoint are unchanged. The path through the upper left blocks alone gives the target word. In any term visiting the added space, consider the first entry from the right through $FY-YE$. With no letters to its right the input is the unit and gives zero. With $1\le j< q$ letters to its right the input belongs to $H_{q-1}\subset A_q$, so it and its projection by $E$ are perpendicular to $u$. This contribution is zero too. Thus at least $q$ readings must lie strictly to its right. The final exit needs at least $q$ readings strictly to its left by the transposed argument, since the old generator is self-adjoint. Entry and exit occupy two further readings. Hence **all** schedules through $2q+1=2m_*-1$ times agree exactly.

To detect a short visit, choose a small $a>0$ with $a< U/3$ and require no change out of $i$ throughout the central interval of length $a$. Use a bounded linear combination of word indicators from either end, in reversed time at the earlier end, to synthesize $u$ in the target. All gaps can be chosen short enough for the total record to fit in $U$, by the span argument after (L1). In the candidate the endpoint functions, restricted to $i$, differ from $u$ by $O(R^{-2})$ on the old space. Indeed the similarity gives semigroup compressions $e^{tQ}-X e^{t\mathcal H}Y$ and off-diagonal blocks of norm $O(R^{-1})$, since $`\|x\|+\|y\|=O(R^{-1})`$ and $e^{t\mathcal H}$ is a contraction. The latter follows from the row and column bounds of D.1 and symmetry and nonpositive row sums for $M$. Each return to the old space needs two off-diagonal factors, and letter $i$ kills all the added coordinates. The same argument works for the past by transposition.

On the central interval the compressed generator on letter $i$ is exactly $L_i-d_R uu^*$ where $L_i=E_i Q E_i$ restricted to the letter. Thus the target expectation minus the candidate expectation equals

```math
 d_R\int_0^a\langle u,e^{tL_i}u\rangle
                \langle u,e^{(a-t)L_i}u\rangle\,dt+O_U(R^{-2}).
```

The integral is strictly positive. The statistic is bounded by a constant fixed before $R$ is chosen. This gives $\mathcal D_U\ge c_U/R$. As in K.8 take $R$ a sufficiently large constant times $s^{-1/2}$. Theorem O supplies the matching upper bound here from exact samples and $v=v_0$. The cost of keeping this order of discrepancy with exact samples is again of order $(\log(1/s))^2$ states by Theorem E and (D4). In the case $m_*=1$ the two-time requirement is already forced by the even equilibrium example in L.3.

### L.5. Worst case at given dimension and alphabet size

For $r=d$ use the fully named states of an equilibrium chain with positive rates. Otherwise start with two letters and dimension $r'=r-d+2$. Write $p=1+\lceil(r'-2)/2\rceil$, so $r'=2p-1$ or $2p$. Use $p$ black sites and $r'-p$ white sites, giving each colour mass $1/2$ uniformly within the colour. Take the unit $e$, the unit black-minus-white function $b_0$ and orthonormal mean-zero black vectors $b_1,\ldots,b_{p-1}$. On the $b$ space let $A$ be the adjacency matrix of a path of $p$ vertices and put

$$
 T_1=\tfrac12 I+\frac{A}{4\cos(\pi/(p+1))},\qquad
 T=T_1\ \text{if }r'=2p-1,\qquad T=T_1/2\ \text{if }r'=2p .
$$

The sine eigenvectors of $A$ have entries $\sin(lj\pi/(p+1))$ for $1\le l\le p$ at frequency $j$, with eigenvalues $2\cos(j\pi/(p+1))$. Thus $T_1$ has both endpoints zero and one simple, while $T_1/2$ reaches only zero of these endpoints. For each eigenvector $u_a$ of $T$ with eigenvalue $0< a<1$, choose a different orthonormal mean-zero white direction $w_a$. This uses exactly $r'-p-1$ directions. Form the orthogonal projection $\Pi$ onto the span of $`\sqrt a\,u_a+\sqrt{1-a}\,w_a`$ and any eigenvector at one. Then $\Pi e=0$ and the compression to the $b$ space is $T$. The generator $Q=-\beta(I-ee^*)+\Pi$ has strictly positive off-diagonals for large fixed $\beta$.

The black compression of $\Pi$ in the basis starting with the normalized black indicator and followed by the $b_j$ for $j\ge1$ is $D T D$ with $D=\mathrm{diag}(1/\sqrt2,1,\ldots,1)$. It is tridiagonal with positive neighbour entries. Its first coordinate is cyclic, so every black direction is reached, and $e$ supplies $b_0$ together with the black indicator. Applying $\Pi$ and projecting onto white now supplies every $w_a$ since $\sqrt{a(1-a)}>0$. The minimal space is the full physical space.

To check the required depth, let $T_i$ denote the compression of $\Pi$ to colour $i$ and $S_{ij}=E_i\Pi E_j$ for the two distinct colours. We have

$$
 S_{ij}c_j^0=-T_i c_i^0,\qquad
 S_{ij}T_j=(I-T_i)S_{ij}.
$$

These follow from $\Pi e=0$ and $\Pi^2=\Pi$. Since $e\in A_l$, $H_l=A_l+\Pi A_l$ by the generator formula. Induction now gives
$`E_i A_l=\mathrm{span}\{c_i^0,T_i c_i^0,\ldots,T_i^{l-1}c_i^0\}`$.
The two identities keep every cross contribution within the next span and the same-letter contribution supplies the next power. Thus reaching the last black direction needs $p$ readings.

For $d>2$ add $d-2$ singleton letters of positive mass, rescaling the two-colour part by the remaining positive mass. First leave them isolated. The larger spaces are direct sums with those singleton directions. Add a positive rate of independent stationary redraws as in Section 2.2 to make every rate positive. Since every $A_j$ contains the unit, adjoining the projection onto it to the generator with this rate and subtracting the same multiple of identity does not change the invariant span defining $H_j$. Thus the dimension is $r$ and $m_*=p=1+\lceil(r-d)/2\rceil$. This completes Theorem P. $\square$

### L.6. Two answers on the same four sites

Take four equally likely sites, the first two black. In the stationary inner product use the orthonormal vectors

$$
 e=(1,1,1,1),\quad c=(1,1,-1,-1),\quad
 f=(1,-1,1,-1),\quad g=(1,-1,-1,1).
$$

Put $`Q_\theta=-4(I-ee^*)+cf^*+fc^*+\theta gg^*`$ for $0\le\theta\le1$. All off-diagonal rates are at least $1-2/4-1/4=1/4$. Here $`H_1=\mathrm{span}\{e,c,f\}`$, whereas $E_{\rm black}f=(f+g)/2$ supplies the missing direction to $A_2$. Thus $`m_*=2`$ and $`p_*=4`$. Every three-time law is independent of $\theta$ because the vectors on either side of the middle letter belong to $H_1$ and evolve identically there.

At four readings with gaps $t,u,t$, multiply the two outer signs $c$ and require black at both middle times. Its expectation is the pairing of $E_{\rm black}e^{tQ_\theta}c$ with its evolution for $u$. Since $e^{tQ_\theta}c=e^{-4t}(\cosh(t)c+\sinh(t)f)$, the only term involving $\theta$ is

```math
          \tfrac14 e^{-8t}\sinh^2(t)\,e^{(-4+\theta)u}.
```

For $t=u=\log 2$ the increase from $\theta=0$ to $\theta=1$ is $9/262144$. At these two parameter values the transition is exactly
$`ee^*+5(cc^*+ff^*)/64+3(cf^*+fc^*)/64+(2^\theta/16)gg^*`$.
This makes rational word enumeration possible.

Now change $Q_0$ to $`Q_0+(fg^*+gf^*)/2`$. The same positive lower bound on all rates holds. The span of $c,Qc,Q^2c$ now includes $f,g$, giving $H_1=V$. Thus $`m_*=2`$ but $`p_*=3`$. Knowing every triple determines the equilibrium law and bounds the error for each fixed number of observations to order $s$ under exact triple agreement. It still leaves a possible path gap of order $\sqrt s$ by L.4. Agreement at four freely spaced times gives the linear path estimate. The routine **free_times** computes both spans by exact rational elimination in all three displayed generators, and enumerates the eight triples and sixteen quadruples at the rational transitions.

## Appendix M. Weighting a constant interval by the colours on either side

In (K1) the probability of one constant interval can leave a square-root error. In (L3) a derivative can eliminate it. Here we obtain linear control from a bounded score at fixed gaps. The extra information is a continuous observation of whether a switch occurs in one interval, together with readings before and after it. This score is used to control a path law. Section 9.5 has a different purpose and uses only discrete readings.

Use the target (1), $`m_*`$ of (L1), and the finite stationary candidates of Appendix K. Choose a basis $`b_\ell`$ of $`A_{m_*}=V`$ from future words, grouped by starting letter and including each single letter, with fixed positive gaps within each longer word. Write $W_\ell^+(t)$ for the indicator of seeing that word from $t$ forwards, $W_\ell^-(t)$ for seeing it from $t$ backwards. The components of the two column vectors $W^\pm$ use identical lists of times relative to their starts, in opposite directions. Define the positive definite matrix $G_{\ell k}=\langle b_\ell,b_k\rangle$. It is block diagonal by starting letter.

For $L_0=\sum_i E_i Q E_i$ let $-r_j$ be its eigenvalues with multiplicity. Fix one duration $0< a\le1/(1+\max_j r_j)$. Use the score and target mean

```math
 \begin{split}
 Y_a &=\mathbf1_{\{\text{constant colour throughout }[0,a]\}}\,
       W^-(0)^*G^{-1}W^+(a),\\  H&=\mathbb E Y_a,\qquad H_0=\mathrm{tr}e^{aL_0}.
 \end{split} \qquad\text{(M1)}
```

A stationary record covering the times in (M1) suffices to compute one value. The inverse Gram matrix depends only on the target. Each summand uses at most $2m_*$ readings in addition to the test for no switches, counting the endpoints among the readings. The score is bounded and may have either sign. Its bound depends on the basis.

**Theorem Q.** Let $\xi$ bound the absolute errors in $\mathbb E[W^-_\ell(0) W^+_k(t)]$ for every $\ell,k$ and $t=0,1,2$. If dissipation is at most $s$, then, on every fixed horizon $U$,

$$
 H-H_0\le C(\xi+s),\qquad
 \mathcal D_U\le C_U\big(\xi+s+(H_0-H)_+\big).
 \qquad\text{(M2)}
$$

One may instead use for $\xi$ the TV error on the single grid in Section 1. The constants are independent of the candidate's state count, rates and activity. The bound requires the actual mean of (M1) or a lower bound on it. Agreement of the two endpoint colours alone does not test for switches in between.

### M.1. The mean and a projection in the energy norm

Choose an orthonormal eigenbasis $z_j$ of $L_0$ within the letter spaces. Let $A$ give its coefficients in the chosen word basis, so $z_j=\sum_\ell b_\ell A_{\ell j}$. Since $`A^*GA=I`$, $`AA^*=G^{-1}`$. Thus (M1) pairs the same combination of words on both sides for every $j$. In the target the central constant interval acts by $e^{aL_0}$ by (3), with the exterior words attached at its endpoints. The mean is $\sum_j\langle z_j,e^{aL_0}z_j\rangle=H_0$. The same reasoning for the reversible companion gives the sum of $\langle Jz_j,e^{aL_s}Jz_j\rangle$ with the map $J$ made from the present words. As a path function $Y_a$ is bounded and invariant under time reversal about $a/2$ on a suitable symmetric window. Equation (5) therefore gives

$$
 H=\sum_j\langle Jz_j,e^{aL_s}Jz_j\rangle+O(s).
 \qquad\text{(M3)}
$$

Here and below we use the notation of K.1. Write $\epsilon=\xi+s$. The hypotheses give (L2) for the present word maps, after a fixed change of basis. The argument of L.1 thus gives $O(\epsilon)$ error in any fixed number of reading probabilities on bounded intervals, uniformly in the times. The reverse implication for grid input in the theorem follows from Proposition 1a. On the reversible companion each bounded-length word column, including one with an initial delay, differs from the image under $J$ of its target column by $O_2(\sqrt\epsilon)$, by (4) and telescoping the time factors. Letter projections intertwine exactly.

Let $Z=e^S J e^{-Q}$ as in (K2). For any unit $z\in V$ put $U_z=D^{-1}J(I-Q)z$. Then

```math
 \|D(U_z-Zz)\|_2\le C\sqrt\epsilon,\qquad
 \|U_z\|_D^2=\langle z,(I-Q)z\rangle+O(\epsilon).
 \qquad\text{(M4)}
```

The first estimate is (K2). The second follows from
$J^*D^{-1}J=(I-Q)^{-1}+O(\epsilon)$ by the interpolation in K.1 with the function $1/(1-\log x)$ extended by zero at zero.

For $z=z_j$ of letter $i$ and eigenvalue $-r_j$, take

$$
 \psi_z=(1+r_j)(I-L_s)^{-1}Jz .
$$

It is bounded uniformly in the candidate, since the killed semigroup contracts the supremum norm. It is supported in letter $i$ and equals the orthogonal projection of $U_z$ onto that support in the $D$ inner product. Indeed $\mathcal E_i D U_z=(1+r_j)Jz$ and the compression of $D$ to that letter is the corresponding block of $I-L_s$. By (M4),

```math
 \|U_z-\psi_z\|_D^2
     =(1+r_j)-(1+r_j)^2\langle Jz,(I-L_s)^{-1}Jz\rangle+O(\epsilon).
 \qquad\text{(M5)}
```

For $F(x)=\exp(a-a/x)$ on $(0,1]$, $F(0)=0$, the tangent at $b=1/(1+r_j)$ lies above $F$ everywhere on $[0,1]$. Indeed $F''$ has the sign of $a-2x$ and $b\ge a$. Concavity gives the bound from $a/2$ to one. The tangent's intercept $F(b)(1-a/b)$ is nonnegative. On $[0,a/2]$ the function is convex so checking both endpoints suffices. Apply this scalar inequality in the spectral measure of $(I-L_s)^{-1}$ at $Jz$. Its mass is $1+O(\epsilon)$ and $F'(b)=aF(b)/b^2$. Hence

```math
 e^{-a r_j}-\langle Jz,e^{aL_s}Jz\rangle
    \ge a e^{-a r_j}\|U_z-\psi_z\|_D^2-C\epsilon .
 \qquad\text{(M6)}
```

Extend $z\mapsto\psi_z$ linearly from the eigenbasis, writing the map as $\Psi$. It intertwines letter projections. Summing (M6) and using (M3)–(M4) yields

```math
 H-H_0\le C\epsilon,\qquad
 \|\Psi-Z\|_{V\to D}\le C\sqrt\eta,\qquad
 \eta=\epsilon+(H_0-H)_+ .
 \qquad\text{(M7)}
```

This step uses every eigenvector of the same-letter generator. A single unweighted probability only uses the constant vector at either end.

### M.2. From the projection estimate to the path law

Use (M7) on the $c_i^0$ to obtain (K13) with $\rho=\eta$. We can take $\eta$ small, since otherwise the path inequality is immediate. Apply the trace construction of K.5 to the original generator $K$. By (K16) the resulting stationary chain has dissipation $O(s)$ and switch rate at most $v_0+C\eta$. The change of path law on any fixed interval is $O(\eta)$, so the errors in the original joined probabilities and in the mean of the bounded score increase by at most $C\eta$.

Rebuild $K_\pm,S,J_\pm,J,Z,\Psi,D,E$ on this trace chain. Equations (M3)–(M7) hold again with errors based on $C\eta$. We need no commutation between taking a trace and forming the reversible companion. By (K4) the rate $\gamma$ has the decomposition needed in K.2. In particular (C10) bounds $`\|\mathcal E_i f\|_D^2`$ by $`C(\|f\|_D^2+\eta)`$ for uniformly bounded $f$.

For the proof only, replace the basis by the one with an averaged first gap as in L.2, writing $\widetilde J_\pm,\widetilde J$ for the new maps. Since errors for any fixed number of readings are uniform over bounded gaps, the three compressions (L2) for these maps have errors $O(\eta)$. These averages require no new observation. We show

```math
 \|\widetilde J_\pm-Z\|_{V\to D}\le C\sqrt\eta.
 \qquad\text{(M8)}
```

Take a new basis vector $z=E_i v$ with column $v$ just before the initial projection, and let $f$ be the analogous pre-projection column for $S$. For a single letter use $v=e$, $f=1$. The column comparison in M.1 gives $`\|f-Jv\|_2\le C\sqrt\eta`$. Also $`\|Sf-JQv\|_2\le C\sqrt\eta`$, since differentiating an averaged semigroup in its starting delay gives the difference of its endpoint values divided by the averaging length. Hence $`\|D(f-Zv)\|_2\le C\sqrt\eta`$ by (K2), so $`\|f-\Psi v\|_D\le C\sqrt\eta`$ by (M7). Both columns are bounded in supremum norm. Apply (C10) to their difference and use $\mathcal E_i\Psi v=\Psi z$. This gives $`\|\widetilde J z-\Psi z\|_D\le C\sqrt\eta`$. Equation (M7) handles $`\Psi-Z`$ and (L4) handles $`\widetilde J_\pm-\widetilde J`$ using the switch-rate bound on the trace. This proves (M8).

For $T_\pm=K_\pm\widetilde J_\pm-\widetilde J_\pm Q$, (M8) and (K2) give $`\|T_\pm\|_{V\to D^{-1}}\le C\sqrt\eta`$ using $`\|Sf\|_{D^{-1}}\le\|f\|_D`$ and the bound on $`A'`$ in C.4 on the bounded columns of $`\widetilde J_\pm`$. For (K5) restrict to letters using $D\le2E$, and use the pointwise generator bound of L.2 for the averaged basis. The compressions at zero and one give (K11) by K.3. Now K.2 bounds the path TV of the trace by $C_U\eta$. Restoring the discarded intervals costs $O_U(\eta)$ by K.5. This proves (M2). $\square$

### M.3. A score on the four sites of L.6

Use the family $Q_\theta$ of L.6 with target $\theta=1$ and candidate $\theta=0$. At $t=\log 2$, $e^{tQ_\theta}c=(5c+3f)/64$. Within each letter $\sigma=\pm1$ we may use the orthonormal pair $`\sqrt2\,\mathbf1_\sigma,\sqrt2\,\mathbf1_\sigma f`$ in (M1), since the score is independent of the orthonormal basis used to factor the inverse Gram matrix. On a constant interval of colour $\sigma$, write $p,q$ for the signs $t$ before and $t$ after the interval. The score at $a=1/6$ is

$$
    2\left(1+\frac{(64p-5\sigma)(64q-5\sigma)}{9}\right).
 \qquad\text{(M9)}
$$

Give zero if the interval contains a switch. The bound on the absolute score is $1060$. The conditional expectation of $(64p-5\sigma)/3$ given the left hidden state is $f$ there, by reversibility. The right endpoint has the same identity for $q$. Together with the single letter these functions span the word space of the pair, so this is exactly (M1). The generator restricted to the letter, with its old diagonal, has matrix

```math
          B_{\sigma,\theta}=
          \begin{pmatrix} -2&\sigma/2\\ \sigma/2&-4+\theta/2\end{pmatrix}
```

in this pair. Its operator norm is at most $9/2$ by absolute row sums. Thus $a\le1/(1+\max_j r_j)$ as required. By reflection between the colours, the mean of (M9) is $2\mathrm{tr}e^{aB_{+,\theta}}$ and the ordinary no-switch probability is $(e^{aB_{+,\theta}})_{11}$.

For the score, differentiation in $\theta$ gives $`a(e^{aB_{+,\theta}})_{22}\ge a e^{-9a/2}>1/24`$. For the probability, the derivative is
$`\tfrac12\int_0^a (e^{uB_{+,\theta}})_{12}(e^{(a-u)B_{+,\theta}})_{12}\,du`$.
The off-diagonal entries of this semigroup are positive at positive times and at most $u/2$ at time $u$, by positivity and the first-row differential equation with the diagonal entry bounded by one. The probability difference is therefore positive and at most $a^3/48=1/10368$. The two differences are on different scales. The large bound on (M9) matters for estimating its mean from data.

The routine **weighted_interval** evaluates all eight triples of $p,\sigma,q$ with no central switch. With $i,j$ the hidden states at $0,a$ respectively, the summand in their joint probability is
$`\tfrac14 (64+p(5c_i+3f_i))(e^{aL_\theta})_{ij}(64+q(5c_j+3f_j))/128^2`$ for $`c_i=c_j=\sigma`$, with $`L_\theta`$ the block diagonal part of $Q_\theta$ in physical coordinates. The script uses the exponential enclosure of Section 10.5 and checks the weighted sum against its trace representation. For $\theta=1$ minus $\theta=0$, the probability difference lies in $[59905,59906]\cdot10^{-9}$, the mean score difference in $[89578506,89578507]\cdot10^{-9}$.

## Appendix N. Hidden jump counts without a mean bound

Activity measures a mean rate. Even if a stationary process has finitely many jumps almost surely on every bounded interval, its mean count can be infinite. Here we give a criterion that uses the distribution of the count itself. We keep all actual hidden jumps, including those that leave the observation unchanged.

Fix a symmetric target (1) and the spanning grid in Section 1. For a finite candidate let $\delta$ be the sum of grid TV and dissipation rate. For a stationary jump process write $N_U$ for the count of state changes on $(0,U)$ with $U>0$. There is no jump at a fixed endpoint. Let $\mathcal J$ consist of exact equilibrium jump realizations on standard Borel spaces with finite exit rate almost everywhere and no explosion from stationarity. We impose no integrability on that rate. Let $\mathcal R$ be the compact set of rational-time laws defined in N.1 and $\mathcal N_U$ the count defined there, possibly infinite.

**Theorem R.** The following conditions are equivalent.

1. $\mathcal J$ is nonempty.
2. There exists a sequence of finite candidates with $\delta_j\to0$ and uniformly tight counts at some $U>0$, meaning $\lim_{n\to\infty}\sup_j\Pr(N_U^{(j)}\ge n)=0$.
3. A **single** member of $\mathcal R$ has $\mathcal N_U<\infty$ almost surely for some $U>0$.

One may strengthen condition 2 by requiring all candidates to be at equilibrium, convergence of their entire output paths in TV on every fixed interval and tightness for every $U$. For every $p>0$,

$$
 \inf_{\mathcal J}\mathbb E N_U^p
  =\inf_{\delta_j\to0}\liminf_j\mathbb E (N_U^{(j)})^p
  =\inf_{\mathcal R}\mathbb E\mathcal N_U^p .
 \qquad\text{(N1)}
$$

Empty infima are infinite. All three minima exist when the common value is finite. At $p=1$ this recovers $U$ times the minimum in Theorem 3. Fractional powers below one need no first moment.

There is a corresponding statement for simultaneous upper bounds on probabilities $\Pr(N_U\ge n)$ at specified pairs $U,n$. Suppose these include all $n$ for one positive $U$ with bounds tending to zero as $n\to\infty$. Attainability by one member of $\mathcal J$, by one member of $\mathcal R$ using $\mathcal N_U$, and by a single sequence in condition 2 with the bounds on the respective upper limits are equivalent.

Finally fix **any** realization in $\mathcal J$. There is a sequence of finite equilibrium machines approximating, in TV on every fixed interval, the joint record of the initial colour, every hidden jump time and the colour just after every jump. For each $p>0$ with finite $p$-th moment of the original count, the integral of $1+N_U^p$ against the variation measure of the difference also tends to zero. One can include any fixed finite-valued measurable label of the original state. The approximation concerns times and labels.

### N.1. Rational trajectories and tail constraints

Use $K_0$ of Section 11.1. The coordinates are the constant, letters, products, and applications of the transition at a positive rational time, iterated finitely often. Take probability laws of $Y=(Y_t)_{t\in\mathbb Q}$ on $K_0^{\mathbb Q}$. Define $\mathcal R$ by these conditions.

- The law is stationary under rational shifts and invariant under reversal. At every time the constant is one, letters form a unit coordinate vector and products have their indicated values.
- For every coordinate monomial $f$, rational $u>0$, rational $t$ and polynomial $g$ in finitely many coordinates at rational times no later than $t$, require $\mathbb E[g f(Y_{t+u})]=\mathbb E[g f_u(Y_t)]$, where $f_u$ is the coordinate obtained by taking the indicated product then applying the transition for time $u$.
- The output word probabilities at rational times equal the target probabilities.

These are closed affine conditions, using integrals of squared discrepancies for pointwise identities. Thus $\mathcal R$ is compact and convex. Its coordinate process is time-homogeneous Markov on the rationals by the polynomial and monotone-class argument of Section 11.1. Full rational trajectories are convenient here. We only need a real-time realization when the count is almost surely finite.

Set

```math
 \mathcal N_U=\sup_{\substack{0< t_0<\cdots< t_k< U\\t_j\in\mathbb Q}}
             \sum_{j=1}^k\mathbf1_{\{Y_{t_j}\ne Y_{t_{j-1}}\}} .
 \qquad\text{(N2)}
```

Refining a partition never reduces its count. One can enumerate the interior rationals and insert one at a time. For any $n$, $`\{\mathcal N_U\ge n\}`$ is open, since unequal points in $K_0$ form an open condition and a finite list witnesses any finite threshold. Probability of this event and expectation of $\mathcal N_U^p$ are lower semicontinuous on the compact law space.

There is also a finite description of each obstruction to a **given** family of bounds. Enumerate coordinates by $i=1,2,\ldots$ and for $l\ge1$ put

$$
 d_l(x,y)=\sum_{i=1}^l 2^{-i}(x_i-y_i)^2,\qquad
 b_l(x,y)=1-(1-d_l(x,y))^l .
$$

These $b_l$ increase to $`\mathbf1_{\{x\ne y\}}`$. On a finite rational partition use each $b_l$ as the success probability of an independent Bernoulli variable conditional on the path, one per adjacent pair. The conditional tail and the conditional $p$-th moment of the sum are polynomials in the success probabilities, nondecreasing in each. As $l$ increases these tests recover the true finite-partition values. Then refine the partition. An upper bound on the true value is therefore equivalent to that bound on **all** such polynomial tests. The base conditions for $\mathcal R$ likewise use only polynomial integrals, testing stationarity and reversal on monomials by density. If a family is inconsistent, compactness makes some finite subfamily inconsistent. Each finite set uses a finite cube of coordinates and times. Its vector of $D$ integrals is a point in the convex hull of a compact image there. At most $D+1$ atoms suffice by Carathéodory's theorem. Unused path coordinates can be filled arbitrarily at this finite stage. This yields polynomial conditions with specified real constants for the target probabilities, bounds and powers of the finite counts. It gives no general finite termination guarantee for feasibility or for choosing a vanishing sequence of tail bounds.

### N.2. Restoring a process from tight counts

If $\mathcal N_U$ is finite almost surely, rational translates of $(0,U)$ cover each bounded interval by finitely many overlapping intervals. Thus, simultaneously on every bounded interval, the rational path has only finitely many changes. For example choose a deterministic sequence of overlapping rational translates covering the line locally finitely and apply the count bound on each. On a compact interval one can split into finitely many pieces lying in those translates.

On either side of any real time the values on a sufficiently short open one-sided interval are constant on the rationals. Otherwise disjoint intervals approaching that time with unequal rational values would produce arbitrarily large counts. Taking the right-hand values yields a right-continuous piecewise constant path with locally finite jumps. To see that values at rational times are preserved, include as exceptional any rational time where the left value, the point value and the right value are not all equal. There are almost surely only finitely many such times on $[0,1]$ by (N2). Enumerate distinct rationals there. The fraction of exceptional times among the first $k$ tends to zero almost surely, while its expectation is the exception probability at zero by rational stationarity. Bounded convergence gives zero, without any expected count bound. Countability and stationarity now give simultaneous agreement at all rational times.

Stationarity of the right-continuous path under all shifts follows by approximating times and shifts from above by rationals. In particular the same fraction argument at distinct real times shows that there is no jump at a fixed time. Alternatively the probability of a fixed jump is constant in time and its time integral vanishes by local finiteness. Thus reversal at deterministic times also extends, (N2) equals the actual count almost surely and (1) holds at all times by continuity of its matrices.

The kernel reconstruction in Section 11.1 from **Recovering a rate kernel** through the dyadic restarting argument requires only the rational Markov property, regular conditional laws and locally finite right-continuous paths. These properties now hold. In particular the conditional survival of the first holding time tends to one at zero almost everywhere, so multiplicativity gives a finite exit rate almost everywhere. Visits to a stationary null set would be witnessed at a rational time. We obtain a nonexplosive jump realization. It is at equilibrium by reversal. Even when the mean is infinite, the expected measures of jumps between sets agree in the two directions by reversing the path, so the stationary rate measure is symmetric. This proves condition 3 implies 1.

Conversely the map to $K_0$ of any exact equilibrium realization gives a member of $\mathcal R$. For a jump realization this deterministic map can merge states and can only decrease every count. Thus it cannot increase any tail or any positive moment.

### N.3. The lower bound along approximations

Take a sequence of finite machines with $\delta_j\to0$. Replace each by its arithmetic reversible companion. By Section 2 its colour probabilities converge to the target at any fixed finite set of times. On each fixed interval the TV distance of the two **hidden** path laws for that $j$ tends to zero by the divergence comparison in Section 2.1. This controls every count tail. We make no comparison of unbounded moments by TV alone.

Evaluate all the coordinates on the companions, then pass to a weakly convergent subsequence of the rational trajectory laws. The limit belongs to $\mathcal R$. Since each mapped trajectory count is bounded by the companion count, openness of the finite-threshold event gives, along this subsequence,

$$
 \Pr(\mathcal N_U\ge n)\le\liminf_j\Pr(N_U^{(j)}\ge n)
             \qquad(U>0,\ n\ge1).
 \qquad\text{(N3)}
$$

The same subsequence works for all thresholds and durations, as every open event in (N2) is tested under a common weak convergence. Tightness for one duration implies condition 3. For (N1) start with a subsequence giving the lower limiting moment, extract the trajectory subsequence and apply Fatou's lemma to the sum of (N3) weighted by $n^p-(n-1)^p$. Compactness gives attainment on $\mathcal R$ for a finite infimum. A finite moment ensures the path reconstruction applies.

### N.4. A random clock preserving the full list of times in the limit

Fix an exact equilibrium jump process $X_t$ of semigroup $P_t$ and take an independent Poisson process $K_t$ of rate $1/h$. Observing $X_{hK_t}$ gives the bounded-rate equilibrium generator $(P_h-I)/h$. Its count through time $U$ is at most $N_{hK_U}(X)$. We show TV convergence of the record of jumps and labels as $h\downarrow0$. Mere proximity of jump times under a coupling would not suffice.

Given a count $k$ and one label string of length $k+1$, the joint subprobability of the ordered jump times has an integrable density on
$`D_k=\{0< t_1<\cdots< t_k< U\}`$ for $k>0$. Condition on the sequence of destinations, use exponential holding densities and final survival, then integrate over the states. For $k=0$ use a single atom. Transfer $t_i$ to the $j_i$-th arrival of the same Poisson process for each $i$, with $j_i=\lceil t_i/h\rceil$. Discard the list if two indices coincide or the last arrival is at least $U$. This gives a subprobability kernel $R_h(t,ds)$ on $D_k$ satisfying

```math
             \int_{D_k}R_h(t,ds)\,dt\le ds .
 \qquad\text{(N4)}
```

Indeed each strictly increasing index list occupies input volume at most $h^k$. The sum of the joint densities of arrivals over all increasing index lists is $h^{-k}$. To see this, write the indices by successive positive increments. In each successive time difference $u$ the sum of the gamma densities is
$\sum_{n\ge1} e^{-u/h}(u/h)^{n-1}/[h(n-1)!]=1/h$.
This proves (N4).

At every interior input the output tends in probability to that input with surviving mass tending to one. The arrival means are $hj_i\to t_i$ and variances $h^2j_i\to0$. For $f$ continuous on the closed simplex the variation norm of $`(f\,dt)R_h-f\,ds`$ is bounded by

```math
 \iint |f(t)-f(s)|R_h(t,ds)\,dt
       +\|f\|_\infty\left(|D_k|-\int R_h(t,D_k)\,dt\right)
```

by (N4). Both terms vanish by bounded convergence. Approximation in $L^1$ and contraction of variation under the kernel prove the same for any integrable density. Sum over finitely many strings and truncate large counts using the original tail. Thus the transferred record tends to the original in TV.

Couple the transfer and $X_{hK_t}$ by the same original path and clock. With probability tending to one, $hK_U\le U+1$, the original jumps through $U+1$ all occupy distinct mesh intervals, and there is no original jump between $U$ and $hK_U$. This uses local finiteness, absence of a fixed jump and $hK_U\to U$ in probability. On that event the entire lists coincide, including the case of no jumps. This proves the TV convergence of the actual random-clock record.

If $\mathbb E N_U^p<\infty$ then, by splitting into intervals of length at most $U$ and using subadditivity or convexity,

$$
 \mathbb E N_t^p\le C_{p,U}(1+t)^{\max(1,p)}\mathbb E N_U^p .
$$

The variables $hK_U$ have uniformly bounded exponential moments of any fixed positive order for $0< h\le1$. Independence controls the contribution of $hK_U>T$ to $\mathbb E N_{hK_U}^p$ uniformly as $T\to\infty$ by this polynomial bound. On the complementary event $N_T^p$ dominates. Thus the powers of the random-clock counts are uniformly integrable. Truncating the weight now proves convergence in variation weighted by $1+N_U^p$.

### N.5. Finite states and actual changes

Fix $h$. Choose increasing finite measurable partitions $\mathcal P_l$ refining the labels, separating points and generating the state sigma-field. Write $\Pi_l$ for conditional expectation onto the cells and discard cells of zero stationary mass. The transition $D_l=\Pi_l P_h\Pi_l$ on cell functions is reversible. Run this finite transition at Poisson times of rate $1/h$.

Condition first on a finite number $k$ of clock arrivals. For any fixed coarser partition $\mathcal P_b$, as $l\to\infty$ the $k+1$ successive coarse cells converge in law to those of $X_0,X_h,\ldots,X_{kh}$. Indeed $\Pi_l$ tends strongly to $I$ on $L^2$ by density, and the probability of any such string is a finite product of bounded transition and cell multiplication operators paired with the unit. This gives TV convergence for the finite list of coarse strings.

By construction the stationary two-cell law for the fine chain at each step is **exactly** the projection of $(X_0,X_h)$ onto $\mathcal P_l$. Thus for $l\ge b$ the chance of different fine cells but equal coarse cells is at most

```math
 p_b=\Pr\{\mathcal P_b(X_0)=\mathcal P_b(X_h),\ X_0\ne X_h\}
            \longrightarrow 0 .
```

For the original steps the same bound holds with actual states in place of fine cells. A union bound over the $k$ steps on each side shows that the limiting upper TV discrepancy of the joint label string and stepwise change indicators is at most $2kp_b$ for every $b$. This proves convergence even for changes within a label.

Restore the Poisson count. Given the count the clock times have the same law independently of the strings. The label path and the actual hidden jump times are a function of the clock times, label string and change indicators. All powers of the clock count are integrable at fixed $h$. Consequently the joint records converge in variation even with any fixed power of the clock count as weight, including that count in the records for this estimate.

For $h=1/j$ choose $l=l(j)$ to make the latter variation error on $[0,j]$ with weight $1+K_j^j$ less than $1/j$. Restriction to any fixed $[0,U]$ for large $j$ only reduces the unweighted error, and $1+N_U^p\le1+K_j^j$ whenever $j\ge p$. Combining with N.4 gives the simultaneous approximation claimed in Theorem R. In particular TV convergence of the count implies uniform tightness, since every finite prefix of the sequence has tight counts. It gives the upper bound on the middle term of (N1) whenever finite and all prescribed simultaneous tail bounds in the limit. Equations (N2)–(N3) and N.2 give the reverse directions. This proves Theorem R. $\square$

**Example.** For a rate-one two-colour flip the count of visible changes has the Poisson law of mean $U$. Every exact realization has at least that many hidden changes on its own path. The two-state chain attains equality simultaneously at all thresholds. Thus for any $p>0$ the three values in (N1) are
$e^{-U}\sum_{n\ge1}n^p U^n/n!$. In particular the minimum probability of at least one hidden change is $1-e^{-U}$. This conclusion uses the output path and the count inequality.

## Appendix O. Binary laws forcing heavy tails of hidden motion

A mixture of fast and slow chains can have an infinite mean number of jumps with no explosion. Such a mixture by itself says little about whether an alternative realization could do better. Here the distribution of a **binary** record forces a lower tail bound in every equilibrium jump realization. We give two related records. A small number of Fourier coordinates suffice for forcing the tail of the current exit rate. To force the number of actual jumps in a fixed time we also keep one angle marking changes of speed. Neither the speed nor this extra angle is observed.

**Theorem S.** Fix positive integers $l,m$, here local construction parameters, and $\alpha=l/(2m)$. There are symmetric binary targets of minimal dimensions

$$
             r_0=46+36lm,\qquad r_1=82+108lm .
 \qquad\text{(O1)}
$$

Both have exact equilibrium jump realizations, nonexplosive from stationarity and of finite exit rate at almost every state. For either target the exit rate $q$ at the current hidden state of every such realization obeys

$$
 \liminf_{u\to\infty}u^\alpha\Pr(q>u)\ \ge\ c_*>0
 \qquad\text{(O2)}
$$

with the respective explicit constants in O.4. A realization attains the limit. In particular the minimum possible mean activity is infinite for $\alpha\le1$.

For the second target and every $U>0$, there are constants $c_U,C_U>0$ such that for all sufficiently large integers $n$,

$$
 \begin{split}
   \Pr(N_U\ge n)&\ge c_U n^{-\alpha}
        &&\text{in every exact equilibrium jump realization},\\
   \liminf_j\Pr(N_U^{(j)}\ge n)&\ge c_U n^{-\alpha}
        &&\text{along any finite-machine approximation with }\delta_j\to0 .
 \end{split} \qquad\text{(O3)}
$$

Here the second line concerns sequences of finite machines, without any uniform hidden size bound. Each $n$ is fixed **before** passing to the limit. Use $\delta_j$ of Theorem R, with the grid of $2r_1-1$ consecutive binary observations at any fixed spacing. There is a single exact equilibrium realization attaining the upper bound $C_U n^{-\alpha}$, and a sequence of finite equilibrium approximations satisfying this bound uniformly in the sequence and converging in output path TV on every fixed interval. Thus for any $p>0$, uniform boundedness of $\mathbb E(N_U^{(j)})^p$ along some such sequence is possible exactly for $p<\alpha$. At and above the boundary every sequence with $\delta_j\to0$ has moments tending to infinity.

### O.1. Two motions on a torus

Use Haar probability on angles modulo $2\pi$. The variables are $x$, a vector $t=(t_1,\ldots,t_l)$ and, in the second version only, $\eta$. Let $a=0$ for the first version and $a=1$ for the second. Omit $\eta$ and all its terms if $a=0$. Put

```math
 b(t)=\frac{\sum_j(1-\cos t_j)^m}{l\,2^{m-1}},
 \qquad c(t)=1+2b(t),\qquad \bar c=\int c(t)\,dt .
```

Thus $0\le b\le2$ and $b$ vanishes only at the origin. Define an equilibrium generator $L$ by the following two moves.

- At rate $1/b(t)$ add $\pm\arccos(1-b(t))$ to $x$, with the signs equally likely.
- At rate $c(t)$ keep $x$, replace $t$ by an independent value with density $c(t')/\bar c$ and, if present, add $\pi$ to $\eta$.

The first flow is symmetric by translation and equal sign probabilities. The second is symmetric by the product of the $c$ factors and the half turn being its own inverse. Exclude the null set $t=0$ and its countable orbit under the translation below. The redraw rate is at most five, and between redraws the first rate stays finite and constant. This gives nonexplosion. The stationary measure and reversibility follow, for instance, by detailed balance of each finite-jump path with its reversal, summing over all counts.

Use

```math
 \mathcal K=\{0\}\cup\{k e_j:1\le j\le l,\ 1\le |k|\le m\},\quad
 z=e^{ix},\quad w=e^{2ix},\quad
 Y_{kq}=w e^{i(k\cdot t+q\eta)}\quad(k\in\mathcal K,\ -a\le q\le a).
```

Here $e_j$ are the coordinate vectors and $q$ in a frequency subscript is an integer. The real span of $1$, the two parts of $z$ and the two parts of every $Y_{kq}$ has dimension
$D_a=3+2(1+2lm)(1+2a)$. We have $Y_{00}=w$, $Lz=-z$ and

```math
 L(w e^{iq\eta} f(t))
     =w e^{iq\eta}\left[-5 f(t)+(-1)^q c(t)
                   \frac{\int cf\,dt}{\bar c}\right]
 \qquad\text{(O4)}
```

for $f$ in the span of the frequencies $\mathcal K$. The first move contributes decay $4-2b(t)$ at frequency two, which together with $c(t)$ gives five. The function $c$ belongs to that span. In particular $Lw=-(4-2b(t))w$ and $w$ need not be an eigenvector. The first move alone acts on each $x$ frequency by an exponential with the indicated bounded decay on our list, so the generator calculations hold in $L^2$ even for unbounded jump rates. The redraw operator is bounded. Equivalently, conditioning on its first attempt at a rate-five clock gives the bounded perturbation series. Thus this finite space is invariant under the actual semigroup. Here $`\|-L\|\le5`$ for $a=0$ and $`\|-L\|\le10`$ in either version, since $\int c^2/\bar c\le5$.

### O.2. Encoding the variables by two colours

Use four centres, numbered zero to three, carrying copies of the torus. Only at centre zero run the internal motion $L$. Join the four centres in a cycle with rates one each way, keeping the coordinates except along one edge, where a constant $\omega$ is added forwards and subtracted backwards. Choose $1$ and the entries of $\omega/(2\pi)$ rationally independent, for example the successive powers from zero through $l+1+a$ of $2^{1/(l+2+a)}$ including the initial one. Independence follows from Eisenstein's criterion at two. The integer translates are dense. Indeed the Cesàro averages of every nonconstant character under repeated translation vanish by a geometric sum, and trigonometric approximation gives Haar averages for every continuous function.

The leaves at centre zero correspond to nonnegative real functions. Put $H_j=Y_{e_j,0}$ and, if present, $V_1=Y_{0,1}$. Start with
$1-\Re z,(1-\Re z)^2,1-\Re H_j$ for all $j$ and $1-\Re V_1$ when present. For each remaining $Y_{kq}$ other than $w,H_j,V_1$ write the formal product

$$
        w^{1-\sum k_j-q}\prod_j H_j^{k_j}V_1^q
                       =\prod_b A_b^{n_b}.
$$

The second expression just names the factors and integer powers in the first, omitting the last factor for $a=0$. Add the leaf function

$$
           \left(\sum_b|n_b|\right)\sum_b|n_b|(1-\Re A_b)
                           -(1-\Re Y_{kq}).
 \qquad\text{(O5)}
$$

Indeed $|1-\prod A_b^{n_b}|\le\sum |n_b||1-A_b|$. Square, use weighted Cauchy–Schwarz and $|1-A_b|^2=2(1-\Re A_b)$. The integral of (O5) is $(\sum|n_b|)^2-1>0$ because the powers sum to one and the single-factor cases were excluded. Take a constant $B$ one larger than the sum of the individual upper bounds, using two for a single difference, four for the square and $2(\sum|n_b|)^2$ for (O5). Add one more leaf with the residual needed to make the sum $B$. There are $L_a=2+(1+2lm)(1+2a)$ leaves in total.

Each leaf is a single site. For function $f$ jump to it at rate $f/B$ and return at rate one with torus density $f/\int f$. The masses are $1/5$ at each centre with Haar conditional law and $\int f/(5B)$ at a leaf. The total rate to a **different place** is $R_v=3,2,2,2$ at the centres respectively and one at each leaf. Number the leaves after the centres in any fixed order. For each place $v$ put

$$
           d_v=4^{v+1},\qquad \lambda_v=d_v/(2R_v).
$$

Multiply the original clock at that place by $\lambda_v$, including the motion at zero. Attach a waiting copy of each place, entering it at rate $d_v/2$ and returning at rate one, preserving all coordinates and freezing them in the copy. Colour the cycle alternately and each leaf and waiting copy oppositely to its parent. Every change of place now changes colour. If $\rho_v$ were the original masses, the new masses before common normalization are $\rho_v/\lambda_v$ and $R_v\rho_v$ in the two respective copies. This verifies all flow symmetries. Write

$$
 P=\frac{1/(5\lambda_0)}{\sum_v\rho_v(1/\lambda_v+R_v)},\qquad
 \lambda=\lambda_0=2/3 .
$$

All rates other than the primary $x$ jumps have a common finite bound on their sum. Between these other jumps the primary rate is constant and finite, proving nonexplosion after the time changes too.

Keep the finite space of O.1 on each centre, constants at leaves and their copies on the waiting side. This space is invariant under colours and evolution, since the new couplings are bounded, the leaf functions are in the indicated span and translations preserve frequencies. With generator $Q$ on that space, the binary record has representation (1) of dimension $2(4D_a+L_a)=r_a$. We next show minimality and the consequences that hold in every realization.

### O.3. Recovering places, phases and their distribution

Write $L_c=\sum_i E_i Q E_i$ and $F=Q-L_c$ for the same-colour block and the cross-colour part on the proposed finite space. The switch operator $F$ is a limit of sums $h^{-1}E_i e^{hQ}E_j$ over distinct colours. The operator $e^{uL_c}$ is obtained by multiplying many short steps with the same colour required at every step, as in (3). Rational positive times suffice for these limits. Also

$$
 P_w=\lim_{u\to\infty} e^u e^{u L_c}
$$

is the projection to the waiting copies. Their decay is exactly one and every original place has decay at least four. On waiting constants $P_w F e^{uL_c}F P_w$ multiplies the component at $v$ by $(d_v/2)e^{-u d_v}$. For $u=1/d_v$ this multiplier is uniquely largest at $v$. Divide by that maximum and iterate on $P_w e$ to obtain the indicator $h_v$ of the waiting copy. Then $o_v=(2/d_v)F h_v$ is the original indicator. These operations preserve the rational word span and each is positive in the sense of a limit of nonnegative combinations of products of observation operators.

On the full space $A=F P_w F$ acts by $d_v/2$ on every original column at $v$ and by zero on waiting columns. Ordinary polynomial interpolation gives each original-place projection. Taking $F o_v$ for a leaf and restricting to centre zero supplies its function up to a positive factor. The first two leaves and the constant give $\Re z,\Re w$. The next leaves give $\Re H_j,\Re V_1$ when present, and (O5) then gives all remaining real parts. A circuit of the original centres using $F$ and place projections implements the translation, after dividing by its positive rate product. Every frequency has nonzero sine of its translation angle by rational independence. The translated real parts therefore supply all imaginary parts. Transfers along the cycle and $P_w F$ supply the other copies. This proves minimality.

For the lower bounds take either an exact equilibrium realization or any law in $\mathcal R$ of N.1 for this target. In both cases at rational times we have a stationary self-adjoint transition acting on $L^2$ and the given binary probabilities. The rational word vectors in the proposed space map isometrically by $J$ to the corresponding conditional columns in this realization. Indeed all their inner products follow by gluing a reversed past and a future at the same starting time. The map intertwines the letter projections and all rational-time transitions, sends $e$ to one and has bounded columns in supremum norm by finite spanning. We work only with these columns. Even for a law in $\mathcal R$ with infinitely many rational changes, there is no need to define generator products on the ambient space.

All operators obtained as limits of positive combinations above preserve the order $Ju\ge0$ by positivity of the actual transitions and closedness of the positive cone in $L^2$. Hence the images of $h_v,o_v$ are nonnegative, orthogonal and sum to one, so they are indicators of disjoint sets of the correct masses. The other columns have the required supports too. For a real column $f$ at original place $v$ with $L_c f=-\beta f$, we have $d_v\le\beta<4d_v$. At centre zero this uses $4+10\lambda<16$. From $|Jf|\le C$ apply $A^n$ and $e^{uL_c}$ in this order sense to get

$$
 (d_v/2)^n |Jf|\le C J A^n e,\qquad
 e^{-\beta u}|Jf|\le C J e^{u L_c}e .
$$

The first removes all waiting copies and the slower originals as $n\to\infty$. The second removes all faster originals as $u\to\infty$. An eigenbasis and the operation $P_w F$ give the assertion for all columns, including waiting copies. Thus place projections correspond to restriction to actual sets. This use of positivity does not require positivity of the interpolation polynomials.

On centre zero denote the images of $z,w,H_j,V_1,Y_{kq}$ by their capitalized or hatted versions. Their conditional second moments of absolute value are all one by isometry. The leaf inequalities hold pointwise almost everywhere after any integer number of translations, since the circuit and leaf extraction preserve positivity using the actual restrictions just proved. Intersect these countably many full-measure sets and use density and continuity in the translation parameters. From $1-\Re z$ at all rotations obtain $|Z|\le1$, hence $|Z|=1$. The square leaf is $3/2-2\Re z+\Re w/2$. Align $Z$ with one to get $\Re(\overline Z^2 W)\ge1$, hence $W=Z^2$ by the second moment. The individual difference leaves likewise force $|\widehat H_j|=1$ and $|\widehat V_1|=1$ when present. For (O5) we can align all $W,\widehat H_j,\widehat V_1$ with one at once. Its image then implies

```math
       \Re\left(\overline{\prod_b\widehat A_b^{n_b}}\,
                         \widehat Y_{kq}\right)\ge1 .
```

The second moment again forces equality of the complex variables. We have genuine angular coordinates given by $Z$, $\widehat H_j/W$ and, when present, $\widehat V_1/W$.

For clarity, the one-point distribution of the coordinates is also forced. On an oriented cycle edge $v\to v'$ the operator from columns at $v'$ to $v$ is the edge translation times the rate $\lambda_v$. It preserves the conditional $L^2$ norm after division by the rate. To see its effect on distributions, take the joint law at times $0,h$ restricted to this ordered place pair and normalize by its mass. In target columns the cross transition is $h$ times that edge operator plus $O(h^2)$. By boundedness after $J$, the first marginal tends in TV to the original conditional law at $v$, since the conditional probability of $v'$ is $h\lambda_v+O(h^2)$ there. The reverse edge gives the corresponding assertion at $v'$. Take the vector of all real and imaginary coordinates from $v'$ and its translated vector on $v$. The conditional cross inner product in the restricted joint law tends to the squared norm of the translated vector by the same expansion. The two second moments have this same limit, so the mean squared difference tends to zero. The marginal coordinate distributions therefore agree after translation. This works for all edges using the linear action on the coordinates even before identifying their pointwise products away from zero. A full circuit gives invariance on centre zero under $\omega$. By the character argument in O.2 the conditional angular law there must be Haar probability.

### O.4. Stationary exit rates

Begin in the original centre zero and use rational lag $h>0$. Let $I$ indicate that the endpoint is also there, $\theta$ the main angular increment and $Y=1-\cos\theta$. Give the increments arbitrary values when $I=0$. With expectation conditional on the full past at the initial time, the compression to this centre is $I_{\rm op}+h(\lambda L-4I_{\rm op})+O(h^2)$. Errors in its fixed bounded columns are uniform almost everywhere. Equations for $z,w$ in O.1 and
$Y^2=2(1-\cos\theta)-(1-\cos(2\theta))/2$ give

$$
 \mathbb E I=1-4h+O(h^2),\qquad
 \mathbb E IY=\lambda h+O(h^2),\qquad
 \mathbb E IY^2=\lambda b(t)h+O(h^2).
 \qquad\text{(O6)}
$$

In an exact jump realization with finite exits almost everywhere, condition now on the starting state. The probability of a second jump by $h$ is $o(h)$ at almost every fixed start by conditioning on the first destination and using bounded convergence of its probability of exiting within $h$. A destination in the exceptional set of infinite rates can be excluded, since visited states persist over a positive interval and stationarity excludes visits to null sets. Push the rate to other states within centre zero forward by $y=1-\cos\theta$ to get a measure $\nu$. Dividing (O6) by $h$ in the last two terms yields $`\int y\,d\nu=\lambda`$ and $`\int y^2\,d\nu=\lambda b(t)`$. Thus $`q\ge\nu\{y>0\}\ge\lambda/b(t)`$ by Cauchy–Schwarz.

As $v\downarrow0$ the Haar probability of $b(t)< v$ is asymptotic to $K_{lm} v^\alpha$, where

```math
 K_{lm}=\frac{(l\,2^{2m-1})^\alpha}{(2\pi)^l}
            \mathrm{vol}\{u\in\mathbb R^l:\sum_j|u_j|^{2m}<1\}.
```

Indeed $b$ is bounded away from zero off any neighbourhood of the origin, while near zero it is asymptotic to $`\sum|t_j|^{2m}/(l\,2^{2m-1})`$. Rescale by $v^{1/(2m)}$. This proves (O2) with $c_*=P K_{lm}\lambda^\alpha$. In the construction all rates except the main phase rate sum to a uniformly bounded quantity, so this constant is attained. Tail integration gives the threshold $p<\alpha$ for a finite $p$-th moment of $q$ in some realization. In particular for $\alpha\le1$ activity is infinite. The expectation of the number of jumps is $`U\int q\,d\pi`$ even when infinite, by integrating the conditional jump rate first with a bounded truncation on the starting rate and then by monotone convergence.

### O.5. Preventing immediate escape from high rates

Use the second version. The rate bound (O2) alone gives no assurance that a path stays long enough in the high-rate region to move many times. We give a lower bound on (N2) valid for **every** law in $\mathcal R$, without assuming a real-time jump version. This also handles approximation sequences even when their counts are not tight.

On a rational time grid inside $(0,U)$ take the same indicator and increments as in (O6). All estimates below are conditional on the past through the current grid time, assuming the original centre zero there. From (O6), discarding the terms with $Y\le\lambda h/2$ leaves at least $\lambda h/4$ in the first moment for small $h$. Thus

$$
 \Pr(I=1,\ Y>\lambda h/2)\ge c_1\frac{h}{b(t)+h}
 \qquad\text{(O7)}
$$

by Cauchy–Schwarz. Take $c_1\le1/2$. For the increments of the other angles use the weight

$$
 g=I\cos(2\theta)\frac{1+\cos\Delta\eta}{2}.
$$

Then, writing $g_-=\max(-g,0)$,

$$
 \mathbb E(1-g)=O(h),\qquad
 \mathbb E g_-=O(hb(t)+h^2),\qquad
 \mathbb E[g(e^{i\Delta t_j}-1)]=O(h^2).
 \qquad\text{(O8)}
$$

The first bound uses $Y_{0q}$ for $q=-1,0,1$. A negative cosine of twice the increment requires $Y\ge1-1/\sqrt2$, giving the second bound by (O6). For the third, multiply the indicator by the ratio of $Y_{kq}$ at the two endpoints and take the conditional mean. Subtract the corresponding expression at $k=0$. The constant and the $(-5\lambda-4)h$ terms cancel in (O4). The remaining first-order term is proportional to $(-1)^q$ with coefficient independent of $q$. The weights $1/4,1/2,1/4$ for $q=-1,0,1$ annihilate it and give $(1+\cos\Delta\eta)/2$ in the average. Use $k=e_j$ and the conjugate of the expression at $k=-e_j$ and average them to obtain the real cosine factor in $g$. This proves (O8).

For an auxiliary probability argument keep each step with probability $g_+=\max(g,0)$ after observing its endpoints, using independent uniforms. The chance of rejection at an active step conditional on its start is at most $Ch$ by (O8). A kept step remains at the same centre at its endpoint. Put $R(t)=\sum_j(1-\cos t_j)$. Finite-dimensional norm equivalence gives $c_2 R^m\le b\le C_2 R^m\le C R$ on the torus, with the final constant chosen for fixed $l,m$. Replacing $g$ by $g_+$ in the last estimate of (O8) costs at most $2\mathbb E g_-$. Hence

$$
           \mathbb E[g_+ R(t+\Delta t)]\le (1+Ch)R(t)+Ch^2.
 \qquad\text{(O9)}
$$

Indeed take the negative real part after multiplying the increment in (O8) by $e^{it_j}$ and sum.

Choose a fixed rational length $T< U$ small enough that $CT\le1/8$, and a rational starting time strictly inside $(0,U-T)$. For an integer threshold $n$ use $J=\lceil Kn\rceil$ steps of size $h=T/J$. Let $`R_*=(\varepsilon/n)^{1/m}`$. Start in the original centre zero with $`R\le\zeta R_*`$ and stop at the first rejected step or the first kept step ending above $`R_*`$, or after $`J`$ steps. Assign zero to the terminal value of $`R`$ on rejection and freeze it after crossing the boundary. Iterating (O9) gives expected final value at most $`e^{CT}(\zeta R_*+CTh)`$. Rejection has probability at most $1/8$, and the probability of crossing first is at most $e^{CT}(\zeta+CTh/R_*)$.

For clarity, choose the constants in this order. While still active the event in (O7) has conditional probability at least

$$
         p_n=\frac{c_1 h}{C_2\varepsilon/n+h},
        \qquad Jp_n\ge\frac{c_1 T n}{C_2\varepsilon+T/K}.
$$

First take $\varepsilon$ small, then $K$ large, so this lower bound exceeds $4n$. Choose $\zeta>0$ small enough and increase $K$ if necessary so the probability of crossing first is at most $1/8$, using $h/R_*\le T/(K\varepsilon^{1/m})$. All choices are independent of $n$.

Count a success for a true event in (O7) on each active step, including a possible stopping step, and a success on every subsequent step by convention. Conditional on the past each success probability is at least $p_n$. For their sum $S_J$,

$$
 \Pr(S_J< n)\le e^n\mathbb E e^{-S_J}
      \le\exp(n-(1-e^{-1})Jp_n)\le e^{-c_3 n}.
$$

Thus, conditional on the starting region, for large $n$ the probability of at least $n$ actual successes with neither rejection nor boundary crossing is at least $1/2$. Every actual success changes a coordinate of the conditional word vector and hence the rational state. The stationary mass of the starting region is at least a constant times $n^{-l/(2m)}$ since $R(t)\asymp|t|^2$ near zero and the conditional law is Haar. This proves $\Pr(\mathcal N_U\ge n)\ge c_U n^{-\alpha}$. For a jump realization the mapped count is at most the original count. For approximations first take a subsequence attaining the lower limit for the threshold in question and then apply (N3). This proves (O3) in full. For any fixed $M$ sum the bounds through $M$ weighted by $n^p-(n-1)^p$. Letting $M\to\infty$ gives divergence of the lower limiting moment for all $p\ge\alpha$, including the logarithmic boundary.

### O.6. Matching the count tail and approaching the law with finite states

For the explicit torus realization let $r$ locally denote the primary phase rate $\lambda/b(t)$ on original centre zero, zero elsewhere. Its tail is at most $C(1+v)^{-\alpha}$ at $v$. The other jump rates have bounded sum $C'$ and a primary jump preserves $r$. The probability of visiting $`G_v=\{r>v\}`$ in time $U$ is at most

$$
                   (1+C'U)\pi(G_v).
 \qquad\text{(O10)}
$$

Allow the initial mass and bound entries by their expectation. Equilibrium equates their stationary flow to the outward flow, bounded by $C'\pi(G_v)$. For $v=n/(4U)$ and $n$ large the total rate before entry is at most $n/(2U)$. Coupling up to entry to a Poisson clock at that rate bounds the probability of at least $n$ jumps without entry by the tail of a Poisson variable of mean $n/2$, exponentially small by the exponential moment bound. This proves the upper count estimate.

To keep the same polynomial upper bound **uniformly** on finite approximations, use an even number $M$ of equally spaced values on each circle. For each $t_j$ shift that grid by half a mesh, so it excludes zero. The $\eta$ grid is closed under the half turn. For $v_j=1-\cos(2\pi j/M)$, $1\le j\le M/2$, bracket $b(t)$ between adjacent $v_j$ and let $p_j$ be the linear interpolation weights with mean $b(t)$. At equality use that single point. Below $v_1$ take $p_1=1$. Use total rate $p_j/v_j$ for equally likely signs of the displacement $2\pi j/M$ before the place clock change. The decay at frequency one is exactly one. At frequency two it is $4-2\max(b(t),v_1)$, with uniform error $O(M^{-2})$. Moreover the primary rate after the time change satisfies

$$
                   r_M\le\frac{4\lambda}{\max(b(t),v_1)}
 \qquad\text{(O11)}
$$

since $v_{j+1}/v_j\le4$ by $v_j=2\sin^2(\pi j/M)$ and monotonic decrease of $\sin x/x$ up to $\pi/2$.

Use the same redraw and leaf formulas with grid averages. All fixed Fourier products used there have their exact integrals once $M$ is large, by summing roots of unity. On the translated edge interpolate in each coordinate between the two neighbouring grid shifts and take the transpose on the reverse edge. The interpolation is doubly stochastic on the grid and approximates every fixed Fourier column with uniform error $O(M^{-2})$ by the second derivative bound. The same place masses with uniform conditional grids give detailed balance for the entire finite chain.

Let $J_M$ evaluate the proposed finite representation on these grids. It preserves the unit, the pairing with the stationary mean and letter projections. The same-colour generator $L_{c,M}$ and cross-colour operator $F_M$ of the grid chain obey

```math
 \|L_{c,M}J_M-J_M L_c\|_{V\to\infty}
       +\|F_M J_M-J_M F\|_{V\to\infty}\le C M^{-2}
```

by the computations above, where $V$ is the target space. The killed semigroups are sup-norm contractions in physical coordinates. Integrating the first residual compares their actions on translated columns over time $u$ with error $C u M^{-2}$ on bounded intervals. The cross-colour parts have uniformly bounded row sums. Telescope products in (3) and pair with the stationary mean to bound the density error for $k$ switches by $C_U C^k(U+k)M^{-2}$. Summing the simplex integrals gives path TV error $O_U(M^{-2})$.

Finally the fraction of any half-shifted auxiliary grid within radius $u$ of zero is at most $C u$, since there are no points closer than $\pi/M$. The condition $b(t)< v$ requires every $|t_j|\le C v^{1/(2m)}$ using representatives in $[-\pi,\pi]$. Thus uniformly on these grids $\Pr(b(t)< v)\le C v^\alpha$. Equation (O11) and the argument of (O10) give the required uniform count tail. This proves Theorem S. $\square$

The marked version uses $O(M^{l+2})$ states. Its activity is at most $O(M^{2(1-\alpha)})$ for $\alpha<1$, $O(\log M)$ for $\alpha=1$ and $O(1)$ for $\alpha>1$, by integrating the uniform rate tail up to the cutoff $O(M^2)$ in (O11).

### O.7. Checking dimensions and the marker with rational coefficients

The routine **heavy_tails** takes $m=1$ and uses $l=1$ without and with the marker, then $l=2$ with it. The leaf order is the first two functions of O.2, the separate $H_j$ leaves and the optional $V_1$ leaf. For (O5) it visits $k=0$, then the positive coordinate vectors, then the negative ones in axis order, and for each $k$ takes $q$ in increasing order, skipping the excluded frequencies. It ends with the residual leaf.

Row reduction on the constant and the cosines gives ranks $5,11,17$ respectively. Translation supplies each of the nonconstant sine directions by O.2–O.3. There are respectively $5,11,17$ leaves, giving total dimensions $82,190,298$ and sufficient grid lengths $163,379,595$. With the above order the original centre-zero masses are $3538944/27906325$, $81067507712/639252122103$ and $604731395276800/4768563224977273$. The script also checks the product frequencies in (O5), the sum of the leaf functions and the balance of the waiting flows. In the marked cases $c=3-2\sum_j\cos t_j/l$. For $k=\pm e_j$ the script expands the difference of the redraw coefficients in (O8) by Fourier frequency, summing the three signed terms. Every coefficient vanishes exactly. The tail bounds themselves use the conditional inequalities and the stopping argument.
