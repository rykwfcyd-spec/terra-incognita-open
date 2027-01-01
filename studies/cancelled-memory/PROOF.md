# Distance to the best first-order law

Use the [model and notation](README.md) of the article. Constants may depend on $k,\rho$ and the lower bound for $B$. Write $Q$ for independent fair binomial counts and $P_j$ for the elementary symmetric sum of degree $j$ in one column of signs divided by $\sqrt{\binom Nj}$. These are functions of the count. Orthogonality of distinct sign monomials makes them an orthonormal basis under the one-time marginal.

## The leading coefficients

For a word $v$ of positive degrees let $c_v$ be the expectation under $P$ of the corresponding product of polynomials at consecutive times. Zero degrees separate independent runs, so these coefficients determine the density against $Q$. Use the following weights, zero elsewhere. Exponents on letters denote repetition.

* $w_{1^j}=N^{1-j/2}M_j$ for $k\le j<2k$.
* $w_{1^{2k}}=N^{1-k}(M_{2k}-B)$.
* $w_{1^u 2^{k-u}1^u}=-N^{1-k}2^{(k-u)/2}B$ for $1\le u<k$.
* $w_{2^k}=-N^{1-k}2^{k/2}B/2$.

Their squared sum is $s^2$ by the geometric sum. We prove $\sum_v(c_v-w_v)^2=o(s^2)$.

For fixed length $l$, form $F_i(z)=E\prod_{t=1}^l(1+z_t X_{it})$. The coefficient of $z^v$ in $\prod_i F_i$ divided by $\prod_t\sqrt{\binom N{v_t}}$ is $c_v$. Expand $\sum_i\log F_i(y/\sqrt N)$ through degree $2k$. Each series starts in degree $k$. A monomial with a gap vanishes in the logarithm by independence across the gap. Single runs give the $M_j$ terms. Subtracting half the square of the degree $k$ part subtracts $B$ for adjacent runs, and gives the negative terms for overlapping runs, with half weight for identical runs. Multiplication by $\sqrt{\prod_t v_t!}$ gives exactly the weights above and their translates.

On a fixed small polydisc in $z$ every logarithm is uniformly bounded since $|F_i-1|\le(1+\max|z_t|)^l-1$. Put $R=N^{1/(8(2k+1))}$. On $|y_t|\le R$ the tail is $O_l(N(R/\sqrt N)^{2k+1})=o(s)$ since $s\gtrsim N^{1-k}$. The retained part is $O_l(R^{2k}s)$ with square $o(s)$ since $s=O(N^{1-k/2})$. Exponentiation thus leaves a uniform error $o(s)$ beyond the constant and retained terms. Cauchy's estimate gives coefficient errors $o(s)R^{-J}$ at total degree $J$. Conversion to the count basis costs at most $J^{J/2}$ by $\binom Nj\ge(N/j)^j$. Up to any fixed multiple of $\log N$ these squared errors sum to $o(s^2)$ since there are at most $(J+1)^l$ words per degree. At bounded degrees the factorial conversion above has relative error $O_k(1/N)$.

## Uniform control of long words

Let $\Pi_i$ project onto constants. On the tensor product take $T_j$ to be the sum of products using $C_i$ on a subset of size $j$ and $\Pi_i$ elsewhere, divided by $\sqrt{\binom Nj}$. Then $c_v=\langle1,\prod_t T_{v_t}1\rangle$. Distinct subsets are Hilbert–Schmidt orthogonal by $\mu_{i1}=0$, giving $\|T_j\|\le\rho^j$. This controls the remaining fixed-length degrees by a geometric tail with sufficiently large logarithmic cutoff.

Decompose input and output by the sets of nonconstant factors, of sizes $p,q$ with intersection size $h$. Only the union can carry the $C_i$ factors, hence $j=p+q-h$. Each block between sets has norm at most $1/\sqrt{\binom Nj}$. The product of maximum row and column sums of block norms bounds the squared norm between the size layers by

$$
\binom ph\binom{N-p}{q-h}\binom qh\binom{N-q}{p-h}/\binom Nj
\le C^j(j/N)^h
$$

for $j\le c\log N$. Indeed the falling factorials of $N$ cost at most $2N^{-h}$ and the remaining ratio is bounded by $2^{2j}3^j h!$ using the two binomials and the multinomial with parts $p-h,q-h,h$. Removing all $h>0$ blocks therefore changes each small-degree operator by at most $N^{-1/3}$ for small fixed $c$, summing at most $(j+1)^2$ layers.

Any three consecutive remaining positive-degree operators multiply to zero. One of the two intermediate nonconstant sets must be nonempty since the middle degree is positive. A coordinate there is constant on either side, giving $\langle1,C_i^2 1\rangle=0$. Consequently $\sum_{i,j,r\ge1}\|T_iT_jT_r\|^2=O(N^{-\eta})$ for some $\eta>0$, by expansion for small degrees and the geometric bound otherwise. Grouping disjoint triples bounds the squared sum at length $l$ by $C(CN^{-\eta})^{\lfloor l/3\rfloor}$. The entire tail beyond a sufficiently large fixed length is $o(s^2)$.

## Path likelihood

Counting placements of $m$ runs separated by at least one zero gives at most $T^m/m!$ choices for specified ordered words. Parseval gives

$$
D(P\Vert Q)\le\log E_Q[(dP/dQ)^2]\le T\sum_v c_v^2.
$$

This and Pinsker give the upper order bound. For $Ts^2\to b^2$ strictly positive and finite, replace $c$ by $w$ in the density to obtain $L_T$. Telescoping products and squaring gives squared error bounded by $\sum_{m\ge1}(T^m/m!)m^2 o(s^2)(Cs^2)^{m-1}=o(1)$.

Let $X_{tv}$ be the polynomial product for word $v$ ending at $t$, zero if it does not fit, and $W_t=\sum_v w_v X_{tv}$. Partition by the last run to obtain

$$
L_t=L_{t-1}+\sum_v w_v X_{tv}L_{t-|v|-1},\qquad L_t=1\quad(t\le0).
$$

With probability tending to one under $Q$, all standardized counts are $O(\sqrt{\log T})$ by a binomial tail bound. Each summand before the likelihood factor is then bounded by $\epsilon=C_k s(1+\log T)^k$. Induction in the recurrence gives successive ratios within $2m_0\epsilon$ of one, where $m_0$ is the fixed number of words, since products of at most $2k$ such inverse ratios tend uniformly to one. Expanding these inverses and the logarithm gives

$$
\log L_T=\sum_t(W_t-W_t^2/2)
-\sum_{t,v}w_vX_{tv}\sum_{j=1}^{|v|}W_{t-j}+O(T\epsilon^3).
$$

Set earlier scores to zero. Orthogonality makes the double sum centered and $E\sum W_t^2\to b^2$. Both quadratic terms have variance $O(Ts^4)$ by finite dependence and uniformly bounded fixed moments of standardized binomials. The linear sum tends to a centered normal of variance $b^2$. Indeed blocks of length $\lfloor T^{1/4}\rfloor$ separated by $2k+1$ discarded terms are independent, discarded variance vanishes and the sum of block fourth moments is $O(T^{7/4}s^4)=o(1)$. Thus $E_Q(1-L_T)_+$ tends to $2\Phi(b/2)-1$ by normal integration and uniform integrability from the squared bound.

## Lower bounds against changing transition rules

Let $R_t$ predict count $t$ from count $t-1$. Clip $P_1,P_2$ at fixed levels $\pm D$ and subtract their marginal means, giving $f_1,f_2$. In each leading word replace all factors by these functions. Center the prefix product conditionally on the penultimate count under $P$, obtaining $A_{tv}$. Adjacent counts are independent, so this centering leaves the expectation with the final factor unchanged. On any fixed window the density equals one plus translated leading terms with $o(s)$ error in quadratic mean by the coefficient result and run factorization. Hence the product expectation is $w_v+O(s e_D)+o(s)$ with $e_D\to0$ by uniform moment bounds.

Choose a word with $|w_v|\gtrsim s$ and large fixed $D$. For its final function $f$, let $Z_t$ be the full past prediction under $P$. Boundedness of the prefix gives $E|Z_t|\gtrsim s$ for every fitting window. The entropy chain rule and Pinsker give $\sum E Z_t^2=O(Ts^2)$. A conditionally independent copy given the previous count has conditional mean zero, as does $Z_t$ given that count. By Jensen the expected absolute copy difference is at least $E|Z_t|$. Truncating at $Ls$ loses at most the second moment divided by $Ls$. Summing, taking $L$ large and using the triangle inequality via $R_tf$ therefore gives $\sum E\min(|Z_t-R_tf|,Ls)\gtrsim Ts$ since at least $T/(2k)$ windows fit.

Multiply $f(K_t)-R_tf$ by the predictable sign of this difference times $\min(1,Ls/|Z_t-R_tf|)$, using zero at equality. The sum is a martingale under the competitor. Under $P$ its drift is the truncated absolute difference and its martingale part has variance $O(T)$. When $\sqrt T s\le1$, stop at absolute level $H\sqrt T$. The probability of stopping under $P$ is $O((H-L)^{-2})$ by the maximal inequality. Lost expected drift is at most this probability times $LTs$. For large $H$ the bounded stopped sum gives TV at least a constant times $\sqrt T s$. Longer records contain a prefix at this scale. If $Ts^2\to\infty$, use instead $\sum A_{tv}(f(K_t)-R_tf)$, oriented to have mean at least $cTs$ under $P$. Its variance is $O(T)$ under either law by finite dependence or martingale orthogonality. This gives separation.

## The boundary against all competitors

Take a subsequence with $w_v/s\to d_v$. If mean row TV from the binomial marginal, averaged over times and binomial previous counts, stays positive, separation follows by summing row-maximizing indicators minus their competitor predictions. This has zero competitor mean, true mean of order $T$ by adjacent independence and variance $O(T)$ under each law. Thus assume mean row TV vanishes.

On complete windows sum

$$
U_t=\sum_v (w_v/s) A_{tv}\,[f_{v_{\rm last}}(K_t)-R_t f_{v_{\rm last}}]
$$

and divide by $\sqrt T$. Under $P$ both centering corrections have zero mean and vanishing average second moment. For the prefix conditioning this follows from fixed-window convergence to independence and boundedness, for the prediction from row TV. Finite dependence makes their normalized sums negligible. Write $h_1(G)=G,h_2(G)=(G^2-1)/\sqrt2$ for standard normal $G$ and $F_j$ for the centered clipped version. By parity, centering and the fixed-window expansion, the limiting mean and variance are

$$
m_D=b\sum_v d_v^2\prod_{j\in v}E(F_jh_j),\qquad
V_D=\sum_v d_v^2\prod_{j\in v}E(F_j^2),
$$

with letters counted with multiplicity. Distinct translated words have limiting covariance zero. The same independent-block argument gives a normal limit.

Under the competitor the increments are martingale differences. Their predictable variance sum after normalization, evaluated along true paths, tends to $V_D$ in probability. Replacing each row by the binomial law costs vanishing mean error by row TV, removing prefix centering costs vanishing mean error as above, and the remaining bounded local average concentrates by finite dependence.

For fixed $\eta>0$ stop before that predictable sum would exceed $V_D+\eta$, and add independent centered normal noise of variance equal to the shortfall. Under the competitor split this noise into $T$ equal-variance increments. The martingale central limit theorem applies since the total predictable variance is fixed and bounded original increments after scaling and Gaussian tails give Lindeberg. Under $P$ stopping has vanishing probability and added variance tends to $\eta$. Cutting at $m_D/2$ gives a TV lower bound $2\Phi(m_D/(2\sqrt{V_D+\eta}))-1$ since this randomized statistic uses the same rule under both laws. Let $\eta$ decrease to zero and $D$ grow to infinity. Then $m_D\to b$ and $V_D\to1$, proving the matching limit on every subsequence.
