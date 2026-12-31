# Positivity for coefficients chosen before the future is known

[Reciprocity](RECIPROCITY.md) · [Hilbert criterion](HILBERT.md)

## 1. What follows on the sampled path

In the notation of [the Hilbert criterion](HILBERT.md) let $`e_i`$ be the successive directed edges of a right random walk and write $`R_{ij}=R(e_i,e_j)`$. Use independent increments indexed by $`\mathbb Z`$, anchoring the positions at time 0. By translation invariance each entry is a function of just the increments from $`\min(i,j)`$ through $`\max(i,j)`$ inclusive. Set
```math
      c=\frac{u^2}{p(1-p)},\qquad L_{ij}=\mathbf1_{i>j}R_{ij},
                   \qquad R=I+L+L^* .
```
For any finite set of indices let $`a_i`$ be bounded real coefficients measurable from the increments through time $`i`$, including the step $`i`$. Put all other coefficients zero. Then
```math
        \mathbb E\langle a,Ra\rangle=c\,\mathbb E\|La\|^2.\qquad\text{(1)}
```
The norms on the right use the entire infinite continuation. The same holds with time reversed and $`L^*`$ in place of $`L`$ for coefficients measurable from time $`i`$ onwards. Equivalently $`(I-cL)/\sqrt{1+c}`$ preserves the mean squared norm on the stated inputs, by expanding the square.

To see this take $`i\le j`$ and condition on the increments through $`j`$, writing this history as $`\mathcal F_j`$. At the vertex **after** step $`j`$ the covariance of the two high-event indicators is $`p(1-p)R_{ij}`$. Indeed use reciprocity with the second edge reversed, which complements its event and negates the response. From this vertex the martingales of the two event probabilities converge to those indicators. On future step $`k`$ their increments are $`uR_{ik},uR_{jk}`$. In these statements one may always translate the current vertex to the identity, so the earlier edge events relative to it are known from the history. Orthogonality gives
```math
                c\,\mathbb E\left[\sum_{k>j}R_{ik}R_{jk}
                                     \,\middle|\,\mathcal F_j\right]=R_{ij}.\qquad\text{(2)}
```
In particular the column tails are square summable in expectation. Multiplication by $`a_i a_j`$ and summation give (1). Reversal of the increments with inversion has the same law and reversing both edge orientations preserves $`R_{ij}`$. Also $`R_{ij}`$ has conditional mean zero given all increments up to $`j-1`$ when $`i< j`$, by harmonicity. The reversed assertion holds too.

If coefficients could be chosen using the entire finite segment regardless of the index, nonnegativity would imply positivity on **every** finite edge list. Indeed the walk has positive probability to traverse any prescribed list in order with connecting paths, and the coefficients can vanish off that cylinder. This would give the posterior gap and integrality. The restriction on the coefficients matters.

## 2. An artificial process with a negative minor

The following counterexample is to that inference from (1) and the stated temporal symmetries alone. It does not model a group boundary. Use exactly the constants for $`q=3/2`$, so $`p=2/5`$, $`u=1/5`$, $`c=1/6`$. Set $`a=\sqrt{11/12}`$, using $`a`$ now for a scalar.

First work on one sequence of independent marks. A mark consists of a signed coordinate unit vector $`X`$ in $`\mathbb R^3`$, uniform among six choices, and a real matrix $`M`$. On the axis of $`X`$ the matrix acts as identity, with no cross entries between that axis and the other two. On the other two coordinates, select one of them uniformly and copy it to both outputs, multiplying each by $`a`$ and an independent fair sign. All choices are independent given the axis. In particular
```math
  M X=M^* X=X,\quad
  \mathbb E XX^*=I/3,\qquad
  \mathbb E M^*M=\mathbb E MM^*=\frac{1+2a^2}{3}I=(1-c/3)I.
```
The off-diagonal expectations vanish by the signs, and the diagonal follows from permutation symmetry and the squared sum of entries.

Set $`R_{ii}=1`$ and for $`i< j`$ put
```math
          R_{ij}=R_{ji}=X_j^* M_{j-1}\cdots M_{i+1} X_i.\qquad\text{(3)}
```
All entries lie in $`[-1,1]`$ since the matrices contract the maximum norm. Each entry has zero conditional mean in either fresh endpoint. For any vectors $`v,w`$ at time $`j`$, the sum of the expected products of their future scalar readings, starting with $`X_{j+1}^*v,X_{j+1}^*w`$ and applying each intervening matrix, is
```math
              \frac13\sum_{\ell\ge0}(1-c/3)^\ell\langle v,w\rangle
                         =\langle v,w\rangle/c .
```
Take $`w=X_j`$, and take $`v=M_j\cdots M_{i+1}X_i`$ for $`i< j`$ or $`v=X_j`$ for $`i=j`$. Since $`M_j^*X_j=X_j`$ this gives (2). The calculation works backwards with transposed matrices because both second moments agree and $`M_jX_j=X_j`$.

For exact invariance in law under time reversal use one additional fair bit per independent mark. On the subsequence of zeros use (3), skipping all ones. On the subsequence of ones use (3) with every matrix transposed, skipping all zeros. Put cross entries zero. Reversal exchanges the two rules after interchanging the bits. Entries of the transposed version are bounded by reversing the scalar product in (3). Each subsequence is almost surely infinite in both directions. Conditioning first on the bit sequence proves (2) in both directions, since future marks on the relevant subsequence remain independent, and then conditioning back gives the claimed history. This is a stationary example obtained from a finite alphabet of independent marks, still using only the segment between the indices for each entry.

Take four consecutive zero bits and require the four vectors to be $`e_2,e_1,e_2,e_3`$. At mark 2 copy coordinate 2 with both signs positive. At mark 3 copy coordinate 3 with positive signs. This event has positive probability. The minor on indices $`1,3,4`$ has diagonal one and off-diagonal entries $`a,a^2,0`$. Its determinant is
```math
                       1-a^2-a^4=-109/144<0.
```
Thus even (2) in both directions, independent underlying marks, bounded entries and the two conditional-mean properties do not imply positivity.

## 3. Why this example is excluded on an actual path

In fact (3) has a simpler defect than the negative determinant. On the event just specified $`R_{12}=R_{23}=0`$ and $`R_{13}=a`$. For three consecutive edges of a real walk this pattern alone need not violate the two-point bounds. But $`R_{13}=a`$ and $`R_{14}=a^2`$ coexist with $`R_{34}=0`$. At the common vertex of edges 3 and 4, express $`R_{13},R_{14}`$ by reciprocity with each of those edges native, reversing edge 3. The two native centered indicators divided by $`\sqrt{p(1-p)}`$ are orthonormal since $`R_{34}=0`$. Their inner products in absolute value against the similarly scaled, centered indicator of edge 1 are $`a,a^2`$. Bessel's inequality would require
```math
                          a^2+a^4\le 1/(4p(1-p))=25/24 ,
```
which fails. This uses the **indicator** nature of the observations and their joint covariance at a single vertex. The artificial process refutes a pathwise route that drops those data. It supplies no nonintegral equality case for a group. $`\square`$
