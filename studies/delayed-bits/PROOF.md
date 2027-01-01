# Definitions and argument

For endpoint probabilities p after n steps, divide log of the sum of p^α by n(1−α) and take the limit. Subadditivity follows by grouping products of independent endpoints and using concavity for 0<α<1.

[Tree sections, compression and endpoint counting](tree-pulses.md) supply the walk and its symmetric version. [Weighted entropy and iteration](tree-pulses-delay.md) replace the single recursive bit by a finite register. The check uses rational upper bounds on the root and counts runs directly.

Swap the names of the two branches at every vertex. With d_i=B(e_{r−1−i}) the sections are (1,d_{i+1}) until the last vector, with sections (A,d_0). This is the recursion in [Šunić, equation (8)](https://arxiv.org/pdf/math/0608488#page=7).
