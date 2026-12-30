# A fixed number of predictions can force an arbitrarily large chain

<!-- summary:start -->
**In short.** A lamp switches between two colors. At any cut in its record, 158 possible hidden causes suffice to explain the link between past and future. Yet every equilibrium machine making the record must contain the same chain of states, and the chain can be as large as desired.

`self-checked` · `proof` · `computation` · `partly known` · [Laws, hidden states and energy](../../README.md#laws-hidden-states-and-energy) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

[Proof and sources](PROOF.md) · [Offline calculation](check.py)

Can one tell how large a hidden mechanism has to be by measuring how much information passes from past to future? Even a fixed number of independent predictions can require every equilibrium machine to contain the **same** arbitrarily large chain.

## One cut and a moving mechanism

Take any positive integer $`m`$. The lamp in [Theorem A](PROOF.md#1-what-is-forced) has a red and a blue setting. Its hidden mechanism is a connected continuous-time chain with $`158m`$ states. Time reversal leaves every state in place and preserves the stationary law.

Choose a time at which to divide the record. At that cut **158** possible causes suffice to make past and future independent given the cause. The same mixture works for any number of observations on either side. Its size is minimal.

Now require a machine to keep running. Give it any hidden state space, even a continuous one. If it is in equilibrium and matches the joint distribution of **315 consecutive readings** at one known positive spacing, its hidden states split into $`158m`$ classes with the original transition law. The conditional probabilities of future classes depend only on the present class even if one knows the entire hidden state. This is a Markov factor. One observed string of colors gives only a single draw from the required distribution.

## What an exit remembers

On a square, each circuit advances a pointer by one mark on a dial of $`15m`$ marks. Special exits remember the third or fifth power of the angle on the unit circle. This leaves only three or five possible marks when the pointer returns. The first few trigonometric functions suffice to fix the probabilities of those marks. Each site also has its own waiting copy. Waiting times let two colors distinguish the layers of the construction.

The [proof](PROOF.md#6-how-an-angle-becomes-a-point-of-the-grid) recovers the pointer in every matching machine. A nonnegative exit rate vanishes at two adjacent marks. Going round the square moves those zeros around the dial. Each pair of zeros gives two equations for neighboring powers of the angle. This is how the powers that appear in the linear predictions are forced to describe one and the same pointer.

## The unique smallest machine may still be absent

Add one place that forgets the entire pointer position, plus its waiting copy. With 30 marks the **318-state** minimum is unique. All equilibrium machines even have the same distribution of predictions. Yet one can split that place in two and make a **319-state** machine with the same record at all times. The two copies lead to a particular mark at rates **1/2 and 1/6**. No partition recovers the minimum chain. [Theorem B](PROOF.md#what-survives-a-split) proves the obstruction for every $`m\ge2`$.

[Theorem C](PROOF.md#3-when-a-finite-common-factor-exists) explains the distinction. Suppose the distribution of predictions is unique and has finite support. From each point list the differences in predictions to all possible neighbors. A finite Markov factor common to every equilibrium realization exists exactly when the differences at each point are linearly independent. A dependence lets one split just that point.

## Evidence and scope

Run **python -B check.py** in this folder. The script reconstructs all rates of an earlier seven-site example by rational arithmetic. It also checks the ranks and outgoing directions in three polygon sizes and constructs the split in the reset case. The [mathematical argument](PROOF.md#8-checks-and-prior-work) gives the results for all sizes and distinguishes them from earlier examples requiring many states. It assumes a deterministic color, a stationary start, and continuous-time equilibrium in the sense of a strongly continuous self-adjoint Markov semigroup.
