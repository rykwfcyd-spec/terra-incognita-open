# Memory lengths that beat each other in a circle

<!-- summary:start -->
**In short.** Two players learn a simple guessing game by the same rule and differ only in how many past moves they count. On average 41 beats 65, 65 beats 111, and 111 beats 41. If 1% of the moves are random, the mean payoff of 111 against 41 falls close to zero.

`self-checked` · `computation` · `no match found` · [Games, ratings and schedules](../../README.md#games-ratings-and-schedules) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![With no random moves, 41 beats 65, 65 beats 111 and 111 beats 41 on average. Arrows run from winner to loser.](figure.svg)

## Setting

Two players repeat matching pennies. Player 1 wants equal moves, player 2 wants different ones. Each counts the opponent's last W1 (or W2) moves with equal weight and plays the best reply to the majority. Both windows are odd, so ties do not occur. Moves are +1 and −1, and the payoff of player 1 is the product.

## Results

`python studies/window-memory/check.py` prints these numbers (seed fixed, seats split equally, second half of 40(W1+W2) steps).

| Match | Games won | Mean payoff (standard error) |
|---|---|---|
| 41 vs 65 | 96.7% | +0.198 (0.004) |
| 65 vs 111 | 86.9% | +0.161 (0.008) |
| 111 vs 41 | 93.3% | +0.055 (0.004) |

The circle remains with windows three times longer (123, 195, 333).

Mean payoff reflects the size and direction of each result. Its sign need not agree with which player wins more trials. For 111 vs 41 when each move is replaced by a coin flip with some probability:

| Probability | 0.1% | 0.3% | 1% | 5% |
|---|---|---|---|---|
| Mean payoff | +0.057 | +0.027 | +0.001 | −0.204 |

With triangular instead of flat windows, 111 loses every game to 41 (mean −0.454).

## Exact orbits

**Statement.** Let W1 and W2 be odd, P = W1 + W2 + 2 and d = (W2 + 1)/2. Let u be a ±1 sequence of period P with sum zero over a period and every run at least d + 1 long (runs counted around the circle). Put v(t) = −u(t − d). Then the pair (u, v) reproduces itself under the learning rule. If u changes sign 2K times per period, the mean payoff of player 1 is (2K(W2 + 1) − P)/P. Such u exist exactly for 1 ≤ K ≤ P/(W2 + 3).

**Proof.**

1. *Player 2.* The window u(t−1), …, u(t−W2) is centred at t − d and has radius d − 1. The run containing the centre has at least d + 1 members, so at least d of the 2d − 1 entries equal u(t − d). The majority is u(t − d), and player 2 answers −u(t − d) = v(t).
2. *Player 1.* v also sums to zero over a period. The sum of v(t−1), …, v(t−W1) is therefore minus the sum of the remaining W2 + 2 values v(t), …, v(t + W2 + 1), which equals the sum of u(t − d), …, u(t + d). This window is centred at t with radius d, and at least d + 1 of its 2d + 1 entries equal u(t). Player 1 plays u(t).
3. *Payoff.* u(t)v(t) = −u(t)u(t − d), which is +1 exactly when u changed sign an odd number of times in the last d steps. Runs are longer than d, so each sign change gives d such times: 2Kd in all. The sum is 2·2Kd − P = 2K(W2 + 1) − P.
4. *Existence.* 2K runs of length at least d + 1 need 2K(d + 1) = K(W2 + 3) ≤ P. Conversely, P/2 is an integer and can be split into K runs for each sign. ∎

For K = 1 the shorter window wins. For 111 against 41, K = 2 gives +14/154 ≈ +0.091, so the longer window wins.

## What the statement does not say

- Other orbits exist. Following every starting history for windows 9 and 5 gives one more orbit, of period 4 and payoff 0; for 9 and 7 one more, of period 6 and payoff −1/3.
- It does not explain why random starts mostly reach the K = 2 orbit for 111 against 41. That part is numerical. [window-shape-rule](../window-shape-rule/) explains when the wave is stable and which lengths form a circle.
- The circle is about averages over random starts, not about every game.

## Prior work

In fictitious play, longer memory makes convergence more likely, and with finite memory matching pennies does not converge ([Pangallo et al.](https://arxiv.org/abs/1701.09043)). Unequal memory has been studied for learners with unequal memory in zero-sum games ([Fujimoto et al.](https://arxiv.org/abs/2305.13619)), for short and long memories in rock-paper-scissors populations ([Burridge](https://arxiv.org/abs/1507.00471)) and in the prisoner's dilemma ([Lipowski et al.](https://arxiv.org/abs/0804.0742)). [Nakata](https://arxiv.org/abs/2207.13615) treats higher-frequency periodic solutions with a flat delay window.

No match was found for a circle among memory lengths.
