# Predictions, written before any of these runs (2026-12-23)

Setting as in `window-memory`, but player 1 weights the last W1 moves with a symmetric window k (offset 0 is its centre). Player 2 keeps a flat window W2. P = W1 + W2 + 2, h = P/4.

## Derivation

The winning wave of the longer window has four sign changes per P, spaced h apart. Shift the n-th sign change by a small time d(n). Player 2 passes the shift on unchanged, because no second sign change lies in its half-window. Player 1's weighted sum crosses zero with slope proportional to a = 2k(h) − k(0), and the shift it returns gives

    a·d(n) = k(h)·[d(n−1) + d(n−3)] − k(0)·d(n−2).

The characteristic polynomial is (z − 1)·(a z² + (a − k(h)) z + k(h)). The product of the last two roots is k(h)/a. So, given a > 0:

- k(h) > k(0): shifts die out. The wave is stable.
- k(h) = k(0): shifts neither grow nor die (a flat window).
- k(h) < k(0): shifts grow. The wave is unstable although it exists while 2k(h) > k(0).

Only the weights at the centre and at distance h matter near the wave.

## Predictions

1. **Local bumps.** W1 = 111, W2 = 43, h = 39. Raise 13 weights by 30%: (a) around the centre, (b) around both ±39, (c) around both ±19. After small shifts of the sign changes, (a) loses the wave in at least 90% of trials, (b) and (c) keep it in at least 90%.
2. **Random windows.** For random smooth symmetric positive windows with |k(h)/k(0) − 1| > 0.1 the rule "the filtered wave keeps one sign per half-wave, and k(h) > k(0)" predicts whether the wave survives, with at least 90% correct in each of the two classes.
3. **Trapezoids.** Survival after shifts ends near edge b = (W1+1)/2 − h = 17, while the undisturbed wave exists up to b = 33 when P is divisible by 4. The boundary 23 reported in `kernel-sign-rule` is then an effect of P = 154 not being divisible by 4.
4. **Random starts.** With a window rising linearly from 1 at the centre to 2 at the ends, 111 beats 43 from random starts more often than with a flat window. With the reverse (2 at the centre, 1 at the ends) it wins in less than 10% of games.
5. **Noise.** With 1% random moves, the rising window keeps a mean payoff above +0.05.

Any failure is reported as such.

# Addendum, written after the first run and before the second (2026-12-23)

First run: predictions 3, 4 and 5 held. In 1, the centre bump lost the wave in 85% of trials, not 90%. In 2, the stable class was 100% correct (685 windows), the other class 86.4%, not 90%. **Predictions 1 and 2 therefore failed as written.**

New explanation, formed after seeing this: moves happen at whole time steps, so small shifts can be rounded away before they grow. If so, windows three times longer (W1 = 333, W2 = 129, h = 116, shapes and shifts stretched by three) must do better with nothing else changed. Prediction: at least 95% of centre bumps lose the wave, the class "not stable" is at least 93% correct, and the stable class stays at 90% or more. If the errors stay near 14%, the explanation is wrong.

# Second addendum, written before the third run (2026-12-23)

Second run: centre bumps lost the wave in 99% of trials (held), the stable class was 99.6% correct (held), the class "not stable" 91.1%, not 93% (**failed**). Looking at the survivors: 52 of 54 no longer had equal spacing. They had settled into other waves with four sign changes per period and the same payoff. The derivation is only about the evenly spaced wave, and the first criterion could not tell the two apart.

New criterion: at the end every run is within 5% of h. New sizes never used before: W1 = 215, W2 = 95 (P = 312, h = 78), new random windows, new seed.

6. Evenly spaced wave: kept for at least 95% of windows in the stable class, and for at most 5% in the class "wave exists, k(h) < k(0)".
7. Who wins, one game per window from random starts, seats split: in the stable class the longer memory wins at least 60 percentage points more often than in the other two classes together.

# Third addendum, written before the last run (2026-12-23)

Third run: 7 held (77.4% against 16.1%, a gap of 61 points). In 6 the stable class held (99.3%), but the even wave was also kept for 14.3% of the unstable class, not at most 5% (**failed**).

Last test of the rounding explanation: the same sizes times three (645 and 285, h = 233), shifts times three, 500 new windows. Prediction: the 14.3% falls to at most 5%. No further run will be added to rescue the rule.

# Fourth addendum: the circle itself (2026-12-23)

Last run: 2.9% (138 windows), the stable class 99.6%. **Held.**

A different question, written before its run. Give *both* players a rising window (weight 1 at the centre, 2 at the ends), or both a falling one (2 at the centre, 1 at the ends). Flat windows sit exactly on the border k(h) = k(0). Off the border the circle 41 > 65 > 111 > 41 should break: with rising windows the longer memory wins all three matches on average, with falling windows the shorter one does.

# Fifth addendum: which triples form a circle (2026-12-23)

Result of the fourth: with falling windows the circle broke as predicted. With rising windows it did **not** break (**failed**); it became clearer. Being on the border is not the cause.

An exploratory scan (memory 41 against 18 longer ones, 200 games each) then showed: with flat windows the longer memory wins on average only when the ratio (W1+1)/(W2+1) is between about 2.25 and 3. The upper end is exact for the wave with two cycles, whose payoff to the longer memory is (3 − ratio)/(1 + ratio). The lower end is measured: below it most random starts fall into the wave with one cycle, which favours the shorter memory.

So a < b < c should form a circle when b/a and c/b are below 2.25 and c/a is between 2.25 and 3. Prediction for flat windows of lengths not used before, by the sign of the mean payoff:

- 101, 165, 271 (ratios 1.63, 1.64, 2.67): circle.
- 101, 145, 209 (1.43, 1.44, 2.06): no circle, the shorter memory wins all three.
- 101, 183, 331 (1.80, 1.80, 3.25): no circle, the shorter memory wins all three.
- 151, 251, 401 (1.66, 1.60, 2.64): circle.
