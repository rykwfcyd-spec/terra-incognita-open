# The price of a regular dwell time, for any number of hidden states

**日本語要約**：外から二つの記号だけが見える機械で、一方の記号にとどまる時間をそろえるには、散逸が必要です。平均と分散を指定したときの最小の散逸を、隠れた状態の数ごとに一変数の式で求めました。どんな結線の機械もこの値を下回れず、一本の環がちょうど達成します。状態数を制限しない場合の下限は、同じ式が別の人の証明として2026年12月25日に公開されており、新しい部分は状態数ごとの式と構成に限られます。証明の全文は[日本語](proofs/dwell-precision.md)です。専門家の確認は受けていません。

## Setting

A stationary finite Markov chain in continuous time shows letter A or B. For letter C, let v be the variance of a complete stay divided by the squared mean, and n the number of hidden states available. Let Λ be the entropy production per change of letter. Stays may be correlated and the wiring is free.

## Result

A letter with v ≥ 1 or with no prescribed variance adds no cost (v > 1 needs two states). For v < 1 put h = (1−v)/(1+v), k = n−1 and

    W(r) = 2h·r² / (r² − h),        cost(r) = k·r·artanh( W(r) / (k·r) ).

If some letter has v < 1, and every such letter has v > 1/n, the least Λ is

    minimum over 0 < r < 1 of   2r·artanh r + cost_A(r) + cost_B(r),

taken where r² > h and W < k·r. If a letter has v ≤ 1/n and v < 1, no machine with finite dissipation exists. Without a limit on the number of states, cost(r) is replaced by W(r); this value is approached and not reached.

Here r measures how one-sided the flow across the changes of letter is. The minimum is reached by a ring in which each letter with v < 1 occupies one line of states.

**Two consequences.** For one letter with unlimited states, Λ = 1/v + 2·log(1/v) + log 2 + o(1) as v → 0. For n states near the limit v → 1/n,

    v − 1/n ~ [2(n+1)/n²]·[n(n−1)/2]^(2/(n+1))·exp(−2Λ/(n+1)).

For n = 2 the constant is 3/2, below the 2^(2/3) in formula S51 of [Skinner and Dunkel](https://arxiv.org/abs/2105.08681). An explicit three-state ring shows that 3/2 can be reached.

## Why it works

The mean remaining time in the current letter is a function x on the hidden states. Its equations tie the variance to the flows: a small variance needs x to fall along a net internal flow. Split that net flow into paths from entry to exit. The total sent is at most r and each path has at most n−1 steps. Convexity of artanh then gives the cost, and equal steps in a ring give equality.

## What the script checks

`python studies/dwell-variance/check.py`

- Optimal rings for five prescriptions, with their means, variances and cost measured from the generator.
- Random chains of up to eight states, none of which falls below the formula.
- The three-state ring with constant 3/2.

Separately, a numerical optimisation over all rates of fully connected chains with 2 or 3 states for A and 1 or 2 for B reached the formula to six digits in five cases. It is not included because it needs SciPy.

## Prior work

- [Skinner and Dunkel](https://arxiv.org/abs/2105.08681) introduced the question and treated it by numerical optimisation and asymptotics.
- [Pietzonka and Coghi](https://arxiv.org/abs/2305.15392) give sharp formulas of the same form for the times between counted events.
- [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/7388) published, on 25 December 2026, a lower bound whose internal part equals 2W(r) per visit. For one letter and unlimited states the lower bound is the same. Qian's version also uses the initial density of the stay and is then stronger. Our note was written the day before and without knowledge of it, but was not public.
- The boundary part 4r·artanh r per visit also appears in an [anonymous preprint](https://zenodo.org/records/23721621) of October 2026.

What we did not find elsewhere, in a limited search, is the formula for a fixed number of states, the rings that reach it, and the joint statement for both letters.
