# How many three-day delays can change the conclusion?

## Two ways of grouping the records

Use the three periods before 1 January 1989, from that date through 30 April 1992, and from 1 May 1992 onward. The dates follow the changes from [two Saturdays off per month](https://www.shugiin.go.jp/Internet/itdb_housei.nsf/html/houritsu/11319881213091.htm) to [all Saturdays off](https://laws.e-gov.go.jp/law/363AC0000000091). Use the calendar date of confirmation. No three-day shift in these records crosses a period boundary.

An alternative groups the seasons printed in the source into 1953–1988, 1989–1992 and 1993–2025. Ishigaki's date in the 1989 column is 27 December 1988. Seven reports in May 1992 fall on the other side of the second boundary when grouped by calendar date. The regression always uses the season column.

In each period suppose that the counts of the seven weekdays of **actual flowering** differ by at most one. This is a sensitivity assumption. Allow a delay of zero, one or two days, and permit up to $`K`$ reports with a delay of three days. Each assignment attaining a bound also permits confirmation of absence on the second preceding ordinary weekday. A flower can open later on the day of that visit.

## Exact bounds on the slope change

Let $`n_y`$ be the number of reports in season $`y`$. The correction in days per decade from subtracting a delay $`d_i`$ in season $`y`$ is $`c_i d_i`$, where

```math
c_i=\frac{-10(y-1989)}{n_y\sum_{t=1953}^{2025}(t-1989)^2}.
```

Write $`j(i,d)`$ for the combination of period and weekday after a shift of $`d`$ days. For a period of size $`n`$ the weekday counts lie between $`l_j=\lfloor n/7\rfloor`$ and $`u_j=\lceil n/7\rceil`$. Take $`s=-1`$ for faster advance and $`s=1`$ for slower advance. For any real prices $`p_j`$ and $`\tau\ge0`$,

```math
s\sum_i c_i d_i
 \le\sum_i\max_{d=0,1,2,3}
 (s c_i d-p_{j(i,d)}-\tau 1_{\{d=3\}})
 +\sum_j\max(l_jp_j,u_jp_j)+K\tau.
```

The maximum covers each chosen delay. The last two terms cover the subtracted prices by the count limits. This bound includes even schedules that violate the extra inspection requirement. Equality for a schedule that obeys that requirement proves optimality under both sets of constraints.

The [calendar](balance-dates.json) and [season](balance-seasons.json) certificates give one delay digit per report, ordered by season then by station row in the source. Weekdays run from Monday to Sunday within each period. Divide the integer prices and penalty by the scale times the sum of squares in the formula for $`c_i`$ times the least common multiple of the $`n_y`$. [The script](check.py) verifies all twelve equalities by integer arithmetic.

Using calendar dates, the most negative corrections for $`K=0,2,3`$ are −0.39940591, −0.40021447 and −0.40061343. The largest corrections for $`K=0,5,6`$ are +0.39856917, +0.40005503 and +0.40034180. The original interval has half-width 0.40026745. By season, the negative endpoints for $`K=0,2,3`$ are −0.39917186, −0.39999105 and −0.40039533. The positive endpoints for $`K=0,7,8`$ are +0.39819719, +0.40024044 and +0.40050555.

To bound the half-width independently of quantile rounding, put $`x=t/\sqrt{71}`$. The upper 97.5th percentile solves

```math
\int_0^x(1+z^2)^{-36}\,dz
 =\frac{19}{40}\frac{\pi\binom{70}{35}}{4^{35}}.
```

The terms of the integrated binomial series decrease in magnitude here, since successive absolute ratios are at most $`12x^2<1`$. Ending at indices 28 and 29 brackets the integral. With the exact regression variance the half-width lies between 0.40026744 and 0.40026746.

## A change at one station

For the calendar grouping, in the three-report schedule assign two days to 12 April 1988 at Fukui and zero to 7 April 1953 there. Swapping just those delays moves the correction from −0.40061343 to −0.40017979. In the six-report schedule assign zero days to 20 April 1988 at Nagano and two to 7 April 1954 there. Swapping them moves the correction from +0.40034180 to +0.39992897.

In each pair the station, period, month, confirmation weekday and pattern of working days from three days before to one day after confirmation agree. The swaps preserve the frequencies of delays and flowering weekdays within these groups, and leave every three-day delay in place. Both adjusted slopes move back inside the original interval. The missing information is which year had which delay. A dated absence entry in the [JMA observation ledger](https://www.data.jma.go.jp/sakura/data/shishin.pdf#page=18) can distinguish those assignments.
