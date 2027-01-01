# Can three earthquake catalogues locate a shift in detection time?

<!-- summary:start -->
**In short.** Three overlapping earthquake lists can fit both a fixed morning decline in detection and one that moves an hour with daylight saving time. Even the true total number of events on each side of the clock change can agree. A sharp bound gives the fraction all three lists must miss for a specified shift.

`self-checked` · `proof` · `computation` · `data` · `partly known` · [Weather, earthquakes and other data](../../README.md#weather-earthquakes-and-other-data) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

## Same totals, different clocks

Does the morning decline in detection move one hour earlier in standard time during daylight saving time? Three catalogues alone leave both answers possible. The original field question requires independent confirmation of small earthquakes. Its timing remains unresolved. The following identification analysis uses the observed frequencies as target means, after inspecting the catalogue discrepancies.

In each half-hour cell write $S$ for the ordinary catalogue count and $U$ for the matched union. Take the seven nonempty membership patterns as independent Poisson counts with their observed means. For any ordinary detection fraction $0<p\le S/U$, append an independent invisible count with mean $S/p-U$. Conversely every nonnegative invisible mean satisfies that bound. All visible distributions stay fixed. This is the missing cell in [capture–recapture](https://pubs.usgs.gov/publication/5224356), with no assumption of independent capture by the three lists.

Number the sixteen bins from zero. Put $g(i)=1-0.2\min(1,\max(0,(i-5)/8))$. The first model uses $rg(i)$ on both sides. Keep that standard-season curve in the second model and use $r(g(i+2)+a)$ on the summer side. With summer counts $S_i$, choose $a$ by

$$
\sum_i S_i/(g(i+2)+a)=\sum_i S_i/g(i).
$$

The left side decreases continuously from at least the target at zero to at most the target at $0.05$ because each two-bin decrease is at most that large. Set $r$ to the smallest cell cap divided by its corresponding unscaled probability, minimizing over both models and seasons within each transition. This preserves both totals and the absolute drop. The additive adjustment changes the relative drop.

For a curve let $A,B,C$ be means of the first three, middle ten and last three bins. Measure the advance by the summer minus standard change in $5((A+C)/2-B)$ divided by the common drop $A-C$. The two-bin shift replaces two high values in the middle sum by two low ones. The additive adjustment cancels, giving exactly one hour versus zero. The largest relative change in any true bin mean is below four percent in both comparisons. The common missing fractions are about $0.13958$ in spring and $0.20504$ in autumn.

## A sharp omission budget

Now require a common nonincreasing profile with **no** level adjustment, translated by $d$ half hours in summer. For side $s=0,1$ map bin $i$ to $j=\min(13,\max(2+d,i+sd))$. This fixes flat ends. Require a drop of at least one fifth of the initial level. For each profile position take the smallest $S/U$ mapped there, then take successive prefix minima. Finally cap the last value at four fifths of the first.

Every admissible profile lies below these values by monotonicity and the endpoint requirement. The resulting profile satisfies all constraints, so it minimizes $\sum S/p$ and hence the invisible fraction $1-\sum U/\sum(S/p)$. For shifts of zero, half, one and one and a half hours respectively, minimum fractions rounded to five places are

* Spring — 0.08812, 0.09162, 0.09768, 0.10594.
* Autumn — 0.11493, 0.14252, 0.15198, 0.16129.

These are deterministic compatibility thresholds under the stated shape restrictions. Sampling uncertainty and errors in linking events would change the inputs.

## Which events enter?

Use 2008–2017 weekdays up to 56 days either side of the March and November changes, from 02:00 through 09:59 Pacific standard time throughout. Require California coordinates, magnitude at least zero and below two, depth at least three kilometres and distance at least five kilometres from catalogued quarry blasts. Each source is filtered on its own coordinates. The spring union has 54523 entries including 9022 ordinary matches. Autumn has 47075 including 7602.

Match [QTM](https://doi.org/10.1126/science.aaw6888) to the [ordinary catalogue](https://service.scedc.caltech.edu/ftp/catalogs/SCEC_DC/) by event identifier. Link [White et al.](https://doi.org/10.17632/7ywkdx7c62.1) to ordinary events greedily by increasing sum of squared time and horizontal distance differences normalized by two seconds and eight kilometres, requiring both limits. Use the same rule for unlinked White and QTM entries. Keep one origin per event in QTM, White, ordinary priority order. Consequently an ordinary match can fall outside the ordinary-only filter.

Run `python extract.py DIRECTORY` on the [source snapshots](inputs.csv). In [counts.csv](counts.csv) rows advance by bin, then standard to summer, then spring to autumn. Columns are masks one through seven with ordinary, QTM and White worth four, two and one.

## Power with a complete event list

Even revealing every eligible earthquake leaves [limited power to detect a shift in both seasons](oracle.md). In the fixed independent recording experiment, the optimum at five percent size lies between 36.03% and 36.11%.
