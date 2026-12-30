# Replaying only the overlaps in chronological order

[Groups and costs](WINDOWS.md) · [Estimates for visits](VISITS.md) · [Lower bound](LOWER.md) · [Range theorem](PROOF.md)

For an old system $`A`$ of width $`B`$, any finite replacement $`Q`$, $`W>4B`$ and $`R>10W`$, put $`r=R-4W`$. We will prove

```math
 \begin{split}
 v(A)&\le \liminf_n M_R(A,n)+e,
 \\ v(A_{Q,W,R})&\le \liminf_n M_R(Q,n)+e,
 \\ e&=C_d\left(B^2/W+\sqrt{B/W}+\sqrt{W/R}\right).                   \qquad\text{(1)}
 \end{split}
```

Use $`P=A`$ in the first line and $`P=Q`$ in the second. The construction gives a path spelling the exact endpoint, including the terminal pointer.

## 1. A covering of the line and what to play

Set $`p=W-B`$. Choose all length-$`W`$ intervals $`J`$ with left endpoint in one residue class modulo $`p`$. Call them patches. Neighboring patches overlap in a strip of $`B`$ sites. These strips are disjoint. The interior of a patch is what remains after removing its left and right strips. Every set contained in an interval of $`B`$ sites that meets an interior is contained in its patch and meets no other interior.

Keep all original switches in the strips in chronological order. For each patch $`J`$ use its episodes at threshold **$`r`$**, as in [the cost definition](WINDOWS.md#4-interval-costs). At the first time of each such episode insert the following two words, consecutively, **before** any strip switch of that time.

1. Play a shortest path in $`J`$ for the $`P(J)`$ value of all switches in $`J`$ in the episode.
2. Play the inverse of the original subsequence on the two strips of $`J`$ in this episode, in reverse time order, using the original switch types.

Omit all other switches. In the second instruction the inverse means that the switch word is traversed backwards once, since each letter is its own inverse. Break ties between simultaneous insertions arbitrarily. Movements linking these instructions will be chosen below. During an insertion its time label is the original start time, regardless of its duration in the new path.

## 2. Verification in local records

First consider any individual old record for $`P`$ supported in at most $`B`$ consecutive sites. If it meets no interior, every insertion has trivial value there. The first part contributes exactly the original episode restricted to the record and the second cancels it. All relevant original switches were kept in the strips.

If it meets the interior of $`J`$, all its sites are in $`J`$. Every insertion for any other patch cancels internally in this record as above. The insertions for $`J`$ come at the starts of disjoint episodes. In this record each contributes the full desired episode followed by the inverse strip word, and then the retained chronological strip switches give that strip word back before the next episode. Every relevant original time is covered. This proves the first line's endpoint assertion. The argument works also after restricting the record to **any** set of sites, by the masks. It works on a time segment if the relevant episodes and insertions are wholly assigned to the segment with all their patch visits.

For the second line we must also preserve order in each free product, which does not follow just from checking each factor separately. Fix its three testing intervals $`I,I_-,I_+`$. Label original times by which of these intervals is within distance $`W`$ of the pointer, leaving other times blank. The neighborhoods are disjoint. Group nonblank times into maximal runs of one label, ignoring blanks. A patch meeting a testing interval $`T`$ meets no other testing interval. Every one of its visits has label $`T`$. Between the first and last visits of any one of its $`r`$-episodes the pointer cannot receive a different label. Indeed another testing interval is at distance at least $`R`$ from $`T`$, hence its $`W`$-neighborhood is at distance at least $`R-2W>r`$ from this patch. Such a visit would end the episode. In particular the insertion time and all patch visits in that episode belong to a single run of $`T`$.

Each run therefore receives the correct total in $`Q(T)`$ by the preceding local argument restricted to $`T`$ and that run. To make the restriction explicit, for any constituent local record on $`T`$ meeting an interior, its patch meets $`T`$, so all the relevant patch episodes stay within runs as just proved. Insertions of other patches vanish in that constituent record. Records using only strips have the same direct cancellation. Equality in all these restricted records gives equality in $`Q(T)`$. Insertions from patches disjoint from the testing intervals make no contribution. The runs are in the original order, so their products in the free product are correct, including any reductions across runs. This applies with masks as well.

## 3. Travel cost

Average over a uniformly chosen residue class independent of the original walk. The expected number $`H`$ of times before letters in strips is $`nB/p`$. For the moment keep the original positions at all these times, preceded by the starting site and followed by the terminal site. Write $`D_0`$ for the sum of successive absolute displacements in this list. Conditional on the residue class, these times, stopped at $`n`$ and padded by $`n`$ if necessary, are bounded stopping times of the line martingale. Orthogonality of successive stopped increments gives expected sum of squared displacements at most $`n`$. Hence

```math
                        \mathbb E D_0\le \sqrt{n(1+nB/p)}.
```

Link these positions by shortest segments, including all original strip switches at cost at most $`H`$.

To insert a pair of words, its time label is at a position in its patch. We can include these time labels in the list of positions before playing the insertions. Between successive strip times, and also in the initial and final gaps, the original walk stays, except for the endpoints, within a single interior if there are any intervening times. All positions in such a gap have diameter at most $`W+1`$. Adding each time label thus costs at most $`2(W+1)`$ extra travel. From that position we can go to the free start of the first word, go from its end to the second word, and return to the position, for at most $`3W`$ additional moves per insertion.

For the inverse strip word in a patch episode, visit all the original strip positions of that patch in the episode backwards, including times without a switch. Over all patches the number of these visits is at most $`2H`$. Movements between successive visits in the same strip cost at most $`B`$ each. A transition from one strip to the other in this list corresponds to consecutive visits in the **global** strip list. Indeed on the line one cannot visit any different strip in between without revisiting one of the two. Such a transition belongs to only one patch and episode. Thus the inverse words, including all their switches, cost at most $`2(B+1)H+D_0`$ in total, apart from the linking costs already counted.

Averaging over the residue class gives $`\mathbb E N_r/p`$ insertions in expectation and expected total first-word cost $`nW M_r(P,n)/p`$. Thus the expected distance divided by $`n`$ is at most

```math
 \frac Wp M_r(P,n)+C\left(
            \frac{(B+1)B}{p}+\sqrt{\frac1n+\frac Bp}
                        +\frac{W\mathbb E N_r}{np}\right).
```

Use [the start count](VISITS.md#1-counting-starts), $`M_r\le1`$ and $`W/p=1+B/p`$. To replace $`r`$ by $`R`$, apply [the threshold estimate](VISITS.md#2-moving-the-threshold), in two increments of $`2W`$ if needed. Taking the liminf proves (1). $`\square`$
