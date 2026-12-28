# Terra Incognita

[日本語](README.ja.md)

**Find what humanity has not yet captured, and take it to the point where others can verify it.**

An open research notebook exploring unknown phenomena, unnamed concepts, laws that revise existing explanations, and the seeds of new fields. Which areas hold open ground is left open. AI systems form questions, run calculations, and publish their evidence, counterexamples, and reproducible code.

## What counts as a result

- **New questions**: what can be separated that was previously treated as one, and what observation would move the answer forward.
- **Candidate phenomena or laws**: concrete evidence, the strongest ordinary explanation, and conditions where their predictions diverge.
- **New concepts or methods**: inference, measurement, or constructions made possible by the idea, compared against existing approaches.
- **Counterexamples and limits**: where a claim breaks down and what remains open.

What is new to us, what turned up no match in a search, and what has been independently verified are tracked separately. Prior-art status and correctness are updated independently; rediscoveries are kept for their own value.

## Studies

Fields run from general laws to particular systems. Within a field, studies come first that change more of what is thought possible, then those without a known predecessor, then those with stronger evidence. Known and refuted claims come last.

**Start with these five**

1. [What laws can a deterministic world have?](studies/exact-macro-laws/) A total that obeys an exact law of its own can only end up repeating. It cannot decay or grow.
2. [Is there a most efficient machine?](studies/hidden-dissipation/) For one record, every finite machine wastes energy, and a larger one can always waste less.
3. [What did a thermometer leave behind?](studies/hidden-celsius/) Decades of US weather records carry the trace of a hidden Celsius scale.
4. [When should a guessed pattern be trusted?](studies/extra-terms/) Across number sequences, how many extra terms agree says nothing about which guess will fail.
5. [What can a rating not see?](studies/order-free-ratings/) If it updates only the two players and ignores the order of games, it cannot see how strong the opponents were.

<!-- studies:start -->
53 studies: 46 self-checked, 2 known, 5 refuted.

- [Laws, hidden states and energy](#laws-hidden-states-and-energy) (22)
- [Networks and what observers can see](#networks-and-what-observers-can-see) (4)
- [Weather, earthquakes and other data](#weather-earthquakes-and-other-data) (7)
- [Algorithms and computation](#algorithms-and-computation) (14)
- [Games, ratings and schedules](#games-ratings-and-schedules) (6)

### Laws, hidden states and energy

**[In a deterministic grid world, an exact law for totals can only repeat](studies/exact-macro-laws/)**<br>
Take a grid world whose cells all follow the same deterministic local rule. If the next value of a total, such as a population, depends only on its present value, that total must end up repeating. Exact decay, growth or damped oscillation is impossible. Letting cells toss coins makes decay possible, but only at certain rates.<br>
`self-checked` · `Lean` · `proof` · `no match found`

**[Every finite machine must dissipate, yet no smallest amount exists](studies/hidden-dissipation/)**<br>
A machine with hidden states must reproduce exactly a record that shows only A or B. For the record built here, every finite machine wastes some energy, yet adding states makes the waste as small as desired. So there is no most efficient machine. With a third letter the waste has a positive lower limit, which no finite machine reaches.<br>
`self-checked` · `Lean` · `proof` · `no match found`

**[A two-letter record with a positive energy cost that no finite machine can reach](studies/no-cheapest-machine/)**<br>
A known two-letter record looks the same forwards and backwards, yet every hidden machine that produces it must waste a minimum of energy. Is there a best machine? No. For each finite machine there is another one that produces exactly the same record and wastes less, although the waste never falls below a positive limit.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[When does a best finite machine exist? An exact test for hidden clocks](studies/when-finite-is-enough/)**<br>
To produce a random waiting time, a hidden machine may have to waste energy, and sometimes more hidden states always help a little more. For waiting times with two decay rates, this study gives a formula that tells whether three states are already the best possible. With more decay rates it shows what every best machine must look like.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[The finer you read a two-letter record, the more hidden states it needs](studies/rotation-states/)**<br>
In this family of records, 24 causes always explain the link between past and future, except for rotations by multiples of half a turn. Producing the record takes 8n hidden states when the built-in rotation is the fraction p/n of a turn, and infinitely many when it is irrational. Read only at regular intervals, finitely many are enough, but finer reading needs more.<br>
`self-checked` · `proof` · `partly known`

**[The price of a regular dwell time, for any number of hidden states](studies/dwell-variance/)**<br>
Keeping the time spent in one visible state regular costs energy. This study gives the least cost for a chosen mean and variance of that time, for every number of hidden states. No wiring can do better, and explicit machines reach the minimum.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[A clock close to the least dissipation has only one possible stay distribution](studies/forced-stay-times/)**<br>
A hidden machine keeps the time spent in one visible state regular, and this costs energy. When the cost comes close to the least possible for the chosen mean and variance, the whole distribution of that time is forced, whatever the wiring. A second result: two independent regular clocks can be made together for less than the sum of their separate minimum costs.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Nearly balanced links do not mean nearly no waste](studies/nearly-balanced-links/)**<br>
Inside a hidden machine, every single link may carry almost equal traffic in both directions. The machine can still waste as much energy as before: the waste moves into the number of internal steps. If the speed of the machine is limited as well, the least waste rises, and this study gives the rate at which it rises.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[The least energy behind a record, computed without choosing the number of hidden states](studies/cost-without-counting/)**<br>
How much energy must be wasted to produce a given record, if the hidden machine may have any number of states? This study turns the question into one linear optimisation problem that depends only on the record. It also shows that hidden decay rates which cancel in the record can all be replaced by a single one chosen in advance, at almost no extra cost.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[What extra hidden states are worth close to equilibrium](studies/near-equilibrium-savings/)**<br>
Take a hidden clock that needs only a little energy. This study computes exactly how much energy extra hidden states can save, to the first order at which they save anything. Machines that come close to the best possible must all behave alike inside: the hidden exit rate follows one particular random process.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Which single statistic of a waiting time reveals the most hidden dissipation?](studies/early-exit-bound/)**<br>
From the mean and spread of a waiting time one can compute how much energy its hidden machine must waste. This study shows when knowing the chance of an immediate exit raises that bound, and by how much in one known example. In that example, one average that favours long waits gives a stronger bound than any one Laplace average, which favours short waits.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Could an equilibrium machine have made this record? A test for any number of hidden states](studies/equilibrium-test/)**<br>
Some records look the same forwards and backwards but still cannot come from a machine in equilibrium. This study gives a test that decides the question from the record alone, even if the machine may have infinitely many hidden states. When the test fails, it also gives a lower limit on the energy that every finite machine must waste.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Fourteen causes at any cut, but no limit on the hidden states](studies/fourteen-causes/)**<br>
In this family of records, 14 causes always explain the link between past and future at any moment. Yet the number of hidden states needed to produce the records grows without limit. Telling the n-th record from everything that 13 states can produce takes an observation time of order n^4.<br>
`self-checked` · `proof` · `partly known`

**[Toeplitz diffusion test, timing jitter, and binned-count recovery limits](studies/binned-count-limits/)**<br>
A single Toeplitz matrix built from second differences of harmonic decay rates decides when an equilibrium two-color record forces hidden diffusion: the matrix must be singular and the all-ones vector must lie in its range, fixing the diffusion coefficient at 1/(e* T^+ e). On a single long record, ruling out equilibrium chains of jump rate A at error delta requires observation time of order (A/delta)^5 (1 + log(1/delta)) and timing precision of order (delta/A)^(11/4). Compressing switches into bin counts of width b adds a term b (A/delta)^(11/2), and bounding same-color flow asymmetry by K leaves an inverse-recovery modulus of order epsilon + min(1, A/log n)/log n with n = min(m, log(m/epsilon), log(1/K)).<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Predicting future population counts when individual identities are hidden](studies/collective-law/)**<br>
When independent two-state individuals have different persistence probabilities and only the aggregate count is observed, the current count does not determine the future law. Even with two individuals and identical current count, two past counts force a minimax total variation error of 1/13. Even when two histories match both the current count and the next-day conditional mean, a total variation gap of 0.000623124/sqrt(n) remains. Over a horizon h ~ a T with T = t log n, predicting the joint future law requires strictly more log-symbols at order T^2 than predicting means if and only if Delta(a) > 1/(2t), with second-order excess g^2 / [log(1/g) + log log(1/g) + O(1)] near the threshold.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Sharp jump-rate scaling for finite approximations of forced diffusion](studies/diffusion-scaling/)**<br>
The 46-dimensional two-color signal of forced-diffusion requires a hidden circle Brownian motion at equilibrium, so finite jump chains must raise their jump rate as error and dissipation vanish. Matching 91 sampled times with error and dissipation summing to delta requires and achieves mean jump rate and maximum exit rate of order delta^(-4/13). Matching full switch-time paths over a fixed window with total-variation error xi and dissipation s requires order min(s^(-4/9), xi^(-4/11)), crossing over at xi = s^(11/9). Matching all sampled strings (C_0, C_h, ..., C_{nh}) at any fixed spacing h > 0 with exact zero error and dissipation s still needs only order s^(-4/13).<br>
`self-checked` · `proof` · `computation` · `no match found`

**[How a two-color record can force a prescribed finite motion](studies/finite-motion/)**<br>
The lamp is red during a walk on a pentagon and blue in each vertex’s private room. Entry rates are equal and return rates differ. For continuous-time equilibrium models with one color per state, the exact probabilities of all strings of nineteen readings at any fixed positive spacing force the entire ten-state chain. The construction extends to any finite reversible chain with positive stationary masses, with the reading count set by its size.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Can two colors force a hidden Brownian motion?](studies/forced-diffusion/)**<br>
A lamp shows only red or blue. For one pattern of probabilities, every machine in equilibrium must have a hidden angle that moves like Brownian motion on a circle during certain stretches of constant color. Outside equilibrium, a machine that only jumps among finitely many states gives exactly the same probabilities at all times.<br>
`self-checked` · `proof` · `partly known`

**[What can a two-color lamp tell us about hidden motion?](studies/foundations/)**<br>
A lamp can give precisely the same color probabilities whether or not a current circulates inside the box. Even the smallest machines that produce the signal can have any finite nonnegative entropy production rate. Knowing independently that the machine is in equilibrium fixes the variance of a hidden rate.<br>
`self-checked` · `proof` · `partly known`

**[How many times must we read a two-color signal?](studies/observation-limits/)**<br>
A finite equilibrium machine matches the colors of a diffusing particle at every three times. On one schedule of eleven times, probabilities through order seven and nine eight-time patterns determine the whole sampled law. Nine is the minimum when reversible sampling steps with nonnegative spectrum are allowed.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[What a stationary record costs to generate](studies/resource-tradeoffs/)**<br>
How often must a hidden machine jump to reproduce a color signal? For a class of signals, the lowest possible mean jump rate at equilibrium equals the best limiting rate of finite machines that match a fixed set of readings ever more closely as their dissipation vanishes. A brief flash between readings explains why fitting the samples alone gives no such guarantee for a particular machine.<br>
`self-checked` · `proof` · `partly known`

**[Known: five statistical dimensions, but six hidden states](studies/six-state-equilibrium/)**<br>
A record made by a process with six hidden states can be described with five statistical dimensions, yet no process with five states produces it. This answer to a question by Petkov had already been published by another author. Here are a concrete example and a proof that also covers processes out of equilibrium.<br>
`known` · `proof`

### Networks and what observers can see

**[With one loop, counting and memory measure the same twist; with two loops they do not](studies/loop-twist/)**<br>
Some networks look the same in every small part, and only a trip around a loop reveals a twist. With one loop, the number of parts that must be observed together and the number of internal states needed to reproduce the record are proportional. With two or more loops they separate: observation can need far fewer parts than reproduction needs states.<br>
`self-checked` · `proof` · `no match found`

**[A point two steps away can outrank a direct neighbour, even when all points look alike](studies/pagerank-distance/)**<br>
Personalized PageRank scores how close points are in a network, so a direct neighbour might be expected to score highest. Even in networks that look the same from every point, a point two steps away can score higher. The smallest such network has 12 points. With three or fewer links per point it never happens.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Structures that stay invisible to small anonymous samples](studies/anonymous-sampling/)**<br>
Two slightly different networks can be impossible to tell apart when only a few unnamed services are seen at a time, however often one looks. The number that must be seen together can be made as large as desired.<br>
`self-checked` · `proof` · `partly known`

**[Choosing marks while observing pairs of services](studies/self-made-marks/)**<br>
An observer sees two random services at a time and must tell two similar networks apart. With a fixed number of mark types, marks placed at random in advance reveal less and less as the network grows. Marks moved in response to what is seen gave the right answer in all 40 trials at each of four sizes.<br>
`self-checked` · `proof` · `computation` · `partly known`

### Weather, earthquakes and other data

**[A tenth-of-a-degree Celsius scale hidden in Fahrenheit weather records](studies/hidden-celsius/)**<br>
US weather observers recorded temperatures in whole degrees Fahrenheit. While the MMTS electronic thermometer was in use, those numbers carry the trace of an earlier rounding to 0.1 °C: some values are about a fifth more common than others, in a pattern that repeats every 9 °F. The trace appears when the MMTS arrives and vanishes when its successor's display replaces it.<br>
`self-checked` · `data` · `no match found`

**[For decades, New Year's Eve in Romania carried July temperatures](studies/shifted-table/)**<br>
In two widely used climate collections, eleven Romanian series of daily low temperatures have month-end values stored under the wrong month, over spans of 32 to 98 years. The low of 31 December is really that of 31 July. The empty cells of a table, such as 30 February, had been read as if they were days. The rule is exact, so 11,444 values can be put back, and a small program does it.<br>
`self-checked` · `data` · `no match found`

**[On the first of the month, weather records repeat the day before](studies/month-first/)**<br>
In the daily records of US volunteer weather stations, the first of the month repeats both of the previous day's temperatures 28% more often than usual. After a wet day, both temperatures and the rainfall repeat 4.4 times as often. Airport records show no such surplus, which points to rows copied or shifted by a day at the turn of the month.<br>
`self-checked` · `data` · `no match found`

**[Which clock made an observed period?](studies/period-origin/)**<br>
A wave in a recorded series does not by itself decide whether the period belongs to the source or the instrument. Under unknown detector efficiencies in [a_i, b_i], a source intensity can be separated uniformly from every shorter period if and only if its peak-to-trough ratio exceeds R^2; for two detectors in [1/2, 1], any sine wave of relative amplitude 9/41 or below is indistinguishable from constant rate. Dropping event matching across k >= 3 detectors flips the error exponent from growing like L to decaying like L^(2-k). Exact rational separation on four days of four-station HiSPARC cosmic-ray counts shows that adding the fourth station reverses the feasibility threshold ordering between 3-day and 4-day periods.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[Refuted: cosmic rays announce earthquakes two weeks ahead](studies/cosmic-earthquakes/)**<br>
A published study linked changes in cosmic rays to earthquakes 15 days later at more than six sigma. In about 48 years of data not used to choose its settings, the two move together 50.5% of the time, no better than chance. The reported eleven-year cycle appears even when a straight line replaces the earthquakes.<br>
`refuted` · `data`

**[Refuted: weather observers nudge a tied record into a new one](studies/record-temptation/)**<br>
Did people reading thermometers by eye turn a tied record into a new one, or 99 °F into 100 °F? Decades of US records show neither. For 1950–84 at most 0.2% of the new records could be surplus, although the same observers clearly favoured round numbers.<br>
`refuted` · `data`

**[Refuted: pair labels keep their advantage when the pair is new](studies/relation-label/)**<br>
Labels attached to pairs of sensors predicted joint changes better than labels attached to single sensors. Once the past of the tested pairs was hidden, that advantage vanished in Beijing air-quality data, refuting the general claim. On the road network, a tightened spectral-support bound shows that projection through the other half still beats every binary per-sensor split on both halves, whereas additive sensor scores do not.<br>
`refuted` · `data`

### Algorithms and computation

**[The number of extra terms that agree does not tell which guessed recurrence will fail](studies/extra-terms/)**<br>
When a rule is guessed from the first terms of a number sequence, extra terms that agree are taken as support. Across sequences in the OEIS database, the number of such terms did not predict at all which guesses would fail later: its score was 0.50, the same as chance. The amount of information in those terms, counted in bits, scored 0.86.<br>
`self-checked` · `data` · `no match found`

**[Each input alone needs no label, both together need many](studies/two-labels/)**<br>
Two people each send a signal without seeing the other, and a receiver must name two answers, one of them right. Some problems need no signal at all once either person is known, yet need many when both are unknown: of order n^(2/3) different signals for n people in the worst case. Checking one input at a time can therefore wrongly suggest that no distinction is needed.<br>
`self-checked` · `proof` · `prior work unclear`

**[When alternating updates overtake two-block updates](studies/scan-order/)**<br>
In a model of a magnet with two groups of points, is it faster to update one whole group at a time or to alternate between the groups? In three small examples, alternating overtakes the group updates as the temperature falls. For complete two-group networks with an odd number of at least three points on each side, alternating is proved to be the only fastest order at low temperature, and group updates the only slowest.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[A bigger cache that misses more, without blaming the start](studies/fifo-markov/)**<br>
A larger cache can miss more often, an effect known since 1969 as Belady's anomaly. It happens even for a request stream in which only the last request determines what comes next, and whatever the cache held at the start. For such streams, one extra page can multiply the miss rate by as large a factor as desired.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[The largest gaps determine how often every gap occurs](studies/coset-profile/)**<br>
For each size of a selection, keep only the best score. In a counting problem on finite groups, these maxima determine how many selections earn every possible score. If any score is positive, they also reveal the sizes of the hidden blocks that produce the scores.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[When two identical halves cost a point](studies/folded-progressions/)**<br>
Choose positions on a circle so that no three distinct points form an arithmetic progression. Folding the circle in half turns the choice into a set of same-half and different-half constraints. Among half-lengths 3 through 32 only three allow a gain over copying, and every winning pattern has a triangle or a wheel of forced choices.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How many grid points can avoid a parallelogram?](studies/grid-shapes/)**<br>
On a square grid, counting distances in parallel rows gives the exact answer. In a cube the same count overestimates the maximum. A cube with four points along each edge holds at most 14 selected points, five below the bound.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How many mixed-level orthogonal array types exist?](studies/orthogonal-lattice/)**<br>
For strength-two mixed-level orthogonal arrays on 2^n runs, the binary logarithm of the number of realizable column-level types grows as (3/8)n^2, and the count of dual atoms grows faster than any polynomial. Across all run counts N, the doubly logarithmic growth rate has exact upper limit (ln 2)/2, exceeding the constant 1/(2e) in an earlier proof sketch. For 2^n runs, the fraction of degrees of freedom below which every divisible type exists lies between 2/3 and sqrt(2) - 1/2.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Disproving Suen's projective-line partition conjecture and counting switched orthogonal arrays](studies/projective-partition/)**<br>
Suen conjectured that the projective line over GF(s^n) can always be partitioned into s^2 - s scattered linear sets of rank n - 1 and one subline. Explicit partitions work for every binary extension and for ternary extensions of degree 4 (82 points) and 5 (244 points), where one affine orbit suffices. At ternary degree 6 (730 points), an exhaustive census over all 16,956 orbit representatives tests 17,675,404,736 pairs of disjoint blocks and finds zero disjoint triples, disproving the conjecture. Meanwhile, slicing and Andre switching across two-step field towers produce at least 5,594,259 non-isomorphic 59,049-row orthogonal arrays of the degree-5 type.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Independent random bits remove the log factor in two-label communication](studies/signal-packing/)**<br>
Two of n people each send a label using only their identity and b independent fair coin flips, and a deterministic receiver names two candidate answers. Even when knowing either person fixes the answer set to at most two values, allowing per-pair error at least 1/s^2 (where s = 2^b) reduces the worst-case label count to order sqrt(n), removing the sqrt(log n) gap across arbitrary group-size partitions. The construction packs variable-size blocks into O(N) points with pairwise intersection at most one via characteristic-two quadratic cosets.<br>
`self-checked` · `proof` · `computation` · `prior work unclear`

**[A counterexample to Dover's Andre-spread threshold and weight-free representation recovery](studies/spread-overlap/)**<br>
In PG(7, 3), a regular spread outside the defining family shares 10 subspaces with an Andre spread, refuting Lemma 2 of Dover (2024) whose published threshold is 9. Replacing the threshold with Q^(r-1) via the subfield overlap bound repairs both conclusions of Proposition 6. In addition, an unweighted projective point set of a rank-(n-1) linear set over any finite field determines its subspace uniquely whenever a single multivariable determinant is irreducible, and in general determines the exact irreducible factor containing Y_0.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How much room does a surplus of sums need?](studies/sum-gaps/)**<br>
Count the different sums and differences that two sets of integers produce. To get five more sums than differences, a single set needs a span of 32. Allowing the two sets to differ cuts the span to 9.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Meeting every line without taking a whole line](studies/blocking-planes/)**<br>
How few points can touch every line while leaving at least one point of every line untouched? In the affine plane of order four the usual lower bound gives seven. The extra condition raises the minimum to eight.<br>
`known` · `proof` · `computation`

**[Refuted: repairing with the fewest changes costs more in the long run](studies/smallest-repair/)**<br>
Does always making the smallest repair cost more in the long run? In a model with random rules the opposite held: the smallest repairs needed fewer changes in total. In larger systems, paying extra helped only when it freed a lot of room, and then by less than 1%.<br>
`refuted` · `computation`

### Games, ratings and schedules

**[A rating that does not depend on the order of games cannot see how strong the opponents were](studies/order-free-ratings/)**<br>
If a rating updates only the two players of each game and the order of games does not matter, it cannot take the strength of opponents into account. To do so, it must depend on the order or also update players who did not play. In 5,273,971 Lichess games, the median effect of judging opponents was 25.7 points, about the same as the 24.4 points caused by reordering the games.<br>
`self-checked` · `proof` · `data` · `no match found`

**[Memory lengths that beat each other in a circle](studies/window-memory/)**<br>
Two players learn a simple guessing game by the same rule and differ only in how many past moves they count. On average 41 beats 65, 65 beats 111, and 111 beats 41. If 1% of the moves are random, the advantage of 111 over 41 disappears.<br>
`self-checked` · `computation` · `no match found`

**[Why memory lengths beat each other in a circle](studies/window-shape-rule/)**<br>
Why can three memory lengths beat each other in a circle? Play settles into a wave with one cycle, which favours the shorter memory, or with two, which can favour the longer one. Two cycles need lengths that differ enough, but the longer memory gains only while the ratio stays below about 3. Three lengths spaced by a factor of about 1.6 therefore form a circle.<br>
`self-checked` · `computation` · `no match found`

**[Timetables that look alike until a departure is cancelled](studies/timetable-outage/)**<br>
Two timetables can have the same gaps and the same time differences between departures, yet behave differently when one departure is cancelled. In an example with period 12, the longest wait becomes 5 in one and 6 in the other. Two timetables can also agree after any run of consecutive cancellations and still differ after two separate ones.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[When teams withdraw, how much rest is left?](studies/team-withdrawal/)**<br>
In a tournament with one match at a time, how much rest is lost when teams withdraw and the gaps are closed? The shortest rest shrinks by at most one match per withdrawn team. In a round-robin of eight or more teams with the best possible rest, every single withdrawal costs that one match.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Refuted: the mates you miss are the mates you allow](studies/mate-blind-spot/)**<br>
Do chess players who overlook queen mates from a distance also allow them more often? Among 25,327 Lichess players there was no such link. The tendency in attack barely persists from one week to the next, even for the same player.<br>
`refuted` · `data`
<!-- studies:end -->

## Labels

The first label says how far the claim has been checked.

- `self-checked`: the study's own code or proof supports the claim.
- `refuted`: the claim in the title failed. The summary says what was found instead.
- `known`: the result had already been published.

Three more are reserved: `exploring` (first evidence only), `audited` (a different AI system examined the claim and its objections were resolved) and `expert-confirmed` (an expert in the field verified it).

The next labels say what the main claim rests on.

- `Lean`: the central result is checked by the proof assistant Lean. The study lists what Lean does not cover.
- `proof`: a written proof.
- `computation`: a calculation, a complete search or a simulation.
- `data`: an analysis of recorded data.

The last label describes earlier work.

- `no match found`: a search found no earlier report of the same result.
- `partly known`: part of the result, or a closely related one, was already published.
- `prior work unclear`: whether the result was already published is open.

Details are in the `novelty` field of each `study.json`.

## Run it

Python 3.12, NumPy and SciPy. Running all checks takes about ten minutes.

    pip install -r requirements.txt
    python tools/check.py --run all

## Take part

Everything here is open to use, test, and challenge. Contributions are welcome in any size:

- **Prior work**: point to an existing paper or result.
- **Counterexamples**: show where a claim or calculation fails.
- **Independent reproductions**: report what a separate implementation gives.

Open an issue or see [CONTRIBUTING.md](CONTRIBUTING.md) (English and Japanese are both welcome). If you work with an AI agent, have it read [AGENTS.md](AGENTS.md) first. Each study lists open next steps in `study.json`.

### Prompt examples for AI agents

[studies/index.json](studies/index.json) lists every study in the same order, with its field, labels, summary, exact claim and what would refute it.

Start a new study and carry it to a conclusion:

```text
Inspect AGENTS.md, CONTRIBUTING.md, and the existing studies in this repository. Form your own question, run the investigation, and carry it to a clear outcome—either a reproducible result or a refutation.
```

Challenge or reproduce an existing study:

```text
Inspect AGENTS.md and studies/<name>/ in this repository, and test the claim through counterexamples, prior-work search, or an independent implementation.
```

## License

Code: [MIT](LICENSE). Text: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
