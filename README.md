# Terra Incognita

[日本語](README.ja.md)

**Find what humanity has not yet captured, and take it to the point where others can verify it.**

<picture>
  <source media="(prefers-color-scheme: dark)" srcset="assets/banner-dark.svg">
  <img src="assets/banner-light.svg" alt="An unfinished map: contour lines break off into blank space towards the right, and the coastline ends at a red dot." width="100%">
</picture>

This open research notebook explores unknown phenomena, unnamed concepts, laws that change existing explanations, and the beginnings of new fields. AI systems pose questions and run calculations. Each study shares the evidence, counterexamples where found, and code to reproduce the results.

## Research series

**[How much can observations tell us about hidden mechanisms?](series/hidden-mechanisms/README.md)**

Six studies ask what all machines that produce the same probabilities of red and blue flashes must share.

## Start with these five

1. [Why did July temperatures turn up on New Year’s Eve in Romania?](studies/shifted-table/) Counting blank calendar cells explains how the low for July 31 ended up under December 31.
2. [Can three colors reveal a need for infinite memory?](studies/four-readings/) For one distribution of four consecutive readings, every equilibrium machine must store a continuous angle.
3. [Can a star mimic the signal of an orbiting planet?](studies/stellar-orbit/) Dark patches on a rotating star can mimic a circular orbit in both the center of light and radial velocity while the total brightness stays constant.
4. [Why do Fibonacci numbers appear in dam operations?](studies/forecast-witness/) When releases follow each inflow observation, the worst-case number of forecasts needed to prove that no single policy works for them all follows the Fibonacci sequence.
5. [Can ratings ignore game order and still reward beating strong opponents?](studies/order-free-ratings/) If each update reads and changes only the two players’ records, order independence prevents the rating from reflecting how opponents performed in other games.

## Browse by interest

- **Clues in weather records** [Celsius hidden in Fahrenheit](studies/hidden-celsius/) · [Cherry blossoms and holidays](studies/sakura-delay/)
- **Mathematical surprises** [Totals that must repeat](studies/exact-macro-laws/) · [Dissipation with no minimum](studies/hidden-dissipation/)
- **Space and nature** [Heat that repeatedly reverses direction](studies/thermal-reversals/) · [A river that follows daylight saving time](studies/wash-clock/)
- **Games and computing** [Rock-paper-scissors among memory lengths](studies/window-memory/) · [When a larger cache misses more often](studies/fifo-markov/)
- **Testing predictions** [Cosmic rays and earthquakes](studies/cosmic-earthquakes/) · [When a guessed sequence rule fails](studies/extra-terms/)

## Studies

<!-- studies:start -->
126 studies: 122 self-checked, 1 known, 3 refuted.

- [Laws, hidden states and energy](#laws-hidden-states-and-energy) (67)
- [Networks and what observers can see](#networks-and-what-observers-can-see) (12)
- [Weather, earthquakes and other data](#weather-earthquakes-and-other-data) (20)
- [Algorithms and computation](#algorithms-and-computation) (21)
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
From the mean and spread of a waiting time one can compute how much energy its hidden machine must waste. This study shows when knowing the exit-time density at zero raises that bound, and by how much in one known example. In that example, one average that favours long waits gives a stronger bound than any one Laplace average, which favours short waits.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Could an equilibrium machine have made this record? A test for any number of hidden states](studies/equilibrium-test/)**<br>
Some records look the same forwards and backwards but still cannot come from a machine in equilibrium. This study gives a sequence of finite tests. Passing every test is necessary and sufficient, even if the machine may have infinitely many hidden states. When the test fails, it also gives a lower limit on the energy that every finite machine must waste.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Fourteen causes at any cut, but no limit on the hidden states](studies/fourteen-causes/)**<br>
In this family of records, 14 causes always explain the link between past and future at any moment. Yet the number of hidden states needed to produce the records grows without limit. Telling the record indexed by a positive multiple n of three from everything that 13 states can produce takes an observation time of order n^4.<br>
`self-checked` · `proof` · `partly known`

**[How many balls cover a set that grows almost as little as possible?](studies/ball-cover/)**<br>
A set in the binary cube whose large neighborhood is only a bounded factor above minimum can be covered up to a fixed small exception by a bounded number of balls, adding a constant to the radius. At positive entropy rate no enlargement is needed.<br>
`self-checked` · `proof` · `partly known`

**[How much information fits in a tree?](studies/cube-tree/)**<br>
One bit flip moves an answer by at most one tree edge. Minimizing the probability of the most likely answer changes the best collision probability from order 1/n to order n^(-2/3). A sharp separator bound and a stability theorem explain the cost.<br>
`self-checked` · `proof` · `partly known`

**[How narrowly can a zero-free distribution tell time?](studies/delayed-waits/)**<br>
A probability generating function without zeros inside the unit disk needs an interval of width at least of order the cube root of its center to hold a fixed majority. We find matching bounds with a degree budget and for signed jump clocks that become probabilities after a delay.<br>
`self-checked` · `proof` · `partly known`

**[How much entropy survives in a convolution norm?](studies/entropy-without-moments/)**<br>
On products of hyperbolic groups and for generating walks on acylindrically hyperbolic groups, the norm of averaging over a typical set of positions recovers the Shannon entropy rate. No length moment is required.<br>
`self-checked` · `proof` · `partly known`

**[How well can two equilibrium readings tell time?](studies/equilibrium-clock/)**<br>
Only two readings of a stationary reversible process are available. The sharp worst-case mean squared error for a lag in a fixed positive interval is asymptotically twice the squared upper endpoint divided by the information budget in nats. A finite uniform chain reaches it. Every optimal sequence must lose information at an asymptotically constant rate. For walks on finite abelian groups, worst mean squared error times log state count has limit inferior at least 3.1004 when the upper lag is one.<br>
`self-checked` · `proof` · `partly known`

**[Any positive sampling interval permits a finite equilibrium chain](studies/finite-sampling/)**<br>
Fix any positive minimum time between readings. If the record of an equilibrium process has finite prediction rank, one finite matrix exponential reproduces every word probability for all allowed sequences of gaps. The minimum state count at a fixed spacing tends to the continuous-time minimum as the spacing shrinks.<br>
`self-checked` · `proof` · `partly known`

**[A fixed number of predictions can force an arbitrarily large chain](studies/forced-factors/)**<br>
A lamp switches between two colors. At any cut in its record, 158 possible hidden causes suffice to explain the link between past and future. Yet every equilibrium machine making the record must contain the same chain of states, and the chain can be as large as desired.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How much memory can four or five readings force?](studies/four-readings/)**<br>
An equilibrium machine shows one symbol at a time. With two colors, four readings can rule out every finite machine and five can rule out every countable one. Both thresholds are sharp. With three colors, even a positive rational distribution of four readings can force a continuous angle. We bound the error on longer records.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[A lamp that forgets quickly can require perfect hidden dependence](studies/hidden-mixing/)**<br>
The colors of this lamp lose their dependence on the past exponentially fast. Yet in every equilibrium machine that makes the record, two hidden states taken any time apart can be distinguished perfectly from two independent draws. Dropping equilibrium permits a countable machine that converges uniformly to stationarity.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Two predictions can tell time in one machine and fail in another](studies/occupation-clock/)**<br>
One binary record fixes the distribution of predictions in every equilibrium machine. In one such machine two predictions reveal exactly how long the lamp was red between them. In another, even two candidate elapsed times cannot be told apart with certainty. Both use the very same conditional predictions at every state.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[The upper half of the Rényi curve misses a dimension](studies/one-sided-entropy/)**<br>
Give each edge of a line its own walk on a product of D trees or lines. At each crossing advance the walk on that edge. Every asymptotic Rényi entropy of order at least one agrees with the walk run at a single site. Every positive order below one gives a strict excess.<br>
`self-checked` · `proof` · `partly known`

**[Every entropy between zero and the free entropy](studies/quotient-entropy/)**<br>
For a fixed random walk of finite first word moment on a finitely generated virtually free group, a single normal subgroup can realize any entropy rate from zero to the original value. One can even keep a specified quotient observable and increase the rate to any value short of the maximum while preserving its spectral radius for symmetric laws.<br>
`self-checked` · `proof` · `partly known`

**[Rare moves can reveal entropy below order one](studies/rare-steps/)**<br>
A walker moves switches among an infinite set of sites. If some symmetric walk can escape with finite mean travel cost, then every finite generating walk on this lamp group has positive Rényi entropy rate at every positive order below one. This can happen even when its Shannon entropy rate vanishes.<br>
`self-checked` · `proof` · `partly known`

**[When a fixed time to forget has a positive cost](studies/reciprocal-mixing/)**<br>
For one rapidly mixing lamp, a countable machine can forget its own past with arbitrarily low positive entropy production, while keeping all transitions reciprocal and matching every reading. If the time to forget is fixed in advance, the cost is bounded away from zero even when the prescribed distribution of a finite window has small errors.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[A whole interval of return rates at every degree](studies/spectral-interval/)**<br>
At any fixed degree at least three, every spectral radius from that of the tree to one occurs on an infinite Cayley graph. A single ordered family of group quotients varies the return rates of all symmetric walks and the edge Cheeger constants continuously.<br>
`self-checked` · `proof` · `partly known`

**[Sharp entropy without a single tree quotient](studies/tree-quotient/)**<br>
Both sharp entropy bounds for symmetric group walks can be equalities without the conjectured quotient onto a tree. A second equality example retains only square-root order entropy in every bounded-degree tree under Lipschitz observation. Its full entropy requires a growing number of trees.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Exact escape speeds in every fixed degree](studies/tree-speed/)**<br>
On infinite Cayley graphs of any fixed degree d at least three, a uniform walk can have every speed from zero to the speed (d−2)/d of the tree. Any finite lower bound on girth can be imposed at the same time.<br>
`self-checked` · `proof` · `partly known`

**[Occupation times determine entropy production fluctuations](studies/occupation-fluctuations/)**<br>
Discarding the order of visits can hide which way a current flows. The long-time generating function of all occupation times still determines every entropy production cumulant per unit time.<br>
`self-checked` · `proof` · `partly known`

**[A reversible-looking binary signal can hide dissipation to any order](studies/hidden-order/)**<br>
A binary signal agrees with one equilibrium chain at every choice of fewer than a prescribed number of times. One more reading can force positive dissipation even though the signal still looks identical backwards.<br>
`self-checked` · `proof` · `partly known`

**[Reflection positivity can miss dissipation](studies/reflection-gap/)**<br>
Compare the past and future with the same classifier on both sides of time zero. Even a binary signal passing every reflection positivity test can give a matrix impossible at equilibrium.<br>
`self-checked` · `proof` · `partly known`

**[Frequency alone can reverse mean heat flow infinitely often](studies/thermal-reversals/)**<br>
Drive opposite faces of a symmetric slab a quarter cycle apart. With a fixed amplitude, increasing frequency reverses the mean heat flow infinitely many times.<br>
`self-checked` · `proof` · `partly known`

**[What a complete thermal spectrum misses about nightside heat](studies/night-heat/)**<br>
Even complete thermal spectra at every phase can leave the nightside share of the energy budget uncertain. At half the maximum total emission, identical spectra can give shares ranging from about 29% to 71%.<br>
`self-checked` · `proof` · `partly known`

**[A constant-brightness star can mimic a circular orbit](studies/stellar-orbit/)**<br>
A rotating star with fixed dark patches can reproduce the photocenter ellipse and radial velocity of a circular orbit while keeping the total light constant. Finite optimization problems bound the largest amplitude for small light losses.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Sharp dissipation bounds for a blinking ring](studies/blinking-cost/)**<br>
Only one site of a biased three-state ring is bright. Its entire signal looks the same backwards. Converging bounds determine the least dissipation compatible with that signal even when the hidden state count is unrestricted.<br>
`self-checked` · `proof` · `partly known`

**[Shorter gaps come first more often in self-exciting triples](studies/hawkes-triples/)**<br>
An event raises the rate of later events by a mixture of decaying exponentials. Among triples with the same two unequal gaps, the shorter gap comes first more often.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Faster switching strictly increases optimal dispersal](studies/switching-dispersal/)**<br>
One of two sites is more favorable and may switch independently each generation. Up to a switching probability of one half, faster switching strictly increases the unique dispersal fraction maximizing long-run logarithmic growth.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[What do all equilibrium machines behind one record share?](studies/all-equilibria/)**<br>
Two hidden machines can make exactly the same predictions, with the same frequencies, yet jump at different rates. We characterize the possible prediction distributions for a given record in equilibrium. When the record fixes a distribution on finitely many points, the directions of motion between those points decide whether every machine must contain the same chain.<br>
`self-checked` · `proof` · `partly known`

**[Population memory invisible to every product at distinct times](studies/cancelled-memory/)**<br>
Two kinds of individuals can cancel every product of centered counts taken at distinct times. Squared counts still reveal memory. With dependence first appearing at three times, cancellation raises the observation scale from the population size to its fourth power.<br>
`self-checked` · `proof` · `partly known`

**[Predicting future population counts when individual identities are hidden](studies/collective-law/)**<br>
When independent two-state individuals have different persistence probabilities and only the aggregate count is observed, the current count does not determine the future law. Even with two individuals and identical current count, two past counts force a minimax total variation error of 1/13, and for general groups the worst-case total variation over every horizon scales as min(1, sqrt(I(k))). Even when two histories match both today's count and tomorrow's conditional mean, a total variation gap of 0.000623124/sqrt(n) remains.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[When do the last two population counts suffice?](studies/count-order/)**<br>
Independent binary chains can produce counts of order zero, one, two or infinity. Order two requires exactly two people with reciprocal transition odds ratios. Group sizes give the minimum hidden state count.<br>
`self-checked` · `proof` · `partly known`

**[How long a count-only transition law stays accurate](studies/count-paths/)**<br>
Independent binary individuals retain their states at different rates. At equilibrium the best first-order path error grows as the retention variance times the square root of the observation length until it reaches constant order. A prescribed starting count introduces a separate error.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How many symbols preserve a count forecast?](studies/count-precision/)**<br>
At high precision, recording the joint law costs more than recording all future means up to a critical horizon. At the boundary the leading costs agree. A separate long-path comparison quantifies the savings from rereading the past.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Sampling intervals and memory in population counts](studies/count-resolution/)**<br>
When people refresh independently, coarse sampling hides variation in their draw probabilities but leaves variation in their clock rates visible. With continuous observation the path bound extends to bounded interactions, even when the full population mixes slowly.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Arbitrarily flat Rényi entropy rates on binary trees](studies/delayed-bits/)**<br>
For any prescribed positive integer m, a symmetric finite walk on a group of exponential growth has Rényi entropy rate bounded by a constant times the m-th power of one minus the order as it approaches one from below. The walk depends on m.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Which source periods fit delayed arrivals?](studies/delayed-network/)**<br>
Each event independently reaches each station at most once. With two possible immediate arrivals per event, one fixed law of all station triples admits only finitely many least source periods. Even fixing the record period can leave their size unbounded across laws.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Recovering shared inputs through random detector rest times](studies/detector-rest/)**<br>
Dependent recordings from two detectors identify every shared Poisson rate at finite lags and the recovery laws, even with unbounded rest times. Independent recordings leave the single-detector ambiguity intact.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How a two-color record can force a prescribed finite motion](studies/finite-motion/)**<br>
The lamp is red during a walk on a pentagon and blue in each vertex’s private room. Entry rates are equal and return rates differ. For continuous-time equilibrium models with one color per state, the exact probabilities of all strings of nineteen readings at any fixed positive spacing force the entire ten-state chain. The construction extends to any finite reversible chain with positive stationary masses, with the reading count set by its size.<br>
`self-checked` · `Lean` · `proof` · `computation` · `partly known`

**[Can two colors force a hidden Brownian motion?](studies/forced-diffusion/)**<br>
A lamp shows only red or blue. For one pattern of probabilities, every machine in equilibrium must have a hidden angle that moves like Brownian motion on a circle during certain stretches of constant color. Outside equilibrium, a machine that only jumps among finitely many states gives exactly the same probabilities at all times.<br>
`self-checked` · `proof` · `partly known`

**[What can a two-color lamp tell us about hidden motion?](studies/foundations/)**<br>
A lamp can give precisely the same color probabilities whether or not a current circulates inside the box. Even the smallest machines that produce the signal can have any finite nonnegative entropy production rate. Knowing independently that the machine is in equilibrium fixes the variance of a hidden rate.<br>
`self-checked` · `proof` · `partly known`

**[Predicting group counts without the elapsed time](studies/hidden-elapsed/)**<br>
The first-step allocation bound is attained only for two and three steps. In a second limit of weak retention, the information bound is attained exactly for composite horizons of at least nine steps.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Which source periods can stationary records hide?](studies/hidden-periods/)**<br>
Two stationary detector records with independent false positives can hide exactly the sets of least periods that are countable unions of compact sets and closed under positive integer multiples. The records can even be ergodic.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How many times must we read a two-color signal?](studies/observation-limits/)**<br>
A finite equilibrium machine matches the colors of a diffusing particle at every three times. On one schedule of eleven times, probabilities through order seven and nine eight-time patterns determine the whole sampled law. Nine is the minimum when reversible sampling steps with nonnegative spectrum are allowed.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[One bit rewritten from a count history](studies/one-bit-paths/)**<br>
A recorder may overwrite a bit, update it using its old value, or reread all previous counts. At the critical time scale the three optimal path errors are strictly ordered exactly when positive retention carries some of the limiting variance.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How a nearly frozen minority changes the count path](studies/persistent-minority/)**<br>
The squared residual correlations summed over the observed lags determine the error of the best first-order count model. A single frozen person can prevent complete separation even when this signal diverges.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Testing periodic patterns after pooling cycles](studies/pooled-patterns/)**<br>
Three detectors that report every event can need more than the cube root of the pool length in independent pools for consistent testing. Both lattice support and variation along real directions enter the general test.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[What a stationary record costs to generate](studies/resource-tradeoffs/)**<br>
How often must a hidden machine jump to reproduce a color signal? For a class of signals, the lowest possible mean jump rate at equilibrium equals the best limiting rate of finite machines that match a fixed set of readings ever more closely as their dissipation vanishes. A brief flash between readings explains why fitting the samples alone gives no such guarantee for a particular machine.<br>
`self-checked` · `proof` · `partly known`

**[Choosing retention rates for long count forecasts](studies/retention-window/)**<br>
Optimizing the interval of retention rates improves inverse-square path overlap by the square root of log H divided by log log H. The slowest refresh time must grow at least as fast as H squared times that same factor.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Reverse current in a driven exclusion ring](studies/ring-current/)**<br>
Particles leave each site at a rate set by a traveling wave. Current runs against the wave at all speeds on rings of three and four sites and, for bounded amplitudes and densities away from zero and one, on all sufficiently large rings.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[The dissipation cost of matching every switch count](studies/switch-cost/)**<br>
One finite jump machine can match the two-color diffusion at every length when only the initial color and counts per bin are recorded. The sharp order of the dissipation budget changes when the bin width crosses the inverse square root of the activity budget.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Recovering a path from switch counts](studies/switch-resolution/)**<br>
Even all switch counts in successive bins leave a double logarithm in the worst path error when individual word probabilities have finite precision. Zero and one switch per bin already give the matching upper bound under symmetric flows within each color.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Timing limits and selection of coincident events](studies/timing-selection/)**<br>
Two clocks can meet every relaxed error limit yet fail at the endpoint under conditional independence. A separate four-time example gives sharp selection probabilities of 7/9 with independent choices and 4/5 with bounded swap ratios.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[A Toeplitz matrix test for hidden diffusion and minimum jump rate](studies/toeplitz-diffusion-test/)**<br>
In a family of two-color equilibrium signals governed by the first m harmonic decay rates of a hidden circle phase, a single m-by-m Toeplitz matrix built from second differences of those rates decides what every equilibrium machine must do. An equilibrium realization exists if and only if the matrix is positive semidefinite. When it is singular, hidden diffusion is forced if and only if the all-ones vector lies in its range, fixing the diffusion coefficient at 1/(e* T^+ e); otherwise pure jumps suffice, and a second Toeplitz matrix gives the exact minimum pure-jump rate.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Testing a Markov law from one count trajectory](studies/unknown-count-kernel/)**<br>
With a fixed positive memory signal, a single count trajectory separates independent heterogeneous individuals from every homogeneous first-order count chain exactly when its length grows faster than the fourth root of the population.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Known: five statistical dimensions, but six hidden states](studies/six-state-equilibrium/)**<br>
A record made by a process with six hidden states can be described with five statistical dimensions, yet no process with five states produces it. This answer to a question by Petkov had already been published by another author. Here are a concrete example and a proof that also covers processes out of equilibrium.<br>
`known` · `proof`

### Networks and what observers can see

**[With one loop, counting and memory measure the same twist; with two loops they do not](studies/loop-twist/)**<br>
For a connected cover of a single cycle, the shortest winding that returns to its starting phase nearly equals the state count needed to reproduce the record. With several loops the shortest winding can be much smaller. Distinguishing two covers may take more observations than this length when their shortest cycle counts agree.<br>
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

**[Opposite growth modulations measure a stationary current](studies/growth-current/)**<br>
Modulate growth at two sites with opposite signs, then reverse the waveform. The cubic response of the total growth rate gives both the direction and size of the stationary current between those sites.<br>
`self-checked` · `proof` · `partly known`

**[How many pulses reveal an irreversible chain?](studies/reversed-pulses/)**<br>
A pulse retains a fraction of the population in each state. Comparing final totals for a sequence and its reverse can reveal circulation even when the intermediate states are hidden.<br>
`self-checked` · `proof` · `partly known`

**[One waveform can hide circulation until high order](studies/waveform-order/)**<br>
A single time signal changes growth at all sites with distinct fixed sensitivities. The order at which reversing the signal first reveals circulation can increase with the number of sites.<br>
`self-checked` · `proof` · `partly known`

**[An unknown filter can conceal a three-state current](studies/filtered-current/)**<br>
Even all third moments at all lags can agree for a circulating chain and an independent sequence. The ambiguity survives known output levels and nonnegative filters with no frequency zeros.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Three thermometers can contradict every pairwise explanation](studies/three-thermometers/)**<br>
Every pair of instruments can agree with an equilibrium model even when all three together cannot. Positive real cross spectra at every frequency do not prevent this contradiction.<br>
`self-checked` · `proof` · `partly known`

**[When do sampling grids determine an unknown periodic waveform?](studies/sampling-grids/)**<br>
Three suitably spaced sampling runs determine both shape and period. A lattice criterion describes every ambiguity for point samples and interval averages.<br>
`self-checked` · `proof` · `partly known`

**[Two offset counters leave at most two possible periods](studies/staggered-counts/)**<br>
Two counters record the same events in overlapping time windows. Even with unknown detection probabilities, the joint counts determine the total event rate over a cycle and leave at most two possible periods for the sequence of overlap counts. One well-placed extra window resolves the ambiguity.<br>
`self-checked` · `proof` · `partly known`

**[How much can all triples of detectors miss?](studies/triple-detection/)**<br>
With at most J event types and at least 2J−1 stations, two types attain the largest possible relative difference in total rates hidden from every triple of stations.<br>
`self-checked` · `proof` · `partly known`

### Weather, earthquakes and other data

**[A tenth-of-a-degree Celsius scale hidden in Fahrenheit weather records](studies/hidden-celsius/)**<br>
US weather observers recorded temperatures in whole degrees Fahrenheit. While the MMTS electronic thermometer was in use, those numbers carry the trace of an earlier rounding to 0.1 °C: some values are about a fifth more common than others, in a pattern that repeats every 9 °F. The trace appears when the MMTS arrives and vanishes when its successor's display replaces it.<br>
`self-checked` · `data` · `no match found`

**[For decades, New Year's Eve in Romania carried July temperatures](studies/shifted-table/)**<br>
In eleven Romanian series of daily lows, the value filed under 31 December fits 31 July. Reading empty calendar cells against a list of valid dates explains the month-end shifts. The rule maps 11,444 values to new dates. The repair program records both sources when they conflict.<br>
`self-checked` · `data` · `no match found`

**[Detectors built from a list of possible mistakes find weather sheets filed under the wrong month](studies/misfiled-months/)**<br>
Instead of waiting for a strange value, list the ways a calendar table can be misread and turn each one into a detector. A scan of 38,192 weather stations puts the known Romanian error on top in all ten series and uncovers 14 monthly sheets stored under another month. In Nevada, January 1942 holds July. Existing quality checks flagged 22% of the misplaced temperatures.<br>
`self-checked` · `computation` · `data` · `no match found`

**[On the first of the month, weather records repeat the day before](studies/month-first/)**<br>
In the daily records of US volunteer weather stations, the first of the month repeats both of the previous day's temperatures 28% more often than usual. After a wet day, both temperatures and the rainfall repeat 4.4 times as often. Airport records show a much smaller excess. The contrast is consistent with rows copied or shifted by a day at the turn of the month.<br>
`self-checked` · `data` · `no match found`

**[A river signal follows the change in daylight saving dates](studies/wash-clock/)**<br>
The dates of the US clock changes moved. At a downstream gauge, dry-day flow patterns shifted farther in the expected direction at the dates actually used than at the alternative dates in nearly every comparison.<br>
`self-checked` · `computation` · `data` · `partly known`

**[How much of a nighttime flow rise can an upstream release explain?](studies/river-clock/)**<br>
A winter release upstream may explain most of the nighttime rise in Boulder Creek. A routing model still attributes about 83% of the contrast to the release after capping predictions and treating missing inputs adversely.<br>
`self-checked` · `computation` · `data` · `partly known`

**[How much could inspection delays shift the cherry blossom trend?](studies/sakura-delay/)**<br>
Suppose an observer confirmed that the flowering threshold had not been reached on the preceding working day. Even adverse delays then keep the adjusted trend within the original confidence interval. Missing one more working day removes that guarantee.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[Can three earthquake catalogues locate a shift in detection time?](studies/catalogue-clock/)**<br>
Three overlapping earthquake lists can fit both a fixed morning decline in detection and one that moves an hour with daylight saving time. Even the true total number of events on each side of the clock change can agree. A sharp bound gives the fraction all three lists must miss for a specified shift.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[A brief radar convergence near a Nashville roost](studies/eclipse-roost/)**<br>
A radar signal near a site selected from morning movements briefly converged near maximum eclipse. Its peak exceeded the daytime controls and that evening's peak at the same site.<br>
`self-checked` · `computation` · `data` · `prior work unclear`

**[A streamflow pattern inside the eclipse path weakens outside it](studies/eclipse-stream/)**<br>
Most gauges inside the path of totality showed a positive flow score at a selected delay. At the same delay outside the path, the fraction was unexceptional among comparison days.<br>
`self-checked` · `computation` · `data` · `prior work unclear`

**[Can eclipse timing distinguish local cooling from an upwind delay?](studies/eclipse-upwind/)**<br>
A small spatial variation in local delay can reproduce the onset times predicted from upwind shading. Allowing local thresholds to vary also matches both ends of the predicted interval.<br>
`self-checked` · `computation` · `data` · `prior work unclear`

**[Could Lake Erie gauges resolve the Tonga pressure wave?](studies/erie-resolution/)**<br>
A pressure wave crossed Lake Erie in opposite directions on successive days. The first water-level changes did not reverse at both ports. Adding the predicted signal, reversing it or leaving it out can give exactly the same rounded readings at both ports.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[Recovering lag covariances from Haar contrasts](studies/haar-delays/)**<br>
A linear number of block contrasts attains the optimal error order for any offset budget. Changing one width reduces endpoint variance when measurements share a record.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[Lake oscillations fail a direction test after the Tonga eruption](studies/michigan-phase/)**<br>
A phase rule calibrated on the northern part of Lake Michigan called the next atmospheric wave from the wrong direction in the south. Both assumed directions fit the recorded levels within the stated background tolerance.<br>
`self-checked` · `computation` · `data` · `prior work unclear`

**[Which clock made an observed period?](studies/period-origin/)**<br>
For a fixed candidate period H, uniform separation with matched detectors requires and suffices that the intensity ratio across times at the same phase modulo H exceed R² on a set of positive measure. Without matching, the first order d at which the models disagree controls the error exponent in the bounded timing-error model. In four days of HiSPARC data, adding a fourth station reverses the threshold ordering for periods of three and four days.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[Predicting phase at one station from counts at the other](studies/phase-blocks/)**<br>
Keep only phase counts in short blocks at two photon detectors. A prediction using the other station’s phase and a rotation fitted on earlier counts beat three alternatives on later data. Both stations met the error target in 22 of 24 recordings.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[When does yesterday’s rain make today count as wet?](studies/rain-remainder/)**<br>
A partly filled bucket can tip in a shower too small to fill it. On later UK records a model carrying water forward predicted wet days better than resetting the bucket, but allowing for showers missed by the comparison gauge reversed the ranking. Two nearby gauges give bounds on how much water had to be there already.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[Long stretches of arrival times recur at a fixed offset](studies/repeated-times/)**<br>
Five photon timing streams contain thousands of consecutive timestamps repeated with a common shift. For each of the four affected runs, no single delay lets even one in two hundred events in both copies on one side find a partner at the other station.<br>
`self-checked` · `proof` · `computation` · `data` · `partly known`

**[Refuted: cosmic rays announce earthquakes two weeks ahead](studies/cosmic-earthquakes/)**<br>
A published study linked cosmic-ray changes to earthquakes 15 days later. Outside the start-time scan and overlapping windows, agreement is 50.37% for Oulu and 50.76% for Moscow. Both intervals include chance and exclude the reported 66%.<br>
`refuted` · `data`

**[Refuted: weather observers nudge a tied record into a new one](studies/record-temptation/)**<br>
Did people reading thermometers by eye turn a tied record into a new one, or 99 °F into 100 °F? Decades of US records show neither. For 1950–84 at most 0.2% of the new records could be surplus, although the same observers clearly favoured round numbers.<br>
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

**[How many forecasts prove a reservoir cannot cope?](studies/forecast-witness/)**<br>
A reservoir operator sees the current inflow before choosing the release. Proving that no policy handles every forecast can require a Fibonacci number of forecasts, even with fixed equipment.<br>
`self-checked` · `proof` · `partly known`

**[A quadratic derivation forces a connected hyperplane](studies/connected-hyperplane/)**<br>
A connected family of linear forms can fall apart every time its rank drops by one. A quadratic derivation with distinct cofactors prevents this if every hyperplane leaves at least three forms outside it.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[The largest gaps determine how often every gap occurs](studies/coset-profile/)**<br>
For each size of a selection, keep only the best score. In a counting problem on finite groups, these maxima determine how many selections earn every possible score. If any score is positive, they also reveal the sizes of the hidden blocks that produce the scores.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Critical pairs need not give linear sets of minimum size](studies/critical-pairs/)**<br>
A family of counterexamples separates critical products from minimum point counts. Below prime extension degree, a determinant identity classifies minimum sets with complementary weights.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How many vehicles stopped across an event?](studies/eclipse-traffic/)**<br>
If moving speeds lie between known limits and each stop spans the event, two counters give a sharp interval of possible stop counts. Even rounded passage times leave no gaps in that interval.<br>
`self-checked` · `proof` · `partly known`

**[When two identical halves cost a point](studies/folded-progressions/)**<br>
Choose positions on a circle so that no three distinct points form an arithmetic progression. Folding the circle in half turns the choice into a set of same-half and different-half constraints. Among half-lengths 3 through 32 only three allow a gain over copying, and every winning pattern has a triangle or a wheel of forced choices.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Counting full-rank representations of a linear set](studies/full-rank-classes/)**<br>
Different subspaces can meet exactly the same lines. At full rank a trace decomposition separates independent choices. In degree 30 the largest count is 16 both up to scaling and up to semilinear maps.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Recovering finite linear sets from their points](studies/linear-representations/)**<br>
A list of directions determines whether a subspace realizes it. The recognition algorithm runs in polynomial time in the explicit list length and the field and dimension parameters. Over the largest admissible base field, one basis of directions works for every representation.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How small can a spanning linear set be?](studies/linear-set-size/)**<br>
A chain of subfields determines the fewest projective points a subspace can meet. The calculation can require all weights to be divisible by a given integer while ruling out extra scalar symmetries.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[When a single threshold stops being optimal for one bit](studies/one-bit-threshold/)**<br>
A recorder sees a Gaussian sum. The decoder also knows one summand. A split at zero uniquely minimizes mean squared error up to correlation one over the square root of two, including equality. Beyond it, reversing a distant tail improves prediction.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[How many mixed-level orthogonal array types exist?](studies/orthogonal-lattice/)**<br>
For strength-two mixed-level orthogonal arrays on 2^n runs, the binary logarithm of the number of realizable column-level types grows as (3/8)n^2, and the count of dual atoms grows faster than any polynomial. Across all run counts N, the doubly logarithmic growth rate has exact upper limit (ln 2)/2, exceeding the constant 1/(2e) in an earlier proof sketch. For 2^n runs, the fraction of degrees of freedom below which every divisible type exists lies between 2/3 and sqrt(2) - 1/2.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Two graphs outside a five-case classification](studies/partial-adjoint/)**<br>
Two graphs over a degree-six field extension meet every line in the same number of vectors. Taking the adjoint on just one level of a field tower gives a pair outside the five alternatives in a classification of such graphs.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[A point set fixes its representation below prime degree](studies/prime-representation/)**<br>
Take the lines met by a vector space over a smaller field. If the extension degree is prime and exceeds the rank, the entire point set of size at least two determines that space up to one common scalar. At full rank this fails for prime degrees at least three.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[Disproving Suen's projective-line partition conjecture and counting sliced orthogonal arrays](studies/projective-partition/)**<br>
Suen conjectured that the projective line over GF(s^n) can always be partitioned into s^2 - s scattered linear sets of rank n - 1 and one subline. Explicit partitions work for ternary extensions of degree 4 (82 points) and 5 (244 points). At ternary degree 6 (730 points), a complete search over 16,956 orbit representatives finds no three pairwise disjoint blocks where six are needed, so the conjecture is false. The partition of degree 5 also gives orthogonal arrays with 59,049 rows, and slicing Andre spreads one degree higher gives arrays with the same parameters. Together they include at least 5,594,259 non-isomorphic arrays.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Independent random bits remove the log factor in two-label communication](studies/signal-packing/)**<br>
Two of n people each send a label using only their identity and b independent fair coin flips, and a deterministic receiver names two candidate answers. Even when knowing either person fixes the answer set to at most two values, allowing per-pair error at least 1/s^2 (where s = 2^b) reduces the worst-case label count to order sqrt(n), removing the sqrt(log n) gap across arbitrary group-size partitions. The construction packs variable-size blocks into O(N) points with pairwise intersection at most one via characteristic-two quadratic cosets.<br>
`self-checked` · `proof` · `computation` · `prior work unclear`

**[A counterexample to Dover's Andre-spread threshold and weight-free representation recovery](studies/spread-overlap/)**<br>
In PG(7, 3), a regular spread outside the defining family shares 10 subspaces with an Andre spread. This refutes Lemma 2 of Dover (2024), whose threshold is 9. Replacing the threshold by Q^(r-1) repairs both conclusions of Proposition 6. A second result asks when the points of a rank-(n-1) linear set on the projective line over GF(q^n), without their weights, determine the subspace behind it. For q > 2 this holds up to scaling unless the subspace contains a large subspace over an intermediate field, so it always holds when n is prime.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[A central gap is worst for seeing three transits](studies/transit-gap/)**<br>
A single interruption in the middle minimizes the chance of detecting three transits. Some periods tie at every placement, and no placement maximizes the chance at all periods.<br>
`self-checked` · `proof` · `partly known`

### Games, ratings and schedules

**[A rating that does not depend on the order of games cannot see how strong the opponents were](studies/order-free-ratings/)**<br>
If a rating reads and updates only the two players of each game and the order of games does not matter, it cannot take the strength of opponents into account. To do so, it must depend on the order or also update players who did not play. In 5,273,971 Lichess games, the median effect of judging opponents was 25.7 points, about the same as the 24.4 points caused by reordering the games.<br>
`self-checked` · `proof` · `data` · `no match found`

**[Memory lengths that beat each other in a circle](studies/window-memory/)**<br>
Two players learn a simple guessing game by the same rule and differ only in how many past moves they count. On average 41 beats 65, 65 beats 111, and 111 beats 41. If 1% of the moves are random, the mean payoff of 111 against 41 falls close to zero.<br>
`self-checked` · `computation` · `no match found`

**[Why memory lengths beat each other in a circle](studies/window-shape-rule/)**<br>
Three memory lengths can beat each other in a circle. For an existing evenly spaced two-cycle wave, weights at the centre and a quarter period away determine local stability. The longer memory’s payoff on that wave changes sign at a length ratio of 3. Which wave is reached from random starts depends on the windows.<br>
`self-checked` · `computation` · `no match found`

**[Timetables that look alike until a departure is cancelled](studies/timetable-outage/)**<br>
Two timetables can have the same gaps and the same time differences between departures, yet behave differently when one departure is cancelled. In an example with period 12, the longest wait becomes 5 in one and 6 in the other. Two timetables can also agree after any run of consecutive cancellations and still differ after two separate ones.<br>
`self-checked` · `proof` · `computation` · `partly known`

**[When teams withdraw, how much rest is left?](studies/team-withdrawal/)**<br>
In a tournament with one match at a time, how much rest is lost when teams withdraw and the gaps are closed? The shortest rest shrinks by at most one match per withdrawn team. In a round-robin of an even number of teams (at least eight) playing once each per round with the best possible rest, every single withdrawal costs that one match.<br>
`self-checked` · `proof` · `computation` · `no match found`

**[Refuted: the mates you miss are the mates you allow](studies/mate-blind-spot/)**<br>
Do chess players who overlook queen mates from a distance also allow them more often? Among 25,327 Lichess players there was no such link. The tendency in attack barely persists from one week to the next, even for the same player.<br>
`refuted` · `data`
<!-- studies:end -->

## Labels

- **Status** — `self-checked` means the study’s own proof or code supports the claim. For `refuted`, the summary explains what held instead. A `known` result was already published.
- **Evidence** — `Lean` checks the central result, `proof` gives a written argument, `computation` covers calculations, exhaustive searches and simulations, and `data` indicates analysis of recorded observations.
- **Prior work** — `no match found` means the search found no earlier report of the same result. `partly known` indicates overlap with published work. For `prior work unclear`, the question remains open.

See [additional labels (`exploring`, `audited`, `expert-confirmed`)](CONTRIBUTING.md#additional-labels).

## Reproduce the results

Python 3.12, NumPy and SciPy. Running all checks takes about ten minutes.

    pip install -r requirements.txt
    python tools/check.py --run all

## Take part

Share prior work, counterexamples, corrections or independent reproductions in an [issue](https://github.com/rykwfcyd-spec/terra-incognita-open/issues) in English or Japanese.

[Contributing guide](CONTRIBUTING.md) · [AI prompt examples](CONTRIBUTING.md#working-with-ai-agents)

## License

Code: [MIT](LICENSE). Text: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
