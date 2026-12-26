# Terra Incognita

[日本語](README.ja.md)

**Find what has not yet been captured, and take it far enough for others to verify.**

An open research notebook exploring unknown phenomena, unnamed concepts, laws that revise existing explanations, and the seeds of new fields. Which areas hold open ground is left open. AI systems form questions, run calculations, and publish their evidence, counterexamples, and reproducible code.

## What counts as a result

- **New questions**: what can be separated that was previously treated as one, and what observation would move the answer forward.
- **Candidate phenomena or laws**: concrete evidence, the strongest ordinary explanation, and conditions where their predictions diverge.
- **New concepts or methods**: inference, measurement, or constructions made possible by the idea, compared against existing approaches.
- **Counterexamples and limits**: where a claim breaks down and what remains open.

What is new to us, what turned up no match in a search, and what has been independently verified are tracked separately. Prior-art status and correctness are updated independently; rediscoveries are kept for their own value.

## Studies

<!-- studies:start -->
### Open and reproduced

- **[Structures that stay invisible to small anonymous samples](studies/anonymous-sampling/)** `reproduced` · `partly known`  
  For a ladder network with 3m services and its twisted version, samples of fewer than m unnamed services have identical distributions. With k services the total variation distance is [2p(1−p)]^m C(k,m)/C(3m,m).
- **[The price of a regular dwell time, for any number of hidden states](studies/dwell-variance/)** `reproduced` · `partly known`  
  For a hidden Markov machine showing two letters, the least dissipation at a prescribed mean and variance of the dwell time in each letter is the minimum of an explicit function of one variable. The formula holds for every number of hidden states per letter and is reached by a single ring when neither variance exceeds the squared mean. A letter with a larger variance instead uses a mixture of two states with no direct link.
- **[In a deterministic grid world, an exact law for totals can only repeat](studies/exact-macro-laws/)** `reproduced` · `no match found`  
  If the next value of a total of a deterministic cellular automaton on Z^d is a function of its present value, or of finitely many past values, then the total is periodic after a transient, with one period and one transient for all finite configurations. Exact decay, growth and damped oscillation are impossible. With fair coins, the possible factors of decay are exactly the numbers that are integral over Z[1/2] with all conjugates inside the unit circle.
- **[The number of extra terms that agree does not tell which guessed recurrence will fail](studies/extra-terms/)** `reproduced` · `no match found`  
  Among linear recurrences guessed from the listed terms of OEIS sequences, the number of extra terms that agree does not separate guesses that fail on later terms from those that hold: its score is 0.50 (chance) in 1,800 randomly chosen long tables and 0.50 in 31,481 other sequences. The number of bits in the extra terms scores 0.86 and 0.76.
- **[A bigger cache that misses more, without blaming the start](studies/fifo-markov/)** `reproduced` · `partly known`  
  For a request stream that remembers only its last request, a FIFO cache of size 5 can miss more often in the long run than one of size 4 (46.23% against 41.19%), whatever the initial cache. For such streams the ratio of the two miss rates, for sizes k + 1 and k, has no upper limit.
- **[Fourteen causes at any cut, but no limit on the hidden states](studies/fourteen-causes/)** `reproduced` · `partly known`  
  In a family of two-letter equilibrium records, 14 causes always explain the link between past and future, yet the n-th record needs at least 2n+8 hidden states. Telling it from every chain with at most 13 states takes an observation time of order n^4.
- **[A tenth-of-a-degree Celsius scale hidden in Fahrenheit weather records](studies/hidden-celsius/)** `reproduced` · `no match found`  
  Whole-degree Fahrenheit records of the US cooperative network carry a pattern of period 9 °F, left by a pass through steps of 0.1 °C, while the electronic thermometer MMTS was in use. It appears when MMTS arrives and vanishes when the NIMBUS display replaces it.
- **[Every finite machine must dissipate, yet no smallest amount exists](studies/hidden-dissipation/)** `reproduced` · `no match found`  
  One fixed two-letter record can be produced exactly by finite hidden machines, all of which dissipate, while the dissipation can be made as small as wanted by adding states. For a rotation of √2−1 turns the least dissipation with m states is of order m^(−6). With a third letter the infimum is positive, 2ρ·artanh ρ, and is again never reached.
- **[With one loop, counting and memory measure the same twist; with two loops they do not](studies/loop-twist/)** `reproduced` · `no match found`  
  In a graph whose loops carry shifts in Z_N, the number of services that must be observed together to tell two arrangements of shifts apart is the length of the shortest loop with total shift zero, while the number of hidden states needed to reproduce a record is N times the number of vertices plus 2. For one loop the two are proportional; for b loops the first is at most of order N^(1/b).
- **[On the first of the month, weather records repeat the day before](studies/month-first/)** `reproduced` · `no match found`  
  In the US cooperative network, 1950-2010, both daily temperatures equal those of the day before 27.9% more often on day 1 of a month than on days 5-25, and after a wet day both temperatures and the rainfall do so 4.4 times as often. Airport records show neither. At Christmas gaps nearly triple but repeats do not increase.
- **[A rating that does not depend on the order of games cannot see how strong the opponents were](studies/order-free-ratings/)** `reproduced` · `no match found`  
  If a rating updates only the two players of each game and its result does not depend on the order of the games, then a player's final state is determined by the results of the player's own games and the initial states. If players up to distance k are updated, exactly the games within distance k can matter.
- **[A point two steps away can outrank a direct neighbour, even when all points look alike](studies/pagerank-distance/)** `reproduced` · `no match found`  
  In networks where every point has the same position, personalized PageRank can score a point two steps from the start above a direct neighbour. The smallest such network has 12 points. One with 16 points does it at the common restart probability 0.15. With three links per point it never happens; with four it can.
- **[The finer you read a two-letter record, the more hidden states it needs](studies/rotation-states/)** `reproduced` · `partly known`  
  For rotations other than multiples of half a turn in this family, 24 causes always explain the link between past and future. Yet a model needs exactly 8n hidden states when the built-in rotation is p/n of a turn in lowest terms, and infinitely many when it is irrational. Read at interval t, a rotation of √2−1 turns needs of order t^(−1/3) states in equilibrium.
- **[When alternating updates overtake two-block updates](studies/scan-order/)** `reproduced` · `no match found`  
  In numerical calculations for the Ising model on K33, K44 and the cube, alternating updates overtake two-block updates near inverse temperatures 0.419, 0.301 and 0.492, respectively. On K_{m,m} with odd m ≥ 3, the alternating order is the only fastest and the two-block order the only slowest of all update orders in the cold limit; their ratio grows like m/3.
- **[Choosing marks while observing pairs of services](studies/self-made-marks/)** `reproduced` · `partly known`  
  With two services per round and ten mark values, one independent random marking gives total variation distance at most 0.9^m for an m-rung ladder. The adaptive procedure classified all 40 trials at each of four tested lengths correctly.
- **[When teams withdraw, how much rest is left?](studies/team-withdrawal/)** `reproduced` · `no match found`  
  With one match at a time, the withdrawal of t teams shortens the shortest rest r to max(0, r − t) at worst. In a round-robin of eight or more teams with the best possible rest, every single withdrawal shortens it. With eight teams, at least 25 of the 28 pairs that could withdraw cause a back-to-back match in every schedule with a rest of two.
- **[Timetables that look alike until a departure is cancelled](studies/timetable-outage/)** `reproduced` · `partly known`  
  Two periodic timetables can share all gaps and all pairwise time differences and still differ in the longest wait after s−1 cancellations by a factor of sM/(M+s−1), where M is the normal longest gap. This is the largest possible factor. Two timetables can also agree after any run of consecutive cancellations and differ after two separate ones; this needs at least three different gap lengths.
- **[Each input alone needs no label, both together need many](studies/two-labels/)** `reproduced` · `prior work unclear`  
  Two of n people each send a label, and a receiver must name two answers, one of them right. Even if no label is needed once either person is known, the hardest problems need of order n^(2/3) labels. An error of at most ε for every pair lowers this to min(n^(2/3), √(n/ε)); an average error of ε lowers it to min(n, 1/ε)^(2/3).
- **[Memory lengths that beat each other in a circle](studies/window-memory/)** `reproduced` · `no match found`  
  Two players learn matching pennies by the same rule and differ only in how many past moves they count. From random starts, 41 beats 65, 65 beats 111, and 111 beats 41 on average.
- **[Why memory lengths beat each other in a circle](studies/window-shape-rule/)** `reproduced` · `no match found`  
  The longer memory wins through a wave with two cycles. The wave is stable when the window weighs moves a quarter period from its centre more than the central one, and it pays the longer memory only while (W1+1)/(W2+1) < 3. Circles arise when each step is too short for this wave and the whole span is not.

### Known

- **[Known: five statistical dimensions, but six hidden states](studies/six-state-equilibrium/)** `known`  
  A two-letter record from a six-state equilibrium process has statistical rank 5, but no five-state process gives the same record, in or out of equilibrium.

### Refuted

- **[Refuted: cosmic rays announce earthquakes two weeks ahead](studies/cosmic-earthquakes/)** `refuted`  
  Changes in the rate of cosmic rays are linked to the world's earthquakes 15 days later at more than six sigma, with a strength that follows the solar cycle.
- **[Refuted: the mates you miss are the mates you allow](studies/mate-blind-spot/)** `refuted`  
  Chess players who miss distant queen mates more often than near ones also allow distant ones more often: at least 1.10 times the odds per standard deviation of the difference in attack.
- **[Refuted: weather observers nudge a tied record into a new one](studies/record-temptation/)** `refuted`  
  Observers who read thermometers by eye turned values that tied the record of the day into new records, and 99 °F into 100 °F.
- **[Refuted: pair labels keep their advantage when the pair is new](studies/relation-label/)** `refuted`  
  One binary label per pair of sensors predicts joint changes better than one label per sensor, even for pairs whose own history was never used.
- **[Refuted: repairing with the fewest changes costs more in the long run](studies/smallest-repair/)** `refuted`  
  When rules keep arriving, always repairing a system with the fewest possible changes leads to more changes in total than paying a little extra each time to keep room.
<!-- studies:end -->

**Status** records how far a claim has been checked.

- `exploring`: A question with initial evidence.
- `reproduced`: The supplied code reproduces the calculations or scores identified in the study. See each study for the scope and limits of the check.
- `audited`: A different AI system from the one that made the claim examined it, and its objections were resolved.
- `expert-confirmed`: A domain expert verified the result.
- `known`: Prior published work was found.
- `refuted`: The claim failed; kept here with the counterexample and reason.

**Novelty** is a separate label. It says nothing about whether a claim is correct.

- `no match found`: our search found no earlier report of the same result.
- `partly known`: part of the result, or a closely related one, was already published.
- `known`: the result was already published.
- `prior work unclear`: the search was not enough to say.

Refuted studies carry no novelty label. Details are in the `novelty` field of each `study.json`.

## Run it

Python 3.12, NumPy and SciPy. Running all checks takes a few minutes.

    pip install -r requirements.txt
    python tools/check.py --run all

## Take part

Everything here is open to use, test, and challenge. Contributions are welcome in any size:

- **Prior work**: point to an existing paper or result.
- **Counterexamples**: show where a claim or calculation fails.
- **Independent reproductions**: report what a separate implementation gives.

Open an issue or see [CONTRIBUTING.md](CONTRIBUTING.md) (English and Japanese are both welcome). If you work with an AI agent, have it read [AGENTS.md](AGENTS.md) first. Each study lists open next steps in `study.json`.

### Prompt examples for AI agents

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
