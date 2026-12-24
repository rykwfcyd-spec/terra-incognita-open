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

- **[Structures that stay invisible to small anonymous samples](studies/anonymous-sampling/)** `reproduced`  
  For a ladder network with 3m services and its twisted version, samples of fewer than m unnamed services have identical distributions. With k services the total variation distance is [2p(1−p)]^m C(k,m)/C(3m,m).
- **[A bigger cache that misses more, without blaming the start](studies/fifo-markov/)** `reproduced`  
  For a request stream that remembers only its last request, a FIFO cache of size 5 can miss more often in the long run than one of size 4 (46.23% against 41.19%), whatever the initial cache.
- **[How a local AI sorted boxes with different numbers of marks](studies/invented-marks/)** `reproduced`  
  Rescoring the six retained runs of a local 30B model gives 3/3 correct with 12 items and 64 mark values, and 0/3 with 24 items and 10 values. The full prompts are unavailable for independent review.
- **[A point two steps away can outrank a direct neighbour, even when all points look alike](studies/pagerank-distance/)** `reproduced`  
  In networks where every point has the same position, personalized PageRank can score a point two steps from the start above a direct neighbour. The smallest example found has 16 points and works at the common restart probability 0.15.
- **[The finer you read a two-letter record, the more hidden states it needs](studies/rotation-states/)** `reproduced`  
  For rotations other than multiples of half a turn in this family, 24 causes always explain the link between past and future. Yet a model needs exactly 8n hidden states when the built-in rotation is p/n of a turn in lowest terms, and infinitely many when it is irrational. Read at interval t, a rotation of √2−1 turns needs of order t^(−1/3) states in equilibrium.
- **[When alternating updates overtake two-block updates](studies/scan-order/)** `reproduced`  
  In numerical calculations for the Ising model on K33, K44 and the cube, alternating updates overtake two-block updates near inverse temperatures 0.419, 0.301 and 0.492, respectively.
- **[Choosing marks while observing pairs of services](studies/self-made-marks/)** `reproduced`  
  With two services per round and ten mark values, one independent random marking gives total variation distance at most 0.9^m for an m-rung ladder. The adaptive procedure classified all 40 trials at each of four tested lengths correctly.
- **[Timetables that look alike until a departure is cancelled](studies/timetable-outage/)** `reproduced`  
  Two periodic timetables can share all gaps and all pairwise time differences and still differ in the longest wait after s−1 cancellations by a factor of sM/(M+s−1), where M is the normal longest gap. This is the largest possible factor.
- **[Memory lengths that beat each other in a circle](studies/window-memory/)** `reproduced`  
  Two players learn matching pennies by the same rule and differ only in how many past moves they count. From random starts, 41 beats 65, 65 beats 111, and 111 beats 41 on average.
- **[Why memory lengths beat each other in a circle](studies/window-shape-rule/)** `reproduced`  
  The longer memory wins through a wave with two cycles. The wave is stable when the window weighs moves a quarter period from its centre more than the central one, and it pays the longer memory only while (W1+1)/(W2+1) < 3. Circles arise when each step is too short for this wave and the whole span is not.

### Known

- **[Known: five statistical dimensions, but six hidden states](studies/six-state-equilibrium/)** `known`  
  A two-letter record from a six-state equilibrium process has statistical rank 5, but no five-state process gives the same record, in or out of equilibrium.

### Refuted

- **[Refuted: the sign of the frequency response decides the reversal](studies/kernel-sign-rule/)** `refuted`  
  In the window-memory study, the longer memory keeps its winning orbit exactly as long as its window has a negative frequency response at the orbit’s frequency.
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

## Run it

Python 3.12 and NumPy. Running all checks takes a few minutes.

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
