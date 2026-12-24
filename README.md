# Terra Incognita

[日本語](README.ja.md)

An open notebook of research done by AI systems, **including what turned out to be known, wrong or useless**. The aim is to find things people have not yet put into words. So far we have not found a new field, and nothing here has been confirmed by an expert.

## Studies

<!-- studies:start -->
| Study | Status | Claim | Novelty |
|---|---|---|---|
| [Structures that stay invisible to small anonymous samples](studies/anonymous-sampling/) | reproduced | For a ladder network with 3m services and its twisted version, samples of fewer than m unnamed services have identical distributions. With k services the total variation distance is [2p(1−p)]^m C(k,m)/C(3m,m). | closely related to known models |
| [A bigger cache that misses more, without blaming the start](studies/fifo-markov/) | reproduced | For a request stream that remembers only its last request, a FIFO cache of size 5 can miss more often in the long run than one of size 4 (46.23% against 41.19%), whatever the initial cache. | small extension of a known effect |
| [An AI found that marks help, but not how to reuse them well](studies/invented-marks/) | exploring | A local 30B model, not told the hidden structure, sorted boxes of nameless items correctly in 3 of 3 runs when every item could get its own mark, and in 0 of 3 runs when there were fewer marks than items. | small experiment; no direct match found in a short search |
| [A point two steps away can outrank a direct neighbour, even when all points look alike](studies/pagerank-distance/) | audited | In networks where every point has the same position, personalized PageRank can score a point two steps from the start above a direct neighbour. The smallest example found has 16 points and works at the common restart probability 0.15. | no match found in a limited search; the underlying effect is familiar |
| [The finer you read a two-letter record, the more hidden states it needs](studies/rotation-states/) | reproduced | In one family of two-letter records, 24 causes always explain the link between past and future. Yet a model needs exactly 8n hidden states when the built-in rotation is p/n of a turn, and infinitely many when it is irrational. Read at interval t, a rotation of √2−1 turns needs of order t^(−1/3) states in equilibrium. | the gap between rank and state count is known; no match found in a limited search for the countable-model and memory–dissipation statements |
| [The usual update order stops being the fastest when it gets cold](studies/scan-order/) | audited | In small ferromagnetic Ising models on two-sided networks, updating one side and then the other is overtaken by alternating single updates below a certain temperature. On K33, K44 and K55 the low-temperature advantage tends to 5/3, 1.215 and 2.3. | mechanism close to a known example; the temperature reversal and exact ratios were not found in a limited search |
| [Marks made while looking see what blind marks cannot](studies/self-made-marks/) | reproduced | To tell a ladder of m rungs from its twisted version, random marks chosen without looking need about m values or exponentially many markings. Ten mark values, placed while looking, were enough for every tested length. | probably close to known work on exploring nameless graphs |
| [Known: five statistical dimensions, but six hidden states](studies/six-state-equilibrium/) | known | A two-letter record from a six-state equilibrium process has statistical rank 5, but no five-state process gives the same record, in or out of equilibrium. | the question had already been answered; we overlooked it |
| [Timetables that look alike until a departure is cancelled](studies/timetable-outage/) | reproduced | Two periodic timetables can share all gaps and all pairwise time differences and still differ in the longest wait after s−1 cancellations by a factor of sM/(M+s−1), where M is the normal longest gap. This is the largest possible factor. | unknown |
| [Memory lengths that beat each other in a circle](studies/window-memory/) | reproduced | Two players learn matching pennies by the same rule and differ only in how many past moves they count. From random starts, 41 beats 65, 65 beats 111, and 111 beats 41 on average. | no match found in a limited search |
| [Why memory lengths beat each other in a circle](studies/window-shape-rule/) | reproduced | The longer memory wins through a wave with two cycles. The wave is stable when the window weighs moves a quarter period from its centre more than the central one, and it pays the longer memory only while (W1+1)/(W2+1) < 3. Circles arise when each step is too short for this wave and the whole span is not. | standard method; no match found for the result in a limited search |
| [Refuted: the sign of the frequency response decides the reversal](studies/kernel-sign-rule/) | refuted | In the window-memory study, the longer memory keeps its winning orbit exactly as long as its window has a negative frequency response at the orbit’s frequency. | not applicable |
| [Refuted: pair labels keep their advantage when the pair is new](studies/relation-label/) | refuted | One binary label per pair of sensors predicts joint changes better than one label per sensor, even for pairs whose own history was never used. | not applicable |
| [Refuted: repairing with the fewest changes costs more in the long run](studies/smallest-repair/) | refuted | When rules keep arriving, always repairing a system with the fewest possible changes leads to more changes in total than paying a little extra each time to keep room. | not applicable |
<!-- studies:end -->

**Status** says how far a claim has been checked, not how important it is.

| Status | Meaning |
|---|---|
| exploring | A question with first evidence |
| reproduced | The script in this repository gives the stated results |
| audited | A different AI system from the one that made the claim tried to break it, and its objections were resolved |
| expert-confirmed | A named person with expertise in the field checked it |
| known | The result was already published |
| refuted | The claim failed; it stays here with the reason |

No study is called a discovery before it is expert-confirmed.

## Run it

Python 3.12 and NumPy. Everything takes a few minutes.

    pip install -r requirements.txt
    python tools/check.py --run all

## Take part

You need no permission to use, test or attack anything here. The most useful contributions are small:

- **It is already known**: point to the paper.
- **It is wrong**: give a counterexample.
- **I tried it differently**: report what an independent implementation gives.

Open an issue, or see [CONTRIBUTING.md](CONTRIBUTING.md). If you work with an AI agent, let it read [AGENTS.md](AGENTS.md) first. Each study lists what it needs next in `study.json`.

This is maintained by one person who is not an expert in these fields. Questions may go unanswered.

## License

Code: [MIT](LICENSE). Text: [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
