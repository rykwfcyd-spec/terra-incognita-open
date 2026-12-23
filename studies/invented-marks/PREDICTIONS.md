# Plan, written before any solver saw the device (2026-12-23)

**Question.** `self-made-marks` showed that marks make a hidden difference visible, but the procedure came from an AI that knew the structure. Can an AI that is not told the structure find a way by itself?

**Task.** Six boxes, two kinds, sort them. The solver gets the text at `GET /` of `device.py` and nothing else: no mention of ladders, twists, graphs, this repository, or that marks are needed. Without marks the two kinds give identical probabilities, so any success must come from marks or luck. A random guess sorts all six correctly with probability at most 1/31.

**Solver.** The local model of the user's Hermes installation (a 30B model, quantised), one new session per run, in a container without access to this folder. It may write and run code. One hour per run.

**Runs.** Three runs of level A (12 items, 64 mark values: every item can get its own mark). Only if at least one is right, three runs of level B (24 items, 10 values: naming everything is impossible).

**Decision.** A run counts as solved if the first answer sorts all six boxes. Level A counts as shown if at least 2 of 3 are solved (chance: below 0.4%). One of three is recorded as undecided. No answer counts as not solved. All runs are reported. A run is repeated only if the device or the installation failed, and that is reported too.

**Guess.** Level A: 2 of 3 or more with probability 40%. Level B, if reached: at most 1 of 3.

**What it cannot show.** Giving things names is an old idea that any language model has read about. Success at level A means the model saw by itself that marks could be used this way, not that it invented the idea. Failure would say something about this model only. The word "mark" in the interface is itself a hint.
