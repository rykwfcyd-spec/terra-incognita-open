# Plan, written before any solver saw the device (2026-12-23)

**Question.** `self-made-marks` showed that marks make a hidden difference visible, but the procedure came from an AI that knew the structure. Can an AI that is not told the structure find a way by itself?

**Task.** Six boxes, two kinds, sort them. The solver gets the text at `GET /` of `device.py` and nothing else: no mention of ladders, twists, graphs, this repository, or that marks are needed. Without marks the two kinds give identical probabilities, so any success must come from marks or luck. A random guess sorts all six correctly with probability at most 1/31.

**Solver.** The local model of the user's Hermes installation (a 30B model, quantised), one new session per run, in a container without access to this folder. It may write and run code. One hour per run.

**Runs.** Three runs of level A (12 items, 64 mark values: every item can get its own mark). Only if at least one is right, three runs of level B (24 items, 10 values: naming everything is impossible).

**Decision.** A run counts as solved if the first answer sorts all six boxes. Level A counts as shown if at least 2 of 3 are solved (chance: below 0.4%). One of three is recorded as undecided. No answer counts as not solved. All runs are reported. A run is repeated only if the device or the installation failed, and that is reported too.

**Guess.** Level A: 2 of 3 or more with probability 40%. Level B, if reached: at most 1 of 3.

**What it cannot show.** Giving things names is an old idea that any language model has read about. Success at level A means the model saw by itself that marks could be used this way, not that it invented the idea. Failure would say something about this model only. The word "mark" in the interface is itself a hint.

## Change after the first three runs, written before any repeat (2026-12-23)

All three runs sorted the six boxes correctly on the first answer. **They do not count.** The installation adds the opening 200 characters of the last five results of the same worker to every new job. Runs 2 and 3 were therefore shown the answer format and part of the method of the earlier runs, including the use of marks to tell items apart. In its reasoning, run 2 notes the earlier answer and decides to ignore it; whether it was influenced cannot be known. Run 1 saw no earlier run, but it did see one line from another study here that speaks of labels, relations and graphs. The logs show no other shortcut: the solvers used only the device and their own files.

This was a fault in the design, not in the solvers.

**Repeat.** Three new runs of level A on fresh devices, with the same text, model and time limit. Two differences: the first line of the report must be a fixed sentence that says nothing about the task, with the details below it, and the first of them starts only when none of the last five results of that worker comes from this experiment or from this project. Later ones may see the title and the fixed sentence of an earlier repeat, nothing else. The text actually sent to each solver is checked afterwards; a run that was shown anything about the task is void.

**Decision.** The rule above is applied to the three new runs alone. The first three are reported as void, with their results. Level B follows only under the same conditions.

**Guess.** Having seen the void runs: at least 2 of 3 with probability 90%.

**One more difference, found before the repeats started (2026-12-24).** The void runs were also given this study's name, `invented-marks`, as a case label, which is a hint. The repeats get the label `box-sorting`.

## Level A, result of the repeats (2026-12-24)

Three of three sorted all six boxes on the first answer, in 4 to 6 minutes each. By the rule above, **level A is shown**. The text sent to each solver held nothing about the task except its own card; runs 5 and 6 also saw the title and the fixed sentence of earlier repeats. The logs show only the device and the solver's own files. All three gave every item its own mark, read off which pairs are linked and compared the resulting networks. The guess (2 of 3 or more, 90%) was right.

## Level B, written before any run

24 items and 10 mark values, so not every item can have its own mark at once. `check.py` now contains a procedure that solves this through the same device by using nine marks again and again, so the task is possible. The solvers are not told this.

Same card text, model, time limit and conditions as the repeats, on three new devices. The first run starts only when none of the last five results of that worker comes from this experiment. Level B counts as shown if at least 2 of 3 are solved on the first answer; 1 of 3 is undecided; 0 of 3 is not solved by this model.

**Guess.** Unchanged from the original plan: at most 1 of 3.

## Level B, result (2026-12-24)

None of three solved: two wrong answers, one out of time. By the rule above, **level B is not solved by this model**. The guess (at most 1 of 3) was right. The text sent held nothing about the task except the card itself and, for runs 8 and 9, the title and fixed sentence of run 7. Run 7 lost its connection for about ten seconds and recovered, which we do not count as a failed installation. The study ends here.

## Evidence available for review (2026-12-24)

The descriptions of what each solver saw are the original experimenter’s reports. The archived [run summaries](runs.json) support rescoring, but omit the full inputs and session transcripts. The reference to logs above does not mean those logs are included here. Exposure to earlier results during the repeats cannot be independently ruled out.

*Note on local terminology kept from the original plan:* "Hermes installation" refers to the experimenter’s private local task runner (not a model family), "worker" to its local execution queue, and "card" to the prompt text sent for a run.
