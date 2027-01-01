# Machine-checked proofs: finite machines and hidden dissipation

## The checked statements

In [Machine.lean](NoFiniteEquilibrium/Machine.lean) and [Results.lean](NoFiniteEquilibrium/Results.lean). A reading is any finite list of waiting times and letters. A machine is any finite stationary Markov chain: any number of states, any rates, states of probability zero and moves that do not change the letter are allowed.

| Theorem | Statement |
| --- | --- |
| `record_needs_dissipation` | For every irrational α some finite machine produces the two-letter record, and none that does so satisfies detailed balance. |
| `zero_infimum` | For every irrational α the dissipation of such machines comes arbitrarily close to 0, but with at most m states it stays above a positive constant. |
| `sixth_power` | For α = √2 − 1 the least dissipation with at most m states lies between a·m^(−6) for all m ≥ 1 and b·m^(−6) for all m ≥ 800, with constants a, b > 0. |
| `positive_infimum` | For every irrational α and 0 < ρ < 1 the infimum for the three-letter record is 2ρ·artanh ρ > 0, and with at most m states the excess stays above a positive constant. |
| `sixth_power_excess` | For α = √2 − 1 that excess lies between a·m^(−6) for all m ≥ 1 and b·m^(−6) for all m ≥ 802, with constants that do not depend on ρ. |

Bounds for general α, in terms of ‖nα‖ / n², are `dissipation_lower`, `dissipation_upper` and `three_lower`. The constants a and b are not computed.

## What to read

[Challenge.lean](Challenge.lean) fixes the five theorem statements and the definitions they use. The files below contain the corresponding definitions on the proof side.

| File | Definitions |
| --- | --- |
| [Words.lean](NoFiniteEquilibrium/Words.lean) | `look`, `reading`, `prob`, `Forward` |
| [Record.lean](NoFiniteEquilibrium/Record.lean) | the two-letter record: `coef`, `turn`, `jump`, `move`, `gen`, `one`, `start`, `recordProb` |
| [Main.lean](NoFiniteEquilibrium/Main.lean) | `IsMachine`, `IsEquilibrium`, `Produces` |
| [Dissipation.lean](NoFiniteEquilibrium/Dissipation.lean) | `cost`, `dissipation` (infinite if a move is possible in one direction only) |
| [Three.lean](NoFiniteEquilibrium/Three.lean) | the three-letter record: `attach`, `mean3`, `col3`, `one3`, `share`, `lamb`, `gen3`, `recordProb3`, `Produces3` |
| [Results.lean](NoFiniteEquilibrium/Results.lean) | `Achieves`, `Achieves3` |

The matrices `gen` and `gen3` describe how prediction coordinates evolve. They are not themselves Markov chains, which is why the existence of machines matters: it shows that the numbers are the probabilities of a real process.

| Files | Step |
| --- | --- |
| Words, Match | equal readings give equal inner products |
| Symmetry, Cone, Rigid | no equilibrium machine: symmetry in time, hidden symbols, three kinds and the forced rotation |
| Kernel, Machine | a finite machine with 32 phases and δ = 1/100 |
| Compare, Mass, Family, Rep, Separate, Symbols, Kinds | lower bound: comparison of forward and backward moves through their geometric mean, and approximate versions of the hidden symbols and the three kinds |
| Loop, Rotate, Cycle | lower bound: a nearly rotating matrix on m states and the angle it can reach |
| Ring, Design, Upper | upper bound: machines with 8(n + 16) states |
| Three, Border, ThreeMain | the third letter, the cost of the edges into and out of it, and the remaining cost |

## Differences from the written proofs

- To single out a symbol, powers of a short stay and the inequality between arithmetic and geometric means replace the limit of exp(tL).
- The lower bound works with resolvents of matrices instead of measures on paths, and with a shortest-path potential instead of a decomposition into cycles.
- In the cost of the third letter, a tangent line in the square of the imbalance replaces Jensen's inequality.

The machines for the upper bound follow the second note and have the same number of states.

## Not checked here

- The rewriting of the bounds for general α as a number of states needed for a given dissipation, and the order κ^(−1/7) with a price per state.
- The m^(−3) family of the first note.
- For the three-letter record, symmetry in time is checked as a property of its generator (`gen3_reversible`), not as a statement about reversed readings.

## Definition checks

For every rational q, [`rational_equilibrium`](Witnesses.lean) gives a machine with 8(21d + 16) states, where d is the positive denominator of q. Taking n = 21d makes nq an integer, so the rotation error in `dissipation_upper` vanishes. The bound on each pair's squared difference of square-root flows then forces detailed balance. The machine produces the same record specified by `Produces` at q. This reverses the nonexistence conclusion of `record_needs_dissipation` when the angle parameter is rational.

## Run it

Install [elan](https://github.com/leanprover/elan), then in this folder:

    lake exe cache get
    lake build

On Linux with bubblewrap, run `lake comparator` to compare the proofs with [Challenge.lean](Challenge.lean) under the axiom policy in [comparator.json](comparator.json).

The build uses Lean 4.36.0 and a fixed Mathlib commit, and takes several gigabytes of disk. It fails if one of the five theorems depends on a gap or on an axiom other than Lean's three standard ones.
