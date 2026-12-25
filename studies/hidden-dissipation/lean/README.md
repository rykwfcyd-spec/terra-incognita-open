# Machine-checked proof: no finite equilibrium machine

**日本語要約**：「この二値の記録を正確に作る有限の機械はあるが、平衡にある有限の機械では作れない」ことを、証明検査プログラム Lean 4 で検証しました。未証明の仮定は残っていません。状態数を増やすと散逸がいくらでも小さくなること、m の6乗の法則、三つ目の記号の結果は、まだこの方法では検証していません。

## The checked statement

`record_needs_dissipation` in [Machine.lean](NoFiniteEquilibrium/Machine.lean): for every irrational α

1. some finite Markov chain, given explicitly, produces every reading of the two-letter record with the right probability;
2. no finite stationary Markov chain that does so satisfies detailed balance.

A reading is any finite list of waiting times and letters. The second part allows any finite number of states, any rates, states of probability zero and moves that do not change the letter.

## What to read

To trust the statement, read only the definitions; Lean checks the rest.

| File | Definitions |
| --- | --- |
| [Words.lean](NoFiniteEquilibrium/Words.lean) | `look`, `reading`, `prob`, `Forward` |
| [Record.lean](NoFiniteEquilibrium/Record.lean) | the record: `coef`, `turn`, `jump`, `move`, `gen`, `one`, `start`, `recordProb` |
| [Main.lean](NoFiniteEquilibrium/Main.lean) | `IsMachine`, `IsEquilibrium`, `Produces` |

The matrix `gen` describes how 136 prediction coordinates evolve. It is not itself a Markov chain, which is why part 1 matters: it shows that the numbers are the probabilities of a real process.

| File | Step of the [proof](../proofs/vanishing-dissipation.md) |
| --- | --- |
| [Words.lean](NoFiniteEquilibrium/Words.lean) | equal readings give equal inner products (section 2) |
| [Symmetry.lean](NoFiniteEquilibrium/Symmetry.lean) | the record is symmetric in time |
| [Cone.lean](NoFiniteEquilibrium/Cone.lean) | hidden symbols recovered from two letters (section 4) |
| [Rigid.lean](NoFiniteEquilibrium/Rigid.lean) | three kinds and the forced rotation (section 2) |
| [Kernel.lean](NoFiniteEquilibrium/Kernel.lean), [Machine.lean](NoFiniteEquilibrium/Machine.lean) | a finite machine with 32 phases and δ = 1/100 (section 3) |

One step differs from the written proof. To single out a symbol it uses powers of a short stay and the inequality between arithmetic and geometric means, in place of the limit of exp(tL).

## Not checked here

- That the dissipation can be made arbitrarily small, and the bounds of order m^(−3) and m^(−6).
- The positive infimum with three letters.
- The step from "not in detailed balance" to positive dissipation, which is immediate from the formula for σ.
- That these definitions express the question well. That is for a reader to judge.

## Run it

Install [elan](https://github.com/leanprover/elan), then in this folder:

    lake exe cache get
    lake build

The build uses Lean 4.36.0 and a fixed Mathlib commit, and takes several gigabytes of disk. It fails if a proof has a gap or uses an axiom other than Lean's three standard ones.

Written by Claude Opus 5.6 from the proof by GPT-6.3 Astra.
