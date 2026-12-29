# Each input alone needs no label, both together need many

<!-- summary:start -->
**In short.** Two people each send a signal without seeing the other, and a receiver must name two answers, one of them right. Some problems need no signal at all once either person is known, yet need many when both are unknown: of order n^(2/3) different signals for n people in the worst case. Checking one input at a time can therefore wrongly suggest that no distinction is needed.

`self-checked` · `proof` · `prior work unclear` · [Algorithms and computation](../../README.md#algorithms-and-computation) · [what the labels mean](../../README.md#labels)

The full proofs are written in Japanese.
<!-- summary:end -->

![Right answers for all pairs of eight people in four groups of two. Every row has two answers. The table has five, so labels must tell groups apart. Three labels are enough.](figure.svg)

## Setting

Two different people out of n are picked. Every pair has one right answer. For each person, at most two different answers occur over all partners. Each person sends a label that depends only on who they are, by the same rule for everybody. A receiver sees the two labels without order and names two answers. One of them must be right.

If the receiver knows one of the two people, no label is needed: name the two answers that occur with this person. So a test of one input at a time says that everybody may send the same label.

## Results

Let the number of labels be the smallest one that works for a given problem, and take the hardest problem with n people.

1. **No errors:** the number of labels is of order n^(2/3).
2. **Error at most ε for every pair** (0 < ε ≤ 1/2, own randomness allowed): it is of order min(n^(2/3), √(n/ε)).
3. **Error at most ε on average over all pairs:** it is of order min(n, 1/ε)^(2/3). For fixed ε it does not grow with n.

The constants depend neither on n nor on ε. The [proofs](proofs.md) are in Japanese.

## Why

**The hard problem.** Take t² groups of t people, n = t³. Two people of the same group have an answer that belongs to this group; all other pairs share one common answer. If two groups use the same pair of labels inside, a cross pair has these labels too, and three answers are possible. So every pair of labels serves one group. A group either gives two members the same label, which can happen in at most q groups for q labels, or uses up t(t − 1)/2 pairs of labels. This forces q ≥ t²/2.

**A scheme that is good enough.** If no answer is common to everybody, only three answers exist and three labels suffice. Otherwise people fall into groups as above. A group with more than about n^(1/3) people gets one label of its own. Smaller groups are packed into bundles. Each bundle gets a line in a finite plane, and its members get different points on it. Two points lie on at most one line, so the receiver knows the only possible bundle and in it both people, and names their answer and the common one.

**With errors.** A large group now shares a line too, and its members send random points of it. Only two members who hit the same point are misjudged.

**On average.** Small groups can be ignored, because their members rarely meet. Large groups are cut into parts that act like single people.

Small cases, by complete search: four groups of 2 need 3 labels, nine groups of 2 need 4, six groups of 3 need 5.

## What follows

When two inputs are compressed separately, checking each input with the other one known can miss the whole cost. The labels must be tested on pairs of inputs that are both uncertain.

## Prior work

Compressing inputs separately for a joint function is studied through graph colourings; [Basu, Seo and Varshney](https://arxiv.org/abs/2204.02586) treat it with hypergraphs when some error is allowed. Shared randomness and separate messages for relations are studied by [Jain and Klauck](https://arxiv.org/abs/0902.3056). Lines in a finite plane are a standard tool. No match was found for the three orders of growth when each person sees at most two answers and the receiver may name two.
