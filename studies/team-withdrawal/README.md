# When teams withdraw, how much rest is left?

<!-- summary:start -->
**In short.** In a tournament with one match at a time, how much rest is lost when teams withdraw and the gaps are closed? The shortest rest shrinks by at most one match per withdrawn team. In a round-robin of an even number of teams (at least eight) playing once each per round with the best possible rest, every single withdrawal costs that one match.

`self-checked` · `proof` · `computation` · `no match found` · [Games, ratings and schedules](../../README.md#games-ratings-and-schedules) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Team 1 plays twice with two matches between. Removing teams 2 and 3 in turn leaves one match of rest and then none.](figure.svg)

## Setting

Matches are played one after another in one place. The *rest* of a team is the number of matches between two of its own. When teams withdraw before the start, their matches are removed and the others move up in the same order. A *back-to-back* is a rest of 0.

## Any schedule: one match of rest per withdrawal

Let r ≥ 1 be the shortest rest in the full schedule. The worst withdrawal of at most t teams leaves a shortest rest of exactly **max(0, r − t)**, as long as someone still has two matches to play.

*Proof.* Among any r + 1 matches in a row no team appears twice. Take two matches of a team that follow each other after the withdrawal. At least r matches lay between them before. Each withdrawn team is in at most one of the first r of these, so at least r − t of them remain. For the converse take a rest of exactly r. The r matches in between share no team with each other or with the two matches around them. Withdraw one team from each of min(t, r) of them. ∎

So a rest of two matches is enough to survive one withdrawal without a back-to-back, and three are enough for two.

## Eight teams or more: every withdrawal hurts

In a round-robin of 2k teams, played in rounds, the longest rest that can be guaranteed is k − 2 ([Suksompong](https://arxiv.org/abs/1804.04504)). For k ≥ 4, in every schedule that reaches it, the withdrawal of **any** single team lowers the shortest rest to k − 3. No schedule can confine the risk to a few teams.

*Proof.* A team that plays match i of one round and match j of the next rests k − 1 + j − i matches, so j ≥ i − 1. The first match of a round needs a team that played second in the round before; otherwise it would be a rematch. This team rests exactly k − 2 matches, among them the matches 3 to k of the round before. In the same way a team from the last match of a round plays match k − 1 of the next, and its shortest rest contains matches 1 to k − 2 of that round. Take a round in the middle. Its first k − 2 and its last k − 2 matches lie in shortest rests, and for k ≥ 4 these cover the whole round. Every team plays in it, so every withdrawal shortens a shortest rest. ∎

With six teams this fails. In 01 23 45 03 24 15 34 12 05 13 25 04 35 02 14 the shortest rest is 1 and stays 1 when team 2 withdraws.

## Eight teams, two withdrawals

Eight teams, seven rounds, and a rest of two matches in the full schedule. Up to the names of the teams there are 560,128 such schedules with a given first round. All were listed.

- **At most 3 of the 28 pairs can withdraw without a back-to-back.** In every schedule at least 25 pairs cause one.
- **Which pairs to protect.** The three harmless pairs are always three separate pairs, two pairs that share a team and a separate one, or a chain of four teams. Suppose teams withdraw independently and exactly two do. Order them from the likeliest to the least likely, A, B, C and so on. Then a schedule that protects AB, AC and BD is best, whatever the exact probabilities.
- **Breaks after the withdrawal.** If breaks of one match can be inserted once the two teams are known, some schedules never need more than 4. No schedule manages with 3.
- **Breaks fixed in advance.** If breaks are tied to places in the original schedule, 6 are necessary and sufficient: one between any two rounds.

*Why AB, AC and BD.* The probability of a pair is proportional to the product of the odds of its teams; write AB for this product. For a chain, exchanging an outer team with an inner one of smaller odds never lowers the sum, so A and B are the inner teams, and AC + BD ≥ AD + BC. Three separate pairs give at most AB + CD + EF, which is not more. In the remaining shape, x with y and z and a separate pair uv, let y ≥ z and u ≥ v. If y ≥ v, replace uv by yu; otherwise replace xz by xu. The sum does not fall and the result is a chain. ∎

*Why 6.* Within a round nobody plays twice, so a break between rounds always suffices. Conversely, a team from the second match of a round plays first in the next. If one team from the third and one from the fourth match withdraw, it plays back-to-back unless there is a break between these two matches of its own. The six places do not overlap. ∎

A schedule that has three harmless pairs and never needs more than 4 breaks:

    01 23 45 67 | 02 14 36 57 | 04 12 37 56 | 24 07 16 35 | 47 06 13 25 | 46 03 27 15 | 34 26 05 17

A schedule whose harmless pairs form the best shape, with A = 3, B = 1, C = 4, D = 7:

    01 23 45 67 | 02 14 36 57 | 04 16 25 37 | 06 15 34 27 | 56 03 17 24 | 05 13 47 26 | 35 07 12 46

## Prior work

[Suksompong](https://arxiv.org/abs/1804.04504) introduced the guaranteed rest time for such tournaments and found its best value. [Van Bulck and Goossens](https://link.springer.com/article/10.1007/s10479-022-04957-0) study schedules with many free slots when venues or teams become unavailable for a while. Here the schedule has no free slots and teams leave altogether.
