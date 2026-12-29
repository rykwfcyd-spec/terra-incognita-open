# Refuted: the mates you miss are the mates you allow

<!-- summary:start -->
**In short.** Do chess players who overlook queen mates from a distance also allow them more often? Among 25,327 Lichess players there was no such link. The tendency in attack barely persists from one week to the next, even for the same player.

`refuted` · `data` · [Games, ratings and schedules](../../README.md#games-ratings-and-schedules) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

## Question

Some checkmates in one move put the queen next to the king, others deliver mate from a distance. A player may be worse at seeing one kind. If that is a personal blind spot, it should also show when the player defends: the same kind of mate is then overlooked as a threat. Training programs that pick defensive exercises from missed mates rely on such a link.

## Method

All rated games of April 2017 on Lichess with clock times. A position counts if exactly one move gives mate and the queen itself gives the check. *Near* means that the queen stands next to the king.

- **Attack, 1–14 April.** For each player, the rate of missed mates minus the rate expected from other players in similar positions, distant minus near. This is the attack score.
- **Defence, 15–21 April.** Eligibility uses the rest of April from the 15th onward. Only the first week of that period supplies the paired positions. The player has a move that allows such a mate and others that do not. Positions with a distant threat are paired with positions with a near threat of the same player, in order of time. Pairs in which exactly one of the two went wrong tell which kind is harder for this player.

A logistic model of these pairs contains the attack score, both ratings, clock, time control, material, the places of the kings, the number of legal and of losing moves, and the number of attacking chances. The comparison is within players, so general strength cancels. The link was expected to be an odds ratio of at least 1.10 per standard deviation of the observed attack score. Measurement error could attenuate a relationship with latent ability. With a link of 1.10 planted in made-up outcomes, all of ten 95% intervals lie above 1.

## Results

| | |
|---|---|
| players | 25,327 |
| pairs with exactly one failure | 79,166, from 18,213 players |
| odds ratio per standard deviation of the attack score | **0.985** (0.962 to 1.009) |
| the same without the other variables | 0.996 (0.978 to 1.015) |

An odds ratio of 1.10 is excluded.

The attack score itself hardly belongs to the player. Between the first and the second week it correlates by only 0.015 (0.002 to 0.029), with a median of 11 near and 5 distant chances per player in two weeks.

## What follows

A list of missed mates from two weeks of games says nothing useful about which mates the same player will allow. It says almost nothing even about the mates the player will miss in the following week.

## Prior work

[McIlroy-Young and co-authors (2022)](https://www.cs.toronto.edu/~ashton/pubs/maia-individual-kdd2022.pdf) show that individual players can be recognised from their moves. A [training site](https://www.auditchess.com/features/missed-mates) lists missed and allowed mates of a player. Here chances are counted as well as failures, and attack and defence are compared in separate periods.

## Data

[Lichess games of April 2017](https://huggingface.co/datasets/Lichess/standard-chess-games/tree/de4e636eddf568a9394cc01fb0b9e1da04a6babf/data/year%3D2017/month%3D04). `positions.cpp` finds the positions with [chess-library](https://github.com/Disservin/chess-library), `extract.py` runs it over the files, `build.py` makes `data.npz`. Players carry random numbers, not names.
