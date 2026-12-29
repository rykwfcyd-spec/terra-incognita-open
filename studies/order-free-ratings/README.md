# A rating that does not depend on the order of games cannot see how strong the opponents were

<!-- summary:start -->
**In short.** If a rating reads and updates only the two players of each game and the order of games does not matter, it cannot take the strength of opponents into account. To do so, it must depend on the order or also update players who did not play. In 5,273,971 Lichess games, the median effect of judging opponents was 25.7 points, about the same as the 24.4 points caused by reordering the games.

`self-checked` · `proof` · `data` · `no match found` · [Games, ratings and schedules](../../README.md#games-ratings-and-schedules) · [what the labels mean](../../README.md#labels)
<!-- summary:end -->

![Rank correlation with the Lichess rating: 0.32 for own games only, 0.60 for Elo in random order, 0.64 for Elo in file order, 0.87 for all games fitted together.](figure.svg)

## Question

Elo updates the two players of each game and nobody else. Its values depend on the order in which games are processed. Can a better formula of the same kind remove that dependence?

## Theorem

Each player holds a state of any kind and size. After each game, states are updated by a fixed rule. The distance between players is counted along games, so two opponents have distance 1.

1. **Only the two players are read and updated.** If the final states do not depend on the order, the final state of a player is determined by the results of that player's own games and the initial states of the player and the opponents.
2. **Players up to distance k from the two are updated, using only the states of this group.** If the final states do not depend on the order, the final state of player i is determined by the games played by those within distance k of i and the initial states of the players in these games. Conversely, every rating determined by these games can be computed in this way.

**Proof.** Process the games of those within distance k of i first. Each remaining game is between two players at distance more than k from i, so it does not update i; distances measured with only some of the games are never smaller than with all of them. Since the order does not matter, the state reached after the first part is the final one. Statement 1 is the case k = 0.

For the converse, let every player remember the games played by those within distance k. Suppose a new game between a and b brings another game h within the range of a player p. The path from p to a player of h then runs through the new game, say from a to b, and its remaining part is shorter than k. So b already remembers h, and p, being within distance k of a, takes part in the update. ∎

**Corollary.** Let everybody start in the same state. For any rating of the first kind, the credit for opponents, meaning the difference between a player's value and the value obtained from that player's own games alone, is at most the spread of the player's value over all orders. Processing the own games first makes the credit vanish.

## Real games

All rated games of one month on Lichess with an estimated duration of 180 to 479 seconds: 5,273,971 games of 141,776 players. Everybody starts at 1500 and Elo uses K = 20. For the 59,972 players with at least 30 games, the rank correlation with their Lichess rating at the start of the month is:

| method | rank correlation |
|---|---|
| Elo on the own games only | 0.321 |
| Elo, games in random order | 0.597 |
| Elo, games in file order | 0.637 |
| all games fitted together (Bradley–Terry) | 0.870 |

The median credit for opponents is 25.7 points. The median standard deviation of a player's value between random orders is 24.4 points. What Elo learns about opponents is as large as its dependence on the order.

## What follows

A rating that rewards strong opponents has three options: accept that the order matters, update people who did not play, or fit all games together. No formula that touches only the two players avoids the choice.

## Prior work

That Elo depends on the order, and that averaging over orders helps, is known; see [Elo Uncovered](https://arxiv.org/abs/2311.17295). [Opponent Indifference in Rating Systems](https://arxiv.org/abs/2209.03950) studies limits on ratings in which players gain nothing by choosing opponents. [Csató](https://arxiv.org/abs/1701.06539) shows that natural axioms for ranking a whole tournament conflict. The theorem here concerns game-by-game updates and the reach of each update.

## Limits

The theorem requires exact agreement over all orders. For methods with a small dependence, only the corollary applies. File order can differ from chronological order by start time. The numbers belong to one month, one K and equal starting values.

## Data

[Lichess games of April 2017](https://huggingface.co/datasets/Lichess/standard-chess-games/tree/de4e636eddf568a9394cc01fb0b9e1da04a6babf/data/year%3D2017/month%3D04). `data.npz` contains ratings in random order of players, without names; `build.py` makes it.
