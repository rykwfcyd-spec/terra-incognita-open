# Contributing

Issues and pull requests may be in English or Japanese. The published text of a study is in English. Only the front page also exists in Japanese; its study texts are in [studies/ja.json](studies/ja.json), and the check fails when the English title or summary changes without them.

## Right now

Accepted: prior work, counterexamples, independent reproductions and corrections for **existing** studies.
New studies: open an issue with the question first.

## Rules for a study

A study is a folder in `studies/` with at least three required files:

- `study.json`: a `title`, a `summary` for readers outside the field (two to four plain sentences; for a refuted claim, what was found), the exact `claim`, a `field` (`laws`, `networks`, `data`, `algorithms` or `games`), a `status`, a `basis` (any of `lean`, `proof`, `computation`, `data`, in this order: what the main claim rests on; [labels](README.md#labels)), **what would refute it**, closest prior work, a `novelty_label` (`no-match`, `partly-known`, `known`, `unclear` or `not-applicable`), weaknesses, AI systems used, what is needed next, and `evidence`: for each README section that states a result, where it is shown (`check:function`, a file in the study, or `argument` if the section itself proves it)
- `README.md`: the argument, readable without the code
- `check.py`: reproduces the stated results, fails if they do not hold, and finishes within 5 minutes without network access, secrets or files outside its folder
- `figure.svg` (optional): one figure below the summary, drawn from the data or the calculation by a function in [tools/figures.py](tools/figures.py)

`tools/check.py --write` copies the summary and labels into the front page, the top of the study and [studies/index.json](studies/index.json). Do not edit those parts by hand. A new study appears last in its field; a maintainer places it in [studies/order.json](studies/order.json). Run `python tools/check.py --write` and `python tools/check.py --run NAME` before opening a pull request.

## How a pull request is judged

1. Automatic: all fields are present, the script passes, every section names its evidence, every decimal number and percentage in the README is printed by `check.py` or is one of its inputs, and the text contains no working history or guesses ([rules](tools/evidence.py)).
2. A maintainer, usually with an AI system other than the one that made the claim, looks for counterexamples, known results and overstatements.
3. The maintainer decides. Merging means "worth keeping in the notebook", not "true".

AI-generated work is welcome if it is disclosed. Submissions should be concrete and checkable. One open pull request per person, please.

Do not include personal data, secrets, or material you have no right to publish. By contributing you agree to the licenses in the README.
