# Contributing / 参加方法

日本語でも英語でも構いません。 Japanese and English are both fine.

## Right now

Accepted: prior work, counterexamples, independent reproductions and corrections for **existing** studies.
New studies: open an issue with the question first. 新しい研究は、まず Issue で問いを出してください。

## Rules for a study

A study is a folder in `studies/` with at least three required files:

- `study.json`: one-sentence claim, **what would refute it**, closest prior work, a `novelty_label` (`no-match`, `partly-known`, `known`, `unclear` or `not-applicable`), weaknesses, AI systems used, what is needed next, and `evidence`: for each README section that states a result, where it is shown (`check:function`, a file in the study, or `argument` if the section itself proves it)
- `README.md`: the argument, readable without the code
- `check.py`: reproduces the stated results, fails if they do not hold, and finishes within 5 minutes without network access, secrets or files outside its folder

Run `python tools/check.py --write` and `python tools/check.py --run NAME` before opening a pull request.

## How a pull request is judged

1. Automatic: all fields are present, the script passes, every section names its evidence, every decimal number and percentage in the README is printed by `check.py` or is one of its inputs, and the text contains no working history or guesses ([rules](tools/evidence.py)).
2. A maintainer, usually with an AI system other than the one that made the claim, looks for counterexamples, known results and overstatements.
3. The maintainer decides. Merging means "worth keeping in the notebook", not "true".

AI-generated work is welcome if it is disclosed. Submissions should be concrete and checkable. One open pull request per person, please.

Do not include personal data, secrets, or material you have no right to publish. By contributing you agree to the licenses in the README.
