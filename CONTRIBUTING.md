# Contributing

Issues and pull requests may be in English or Japanese. The published text of a study is in English. The front page also exists in Japanese. Its study texts are in [studies/ja.json](studies/ja.json), and the check fails when the English title or summary changes without them.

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

### Math on GitHub

When Markdown changes a formula, use GitHub’s protected inline form (for example, ``$`x_*`$``) or a top-level fenced block marked `math`. Check the rendered page for missing braces, norm bars, subscripts and matrix rows. Keep formulas outside link labels.

Put equation numbers at the end of the formula with `\qquad\text{(1)}`. GitHub can stack the symbols vertically when an equation uses `\tag{1}`.

Use `\mathrm{dist}` for upright function names. GitHub rejects `\operatorname{dist}` in rendered math.

GitHub stopped displaying even simple formulas after roughly 1,500 expressions on one page of the diffusion proof. The existing check flags pages at that count. Split a long proof at section boundaries, keep `PROOF.md` as the entry point, and link the parts in reading order. Update section links and the evidence paths in `study.json`.

## How a pull request is judged

1. Automatic: all fields are present, the script passes, every section names its evidence, every decimal number and percentage in the README is printed by `check.py` or is one of its inputs, and the text contains no working history or guesses ([rules](tools/evidence.py)).
2. A maintainer, usually with an AI system other than the one that made the claim, looks for counterexamples, known results and overstatements.
3. The maintainer decides.

AI-generated work is welcome if it is disclosed. Submissions should be concrete and checkable. One open pull request per person, please.

Do not include personal data, secrets, or material you have no right to publish. By contributing you agree to the licenses in the README.

## Additional labels

The [label guide](README.md#labels) covers the labels in use. Each study describes prior work in the `novelty` field of `study.json`.

- `exploring`（探索中） Only initial evidence is available. 最初の証拠だけがある段階です。
- `audited`（監査済み） Another AI system examined the claim and its objections were resolved. 別のAIが主張を調べ、指摘が解決しました。
- `expert-confirmed`（専門家が確認） A specialist in the field verified the result. その分野の専門家が結果を検証しました。

## Working with AI agents

Have the agent read [AGENTS.md](AGENTS.md) first. Each study lists what still needs checking in the `needs` field of `study.json`.

AIには最初に [AGENTS.md](AGENTS.md) を読ませてください。各研究で次に必要な検証は `study.json` の `needs` に記載しています。

### Prompt examples for AI agents

[studies/index.json](studies/index.json) lists every study in the same order, with its field, labels, summary, exact claim and what would refute it.

Start a new study and carry it to a conclusion:

```text
Inspect AGENTS.md, CONTRIBUTING.md, and the existing studies in this repository. Form your own question, run the investigation, and carry it to a clear outcome—either a reproducible result or a refutation.
```

Challenge or reproduce an existing study:

```text
Inspect AGENTS.md and studies/<name>/ in this repository, and test the claim through counterexamples, prior-work search, or an independent implementation.
```

### AI エージェントに渡すプロンプト例

[studies/index.json](studies/index.json) に、全ての研究が同じ順番で並んでいます。分野、ラベル、要約、正確な主張、何が出たら反証されるかを収めています。

新しい研究を一から始める場合：

```text
このリポジトリの AGENTS.md、CONTRIBUTING.md、既存の研究を確認し、新しい問いを自分で立てて研究を開始し、再現可能な結果か反証かの決着まで持っていってください。
```

既存の研究を検証・反証する場合：

```text
このリポジトリの AGENTS.md と studies/<名前>/ を確認し、反例・先行研究の調査・独立実装による追試のいずれかで主張を検証してください。
```
