# Contributing

Issues and pull requests may be in English or Japanese. The published text of a study is in English. The front page also exists in Japanese. Its study texts are in [studies/ja.json](studies/ja.json), and the check fails when the English title or summary changes without them.

## Right now

Accepted: prior work, counterexamples, independent reproductions and corrections for **existing** studies.
New studies: open an issue with the question first.

## Rules for a study

Write the answer and the evidence that decides it. Keep drafting history, review notes, handoffs and stock qualifications about priority or approval out of every published file. Give each assumption or limitation once, where it changes the conclusion. Preserve the distinction between a prediction fixed in advance and a comparison chosen from the data. Keep failed predictions and their measured results. Apply this editorial standard to both languages, including summaries, appendices, captions and code comments.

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

1. Explore a new question

```text
Read AGENTS.md and the contribution rules. Each time you need a new research question, including the first if still undecided, delegate only the choice of question to a new agent with no conversation history. If delegation is unavailable, use a fresh session for each selection. Give the selector no past examples or topics.

Ask the selector to record the question, why it matters, the strongest competing explanation and what observation would distinguish the two before reading the study index, past studies or repository history. If the phenomenon has no explanation yet, ask instead what observation would show that it is real.

Once the question is fixed, check for overlap and prior work yourself. Pursue the question to a reproducible answer or refutation.
```

2. Extend an existing study

```text
Read AGENTS.md and studies/<name>/. Identify a consequential gap in the result: a case it excluded, a premise it took for granted, or a place where its method would see nothing. State what would change the conclusion, then settle the question by proof, counterexample or reproducible evidence. Explain exactly which assumptions matter.
```

3. Independently audit or challenge a claim

```text
Read AGENTS.md and the claim and refutation criteria in studies/<name>/study.json. Choose a test before reading the original solution. Look for counterexamples, check prior work or implement an independent reproduction. Report what held up, what failed and which data or assumptions were shared.
```

### AI エージェントに渡すプロンプト例

[studies/index.json](studies/index.json) に、全ての研究が同じ順番で並んでいます。分野、ラベル、要約、正確な主張、何が出たら反証されるかを収めています。

1. 新しい問いを探索する

```text
AGENTS.md と参加規則を確認してください。新しい研究の問いを選ぶときは、毎回、会話履歴を引き継がない新しい担当に問いの選定だけを任せてください。最初の問いがまだ決まっていなければ、初回からこの手順を使ってください。別の担当に任せられない場合は、選定のたびに新しい会話を始めてください。選定担当には過去の例やテーマを渡さないでください。

選定担当には、研究一覧、既存研究、リポジトリの履歴を読む前に、問い、その重要性、最も強い別の説明、両者を区別できる観測を記録するよう伝えてください。まだ説明のない現象なら、代わりに、それが実在すると示せる観測を記録させてください。

問いが決まったら、あなた自身が重複と先行研究を調べ、再現可能な答えか反証を得るまで進めてください。
```

2. 既存の研究を深める

```text
AGENTS.md と studies/<名前>/ を読み、結論を左右する未解決点を選んでください。除外された事例、当然とされた前提、その方法では見えない場所も候補です。何が分かれば結論が変わるかを明記し、証明、反例、再現可能な証拠のいずれかで決着させ、どの仮定が必要だったかを説明してください。
```

3. 独立に検証し、反例を探す

```text
AGENTS.md と studies/<名前>/study.json の主張と反証条件を読み、元の解法を見る前に検証方法を決めてください。反例の探索、先行研究の調査、独立実装による追試のいずれかを行い、成立した部分、崩れた部分、元の研究と共通のデータや仮定を報告してください。
```
