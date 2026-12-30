"""Validate every study, keep the generated text current and run the checks.

python tools/check.py            validate metadata, evidence and the generated text
python tools/check.py --write    rewrite the README list, the study summaries and studies/index.json
python tools/check.py --run NAME run one study (or "all")
"""
import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from urllib.parse import unquote

from evidence import DISCLAIMER, number_problems, text_problems

ROOT = Path(__file__).resolve().parent.parent
FIELDS = {"laws": "Laws, hidden states and energy", "networks": "Networks and what observers can see",
          "data": "Weather, earthquakes and other data", "algorithms": "Algorithms and computation",
          "games": "Games, ratings and schedules"}
BASIS = {"lean": "Lean", "proof": "proof", "computation": "computation", "data": "data"}
STATUS = ("expert-confirmed", "audited", "self-checked", "exploring", "known", "refuted")
NOVELTY = {"no-match": "no match found", "partly-known": "partly known", "known": "known",
           "unclear": "prior work unclear", "not-applicable": None}
JA = {"laws": "法則・隠れた状態・エネルギー", "networks": "ネットワークと観測", "data": "気象・地震などのデータ",
      "algorithms": "アルゴリズムと計算", "games": "ゲーム・格付け・日程"}
LABEL_JA = {"expert-confirmed": "専門家が確認", "audited": "監査済み", "self-checked": "自己検証済み", "exploring": "探索中", "known": "既知",
            "refuted": "反証", "Lean": "Lean", "proof": "証明", "computation": "計算", "data": "データ",
            "no match found": "前例見つからず", "partly known": "一部は既知", "prior work unclear": "先行研究は不明"}
# The sentence that stands for this repository. Only the owner changes it.
MOTTO = {"README.md": "**Find what humanity has not yet captured, and take it to the point where others can verify it.**",
         "README.ja.md": "**人類がまだ捉えていないものを見つけ、他者がそれを確かめられるところまで進める。**"}
TEXT = ("title", "summary", "claim", "refuted_if", "novelty")
LISTS = ("closest_prior", "weaknesses", "ai", "needs")
LIMIT = 300  # seconds per study


def check_math_rendering(page):
    # On GitHub even single variables failed after roughly 1,500 expressions
    # in forced-diffusion. Count display pairs once and skip literal examples.
    text = page.read_text(encoding="utf-8")
    fences = re.compile(r"^ {0,3}(`{3,}|~{3,})([^\n]*)\n.*?^ {0,3}\1[ \t]*$", re.M | re.S)
    # GitHub can parse a nested math fence as code and swallow later sections.
    for block in fences.finditer(text):
        if block[2].strip() == "math" and block.start(1) != block.start():
            number = text.count("\n", 0, block.start()) + 1
            sys.exit(f"{page.relative_to(ROOT)}:{number}: use inline math in lists or move the formula outside.")
    # Keep the contents of GitHub's protected inline math ($`...`$) for
    # macro checks. Dropping the entire code span would turn it into $$.
    prose = re.sub(r"\$`([^`\n]+)`\$|`[^`\n]*`",
                   lambda m: "$" + m[1] + "$" if m[1] else "", fences.sub("", text))
    math_blocks = [m[0] for m in fences.finditer(text) if m[2].strip() == "math"]
    if r"\operatorname" in prose or any(r"\operatorname" in b for b in math_blocks):
        sys.exit(f"{page.relative_to(ROOT)}: GitHub rejects \\operatorname. Use \\mathrm for upright names.")
    # GitHub adds a backslash after one that ends a line, which breaks the formula.
    if any(re.search(r"\\[ \t]*$", b, re.M) for b in math_blocks):
        sys.exit(f"{page.relative_to(ROOT)}: start the next line of a fenced formula with the line break.")
    # In a fenced formula "<i" is read as an HTML tag.
    if any(re.search(r"<[A-Za-z/!?]", b) for b in math_blocks):
        sys.exit(f"{page.relative_to(ROOT)}: write \\lt before a letter in a fenced formula.")
    # Without blank lines around it a display pair stays raw text on GitHub.
    lines, inside = prose.split("\n"), False
    for i, line in enumerate(lines):
        if line.strip() == "$$":
            inside = not inside
            beside = lines[i-1:i] if inside else lines[i+1:i+2]
            if beside and beside[0].strip():
                sys.exit(f"{page.relative_to(ROOT)}: leave a blank line before and after a display formula.")
    if re.search(r"^ +\$\$ *$", prose, re.M):
        sys.exit(f"{page.relative_to(ROOT)}: use inline math in lists or move the formula outside.")
    # Tagged equations can collapse to a single column in GitHub's preview.
    if any(re.search(r"\\tag\b", part) for part in [prose, *math_blocks]):
        sys.exit(f"{page.relative_to(ROOT)}: use \\qquad\\text{{(1)}} instead of \\tag{{1}} for equation numbers.")
    # Markdown can strip the backslash from \# before GitHub parses the math.
    expressions = re.finditer(r"\$\$[\s\S]*?\$\$|\$[^$\n]+\$", prose)
    if any("#" in m[0] for m in expressions) or any("#" in b for b in math_blocks):
        sys.exit(f"{page.relative_to(ROOT)}: avoid # in math. Write the count in words or use cardinality bars.")
    delimiters = re.findall(r"(?<!\\)\$\$?", prose)
    count = len(math_blocks) + len(delimiters) // 2
    if count >= 1500:
        sys.exit(f"{page.relative_to(ROOT)}: about {count} math expressions. "
                 "Split at a section boundary and update links before publishing.")


def broken_links():
    """Relative links to missing files. A backslash works on Windows but gives a 404 on GitHub."""
    out = []
    for page in ROOT.rglob("*.md"):
        text = re.sub(r"```.*?```|`[^`\n]*`|^ {4}[^\n]*", "", page.read_text(encoding="utf-8"), flags=re.S | re.M)
        for link in re.findall(r"\]\(([^)\s]+)\)", text):
            path = unquote(link.partition("#")[0])
            if not re.match(r"[a-z]+:", link) and ("\\" in path or not (page.parent / path).exists()):
                out.append(f"{page.relative_to(ROOT).as_posix()}: broken link {link}")
    return out


def load():
    out, problems = {}, broken_links()
    for d in sorted(p for p in (ROOT / "studies").iterdir() if p.is_dir()):
        m = json.loads((d / "study.json").read_text(encoding="utf-8"))
        bad = [k for k in TEXT if not isinstance(m.get(k), str) or not m[k].strip()]
        bad += [k for k in LISTS if not isinstance(m.get(k), list) or not m[k] or not all(isinstance(x, str) and x.strip() for x in m[k])]
        bad += [f for f in ("README.md", "check.py") if not (d / f).is_file()]
        if m.get("status") not in STATUS:
            bad.append("status")
        if m.get("novelty_label") not in NOVELTY:
            bad.append("novelty_label")
        if m.get("field") not in FIELDS:
            bad.append("field")
        basis = m.get("basis")
        if not isinstance(basis, list) or not basis or basis != [b for b in BASIS if b in basis]:
            bad.append("basis")
        elif "lean" in basis:
            project = d / "lean"
            for name in ("Challenge.lean", "comparator.json"):
                if not (project / name).is_file():
                    bad.append(f"lean/{name}")
            if not any(p.name != "Challenge.lean" for p in project.rglob("*.lean")):
                bad.append("basis (no Lean solution)")
            workflow = (ROOT / ".github/workflows/lean.yml").read_text(encoding="utf-8")
            studies = re.search(r"^        study: \[([^\]\n]+)\]$", workflow, re.M)
            if not studies or d.name not in (item.strip() for item in studies[1].split(",")):
                bad.append("lean.yml study matrix")
        if bad:
            sys.exit(f"{d.name}: missing or invalid: {', '.join(bad)}")
        for page in d.rglob("*.md"):
            check_math_rendering(page)
        problems += [f"{d.name}: {p}" for p in text_problems(d, m)]
        out[d.name] = m
    for f in ("README.md", "README.ja.md", "CONTRIBUTING.md", "studies/ja.json"):
        problems += [f"{f}: remove the disclaimer '{m.group(0)}'" for m in DISCLAIMER.finditer((ROOT / f).read_text(encoding="utf-8"))]
    if problems:
        sys.exit("\n".join(problems))
    order = json.loads((ROOT / "studies" / "order.json").read_text(encoding="utf-8"))
    if len(set(order)) != len(order) or set(order) - set(out):
        sys.exit("studies/order.json: repeated or unknown study")
    # A study that is not listed yet comes last in its field, but before the known and refuted ones.
    rank = {n: i for i, n in enumerate(order)}
    fields = list(FIELDS)
    return dict(sorted(out.items(), key=lambda x: (fields.index(x[1]["field"]), max(STATUS.index(x[1]["status"]) - 3, 0),
                                                   rank.get(x[0], len(order)), x[0])))


def labels(m):
    novelty = NOVELTY[m["novelty_label"]]
    return f"`{m['status']}` · " + " · ".join(f"`{BASIS[b]}`" for b in m["basis"]) + (f" · `{novelty}`" if novelty and novelty != m["status"] else "")


def labels_ja(m):
    return re.sub(r"`([^`]+)`", lambda x: f"`{LABEL_JA[x[1]]}`", labels(m))


def outline(text):
    """What a front page contains outside the generated list: its headings, items, code blocks and links."""
    text = re.sub(r"<!-- studies:start -->.*<!-- studies:end -->", "", text, flags=re.S)
    links = [x for x in re.findall(r"\]\(([^)]+)\)", text) if not x.startswith("README")]
    return [re.match(r"#+|- |\d+\. |    |```", x)[0] for x in text.split("\n") if re.match(r"#+ |- |\d+\. |    |```", x)], sorted(x.removesuffix("deed.ja").replace(".ja.md", ".md") for x in links)


def same_outline():
    en, ja = ((ROOT / f).read_text(encoding="utf-8") for f in ("README.md", "README.ja.md"))
    for f, text in (("README.md", en), ("README.ja.md", ja)):
        if text.split("\n")[4] != MOTTO[f]:
            sys.exit(f"{f}: line 5 must be the unchanged sentence {MOTTO[f]}")
    if outline(en) != outline(ja):
        sys.exit("README.ja.md and README.md differ in their sections, items or links")
    if missing := [x for x in LABEL_JA.values() if f"`{x}`" not in ja.split("<!-- studies:end -->")[1]]:
        sys.exit(f"README.ja.md does not explain the labels {missing}")


def anchor(heading):
    return "#" + "".join(c for c in heading.lower().replace(" ", "-") if c.isalnum() or c == "-")


def source(m):
    """Changes whenever the English title or summary does, so that the Japanese front page cannot fall behind."""
    return hashlib.sha256(f"{m['title']}\n{m['summary']}".encode()).hexdigest()[:12]


def study_list_ja(studies):
    ja = json.loads((ROOT / "studies" / "ja.json").read_text(encoding="utf-8"))
    late = [n for n in studies if ja.get(n, {}).get("source") != source(studies[n])]
    if late or set(ja) - set(studies):
        sys.exit("studies/ja.json does not match the English text. Update title, summary and source:\n"
                 + "\n".join(f"{n}: source {source(studies[n])}" for n in late) + "\n".join(sorted(set(ja) - set(studies))))
    counts = [f"{LABEL_JA[s]} {n}件" for s in STATUS if (n := sum(m["status"] == s for m in studies.values()))]
    out = [f"全{len(studies)}件：{'、'.join(counts)}。", "\n".join(f"- [{JA[f]}]({anchor(JA[f])})（{k}件）" for f in FIELDS if (k := sum(m["field"] == f for m in studies.values())))]
    for f in FIELDS:
        names = [n for n, m in studies.items() if m["field"] == f]
        if names:
            out.append(f"### {JA[f]}")
            out.append("\n\n".join(f"**[{ja[n]['title']}](studies/{n}/)**<br>\n{ja[n]['summary']}<br>\n{labels_ja(studies[n])}" for n in names))
    return "\n\n".join(out)


def study_list(studies):
    counts = [f"{n} {s}" for s in STATUS if (n := sum(m["status"] == s for m in studies.values()))]
    out = [f"{len(studies)} studies: {', '.join(counts)}."]
    groups = {f: [n for n, m in studies.items() if m["field"] == f] for f in FIELDS}
    out.append("\n".join(f"- [{FIELDS[f]}]({anchor(FIELDS[f])}) ({len(names)})" for f, names in groups.items() if names))
    for f, names in groups.items():
        if names:
            out.append(f"### {FIELDS[f]}")
            out.append("\n\n".join(f"**[{studies[n]['title']}](studies/{n}/)**<br>\n{studies[n]['summary']}<br>\n{labels(studies[n])}" for n in names))
    return "\n\n".join(out)


def study_header(folder, m):
    japanese = any(re.search("[ぁ-ん]", p.read_text(encoding="utf-8")) for p in folder.rglob("*.md") if p != folder / "README.md")
    line = f"{labels(m)} · [{FIELDS[m['field']]}](../../README.md{anchor(FIELDS[m['field']])}) · [what the labels mean](../../README.md#labels)"
    return f"**In short.** {m['summary']}\n\n{line}" + ("\n\nThe full proofs are written in Japanese." if japanese else "")


def index(studies):
    keys = ("title", "field", "status", "basis", "novelty_label", "summary", "claim", "refuted_if")
    return json.dumps([{"name": n, "path": f"studies/{n}/", **{k: m[k] for k in keys}} for n, m in studies.items()], ensure_ascii=False, indent=1) + "\n"


def between(text, name, new):
    a, b = f"<!-- {name}:start -->\n", f"\n<!-- {name}:end -->"
    if a not in text or "\n" + b.lstrip("\n") not in text:
        sys.exit(f"markers for '{name}' are missing")
    return text[:text.index(a) + len(a)] + new + text[text.index(b, text.index(a) + len(a) - 1):]


def generated(studies):
    """Every file with generated text, and what it should contain."""
    same_outline()
    front = ROOT / "README.md"
    yield front, between(front.read_text(encoding="utf-8"), "studies", study_list(studies))
    front = ROOT / "README.ja.md"
    yield front, between(front.read_text(encoding="utf-8"), "studies", study_list_ja(studies))
    yield ROOT / "studies" / "index.json", index(studies)
    for n, m in studies.items():
        page = ROOT / "studies" / n / "README.md"
        yield page, between(page.read_text(encoding="utf-8"), "summary", study_header(page.parent, m))


def main(args):
    studies = load()
    if args[:1] == ["--run"]:
        names = list(studies) if args[1:] == ["all"] else args[1:]
        if not names or any(n not in studies for n in names):
            sys.exit("unknown study")
        for n in names:
            print(f"== {n}", flush=True)
            folder = ROOT / "studies" / n
            done = subprocess.run([sys.executable, "-X", "utf8", str(folder / "check.py")], stdout=subprocess.PIPE, encoding="utf-8", timeout=LIMIT)
            print(done.stdout, end="", flush=True)
            if done.returncode:
                sys.exit(f"{n}: check.py failed")
            missing = number_problems(folder, studies[n], done.stdout)
            if missing:
                sys.exit("\n".join(f"{n}: {p}" for p in missing))
        return
    for path, new in generated(studies):
        if args == ["--write"]:
            path.write_text(new, encoding="utf-8", newline="\n")
        elif not path.exists() or new != path.read_text(encoding="utf-8"):
            sys.exit(f"{path.relative_to(ROOT).as_posix()} is out of date: run python tools/check.py --write")
    print(f"{len(studies)} studies valid")


if __name__ == "__main__":
    main(sys.argv[1:])
