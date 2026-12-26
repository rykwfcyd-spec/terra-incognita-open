"""Validate every study, keep the generated text current and run the checks.

python tools/check.py            validate metadata, evidence and the generated text
python tools/check.py --write    rewrite the README list, the study summaries and studies/index.json
python tools/check.py --run NAME run one study (or "all")
"""
import json
import re
import subprocess
import sys
from pathlib import Path

from evidence import number_problems, text_problems

ROOT = Path(__file__).resolve().parent.parent
FIELDS = {"data": "Weather, earthquakes and other data", "games": "Games, ratings and schedules",
          "algorithms": "Algorithms and computation", "networks": "Networks and what observers can see",
          "hidden-states": "Hidden states, memory and energy"}
STATUS = ("expert-confirmed", "audited", "self-checked", "exploring", "known", "refuted")
NOVELTY = {"no-match": "no match found", "partly-known": "partly known", "known": "known",
           "unclear": "prior work unclear", "not-applicable": None}
TEXT = ("title", "summary", "claim", "refuted_if", "novelty")
LISTS = ("closest_prior", "weaknesses", "ai", "needs")
LIMIT = 300  # seconds per study


def load():
    out, problems = {}, []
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
        if bad:
            sys.exit(f"{d.name}: missing or invalid: {', '.join(bad)}")
        problems += [f"{d.name}: {p}" for p in text_problems(d, m)]
        out[d.name] = m
    if problems:
        sys.exit("\n".join(problems))
    return out


def labels(m):
    novelty = NOVELTY[m["novelty_label"]]
    return f"`{m['status']}`" + (f" · `{novelty}`" if novelty and novelty != m["status"] else "")


def anchor(heading):
    return "#" + "".join(c for c in heading.lower().replace(" ", "-") if c.isalnum() or c == "-")


def study_list(studies):
    counts = [f"{n} {s}" for s in STATUS if (n := sum(m["status"] == s for m in studies.values()))]
    out = [f"{len(studies)} studies: {', '.join(counts)}."]
    groups = {f: sorted((n for n, m in studies.items() if m["field"] == f), key=lambda n: (STATUS.index(studies[n]["status"]), n))
              for f in FIELDS}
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
    keys = ("title", "field", "status", "novelty_label", "summary", "claim", "refuted_if")
    return json.dumps([{"name": n, "path": f"studies/{n}/", **{k: m[k] for k in keys}} for n, m in studies.items()], ensure_ascii=False, indent=1) + "\n"


def between(text, name, new):
    a, b = f"<!-- {name}:start -->\n", f"\n<!-- {name}:end -->"
    if a not in text or "\n" + b.lstrip("\n") not in text:
        sys.exit(f"markers for '{name}' are missing")
    return text[:text.index(a) + len(a)] + new + text[text.index(b, text.index(a) + len(a) - 1):]


def generated(studies):
    """Every file with generated text, and what it should contain."""
    front = ROOT / "README.md"
    yield front, between(front.read_text(encoding="utf-8"), "studies", study_list(studies))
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
