"""Validate every study, keep the README lists current and run the checks.

python tools/check.py            validate metadata, evidence and the README lists
python tools/check.py --write    rewrite the README lists
python tools/check.py --run NAME run one study (or "all")
"""
import json
import subprocess
import sys
from pathlib import Path

from evidence import number_problems, text_problems

ROOT = Path(__file__).resolve().parent.parent
STATUS = {"exploring": "探索中", "reproduced": "再現済み", "audited": "監査済み",
          "expert-confirmed": "専門家が確認", "known": "既知と判明", "refuted": "反証された"}
NOVELTY = {"no-match": ("no match found", "前例見つからず"), "partly-known": ("partly known", "一部は既知"),
           "known": ("known", "既知"), "unclear": ("prior work unclear", "先行研究は未確認"), "not-applicable": None}
TEXT = ("title_en", "title_ja", "claim_en", "claim_ja", "refuted_if", "novelty")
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
        if bad:
            sys.exit(f"{d.name}: missing or invalid: {', '.join(bad)}")
        problems += [f"{d.name}: {p}" for p in text_problems(d, m)]
        out[d.name] = m
    if problems:
        sys.exit("\n".join(problems))
    return out


GROUPS = (
    (("expert-confirmed", "audited", "reproduced", "exploring"),
     {"en": "### Open and reproduced", "ja": "### 検証中・再現済み"}),
    (("known",), {"en": "### Known", "ja": "### 既知と判明"}),
    (("refuted",), {"en": "### Refuted", "ja": "### 反証された"}),
)
ORDER = {s: i for i, s in enumerate(("expert-confirmed", "audited", "reproduced", "exploring", "known", "refuted"))}


def study_list(studies, lang):
    sections = []
    for statuses, heading in GROUPS:
        items = [(n, m) for n, m in studies.items() if m["status"] in statuses]
        if not items:
            continue
        items.sort(key=lambda x: (ORDER[x[1]["status"]], x[0]))
        rows = [heading[lang], ""]
        for name, m in items:
            status = m["status"] if lang == "en" else STATUS[m["status"]]
            label = NOVELTY[m["novelty_label"]]
            tag = f" · `{label[lang == 'ja']}`" if label and m["status"] != "known" else ""
            lines = [f"- **[{m['title_' + lang]}](studies/{name}/)** `{status}`{tag}", f"  {m['claim_' + lang]}"]
            rows.append("  \n".join(lines))
        sections.append("\n".join(rows))
    return "\n\n".join(sections)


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
    for file, lang in (("README.md", "en"), ("README.ja.md", "ja")):
        path = ROOT / file
        text = path.read_text(encoding="utf-8")
        a, b = "<!-- studies:start -->\n", "\n<!-- studies:end -->"
        new = text[:text.index(a) + len(a)] + study_list(studies, lang) + text[text.index(b):]
        if args == ["--write"]:
            path.write_text(new, encoding="utf-8", newline="\n")
        elif new != text:
            sys.exit(f"{file} is out of date: run python tools/check.py --write")
    print(f"{len(studies)} studies valid")


if __name__ == "__main__":
    main(sys.argv[1:])
