"""Validate every study, keep the README tables current and run the checks.

python tools/check.py            validate metadata and the README tables
python tools/check.py --write    rewrite the README tables
python tools/check.py --run NAME run one study (or "all")
"""
import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
STATUS = {"exploring": "探索中", "reproduced": "再現済み", "audited": "監査済み",
          "expert-confirmed": "専門家が確認", "known": "既知と判明", "refuted": "反証された"}
TEXT = ("title_en", "title_ja", "claim_en", "claim_ja", "refuted_if", "novelty")
LISTS = ("closest_prior", "weaknesses", "ai", "needs")
LIMIT = 300  # seconds per study


def load():
    out = {}
    for d in sorted(p for p in (ROOT / "studies").iterdir() if p.is_dir()):
        m = json.loads((d / "study.json").read_text(encoding="utf-8"))
        bad = [k for k in TEXT if not isinstance(m.get(k), str) or not m[k].strip()]
        bad += [k for k in LISTS if not isinstance(m.get(k), list) or not m[k] or not all(isinstance(x, str) and x.strip() for x in m[k])]
        bad += [f for f in ("README.md", "check.py") if not (d / f).is_file()]
        if m.get("status") not in STATUS:
            bad.append("status")
        if bad:
            sys.exit(f"{d.name}: missing or invalid: {', '.join(bad)}")
        out[d.name] = m
    return out


def table(studies, lang):
    head = {"en": "| Study | Status | Claim | Novelty |", "ja": "| 研究 | 状態 | 主張 |"}[lang]
    rows = [head, "|---" * (head.count("|") - 1) + "|"]
    for name, m in sorted(studies.items(), key=lambda x: (x[1]["status"] == "refuted", x[0])):
        cells = [f"[{m['title_' + lang]}](studies/{name}/)", m["status"] if lang == "en" else STATUS[m["status"]], m["claim_" + lang]]
        if lang == "en":
            cells.append(m["novelty"])
        rows.append("| " + " | ".join(c.replace("|", "\\|") for c in cells) + " |")
    return "\n".join(rows)


def main(args):
    studies = load()
    if args[:1] == ["--run"]:
        names = list(studies) if args[1:] == ["all"] else args[1:]
        if not names or any(n not in studies for n in names):
            sys.exit("unknown study")
        for n in names:
            print(f"== {n}", flush=True)
            subprocess.run([sys.executable, "-X", "utf8", str(ROOT / "studies" / n / "check.py")], check=True, timeout=LIMIT)
        return
    for file, lang in (("README.md", "en"), ("README.ja.md", "ja")):
        path = ROOT / file
        text = path.read_text(encoding="utf-8")
        a, b = "<!-- studies:start -->\n", "\n<!-- studies:end -->"
        new = text[:text.index(a) + len(a)] + table(studies, lang) + text[text.index(b):]
        if args == ["--write"]:
            path.write_text(new, encoding="utf-8", newline="\n")
        elif new != text:
            sys.exit(f"{file} is out of date: run python tools/check.py --write")
    print(f"{len(studies)} studies valid")


if __name__ == "__main__":
    main(sys.argv[1:])
