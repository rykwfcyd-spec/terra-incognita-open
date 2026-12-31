"""Does every published statement rest on something a reader can check? Used by tools/check.py.

1. Every section of a study's README is either background or names its evidence in study.json.
2. Every decimal number and percentage in the README is printed by check.py, is one of its inputs, or has a stated source.
3. Published text contains no working history, guesses or remarks about who looked at it.
"""
import re

# Sections that state no result of the study.
BACKGROUND = {"Setting", "Question", "Prior work", "Data", "Limits", "Coordinates", "What the script checks", "What Lean checks"}

# Working history, unsupported remarks and hedges. State the result and its scope, or leave it out.
BANNED = re.compile(r"""
    \b(?:work\ log|handoff\ notes?|(?:earlier|previous|first)\ draft|after\ (?:the\ )?(?:audit|review)|in\ (?:an\ )?earlier\ versions?|in\ this\ revision|we\ originally\ tried)\b
    | 作業履歴 | 作業記録 | 引き継ぎ記録 | 申し送り | 作業の経緯 | 前版では | 前稿では | 監査後に | 修正前の稿
    | \b(Codex|Gemini|Claude|GPT|AI\ systems?|AI\ family)\b | \baudit | \bfirst\ report\b | \bearlier\ version\b | \brecomputed\b | \brechecked\b
    | \bnot\ (included|kept|reproducible|reproduced)\b | \bnever\ tested\b | \bnot\ tested\ here\b | \banother\ seed\b | \bexploratory\b
    | \b(limited|short|our)\ search\b | \b(did\ not|could\ not)\ find\b | \bfound\ no\ (report|statement|earlier)\b | \bas\ far\ as\ we\b
    | \bprobably\b | \bpossible\ explanation\b | \bwe\ (do\ not\ know|overlooked)\b | \bexpert\b | \bwas\ revised\b | \blater\ finding\b
    | 専門家の確認 | 監査 | 未検査 | 追記 | 推測で | 初稿 | 確認できていない | 確認できなかった | 確認していない | 見つけていない | 調べた範囲 | 前例は見つか
""", re.X | re.I)

# Stock disclaimers and denials of claims nobody made. Also applied to the front pages by tools/check.py.
DISCLAIMER = re.compile(r"""
    \b(?:we\ have\ not\ established\ priority|priority[^.\n]{0,72}has\ not\ been\ established|no\ priority\ claim|no\ claim\ (?:of|is\ made)|not\ claimed\ minimal|proof\ of\ priority)\b
    | 新規性は未確定
    | \b(?:not\ asserted\ (?:minimal|optimal)|(?:there\ is|gives?)\ no\ assertion|(?:we|this|it|the\ argument)\ (?:do|does)\ not\ assert)\b
    | 最良という主張 | の主張では(?:ない|ありません) | という主張は含(?:まない|めない) | 最良とは主張 | 主張はし(?:ない|ません) | 優先権を主張
    | \b(no|nobody|not)\b[^.,]{0,40}\b(outside|expert|independent(ly)?|external(ly)?)\b[^.]{0,40}\b(confirmed|checked|verified|reviewed)
    | \bclaims?\ to\ (test|be\ tested)\b | \ba\ judge?ment,\ not\b | \bnot\ a\ (measurement|proof)\b | \bunrefereed\b | \bpeer[- ]review
    | \b(do|does)\ not\ (claim|prove\ (it|that\ it)\ is\ new)\b | \bproposed\ construction\b | \b(is|are)\ (therefore\ )?not\ new\b
    | \bsays?\ nothing\ about\ whether\b | \bno\ (claim|statement)\ about\b | \bnothing\ here\ shows\b
    | (専門家|外部の人)[^。]{0,16}確認[^。]{0,12}(ない|ません) | 検証すべき主張 | 判断であり | 測定ではありません | 証明にはなりません | 正しさは示しません
    | 新規とはしない | 新規性(の主張)?に含めない | 新規性の候補 | 主張しない | 主張していない | (という|との)主張ではない | 結論に含めない | についての主張ではない | 未査読 | 構成案
""", re.X | re.I)

NUMBER = re.compile(r"(?<![\w.])(\d+(?:\.\d+)?)(?:(\s?%)|\s×\s10([⁻⁰¹²³⁴-⁹]+))?(?![\w]|\.\d)")
UP = str.maketrans("⁻⁰¹²³⁴⁵⁶⁷⁸⁹", "-0123456789")


def text_problems(folder, meta):
    out = []
    readme = (folder / "README.md").read_text(encoding="utf-8")
    headings = re.findall(r"^## (.+)$", readme, re.M)
    evidence = meta.get("evidence")
    if not isinstance(evidence, dict):
        return ["study.json has no `evidence`"]
    for h in headings:
        if h not in BACKGROUND and not evidence.get(h):
            out.append(f"section '{h}' names no evidence")
    code = "\n".join(p.read_text(encoding="utf-8") for p in folder.glob("*.py"))
    for h, sources in evidence.items():
        if h not in headings:
            out.append(f"evidence for a missing section '{h}'")
        for s in sources:
            if s.startswith("check:"):
                if not re.search(rf"^(def|class) {re.escape(s[6:])}\b", code, re.M):
                    out.append(f"'{h}': no function {s[6:]}")
            elif s not in ("check", "argument") and not (folder / s).exists():
                out.append(f"'{h}': {s} does not exist")
    prose = {".md", ".svg", ".py", ".lean", ".cpp", ".hpp"}
    files = [folder / "study.json", *sorted(f for f in folder.rglob("*") if f.suffix.lower() in prose and f.is_file())]
    for f in files:
        text = f.read_text(encoding="utf-8")
        if f.name == "study.json":
            text = re.sub(r'"ai": \[.*?\]', "", text, flags=re.S)
            # tools/check.py validates the status; `audited` and `expert-confirmed` are names, not remarks.
            text = re.sub(r'"status": "[^"]*"', "", text)
        text = re.sub(r"^`(audited|expert-confirmed)` ·", "", text, flags=re.M)
        text = re.sub(r"\]\([^)]*\)", "]", text)
        name = f.relative_to(folder).as_posix()
        out += [f"{name}: remove '{m.group(0)}'" for m in BANNED.finditer(text)]
        out += [f"{name}: remove the disclaimer '{m.group(0)}'" for m in DISCLAIMER.finditer(text)]
    return out


def number_problems(folder, meta, printed):
    """Numbers in the README that neither the output nor the source of check.py contains."""
    text = (folder / "README.md").read_text(encoding="utf-8")
    text = re.sub(r"\]\((?:[^()]|\([^()]*\))*\)|`[^`]*`|\[[^\]]*\]\s*(?=\]\()", "]", text)
    source = "\n".join(p.read_text(encoding="utf-8") for p in folder.glob("*.py"))
    known = [abs(float(x)) for x in re.findall(r"\d*\.?\d+(?:e[-+]?\d+)?", printed + "\n" + source, re.I)]
    given, out = meta.get("given", {}), []
    for m in NUMBER.finditer(text):
        digits, percent, power = m.groups()
        if not (percent or power or "." in digits) or m.group(0).strip() in given:
            continue
        half = .5000001 * 10.0 ** -len(digits.partition(".")[2])
        value, scales = float(digits), [1.0]
        if power:
            scales = [10.0 ** -int(power.translate(UP))]
        elif percent:
            scales = [1.0, 100.0]
        near = [x * s for x in known for s in scales]
        if percent:
            near += [100 - x for x in near]
        if not any(abs(x - value) <= half for x in near):
            out.append(f"README.md: {m.group(0).strip()} is not printed by check.py")
    return out
