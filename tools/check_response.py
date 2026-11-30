#!/usr/bin/env python3
"""Check amberplan response files, and collect them into tables.

Usage:
    python3 tools/check_response.py rounds/R01/responses/R01_tjgiese.md [...]
    python3 tools/check_response.py --collect rounds/R01 > rounds/R01/COLLECTED.md

Check mode: exit 0 when every file passes, 1 otherwise; one line per problem.
Collect mode: reads the highest version per contributor in rounds/<R>/responses/
and writes, per question, a table of every answer (key, full option text, words,
remarks, confidence, basis, whether a recommendation was seen), then every IDEA,
NEW-QUESTION and EDIT block. It is the mechanical first half of SYNTHESIS.md; the
coordinator (with Claude) groups the answers by meaning afterwards.

Standard library only; Python 3.8 or newer.
"""
import argparse
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
PROMPT_VERSION = "3"
HEADER_FIELDS = ["round", "baseline", "prompt-version", "contributor",
                 "file-version", "date", "tool", "statement"]
ANSWER_FIELDS = ["answer", "option-key", "option-text", "remarks", "confidence",
                 "basis", "saw-recommendation", "changed-after-recommendation"]
BLOCK_FIELDS = {"IDEA": ["topic", "text"],
                "NEW-QUESTION": ["section", "question"],
                "EDIT": ["target", "change", "text", "reason"]}
BLOCK_RE = re.compile(r"^=== (RESPONSE|ANSWER Q\d+|IDEA \S+|NEW-QUESTION \S+|EDIT \S+) ===$")
FILE_RE = re.compile(r"^(R\d\d)_([a-z0-9][a-z0-9_-]*?)(?:_v(\d+))?\.md$")


def normalize(text):
    """Undo what word processors and chat copy buttons do to plain text."""
    for a, b in (("“", '"'), ("”", '"'), ("‘", "'"), ("’", "'"),
                 ("—", "-"), ("–", "-"), ("﻿", ""), ("\r\n", "\n")):
        text = text.replace(a, b)
    # a response pasted with its code fence
    return re.sub(r"^`{3,}[a-z]*\s*$", "", text, flags=re.M)


def parse(path):
    """Return (header, answers, others, problems) for one response file."""
    problems, header, answers, others = [], {}, {}, []
    text = normalize(pathlib.Path(path).read_text(encoding="utf-8", errors="replace"))
    if "=== END OF RESPONSE ===" not in text:
        problems.append("no '=== END OF RESPONSE ===' line: the file is cut off")
    current, fields, last = None, {}, None
    for n, line in enumerate(text.splitlines(), 1):
        s = line.strip()
        if s == "=== END OF RESPONSE ===":
            break
        m = BLOCK_RE.match(s)
        if m:
            if current:
                problems.append(f"line {n}: block '{current}' has no '=== END ==='")
            current, fields, last = m.group(1), {}, None
            continue
        if s == "=== END ===":
            if not current:
                problems.append(f"line {n}: '=== END ===' outside a block")
                continue
            kind = current.split()[0]
            if kind == "RESPONSE":
                header = fields
            elif kind == "ANSWER":
                q = current.split()[1]
                answers[q] = fields  # the last block for a question counts
            else:
                others.append((kind, current.split()[1], fields))
            current = None
            continue
        if current is None:
            continue
        fm = re.match(r"^([a-z-]+):\s?(.*)$", s)
        if fm and fm.group(1) in HEADER_FIELDS + ANSWER_FIELDS + sum(BLOCK_FIELDS.values(), []):
            last = fm.group(1)
            fields[last] = fm.group(2).strip()
        elif last and s:
            fields[last] += " " + s  # a field continued on the next line
    if current:
        problems.append(f"block '{current}' has no '=== END ==='")
    return header, answers, others, problems


def baseline_info(round_dir):
    """Question ids and option keys -> option text, from the round's BASELINE."""
    b = pathlib.Path(round_dir) / "BASELINE.md"
    if not b.exists():
        return None, None, None
    text = b.read_text(encoding="utf-8")
    first = text.splitlines()[0].strip()
    questions = set(re.findall(r"^\| (Q\d+) \|", text, re.M))
    options = dict(re.findall(r"^\s*- \*\*(Q\d+-[A-Z])\*\* (.+)$", text, re.M))
    return first, questions, options


def contributors():
    t = (ROOT / "CONTRIBUTORS.md").read_text(encoding="utf-8")
    return set(re.findall(r"^\| ([a-z0-9][a-z0-9_-]*) \|", t, re.M)) - {"id"}


def check(path):
    path = pathlib.Path(path)
    header, answers, others, problems = parse(path)
    fm = FILE_RE.match(path.name)
    if not fm:
        problems.append(f"file name '{path.name}' is not <round>_<id>.md or <round>_<id>_v<k>.md")
    for f in HEADER_FIELDS:
        if f not in header:
            problems.append(f"header: missing '{f}'")
    if header.get("prompt-version") not in (None, PROMPT_VERSION):
        problems.append(f"header: prompt-version {header.get('prompt-version')} is not {PROMPT_VERSION}")
    cid = header.get("contributor", "")
    if cid and cid not in contributors():
        problems.append(f"header: contributor '{cid}' is not in CONTRIBUTORS.md")
    if not re.match(r"^\d{4}-\d\d-\d\d$", header.get("date", "")):
        problems.append(f"header: date '{header.get('date', '')}' is not YYYY-MM-DD")
    if fm:
        rnd, fid, ver = fm.group(1), fm.group(2), fm.group(3) or "1"
        if header.get("round") and header["round"] != rnd:
            problems.append(f"header: round {header['round']} but file name says {rnd}")
        if cid and cid != fid:
            problems.append(f"header: contributor {cid} but file name says {fid}")
        if header.get("file-version") and header["file-version"] != f"v{ver}":
            problems.append(f"header: file-version {header['file-version']} but file name says v{ver}")
        first, questions, options = baseline_info(ROOT / "rounds" / rnd)
        if first is None:
            problems.append(f"no rounds/{rnd}/BASELINE.md to check against")
        else:
            if header.get("baseline", "").strip('"') != first:
                problems.append("header: baseline line differs from the round's BASELINE first line")
            for q, a in answers.items():
                if q not in questions:
                    problems.append(f"ANSWER {q}: no such question in the BASELINE")
                for f in ANSWER_FIELDS:
                    if f not in a:
                        problems.append(f"ANSWER {q}: missing '{f}'")
                key = a.get("option-key", "")
                if re.match(r"^Q\d+-[A-Z]$", key):
                    if key not in options:
                        problems.append(f"ANSWER {q}: option-key {key} is not in the BASELINE")
                    elif not key.startswith(q + "-"):
                        problems.append(f"ANSWER {q}: option-key {key} belongs to another question")
                elif key not in ("other", "none"):
                    problems.append(f"ANSWER {q}: option-key '{key}' is not a BASELINE key, 'other' or 'none'")
                if a.get("confidence") not in ("expert", "informed", "guessing"):
                    problems.append(f"ANSWER {q}: confidence '{a.get('confidence')}' is not expert/informed/guessing")
    seen = set()
    for kind, bid, fields in others:
        if bid in seen:
            problems.append(f"{kind} {bid}: id used twice")
        seen.add(bid)
        if cid and f"-{cid}-" not in bid:
            problems.append(f"{kind} {bid}: id does not carry the contributor id")
        for f in BLOCK_FIELDS[kind]:
            if f not in fields:
                problems.append(f"{kind} {bid}: missing '{f}'")
    return problems


def latest_files(round_dir):
    best = {}
    for p in sorted((pathlib.Path(round_dir) / "responses").glob("*.md")):
        m = FILE_RE.match(p.name)
        if m:
            v = int(m.group(3) or 1)
            if m.group(2) not in best or v > best[m.group(2)][0]:
                best[m.group(2)] = (v, p)
    return [p for _, p in sorted(best.values(), key=lambda t: t[1].name)]


def collect(round_dir):
    files = latest_files(round_dir)
    first, questions, options = baseline_info(round_dir)
    rows, extra = {}, []
    for p in files:
        h, answers, others, _ = parse(p)
        for q, a in answers.items():
            rows.setdefault(q, []).append((h.get("contributor", p.name), a))
        extra += [(h.get("contributor", p.name), *o) for o in others]
    out = [f"# Collected responses: {pathlib.Path(round_dir).name}", "",
           f"Baseline: `{first}`", f"Files: {', '.join(p.name for p in files)}", ""]
    cell = lambda x: (x or "").replace("|", "\\|")
    for q in sorted(questions or rows, key=lambda x: int(x[1:])):
        out += [f"## {q}", ""]
        if q not in rows:
            out += ["_No answers._", ""]
            continue
        n_rec = sum(1 for _, a in rows[q] if a.get("saw-recommendation") == "yes")
        out += [f"{len(rows[q])} answers; {n_rec} saw an assistant recommendation.", "",
                "| id | key | option text | answer | remarks | confidence | basis | saw rec. | changed |",
                "|----|-----|-------------|--------|---------|------------|-------|----------|---------|"]
        for cid, a in rows[q]:
            out.append("| " + " | ".join(cell(x) for x in (
                cid, a.get("option-key"), a.get("option-text"), a.get("answer"),
                a.get("remarks"), a.get("confidence"), a.get("basis"),
                a.get("saw-recommendation"), a.get("changed-after-recommendation"))) + " |")
        out.append("")
    for kind in ("NEW-QUESTION", "EDIT", "IDEA"):
        items = [e for e in extra if e[1] == kind]
        out += [f"## {kind} blocks", ""] + ([f"- **{bid}** ({cid}): " + "; ".join(
            f"{k}: {v}" for k, v in f.items()) for cid, _, bid, f in items] or ["_None._"]) + [""]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--collect", metavar="ROUND_DIR", help="write the collected tables of a round")
    ap.add_argument("files", nargs="*")
    a = ap.parse_args()
    if a.collect:
        print(collect(a.collect))
        return 0
    bad = 0
    for f in a.files:
        probs = check(f)
        print(f"{f}: {'OK' if not probs else str(len(probs)) + ' problem(s)'}")
        for pr in probs:
            print(f"  - {pr}")
        bad += bool(probs)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
