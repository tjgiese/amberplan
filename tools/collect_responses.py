#!/usr/bin/env python3
"""Collect a round's form responses (GitHub issues) into the repository.

Usage:
    python3 tools/collect_responses.py rounds/R01 --repo <owner>/<repo>
    python3 tools/collect_responses.py rounds/R01 --from-json issues.json   # offline/testing

Reads every issue labelled round-<R> (open or closed) with the GitHub CLI (`gh`), and
writes:
  - rounds/<R>/responses/<R>_<github login>.md: one file per issue, the answers as
    submitted (a person who submitted twice gets _v2; the latest counts);
  - rounds/<R>/COLLECTED.md: per question, every answer (choice, comments,
    comments), then every "Additional comments and ideas" entry.
The question text and options come from rounds/<R>/questions.yaml, so the
collected file shows exactly what each person was asked. Needs PyYAML.
"""
import argparse
import json
import pathlib
import re
import subprocess
import sys

import yaml

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from make_form import followup_labels, L_CHOICE, L_COMMENTS, L_ANSWER  # noqa: E402

EMPTY = "_No response_"


def fetch(repo, rnd):
    out = subprocess.check_output(
        ["gh", "issue", "list", "-R", repo, "--label", f"round-{rnd}", "--state", "all",
         "--limit", "500", "--json", "number,author,createdAt,updatedAt,url,body"], text=True)
    return json.loads(out)


def sections(body):
    """Issue-form bodies are '### <label>' headings, each followed by the value."""
    parts, cur, buf = {}, None, []
    for line in (body or "").replace("\r\n", "\n").splitlines():
        m = re.match(r"^### (.+)$", line)
        if m:
            if cur is not None:
                parts[cur] = "\n".join(buf).strip()
            cur, buf = m.group(1).strip(), []
        else:
            buf.append(line)
    if cur is not None:
        parts[cur] = "\n".join(buf).strip()
    return {k: ticked(v) for k, v in parts.items()}


def ticked(v):
    """A checkboxes field arrives as '- [X] label' / '- [ ] label' lines: keep the ticked labels
    ('; '-joined, flagged when a tick-one field has several); other fields pass through."""
    if v == EMPTY:
        return ""
    lines = [x.strip() for x in v.splitlines() if x.strip()]
    if lines and all(re.match(r"^- \[[ xX]\] ", x) for x in lines):
        on = [x[6:] for x in lines if x[3] in "xX"]
        return "; ".join(on) + (" (MORE THAN ONE TICKED)" if len(on) > 1 else "")
    return v


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("round_dir")
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--repo")
    g.add_argument("--from-json")
    a = ap.parse_args()
    rdir = pathlib.Path(a.round_dir)
    spec = yaml.safe_load((rdir / "questions.yaml").read_text(encoding="utf-8"))
    issues = json.loads(pathlib.Path(a.from_json).read_text()) if a.from_json else fetch(a.repo, spec["round"])
    collect(rdir, spec, issues)


def collect(rdir, spec, issues):
    """Write the response files and COLLECTED.md; return {login: (fields, issue)} (latest each)."""
    rnd = spec["round"]
    issues = sorted(issues, key=lambda i: i["createdAt"])
    (rdir / "responses").mkdir(exist_ok=True)

    count, latest = {}, {}
    for i in issues:
        login = i["author"]["login"]
        count[login] = count.get(login, 0) + 1
        v = count[login]
        name = f"{rnd}_{login}.md" if v == 1 else f"{rnd}_{login}_v{v}.md"
        f = sections(i["body"])
        lines = [f"# {rnd} response: {login}", "",
                 f"- issue: {i['url']}", f"- submitted: {i['createdAt']}", f"- last edited: {i['updatedAt']}",
                 f"- version: v{v}", ""]
        for q in spec["questions"]:
            qid = q["id"]
            lines += [f"## {qid}. {q['title']}", ""]
            if q["type"] == "choice":
                lines.append(f"- choice: {f.get(L_CHOICE(qid), '') or '(none)'}")
                lines.append(f"- comments: {f.get(L_COMMENTS(qid), '') or '(none)'}")
            else:
                lines.append(f"- answer: {f.get(L_ANSWER(qid), '') or '(none)'}")
            for label, text in followup_labels(q):
                if f.get(label):
                    lines.append(f"- {label.split(' ')[0]} ({text}): {f[label]}")
            lines.append("")
        lines += ["## Additional comments and ideas", "", f.get("Additional comments and ideas", "") or "(none)", ""]
        (rdir / "responses" / name).write_text("\n".join(lines), encoding="utf-8")
        latest[login] = (f, i)

    cell = lambda x: (x or "").replace("|", "\\|").replace("\n", "<br>")
    out = [f"# Collected responses: {rnd}", "",
           f"{len(latest)} contributors ({len(issues)} submissions; the latest per person counts).", ""]
    for q in spec["questions"]:
        qid = q["id"]
        out += [f"## {qid}. {q['title']}", "", f"**{q['question']}**", ""]
        if q["type"] == "choice":
            out += ["Options:"] + [f"- **{o['key']}** {o['text']}" for o in q["options"]] + [""]
            tally = {}
            for f, _ in latest.values():
                c = f.get(L_CHOICE(qid), "")
                if c and not c.startswith("No opinion"):
                    k = c.split(":")[0]
                    tally[k] = tally.get(k, 0) + 1
            if tally:
                out += ["Choices (not votes): " + ", ".join(f"{k} ×{n}" for k, n in sorted(tally.items())), ""]
            out += ["| id | choice | comments |", "|----|--------|----------|"]
            for login, (f, _) in sorted(latest.items()):
                ch, cm = f.get(L_CHOICE(qid), ""), f.get(L_COMMENTS(qid), "")
                if (ch and not ch.startswith("No opinion")) or cm:
                    out.append(f"| {login} | {cell(ch)} | {cell(cm)} |")
        else:
            out += ["| id | answer |", "|----|--------|"]
            for login, (f, _) in sorted(latest.items()):
                ans = f.get(L_ANSWER(qid), "")
                if ans:
                    out.append(f"| {login} | {cell(ans)} |")
        out.append("")
    out += ["## Additional comments and ideas", ""]
    for login, (f, i) in sorted(latest.items()):
        t = f.get("Additional comments and ideas", "")
        if t:
            out += [f"### {login} ({i['url']})", "", t, ""]
    (rdir / "COLLECTED.md").write_text("\n".join(out), encoding="utf-8")
    print(f"wrote {len(issues)} response file(s) and {rdir / 'COLLECTED.md'}")
    return latest


if __name__ == "__main__":
    main()
