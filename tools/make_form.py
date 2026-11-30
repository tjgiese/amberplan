#!/usr/bin/env python3
"""Generate a round's GitHub issue form from rounds/<R>/questions.yaml.

Usage:
    python3 tools/make_form.py rounds/R01 --repo-url https://github.com/<owner>/<repo>

Writes .github/ISSUE_TEMPLATE/<R>-response.yml. Every question becomes:
  - a markdown block with its background (never part of the submitted issue);
  - a checkbox per option, tick one (choice questions), or an answer box (open questions);
  - a "comments (optional)" box, always present, independent of the choice;
  - an "I'm guessing on this question" checkbox;
  - its follow-up sub-questions, if any (see below).
Follow-ups (optional in questions.yaml): an option may carry `followups:`, asked only of
people who chose that option, and a question may carry `followups:`, asked of everyone
who answers it. Each follow-up is {question: <text>, type: open|choice, options: [<text>, ...]}.
Issue forms cannot branch, so every follow-up is shown to everyone, labelled
"<key>.<n> (only if you chose <key>)", and people skip the ones that do not apply.
The form ends with an "Additional comments and ideas" box. Every field is optional.
Needs PyYAML.
"""
import argparse
import pathlib
import sys

import yaml


class NoAliasDumper(yaml.SafeDumper):
    """GitHub's form parser rejects YAML aliases (&id001 / *id001), which PyYAML emits for
    shared objects such as repeated option lists; write every object out in full."""
    def ignore_aliases(self, data):
        return True

ROOT = pathlib.Path(__file__).resolve().parent.parent
NONE_FITS = "None of these (explain in the comments box)"
GUESSING = "I'm guessing on this question"

# Field labels (the collector reads answers back by these exact labels). Dropdowns have
# no default and no "skip" entry: an untouched dropdown is a skipped one.
def L_CHOICE(qid): return f"{qid}: your choice"
def L_COMMENTS(qid): return f"{qid}: comments (optional)"
def L_ANSWER(qid): return f"{qid}: your answer"
def L_GUESS(qid): return f"{qid}: guessing?"
CHOICE_HELP = ("Tick ONE box: the option closest to your view, or \"None of these\". "
               "Leave every box unticked to skip the question.")
GUESS_HELP = "Tick it if you are guessing; leave it unticked otherwise."


def checkboxes(eid, label, help_text, labels):
    return {"type": "checkboxes", "id": eid,
            "attributes": {"label": label, "description": help_text,
                           "options": [{"label": x, "required": False} for x in labels]}}


def option_label(o):
    return f"{o['key']}: {o['text']}"


def followup_fields(prefix, condition, followups):
    """The fields of one list of follow-ups; `prefix` is the option key or question id."""
    fields = []
    for n, fu in enumerate(followups, 1):
        label = f"{prefix}.{n}" + (f" (only if you chose {condition})" if condition else "")
        if fu.get("type", "open") == "choice":
            fields.append(checkboxes(f"{prefix}-{n}".replace(".", "-"), label,
                                     fu["question"] + " (Tick one.)", list(fu["options"]) + [NONE_FITS]))
        else:
            fields.append({"type": "textarea", "id": f"{prefix}-{n}".replace(".", "-"),
                           "attributes": {"label": label, "description": fu["question"]},
                           "validations": {"required": False}})
    return fields


def followup_labels(q):
    """[(label, question text)] of a question's follow-ups, in form order (for the collector)."""
    out = []
    for o in q.get("options", []) if q["type"] == "choice" else []:
        for n, fu in enumerate(o.get("followups", []), 1):
            out.append((f"{o['key']}.{n} (only if you chose {o['key']})", fu["question"]))
    for n, fu in enumerate(q.get("followups", []), 1):
        out.append((f"{q['id']}.{n}", fu["question"]))
    return out


def build(spec, repo_url):
    rnd = spec["round"]
    body = [{"type": "markdown",
             "attributes": {"value": spec["overview"].replace("{{REPO_URL}}", repo_url)}}]
    for q in spec["questions"]:
        qid = q["id"]
        intro = f"---\n## {qid}. {q['title']}\n\n{q['background'].strip()}\n\n**{q['question']}**"
        if q["type"] == "choice":
            intro += "\n\nOptions:\n" + "\n".join(f"- **{o['key']}** {o['text']}" for o in q["options"])
        if q["type"] == "choice":
            intro += (f"\n\n*To answer {qid}: tick one box in **{L_CHOICE(qid)}**, add comments if you "
                      f"like, and tick **{GUESSING}** if you are guessing. To skip {qid}, leave its fields untouched.*")
        else:
            intro += (f"\n\n*To answer {qid}: write in **{L_ANSWER(qid)}**, and tick **{GUESSING}** if you are guessing. "
                      f"To skip {qid}, leave its fields untouched.*")
        body.append({"type": "markdown", "attributes": {"value": intro}})
        if q["type"] == "choice":
            body.append(checkboxes(f"{qid}-option", L_CHOICE(qid), CHOICE_HELP,
                                   [option_label(o) for o in q["options"]] + [NONE_FITS]))
            comment_label = L_COMMENTS(qid)
            comment_help = ("Optional. Explain how you understand the question, qualify the option "
                            "you picked, or say why none fits.")
        else:
            comment_label = L_ANSWER(qid)
            comment_help = "Optional. Answer in your own words."
        body.append({"type": "textarea", "id": f"{qid}-comments",
                     "attributes": {"label": comment_label, "description": comment_help},
                     "validations": {"required": False}})
        body.append(checkboxes(f"{qid}-guess", L_GUESS(qid), GUESS_HELP, [GUESSING]))
        for o in q.get("options", []) if q["type"] == "choice" else []:
            if o.get("followups"):
                body.append({"type": "markdown",
                             "attributes": {"value": f"**Follow-up, only if you chose {o['key']}** ({o['text']})"}})
                body += followup_fields(o["key"], o["key"], o["followups"])
        if q.get("followups"):
            body.append({"type": "markdown", "attributes": {"value": f"**Follow-up to {qid}**"}})
            body += followup_fields(qid, None, q["followups"])
    body.append({"type": "markdown", "attributes": {"value": "---\n## Anything else"}})
    body.append({"type": "textarea", "id": "ideas",
                 "attributes": {"label": "Additional comments and ideas",
                                "description": ("Ideas, concerns, missing questions, suggestions for the next "
                                                "round, or comments on the overall plan.")},
                 "validations": {"required": False}})
    body.append({"type": "checkboxes", "id": "statement",
                 "attributes": {"label": "Statement",
                                "options": [{"label": "I may share these answers, and I agree to their use in "
                                                      "this planning work. They contain no confidential or "
                                                      "licensed material I am not allowed to share.",
                                             "required": True}]}})
    return {"name": f"{rnd} response",
            "description": spec["title"],
            "title": f"{rnd} response",
            "labels": [f"round-{rnd}", "response"],
            "body": body}


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("round_dir")
    ap.add_argument("--repo-url", required=True)
    a = ap.parse_args()
    spec = yaml.safe_load((pathlib.Path(a.round_dir) / "questions.yaml").read_text(encoding="utf-8"))
    form = build(spec, a.repo_url.rstrip("/"))
    labels = [e["attributes"]["label"] for e in form["body"] if "label" in e.get("attributes", {})]
    if len(labels) != len(set(labels)):
        sys.exit("duplicate field labels: GitHub rejects the form")
    out = ROOT / ".github" / "ISSUE_TEMPLATE" / f"{spec['round']}-response.yml"
    out.parent.mkdir(parents=True, exist_ok=True)
    header = (f"# GENERATED by tools/make_form.py from rounds/{spec['round']}/questions.yaml.\n"
              "# Do not edit by hand: edit the questions file and run the script again.\n")
    text = yaml.dump(form, Dumper=NoAliasDumper, sort_keys=False, allow_unicode=True, width=1000)
    if "&id0" in text or "*id0" in text:
        sys.exit("internal error: YAML aliases in the generated form (GitHub rejects them)")
    out.write_text(header + yaml.dump(form, Dumper=NoAliasDumper, sort_keys=False, allow_unicode=True, width=1000), encoding="utf-8")
    print(f"wrote {out.relative_to(ROOT)} ({len(form['body'])} elements)")


if __name__ == "__main__":
    main()
