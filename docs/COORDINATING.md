# Coordinating a planning round

Numbers marked "(default)" are starting values the group may change; record any
change in the round's `MEETING.md`. Claude Code in this repository can do the
mechanical parts.

## Roles

- **Coordinator:** prepares each round's questions and form, keeps
  `CONTRIBUTORS.md`, collects responses, writes the synthesis, runs the call,
  updates the design.
- **Decision-maker:** decides questions still in `CONFLICT` after the round limit.
  Named in `CONTRIBUTORS.md` (role `decision-maker`); to be agreed.

## Statuses of a question

| Status | Meaning |
|--------|---------|
| `OPEN` | Fewer than 3 answers (default quorum) |
| `AGREED` | At least the quorum answered, and the answers agree in meaning; waiting for the call |
| `CONFLICT` | At least the quorum answered, and the answers disagree; goes to the call |
| `RESOLVED` | Decided at a call (or by the decision-maker); the decision cites its sources |
| `DEFERRED` | The call chose to leave it open, with a reason and, if known, when to revisit |

Only a call (or the decision-maker) sets `RESOLVED` or `DEFERRED`. Tallies are not
votes: report how many answered, their confidence, and their reasons.

## 1. Prepare a round

1. Update `docs/ARCHITECTURE.md` (only the coordinator edits it between rounds).
2. Write `rounds/RNN/questions.yaml` (copy the previous round's as a template):
   - `overview`: what the plan is now, in plain language, for someone who has not
     followed the work; what was decided in earlier rounds; how to answer;
   - per question: `background` that explains the topic to a non-specialist
     (what the terms mean, why it matters, what depends on it), the `question`, and
     for real choices, `options` with keys (`Q8-A`, …) worded so each option stands
     on its own. Open questions have no options. For a question carried over in
     `CONFLICT`, summarize the recorded positions neutrally in its background.
3. Ask one or two people who have not seen the questions to read the form and say
   where they got lost. Fix the wording.
4. Generate the form:
   `python3 tools/make_form.py rounds/RNN --repo-url https://github.com/<owner>/<repo>`.
   Remove the previous round's form from `.github/ISSUE_TEMPLATE/` so only the
   current round's form is offered.
5. Commit, push, tag `git tag RNN-baseline && git push --tags` (the form links to
   the design at this tag), and announce the round with its closing date (default:
   two weeks).
6. **The questions never change during a round.** A correction goes into
   `rounds/RNN/ERRATA.md` and is announced; people answer it in their comments.

## 2. Collect responses

After the closing date:

1. `python3 tools/collect_responses.py rounds/RNN --repo <owner>/<repo>` writes one
   file per submission to `rounds/RNN/responses/` (a second submission by the same
   person gets `_v2`; the latest counts) and `rounds/RNN/COLLECTED.md` (every answer
   per question, with the question and options as asked, then all additional
   comments and ideas).
2. Commit them. Close the round's issues (label them `collected`).

## 3. Combine (synthesis)

Ask Claude Code, in this repository:

> Read rounds/RNN/COLLECTED.md and rounds/RNN/questions.yaml. Write
> rounds/RNN/SYNTHESIS.md. Give every item an id (S-RNN-<n>). For each question:
> group the answers by meaning, using both the chosen option and the comments
> (people may pick the same option for different reasons, or different options for
> the same reason), quoting contributors exactly, with their ids; state how many
> answered and their confidence; propose a status (OPEN below 3 answers; AGREED or
> CONFLICT otherwise); for a conflict, summarize the positions neutrally and label the
> summary as yours. Then list the factual claims in the answers that should be
> checked before the call, and the additional comments and ideas by topic, marking
> ideas several people raised and proposed new questions. Invent nothing.

Review the synthesis, check the listed claims, and send it to everyone before the
call. Consider presenting positions without names in the call, to limit pressure
from seniority.

## 4. The call

For each synthesis item discussed, record in `rounds/RNN/MEETING.md`:

- the item id (S-RNN-<n>), and the decision in the group's words, or "left open" and
  why;
- who attended, who agreed, and any **dissent** (who, and their reason);
- the new status;
- the sources: the synthesis item, the round tag, and the response files.

**Absent contributors:** the minutes are sent to everyone; a decision stands unless
someone objects within one week (default).

**Round limit:** a question still in `CONFLICT` after two rounds (default) goes to the
decision-maker, whose decision is recorded with the positions and the reason.

## 5. Close the round

1. Update `docs/ARCHITECTURE.md` from `MEETING.md`: decisions (quoting the meeting,
   with date, who agreed, dissent, sources); reasons for `DEFERRED` questions;
   positions on questions still in `CONFLICT`; accepted text changes, crediting
   their authors; new questions from the ideas, with the next free Q numbers.
2. Record in `MEETING.md` what happened to each idea: a new question (its number), a
   change to the design, or "considered, no action" with the reason.
3. Update the register (status, "Answered by").
4. Prepare the next round (step 1). The process ends when every question is
   `RESOLVED` or `DEFERRED`; the plan then moves to implementation planning.

## Identity and privacy

- `CONTRIBUTORS.md` lists each contributor's GitHub username (their id), full name,
  areas (optional), the date they joined, and their role. No email addresses or
  other personal details go into the repository.
- Withdrawal: on request, delete the person's issue, remove their files from the
  current tree, and record the withdrawal in the round's `MEETING.md`; git history
  keeps old versions, so say so to the person.

## Follow-up questions

GitHub issue forms cannot branch: every field is shown to everyone. A round's
`questions.yaml` can still carry **follow-ups**:

- under an option (`followups:` on the option): asked only of people who chose it.
  The form labels them `<option key>.<n> (only if you chose <option key>)`, and
  people skip the ones that do not apply;
- under a question (`followups:` on the question): asked of everyone who answers it.

Each follow-up is `{question: <text>, type: open|choice, options: [<text>, ...]}`.
`tools/make_form.py` renders them after the question's confidence field, and
`tools/collect_responses.py` lists the answered ones under the question. Use them
for the decisions where the likely next question is already known, so that one
round settles two layers instead of one.

### For Madu: personal follow-ups (a possible later step)

Not used yet (the coordinator's choice, 2026-11-30: pre-written follow-ups only
for now). The idea: after someone submits a response issue, Claude drafts
follow-up questions for that person from their own answers, the coordinator
reviews them, and they are posted as a comment on that person's issue; the person
replies there before the round closes. This is the closest to how Claude Code
asks follow-up questions in a planning session, and it would settle more per
round. If the repository moves to the ATTMOS organization, the ATTMOS GitHub and
Claude infrastructure (for example a workflow triggered by a new response issue,
with the coordinator approving each comment before it is posted) could run it.
Open points: who reviews the drafted comments, how replies are collected
(`collect_responses.py` reads issue bodies only today), and how privacy rules
apply to the drafting step.
