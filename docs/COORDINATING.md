# Coordinating a planning round

Numbers marked "(default)" are starting values the group may change (`amberplan.yaml`); record any
change in the round's `DECISIONS.md`.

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
votes: report how many answered and their reasons.

## The round in five commands

The repository is named once, in `amberplan.yaml`. Every command works on the
latest round folder (`rounds/RNN` with the highest NN); you never type a round name.
Each command that changes files commits and pushes them (add `--no-push` to skip).

| When | Command | What it does |
|------|---------|--------------|
| questions ready | `python3 tools/round.py form` | builds the response form from `rounds/RNN/questions.yaml`; removes older forms |
| round starts | `python3 tools/round.py open` | tags `RNN-baseline` (the form links to the design at this tag) and prints the announcement link |
| round closes | `python3 tools/round.py collect` | collects the responses into `rounds/RNN/` and **prints a prompt**: paste it into Claude Code in this repository |
| after Claude's review | `python3 tools/round.py decide` | builds your decision form (coordinator only) |
| after you submit it | `python3 tools/round.py close` | writes the decisions, updates the register, drafts the next round |

### 1. Prepare and open

Write `rounds/RNN/questions.yaml` (for the first round by hand; later rounds start
from the draft `close` writes). Every question has a `background` a non-specialist
can follow, the `question`, and for real choices `options` with keys (`Q8-A`, …).
Optional `followups:` are explained below. Ask one or two people who have not seen
it to read the form and say where they got lost. Then run `form`, check the form
on GitHub, and run `open`. **The questions never change during a round**; a
correction goes into `rounds/RNN/ERRATA.md` and is announced.

### 2. Collect, and let Claude review

After the closing date run `collect`. It writes one file per response to
`rounds/RNN/responses/`, all answers per question to `rounds/RNN/COLLECTED.md`,
and prints the coordinator prompt (also saved as `rounds/RNN/coordinator-prompt.md`).
Paste it into Claude Code in this repository. Claude acts as the coordinator and
writes `rounds/RNN/SYNTHESIS.md` (for the group) and `rounds/RNN/coordinator.yaml`
(for the decision form). It does three things:

- **synthesis:** groups the answers by meaning, quotes people, proposes a status;
- **follow-up questions:** what the answers leave undecided, as a planner would ask
  before freezing a design;
- **internal review:** blocking and major problems in the design that nobody
  raised, each with the question that would need answering.

Read `SYNTHESIS.md`, check the claims it lists, and send it to everyone before the
call, if there is one.

### 3. Decide by ticking boxes

Run `decide`, then open the form "RNN decisions (coordinator only)" on GitHub. Per
question it shows the answers' counts and Claude's summary, and offers:

- the options (tick the one decided, or none);
- a status: decided, conflict (carry over), deferred, or open (too few answers);
- every comment people wrote, each with its author (tick the ones to keep);
- Claude's follow-up questions (tick the ones to ask next round);
- an optional note.

At the end: people's additional ideas and Claude's review findings, to tick for
next round, and an optional note. Submit it once.

### 4. Close

Run `close`. It writes `rounds/RNN/DECISIONS.md` (decisions, kept comments quoted
and attributed, notes), updates the register at the end of `docs/ARCHITECTURE.md`,
and writes the draft `rounds/R(NN+1)/questions.yaml`: questions in conflict or still
open carry over with the kept comments in their background, and every ticked
follow-up, idea and review finding becomes a draft question marked TODO. What is
left for you: word the new questions, write the overview of what was decided, and
update the design text in `docs/ARCHITECTURE.md`. Then start again at step 1.

Only the coordinator's decision (after the call, if there is one) sets a question
`RESOLVED` or `DEFERRED`; a question still in conflict after two rounds (default)
goes to the decision-maker.

## Identity and privacy

- `CONTRIBUTORS.md` lists each contributor's GitHub username (their id), full name,
  areas (optional), the date they joined, and their role. No email addresses or
  other personal details go into the repository.
- Withdrawal: on request, delete the person's issue, remove their files from the
  current tree, and record the withdrawal in the round's `DECISIONS.md`; git history
  keeps old versions, so say so to the person.

## Follow-up questions

GitHub issue forms cannot branch: every field is shown to everyone. A round's
`questions.yaml` can still carry **follow-ups**:

- under an option (`followups:` on the option): asked only of people who chose it.
  The form labels them `<option key>.<n> (only if you chose <option key>)`, and
  people skip the ones that do not apply;
- under a question (`followups:` on the question): asked of everyone who answers it.

Each follow-up is `{question: <text>, type: open|choice, options: [<text>, ...]}`.
`tools/make_form.py` renders them after the question's comments box, and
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
