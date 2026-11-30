# Coordinating a planning round

The coordinator runs the rounds described in the [README](../README.md). Claude Code
in this repository can do the mechanical parts. Numbers in this guide marked
"(default)" are starting values the group may change; record any change in the
round's `MEETING.md`.

## Roles

- **Coordinator:** runs the rounds, keeps `CONTRIBUTORS.md`, checks and commits
  responses, writes the synthesis, runs the call, updates the design.
- **Decision-maker:** decides questions still in `CONFLICT` after the round limit
  (below). Named in `CONTRIBUTORS.md` (role `decision-maker`); to be agreed.

## Statuses of a question

| Status | Meaning |
|--------|---------|
| `OPEN` | Fewer than 3 answers (default quorum) |
| `AGREED` | At least the quorum answered, and the answers agree in meaning; waiting for the call |
| `CONFLICT` | At least the quorum answered, and the answers disagree; goes to the call |
| `RESOLVED` | Decided at a call (or by the decision-maker); the decision cites its sources |
| `DEFERRED` | The call chose to leave it open, with a reason and, if known, when to revisit |

Only a call (or the decision-maker) sets `RESOLVED` or `DEFERRED`. Tallies are not
votes: report how many answered, their confidence, and how many saw an assistant
recommendation (agreement among people who all followed the same recommendation is
weaker than it looks).

## 0. Before the first round: pilot

Run the whole workflow with two people who are not programmers, one on free Gemini
and one on free claude.ai, with the real baseline. Check: the upload works, the
assistant quotes the baseline's first line, the questions are understandable, the
saved files pass `tools/check_response.py`. Fix the prompt or README, bump the
prompt-version, and repeat if needed.

## 1. Start a round

1. Update `docs/ARCHITECTURE.md`; between rounds, only the coordinator edits it.
   Every question that is a real choice gets options with keys (`Q8-A`, …); open
   questions get none.
2. Copy it to `rounds/RNN/BASELINE.md` (next number, two digits) with this first line:
   `<!-- BASELINE round: RNN · from commit <short sha> · date YYYY-MM-DD -->`.
3. Create `rounds/RNN/responses/` (with an empty `.gitkeep`).
4. Check that `docs/PLANNING_PROMPT.md` and `tools/check_response.py` carry the same
   prompt-version.
5. Commit, tag `git tag RNN-baseline`, and tell contributors the round is open, with
   its closing date (default: two weeks).
6. **The baseline never changes during a round.** A correction goes into
   `rounds/RNN/ERRATA.md`, sent to everyone; contributors answer the corrected text in
   their remarks.

## 2. Collect responses

1. Commit each file unchanged into `rounds/RNN/responses/` (`RNN_<id>.md`, or
   `_v2`, `_v3`; the highest version per contributor counts).
2. Run `python3 tools/check_response.py rounds/RNN/responses/*.md`. It checks the
   header, the baseline line, the prompt-version, the id (against `CONTRIBUTORS.md`)
   and the file name, every question id and option key (against the baseline), the
   required fields, unique ids, and the end line. Send a failing file back to its
   author with the script's messages.

## 3. Combine (synthesis)

1. `python3 tools/check_response.py --collect rounds/RNN > rounds/RNN/COLLECTED.md`:
   every answer per question, with its key, full option text, words, remarks,
   confidence, basis and recommendation flags; then every NEW-QUESTION, EDIT and IDEA
   block.
2. Ask Claude Code, in this repository:

   > Read rounds/RNN/COLLECTED.md and rounds/RNN/BASELINE.md. Write
   > rounds/RNN/SYNTHESIS.md. Give every item an id (S-RNN-<n>). For each question:
   > group the answers by meaning (same key, or "other" answers that say the same
   > thing), quoting contributors exactly, with ids; state how many answered, their
   > confidence, and how many saw an assistant recommendation; propose a status
   > (OPEN below 3 answers; AGREED or CONFLICT otherwise); for a conflict, summarize
   > the positions neutrally and label the summary as yours. Then list: the
   > assistant-sourced factual claims (basis "assistant claim" or "both") to check
   > before the call; the NEW-QUESTION blocks, grouping duplicates; the EDIT blocks,
   > grouping those with the same target; the IDEA blocks by topic, marking ideas
   > several people raised. Invent nothing.

3. Review the synthesis, check the listed factual claims, and send it to everyone
   before the call. Consider presenting positions without names in the call, to limit
   pressure from seniority.

## 4. The call

For each synthesis item discussed, record in `rounds/RNN/MEETING.md`:

- the item id (S-RNN-<n>), the decision in the group's words or "left open" and why;
- who attended, who agreed, and any **dissent** (who, and their reason);
- the new status;
- the sources: the synthesis item, the baseline tag, and the response files.

**Absent contributors:** the minutes are sent to everyone; a decision stands unless
someone objects within one week (default). The coordinator records objections and
the outcome.

**Round limit:** a question still in `CONFLICT` after two rounds (default) goes to the
decision-maker, whose decision is recorded with the positions and the reason.

## 5. Close the round

1. Update `docs/ARCHITECTURE.md` from `MEETING.md`:
   - each `RESOLVED` question gets a decision block quoting the meeting, with the date,
     who agreed, any dissent, and the sources;
   - each `DEFERRED` question keeps its reason;
   - each `CONFLICT` question gets the recorded positions, word for word with ids, so
     the next round's contributors see them;
   - accepted EDIT blocks are applied, crediting their authors;
   - accepted NEW-QUESTION blocks become questions: the coordinator assigns the next Q
     numbers and records "NEW-<id>-v<k>-<n> → Q<m>";
   - each IDEA gets an outcome in `MEETING.md`: a new question (its number), an edit,
     or "considered, no action" with the reason.
2. Update the register (status, "Answered by").
3. Start the next round (step 1). The process ends when every question is `RESOLVED`
   or `DEFERRED`; the plan then moves to implementation planning.

## Contributor identity and privacy

- `CONTRIBUTORS.md` lists each contributor's id, full name, areas (optional), the date
  they joined, and their role.
- The id is the only identity in response files, blocks and file names. No email
  addresses or other personal details go into the repository.
- Withdrawal: on request, remove the person's response files from the current tree
  and record the withdrawal in the round's `MEETING.md`; git history keeps old
  versions, so say so to the person.
