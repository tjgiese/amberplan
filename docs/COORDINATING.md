# Coordinating a planning round

The coordinator runs the rounds described in the [README](../README.md). Claude
(Claude Code in this repository) can do the mechanical parts: starting a round,
combining responses, and writing up meeting outcomes.

## Statuses of a question

Each question in the register of `docs/ARCHITECTURE.md` has one status:

| Status | Meaning |
|--------|---------|
| `OPEN` | Not answered yet, or answered by too few people to discuss |
| `AGREED` | Every response that answered it agrees; waiting for the call to confirm |
| `CONFLICT` | Responses disagree; goes to the call, or to the next round |
| `RESOLVED` | Decided at a call; the decision quotes the call's outcome and names who agreed |
| `DEFERRED` | The call chose to leave it open for now (with a reason and, if known, a trigger to revisit) |

Only a call sets `RESOLVED` or `DEFERRED`. Contributors' AI sessions only add answer
blocks.

## 1. Start a round

1. Update `docs/ARCHITECTURE.md`; between rounds, only the coordinator edits it.
2. Copy it to `rounds/RNN/BASELINE.md` (next number, two digits) and put a header
   line at the top of the copy:
   `<!-- BASELINE round: RNN · from commit <short sha> · date YYYY-MM-DD -->`.
3. Create `rounds/RNN/responses/` (with an empty `.gitkeep`).
4. Commit, then tell contributors the round is open and its closing date.

## 2. Collect responses

- Commit each file unchanged into `rounds/RNN/responses/`, named
  `RNN_<id>.md` (or `_v2`, `_v3`).
- Check the header (`round`, `contributor`, `date`, `tool`) and the end marker
  `<!-- END OF DOCUMENT -->`. If the end marker is missing, the output was cut off:
  ask the contributor for the rest.
- Check that the contributor id is in `CONTRIBUTORS.md`.

## 3. Combine (synthesis)

Ask Claude Code, in this repository:

> Read every response in rounds/RNN/responses/ (the highest version per contributor)
> and rounds/RNN/BASELINE.md. Write rounds/RNN/SYNTHESIS.md: for each question, a
> table of contributor id, the full text of the option they chose (options from
> different sessions differ: group answers by meaning, never by letter), their
> remarks and their exact words; a status proposal (AGREED or
> CONFLICT); for conflicts, a short neutral summary of the positions. Then list every
> proposed new question and every proposed edit with its author. Finally, collect
> every entry of "Additional comments and ideas" from all responses into one section,
> grouped by topic, each with its id (C-<id>-<n>) and the author's exact words;
> mark ideas that several people raised. Quote contributors
> exactly; label your summaries as yours. Flag any response that changed text it
> should not have (Draft or Notes blocks, other people's answers).

Review the synthesis before the call.

## 4. The call

- Go through the `CONFLICT` and `AGREED` items in `SYNTHESIS.md`.
- Record in `rounds/RNN/MEETING.md`, for each item discussed:
  - the decision in the group's words (or "left open" and why);
  - who attended and who agreed;
  - the new status: `RESOLVED`, `DEFERRED`, or still `CONFLICT` for the next round.

## 5. Close the round

1. Update `docs/ARCHITECTURE.md` from `MEETING.md`:
   - each `RESOLVED` question gets a decision block quoting the meeting, with the
     date and who agreed;
   - each `DEFERRED` question keeps its reason;
   - `CONFLICT` questions keep every position (copied from the synthesis) so the
     next round's contributors see them;
   - accepted proposed edits are applied, crediting the author;
   - for each idea in the synthesis, record what the call did with it: became a new
     question (give its Q number), became a proposed edit, or "considered, no
     action" with the reason. Keep these outcomes in `MEETING.md`; the design's
     **Additional comments and ideas** section is emptied for the next round
     (ideas live on in the round folder).
2. Update the register (status, "Answered by").
3. Start the next round (step 1).

## Contributor identity

- `CONTRIBUTORS.md` lists each contributor's id, full name, affiliation (optional)
  and the date they joined.
- The id is the only identity that appears in file names and answer blocks. Do not
  put email addresses or other personal details in the repository.
