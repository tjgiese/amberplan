# newamber

Working area for the design of an Amber/AmberTools rewrite: a fresh C++/GPU code
base for GPU acceleration, QM/MM, machine-learning models, and composite systems of
interacting MM, QM and ML regions.

The design is written in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md). Its open
questions (❓ Q1, Q2, …) are answered by many contributors, in **rounds**:

1. The coordinator freezes a copy of the document for the round:
   `rounds/R01/BASELINE.md`.
2. Each contributor answers the open questions with an AI assistant (Gemini or
   Claude) and saves the result as their own file in `rounds/R01/responses/`.
   Nobody edits another person's file or the baseline.
3. The coordinator combines all responses, listing who said what and where people
   disagree: `rounds/R01/SYNTHESIS.md`.
4. A group call settles what it can. Its decisions are recorded in
   `rounds/R01/MEETING.md`. Questions it leaves open stay open, as `CONFLICT` or
   `DEFERRED`.
5. The coordinator updates `docs/ARCHITECTURE.md` and starts the next round,
   `rounds/R02/`, from it.

## How to contribute (step by step)

### Before you start (once)

1. Ask the coordinator to add you to [CONTRIBUTORS.md](CONTRIBUTORS.md). You get a
   **contributor id**: your GitHub login, or your first initial plus last name in
   lower case (for example `tjgiese`). Use the same id in every round.
2. Find the current round: the highest-numbered folder in `rounds/` (for example
   `rounds/R01/`). Download its `BASELINE.md`.

### With Gemini

1. Go to <https://gemini.google.com> and sign in.
2. Start a new chat.
3. Open [docs/PLANNING_PROMPT.md](docs/PLANNING_PROMPT.md) and copy the prompt: the
   text inside the box, from `You are helping` to `first question.`
4. Paste the prompt into the message box. Do not send it yet.
5. Click the **+** button next to the message box, choose **Upload file**, and select
   the round's `BASELINE.md`.
6. Send the message.
7. Gemini asks for your contributor id, your name and the date. Then it asks the
   questions one at a time. Answer in your own words, or reply `skip` or
   `no opinion`.
8. When you are done (or want to stop for now), type `FINISH`. Gemini prints the
   whole document with your answers in it.
   - If it stops partway and says `TYPE continue`, type `continue` until it prints
     the end marker `<!-- END OF DOCUMENT -->`.
   - Click the copy button on the output, paste it into a text editor, and save it
     as a plain-text file named `<round>_<your id>.md`, for example
     `R01_tjgiese.md`.
9. Check the file: it starts with `<!-- RESPONSE` and ends with
   `<!-- END OF DOCUMENT -->`.
10. Submit it (see [Submitting your file](#submitting-your-file)).

### With Claude (claude.ai)

1. Go to <https://claude.ai> and sign in.
2. Start a new chat.
3. Copy the prompt from [docs/PLANNING_PROMPT.md](docs/PLANNING_PROMPT.md), as in
   the Gemini steps, and paste it into the message box. Do not send it yet.
4. Click the **+** (or paperclip) button next to the message box, choose to upload a
   file, and select the round's `BASELINE.md`.
5. Send the message, then answer the questions as in the Gemini steps.
6. Type `FINISH` when done. Claude prints the document, or offers it as a file to
   download.
   - If it is printed, copy it into a text editor and save it as
     `<round>_<your id>.md`.
   - If it is offered as a file, download it and rename it to
     `<round>_<your id>.md`.
7. Check the file (it starts with `<!-- RESPONSE` and ends with
   `<!-- END OF DOCUMENT -->`), and submit it.

### With Claude Code (contributors with a clone of this repository)

1. In the repository folder, start `claude`.
2. Type: `Read docs/PLANNING_PROMPT.md and follow the prompt in it, using
   rounds/<round>/BASELINE.md as the attached document. Write my finished response
   to rounds/<round>/responses/<round>_<your id>.md.`
3. Answer the questions; type `FINISH` when done.

### Rules for every contributor

- **One file per person per round:** `<round>_<id>.md`. To submit again in the same
  round, add `_v2`, `_v3` (`R01_tjgiese_v2.md`). The highest version counts; older
  versions are kept.
- **Never edit** the baseline, `docs/ARCHITECTURE.md`, or anyone else's response.
- Your answers are **proposals**. Only the group call marks a question `RESOLVED`.
- Answering only some questions is fine; unanswered questions count as "no answer".

### Submitting your file

- **With repository access:** put your file in `rounds/<round>/responses/`, then
  run `git add rounds/R01/responses/R01_<id>.md`,
  `git commit -m "R01 response: <id>"` and push.
- **Without access:** send the file to the coordinator, who commits it unchanged.

## For the coordinator

[docs/COORDINATING.md](docs/COORDINATING.md) explains how to start a round, combine
the responses, run the call and update the document.

## Files

| Path | What it is | Who writes it |
|------|------------|---------------|
| `docs/ARCHITECTURE.md` | The current design, including decisions and open questions | Coordinator, between rounds |
| `docs/PLANNING_PROMPT.md` | The prompt contributors paste into Gemini or Claude | Coordinator |
| `docs/COORDINATING.md` | How to run a round | Coordinator |
| `CONTRIBUTORS.md` | Contributor ids and names | Coordinator |
| `rounds/R01/BASELINE.md` | Frozen copy of the design that everyone answers in this round | Coordinator, at round start |
| `rounds/R01/responses/R01_<id>.md` | One contributor's answers | That contributor |
| `rounds/R01/SYNTHESIS.md` | Who said what, per question; agreements and conflicts | Coordinator (with Claude) |
| `rounds/R01/MEETING.md` | The group call's decisions and what stays open | Coordinator |
