# amberplan

Working area for the design of an Amber/AmberTools rewrite: a fresh C++/GPU code
base for GPU acceleration, QM/MM, machine-learning models, and composite systems of
interacting MM, QM and ML regions.

The design is written in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md). Its open
questions (❓ Q1, Q2, …) are answered by many contributors, in **rounds**:

1. The coordinator freezes a copy of the document for the round,
   `rounds/R01/BASELINE.md`, and tags it in git (`R01-baseline`).
2. Each contributor answers the questions in their area with an AI assistant (Gemini
   or Claude). The assistant writes a short **response file** holding only that
   person's answers, ideas and proposed edits, never a copy of the document. It is
   saved as `rounds/R01/responses/R01_<id>.md`.
3. The coordinator checks and combines all response files (`rounds/R01/SYNTHESIS.md`):
   who said what, where people agree, and where they disagree.
4. A group call settles what it can (`rounds/R01/MEETING.md`). Questions it leaves
   open stay open, as `CONFLICT` or `DEFERRED`.
5. The coordinator updates `docs/ARCHITECTURE.md` and starts the next round.

## Before you start (please read)

- **Confidential material.** The design discusses a proprietary core and licensing.
  Use an institutional account if you have one. Otherwise turn off the service's use
  of your chats for training and its chat history (Gemini: "Gemini Apps Activity"
  off, or a temporary chat; Claude: the privacy setting for model training off), and
  check your organization's rules on uploading work documents to AI services.
- **Do not paste** code, documents or data you do not own or that are licensed, under
  NDA or export-controlled, into the chat or your answers.
- **Your contribution.** Each response file carries the statement "I may share these
  answers; I agree to their use in this planning work." See [LICENSE.md](LICENSE.md)
  for the terms (still to be decided). To withdraw a response, tell the coordinator,
  who removes it from the current files (git history keeps old versions).
- **Answer independently.** Do not read other people's response files before you have
  submitted yours.
- **Answer what you know.** The assistant asks which sections are in your area; skip
  the rest. For each answer you say how confident you are (expert, informed or
  guessing). The answers are not votes.

## How to contribute (step by step)

### Once

1. Ask the coordinator to add you to [CONTRIBUTORS.md](CONTRIBUTORS.md). You get a
   **contributor id** in lower case (for example `tjgiese`). Use the same id in every
   round, whichever assistant you use.
2. Find the current round: the highest-numbered folder in `rounds/` (for example
   `rounds/R01/`). Download its `BASELINE.md`.

### With Gemini

1. Go to <https://gemini.google.com> and sign in. If you can choose a model, choose the
   most capable one offered (the assistant must follow a long list of rules).
2. Start a new chat.
3. Open [docs/PLANNING_PROMPT.md](docs/PLANNING_PROMPT.md) and copy the prompt: the
   text inside the box, from `You are helping` to `Start with rule 1.`
4. Paste it into the message box. Do not send it yet.
5. Click the **+** button next to the message box, choose **Upload file**, and select
   the round's `BASELINE.md`. (If the upload is refused, rename a copy to
   `BASELINE.txt` and upload that.)
6. Send the message.
7. **Check that the file was read.** The assistant must first quote the baseline's
   first line (it starts with `<!-- BASELINE round:`) and say how many questions it
   found. If it cannot, start again; do not continue with an assistant that has not
   read the file.
8. It asks for your contributor id, the date (as `YYYY-MM-DD`, for example
   `2026-12-01`), whether this is your first file this round (`v1`), and which
   sections are in your area.
9. It asks the questions one at a time. **Give your own view first.** For a question
   with listed options (keys such as `Q8-A`), you can:
   - pick an option (`Q8-B`);
   - pick an option and add your remarks (`Q8-B, but only for single-GPU runs because …`);
   - reject the options and answer in your own words (`Other: …`);
   - `skip`, or `no opinion`.

   Open-ended questions have no options: just answer. The assistant gives its own
   view only if you ask for it afterwards. It then asks your confidence and the basis
   of your answer, and **shows the recorded block** (`=== ANSWER Q8 === … === END ===`).
   Check that it quotes your words exactly; if not, say so and it corrects the block.
10. **Ideas.** At any time, type a message starting with `IDEA:` (for example
    `IDEA: benchmark against OpenMM on the same systems`). It is saved as a separate
    `IDEA` block, not as an answer, and the assistant returns to the current
    question. Proposals for a new question or for a change to the document's text
    are saved as `NEW-QUESTION` and `EDIT` blocks.
11. **Save as you go.** Type `SAVE` at any time to get your response file so far, and
    save it (step 13). If the chat ends early, you lose nothing that you saved.
12. When you are done, type `FINISH`. The assistant lists your ideas and proposals
    for a last check, then prints your response file in one box. If it says
    `TYPE continue`, type `continue` until it prints `=== END OF RESPONSE ===`, then
    paste the parts one after the other, without the box markers.
13. **Save the file correctly:**
    - Use the box's **copy** button (copying the displayed text loses lines).
    - Paste into a plain-text editor: Notepad on Windows; TextEdit on a Mac after
      choosing **Format > Make Plain Text**. Do not use Word.
    - Save with UTF-8 encoding as `<round>_<your id>.md`, for example
      `R01_tjgiese.md`. Make sure the name does not end in `.md.txt` (turn on "show
      file extensions" if needed).
    - Check: the file starts with `=== RESPONSE ===` and ends with
      `=== END OF RESPONSE ===`.
14. Submit it (see [Submitting your file](#submitting-your-file)).

### With Claude (claude.ai)

1. Go to <https://claude.ai> and sign in. Start a new chat.
2. Copy the prompt from [docs/PLANNING_PROMPT.md](docs/PLANNING_PROMPT.md) as in
   Gemini step 3 and paste it into the message box. Do not send it yet.
3. Click the **+** (or paperclip) button, upload the round's `BASELINE.md`, and send.
4. Then follow Gemini steps 7 to 14. If Claude offers the response file as a download
   instead of printing it, download it and rename it to `<round>_<your id>.md`.

### With Claude Code (contributors with a clone of this repository)

1. In the repository folder, start `claude`.
2. Type: `Read docs/PLANNING_PROMPT.md and follow the prompt in it, using
   rounds/<round>/BASELINE.md as the attached document. Do not read anything in
   rounds/<round>/responses/. Write my finished response to
   rounds/<round>/responses/<round>_<your id>.md.`
3. Answer as in Gemini steps 7 to 12.
4. Check it: `python3 tools/check_response.py rounds/<round>/responses/<round>_<your id>.md`.

### Resuming or resubmitting

- **The chat ended, or you want to continue another day:** start a new chat with the
  prompt and the baseline, say this is `v2`, and upload your saved file when asked.
  The assistant keeps your earlier blocks and asks only the remaining questions.
  Save the result as `<round>_<your id>_v2.md`.
- **Changing an answer:** the same way; say so when the question comes up. The
  highest version counts, so a `v2` file must contain everything you still stand by
  (RESUME mode does that automatically). Older versions are kept.

### Submitting your file

- **With repository access:** put your file in `rounds/<round>/responses/`, check it
  with `python3 tools/check_response.py <file>`, then commit it:
  `git add rounds/R01/responses/R01_<id>.md`, `git commit -m "R01 response: <id>"`,
  `git pull --rebase`, `git push`.
- **Without access:** send the file to the coordinator, who checks and commits it
  unchanged.

## For the coordinator

[docs/COORDINATING.md](docs/COORDINATING.md) explains how to pilot and start a round,
check and combine the responses, run the call, and close the round.

## Files

| Path | What it is | Who writes it |
|------|------------|---------------|
| `docs/ARCHITECTURE.md` | The current design: guidelines, options, decisions, open questions | Coordinator, between rounds |
| `docs/PLANNING_PROMPT.md` | The prompt contributors paste into Gemini or Claude (with its version) | Coordinator |
| `docs/EXAMPLE_RESPONSE.md` | What a correct response file looks like | Coordinator |
| `docs/COORDINATING.md` | How to run a round | Coordinator |
| `tools/check_response.py` | Checks response files; collects a round into tables | Coordinator |
| `CONTRIBUTORS.md` | Contributor ids, names and areas | Coordinator |
| `LICENSE.md` | Terms for contributions (to be decided) | Coordinator |
| `rounds/R01/BASELINE.md` | Frozen copy of the design for this round (git tag `R01-baseline`) | Coordinator, at round start |
| `rounds/R01/responses/R01_<id>.md` | One contributor's response file | That contributor |
| `rounds/R01/COLLECTED.md` | Every answer per question, extracted by the script | Coordinator (script) |
| `rounds/R01/SYNTHESIS.md` | Answers grouped by meaning; agreements, conflicts, claims to check, ideas | Coordinator (with Claude) |
| `rounds/R01/MEETING.md` | The call's decisions, dissent, and what stays open | Coordinator |
