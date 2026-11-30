# amberplan

Working area for the design of an Amber/AmberTools rewrite: a fresh C++/GPU code
base for GPU acceleration, QM/MM, machine-learning models, and composite systems of
interacting MM, QM and ML regions.

The design is written in [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md). Its open
questions are answered by many contributors, in **rounds**. In each round you fill in
one **web form** on GitHub: it explains the current plan and each question, offers
suggested answers, and gives you room for your own comments on every question and
for any other ideas.

## How to contribute

### Once

1. Create a free GitHub account at <https://github.com/signup> if you do not have one.
2. Send your GitHub username to the coordinator, who adds you to
   [CONTRIBUTORS.md](CONTRIBUTORS.md) and gives you access to this repository. Your
   GitHub username is your contributor id.

### In each round

1. Go to this repository on GitHub, open the **Issues** tab, and click **New issue**.
2. Choose the form for the current round (for example **R01 response**) and click
   **Get started**.
3. Read the overview at the top: it explains what the plan is and how to answer.
4. Answer the questions in your area; every question is optional. Each question:
   - first explains the background, then asks;
   - lists suggested answers, each with a checkbox: tick one (for questions that are
     choices), or has an **answer** box (for open questions);
   - always has a **comments** box. Use it to explain how you understand the
     question, to qualify the answer you ticked, or to say why none fits. You can
     tick an answer **and** comment;
   - is skipped when you leave its boxes empty.
5. Use **Additional comments and ideas** at the end for anything else: ideas,
   concerns, missing questions, suggestions for the next round.
6. Tick the statement box and click **Create**. Your answers are saved as an issue
   in your name.

You can change your answers until the round closes: open your issue and edit it.
If you submit the form twice, your latest submission counts.

### Please

- **Answer before reading other people's responses.** All responses are visible to
  contributors (they are issues); reading them first would make the answers less
  independent.
- **Do not include confidential material** you are not allowed to share, or code,
  documents or data that are licensed or under NDA. See [LICENSE.md](LICENSE.md) for
  the terms of contributions (still to be decided).
- **Answers are not votes.** The group reads the reasons and the comments, not a
  tally. Answer what you know; skip the rest.

### What happens next

After the round closes, the coordinator collects all responses into the repository,
groups them by question, and lists where people agree and where they disagree. A
group call settles what it can; questions it cannot settle stay open for the next
round. Each round's files are in `rounds/<round>/`.

To withdraw a response, ask the coordinator.

## For the coordinator

[docs/COORDINATING.md](docs/COORDINATING.md) explains how to prepare a round's form,
collect the responses, run the call, and close the round.

## Files

| Path | What it is | Who writes it |
|------|------------|---------------|
| `docs/ARCHITECTURE.md` | The current design: guidelines, decisions, open questions | Coordinator, between rounds |
| `rounds/R01/questions.yaml` | The round's overview, questions, background and options: the source of the form | Coordinator |
| `amberplan.yaml` | The repository name (the only place it is written) and the defaults | Coordinator |
| `.github/ISSUE_TEMPLATE/R01-response.yml` | The round's GitHub form, generated from `questions.yaml` | `tools/round.py form` |
| `rounds/R01/responses/R01_<login>.md` | One contributor's submitted answers | `tools/round.py collect` |
| `rounds/R01/COLLECTED.md` | Every answer per question, and every comment and idea | `tools/round.py collect` |
| `rounds/R01/SYNTHESIS.md`, `coordinator.yaml` | Answers grouped by meaning, follow-up questions, review findings | Claude Code, from the prompt `collect` prints |
| `.github/ISSUE_TEMPLATE/R01-decisions.yml` | The coordinator's decision form (tick boxes) | `tools/round.py decide` |
| `rounds/R01/DECISIONS.md` | The round's decisions, kept comments and notes | `tools/round.py close` |
| `rounds/R02/questions.yaml` | The next round's draft (carried-over and new questions) | `tools/round.py close`, then the coordinator |
| `docs/COORDINATING.md` | How to run a round | Coordinator |
| `CONTRIBUTORS.md` | Contributor ids (GitHub usernames), names and areas | Coordinator |
| `LICENSE.md` | Terms for contributions (to be decided) | Coordinator |
