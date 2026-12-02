# amberplan

Working area for the design of an Amber/AmberTools rewrite: a fresh C++ code base
for GPU acceleration, QM/MM, machine-learning models, and composite systems of
interacting MM, QM and ML regions.

## Where to start

- **[docs/design/](docs/design/README.md)**: the design pages. Each page introduces
  one design issue with a picture, explains the options with small modern-C++
  examples, lists their benefits, limitations and performance, and ends with a
  suggested choice for discussion. Start with
  [page 0, data structures](docs/design/00-data-structures.md).
- **[docs/ARCHITECTURE.md](docs/ARCHITECTURE.md)**: the working record: the
  original guidelines, reviewers' notes, and the register of questions with the
  decisions made so far.
- **[docs/sources/](docs/sources/)**: the operator's own words (prompts,
  explanations, answers), kept verbatim so the pages can paraphrase them
  faithfully.
- **[docs/examples/](docs/examples/)**: code sketches supplied for discussion.

## How the design is discussed

The design committee reads the pages and discusses them. Decisions are recorded in
`docs/ARCHITECTURE.md` (the question register) and reflected in the pages: a decided
question is shown as decided, with the decision, at the top of its page. How the
pages are written and updated is described in
[docs/design/HOW_TO_WRITE.md](docs/design/HOW_TO_WRITE.md).

## Files

| Path | What it is |
|------|------------|
| `docs/design/` | the design pages and their index |
| `docs/ARCHITECTURE.md` | the working record and the question register |
| `docs/sources/` | the operator's verbatim words |
| `docs/examples/` | supplied code sketches |
| `CONTRIBUTORS.md` | the people taking part |
| `LICENSE.md` | the licence of this repository |
