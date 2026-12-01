# How to (re)write the design-issue pages

The pages in `docs/design/` are written by an AI assistant (Claude) from the
architecture record, then read and corrected by people. A script cannot write
them: each page needs judgement about what a reader must picture to understand
the issue. This file is the instruction set. To rebuild or update the pages,
open a Claude session in this repository and send the prompt below.

## The prompt to send

Copy everything in the box, and change the first line to say what changed.

```text
The amberplan architecture changed: <say what changed, or "rebuild all pages">.
Update the design-issue pages in docs/design/ by following
docs/design/HOW_TO_WRITE.md exactly. Read it first, then the sources it names.
Rewrite only the pages the change affects (or all of them if I said rebuild),
keep the others as they are, update the table in docs/design/README.md, and
show me the list of pages you changed and why before committing.
```

## Sources (read these before writing)

1. `docs/ARCHITECTURE.md`: the working record. "Draft" blocks are the
   operator's own guidelines and explanations; "Proposal (Gemini)" blocks are
   another model's proposals; "Notes (Claude)" are a reviewer's comments; the
   ❓ Qn items and the register at the end are the open questions.
2. `rounds/<latest round>/questions.yaml`: the survey questions as people see
   them (background, question, options).
3. `rounds/*/DECISIONS.md`, the "Decided" entries under questions in
   ARCHITECTURE.md, and the register's status column: what is already decided
   (questions Q1–Q3 and Q5–Q17 were decided by the operator on 2026-11-30, Q21 and Q29 on 2026-12-01). A decided question is described as decided, with the
   decision, not as open.
4. `docs/examples/`: code sketches supplied for discussion (ideas, not
   templates).
5. The existing pages in `docs/design/`, especially `01-topology-replicas-sampling.md`,
   which is the model for style and depth.

## What every page contains, in this order

1. **Title** `# N. <issue>` and a line naming the survey questions it feeds
   (`Survey questions: **Q22** (...), ...`).
2. **The concern in the operator's words**, when the operator wrote about it:
   quote the operator's prompts in `docs/sources/` (indexed in
   `docs/sources/*-prompts.md`), dated "Draft (operator, ...)" blocks, or what
   the operator said in a session, in a block quote. Undated Draft blocks were
   written by Gemini as a session summary; never present them as the
   operator's words (call them "the Gemini session summary"). Correct typos, spelling
   and capitalization in the quote (operator, 2026-12-01), but never change its
   meaning or paraphrase it.
3. **The problem in plain words.** What the code has to do, and why it is a
   decision at all. Assume a reader who knows molecular simulation and some
   C++, but not this project's discussions. Define every term the first time
   (communicator, softcore, virial, link atom ...). A small table helps when
   several methods or cases are compared.
4. **A picture.** One mermaid diagram (GitHub draws it) showing how the parts of
   the code interact for this issue: who calls whom, what data flows where,
   what is shared and what is per copy. Keep labels short; use `<br/>` for line
   breaks inside a node.
5. **The options.** One subsection per option (match the survey question's
   option keys where there is one). Each option has:
   - a short code sketch (C++ unless the issue is about something else), 10–30
     lines, showing what using that option looks like;
   - **Benefits**: bullets;
   - **Limitations**: bullets.
   When the options can be combined, say so in a final "both" option, with what
   combining costs.
6. **What else it affects.** Other pages and questions this decision constrains
   or depends on, as links.
7. **The survey questions**: each question in one line, as the survey asks it.

## Rules for the code sketches

- They are illustrations, simplified to show one idea. Say so once on each page
  if a reader could mistake them for proposed code.
- **Classes and structs own their data in C++ containers** (`std::vector`,
  `std::string`, ...) for memory safety. **Raw pointers appear only where data
  crosses a C-style interface**: to a plugin or external library, or to a GPU
  kernel. Show that crossing explicitly (`vec.data()`, a size) when the page is
  about an interface. At a plugin boundary, show the decided pattern (page 2,
  Q29): C views (pointer plus count, offsets plus indices for nested lists)
  in the header, and the header-only C++ wrapper turning them back into
  `std::span`/`std::vector` inside the plugin. (Operator, 2026-12-01: "Structs and classes should
  always store their data in c++ containers for memory safety. One should only
  use raw pointers when passing data through a C-style interface, which is
  usually limited to the interface between the program and external
  libraries/plugins and gpu.")
- Follow the other "Draft" rules in ARCHITECTURE.md (structure of arrays,
  accumulate forces with `+=`, explicit units at interfaces, no C++ types across
  a C interface).
- Prefer names a reader understands (`State`, `Topology`, `plugin.eval`) over
  invented API detail.

## Rules for the text

- Plain English, short sentences, active voice. No AI-session jargon (no
  "seat", "dispatch", "D-item"), no "Notes (Claude)" labels: the page speaks to
  the reader directly.
- Be even-handed: every option gets real benefits and real limitations. Do not
  recommend an option unless the group has decided it; then say it is decided
  and link the decision.
- Mark anything unverified as unverified (for example claims about how other
  engines work, taken from a model's summary).
- Keep each page readable in about ten minutes; split an issue into two pages
  rather than letting one grow without bound.
- When the operator explains a design concern in a session, add the
  explanation verbatim to the matching page's "concern" section in the same
  session, so it is not lost.

## After writing

- Update the table in `docs/design/README.md` (title, questions, status
  `written` or `decided`).
- Check that every survey question appears on exactly one page (a question may
  be mentioned on others as related).
- In `rounds/<round>/questions.yaml`, the background of each question may end
  with a link to its page, so survey readers can open the explanation.
- Commit with a message naming the pages changed.
