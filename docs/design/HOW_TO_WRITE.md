# How to write and update the design pages

The pages in `docs/design/` are written by an AI assistant (Claude) and read,
corrected and decided by people. This file is the instruction set. To update the
pages, open a Claude session in this repository and send the prompt below.

## The prompt to send

```text
The amberplan design changed: <say what changed, or which pages to revise>.
Update the pages in docs/design/ by following docs/design/HOW_TO_WRITE.md
exactly. Read it first, then the sources it names. Change only the pages the
change affects, update the table in docs/design/README.md, and show me what you
changed and why before committing.
```

## Sources (read these before writing)

1. `docs/ARCHITECTURE.md`: the earlier working record, to be revised later
   from these pages. A point marked decided there is listed under the page's
   **starting assumptions (for discussion)**, after the options, and is as
   open to discussion as they are. Do not cite
   its question numbers: the pages are standalone discussion pages.
2. `docs/sources/`: the operator's own words (prompts, session comments,
   answers). Use them to write the introduction: paraphrase and reword them,
   together with your own contributions. Never attribute your own words to the
   operator. Undated "Draft" blocks in ARCHITECTURE.md are a Gemini session
   summary, not the operator's words.
3. `docs/examples/`: code sketches supplied for discussion (ideas, not
   templates).
4. The other pages: they must stay consistent with each other. Page 2 (data
   structures) is the model for style and depth. No page is approved: every
   page is discussion material for the planners, and its suggested choices
   are proposals.

## How the pages are ordered

The pages follow the development order of
[page 1](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps):
each page covers what one or two development steps need, and relies only on
the pages before it.
- **Each consideration is discussed once,** on the earliest page it affects.
  When a consideration affects several parts of the design, each page
  discusses only the part that is its own and links back to the earlier part.
  Page 1's use-case table shows where each part goes.
- **Every page ends with a tentative design** (below) that the later pages
  adopt. A later page that needs to change an earlier tentative design says so
  and changes the earlier page too; the two never disagree.

## What every page contains, in this order

1. **Title** `# N. <issue>`, then a short note block: draft status and date,
   and that the page is discussion material (no starting assumptions here:
   nobody has seen the options yet).
2. **A numbered list of the page's sections** (one per decision), each
   with its label (below).
3. **The page's conventions:** a sentence saying that each option has
   Benefits, Limitations and Performance lists and each decision ends with a
   suggested choice; and the code conventions (below).
4. **Introduction.** The design issue in plain words for readers who know
   molecular simulation but not this project's discussions. Paraphrase the
   operator's comments, add your own contributions, and say what the use case
   requires. It includes **at least one mermaid diagram** (a flowchart of the
   problem, or of the options to choose from). Do not label the operator's
   comments "concerns". It starts with a short **"Adopted from earlier
   pages"** list: what the page takes as given from the earlier tentative
   designs, with links.
5. **One section per decision,** headed `## DX.Y <title>` (the label,
   below). Each has:
   - **the decision** in one sentence;
   - **the options**, one subsection each, every one with a small code sample
     and three lists: **Benefits**, **Limitations**, **Performance**.
     Performance has its own list because high performance is a requirement:
     state cache behaviour, memory, communication, extra passes, overlap.
   - **Suggested choice: …** with a **Why:** paragraph. It is a suggestion for
     discussion, never a decision.
   Checklists that are not decisions (for example "what the methods require")
   may be a table plus code, without options.
   Each section has a **"How other MD packages do it"** part before its
   suggested choice: how GROMACS, LAMMPS and sander/pmemd handle the
   question, each fact checked against the package's own documentation and
   linked, then how the options compare. Leave out what could not be checked.
   When an outside proposal for the decision has been supplied (another
   AI's answer, kept in `docs/examples/`), two more parts come after the
   options and before the suggested choice: **"<Source>'s comments"**,
   summarizing the design it would choose, and **"Claude's rebuttal to
   <Source>'s comments"**, saying where it agrees and disagrees and why.
   Remarks on the proposal's code that do not bear on the decision go in a
   `CLAUDE_REBUTTAL.txt` next to the proposal, not on the page.
6. **Starting assumptions (for discussion).** What the suggestions take as
   given (the earlier "decided" points), each with the sections that depend
   on it.
7. **Tentative design.** It opens with a table (Decision | Question |
   Suggested option) naming the option suggested for each section's
   question, and says that the design is that combination:
   a different option in a row changes the parts that cite its section. The page's suggested choices added up into one
   complete design: a diagram, then one listing of the full structures and
   interfaces, each member with a comment linking the section it comes from.
   It must serve every use case the page's sections considered (check it
   against page 1's use-case table), not only the case each snippet showed.
   It ends with what the later pages still fill in. This is the part the later
   pages adopt.
8. **What else it affects:** links to the other pages, with one line each.

Optional: a collapsible "C++ used on this page" box, for committee members who
know only older C++, when the page uses newer features.

## Decision labels (DX.Y)

Every numbered section has a label **DX.Y**: D for decision, X the page
number, Y the section number (D2.13 is the thirteenth section of page 2). Sections without
options (a checklist, a map) are labelled too, so Y is always the section
number. The label appears in the section's heading, in the page's list of
sections, in the tentative-design table, and in every cross-reference,
which also links the section: `[D2.13](02-data-structures.md#d213-atom-indices-when-the-atoms-are-divided-among-ranks)`, not
"D2.13". At a first mention on a page, add the section's short
name ("D2.13, atom indices under domain decomposition"). Pages that are not
rewritten yet keep their old section numbers until they are.

## Rules for the code samples

- **Modern C++ (C++20).** Data lives in standard containers (`std::vector`,
  `std::string`, `std::array`, `std::map`).
- **Raw pointers only where data crosses a C interface**: the plugin interface,
  MPI, a GPU API, the shared-memory worker. Show the crossing explicitly
  (`v.data()`, a count). Local non-owning views inside a hot loop are allowed
  when they make the loop simpler; say that they are views.
- **Owning pointers are smart pointers** (`std::unique_ptr`, `std::shared_ptr`),
  created with `std::make_unique` / `std::make_shared`. **`new` never appears.**
- Coordinates and forces are page 2's interleaved arrays (`x0 y0 z0 x1 ...`).
- Every force constant comes with its formula (for example "E = k (r − r0)², k in
  kcal/mol/Å²").
- Samples are illustrations, 5–30 lines, simplified to show one idea. Say so
  once per page.
- **The tentative design is the exception:** it is proposed code, as long as
  it needs to be, and complete enough that the later pages can build on it
  (members, types, ownership; function bodies only where they explain a rule).

## Writing rules

- **A question from the operator about a page means the page is unclear.**
  The operator reads the pages as the other planners will: what is unclear to
  the operator is unclear to them. Write the answer into the page, in words
  for its readers, and only then tell the operator where it went. An answer
  given only in the reply leaves the page as unclear as before.
- Plain words, short sentences; define each term the first time.
  The readers are Amber developers, not software designers. A design word of
  our own (force provider, parameter builder, ...) gets its own paragraph, on
  the page that introduces it, on what it is and what it is for, with the
  closest thing in sander or pmemd.
- **C++ words** (base class, span, view, ...) are defined once, on the
  [C++ words page](CPP_WORDS.md), with the closest thing in Fortran, sander or pmemd. A
  word a page needs that is not there yet is added there first.
  - Every page has a line "**C++ words used on this page**" after its list of
    sections, linking each word to its entry.
  - The first use of each word on a page links to its entry as well.
- **Named methods and algorithms** (REST2, PITI, ...) are summarized on the
  [methods page](METHODS.md), not explained in the text. A page links the
  name and keeps only what the design needs from the method. The page is for
  specific methods within a family (REST2, PITI); common, well-understood
  terms and names of whole families (TI, FEP, MBAR, replica exchange, PME)
  get no entry.
- Name things, not bare numbers: "the plugin interface (page 5)", not "#5".
- Facts about other codes (LAMMPS, GROMACS, OpenMM, pmemd) are stated only when
  checked; otherwise mark them "(unverified)" or leave them out.
- When the operator explains something in a session, add the words verbatim to
  `docs/sources/` the same day, so they are not lost.
