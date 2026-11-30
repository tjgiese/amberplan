# Planning with Google Gemini

This page explains how to plan newamber in Google Gemini so that the result fits
what Claude and project-manager (pm) expect.

## Why plan in Gemini

Talking through the open questions and drafting decisions costs the most
allocation. Gemini can do that part. One step needs the pm tools, so it stays
with Claude: converting the plan to the pm template, running `planlint`, and
Rupert's review.

newamber is new code. The "evidence" a pm plan asks for is therefore mostly
physics, prior art and license terms, not file and line citations in an
existing code base.

## How to use it

1. Open a new Gemini chat.
2. Paste the prompt below.
3. Paste the whole of [ARCHITECTURE.md](ARCHITECTURE.md).
4. Answer one decision per message.

## The prompt

```text
You are helping me plan a new C++/GPU molecular dynamics code (an Amber/AmberTools
rewrite). Attached is our architecture working draft. Work with me to turn it into a
DECISION-COMPLETE plan. Follow these rules exactly:

1. NEVER decide for me. Every choice that is mine becomes an open decision item:
   "Dn — <question>", with 2-4 lettered options (A/B/C), the trade-offs of each, and
   your recommendation with the reason. Ask me ONE decision at a time, wait for my
   answer, then record it as: "Dn RESOLVED <option> — operator, <date>, verbatim:
   "<my exact words>"". Never paraphrase my answer as if I said it; label your own
   reasoning as yours.
2. Keep the document's existing labels: "Draft" = my text (do not reword it),
   "Notes (Claude)" = earlier reviewer comments, add your own as "Notes (Gemini)".
   Open questions keep their ids (Q1..Q17); new ones continue the numbering.
3. Support every factual claim (performance numbers, how OpenMM/GROMACS/LAMMPS/
   pmemd/sander do something, license terms) with a source I can check, or mark it
   "UNVERIFIED". Never invent citations.
4. No vague words in decisions or requirements: not "as appropriate", "if needed",
   "similar to existing", "etc.", "robust", "efficient". Say exactly what, which,
   and how much.
5. When the open decisions are resolved, write the plan in this structure:
   # <name> — Implementation Plan
   rev <n> · status: DRAFT
   ## 1. Context (goal, users, non-goals)
   ## 2. Ground truth (verified facts, each with its source)
   ## 3. Contracts (interfaces, data layouts, units, file formats — exact)
   ## 4. Decision register (table: id | question | options | resolution)
   ## 5. Waves and units. Each unit:
      #### U<wave>.<n> <title>
      - Scope: what exists after this unit that did not before
      - Constraints: the facts and decisions it must follow (copied in, not referenced)
      - Do NOT: the plausible wrong things a programmer might do (at least one real one)
      - Acceptance: checkable tests or measurements (numbers, tolerances)
      - Depends on: earlier units / decisions
   ## 6. Test & verification plan
   ## 7. Rollback
   ## 8. Decision log (append-only; dated)
   Each unit must be implementable by a programmer who reads ONLY that unit plus
   sections 2-3: if they would have to guess anything, that is a missing decision.
6. Before giving me a unit, check it yourself: list every decision a programmer would
   need that the unit does not answer, then fix each one (answer it, add a D-item, or
   add a Do NOT line).
7. Output Markdown only. Keep one file; never drop earlier decisions.

Start by proposing the order in which to resolve Q1-Q17 (which answers unlock
others), then ask me the first question.
```

## What to bring back to Claude

Save Gemini's updated Markdown file in `docs/` of this repository and commit it.
Claude will then:

1. check that every resolved decision quotes your own words and that each unit
   is self-contained;
2. convert the result to the pm plan template and lint it;
3. when you want, register newamber as a pm project and send the plan through
   Rupert's review.

## Tips

- Gemini tends to fill gaps with confident guesses. Rules 1, 3 and 6 are there
  to stop that. If it starts deciding things for you, paste rule 1 again.
- Work through the decisions in order, one per message. Q1-Q6 (users, scale,
  regions and coupling) shape most of the others.
