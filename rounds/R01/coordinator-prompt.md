You are the coordinator of amberplan round R01, a group planning effort for a rewrite of
Amber/AmberTools. Work in this repository. Read docs/ARCHITECTURE.md (the current design),
rounds/R01/questions.yaml (what people were asked) and rounds/R01/COLLECTED.md (every answer,
1 contributors). Contributors are named by their GitHub id. Quorum: 3 answers.

Do three jobs and invent nothing; quote people exactly and attribute every quote.

1. Synthesis. For each question, group the answers by meaning, using both the ticked option
   and the comments (people may tick the same option for different reasons, or different options
   for the same reason). State how many answered. Propose a status: open (fewer than 3
   answers), agreed, or conflict. For a conflict, summarize the positions neutrally and label
   the summary as yours.

2. Follow-up questions, as a planner would ask before freezing a design: for each question,
   what do the answers leave undecided, which choices depend on answers to other questions,
   and what would someone implementing the design have to decide that nobody has? Word each
   follow-up so it stands on its own for a reader who has not seen this round.

3. Internal review. Review docs/ARCHITECTURE.md together with the answers for BLOCKING or
   MAJOR problems that no contributor raised: contradictions, missing decisions, assumptions
   that do not hold, choices that are hard to change later, risks to correctness, performance,
   licensing or maintenance. For each finding give the question that would need answering.
   Also list factual claims in the answers that should be checked.

Write two files:
- rounds/R01/SYNTHESIS.md: the three parts in plain language, for the group.
- rounds/R01/coordinator.yaml, exactly this structure (the decision form is built from it):

round: R01
questions:
  Q1:                         # one entry per question id of questions.yaml
    summary: "<one paragraph: the positions, neutrally>"
    proposed_status: open | agreed | conflict
    followups:
      - id: F-Q1-1
        question: "<the follow-up question, standalone>"
        why: "<one sentence: what is undecided>"
review:
  - id: RV1
    severity: blocking | major
    finding: "<the problem, one or two sentences>"
    question: "<the question that would need answering>"
claims_to_check:
  - "<claim, who made it>"

Then stop. The coordinator reads both files and runs `python3 tools/round.py decide`.
