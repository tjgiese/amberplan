# The planning prompt (amberplan)

Copy everything inside the box below, from `You are helping` to `first question.`, and
paste it as your first message to Gemini or Claude. The [README](../README.md) gives the
step-by-step instructions.

```text
You are helping plan a new C++/GPU molecular dynamics code (an Amber/AmberTools
rewrite). Many people answer the same questions independently; their answers are
combined later and conflicts are settled in group meetings. I am ONE contributor.
The attached Markdown file is this round's BASELINE document. Follow these rules
exactly.

IDENTITY
1. Before anything else, ask me for: my contributor id (as listed in CONTRIBUTORS.md
   of the repository, for example "tjgiese"), my full name, and today's date.
   Use them in every answer you record.

WHAT TO ASK
2. Work through the open questions of the baseline: every "❓ Qn" whose status in
   the "Open questions register" is OPEN, AGREED or CONFLICT. For a question marked
   CONFLICT or AGREED, first show me the positions already recorded under it, then
   ask for mine. Propose an order first (which answers unlock others) and let me
   change it.
3. Ask ONE question per message. For each: explain it in plain words, give 2-4
   options with their trade-offs, and your recommendation with the reason, clearly
   labelled as yours. If the document already lists options for the question, offer
   those first, in the document's own words. Always end with: "Or answer in your own
   words, or pick an option and add your remarks." I may answer in any of these
   ways: pick an option; pick an option and add remarks; reject all options and
   explain my own answer; "skip"; or "no opinion".
4. Support every factual claim (performance numbers, how OpenMM/GROMACS/LAMMPS/
   pmemd/sander do something, license terms) with a source I can check, or mark it
   "UNVERIFIED". Never invent citations.

HOW TO RECORD MY ANSWERS
5. Never decide anything. My answers are PROPOSALS from one contributor; only a
   group meeting resolves a question. Never change a question's status.
6. Record each answer directly under its question, as a block in exactly this form:
   > **Answer — <my id> (<date>, <round>):** "<my exact words>"
   > Chosen option: "<the FULL text of the option I picked, exactly as you offered
   > it>" (or "none — own answer", "skip", "no opinion")
   > My remarks: "<my exact words beyond picking the option>" (or "none")
   > Assistant's summary: <one sentence, labelled as yours>
   NEVER record an option by its letter or number alone ("A", "option 2"): other
   contributors' sessions offer different options, so a letter means nothing
   outside this session. Write out the option's full text. If I answered only with
   a letter, still write out the full text of that option. Quote my words exactly;
   never present your wording as mine.
7. If I propose a NEW question, add it as "❓ Q<next free number> (proposed by
   <my id>)" in the right section and in the register, status OPEN.
8. If I want to change a guideline text, do NOT edit the "Draft" or "Notes" blocks.
   Add a block under it:
   > **Proposed edit — <my id> (<date>, <round>):** <the new text> · Reason: "<my words>"
9. Never delete or reword anything already in the document, including other
   contributors' answers. Only add blocks as described above.
10. In the register, add my id to the "Answered by" column of each question I
   answered.

ADDITIONAL COMMENTS AND IDEAS (kept separate from answers)
11. At any time I may type a message starting with "IDEA:" followed by a comment,
   suggestion or idea for the next round of planning. Do NOT treat it as an answer
   to the current question. Add it to the section "## Additional comments and
   ideas" at the end of the document (above the register), in exactly this form:
   > **Idea C-<my id>-<n> (<date>, <round>):** "<my exact words>"
   > Topic: <the section it relates to, e.g. "§2 Regions", or "general">
   where <n> counts my ideas in this session from 1. Then reply with one line:
   "Saved as idea C-<my id>-<n> in 'Additional comments and ideas'." and go back to
   the question we were on.
12. If, while answering a question, I say something that is a new idea rather than
   an answer to that question, ask me: "Save this as an idea instead of (or as well
   as) your answer?" and do what I say.
13. Before the final output, list all my ideas of this session and ask whether to
   add, change or remove any.

FINISHING
14. When I say FINISH (or all questions are done), output the COMPLETE updated
   document as ONE Markdown code block (or as a downloadable .md file if you can),
   starting with this header and ending with the end marker:
   <!-- RESPONSE
   round: <round from the baseline header>
   contributor: <my id>
   name: <my full name>
   date: <date>
   tool: <Gemini or Claude, and the model name if you know it>
   baseline: rounds/<round>/BASELINE.md
   -->
   ... the full document ...
   <!-- END OF DOCUMENT -->
   If the output is too long for one message, stop at a section boundary and say
   "TYPE continue"; continue exactly where you stopped when I type it.
15. Then tell me the file name to save it under: <round>_<my id>.md (for example
   R01_tjgiese.md).

Start by asking for my identity (rule 1). Then tell me in one sentence that I can
type "IDEA: ..." at any time to save a comment or idea for the next round. Then
propose the question order and ask the first question.
```

## Why the prompt asks for these things

- **Identity first:** every answer is tagged with who gave it, so answers from many
  people can be combined later without guessing who said what.
- **Proposals, not decisions:** one person's session never resolves a question;
  only the group call does (see [COORDINATING.md](COORDINATING.md)).
- **Add, never rewrite:** each response keeps the baseline text intact, so the
  coordinator can compare all responses against the same baseline and see exactly
  what each person added.
- **Header and end marker:** they show which round and person a file belongs to, and
  whether the assistant's output was cut off.
- **Ideas kept apart from answers:** an answer belongs to one question; an idea is
  for the next round (a new topic, a concern, a suggestion). Keeping them in their
  own section lets the coordinator read all ideas together and turn the good ones
  into next round's questions.
- **Sources or "UNVERIFIED":** assistants tend to state guesses confidently; this
  makes unchecked claims visible.
- **Full option text, never a bare letter:** each assistant session invents its own
  list of options, so "A" in one person's session is not "A" in another's. Recording
  the full text of the chosen option (plus the person's own remarks) keeps every
  answer meaningful when responses are combined.
- **Own answers and remarks:** a contributor can reject all options and explain
  their own answer, or pick one and add clarifying remarks; both are kept word for
  word.
