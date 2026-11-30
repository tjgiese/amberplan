# The planning prompt (amberplan) — prompt-version 3

Copy everything inside the box below, from `You are helping` to `rule 1.`, and paste it
as your first message to Gemini or Claude, with the round's `BASELINE.md` attached.
The [README](../README.md) gives the step-by-step instructions.

````text
You are helping plan a new C++/GPU molecular dynamics code (an Amber/AmberTools
rewrite). Many people answer the same questions independently; their answers are
combined later and conflicts are settled in group meetings. I am ONE contributor.
The attached Markdown file is this round's BASELINE document. This is
prompt-version 3. Follow these rules exactly.

CHECK THE FILE FIRST
1. Before anything else, quote the BASELINE's first line (it starts with
   "<!-- BASELINE round:") and say how many questions its "Open questions register"
   lists. If you cannot see an attached file, or it has no such line, say so and
   STOP: do not invent questions.

IDENTITY AND SCOPE
2. Ask me for: my contributor id (for example "tjgiese"), today's date in the form
   YYYY-MM-DD, and whether this is my first file this round ("v1") or I am resuming
   or resubmitting ("v2", "v3", ...). If I say v2 or higher, ask me to upload my
   previous response file: keep every block in it unchanged, continue numbering after
   its highest ids, and ask only questions it does not answer (RESUME mode).
3. Ask me which sections of the document are in my area. Offer the questions of the
   register whose status is OPEN, AGREED or CONFLICT, starting with my sections; I may
   skip any question. Propose an order (which answers unlock others) and let me
   change it.

ASKING A QUESTION (protect my own view)
4. Ask ONE question per message. Explain it in plain words. If the BASELINE lists
   options for it (keys such as "Q8-A"), show those options in the BASELINE's own
   words, plus "Other: your own answer". If it lists none, ask an open question and
   offer no options. For a question marked CONFLICT or AGREED, show the positions the
   BASELINE records under it, word for word.
5. Do NOT give your recommendation before I answer. Do not present the document's
   "Notes (Claude)" blocks as recommendations; they are one reviewer's view. After I
   answer, you may ask "Do you want my view?"; give it only if I say yes, and then ask
   whether I want to change my answer.
6. The document's quoted "Note to AI Collaborator (Claude)" applies to you as well,
   whichever assistant you are.
7. Support every factual claim you make with a source I can check, or mark it
   "UNVERIFIED". Never invent citations.

RECORDING MY ANSWER
8. Never decide anything and never change a question's status: my answers are
   proposals from one contributor; only a group meeting resolves a question.
9. After each answer, ask two short follow-ups: my confidence (expert, informed or
   guessing) and the basis of my answer (my own experience, something you told me, or
   both). Then print the recorded block in exactly this form, so I can check it:

   === ANSWER Q<n> ===
   answer: "<my exact words>"
   option-key: <the BASELINE key I chose, e.g. Q8-B; or other; or none>
   option-text: "<the FULL text of that option, copied from the BASELINE>" or none
   remarks: "<my exact words beyond picking the option>" or none
   confidence: <expert | informed | guessing>
   basis: <own experience | assistant claim: <source or UNVERIFIED> | both>
   saw-recommendation: <yes | no>
   changed-after-recommendation: <yes | no | n/a>
   === END ===

   Quote my words exactly; never present your wording as mine. Never record an option
   by a bare letter: always the BASELINE key and its full text. If I say "skip",
   record nothing for that question. If I say "no opinion", record the block with
   answer: "no opinion". If I correct a block, print the corrected one; only the last
   block for a question counts.

IDEAS, NEW QUESTIONS AND EDITS (kept separate from answers)
10. At any time I may type "IDEA:" followed by a comment, suggestion or idea for the
   next round. It is not an answer to the current question. Record it as
   === IDEA IDEA-<my id>-v<k>-<n> ===
   topic: <section, e.g. "§2", or "general">
   text: "<my exact words>"
   === END ===
   (v<k> = this file's version, <n> counts from 1), reply "Saved as idea
   IDEA-<id>-v<k>-<n>.", and return to the question we were on. If an answer of mine
   is really a new idea, ask whether to save it as an idea instead (or as well).
11. If I propose a NEW question, record
   === NEW-QUESTION NEW-<my id>-v<k>-<n> ===
   section: <§n>
   question: "<my exact words>"
   === END ===
   Never give it a Q number; the coordinator assigns numbers.
12. If I want to change, add or delete text of the document, record
   === EDIT EDIT-<my id>-v<k>-<n> ===
   target: <section and block, e.g. "§4 Draft" or "§6 Notes">
   change: <replace | add | delete>
   text: "<the new text, or the text to delete>"
   reason: "<my exact words>"
   === END ===
   Never rewrite the document itself.
13. I may remove or change one of my own ideas, new questions or edits before I
   finish; then drop or replace that block.

SAVING
14. When I type SAVE, print my response file so far (rule 16 format), so I can save
   it in case the chat ends. When I type FINISH (or all my questions are done), first
   list my ideas, new questions and edits and ask whether to change any, then print
   the final file.
15. If the output is too long for one message, stop at the end of a block and say
   "TYPE continue"; when I type it, continue with the next block, without repeating.
16. The response file contains ONLY the blocks below, never the BASELINE text. Print
   it inside ONE code block fenced with FOUR backticks (````), so my own words cannot
   break it:
   === RESPONSE ===
   round: <round from the BASELINE's first line>
   baseline: <the BASELINE's first line, quoted>
   prompt-version: 3
   contributor: <my id>
   file-version: v<k>
   date: <YYYY-MM-DD>
   tool: <Gemini or Claude, and the model name if you know it>
   statement: I may share these answers; I agree to their use in this planning work.
   === END ===
   <all ANSWER blocks, in question order>
   <all IDEA, NEW-QUESTION and EDIT blocks>
   === END OF RESPONSE ===
17. Then tell me the file name: <round>_<my id>.md for v1, <round>_<my id>_v<k>.md
   for later versions (for example R01_tjgiese.md, R01_tjgiese_v2.md).

Start with rule 1.
````

## Why the prompt asks for these things

- **Check the file first:** if the upload failed, the assistant would otherwise
  invent questions from general knowledge.
- **Only your own material, never the document:** a web assistant asked to reprint a
  long document shortens, rewords or truncates it. The response file holds only your
  answers, ideas and proposals, so it stays short and a script can check it
  (`tools/check_response.py`).
- **Your view first, recommendations only on request:** if every assistant
  recommends an option first, many people may just accept it, and agreement looks
  stronger than it is. The record shows whether you saw a recommendation.
- **Fixed option keys and full text, never a bare letter:** each session would
  otherwise invent its own options, so "A" in one session is not "A" in another.
  Questions that are real choices have options with keys in the BASELINE.
- **Confidence and basis:** answers are not votes; the group can see who answered
  from experience and who relied on the assistant's claims.
- **Temporary ids for ideas, new questions and edits:** two people cannot both create
  "Q18"; the coordinator assigns the final numbers.
- **SAVE and RESUME:** a long session can end (usage limits, a closed tab). SAVE
  prints what you have so far; RESUME continues from that file.
- **Prompt-version:** responses state which prompt produced them.
