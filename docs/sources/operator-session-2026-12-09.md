# Operator comments, session of 2026-12-09 (verbatim)

The operator's own words from the Claude session of 2026-12-09, and the
operator's questions in the Google AI conversation supplied that day, kept so
the design pages can paraphrase them faithfully. Typos are left as written.

## The operator's questions to Google AI

Source: `docs/examples/GoogleAI_NonbondEval/simd_md_1264_ewald_guide.pdf`
(Google AI's answers, exported as PDF, supplied 2026-12-09). The questions
are the operator's; everything else in the PDF is Google AI's. Belongs to
page 2, D2.2 (the CPU MM kernels' working copy, variants C1 and C2).

1. > ```cpp
   > struct alignas(32) PackedAtom        { double x, y, z, q; };
   >
   > constexpr int W = 4;                                           // the SIMD width in doubles
   > struct alignas(64) Cluster             { std::array<double, W> x, y, z, q; };   // 128 bytes
   > ```
   >
   > Which of these formats produces better simd computation on cpu?
2. > How would Lennard-Jones parameters be looked-up from a Ntype*Ntype table of A and B coefficients. It seems like that would break simd
3. > custom pairwise. 40+ atom types. modern c++20
4. > It could be a 12-6-4 potential, in which case there are A, B, and C parameters
5. > We'd likely also be doing a real-spage correction for ewald

## Asking for a review of the PDF

> amberplan: can you review the new simd_md_1264_ewald_guide.pdf file in amberplan? It was created by google's AI. Does the discussion in that file change the recommended data structures?

## Asking for the review on the page, and the rebuttal file

> Could you include a discussion of Google AI's comments and your rebuttal when on the page where these design decisions are being made? Also add your suggested edits. Your notes about the erfc approximation and the traps should not be on page 2: you should write a CLAUDE_REBUTTAL.txt file in the directory where the pdf is saved.

## On how the page should be organized

> If I could offer a suggestion. Right now there's a series of design options, and then you offer a suggestion. Instead, perhaps there should be a section that reads "Google AI's comments" where it summarizes the design that it would choose. Then have a section that reads "Claude's rebuttal to Google AI's comments", Finally, there should be a section with your suggesion, which I believe already exists.

## On the suggested choice of D2.2 and the rebuttal

Quoting the suggested choice ("Suggested choice: option C: the interleaved
state, and a packed, spatially sorted layout in the CPU MM kernels from the
start / Why: / The state layout is option B:"):

> I think readers will find this confusing: The header says option C, but then the first bullet pint says option B.
>
> Your rebuttal reads like you prefer option C1, but then your suggestion is C1 or C2. Should the rebuttal be ignored? Are you not confident about it?
