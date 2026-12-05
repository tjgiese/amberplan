# Operator comments, session of 2026-12-04 (verbatim)

The operator's own words from the Claude session of 2026-12-04, kept so the
design pages can paraphrase them faithfully. Typos are left as written.

## On QM/MM, the shared topology, and MM -> QM/MM free energy (page 4)

> I like your idea of describing the system in terms of topology, hamiltonian, and state. We need a new section in "Multiple systems, QM/MM, and the input file" that discusses how that strategy would be used in a QM/MM context. The reason why I ask is because in today's sander program, the QM/MM systems manipulate the topology to remove the MM charges, bonds, and other terms that are modeled with the electrostatically embedded QM region. When performing a MM->QM/MM alchemical simulation with multisander, one of the rank groups (sandercomm) is responsible for the MM energy using the MM topology file, whereas a separate rank group is responsible for the QM/MM energy in which the topology is manipulated by removing force field terms and parameter values from the topology. This violates the underlying premise of your suggested topology/hamiltonian/state strategy, which requires the topology to be the same. How would your data structure idea be designed for MM->QM/MM alchemical free energy simulations? Does this involve a provider in the hamiltonian to effectively mask the topology? At what point does it make sense to store a modified copy of the topology? What are some suggestions? Their benefits? Limitations? Performance considerations? What do you suggest?

## Comments on the first draft of that section (page 4, "The MM terms the QM region replaces")

> Comment on option A: I disagree, it doesn't rule out computing the shared terms once. It just means that a decision is made how the two systems distribute the shared terms between each other. Comment on Performance: The Hamiltonian-changing perturbations typically use a linear lambda schedule, so all we need is the U0 and U1 energies computed by the 2 systems to calculate any lambda value for free. A parallel build of a neighborlist using spatial decomposition could be used to build the lists for both systems in tandom. I don't know how views work but I would imagine that masking the topology has got to ruin SIMD parallelization and loop unrolling. Can you explain your suggestion while addressing these points in your explanation.

## Question on option C's term ordering and views (page 4)

> The way I understand it is: the "provider" does some sort of sort on an array so that removed/zeroed values are at the end to skip them. Does the sort only happen once? Or does it happen every time one initializes a loop with a span?  After the sort, the data is contiguous in an array copy stored somewhere? Where? If the point is to perform a sort to remove some elements, then I can imagine that making sense if there were a large number of elements to skip, but the QM region  is very small in comparison to the MM region, so it isn't going to save much time. And how can they share a nonbond list if their elements are scrambled based on their hamiltonian?

## On where the MM parameters live: builders in the Hamiltonian (page 4)

> I still have the impression that the provider-stuff is just trying to save a small amount of memory by avoiding storage of both the "input parm7" and the "hamiltonian parameters".

> Hold on "nothing records which terms the QM replaced: the knowledge exists only as the difference between two topologies." but one can write a "hamitonian provider" that takes an "input parm7" and gives the set of "hamiltonian parameters". The only difference is that if you store the result of the provider in memory, then you don't have to call the provider again; it remains as a record of which terms the QM replaced.

> yes, rewrite the sections, but I would call the input parm7 the "topology". The "hamiltonain" would contain the "MM parameter builder" and the "MM Hamiltonian parameters". The "MM Hamiltonian parameters" are the output of the "MM parameter builder". Perhaps there are other kinds of builders, like the alchemical state builder. I like the MM parameters in the "hamiltonian": I always got confused by your old design where the "hamiltonian" didn't contain the parameters of the Hamiltonian. I feel like the alchemical free energy coordianate (lambda) should have a provider in the Hamiltonian, but the lambda value should be in the state because it could be time dependent. What do you think about these comments? Do you disagree?

## Reply on the builder nuances (page 4)

> 1. But it only happens once when the program starts, and then the topology is effectively never used again other than being a record of the input settings. 2. yes. 3. We'd have to think about how the builders/providers effect each other. One can't naively chain them together if they literally removed/erased terms such that the output shape was different than the input. The subsequent builders/providers would be seeing an effective topology with an unexpected size.

## On reorganizing the pages in roadmap order (all pages)

> I like your idea of annotations, because one could use those annotations for debugging purposes. If we are planning a rewrite of the webpages, I have a few comments. We need to carry the discussion forward in a logical way that simulates how one would start the development. For example, the roadmap says we need to figure out the data structures before we can read the parameters and coordinates. Because we need those to compute the energy, which will require a plugin interface for external QM and ML software. And we also have to have a general idea of how we will approach the parallel communication strategy to understand how that effects our design choice for the plugin interfaces and data structures. Right now, we have a number of interesting considerations, but they aren't organized correctly, because it is difficult to organize because the considerations effect the design in multiple aspects -- the data structures are merely one of them. But we need to organize the considerations for the data structures near the start of the plan, and the bottom of that page should make suggestion on what the final data structure looks like that is general enough to consider all of the previous considerations, as opposed to limiting the code examples to little snippets that only illustrate the point that the consideration is trying to make. The bottom of the file is the tentative design on which the other pages will adopt as a part of their design. Does this make sense? Do you have suggestions on how to organize this? I would think that looking at the roadmap would be a good start. Perhaps go in order of the roadmap.

## On the example code from a Gemini session (all pages)

> I have some example code that we should consider. I want to share it with you. I did not directly design the code; I worked with google's AI to help me understand the way that mm kernels design their data structures for performance in a MPI parallel context. It also discusses the PME and Prolate ewald methods for long range interactions and how the ewald, parallelism, and nonbond lists interact with the QM interface. It doesn't address the alchemical free energy simulations or many of the other aspects of the design that the markdown files already discuss. We should consider both of these sources to help us prepare a design. I've never used the code before. I don't know if it's correct or not. It is not intended to be the desired approach for the design; it is merely a concrete collection of ideas for us to consider. Perhaps there are good ideas in it. Can I show it to you? Or do you want to rewrite the markdown files, then look at the code, and the edit the markdown files a second time?

## On sander's QM/MM-Ewald (pages 7 and 9)

> yes, update the outline then write page 2. Yes QM/MM-Ewald in sander Does a standard Ewald calculation (not PME) with a small number of plane waves because the QM images are well-separated, so one can tolerate using the larger cutoff required when the reciprocal space resolution is low.

## On the words "provider" and "builder" (page 2, 2026-12-05)

> page 2 needs to be modified. It uses the word "provider". At one point you also wanted to use "builder", but do you now want to call everything a "provider"? Furthermore, nobody reading this is familiar enough with software design patterns to know what you mean when you use the word "provider", so a seperate paragraph is required that explains what a provider is and what its purpose is for.

> I was merely trying to mirror your languange, but it's never been clear to me, so I said it wrong

## On C++ words, λ in option C, and "Provider" vs "ForceProvider" (page 2, 2026-12-05)

> yes, explain those words too.  In "Option C: three parts: topology, Hamiltonian and state", the discussion below the code snippet says "lambda appears in two parts, in two roles". The hamiltonian code snippet doesn't display "lambda" anywhere, so would that be in ControlVariable? Finally, page 2 sometimes uses "Provider" and sometimes uses "ForceProvider". It's confusing because it makes "Provider" sound like it doesn't provide forces -- otherwise you'd be calling it a ForceProvider. The alternative interpretation would be a "Provider" produces Hamiltonian parameters that are not static during a simulation (like the lambda value in a lambda-dependent potential energy function in which the lambda was time dependent).

## On the name "builder" (page 2, 2026-12-05)

> Is "builder" ambiguous? One could interpret that to mean Geometry Builder. Perhaps it should be ParameterBuilder?

> Are there builder's that don't produce MM HAmiltonian parameters?

## On a separate page for the C++ words (all pages, 2026-12-05)

> I think the "C++ words" should be a sepate page with anchors for cross referencing.  each page should have a list of "C++ words used on this page that link to the appropriate definition on the special C++ words page. Cross referencing can also be used on each page in the first occurance of each term on that page.

## On a separate page for methods and algorithms (all pages, 2026-12-05)

> There should be a separate page that provides summaries of algorithm and named methods, like REST2, so the explanatory background isn't long and distracting in the text. For example, the REST2 aside appearing in page 2 should likely read " REST2, one of the examples, is replica exchange with solute tempering, version 2 (Wang, Friesner and Berne, 2011). It is a Hamiltonian replica exchange method: every replica runs at the same temperature T, but in replica m the energy of a chosen "hot" region (usually the solute) is scaled by a factor λ_m ≤ 1. Additional information is provided separately. (which is a hyperlink).

> Actually, one could skip the REST2 background discussion on page 2 and instead make the "REST2 scaling" a hyperlink in the table. You could also make "PITI" a hyperink in the table, both pointing to the descriptions page.

> no. Those are either common, well-understood terms or mere classifications for a whole family of methods, where PITI and REST2 are specific methods within a family.

## On control values and weights (page 2, section 4, 2026-12-05)

> Do the control values in State contain Control Variables or Weights? Why doesn't it call "weight" the control variable? What's the distinction between a control value and a weight?

> Did you add that table and explanation to page 2? I was trying to point out something that I felt was not obvious, and thus needed clarification, because if it is confusing to me, it's likely going to be confusing to others.

> How exactly does the proposed design calculate the derivative of the weight with respect to the control variable about the control value? The table and explanation reads like these things are numbers, but calculating the chain rule derivative would require a method-call, right? From which object/class? There's an idea being expressed, but it's hard to connect the idea to an actual, practical design

> But the relationship isn't necessarily a linear combination of force rpoviders, right? It could be a softcore potential.

## On starting page 3 and renaming the old pages (2026-12-05)

> what stops us from making page 3?

(The seat's question, for context: rename the old pages so each file carries
its new number: old page 3 → `04-files-input-python.md`, old page 7 →
`09-qm-ml-regions.md`, old page 4 → a folder of source pages, such as
`docs/design/earlier/`?)

> yes, rename them and start the outline

> could you restate yoir question with some context. i dont understand

(The seat's restated question, for context: should sections 9 (exchanges
between groups) and 10 (sums over ranks) of the page 3 outline stay on page 3,
or move to pages 10 and 5?)

> keep both on page 3. please commit and push

## On writing page 3 (2026-12-05)

> go ahead and write page 3

> also, is there suppose to be pages 7 and 8? There are missing pages

> just add all the pages, then commit and push
