# Assurance

Status: unrefereed research candidate. AI-assisted. Computer-assisted proof. Not peer reviewed. Not formally verified.

## What rests on what

| Step (paper location) | Kind of argument | Programs in `package/src/` |
|---|---|---|
| The saddle cycles, their stable curves and the crossing at r* (Sections 2 and 3; Theorem A) | validated integration for the whole interval of r, and written proof | `crisis/`, and again `second/` |
| The interval of width 10⁻¹² for r* (Section 2) | orbits in 405-bit ball arithmetic | `second/tight.py` alone; `crisis/` gives the wider interval (24.0579003875, 24.0579003885) |
| Arbitrarily long passages near the origin (Section 4) | written proof from inequalities between numbers | `scalars.py`, `second/inequalities.py` |
| Capture by the equilibria below r* (Section 5) | validated integration and written proof | `crisis/`, and again `second/` |
| Trapping region, splitting, one attractor (Sections 6 and 8) | written proof; the physical measure comes from a cited theorem of Araújo, Pacifico, Pujals and Viana | none |
| Continuation to r = 24.741 (Section 9) | validated integration on 683 steps of r, and written proof | `range/`, and again `second/range/` |
| Lifetime bounds and the limit law (Sections 7 and 10; Theorems C and D) | written proof | none |
| The explicit case r = 24.0578 (Section 11; Theorem E) | validated integration and written proof | `finite/` and `crisis/` only: **one program, not two** |
| Figures 1 and 2, and the estimate of the mean near 10¹⁸ | ordinary floating-point computation; not part of any proof | `package/figures/`, `package/numerical/` |

A program stops with an error when an inequality fails. `checks.py` then requires the printed bounds in exact fractions. Appendix A of the paper says for each inequality which of the two enforces it. No check
uses an `assert` statement, so `python -O` removes nothing.

Controls: `controls.py` makes 116 damaged copies of records, and each must be rejected. Further programs compare different ways of computing the same quantity. These controls test the programs, not the arguments of the paper.

The two programs share no code for arithmetic, integration, events or covers. They share the mathematical reduction: charts, strips, cones and the list of inequalities. Their agreement supports the
computed statements, not the arguments built on them. The second program is a recalculation by the producer of the first. It is not an independent reproduction, and it covers Theorems A to D only.

Not machine-checked: every written argument, including the passage near the origin, the attractor, and the lifetime laws. The computation trusts the C++ compiler, the processor with IEEE binary64 arithmetic,
Python, and FLINT with its Python binding for one program. A stored record that had been altered consistently within the bounds would be accepted by the checker; only a new run tests the numbers.

## Review record

The reviews were AI-assisted and adversarial. They are internal checks, not peer review. No human specialist has read the paper or the programs.

1. **Parts.** Five checks of parts were made, by reviewers that had not written them. Two reviewers separately checked the threshold, the attractor near it and the escape below it. One checked transitivity and the
   continuation. Two separately checked the limit law, and one of these also the explicit bounds. None found a fatal error; they asked for repairs to the written arguments, which were made.
   In addition, a second program recalculated the inequalities near the threshold and those of the continuation.
2. **Paper.** Two reviewers read a draft of the paper. The one that read the proofs found that Theorem C(b) was false as printed: the order of the constants was wrong, because the distance from r* must
   depend on the bounds of the density. It also found missing regularity arguments in the proof of Theorem D. The one that read the computed statements and the programs found no wrong inequality. It found that
   one column of a table was not enforced by the checker, and that the text claimed too much for the checker. All of this was repaired.
3. **Changed proofs.** A new reviewer then read the changed proofs and found no major defect. It asked for minor repairs, which were made. Those last changes were checked by the producer only. Version 0.1.1-candidate changes nothing in the mathematics and was not reviewed again.

## Prior art

Searches on 29 December 2026 covered arXiv, DataCite, OpenAlex, GitHub and the web. They found no earlier proof of the statements of Theorems A to E for these equations, and no announcement of one. The transition,
its mechanism and the exponent are old, and Section 1.3 of the paper gives the credit. Limits: zbMATH and MathSciNet were not searched; many hits were judged by title or abstract; Robbins (1977) and Grebogi, Ott and
Yorke (1982) were seen in abstract only; Sparrow's book of 1982 was not consulted; several other sources were read in the relevant sections only. A search of limited scope is not proof of absence. `RESEARCH_GATES.json` lists the queries that bear on each claim, as they were sent, with time, service and result, and says how far the main sources were read. The search record of version 0.1.0-candidate was incorrect; `PROVENANCE.md` says how.

## Runs

See `REPLAY_RECEIPT.md`. The research CI checks the stored records and makes the quick selection on Linux at every push, and the full run on request.
