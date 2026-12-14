---
name: draft-spec
description: Draft or extend a method spec in docs/specs/ from a paper PDF, for the user to verify by hand. Use when asked to create, draft or update a spec for a cited paper, model or method.
argument-hint: "[bibkey] [path to PDF]"
---

Draft a spec for: $ARGUMENTS

A spec is this project's transcription of a published method. Code is written from the spec, so a transcription error here becomes a wrong result everywhere downstream. Your job is an accurate draft that makes the user's verification fast. The user, not you, decides what is verified.

1. Read the whole paper and any supporting information, in page ranges if it is long. If no PDF path was given, look in `docs/papers/`. If it is not there, ask.
2. Settle the scope before transcribing, and write it in the spec's Scope section:
   - **Full form**, only when the project replicates the paper's model or results (as with haghpanah2013): transcribe everything the replication needs.
   - **Short form**, for every other paper: methods papers cited for a few equations, and data or context sources cited for some values. Transcribe only the items the project will use, each named by its use in the Scope section (for example "ramp rates by load band, for the feed trajectory"). An item is in only if the project's code, configs or tests will read it, or it is the evidence for a kept item's reading. Being interesting, nearby on the page, in the same table, or part of the paper's own case is not enough. Leave out rows of a source table that are not used, and state that in the section. Equipment or processes the project does not model (another capture technology, a different plant section) are out, even where the paper's numbers depend on them.
   - Every left-out topic goes in the Scope section's "Not transcribed" list, briefly, with pages. Nomenclature, assumptions, ambiguities, validation targets and "not given" rows cover kept items only. A completeness check is against the scope, not against the paper.
   - If it is unclear whether an item will be used, ask before transcribing it; do not include it to be safe.
3. Copy `docs/specs/_TEMPLATE.md` to `docs/specs/<bibkey>.md` and fill the sections the scope needs, with numbered subsections as the template shows; a section with nothing in scope says "None in scope." Each item goes in one place only: cross-reference it rather than repeat it. Classify every entry in "Ambiguities and errata" by the template's E/A/U/M legend.
4. Transcribe the items in scope; do not paraphrase or tidy:
   - equations in LaTeX, with the paper's own numbers and the page they are on;
   - parameters exactly as printed (value and unit), then the SI value with the conversion shown;
   - boundary and initial conditions for every process step;
   - the definition of every reported metric;
   - nomenclature rows: cite the source of each meaning by the first of these that applies: (1) the paper's Nomenclature section: its wording, verbatim, with no citation and no "Nomenclature" marker; (2) an equation, table or figure number where the symbol is defined or printed, e.g. (Eq. 42), (Table 3), (Figure 1), (SI Table 1); (3) a page number, (p. n) or (SI p. n), only when no equation, table or figure applies. Wording taken from outside the Nomenclature is quoted exactly. Note a per-component form the equations use, e.g. used per component as $k_i$ in Eqs. (A.4), (40). Never merge wording from two places into one uncited meaning, and label any explanatory words of your own "spec wording:". State this rule in the header of the spec's nomenclature section.
5. Check each equation for dimensional consistency using the nomenclature units. Record any inconsistency under "Ambiguities and errata", listing there every equation that is evidence for it. Do not silently fix it. Keep units and dimension checks out of equation notes: units belong in the nomenclature, and inconsistencies in "Ambiguities and errata".
6. Where the PDF is unclear (a subscript, a sign, a unit, a symbol used with two meanings), write `UNCLEAR` with the page and the candidate readings. Do not choose one.
7. Use only this paper and its supporting information. If the paper defers to another reference for an equation or value, record that reference and leave the item open. Do not fill it from memory or from another source.
8. List validation targets: each figure or table in scope that this project will reproduce or check against, with its operating conditions and whether the values are printed or would need digitising.
9. Leave every "Verified" cell empty and the status as `draft`. Never fill them, including when asked to finish or tidy a spec.
10. End with a short list for the user: items marked UNCLEAR, dimensional inconsistencies, values taken from supporting information, anything you could not find, and the topics left out of scope, so the user can bring any back.

Edits under `docs/specs/` prompt the user for approval. That is intended.
