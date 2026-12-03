# December writing pass

The referee found the structural results difficult to distinguish from the computational evidence. The abstract now gives the mathematical bounds first, then describes the checks and their corpora. The referee's requests for new proofs, an outside comparison and a versioned release require separate work.

| Section | Prose change |
|---|---|
| Introduction | Named the parabolic-subdivision issue in the heading and separated the timing result from its qualification. |
| Problem and prior work | Shortened the scope statement and the explanation of the support matrix. |
| Face types | Introduced the degree bounds in terms of the data needed to represent the output. |
| Exact conjugate | Distinguished the closed forms on individual cells from the maximum across cells. |
| Exact biconjugate | Explained why the algorithm uses direct envelope formulas before listing the cases. |
| Verification | Named the decisions made with rational arithmetic and described the integer fallback separately. |
| Performance | Shortened the introduction to the corpus totals and named the timing conditions directly. |
| Case studies | Introduced the three-piece example before describing its input and computed output. |
| Code and data | Removed the introductory filler before the requirements list. |
| Conclusion | Separated the algorithm, verification and benchmark claims. Qualified the parallel Rust comparison by machine and benchmark. |

## Sentences for Claude to check

- Abstract, “symbolic MATLAB reference.” Section 9 says the timed exact engine runs on base MATLAB. Check which implementation supplied the denominator.
- Introduction, “the biconjugate” followed by the equality to the conjugate of the convex envelope. Applying a conjugation to the envelope generally gives the conjugate. Check the displayed relationship against Section 5.
- Abstract and conclusion, the sentences claiming a committed test for each claim. Tests on a finite corpus cannot establish the general degree bounds. Check the intended scope of “each.”
- Abstract and Section 6, the four oracles said to share no code with the engine. Check the independence claimed for stored outputs and port-to-port comparisons, particularly where ports call the same library.
- Section 7.2, the sentence prescribing three repetitions and two passes. The December table reports five valid repetitions per fixture. Identify which runs used the older protocol.
- Section 7.2, the sentence saying a referee can replay the benchmark from JSON alone. The inputs can be recovered from JSON, but timing them requires an implementation.
- Section 7.3, the caption saying all four columns are minima. The engines occupy rows and the speedup column gives ratios.
- Section 7.4, the sentence attributing the slowdown in all three languages to the review fixes. The old times listed cover Python and two Rust configurations. Check the MATLAB evidence and whether the comparison isolates the fixes.
- Section 8.1, “the simplest counterexample.” Check whether minimality is established and under what measure.
- Section 9, the compliance assessment of independent verification. The referee distinguishes internal checks from a comparison with an external implementation.
