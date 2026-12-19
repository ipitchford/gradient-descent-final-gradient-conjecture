# Internal review record

All review of this release was AI-assisted. A second AI model reviewed each part of the argument and the verification code adversarially, in several rounds while the proof was being built. Before release, the whole manuscript was reviewed in the style of a journal referee panel: an editor, a reviewer for methodology and rigorous numerics, one for the performance-estimation literature, one for readers outside the field, and an adversarial reader. Every finding was checked against the manuscript and the code before acting on it. **This is not external peer review, and no human has refereed the proof.** The objections and responses are recorded below; nothing here is an assessment of quality.

## Pre-release review of the manuscript

The panel re-derived by hand Lemma 2.1, Propositions 3.1 and 3.2, Lemma 5.1 (both identities), Lemma 5.2, Corollary 5.3, the tie expansion, the annihilators, the band-region lemma, the coupling `δ ≤ 12μ²`, the sign logic of the tie bound and of the `p_{N−2}` theorem, the elementary bounds and both regions of the `w`-positivity theorem. It checked numerically the reduction identity for `N ≤ 12`, Table 3 to 40 digits, and the band-region constants. It did not rerun the certificates.

| Objection | Response in this release |
|---|---|
| In the tie lemma, the inequality given for `c_r > 0` pointed the wrong way (the conclusion was true). | Replaced by a correct argument: `r^{−2N} ≥ r^{−(N+1)} ≥ 1+(N+1)h > 1+Nh` on the band (Lemma 6.1). |
| The closed form for the weights `p_i` was established for every `N` only by symbolic elimination plus numerical agreement at a few `N`; the base indices and the boundary row were not covered exactly, nor the nonvanishing of the divisors. | New Lemma 8.3, proved by an exact induction (`induct.py`): the determinant of four consecutive rows is asserted to be a cofactor combination of the rows (no invertibility assumed), factorised exactly, the closed form's increments and both base cases are asserted for symbolic `t`, the boundary row is the empty moment, and every divisor is identified as a named factor that is nonzero on the band. Two perturbed versions are asserted to fail. |
| The unimodality theorem used undefined symbols and rested on reductions that existed only as code comments. | New Appendix A writes out the Mellin integral, the density on each interval, the two-point identity and both window comparisons with every factor bounded; the monotonicity facts are now executable assertions in `mellin_bounds.py`. |
| The optimal step and its value were presented as consequences of Theorem 1.1, though Chikhi had proved them; the paper and Chikhi both appeared to claim "Conjecture 3". | Section 9 credits Chikhi for the optimal step, its value and uniqueness. The introduction quotes Conjecture 3 as stated by Taylor, Hendrickx and Glineur, cites its section, quotes Chikhi's own description ("without resolving its full worst-case curve"), and says that here "Conjecture 3" means the full curve. Attainment is credited to THG17 (numerical) and Chikhi's Lemma 1. |
| Notation collisions made some proofs ambiguous (several meanings each for `D_0`, `μ`, `A_0`, `η`, `φ`, `Φ`, `R`, `L`, `λ`, `F`, `c`). | Global renaming and a notation table (Table 2). |
| `s`-composability was used without its source. | Grimmer, Shu and Wang (arXiv:2410.16249) cited; the even-`N` restart is now described as not found stated, rather than claimed as new. |
| The reduction identity was shown only in outline and checked exactly only for `N ≤ 6`. | The full expansion is written out (Proposition 4.1); it holds for every `η`. |
| No plain-language opening, claims table, notation table, figure or plain summary. | All added ("In brief", Table 1, Table 2, Figure 1, closing plain-English summary). |
| Smaller points: `B > 0` proof and margin wording; tie and `p_{N−2}` denominators and box conventions; concavity in Region (V); an unproved bound on `T_ℓ`; derivation of the mode anchors; definitions in the edge proposition; the Arb guarantee behind one ball solve covering a box; scope of the independent identity check; the scope of what is new; an unchecked strong-convexity remark; abstract length; citation details; nonsingularity of the square system. | All addressed. `T_ℓ ∈ [5 − 8.8ε, 5]` now has a proof by exact root isolation (`tlbound.py`). The strong-convexity remark was removed ("not addressed here"). Drori–Teboulle and Johansson's Arb paper are cited. |

## Adversarial review rounds during the proof

| Objection | Response |
|---|---|
| A block lower bound might need `(1+ε)^{−5}`, not `(1+ε)^{−3}`. | False alarm: the exponents are at most 2, as printed; this is now asserted, and a stale docstring was corrected. |
| The block certificate could subdivide silently, contrary to "no branch-and-bound". | Subdivision removed; a single Pólya box is enforced. |
| The tie might be `ε* = 0` at the band's left end. | That end is excluded by the half-open band; stated in the paper. |
| A certificate divided by a monomial without justification; the Taylor remainder needs nonnegative exponents; a margin claim was not certified; one assertion could never fail (`or True`); a denominator's positivity was not asserted. | Each fixed and asserted; the margin `H ≥ ½(λ−1)N` is now certified. |
| The tie function tends to `−c_r`, not `−∞`, as `ε → ∞`. | Corrected, with `c_r > 0` shown. |
| Wording overclaimed machine checking, "recovered Zhao's identity", and the scope of two cross-checks. | Reworded: the inequality, not the identity, is recovered; cross-checks are labelled as such. |
| The runner could pass stale results or miss a failure. | Source manifest, hash-pinned regenerated inputs, explicit verdicts, recorded exit statuses of parallel jobs, deletion of stale results, and refusal to run under `python -O`. |

## Errors found by internal checks

- A symbolic closed form for the `w_i` contained two index errors that passed every internal consistency check. They were caught by comparison with the numerical certificate solver; every result built on that form was withdrawn and redone (`PROVENANCE.md`).
- Two "negative controls" in an earlier block certificate turned out to pass on the corrected blocks, so they were not controls; they were replaced by a genuinely false bound, and the certificate was made to exit nonzero on failure.
- An earlier version of the proof for odd `N ≥ 73` used a branch-and-bound search over about 2.2 million boxes. It was reviewed and passed, and was then replaced before release by the closed forms and polynomial certificates of Section 8. The search is not part of this release.
