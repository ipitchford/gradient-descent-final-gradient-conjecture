# AI index

Purpose: proof of the exact worst-case final gradient of constant-step gradient descent on L-smooth convex functions, ‖∇f(x_N)‖ ≤ LR·max{1/(1+Nh), |1−h|^N} for every N ≥ 1 and h ∈ (0,2) (Taylor–Hendrickx–Glineur 2017, Conjecture 3, smooth convex case μ = 0, full worst-case curve).

- Main paper: [manuscript.pdf](manuscript.pdf) (source [manuscript.tex](manuscript.tex), figure [figures/fig_phi.pdf](figures/fig_phi.pdf) drawn by [figures/make_figure.py](figures/make_figure.py)).
- Human overview and replay commands: [README.md](README.md). Status by part: [STATUS.md](STATUS.md). Evidence and trust base: [ASSURANCE.md](ASSURANCE.md). Machine-readable claims: [CLAIMS.json](CLAIMS.json).
- Internal review objections and responses: [REVIEW.md](REVIEW.md).
- Verification entry point: [thg3-verify/verify.sh](thg3-verify/verify.sh) (`quick` or `full`); paper-to-script map in [thg3-verify/README.md](thg3-verify/README.md); source digests [thg3-verify/MANIFEST_sources.sha256](thg3-verify/MANIFEST_sources.sha256); certified digests of regenerated inputs [thg3-verify/EXPECTED_generated.sha256](thg3-verify/EXPECTED_generated.sha256).
- Glue identities (Sections 2–5): [thg3-verify/glue/glue_check.py](thg3-verify/glue/glue_check.py).
- Odd N ≤ 71 (Section 7): [thg3-verify/kzhao/kz_cert.py](thg3-verify/kzhao/kz_cert.py), solver [thg3-verify/kzhao/kz.py](thg3-verify/kzhao/kz.py), independent cross-check [thg3-verify/kzhao/kz_identity_check.py](thg3-verify/kzhao/kz_identity_check.py).
- Closed forms for every N (Section 8.2, Lemma 8.3): [thg3-verify/kzhao/allN/stepA.py](thg3-verify/kzhao/allN/stepA.py), [thg3-verify/kzhao/allN/kernel_check.py](thg3-verify/kzhao/allN/kernel_check.py), [thg3-verify/kzhao/allN/pclosed.py](thg3-verify/kzhao/allN/pclosed.py), [thg3-verify/kzhao/allN/induct.py](thg3-verify/kzhao/allN/induct.py).
- Positivity of the p_i (Section 8.3, Appendix A): [thg3-verify/kzhao/analytic/pn2cert.py](thg3-verify/kzhao/analytic/pn2cert.py), [thg3-verify/kzhao/tail/mellin_bounds.py](thg3-verify/kzhao/tail/mellin_bounds.py), [thg3-verify/kzhao/analytic/s1bern.py](thg3-verify/kzhao/analytic/s1bern.py), [thg3-verify/kzhao/tail/pN1.py](thg3-verify/kzhao/tail/pN1.py).
- Positivity of the w_i (Section 8.4): [thg3-verify/kzhao/analytic/wform.py](thg3-verify/kzhao/analytic/wform.py), [thg3-verify/kzhao/analytic/tlbound.py](thg3-verify/kzhao/analytic/tlbound.py), [thg3-verify/kzhao/analytic/wcert.py](thg3-verify/kzhao/analytic/wcert.py), [thg3-verify/kzhao/analytic/wassemble.py](thg3-verify/kzhao/analytic/wassemble.py).
- Bernstein routine and its independent Arb cross-check: [thg3-verify/kzhao/analytic/bern.py](thg3-verify/kzhao/analytic/bern.py), [thg3-verify/kzhao/analytic/xcheck_arb.py](thg3-verify/kzhao/analytic/xcheck_arb.py).

Key results: Theorem 1.1 (main bound, all N, all h; attained). Propositions 3.1–3.2 (even N; odd N with h ≥ h̄_{N+1}, by restart). Lemma 5.1 (rescaling; Huber constant invariant). Theorem 5.5 (band theorem) via Section 7 (N ≤ 71) and Section 8 (N ≥ 73). Corollary 9.1 (step 2 − ln(2N+1)/N gives LR/(2N+1−ln(2N+1))). Known before: bound and optimal step at h̄_N (Zhao; Chikhi). Not covered: μ > 0.

Status: computer-assisted proof; AI-assisted; internally checked; not peer reviewed; not formalised. Licences: text CC0-1.0, code MIT ([LICENSES.md](LICENSES.md)).

Release: version 0.1.0-candidate, DOI 10.5281/zenodo.25430945 (concept DOI 10.5281/zenodo.25430944), repository https://github.com/ipitchford/gradient-descent-final-gradient-conjecture. Release records: [PROVENANCE.md](PROVENANCE.md), [SOURCES.md](SOURCES.md), [ENVIRONMENT.txt](ENVIRONMENT.txt), [CITATION.cff](CITATION.cff).
