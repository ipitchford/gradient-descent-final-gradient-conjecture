# Verification bundle: the THG final-gradient conjecture for gradient descent (μ = 0)

This bundle reruns every computational step of the proof in the accompanying paper, *The Taylor–Hendrickx–Glineur final-gradient conjecture for gradient descent on smooth convex functions*. It starts from source.

## Running it

The only requirement is [uv](https://docs.astral.sh/uv/). It fetches the pinned toolchain: Python 3.11, sympy 1.14.0, python-flint 0.9.0 (Arb ball arithmetic) and mpmath 1.3.0.

```bash
./verify.sh quick
```

```bash
./verify.sh full
```

- `quick` runs everything except the 36 small-N band certificates, on one core.
- `full` runs the complete proof. It takes about 30 minutes with `JOBS=6`; `kz_cert` for N = 71 alone takes about 12 minutes.

No step for N ≥ 73 uses branch-and-bound. The certificates there are exact: symbolic identities, exact Bernstein enclosures of explicit polynomials, and coefficient-sign (Pólya) checks, all in rational arithmetic. Arb ball arithmetic is used only for a few constants (Lemma 8.1, Proposition 8.4, Theorem 8.6 and Appendix A) and for the direct certificates of odd N ≤ 71.

A full run ends with `ALL PROOF CHECKS PASSED (full)` and exit status 0. A quick run ends with `QUICK CHECKS PASSED …`, which says explicitly that it is not the whole proof. Logs are written to `logs/`.

## What counts as passing

- **Source manifest.** Before anything runs, every source file is checked against `MANIFEST_sources.sha256`.
- **CHECK steps.** A check passes only if it exits with status 0, prints no traceback, and its log contains the stated verdict line. Every check script asserts its claims and exits nonzero on failure.
- **GEN steps.** A generator writes a symbolic input (a pickle). It passes if it exits with status 0 and the output's SHA-256 equals the hash recorded with the certified runs (`EXPECTED_generated.sha256`). Generated files are never shipped. Intermediates with no recorded hash (`sigma.pkl`, `wloc.pkl`, `s1_J14_ctrl.pkl`) are reported as such. Each one is validated downstream by asserted exact identities, and also against an independent numerical solver.
- **CONTROL steps.** A control deliberately falsifies a claim, and it must fail (nonzero exit, final line `FAIL…`, no traceback). The controls are:
  - the S₁ cancellation (β₁ term scaled by 1.05): the polynomial becomes negative on both boxes;
  - the false block bound e₁ ≤ e₁⁰ in Lemma 8.11;
  - Region (I) of Theorem 8.13 with λ ≥ 3.5 in place of λ ≥ 4.557;
  - the Arb cross-check on the falsified S₁ polynomial (D4);
  - `wassemble.py` under `python -O` (D5): every proof script refuses to run with assertions stripped.
  Internal controls are also required to fail: in `pn2cert.py`, the tie bound with 2.9λ/N² in place of 4λ/N², and H ≥ 1.02(λ−1)N; in `induct.py`, the closed form scaled by 1 + 1/(t+7) in the increment step and a perturbed β₁ term in the base case; in `tlbound.py`, the bound T_ℓ ≥ 5 − 8.6ε.
- **Parallel jobs.** In full mode every parallel job records its own exit status. Old small-N results are deleted before the run, so only fresh results count.

## Map from paper to code

| Paper | What is checked | Script(s) |
|---|---|---|
| Lemma 2.1, Prop. 4.1, Lemma 5.1 | κ-relaxation identity (exact); reduction and rescaling identities (exact for N ≤ 6, as a regression test of the general algebra written out in the paper) | `glue/glue_check.py` |
| Lemma 6.2 and the mode outputs (Section 6) | closed-form mode outputs equal the direct pair sums | `kzhao/allN/stepA.py` |
| Eq. (8) (kernel identity), γ_i | kernel identity, exact as rational functions in (q, h, s, t, S, T) | `kzhao/allN/kernel_check.py` |
| Eq. (9), forcing Z̃_j | recurrence and closed form, exact | `kzhao/allN/stepA3.py` |
| Lemma 8.3, Eq. (12) (closed form for every N) | τ_m, β_m; S-increment identity for symbolic t; exact induction over four consecutive rows (determinant as a cofactor combination, factorisation, increments, base cases, denominators), with negative controls | `allN/tau.py`, `pclosed.py`, `induct.py` (A15), `tail/sincr4.py general` |
| Lemma 8.1 (band region) | constants in ball arithmetic | `tail/region_proof.py` |
| Lemma 8.2 (tie bound), Thm 8.5 (p_{N−2}) | Δ_ub(4λ/N²) < 0, H = P_lb − Δ_ub > 0 and H > ½(λ−1)N: one exact Bernstein enclosure each; numerical cross-check of the polynomials against the closed forms | `tail/sym.py`, `kconst.py`, `analytic/pn2poly.py`, `pn2cert.py`, `bern.py` |
| Prop. 8.4, Thm 8.6, Appendix A (B > 0, unimodality) | Mellin densities exact; window constants in ball arithmetic; conditions A and B asserted | `tail/incr.py`, `dens.py`, `mellin_sym.py`, `mellin_bounds.py` |
| Prop. 8.7 (edges) | S₁: series with remainder, exact Bernstein on two boxes, with control; p_{N−1} | `tail/s1sym.py`, `analytic/s1bern.py`, `tail/pN1.py` |
| Prop. 8.8 (local w formula) | coefficient identities asserted; solver match | `kzhao/allN/wloc.py` |
| Prop. 8.9 (ends) | w₀; W_{N−2} closed form | `tail/w0.py`, `tail/wlast.py` |
| Prop. 8.10 (exact form of W) | every identity asserted symbolically; T_ℓ ∈ [5 − 8.8ε, 5] by exact root isolation, with control (A16) | `analytic/wform.py`, `analytic/tlbound.py` |
| Lemma 8.11 (blocks) | exact coefficient-sign (Pólya) certificates, with control | `analytic/wcert.py` |
| Thm 8.13 (w-positivity) | Regions (V) and (I) in exact rational arithmetic, with control | `analytic/wassemble.py` |
| Section 7 (odd N ≤ 71) | band and endpoint certificates; independent numerical identity cross-check | `kzhao/kz_cert.py`, `kzhao/kz_identity_check.py` |
| (cross-check only) | Zhao's identity at the switch step; rescaled certificate | `huber/zhao_check.py`, `huber/scaling_check.py` |
| (cross-check only) Lemma 8.2, Thm 8.5, Prop. 8.7 | the five Bernstein certificates re-proved by Arb ball arithmetic with bisection, without `bern.py` (D3); its control is disproved at an explicit point (D4) | `analytic/xcheck_arb.py` |

## Known limits

- The analytic reductions behind the unimodality theorem are written out in Appendix A of the paper; `mellin_bounds.py` certifies their constants and asserts the final inequalities (conditions A and B).
- The elementary bounds of Lemma 8.12, the reductions inside Theorem 8.13 and the reductions of Appendix A are proved by hand in the paper; `wassemble.py` checks only the final numerical inequalities.
- The glue identities of Sections 2–5 are proved by hand in the paper. `glue_check.py` confirms them exactly only for N ≤ 6.
- The trust base is Arb's ball arithmetic, sympy's exact simplification, and the short exact Bernstein routine `kzhao/analytic/bern.py`. The Bernstein certificates are also re-proved without `bern.py` (step D3).

Licence: code MIT (`LICENSE-CODE` at the repository root); text CC0-1.0 (`LICENSE`).
