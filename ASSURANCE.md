# Assurance

This records what was checked, by what means, and what was not. It is not a statement of quality.

## Kinds of evidence

- **Hand proofs.** Sections 2–6 and 9, and the reductions in Section 8 and Appendix A, are written out in full in the manuscript.
- **Exact symbolic identities** (sympy 1.14.0, simplification to zero of rational functions with symbolic `t`, `T = q^t`, `s`, `S = q^s`): mode outputs, the kernel identity, the forcing recurrence, the closed form for the weights `p_i` (Lemma 8.3, proved by an exact induction over four consecutive rows in `induct.py`), the local and exact forms of the `w_i`, the Mellin densities.
- **Exact sign certificates** (rational arithmetic): Bernstein enclosures of explicit polynomials on compact boxes (`bern.py`, self-tested), coefficient-sign (Pólya) checks, exact real-root isolation (`tlbound.py`).
- **Rigorous ball arithmetic** (Arb through python-flint 0.9.0): a few constants (Lemma 8.1, Proposition 8.4, Theorem 8.6, Appendix A) and the 36 direct certificates for odd `N ≤ 71`. A successful preconditioned ball solve certifies every point matrix in the box nonsingular and encloses every point solution (Arb's inclusion principle; Johansson 2017).
- **Independent cross-checks** (not used in the proof): the five Bernstein certificates are re-proved by Arb ball arithmetic with bisection, without `bern.py` or sympy (`xcheck_arb.py`); the full coefficient vector of the certificate is rebuilt from the definition of the interpolation quantities, by code that shares nothing with the solver, and matched to `≤ 10^-97` for odd `N ≤ 21`; closed forms are matched against the solver to `10^-42`–`10^-46`.

## Negative controls (each must fail)

- the `S_1` cancellation with the `β_1` term scaled by 1.05 (negative on both boxes), also disproved by the Arb cross-check at an explicit point;
- the false block bound `e_1 ≤ e_1^0` (Lemma 8.11);
- Region (I) of Theorem 8.13 with `λ ≥ 3.5` in place of `λ ≥ 4.557`;
- every proof script under `python -O`;
- inside `pn2cert.py`: the tie bound with `2.9λ/N²`, and `H ≥ 1.02(λ−1)N`; inside `induct.py`: a rescaled closed form and a perturbed base case; inside `tlbound.py`: `T_ℓ ≥ 5 − 8.6ε`.

## Runner guarantees

`verify.sh` checks every source file against `MANIFEST_sources.sha256` before running; regenerates every symbolic input and compares it by SHA-256 with the input of the certified runs; requires exit status 0, no traceback and an explicit verdict line for every check; records the exit status of every parallel job; and deletes stale results before a run. `quick` says in its final line that it is not the whole proof.

## Trust base

Correctness of Arb's ball arithmetic, of sympy's exact rational simplification, and of the short Bernstein routine `bern.py` (self-tested, and bypassed by the Arb cross-check). The hand reductions listed in `STATUS.md`.

## Review

AI-assisted throughout. Adversarial review of each part by a second AI model in several rounds, and a referee-style AI-assisted review of the whole manuscript before release; objections and responses are in `REVIEW.md`. No human has refereed the proof. This is not peer review.

## Not established

Human refereeing; formal verification in a proof assistant; the strongly convex case.
