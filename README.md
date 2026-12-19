# The Taylor–Hendrickx–Glineur final-gradient conjecture for gradient descent on smooth convex functions

**Author:** Anonymous. **Date:** 19 December 2026. **Status:** research release; computer-assisted proof; AI-assisted; internally checked; not peer reviewed; not formalised in a proof assistant.

Version 0.1.0-candidate. DOI [10.5281/zenodo.25430945](https://doi.org/10.5281/zenodo.25430945) (all versions: [10.5281/zenodo.25430944](https://doi.org/10.5281/zenodo.25430944)). Repository https://github.com/ipitchford/gradient-descent-final-gradient-conjecture. Page https://evidencepress.org/releases/gradient-descent-final-gradient-conjecture/

## What this is about

Gradient descent with a constant step `h/L` on a convex `L`-smooth function is the reference method of first-order optimisation, and the size of the last gradient is its usual stopping test. In 2017 Taylor, Hendrickx and Glineur conjectured from numerical performance-estimation solutions exactly how small that last gradient is guaranteed to be after `N` steps (their Conjecture 3; this release treats the smooth convex case, `μ = 0`).

- **Proved (Theorem 1.1):** for every `N ≥ 1`, every `h ∈ (0, 2)`, every convex `L`-smooth `f` with a minimiser `x_*`, and every start `x_0`,
  `‖∇f(x_N)‖ ≤ L R max{ 1/(1+Nh), |1−h|^N }`, with `R = ‖x_0 − x_*‖`.
  The bound is attained for every `N` and `h` (a Huber-type function on the first branch, the quadratic `L‖x‖²/2` on the second).
- **Already known:** the bound at the single switch step `h̄_N` where the two branches meet, and the fact that `h̄_N` is the unique optimal constant step (Zhao; Chikhi, both 2026 preprints). The new content is every other step.
- **How:** even `N` follows by restarting halfway, from two known exact rates (Kim; Rotaru, Glineur and Patrinos). For odd `N` a rescaling lemma reduces every step below `h̄_N` to a narrow band `(h̄_N, h̄_{N+1}]`. On that band, Zhao's interval-mode certificate is deformed by one curvature parameter, fixed by a scalar tie equation, and all its weights are proved positive: in closed form with exact polynomial sign certificates for odd `N ≥ 73` (no branch-and-bound), and by rigorous ball arithmetic for odd `N ≤ 71`.
- **Practical consequence (Corollary 9.1):** the step `h = 2 − ln(2N+1)/N` guarantees `‖∇f(x_N)‖ ≤ LR/(2N+1−ln(2N+1))`, about half the guarantee of the textbook step `h = 1`, and within 0.1% of the optimal constant step for `N ≥ 100`. The horizon `N` must be fixed in advance.
- **Not covered:** the strongly convex form of the conjecture (`μ > 0`), other methods, schedules, and inexact or stochastic gradients.

## Files

| Path | Content |
|---|---|
| `manuscript.pdf`, `manuscript.tex` | The paper (start here). Claims table on page 3, notation table on page 4. |
| `figures/` | Figure 1 and the script that draws it (`make_figure.py`, not part of the proof). |
| `thg3-verify/` | The verification bundle: `verify.sh quick` and `verify.sh full`, every certificate, generator and control. Its own `README.md` maps each paper statement to its script. |
| `STATUS.md` | What is proved, how, and what is not. |
| `ASSURANCE.md` | What was checked, by what, and the trust base. |
| `REVIEW.md` | Internal review objections and responses (AI-assisted; not peer review). |
| `CLAIMS.json` | Machine-readable claims with status and evidence. |
| `AI_INDEX.md` | Machine-oriented index. |
| `PROVENANCE.md`, `SOURCES.md`, `ENVIRONMENT.txt`, `LICENSES.md` | How it was made, cited sources, environment, licence map. |
| `SHA256SUMS` | Digests of every shipped file. |

## Replay

The only requirement is [uv](https://docs.astral.sh/uv/), which fetches Python 3.11, sympy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0.

```bash
cd thg3-verify && ./verify.sh quick
```

```bash
cd thg3-verify && ./verify.sh full
```

- `quick` runs every step except the 36 small-`N` band certificates (odd `N ≤ 71`): the whole proof for `N ≥ 73`, the glue identities, the cross-checks and every negative control. It ends with `QUICK CHECKS PASSED …`, which says that it is not the whole proof. It took 8 minutes on one core of an Apple M2 (measured 19 December 2026).
- `full` runs the complete proof and ends with `ALL PROOF CHECKS PASSED (full)`. It takes about 30 minutes with `JOBS=6`.
- Every symbolic input is regenerated from source and compared by SHA-256 with the input used in the certified runs; none is shipped. Every proof-carrying script refuses to run under `python -O`. Research CI runs `quick` on Linux.

The figure is redrawn with `uv run --python 3.11 --with numpy==2.2.6 --with matplotlib==3.10.0 --with scipy==1.15.2 python -I figures/make_figure.py`.

## How to cite

Anonymous (2026). *The Taylor–Hendrickx–Glineur final-gradient conjecture for gradient descent on smooth convex functions*. Evidence Press, version 0.1.0-candidate. https://doi.org/10.5281/zenodo.25430945

## Licence

Text, figure and records: CC0-1.0 (`LICENSE`). Original code: MIT (`LICENSE-CODE`). See `LICENSES.md`.
