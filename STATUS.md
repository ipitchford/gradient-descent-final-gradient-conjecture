# Status

**Claim.** For every `N ≥ 1` and `h ∈ (0, 2)`, gradient descent with step `h/L` on any convex `L`-smooth function satisfies `‖∇f(x_N)‖ ≤ LR·max{1/(1+Nh), |1−h|^N}`, `R = ‖x_0 − x_*‖`, with equality attainable. This is Conjecture 3 of Taylor, Hendrickx and Glineur (Math. Program. 161 (2017), Section 4.1.3) in the smooth convex case `μ = 0`, over its full worst-case curve.

**Status: proved, computer-assisted.** Not peer reviewed by a human; not formalised in a proof assistant.

| Part | Status | Basis | Check |
|---|---|---|---|
| Even `N`, all `h` | proved | restart halfway, from Kim (2024) Thm 1.3 and Rotaru–Glineur–Patrinos (2024) Thm 2.2 (Prop. 3.1) | by hand |
| Odd `N`, `h ≥ h̄_{N+1}` | proved | uneven restart (Prop. 3.2) | by hand |
| Odd `N`, `h ≤ h̄_N`, given the band | proved | reduction (Prop. 4.1), rescaling (Lemma 5.1), continuity (Lemma 5.2) | by hand; identities regression-tested in `glue_check.py` |
| Band `(h̄_N, h̄_{N+1}]`, odd `N ≤ 71` | proved | Arb ball-arithmetic certificates on boxes in `(h, κ)` (Section 7) | computer, 36 runs |
| Band, odd `N ≥ 73` | proved | closed forms (Lemma 8.3, exact induction), exact Bernstein and coefficient-sign certificates, Mellin unimodality (Section 8, Appendix A) | computer + hand |
| Optimal constant step `h̄_N`, its value and uniqueness | known | Chikhi (2026) | — |
| Simple step `h_N = 2 − ln(2N+1)/N` (Cor. 9.1) | proved | Theorem 1.1 at `h_N` | by hand |

**What is new.** The bound at every step other than `h̄_N`. With Zhao's certificate as input, the rescaling lemma alone gives every `h ≤ h̄_N` (and Corollary 9.1); the genuinely new range is the band `(h̄_N, h̄_{N+1}]` for odd `N`. The final argument does not use Zhao's identity as an input: Lemma 5.2 recovers the inequality at `h̄_N` from the band. The even-`N` restart is elementary; it was not found stated in the sources checked.

**Not covered.** The strongly convex case `μ > 0`; the distance-to-optimum and objective criteria (the latter is Kim's theorem); other methods (proximal, projected, accelerated); non-constant schedules; inexact or stochastic gradients.

**Most worth independent scrutiny.** The hand reductions: Appendix A (unimodality), Lemma 8.12 and the two regions of Theorem 8.13, and the structural claims in the proof of Lemma 8.11.

**Version.** 0.1.0-candidate, 19 December 2026. Follow-ups are new versions; this one is not edited after publication.
