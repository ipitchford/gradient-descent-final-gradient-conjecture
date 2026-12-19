# Release replay

The candidate package was replayed once, from a fresh extraction of a ZIP of the candidate tree, before the release was frozen.
The frozen release differs from the replayed bytes only in documentation: AI model and vendor names were removed from
`REVIEW.md`, `PROVENANCE.md` and `ASSURANCE.md`, and this receipt and `SHA256SUMS` were added. No code, data, manuscript or
figure changed.

- Replayed ZIP: SHA-256 `8b757f39c25b6b97ba1cc6561e3cb43a2a640106b8fe6424fc9dc5fe3d99f3d5`.
- Started 2026-12-19T22:02:07Z; ended 2026-12-19T22:36:29Z (UTC).
- Machine: Apple M2 8 cores, 16 GB; uv 0.10.4 (Homebrew 2026-02-17); Python 3.11.14 optimize 0 sympy 1.14.0 flint 0.9.0 mpmath 1.3.0 macOS-27.3-arm64-arm-64bit.
- BLAS and OpenMP threads: 1; `PYTHONOPTIMIZE` unset; `PYTHONDONTWRITEBYTECODE=1`.

## Results

1. `MANIFEST_sources.sha256` matched every bundle source before the run.
2. `JOBS=6 ./verify.sh full` exited 0 after 34 min 16 s and ended with `ALL PROOF CHECKS PASSED (full)`:
   39 steps passed (checks and regenerated inputs, each regenerated input equal to its certified hash where one is
   recorded), all 36 small-N band certificates were certified in that run, and the 5 negative controls failed as required.
3. Every one of the 39 proof-carrying scripts refused to run under `python -O` (exit status non-zero, `FAIL: refusing to run
   under python -O`), on a separate extraction.
4. `manuscript.tex` was rebuilt with two passes of pdfLaTeX on a separate extraction (pdfTeX 3.141592653-2.6-1.40.29 (TeX Live 2026)); the text of the
   rebuilt PDF equals the text of the shipped `manuscript.pdf`.
5. No shipped file was changed by the run.

## Other runs

- Research CI on GitHub (ubuntu-24.04) checks `SHA256SUMS` and runs `./verify.sh quick`; see the repository's Actions page.
- Linux (aarch64 container, Debian, Python 3.11 image, uv 0.10.4): `./verify.sh quick` passed (`QUICK CHECKS PASSED`), with every regenerated symbolic input equal to its certified hash.

This is a replay by the producer, not an independent reproduction.
