# Provenance

- **Scholarly creator:** Anonymous (the standing Evidence Press attribution).
- **Publisher and repository maintainer:** Evidence Press.
- **How it was produced:** the problem was selected, and the argument, the certificates, the verification code and the manuscript were developed, with AI assistance (AI models working in a local research environment) between 18 and 19 December 2026. Adversarial checks of the argument and the code were made by a second AI model in several rounds; each finding was checked against the code before acting on it, and the record of objections and responses is in `REVIEW.md`. A further AI-assisted review of the whole manuscript, in the style of a journal referee panel, was made before release.
- **Human review:** none. This is not peer reviewed and not formalised in a proof assistant.
- **Inputs used:** the published papers cited in the manuscript, read from their public arXiv versions. No data sets. No unpublished manuscripts.
- **History of the proof:** an earlier version of the positivity proof for odd N >= 73 used a branch-and-bound search over about 2.2 million boxes. Before release it was replaced by the exact closed forms and the polynomial sign certificates in Section 8 of the manuscript; the earlier search is not part of this release. During that work a symbolic closed form was found to contain two index errors, which had passed every internal consistency check; it was caught by comparison with the numerical certificate solver, corrected, and every result built on it was redone.
- **Computing environment:** an Apple-silicon Mac; Python 3.11 with pinned sympy 1.14.0, python-flint 0.9.0 and mpmath 1.3.0, fetched by uv. See `ENVIRONMENT.txt`. Research CI replays the quick mode on Linux.
