# Total domination and mean center distance

Reproduction materials for *Sharp Bounds on Total Domination and Mean Center Distance in Four-Cycle-Free Graphs* by Qirui Zhu and Jiayuan Wang.

This repository mirrors all 28 files from the public Hexagon v1 source package. The preprint resolves Written on the Wall II Conjectures 268 and 269. It proves the floor inequality, gives four-cycle-free planar counterexamples to the ceiling inequality, and establishes that the minimum counterexample order is 170 with exactly three isomorphism classes. Analytic reductions and exact finite certificates establish the sharp strict excess bound of 1/30 and the minimum-order classification. [Preprint and provenance](https://hexagonmath.org/2611.01277v1) · [PDF](https://hexagonmath.org/pdf/2611.01277v1) · [aiXiv index](https://aixiv.online/abs/2611.03393).

## Replay the evidence

Run from the repository root with Python 3.12 or 3.13. The replay uses the Python standard library and works offline after cloning.

```sh
python -B reproduce.py
```

The runner checks the SHA-256 digest of every mirrored source file and replays the four published commands in a temporary copy. Expect successful verification of the four explicit witnesses, 9,180 principal-face tests on all compatible order cones, the minimum-order parameter search, and the original round-four certificates. The two exact minimum-order implementations return the same two parameter signatures. The graph reconstruction and proof of completeness are in the preprint.

- [Reproduction specification and proof dependencies](anc/reproduction.json)
- [Graph witness edge lists](anc/certificates/witnesses)
- [Independent verification scripts](anc/verification)
- [Original exact certificates](anc/source_round4/certificates)
- [Checksums for the original 28 files](SHA256SUMS.txt)

## Build the preprint

Use a TeX distribution with pdfLaTeX, BibTeX, AMS-LaTeX, TikZ, booktabs and hyperref.

```sh
latexmk -pdf -interaction=nonstopmode -halt-on-error -outdir=build submission.tex
```

## Citation and license

Cite Qirui Zhu and Jiayuan Wang, *Sharp Bounds on Total Domination and Mean Center Distance in Four-Cycle-Free Graphs*, Hexagon 2611.01277v1, 29 November 2026. The preprint documents the substantive roles of Google Gemini and OpenAI Codex. [Record](https://hexagonmath.org/2611.01277v1).

The 28 items listed in the checksum manifest are reproduced byte for byte under the original [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/). The root README, checksum manifest, replay runner and Git settings were added for this mirror.
