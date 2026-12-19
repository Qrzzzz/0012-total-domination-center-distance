# Total domination and mean center distance

**Latest preprint (v4, 19 December 2026)**

Qirui Zhu and Jiayuan Wang, *Total domination and mean center distance in four-cycle-free graphs*.

DOI [10.5281/zenodo.25424872](https://doi.org/10.5281/zenodo.25424872) | [PDF](https://zenodo.org/records/25424872/files/0012-preprint.pdf?download=1) | [LaTeX source](https://zenodo.org/records/25424872/files/0012-source.zip?download=1)

Version 4 gives exact bounds at every order admitting a counterexample to Written on the Wall II No. 269. It replaces the earlier computational extremal arguments with analytic proofs.

## Historical source mirror

This repository mirrors all 28 files from the public Hexagon v1 source package. The preprint resolves Written on the Wall II Conjectures 268 and 269. It proves the floor inequality, gives four-cycle-free planar counterexamples to the ceiling inequality, and establishes that the minimum counterexample order is 170 with exactly three isomorphism classes. Analytic reductions and exact finite certificates establish the sharp strict excess bound of 1/30 and the minimum-order classification. [Preprint and provenance](https://hexagonmath.org/2611.01277v1) · [PDF](https://hexagonmath.org/pdf/2611.01277v1) · [aiXiv index](https://aixiv.online/abs/2611.03393).

## Versions and independent checks

The [Zenodo preprint of 2 December 2026](https://doi.org/10.5281/zenodo.24724579) has a [concept DOI for all versions](https://doi.org/10.5281/zenodo.24724578). The [original mirror](https://github.com/Qrzzzz/0012-total-domination-center-distance/tree/f06e522086b88b9aa8e6f783d01b140fbf7f7c22) and its 28 checksummed files are preserved. The following tests are separate from the original release.

~~~sh
python -B checks/check.py
python -B checks/FINAL_GRAPH_CROSSCHECK.py anc/certificates/witnesses
~~~

The first command needs only the standard library. It checks the family formulas for 499,000 parameter choices, tests integer rounding and ties, and computes distances in 172 constructed graphs. The second uses NetworkX (tested with 3.7) to check distance counts, 36 family instances, planarity and the four graph6 witnesses. These finite tests do not establish a global extremum. The additional checks were prepared with OpenAI Codex.

| Order | Edges | Center size | Total domination number | Sum of center distances | Excess over three times the pair count |
|---:|---:|---:|---:|---:|---:|
| 170 | 271 | 166 | 4 | 41087 | 2 |
| 170 | 272 | 166 | 4 | 41089 | 4 |
| 170 | 273 | 166 | 4 | 41086 | 1 |
| 268 | 433 | 268 | 4 | 107340 | 6 |

The [UHD catalog comments](https://www.uhd.edu/academics/sciences/mathematics-statistics/wowii/files/comments.json) credit Jiayuan Wang and Qirui Zhu with the submitted counterexample to No. 269. The [Formal Conjectures declaration](https://github.com/google-deepmind/formal-conjectures/blob/836bc68103eb087a7f5c480da2d3be9f6392c6ff/FormalConjectures/WrittenOnTheWallII/GraphConjecture269.lean) describes their construction. Skyler Niedzielski independently formalized the 271-edge example in Lean, as recorded in [Palomar v1](https://palomar-registry.org/entry?id=PALOMAR-2026-12-18-000057&version=1) and linked in [PR #10782](https://github.com/google-deepmind/formal-conjectures/pull/10782). The formal refutation uses an upper bound of four on total domination. Its scope is this single example. The general results and minimum-order classification require separate arguments.

## Replay the original evidence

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

For the revised results, cite Qirui Zhu and Jiayuan Wang, *Total domination and mean center distance in four-cycle-free graphs*, v4, Zenodo, 19 December 2026. DOI [10.5281/zenodo.25424872](https://doi.org/10.5281/zenodo.25424872).

For the original mirror, cite Qirui Zhu and Jiayuan Wang, *Sharp Bounds on Total Domination and Mean Center Distance in Four-Cycle-Free Graphs*, Hexagon 2611.01277v1, 29 November 2026. The preprint documents the substantive roles of Google Gemini and OpenAI Codex. [Record](https://hexagonmath.org/2611.01277v1).

The 28 items listed in the checksum manifest are reproduced byte for byte under the original [CC BY 4.0 license](https://creativecommons.org/licenses/by/4.0/). The root README, checksum manifest, replay runner and Git settings were added for this mirror.
