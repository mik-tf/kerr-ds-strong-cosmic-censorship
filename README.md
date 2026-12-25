# Linear scalar strong cosmic censorship for Kerr-de Sitter black holes with Lambda M^2 = 0.06 on an explicit spin interval

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher.

Version 1.0.1, 2026-12-25.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25620982.svg)](https://doi.org/10.5281/zenodo.25620982)

## Main results

The setting is the scalar wave equation on Kerr-de Sitter black holes with cosmological constant times mass squared equal to 0.06.

- **A certified branch of slowly decaying modes.** For every spin a/M in the closed interval from 0.2571 to 1.02235 there is a quasinormal mode with azimuthal number 2 whose decay rate, divided by the surface gravity of the Cauchy horizon, lies between 0.0046 and 0.4945. The mode depends continuously on the spin, and the coefficient of its singular part at the Cauchy horizon is nonzero, with absolute value above 9.92e-8.
- **Generic smooth data.** For every spin in that interval, all smooth initial data on an explicit spacelike surface, except a set of first Baire category, give a solution that is not in H^1 near any point of the part of the right Cauchy horizon that the surface controls. This holds for complex and for real data.

The first result is proved with interval arithmetic on 24 segments made of 252 patches. The second is proved by hand from the first.

Limits. The spin interval ends about 0.00003 below the extremal spin, and the theorem does not cover the extremal limit. Spins below 0.2571 and other values of the cosmological constant are not treated. The waves are linear and do not act on the metric. The physical conclusion for Kerr-de Sitter was reached before by Dias, Eperon, Reall and Santos (2018) with high-frequency and numerical methods. No independent mathematician has checked the proof.

## Contents

- `paper.md` and `kerr-ds-strong-cosmic-censorship.pdf`: the paper.
- `intro/`: an introduction almost without equations.
- `figures/`: the figures of the paper.
- `code/`: the interval program, the list of segments, the join check, the check of the identities and the scripts that draw the figures.
- `results/`: the archived output for all patches, the runs that are meant to fail, and `SHA256SUMS`.
- `PROVENANCE.md`: dates, authorship and use of AI.

## Verification

```bash
cd code
bash replay_segment.sh 1 out1           # one segment, a few minutes
bash replay02.sh out 4                  # all 24 segments at two optimisation levels
python3 link_check.py ../results/segments
python3 check03.py                      # needs mpmath and sympy
cd ../results && sha256sum -c SHA256SUMS
```

The output of the first command can be compared with `results/segments/01.txt`. The full run takes about 40 CPU minutes at `-O2` and longer at `-O0`. The interval program needs a C compiler on x86-64; gcc 13.3.0 was used.

## Licenses

The paper, introduction and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
