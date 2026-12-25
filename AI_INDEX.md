# AI index

Short index for machine readers. Author: Anonymous. Licence: CC0-1.0 for everything except the licence texts,
programs included ([LICENSE](LICENSE)); embedded fonts keep their own licences
([licences/FONTS.txt](licences/FONTS.txt)). The work is AI-assisted, was checked
internally, is not peer reviewed and is not formalised in a proof assistant.

Version 0.1.0-candidate, doi:[10.5281/zenodo.25627063](https://doi.org/10.5281/zenodo.25627063) (all versions: doi:[10.5281/zenodo.25627062](https://doi.org/10.5281/zenodo.25627062)); repository https://github.com/ipitchford/implosion-nondegeneracy-condition.

## Subject

The non-vanishing condition S_inf(d, l) != 0 of Merle, Raphael, Rodnianski and Szeftel (arXiv:1912.10998,
Theorem 1.2, condition (1.16)) for smooth self-similar implosion profiles of the compressible Euler equations,
which the source states for parameters in an admissible set and which companion work uses for compressible
Navier-Stokes (arXiv:1912.11009) and for the defocusing nonlinear Schroedinger equation (arXiv:1912.11005).
Here d >= 2 and l > 0, with l = 2/(gamma - 1) for an adiabatic exponent gamma > 1. The arXiv versions were used.
Every statement is for the reading of the source definitions that the paper fixes (Sections 6.3, 9 and 10.2).

## Statements and status

- Proved: an explicit, finitely checkable tail bound for the factorial-growth constant K of the formal invariant
  curve of a planar cubic field at a saddle-node, a second-order enclosure, and continuity in a parameter, under
  explicit hypotheses (Theorems 1-3).
- Proved: at the speed r*, the source sequence converges if and only if K exists, and then S_inf = Lambda K with
  explicit Lambda > 0 (Theorem 4); at the speed r_+, in the continued reading, the analogous relation for d >= 2
  and every real l > 0 with l != d (Theorem 7), with a negative factor for l < d in the normalisation (7.23).
- Computer-assisted, two implementations sharing one ball-arithmetic library: S_inf != 0 at nine pairs (d, l)
  at r* (Theorem 5).
- Computer-assisted, one implementation: at least one zero of S_inf(5, .) and of S_inf(7, .) in intervals of
  length at most 1e-12 (Theorem 6; uniqueness not proved); the sign of K at 231 of 541 grid points (the sign of
  S_inf where nu_inf > -2).
- Computer-assisted, one implementation, conditional on (v) of Theorem 7: K > 0 at (2, 1/10) and (3, 1/10) at
  r_+ (Theorem 8).
- Conditional on (i)-(v) of Theorem 7, none verified here: S_inf^+(d, l) != 0 for d = 2, 3 and every l > d outside
  a discrete set (Corollary 10.4); for d = 3 this is 1 < gamma < 5/3.
- Not proved: uniqueness of the zeros; non-vanishing between grid points or on any interval; non-vanishing at any
  specific l > d; conditions (i)-(v); any other step of the source papers.
- The certified values at r*, and the values at r_+ obtained under (v), do not reproduce the values printed in
  Appendix I of arXiv:1912.10998.

Claim-by-claim evidence: [CLAIM_BINDING.md](CLAIM_BINDING.md).

## Where things are

- Overview and replay: [README.md](README.md); environment: [ENVIRONMENT.md](ENVIRONMENT.md).
- Paper: [paper/implosion-nondegeneracy-condition.pdf](paper/implosion-nondegeneracy-condition.pdf); source
  [paper/main.tex](paper/main.tex) and [paper/sections/](paper/sections/); the second critical speed is
  [paper/sections/sec-plus.tex](paper/sections/sec-plus.tex).
- Certificates: [code/certify.py](code/certify.py), [code/continuity.py](code/continuity.py),
  [code/scan_sign.py](code/scan_sign.py), [code/certify_plus.py](code/certify_plus.py); second implementation
  (nine pointwise cases at r* only) [code/independent/cert.py](code/independent/cert.py).
- Machine checks of the relations: [code/dict_check.py](code/dict_check.py) (r*),
  [code/plus_check.py](code/plus_check.py) (r_+).
- Negative controls: [code/controls/](code/controls/); comparator
  [code/compare_outputs.py](code/compare_outputs.py).
- Reference outputs and exit statuses: [expected/full/STATUS.txt](expected/full/STATUS.txt),
  [expected/quick/STATUS.txt](expected/quick/STATUS.txt).
- Replay: [run.sh](run.sh) (`PY=... ./run.sh quick` or `full`).
- Checksums: [SHA256SUMS](SHA256SUMS).
- Release replay of the full mode: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md); pinned packages:
  [requirements.txt](requirements.txt); research CI: [.github/workflows/verify.yml](.github/workflows/verify.yml).
- Records of the prior-work searches, limitations and extensions: [RESEARCH_GATES.json](RESEARCH_GATES.json).

## Trust boundary

Trusted: python-flint (Arb/FLINT ball arithmetic), SymPy, the Python interpreter, the scripts. The second
implementation covers the nine pointwise cases at r* only; the zero, grid and r_+ certificates have one
implementation each. The relation theorems rest on reading the definitions of the source, which the paper states
in full; conditions (i)-(iv) of Theorem 7 concern the source and (v) the tail theorems at q < 0; none is checked
here. The internal checks were AI-model passes, not independent human checks.
