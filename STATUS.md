# Status

Version 0.1.0-candidate, 25 December 2026. Author: Anonymous.

- AI-assisted. Checked internally through AI-model passes (line-by-line reading and adversarial review); these
  are not independent human checks. Not peer reviewed. Not formalised in a proof assistant.
- Theorems 1-4 and 7: proved in the paper. Their algebraic identities are verified by exact computer algebra
  (`code/dict_check.py`, 232 checks; `code/plus_check.py`, 81 checks).
- Theorem 5 (nine cases at r*): computer-assisted; two separately written implementations sharing one
  ball-arithmetic library.
- Theorem 6 (at least one zero in each of two intervals), grid signs (231 of 541 points), Theorem 8 (two points at
  r_+): computer-assisted; one implementation each. Theorem 8 is conditional on condition (v) of Theorem 7.
- Corollary 10.4 (l > d for d = 2, 3): conditional on conditions (i)-(v) of Theorem 7, none of which is verified.
- Every statement about S_inf is for the reading of the source definitions fixed in the paper (Sections 6.3, 9 and
  10.2). The arXiv versions of the source papers were used; the published versions were not compared.
- Replay: the packaged quick mode (212 s) and full mode (1697 s), one thread each on the reference machine, passed
  with every output line equal to the reference outputs in `expected/` (25 December 2026). A replay shows that the
  shipped scripts reproduce the shipped outputs, not what each check tests.
