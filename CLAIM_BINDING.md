# Claim binding

Each claim of the claims table (paper, Table 1) with its status, the statement in the paper, and the evidence in
this package. Check labels in square brackets are printed in the output files; the comparator compares every
such line exactly. "Proved" means proved in the paper (AI-assisted, checked internally, not peer reviewed, not
formalised in a proof assistant). "Computer-assisted" means that a finite computation in ball arithmetic verifies
the hypotheses of a proved theorem. Every claim about S_inf is for the reading of the source definitions fixed
in the paper (Section 6.3; Section 10.2 for the absolute values at r_+). Implementations: C3 has two, sharing one
ball-arithmetic library; C4, C5 and the certificates of C8 and C10 have one each.

Version 0.1.0-candidate, doi:10.5281/zenodo.25627063 (all versions: doi:10.5281/zenodo.25627062); repository https://github.com/ipitchford/implosion-nondegeneracy-condition.

| Claim | Status | Statement | Evidence (script -> output in expected/full/) |
|---|---|---|---|
| C1 tail bound, second order, continuity for planar cubic fields at a saddle-node, under explicit hypotheses | proved | Theorems 1, 2, 3 (Sections 3-5) | proofs in the paper; positive control `code/controls/closed_form.json`, negative controls with K = 0 (`zeroK_*.json`) |
| C2 at r*, d > 1, 0 < l < d, nu_inf > -2: the source sequence converges iff K exists; then S_inf^(7.23) = Lambda K and S_inf^(I) = (Lambda/a_inf) K, both factors positive | proved; identities by exact computer algebra | Theorem 4 (Section 6) | `code/dict_check.py` -> `dict_check.out` (232 checks, 0 failed; A1-A22, B1-B21, C1-C11, D1-D5 with controls A7c, A19c, B21c, D1c) |
| C3 S_inf != 0 at nine pairs, with sign and enclosure | computer-assisted; two implementations, same arithmetic library | Theorem 5 (Section 8.1), Table 3 | `code/certify.py` -> `certify_N12000_d*_l*.out` and `certify_N1000_*`; second implementation `code/independent/cert.py` -> `independent_*`; `code/compare_enclosures.py` -> `crosscheck_*` (Table 6) |
| C4 at least one zero of S_inf(5, .) and of S_inf(7, .) in intervals of length <= 1e-12 | computer-assisted; existence only; one implementation | Theorem 6 (Section 8.2), Table 7 | `code/continuity.py --zero` -> `continuity_d5.out`, `continuity_d7.out`; exact identities `code/identities.py` -> `identities.out` |
| C5 sign of K at 231 of 541 grid points (sign of S_inf where nu_inf > -2) | computer-assisted at the grid points only; one implementation | Section 8.3, Table 8, Figure 1 | `code/scan_sign.py` -> `scan_d*.out` (full mode) |
| C6 the certified values differ from Appendix I of the source; two printed formulas differ from the definitions used | certified enclosures compared with printed values; other columns extrapolated, not certified | Section 9, Table 9 | as C3; other readings in `dict_check.out` part D (extrapolated, not certified) |
| C7 at r_+, d >= 2, every real l > 0 with l != d, continued reading: the source sequence converges iff K exists, with limits Lambda K and (Lambda/a_inf) K; for the literal reading with 0 < l < d the limit is related to K' of a modified field | proved; identities by exact computer algebra | Theorem 7 (a)-(f) (Section 10) | `code/plus_check.py` -> `plus_check.out` and `plus_check_plain.out` (81 checks, 0 failed, identical with and without `python -O`); part (f): PA14, PA15 (exact), PD11 (finite confirmation), PD12 (K' > 0) |
| C8 under (v): K > 0 at (2, 1/10) and (3, 1/10), r = r_+, with enclosures of both limits; under (i)-(iv) as well, these are S_inf^+ in the two normalisations | computer-assisted conditional on (v), one implementation; identification conditional on (i)-(iv) | Theorem 8 (Section 10.5), Tables 10-13 | `code/certify_plus.py` -> `certify_plus_N12000_d2_l1over10.out`, `certify_plus_N12000_d3_l1over10.out` (and N = 1000); numerical cross-check (not a proof) in `plus_check.out` [PC1, PD0, PD7, PD8] |
| C9 S_inf^+(d, l) != 0 for d = 2, 3 and every l > d outside a discrete set | conditional on (i)-(v) of Theorem 7, none verified here | Corollary 10.4 | C8 together with Lemma 1.4 (4) and Theorem 1.2 of the source, taken as stated |
| C10 under (v), the continued-reading values at the two points do not reproduce the values printed in Appendix I for the cases l > d | one-implementation enclosures conditional on (v), compared with printed values; eight other readings extrapolated, not certified | Section 10.7, Tables 14-15 | `plus_check.out` (reading lines and "none of the eight readings" verdicts), `certify_plus_N12000_*` |

## The five conditions of Theorem 7 (not verified in this package)

| Paper | Content |
|---|---|
| (i) | coefficientwise holomorphic continuation of the finite-k functions as described in the proof of Lemma 1.4 of the source (p. 155), evaluated in the continued reading at real l in (0, d) |
| (ii) | those finite-k functions use the coefficients of Section 6.3 (M12 = -E~03 x^2 as in (4.35); d~21 as on p. 35) |
| (iii) | locally uniform convergence S_k -> S_inf^+ (Lemma 1.4 (4) of the source), including a_inf < 0 on (0, d) |
| (iv) | the normalisation of S_inf^+ in the source ((7.23) or Appendix I) |
| (v) | Theorems 1 and 2 at q < 0 (their proofs were not re-derived for q < 0; Remark 10.3) |

Section 9 numbers the four combinations of printed formulas (i)-(iv); Section 10 names those combinations A, B,
C0 and C and uses (i)-(v) for the five conditions above.

## Negative controls (each must end with exit status 1; recorded in STATUS.txt)

- r*: N too small (N = 14, 20); U x 0.999; D_delta x 0.9; two fields with K = 0; d = 1; continuity interval too
  long; continuity with N too small; zero request without sign change; three controls of the second
  implementation.
- r_+: NCP1 N = 14; NCP2 U x 0.999; NCP3 D_delta x 0.9; NCP4 l = d; NCP5 and NCP5b enclosures of K at N = 12000
  displaced by 3 per cent (`code/controls/plus_displaced_K/`), must fail PD8, with and without `python -O`; NCP6
  `code/controls/plus_check_failing_variant.py`, the claim that all 18 entries of part (f) coincide, must fail
  PA14.
- Comparator self-test: P0, P1 must pass; N1-N8 must each be reported as a mismatch (N1 weakens a printed
  threshold by one unit in its last digit; N8 moves an end point of a certified r_+ enclosure by one unit in its
  last digit).
