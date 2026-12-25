#!/bin/bash
# run.sh quick|full -- runs the verification and compares the outputs with expected/<mode>/.
#   quick: nine cases at N = 1000, the two zero certificates, the second critical speed r_+ at N = 1000,
#          controls, the independent implementation at N = 1000, the machine checks of the two relation
#          theorems (at r* and at r_+; their part D reads the N = 12000 enclosures from expected/full).
#   full : everything in quick, plus the nine cases at N = 12000 (both implementations), the two r_+ cases at
#          N = 12000 and the grid scan; the relation checks then read the N = 12000 enclosures of this run.
#   run.sh MODE --compare-only : no computation; repeats the comparator controls and the comparison for the
#          outputs already present in out/MODE.
# Interpreter: set PY to a Python 3 with python-flint and sympy (see ENVIRONMENT.md), e.g.
#   PY=/path/to/venv/bin/python ./run.sh quick
# One process at a time, one thread.  Exit status 0 only if every step ended with its expected exit
# status and the comparison with the expected outputs reports no mismatch.
set -u
MODE="${1:-quick}"
if [ "$MODE" != "quick" ] && [ "$MODE" != "full" ]; then echo "usage: run.sh quick|full"; exit 2; fi
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="${PY:-python3}"
OUT="${OUT:-$HERE/out/$MODE}"
CODE="$HERE/code"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
mkdir -p "$OUT"
FAIL=0
ONLY="${2:-}"   # "--compare-only": keep the outputs of an earlier run in OUT and redo steps 8-9 only
T_START=$(date +%s)
CASES="2:1/10 3:1/10 5:1/2 5:4/9 6:1 7:4/3 8:2 9:2 5:3/5"

step() {  # step NAME EXPECTED_EXIT OUTFILE command...
  name="$1"; want="$2"; out="$3"; shift 3
  t0=$(date +%s)
  "$@" > "$OUT/$out" 2>&1
  got=$?
  t1=$(date +%s)
  if [ "$got" = "$want" ]; then verdict="as expected"; else verdict="UNEXPECTED"; FAIL=1; fi
  echo "$name | exit status $got | expected $want | $verdict" >> "$OUT/STATUS.txt"
  echo "$name | $((t1 - t0)) s" >> "$OUT/TIMING.txt"
  echo "[$MODE] $name: exit $got (expected $want), $((t1 - t0)) s"
}

if [ "$ONLY" = "--compare-only" ]; then
  grep -v '^comparator controls ' "$OUT/STATUS.txt" > "$OUT/STATUS.tmp" && mv "$OUT/STATUS.tmp" "$OUT/STATUS.txt"
  if grep -q UNEXPECTED "$OUT/STATUS.txt"; then FAIL=1; fi
else
: > "$OUT/STATUS.txt"
: > "$OUT/TIMING.txt"
# --- 1. symbolic identities for the equilibrium P2 (used by Theorem 3)
step identities 0 identities.out "$PY" -O "$CODE/identities.py"

# --- 2. the nine cases, Theorems 1 and 2, N = 1000
for c in $CASES; do
  d="${c%%:*}"; l="${c##*:}"; lt="${l//\//over}"
  step "certify N=1000 d=$d l=$l" 0 "certify_N1000_d${d}_l${lt}.out" "$PY" -O "$CODE/certify.py" --d "$d" --l "$l" --N 1000
done

# --- 3. the two zeros (Theorem 3 on the interval at N = 400, Theorems 1 and 2 at the end points at N = 4000)
step "zero d=5" 0 continuity_d5.out "$PY" -O "$CODE/continuity.py" --d 5 --a 567180005798948/1000000000000000 --b 567180005798951/1000000000000000 --N 400 --zero --N-ends 4000
step "zero d=7" 0 continuity_d7.out "$PY" -O "$CODE/continuity.py" --d 7 --a 2091020224093/1000000000000 --b 2091020224094/1000000000000 --N 400 --zero --N-ends 4000

# --- 3b. the second critical speed r_+ (Theorems 1 and 2 at r_+, N = 1000); the field with D20 -> -D20 (K' only)
for d in 2 3; do
  step "r_+ certify N=1000 d=$d l=1/10" 0 "certify_plus_N1000_d${d}_l1over10.out" "$PY" -O "$CODE/certify_plus.py" --d "$d" --l 1/10 --N 1000
done
for d in 2 3; do
  step "r_+ field with D20 -> -D20, N=1000 d=$d l=1/10" 0 "certify_plus_modified_N1000_d${d}_l1over10.out" "$PY" -O "$CODE/certify_plus.py" --d "$d" --l 1/10 --N 1000 --field modified
done

# --- 4. controls for certify.py, continuity.py and certify_plus.py (NC = must refuse, exit 1; PC = must certify, exit 0)
step "NC1a N too small (N=14)" 1 control_NC1a.out "$PY" -O "$CODE/certify.py" --d 3 --l 1/10 --N 14
step "NC1b N too small (N=20)" 1 control_NC1b.out "$PY" -O "$CODE/certify.py" --d 3 --l 1/10 --N 20
step "NC2 U scaled by 0.999" 1 control_NC2.out "$PY" -O "$CODE/certify.py" --d 3 --l 1/10 --N 1000 --tamper-U 0.999
step "NC3 Ddelta scaled by 0.9" 1 control_NC3.out "$PY" -O "$CODE/certify.py" --d 3 --l 1/10 --N 1000 --tamper-Dd 0.9
step "NC4 K=0, polynomial curve" 1 control_NC4.out "$PY" -O "$CODE/certify.py" --coeffs "$CODE/controls/zeroK_polynomial.json" --N 400
step "NC5 K=0, convergent curve" 1 control_NC5.out "$PY" -O "$CODE/certify.py" --coeffs "$CODE/controls/zeroK_convergent.json" --N 400
step "NC6 d=1 is not a saddle-node input" 1 control_NC6.out "$PY" -O "$CODE/certify.py" --d 1 --l 1/2 --N 400
step "PC1 closed-form K" 0 control_PC1.out "$PY" -O "$CODE/certify.py" --coeffs "$CODE/controls/closed_form.json" --N 400
step "PC2 (H2) from (H1)" 0 control_PC2.out "$PY" -O "$CODE/certify.py" --d 3 --l 1/10 --N 1000 --h2 derived
step "NC7 interval too wide" 1 control_NC7.out "$PY" -O "$CODE/continuity.py" --d 5 --a 1/2 --b 3/5 --N 400
step "NC8 interval, N too small" 1 control_NC8.out "$PY" -O "$CODE/continuity.py" --d 5 --a 56718/100000 --b 56719/100000 --N 18
step "NC9 interval without sign change" 1 control_NC9.out "$PY" -O "$CODE/continuity.py" --d 5 --a 59999/100000 --b 60001/100000 --N 400 --zero --N-ends 1000
step "NCP1 r_+, N too small (N=14)" 1 control_NCP1.out "$PY" -O "$CODE/certify_plus.py" --d 2 --l 1/10 --N 14
step "NCP2 r_+, U scaled by 0.999" 1 control_NCP2.out "$PY" -O "$CODE/certify_plus.py" --d 2 --l 1/10 --N 1000 --tamper-U 0.999
step "NCP3 r_+, Ddelta scaled by 0.9" 1 control_NCP3.out "$PY" -O "$CODE/certify_plus.py" --d 2 --l 1/10 --N 1000 --tamper-Dd 0.9
step "NCP4 r_+, l = d is refused" 1 control_NCP4.out "$PY" -O "$CODE/certify_plus.py" --d 2 --l 2 --N 400

# --- 5. independent implementation, N = 1000, and its controls
for c in $CASES; do
  d="${c%%:*}"; l="${c##*:}"; lt="${l//\//over}"
  step "independent N=1000 d=$d l=$l" 0 "independent_N1000_d${d}_l${lt}.out" "$PY" -O "$CODE/independent/cert.py" --d "$d" --l "$l" --N 1000
done
step "independent NC U too small" 1 independent_control_Usmall.out "$PY" -O "$CODE/independent/cert.py" --d 3 --l 1/10 --N 1000 --control Usmall
step "independent NC Ddelta too small" 1 independent_control_Dsmall.out "$PY" -O "$CODE/independent/cert.py" --d 3 --l 1/10 --N 1000 --control Dsmall
step "independent NC L too large" 1 independent_control_Lbig.out "$PY" -O "$CODE/independent/cert.py" --d 3 --l 1/10 --N 1000 --control Lbig
step "cross-check of the two implementations, N=1000" 0 crosscheck_N1000.out "$PY" -O "$CODE/compare_enclosures.py" "$OUT" 1000

if [ "$MODE" = "full" ]; then
  # --- 6. the nine cases at N = 12000, both implementations
  for c in $CASES; do
    d="${c%%:*}"; l="${c##*:}"; lt="${l//\//over}"
    step "certify N=12000 d=$d l=$l" 0 "certify_N12000_d${d}_l${lt}.out" "$PY" -O "$CODE/certify.py" --d "$d" --l "$l" --N 12000
  done
  for c in $CASES; do
    d="${c%%:*}"; l="${c##*:}"; lt="${l//\//over}"
    step "independent N=12000 d=$d l=$l" 0 "independent_N12000_d${d}_l${lt}.out" "$PY" -O "$CODE/independent/cert.py" --d "$d" --l "$l" --N 12000
  done
  step "cross-check of the two implementations, N=12000" 0 crosscheck_N12000.out "$PY" -O "$CODE/compare_enclosures.py" "$OUT" 12000
  # --- 6b. the second critical speed r_+, N = 12000
  for d in 2 3; do
    step "r_+ certify N=12000 d=$d l=1/10" 0 "certify_plus_N12000_d${d}_l1over10.out" "$PY" -O "$CODE/certify_plus.py" --d "$d" --l 1/10 --N 12000
  done
  # --- 7. grid scan of certified signs, N = 600, l = d k/n
  for g in 2:40 3:30 4:80 5:40 6:80 7:80 8:40 9:80 10:80; do
    d="${g%%:*}"; n="${g##*:}"
    step "grid scan d=$d n=$n" 0 "scan_d${d}.out" "$PY" -O "$CODE/scan_sign.py" "$CODE" "$d" "$n" 600
  done
  KDIR="${KDIR:-$OUT}"
else
  KDIR="${KDIR:-$HERE/expected/full}"
fi

# --- 8. machine check of the relation theorem (parts A-D; part D reads K enclosures at N = 12000 from KDIR)
step "relation theorem checks" 0 dict_check.out "$PY" -O "$CODE/dict_check.py" --k-dir "$KDIR"
# --- 8b. machine check of the relation theorem at r_+ (part D reads the r_+ enclosures at N = 12000 from KDIR),
#         with and without -O (no assert statements: the outputs must be the same), and a negative control:
#         an N = 12000 output whose two K enclosures are displaced by the factor 1.03 must be rejected (check PD8);
#         NCP6: a variant whose check PA14 claims that all 18 literal-reading entries coincide must fail
step "r_+ relation checks (python -O)" 0 plus_check.out "$PY" -O "$CODE/plus_check.py" --no-timing --k-dir "$KDIR"
step "r_+ relation checks (without -O)" 0 plus_check_plain.out "$PY" "$CODE/plus_check.py" --no-timing --k-dir "$KDIR"
step "NCP5 r_+ relation checks, displaced K claim (python -O)" 1 control_NCP5.out "$PY" -O "$CODE/plus_check.py" --no-timing --k-dir "$CODE/controls/plus_displaced_K"
step "NCP5b r_+ relation checks, displaced K claim (without -O)" 1 control_NCP5_plain.out "$PY" "$CODE/plus_check.py" --no-timing --k-dir "$CODE/controls/plus_displaced_K"
step "NCP6 r_+ relation checks, PA14 replaced by the claim that all 18 entries coincide" 1 control_NCP6.out "$PY" -O "$CODE/controls/plus_check_failing_variant.py" --no-timing --k-dir "$KDIR"
fi   # end of the computation steps (skipped with --compare-only)

# --- 9. comparator: its own controls, then the comparison with the expected outputs
#        (comparator_selftest.out and COMPARE.txt are reports of this stage and are not themselves compared)
"$PY" -O "$CODE/compare_outputs.py" --selftest "$HERE/expected/$MODE" > "$OUT/comparator_selftest.out" 2>&1
SELF=$?
echo "[$MODE] comparator controls: exit $SELF (expected 0)"
"$PY" -O "$CODE/compare_outputs.py" "$OUT" "$HERE/expected/$MODE" > "$OUT/COMPARE.txt" 2>&1
CMP=$?
tail -n 3 "$OUT/COMPARE.txt"
T_END=$(date +%s)
if [ "$ONLY" != "--compare-only" ]; then echo "total | $((T_END - T_START)) s" >> "$OUT/TIMING.txt"; fi
if [ "$FAIL" = "0" ] && [ "$SELF" = "0" ] && [ "$CMP" = "0" ]; then
  echo "RUN ($MODE): PASS -- every step ended as expected, the comparator controls passed and the outputs match expected/$MODE ($((T_END - T_START)) s)"
  exit 0
fi
echo "RUN ($MODE): FAIL -- steps unexpected: $FAIL, comparator controls exit status: $SELF, comparison exit status: $CMP (see STATUS.txt, comparator_selftest.out and COMPARE.txt in the output folder)"
exit 1
