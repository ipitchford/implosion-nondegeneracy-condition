#!/usr/bin/env python
"""compare_outputs.py -- compare the files of a run with the expected outputs.

usage:  compare_outputs.py RUN_DIR EXPECTED_DIR
        compare_outputs.py --selftest EXPECTED_DIR

Rule.  Every file of EXPECTED_DIR must exist in RUN_DIR and must agree with it line by line, character
by character, after the designated measured values (wall-clock times; nothing else) have been masked.
Hence every label, verdict, run parameter (d, l, N, L, precision), exit status, threshold, bound,
enclosure end point and inequality statement is compared EXACTLY; no numerical tolerance is applied to
any of them.  The masked patterns are listed in MEASURED below.

--selftest runs the comparator's own controls on temporary copies of EXPECTED_DIR:
  P0  an unchanged copy                                   -> must report 0 mismatches
  P1  a copy in which only measured times were changed    -> must report 0 mismatches
  N1  a printed bound weakened by one unit in its last digit      -> must report exactly 1 mismatch
  N2  an inequality statement changed ("<=" to "<")               -> must report exactly 1 mismatch
  N3  an enclosure end point changed by one unit in its last digit -> must report exactly 1 mismatch
  N4  a run parameter changed (N = 1000 to N = 1001)              -> must report exactly 1 mismatch
  N5  a verdict label changed (VERIFIED to REFUSED)               -> must report exactly 1 mismatch
  N6  a recorded exit status changed                              -> must report exactly 1 mismatch
  N7  a file removed                                              -> must report a missing file
  N8  at the second critical speed, an end point of the certified enclosure of (Lambda/a) K displaced by one
      unit in its last digit                                      -> must report exactly 1 mismatch
No assert statements.  Exit status 0: no mismatch (or all controls behaved as required); 1 otherwise.
"""
import os
import re
import shutil
import sys
import tempfile
from decimal import Decimal

NOT_COMPARED = {"TIMING.txt", "COMPARE.txt", "comparator_selftest.out"}      # wall-clock record and the comparator's own two reports
MEASURED = [
    (re.compile(r"time: series [0-9.]+ s, total [0-9.]+ s"), "time: series <t> s, total <t> s"),   # certify.py
    (re.compile(r"^(\s*time )[0-9.]+(s prec [0-9]+)$"), r"\1<t>\2"),                                # independent/cert.py
    (re.compile(r"\(part ([A-D]): [0-9.]+ s\)"), r"(part \1: <t> s)"),                              # dict_check.py
    (re.compile(r"total time [0-9.]+ s"), "total time <t> s"),                                     # dict_check.py
    (re.compile(r"^(\s*time )[0-9.]+( s)$"), r"\1<t>\2"),                                         # dict_check.py, per case
    (re.compile(r"^seconds [0-9]+$"), "seconds <t>"),                                              # scan_sign.py
    (re.compile(r"series to ([0-9]+) in [0-9.]+s"), r"series to \1 in <t>s"),
]


def mask(line):
    for pat, rep in MEASURED:
        line = pat.sub(rep, line)
    return line


def read_lines(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        return [mask(x.rstrip("\n")) for x in fh]


def compare(run_dir, exp_dir, out=print, limit=20):
    """returns (number of mismatching lines, number of missing files, number of files compared)"""
    names = sorted(n for n in os.listdir(exp_dir) if n not in NOT_COMPARED and os.path.isfile(os.path.join(exp_dir, n)))
    mism = missing = 0
    for name in names:
        rp = os.path.join(run_dir, name)
        if not os.path.isfile(rp):
            out("MISSING in run: %s" % name)
            missing += 1
            continue
        a = read_lines(os.path.join(exp_dir, name))
        b = read_lines(rp)
        shown = 0
        for i in range(max(len(a), len(b))):
            ea = a[i] if i < len(a) else "<no line>"
            eb = b[i] if i < len(b) else "<no line>"
            if ea != eb:
                mism += 1
                if shown < limit:
                    out("MISMATCH %s line %d\n   expected: %s\n   run     : %s" % (name, i + 1, ea, eb))
                    shown += 1
    extra = sorted(n for n in os.listdir(run_dir) if n not in NOT_COMPARED and n not in names and os.path.isfile(os.path.join(run_dir, n)))
    for name in extra:
        out("note: file in run without an expected counterpart (not compared): %s" % name)
    return mism, missing, len(names)


def bump_last_digit(text):
    """the decimal string with one unit added in its last printed digit (mantissa only)."""
    m = re.fullmatch(r"(-?[0-9]*\.?[0-9]+)(e-?[0-9]+)?", text)
    if not m:
        return None
    mant = Decimal(m.group(1))
    ulp = Decimal(1).scaleb(mant.as_tuple().exponent)
    return str(mant + ulp) + (m.group(2) or "")


def edit_first(path, pattern, repl):
    """apply repl (a function of the match) to the first line matching pattern; returns True if done."""
    with open(path, encoding="utf-8") as fh:
        lines = fh.read().split("\n")
    rx = re.compile(pattern)
    for i, line in enumerate(lines):
        m = rx.search(line)
        if m:
            new = repl(m)
            if new is None or new == m.group(0):
                return False
            lines[i] = line[:m.start()] + new + line[m.end():]
            with open(path, "w", encoding="utf-8") as fh:
                fh.write("\n".join(lines))
            return True
    return False


def selftest(exp_dir):
    cands = sorted(n for n in os.listdir(exp_dir) if re.fullmatch(r"certify_N1000_d3_l1over10\.out", n))
    plus = "certify_plus_N1000_d2_l1over10.out"
    if not cands or not os.path.isfile(os.path.join(exp_dir, "STATUS.txt")) or not os.path.isfile(os.path.join(exp_dir, plus)):
        print("selftest: expected files certify_N1000_d3_l1over10.out, %s and STATUS.txt not found in %s" % (plus, exp_dir))
        return 1
    target = cands[0]
    num = r"(-?[0-9]*\.?[0-9]+(?:e-?[0-9]+)?)"
    controls = [
        ("P0 unchanged copy", None, None, None, 0, 0),
        ("P1 measured times changed", target, r"time: series [0-9.]+ s, total [0-9.]+ s", lambda m: "time: series 123.4 s, total 567.8 s", 0, 0),
        ("N1 printed bound weakened by one unit in its last digit", target,
         r"(proved: \|K - t_N\| <= Ddelta U/\(q\^2 \(N-1\+beta\)\) = )" + num, lambda m: (m.group(1) + bump_last_digit(m.group(2))) if bump_last_digit(m.group(2)) else None, 1, 0),
        ("N2 inequality statement changed", target, r"\(H3\) kappa Ddelta \+ C <= Ddelta", lambda m: "(H3) kappa Ddelta + C < Ddelta", 1, 0),
        ("N3 enclosure end point changed by one unit in its last digit", target,
         r"(K in \[" + num + ", )" + num + r"(\]\s+\(second order)", lambda m: (m.group(1) + bump_last_digit(m.group(3)) + m.group(4)) if bump_last_digit(m.group(3)) else None, 1, 0),
        ("N4 run parameter changed", target, r"N = 1000  L = ", lambda m: "N = 1001  L = ", 1, 0),
        ("N5 verdict label changed", target, r"(\(H4\).*?)VERIFIED", lambda m: m.group(1) + "REFUSED", 1, 0),
        ("N6 recorded exit status changed", "STATUS.txt", r"(certify N=1000 d=3 l=1/10 \| exit status )0", lambda m: m.group(1) + "1", 1, 0),
        ("N7 file removed", target, None, None, 0, 1),
        ("N8 r_+ enclosure of (Lambda/a) K displaced by one unit in its last digit", plus,
         r"(\(Lambda/a\) K in \[\+?" + num + r", \+?)" + num + r"(\]\s+\(normalisation of Appendix I; second order\))",
         lambda m: (m.group(1) + bump_last_digit(m.group(3)) + m.group(4)) if bump_last_digit(m.group(3)) else None, 1, 0),
    ]
    failed = 0
    for name, fname, pattern, repl, want_mism, want_missing in controls:
        with tempfile.TemporaryDirectory() as tmp:
            work = os.path.join(tmp, "copy")
            shutil.copytree(exp_dir, work)
            applied = True
            if fname and pattern:
                applied = edit_first(os.path.join(work, fname), pattern, repl)
            elif fname:
                os.remove(os.path.join(work, fname))
            log = []
            mism, missing, n = compare(work, exp_dir, out=log.append)
        ok = applied and mism == want_mism and missing == want_missing
        failed += (not ok)
        print("CONTROL %-62s edit applied: %-5s mismatching lines %d (required %d), missing files %d (required %d): %s"
              % (name, applied, mism, want_mism, missing, want_missing, "PASS" if ok else "FAIL"))
    print("comparator controls failed: %d of %d" % (failed, len(controls)))
    return 1 if failed else 0


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--selftest":
        sys.exit(selftest(sys.argv[2]))
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    run_dir, exp_dir = sys.argv[1], sys.argv[2]
    if not os.path.isdir(exp_dir) or not os.path.isdir(run_dir):
        print("directory not found")
        sys.exit(1)
    mism, missing, n = compare(run_dir, exp_dir)
    print("files compared: %d   mismatching lines: %d   missing files: %d" % (n, mism, missing))
    if n == 0:
        print("COMPARISON: FAIL (no expected files)")
        sys.exit(1)
    if mism or missing:
        print("COMPARISON: FAIL")
        sys.exit(1)
    print("COMPARISON: PASS (every compared line identical after masking measured times)")
    sys.exit(0)


if __name__ == "__main__":
    main()
