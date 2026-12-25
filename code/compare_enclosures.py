#!/usr/bin/env python
"""compare_enclosures.py OUT_DIR N -- cross-check of the two implementations.

For each of the nine cases, reads the enclosures of K printed by certify.py (first implementation) and by
independent/cert.py (second implementation) at the same N, and checks that
  * the two Theorem 1 enclosures intersect, and the two Theorem 2 enclosures intersect
    (both are enclosures of the same number K, so an empty intersection would show a fault in one of them);
  * each implementation's Theorem 2 enclosure lies inside its own Theorem 1 enclosure or at least meets it;
  * all four enclosures exclude 0 and have the same sign.
Exact rational comparison of the printed decimals.  No assert statements; exit status 1 on any problem.
"""
import re
import sys
import os
from fractions import Fraction as F

CASES = [(2, "1/10"), (3, "1/10"), (5, "1/2"), (5, "4/9"), (6, "1"), (7, "4/3"), (8, "2"), (9, "2"), (5, "3/5")]
NUM = r"(-?[0-9.]+(?:e-?[0-9]+)?)"


def first_impl(path):
    t1 = t2 = None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"\s*K in \[" + NUM + ", " + NUM + r"\]\s*(\(second order)?", line)
        if m:
            iv = (F(m.group(1)), F(m.group(2)))
            if m.group(3):
                t2 = iv
            elif t1 is None:
                t1 = iv
    return t1, t2


def second_impl(path):
    t1 = t2 = None
    for line in open(path, encoding="utf-8"):
        m = re.match(r"\s*Theorem ([12]): K in \[" + NUM + ", " + NUM + r"\]", line)
        if m:
            iv = (F(m.group(2)), F(m.group(3)))
            if m.group(1) == "1":
                t1 = iv
            else:
                t2 = iv
    return t1, t2


def meets(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def sign(a):
    return 1 if a[0] > 0 else (-1 if a[1] < 0 else 0)


def main():
    out, n = sys.argv[1], int(sys.argv[2])
    bad = 0
    print("cross-check of certify.py and independent/cert.py at N = %d" % n)
    for d, l in CASES:
        lt = l.replace("/", "over")
        pa = os.path.join(out, "certify_N%d_d%d_l%s.out" % (n, d, lt))
        pb = os.path.join(out, "independent_N%d_d%d_l%s.out" % (n, d, lt))
        try:
            a1, a2 = first_impl(pa)
            b1, b2 = second_impl(pb)
        except OSError as exc:
            print("d=%d l=%-5s MISSING FILE: %s" % (d, l, exc))
            bad += 1
            continue
        if None in (a1, a2, b1, b2):
            print("d=%d l=%-5s an enclosure could not be read" % (d, l))
            bad += 1
            continue
        checks = {
            "Theorem 1 enclosures intersect": meets(a1, b1),
            "Theorem 2 enclosures intersect": meets(a2, b2),
            "Theorem 2 meets Theorem 1 (first)": meets(a1, a2),
            "Theorem 2 meets Theorem 1 (second)": meets(b1, b2),
            "zero excluded by all four": all(sign(x) != 0 for x in (a1, a2, b1, b2)),
            "same sign in all four": len({sign(x) for x in (a1, a2, b1, b2)}) == 1,
        }
        ok = all(checks.values())
        bad += (not ok)
        width = a2[1] - a2[0]
        print("d=%d l=%-5s %s  sign %+d  |difference of lower ends| %.2e, of upper ends %.2e (Theorem 2; width %.2e)"
              % (d, l, "OK      " if ok else "PROBLEM ", sign(a2), float(abs(a2[0] - b2[0])), float(abs(a2[1] - b2[1])), float(width)))
        for name, val in checks.items():
            if not val:
                print("      failed: " + name)
    print("PROBLEMS: %d" % bad)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
