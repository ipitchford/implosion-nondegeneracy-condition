#!/usr/bin/env python
"""continuity.py -- Theorem 3 of the accompanying paper: continuity of K(d, .) on a closed interval
[a, b] of l, and (with --zero) a zero of K(d, .) and of S_infinity(d, .) inside (a, b).

Steps
  0. scripts/identities.py: the identities (I1)-(I4) hold for all (d, l) (exact symbolic check).
  1. [a, b] is cut into --pieces closed pieces.  On each piece the coefficients are enclosed by balls
     (certify.build_coeffs_ball) and certify.certify is run on these balls with (H2) replaced by
     the lemma '(H2) from (H1)' (h2 = "derived").  If every ball inequality is verified, then (H0), (H1), (H3), (H4)
     and D0 <= Ddelta hold with ONE pair (U, Ddelta) for every l in the piece; by Theorem 3, t_n -> K
     uniformly on the piece and K is continuous there.  It is also checked that the factor
     -(mu+^2/(D20 E20)) q^3 is finite and non-zero on the piece.
  2. With --zero: certify.certify is run with exact coefficients at l = a and at l = b (Theorem 1,
     (H2) direct).  If both enclosures exclude zero and the signs differ, K(d, .) has a zero in (a, b)
     (intermediate value theorem), and so has S_infinity(d, .) by the relation theorem of the paper
     (S_infinity = (Lambda/a) K with Lambda/a > 0).

Exit status 0 only if step 0 and every piece of step 1 succeed and, with --zero, the signs at a and b
are certified and opposite.  No assert statements are used.
"""
import sys
import os
import argparse
from fractions import Fraction

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flint import arb, fmpq, ctx          # noqa: E402
import certify as C                        # noqa: E402
import identities                          # noqa: E402


def ball_of(a, b):
    """an arb ball containing the closed interval [a, b] (a <= b Fractions)."""
    mid = (a + b) / 2
    rad = (b - a) / 2
    m = arb(fmpq(mid.numerator, mid.denominator))
    r = arb(fmpq(rad.numerator, rad.denominator)).upper()
    return m + r * arb(0, 1)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--a", type=str, required=True, help="left end of the l-interval (rational)")
    ap.add_argument("--b", type=str, required=True, help="right end (rational)")
    ap.add_argument("--N", type=int, default=400)
    ap.add_argument("--L", type=int, default=None)
    ap.add_argument("--prec", type=int, default=1024)
    ap.add_argument("--pieces", type=int, default=1)
    ap.add_argument("--zero", action="store_true", help="also certify opposite signs of K at a and b")
    ap.add_argument("--N-ends", type=int, default=None, help="N for the two end points (default: --N)")
    a = ap.parse_args(argv)
    ctx.prec = a.prec
    lo, hi = Fraction(a.a), Fraction(a.b)
    print("=== continuity of K(%d, l) for l in [%s, %s]   (N = %d, pieces = %d, prec = %d)"
          % (a.d, lo, hi, a.N, a.pieces, a.prec))
    try:
        if not (lo < hi and a.pieces >= 1):
            raise C.Refuse("need a < b and pieces >= 1")
        print("step 0: identities (I1)-(I4)")
        if not identities.verify():
            raise C.Refuse("symbolic identities not verified")
        for k in range(a.pieces):
            pa = lo + (hi - lo) * k / a.pieces
            pb = lo + (hi - lo) * (k + 1) / a.pieces
            lb = ball_of(pa, pb)
            if not (lb.contains(arb(fmpq(pa.numerator, pa.denominator)))
                    and lb.contains(arb(fmpq(pb.numerator, pb.denominator)))):
                raise C.Refuse("parameter ball does not contain the piece")
            print("step 1, piece %d/%d: l in [%s, %s]" % (k + 1, a.pieces, pa, pb))
            D, E, lam, mu, info = C.build_coeffs_ball(a.d, lb)
            print("  coefficient balls: largest radius %.3e;  lam = %s  mu+ = %s" % (info["max_rad"], lam.str(12), mu.str(12)))
            fac = -(mu * mu / (D[(2, 0)] * E[(2, 0)])) * (D[(2, 0)] / lam) ** 3
            if not (fac.is_finite() and abs(fac) > 0):
                raise C.Refuse("factor -(mu+^2/(D20 E20)) q^3 not verified finite and non-zero on the piece")
            res = C.certify(D, E, lam, a.N, L=a.L, prec=a.prec, mu=mu, order2=False, h2="derived", require_sign=False)
            print("  uniform bound on the piece: |K - t_n| <= %s / (n - 1 + beta)  for all n >= %d;  factor in %s"
                  % ((res["rho"] * res["U"]).upper().str(6, radius=False), a.N, fac.str(10)))
        print("CONTINUITY CERTIFIED: K(%d, .) is continuous on [%s, %s]" % (a.d, lo, hi))
        if a.zero:
            signs = []
            for name, x in (("a", lo), ("b", hi)):
                print("step 2: l = %s = %s (exact coefficients)" % (name, x))
                Dq, Eq, lamq, muq, _ = C.build_coeffs(a.d, x)
                D = {k: v.to_arb() for k, v in Dq.items()}
                E = {k: v.to_arb() for k, v in Eq.items()}
                res = C.certify(D, E, lamq.to_arb(), a.N_ends or a.N, prec=a.prec, mu=muq.to_arb())
                sK = res["sign"]
                sS = 1 if res["S"] > 0 else (-1 if res["S"] < 0 else 0)
                signs.append((sK, sS))
            if not (signs[0][0] * signs[1][0] == -1 and signs[0][1] * signs[1][1] == -1):
                raise C.Refuse("signs at the two ends are not certified opposite")
            print("ZERO CERTIFIED: K(%d, .) and S_infinity(%d, .) each have a zero in (%s, %s)   "
                  "[sign(S_infinity) = %+d at a, %+d at b]" % (a.d, a.d, lo, hi, signs[0][1], signs[1][1]))
        print("RESULT: CERTIFIED")
        return 0
    except C.Refuse as ex:
        print("RESULT: REFUSED -- %s" % ex)
        return 1


if __name__ == "__main__":
    sys.exit(main())
