#!/usr/bin/env python
"""certify_plus.py -- the certificate of certify.py at the second critical speed of arXiv:1912.10998,

        r_+(d, l) = 1 + (d-1)/(1 + sqrt l)^2,

where the equilibrium P2 = (sigma2, w2) = (1/(1+sqrt l), sqrt l/(1+sqrt l)) is a double root on the sonic line.

For l = p/q the cubic field at P2 is built exactly in Q(sqrt(p q)); every structural fact is checked exactly
(equilibrium, determinant zero, linear part diag(0, lam), degree at most 3) and compared with the closed forms
(F.11) and those printed after (F.14) in the source paper.  Then certify() of certify.py (Theorems 1 and 2 of
the accompanying paper) is applied to ball enclosures of the exact coefficients.  With

        q = D20/lam,   beta = nu_infinity (F.15),   mu+ as in (F.12),   a = lam/mu+,
        Lambda/a = -(mu+^2/(D20 E20)) q^3,          Lambda = a (Lambda/a),

the script prints enclosures of K and of
        (Lambda/a) K     (the limit in the normalisation of Appendix I of the source paper)
        Lambda K         (the limit in the normalisation of (7.23)),
for the sequence of the section 'The second critical speed' of the accompanying paper.  The identities that
relate that sequence to K are checked by plus_check.py; this script certifies K only.

--field modified : the field with D20 replaced by -D20; only its constant K' is certified (no factor is applied).

Exit status 0 only if every hypothesis of Theorem 1 is verified AND the enclosure of K excludes zero; 1 if the
certificate is refused.  No assert statements are used; every refusal is an explicit exception.

Usage
    certify_plus.py --d 2 --l 1/10 --N 1000
Options: --L, --prec as in certify.py; --tamper-U x, --tamper-Dd x (negative controls); --field field|modified.
"""
import os
import sys
import time
import argparse
from fractions import Fraction
from math import isqrt, floor, ceil

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify as C
from certify import QS, _padd, _pscale, _deltas_poly, KEYS, Refuse
from flint import arb


def _pw(x, n):
    r = x
    for _ in range(n - 1):
        r = r * x
    return r


def _setup(d, l):
    d = int(d)
    l = Fraction(l)
    if d < 2 or l <= 0:
        raise Refuse("need integer d >= 2 and rational l > 0")
    if l == d:
        raise Refuse("l = d is excluded (the second speed is used for l != d)")
    m = l.numerator * l.denominator
    if isqrt(m) ** 2 == m:
        raise Refuse("this script treats rational l with sqrt(l) irrational only")
    one = QS(1, 0, m)
    sl = QS(0, Fraction(1, l.denominator), m)             # sqrt(l) = sqrt(p q)/q
    if not (sl * sl - l).is_zero():
        raise Refuse("construction of sqrt(l) failed")
    return d, l, m, one, sl


def build_plus(d, l):
    """Exact coefficients of the field at P2 for r = r_+(d, l), in the variables x = W~, y = Sigma~
    (W = w2 + c- x + c+ y, Sigma = sigma2 + x + y).  Returns (D, E, lam, info) with exact QS numbers;
    raises Refuse unless, EXACTLY, P2 is an equilibrium, det = 0, the linear part is diag(0, lam), lam != 0."""
    d, l, m, one, sl = _setup(d, l)
    L = one * l
    r = 1 + (d - 1) / ((1 + sl) * (1 + sl))
    s2 = 1 / (1 + sl)
    w2 = sl / (1 + sl)
    g = lambda p, i, j: p.get((i, j), one * 0)
    D1, D2 = _deltas_poly(d, L, r, _padd({(0, 0): s2}, {(1, 0): one}), _padd({(0, 0): w2}, {(0, 1): one}), one)
    if not (g(D1, 0, 0).is_zero() and g(D2, 0, 0).is_zero()):
        raise Refuse("P2 is not an equilibrium at r_+ (exact check failed)")
    c1, c3 = g(D1, 0, 1), g(D1, 1, 0)
    c2, c4 = g(D2, 0, 1), g(D2, 1, 0)
    if not (c1 * c4 - c2 * c3).is_zero():
        raise Refuse("det A(P2) != 0 at r_+")
    if c2.is_zero():
        raise Refuse("c2 = 0")
    lam = c1 + c4
    cp = c1 / c2
    cm = -c4 / c2
    dc = cp - cm
    if lam.is_zero() or dc.is_zero():
        raise Refuse("degenerate linear part")
    X = {(1, 0): one}
    Y = {(0, 1): one}
    sig = _padd({(0, 0): s2}, _padd(X, Y))
    w = _padd({(0, 0): w2}, _padd(_pscale(X, cm), _pscale(Y, cp)))
    D1, D2 = _deltas_poly(d, L, r, sig, w, one)
    Xd = _pscale(_padd(_pscale(D1, -1), _pscale(D2, cp)), 1 / dc)
    Yd = _pscale(_padd(D1, _pscale(D2, -cm)), 1 / dc)
    ok = (g(Xd, 0, 0).is_zero() and g(Xd, 1, 0).is_zero() and g(Xd, 0, 1).is_zero()
          and g(Yd, 0, 0).is_zero() and g(Yd, 1, 0).is_zero() and (g(Yd, 0, 1) - lam).is_zero())
    if not ok:
        raise Refuse("linear part is not exactly diag(0, lam)")
    for p in (Xd, Yd):
        for (i, j), v in p.items():
            if i + j > 3 and not v.is_zero():
                raise Refuse("unexpected term of degree > 3")
    Dc = {k: g(Xd, *k) for k in KEYS}
    Ec = {k: g(Yd, *k) for k in KEYS}
    # closed forms printed in (F.11) and after (F.14) of the source paper (page 160)
    lam_F11 = -2 * (L + (d + 1) * sl + 1) / ((1 + sl) * (1 + sl) * (1 + sl))
    cp_F11 = sl * (d + sl) / (1 + sl)
    dt20 = -(d - 1) * (L - d) / (sl * (1 + sl) * (1 + sl))
    et20 = (d - 1) * (L + 1) / (L * (1 + sl))
    info = {"lam==F11": (lam - lam_F11).is_zero(), "c-==-1": (cm + 1).is_zero(), "c+==F11": (cp - cp_F11).is_zero(),
            "D20*(c+-c-)==dt20 printed": (Dc[(2, 0)] * dc - dt20).is_zero(),
            "E20*(c+-c-)==et20 printed": (Ec[(2, 0)] * dc - et20).is_zero(),
            "r+": float(r), "sigma2": float(s2), "w2": float(w2), "lam": float(lam), "D20": float(Dc[(2, 0)]),
            "E20": float(Ec[(2, 0)]), "c+": float(cp), "c-": float(cm)}
    return Dc, Ec, lam, info


def closed_forms(d, l, Dc, Ec, lam):
    """Exact numbers in Q(sqrt(p q)): q, beta, mu+^2 from (F.12), Lambda/a; and whether they equal the closed
    forms of the paper (nu_infinity of (F.15); q and Lambda/a as stated in the theorem on the second speed)."""
    d, l, m, one, t = _setup(d, l)
    L = one * l
    D20, D11, D30 = Dc[(2, 0)], Dc[(1, 1)], Dc[(3, 0)]
    E20, E11 = Ec[(2, 0)], Ec[(1, 1)]
    q = D20 / lam
    beta = (lam * D30 - D11 * E20 - D20 * E11) / (D20 * D20)
    s = L + (d + 1) * t + 1
    mu2 = 4 * (d - 1) * (L - d) * (L - d) / ((1 + t) * (1 + t) * t * s * s)
    fac = -(mu2 * q * q * q) / (D20 * E20)
    t3 = t * L
    t5 = t3 * L
    nu15 = 2 / ((d - 1) * (L - d) * (L - d)) * (d ** 3 * (L + 2) + d ** 2 * (L * L + 2 * t3 - 2 * L + 2 * t - 2)
                                                 + d * (2 * t5 + 5 * L * L + 4 * t3 + 7 * L + 2 * t + 1)
                                                 + L * (L * L + 2 * t3 + L + 2 * t + 1))
    q_cf = (L - d) * (d - 1) * (1 + t) * (1 + t) / (2 * t * s * s)
    fac_cf = _pw(d - L, 4) * (d - 1) ** 2 * _pw(1 + t, 5) / (2 * t * (L + 1) * _pw(s, 6))
    flags = {"beta==F15": (beta - nu15).is_zero(), "q==closed": (q - q_cf).is_zero(),
             "factor==closed": (fac - fac_cf).is_zero()}
    return q, beta, mu2, fac, flags


def mu_ball(d, l):
    """mu+ of (F.12) as a ball: -2 sqrt(d-1) (l-d) / ((1+sqrt l) l^(1/4) (1+(d+1) sqrt l+l))."""
    lv = arb(l.numerator) / l.denominator
    t = lv.sqrt()
    return -2 * arb(d - 1).sqrt() * (lv - d) / ((1 + t) * t.sqrt() * (1 + (d + 1) * t + lv))


def _exact(x):
    """An exact, finite arb (zero radius) as a Fraction."""
    mant, expo = x.man_exp()
    mant, expo = int(mant), int(expo)
    return Fraction(mant) * (Fraction(2) ** expo)


def dec_out(fr, digits, up):
    """Decimal string with `digits` significant digits, rounded up (up=True) or down (up=False); exact rounding."""
    fr = Fraction(fr)
    if fr == 0:
        return "0"
    a = abs(fr)
    e10 = len(str(a.numerator)) - len(str(a.denominator))
    while a < Fraction(10) ** e10:
        e10 -= 1
    while a >= Fraction(10) ** (e10 + 1):
        e10 += 1
    n = fr / (Fraction(10) ** (e10 - digits + 1))
    n = ceil(n) if up else floor(n)
    sgn = "-" if n < 0 else "+"
    s = str(abs(n))
    if len(s) > digits:                                    # rounding carried to the next power of ten
        s = s[:digits]
        e10 += 1
    return "%s%s.%se%+03d" % (sgn, s[0], s[1:], e10)


def interval(x, digits=12):
    """'[lo, hi]' with outward-rounded decimal end points enclosing the ball x."""
    if not x.is_finite():
        raise Refuse("non-finite ball")
    return "[%s, %s]" % (dec_out(_exact(x.lower()), digits, False), dec_out(_exact(x.upper()), digits, True))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--l", type=str, required=True, help="rational, e.g. 1/10")
    ap.add_argument("--N", type=int, default=1000)
    ap.add_argument("--L", type=int, default=None)
    ap.add_argument("--prec", type=int, default=1024)
    ap.add_argument("--tamper-U", type=str, default=None)
    ap.add_argument("--tamper-Dd", type=str, default=None)
    ap.add_argument("--field", type=str, default="field", help="'field' (default) or 'modified' (D20 replaced by -D20)")
    a = ap.parse_args(argv)
    C.ctx.prec = a.prec
    t0 = time.time()
    try:
        if a.field not in ("field", "modified"):
            raise Refuse("--field must be 'field' or 'modified'")
        l = Fraction(a.l)
        Dq, Eq, lamq, info = build_plus(a.d, l)
        q, beta, mu2, fac, flags = closed_forms(a.d, l, Dq, Eq, lamq)
        m = l.numerator * l.denominator
        print("=== second critical speed r_+ : d = %d, l = %s   (exact coefficients in Q(sqrt %d); linear part exactly diag(0, lam))"
              % (a.d, a.l, m))
        print("  r_+ = %.12f  P2 = (sigma2, w2) = (%.12f, %.12f)  c+ = %.12f  c- = %.12f"
              % (info["r+"], info["sigma2"], info["w2"], info["c+"], info["c-"]))
        print("  exact agreement with the closed forms of the source paper: lam (F.11) %s, c- = -1 %s, c+ (F.11) %s, "
              "d~20 (after (F.14)) %s, e~20 (after (F.14)) %s"
              % (info["lam==F11"], info["c-==-1"], info["c+==F11"], info["D20*(c+-c-)==dt20 printed"],
                 info["E20*(c+-c-)==et20 printed"]))
        print("  exact agreement: beta = nu_infinity of (F.15) %s, q = closed form %s, Lambda/a = closed form %s"
              % (flags["beta==F15"], flags["q==closed"], flags["factor==closed"]))
        if not (all(v is True for k, v in info.items() if "==" in k) and all(flags.values())):
            raise Refuse("an exact comparison with a closed form failed")
        D = {k: v.to_arb() for k, v in Dq.items()}
        E = {k: v.to_arb() for k, v in Eq.items()}
        lam = lamq.to_arb()
        mu = mu_ball(a.d, l)
        mu2b = mu2.to_arb()
        if not ((mu * mu).overlaps(mu2b) and (mu * mu - mu2b).rad() < arb(10) ** (-100)):
            raise Refuse("the ball for mu+ of (F.12) is not consistent with the exact mu+^2")
        print("  lam = %s   mu+ (F.12) = %s" % (lam.str(15), mu.str(15)))
        if a.field == "modified":
            D[(2, 0)] = -D[(2, 0)]
            print("  MODIFIED FIELD: D20 is replaced by -D20; the constant certified below is K' of that field")
        print("  D: " + "  ".join("D%d%d=%s" % (k[0], k[1], D[k].str(10, radius=False)) for k in KEYS))
        print("  E: " + "  ".join("E%d%d=%s" % (k[0], k[1], E[k].str(10, radius=False)) for k in KEYS))
        res = C.certify(D, E, lam, a.N, L=a.L, prec=a.prec, tamper_U=a.tamper_U, mu=None, tamper_Dd=a.tamper_Dd)
        if a.field == "field":
            facb = fac.to_arb()
            abar = lam / mu
            Lam = abar * facb
            if not (facb > 0):
                raise Refuse("Lambda/a > 0 not verified")
            if not ((abar > 0 or abar < 0) and (Lam > 0 or Lam < 0)):
                raise Refuse("signs of a and Lambda not determined")
            print("  factor Lambda/a = -(mu+^2/(D20 E20)) q^3 = %s   a = lam/mu+ = %s   Lambda = %s"
                  % (facb.str(15), abar.str(15), Lam.str(15)))
            print("  (Lambda/a) K in %s   (normalisation of Appendix I)" % interval(facb * res["K"]))
            print("  Lambda K     in %s   (normalisation of (7.23))" % interval(Lam * res["K"]))
            if res.get("K2") is not None:
                print("  (Lambda/a) K in %s   (normalisation of Appendix I; second order)" % interval(facb * res["K2"]))
                print("  Lambda K     in %s   (normalisation of (7.23); second order)" % interval(Lam * res["K2"]))
            sa = 1 if facb * res["K"] > 0 else -1
            sb = 1 if Lam * res["K"] > 0 else -1
            print("  signs: (Lambda/a) K %+d,  Lambda K %+d" % (sa, sb))
        else:
            print("  K' in %s" % interval(res["K"]))
            if res.get("K2") is not None:
                print("  K' in %s   (second order)" % interval(res["K2"]))
        print("  time: series %.1f s, total %.1f s" % (res["time_series"], time.time() - t0))
        print("RESULT: CERTIFIED")
        return 0
    except Refuse as ex:
        print("RESULT: REFUSED -- %s" % ex)
        return 1


if __name__ == "__main__":
    sys.exit(main())
