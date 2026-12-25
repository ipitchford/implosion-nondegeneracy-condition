#!/usr/bin/env python
"""identities.py -- exact symbolic check of the four identities used for Theorem 3 of the accompanying paper.

With s = sqrt(d) > 0, l > 0 and (equations (1.10)-(1.12) of the source paper, arXiv:1912.10998)

    Delta_1 = w (w-1) (w-r) - d (w - w_e) sigma^2,       w_e = l (r-1)/d,
    Delta_2 = (sigma/l) [ (l+d-1) w^2 - w (l+d+l r-r) + l r - l sigma^2 ],
    Q(w, r) = (d-1) w^2 - (d - l + (l-1) r) w + l (r-1),
    r* = (d + l)/(l + s),   sigma_2 = s/(l + s),   w_2 = 1 - sigma_2,

the following hold identically in (s, l):

    (I1) Delta_1(sigma_2, w_2; r*) = 0
    (I2) Delta_2(sigma_2, w_2; r*) = 0
    (I3) det d(Delta_1, Delta_2)/d(w, sigma) = 0 at (sigma_2, w_2; r*)
    (I4) Q(w_2, r*) = 0

Each left side is a rational function of (s, l) whose denominator is a product of powers of l, s and
(l + s); the script multiplies by that denominator and checks that the numerator is the zero
polynomial of Q[s, l], in exact rational arithmetic.  Method A: a small dictionary implementation with
Fractions and derivatives written out by hand.  Method B: sympy (if installed), with its own
derivatives.  Since d = s^2 is symbolic, the identities hold for every d > 0 and l > 0.

Exit status 0 only if all identities are verified by every available method and the negative control
is rejected.
"""
import sys
from fractions import Fraction


# ---------------------------------------------------------------------------------------------------
# Method A: polynomials in (s, l, t) with t standing for 1/(l+s); dictionaries of Fractions.
# A polynomial P(s, l, t) represents P(s, l, 1/(l+s)).  It represents 0 iff, after multiplying every
# monomial t^k by (l+s)^(K-k) (K = the largest power of t), the polynomial in (s, l) is zero.
# ---------------------------------------------------------------------------------------------------
def padd(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = r.get(k, 0) + v
    return {k: v for k, v in r.items() if v != 0}


def pscale(p, c):
    return {k: v * c for k, v in p.items() if v * c != 0}


def pmul(p, q):
    r = {}
    for (a, b, c), v in p.items():
        for (e, f, g), u in q.items():
            k = (a + e, b + f, c + g)
            r[k] = r.get(k, 0) + v * u
    return {k: v for k, v in r.items() if v != 0}


def const(c):
    return {(0, 0, 0): Fraction(c)} if c != 0 else {}


def clear_t(p):
    """multiply by (l+s)^K and return the polynomial in (s, l)."""
    if not p:
        return {}
    K = max(k[2] for k in p)
    ls = {(1, 0, 0): Fraction(1), (0, 1, 0): Fraction(1)}
    out = {}
    for (a, b, c), v in p.items():
        term = {(a, b, 0): v}
        for _ in range(K - c):
            term = pmul(term, ls)
        out = padd(out, term)
    return out


def method_A():
    S = {(1, 0, 0): Fraction(1)}                 # s
    Lp = {(0, 1, 0): Fraction(1)}                # l
    T = {(0, 0, 1): Fraction(1)}                 # t = 1/(l+s)
    d = pmul(S, S)
    r = pmul(padd(d, Lp), T)                     # (d + l)/(l + s)
    sig = pmul(S, T)                             # s/(l + s)
    w = pmul(Lp, T)                              # 1 - s/(l+s) = l/(l + s)
    one = const(1)
    sub = lambda a, b: padd(a, pscale(b, Fraction(-1)))
    res = {}
    # consistency of w = l/(l+s) with w = 1 - sigma_2:  (1 - s t) - l t = 1 - (l+s) t  represents 0
    res["w_2 = 1 - sigma_2 = l/(l+s)"] = clear_t(sub(sub(one, sig), w))
    # d (w - w_e) = d w - l (r - 1)
    dw_we = sub(pmul(d, w), pmul(Lp, sub(r, one)))
    sig2 = pmul(sig, sig)
    D1 = sub(pmul(pmul(w, sub(w, one)), sub(w, r)), pmul(dw_we, sig2))
    lin = padd(padd(Lp, d), sub(pmul(Lp, r), r))                       # l + d + l r - r
    ldm1 = sub(padd(Lp, d), one)                                       # l + d - 1
    br = padd(sub(pmul(ldm1, pmul(w, w)), pmul(w, lin)), sub(pmul(Lp, r), pmul(Lp, sig2)))
    lD2 = pmul(sig, br)                                                # l * Delta_2
    res["(I1) Delta_1(P2) = 0"] = clear_t(D1)
    res["(I2) l Delta_2(P2) = 0"] = clear_t(lD2)
    # partial derivatives (written out by hand)
    D1w = sub(padd(padd(pmul(sub(w, one), sub(w, r)), pmul(w, sub(w, r))), pmul(w, sub(w, one))), pmul(d, sig2))
    D1s = pscale(pmul(dw_we, sig), Fraction(-2))
    lD2w = pmul(sig, sub(pscale(pmul(ldm1, w), Fraction(2)), lin))
    lD2s = sub(br, pscale(pmul(Lp, sig2), Fraction(2)))
    res["(I3) l det A(P2) = 0"] = clear_t(sub(pmul(D1w, lD2s), pmul(lD2w, D1s)))
    dm1 = sub(d, one)
    Q = padd(sub(pmul(dm1, pmul(w, w)), pmul(padd(sub(d, Lp), pmul(sub(Lp, one), r)), w)), pmul(Lp, sub(r, one)))
    res["(I4) Q(w_2, r*) = 0"] = clear_t(Q)
    return {k: (len(v) == 0) for k, v in res.items()}


# ---------------------------------------------------------------------------------------------------
# Method B: sympy (independent of the hand-written derivatives of method A).
# ---------------------------------------------------------------------------------------------------
def method_B():
    import sympy as sp
    l, s = sp.symbols("l s", positive=True)
    sig, w, r = sp.symbols("sigma w r")
    d = s ** 2
    we = l * (r - 1) / d
    D1 = w * (w - 1) * (w - r) - d * (w - we) * sig ** 2
    D2 = (sig / l) * ((l + d - 1) * w ** 2 - w * (l + d + l * r - r) + l * r - l * sig ** 2)
    Q = (d - 1) * w ** 2 - (d - l + (l - 1) * r) * w + l * (r - 1)
    pt = {sig: s / (l + s), w: 1 - s / (l + s), r: (d + l) / (l + s)}
    det = sp.diff(D1, w) * sp.diff(D2, sig) - sp.diff(D2, w) * sp.diff(D1, sig)
    z = lambda e: sp.cancel(sp.together(e.subs(pt))) == 0
    return {"(I1) Delta_1(P2) = 0": z(D1), "(I2) Delta_2(P2) = 0": z(D2),
            "(I3) det A(P2) = 0": z(det), "(I4) Q(w_2, r*) = 0": z(Q)}


def verify(out=print):
    ok = True
    ra = method_A()
    for k, v in ra.items():
        out("  [A: exact polynomial arithmetic]  %-34s %s" % (k, "VERIFIED" if v else "FAILS"))
        ok = ok and v
    try:
        rb = method_B()
    except ImportError:
        out("  [B: sympy] not available; method A only")
        rb = {}
    for k, v in rb.items():
        out("  [B: sympy]                        %-34s %s" % (k, "VERIFIED" if v else "FAILS"))
        ok = ok and v
    return ok


def negative_control(out=print):
    """the same machinery must reject a false identity: Delta_1 at the point with r* replaced by r* + l."""
    S = {(1, 0, 0): Fraction(1)}
    Lp = {(0, 1, 0): Fraction(1)}
    T = {(0, 0, 1): Fraction(1)}
    d = pmul(S, S)
    r = padd(pmul(padd(d, Lp), T), Lp)
    sig = pmul(S, T)
    w = pmul(Lp, T)
    one = const(1)
    sub = lambda a, b: padd(a, pscale(b, Fraction(-1)))
    dw_we = sub(pmul(d, w), pmul(Lp, sub(r, one)))
    D1 = sub(pmul(pmul(w, sub(w, one)), sub(w, r)), pmul(dw_we, pmul(sig, sig)))
    rejected = len(clear_t(D1)) != 0
    out("  negative control (r* replaced by r* + l): identity (I1) %s" % ("rejected, as it should be" if rejected else "ACCEPTED (error)"))
    return rejected


if __name__ == "__main__":
    good = verify()
    good = negative_control() and good
    print("IDENTITIES: %s" % ("ALL VERIFIED" if good else "FAILED"))
    sys.exit(0 if good else 1)
