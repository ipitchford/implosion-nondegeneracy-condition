#!/usr/bin/env python
"""certify.py -- certified enclosure of the large-order constant K of the formal invariant curve at a
planar cubic saddle-node, and of S_infinity(d, l) in the Appendix I normalisation of arXiv:1912.10998.

    x' = F(x, y) = D20 x^2 + D11 x y + D02 y^2 + D30 x^3 + D21 x^2 y + D12 x y^2 + D03 y^3
    y' = lam y + G(x, y),  G = E20 x^2 + E11 x y + E02 y^2 + E30 x^3 + E21 x^2 y + E12 x y^2 + E03 y^3
    y = h(x) = sum_{n>=2} c_n x^n,   h' F(x, h) = lam h + G(x, h)
    q = D20/lam,  A3 = D30 + D11 c_2,  beta = (lam A3 - D20 E11)/D20^2,
    t_n = c_n / (q^n Gamma(n + beta)),   K = lim t_n.

The script implements Theorem 1 of the accompanying paper: it computes c_2..c_N in ball arithmetic, chooses the
constants U and Ddelta, checks hypotheses (H0)-(H4) as ball inequalities and prints
        |K - t_N| <= Ddelta U / (q^2 (N - 1 + beta)).
It exits with status 0 only if every hypothesis is verified AND the enclosure of K excludes zero.
If the additional hypotheses (H0'), (H2'), (H5) of Theorem 2 of the paper are verified as well,
the second-order enclosure  K = (t_N + R)/(1 - g/(N-1+beta)), |R| <= Rbar,  is printed too; it does not
change the verdict.
No assert statements are used; every refusal is an explicit exception (same behaviour under python -O).

Usage
    certify.py --d 3 --l 1/10 --N 1000            (coefficients built exactly in Q(sqrt d) from (d, l))
    certify.py --coeffs FILE.json --N 400         (coefficients given directly; see load_coeffs)
Options: --L (head length, default (N-2)//4), --prec (bits, default 1024); --tamper-U x and
--tamper-Dd x (negative controls: multiply the chosen U, resp. Ddelta, by x before the final
verification); --h2 derived ((H2) from the lemma '(H2) from (H1)' of the paper instead of the computed delta_N).
build_coeffs_ball and the keyword require_sign of certify() are used by continuity.py (Theorem 3).
"""
import sys
import json
import time
import argparse
from fractions import Fraction
from math import isqrt

from flint import arb, fmpq, ctx

KEYS = [(2, 0), (1, 1), (0, 2), (3, 0), (2, 1), (1, 2), (0, 3)]


class Refuse(Exception):
    """Raised when a hypothesis is not verified or the enclosure does not exclude zero."""


# --------------------------------------------------------------------------------------------------
# Part 1.  Exact coefficients from (d, l): arithmetic in Q(sqrt d) with Fractions.
# --------------------------------------------------------------------------------------------------
class QS:
    """a + b sqrt(D) with a, b in Q and D a fixed positive integer.  If D is a perfect square the
    element is stored with b = 0."""
    __slots__ = ("a", "b", "D")

    def __init__(self, a, b=0, D=1):
        a = Fraction(a)
        b = Fraction(b)
        s = isqrt(D)
        if s * s == D:
            a = a + b * s
            b = Fraction(0)
        self.a, self.b, self.D = a, b, D

    def _co(self, o):
        if isinstance(o, QS):
            if o.D != self.D:
                raise ValueError("mixed quadratic fields")
            return o
        return QS(o, 0, self.D)

    def __add__(self, o):
        o = self._co(o)
        return QS(self.a + o.a, self.b + o.b, self.D)

    __radd__ = __add__

    def __neg__(self):
        return QS(-self.a, -self.b, self.D)

    def __sub__(self, o):
        return self + (-self._co(o))

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        o = self._co(o)
        return QS(self.a * o.a + self.b * o.b * self.D, self.a * o.b + self.b * o.a, self.D)

    __rmul__ = __mul__

    def inv(self):
        n = self.a * self.a - self.b * self.b * self.D
        if n == 0:
            raise ZeroDivisionError("division by zero in Q(sqrt D)")
        return QS(self.a / n, -self.b / n, self.D)

    def __truediv__(self, o):
        return self * self._co(o).inv()

    def __rtruediv__(self, o):
        return self._co(o) * self.inv()

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def to_arb(self):
        a = arb(fmpq(self.a.numerator, self.a.denominator))
        if self.b == 0:
            return a
        return a + arb(fmpq(self.b.numerator, self.b.denominator)) * arb(self.D).sqrt()

    def __float__(self):
        return float(self.a) + float(self.b) * self.D ** 0.5


class Jet:
    """first-order jet v + eps dv over QS or over arb (used for d/dr)."""
    __slots__ = ("v", "dv")

    def __init__(self, v, dv):
        self.v, self.dv = v, dv

    def _co(self, o):
        return o if isinstance(o, Jet) else Jet(self.v * 0 + o, self.v * 0)

    def __add__(self, o):
        o = self._co(o)
        return Jet(self.v + o.v, self.dv + o.dv)

    __radd__ = __add__

    def __neg__(self):
        return Jet(-self.v, -self.dv)

    def __sub__(self, o):
        return self + (-self._co(o))

    def __rsub__(self, o):
        return self._co(o) - self

    def __mul__(self, o):
        o = self._co(o)
        return Jet(self.v * o.v, self.v * o.dv + self.dv * o.v)

    __rmul__ = __mul__

    def __truediv__(self, o):
        o = self._co(o)
        iv = 1 / o.v
        return Jet(self.v * iv, (self.dv * o.v - self.v * o.dv) * iv * iv)

    def __rtruediv__(self, o):
        return self._co(o) / self


def _padd(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = r[k] + v if k in r else v
    return r


def _pscale(p, s):
    return {k: v * s for k, v in p.items()}


def _pmul(p, q):
    r = {}
    for (i, j), v in p.items():
        for (k, m), u in q.items():
            key = (i + k, j + m)
            r[key] = r[key] + v * u if key in r else v * u
    return r


def _deltas_poly(d, l, r, sig, w, one):
    """(Delta_1, Delta_2) of the system (1.9)-(1.10) of the source paper (arXiv:1912.10998):
         Delta_1 = w (w-1) (w-r) - d (w - w_e) sigma^2,       w_e = l (r-1)/d
         Delta_2 = (sigma/l) [ (l+d-1) w^2 - w (l+d+l r-r) + l r - l sigma^2 ]
    sig, w: bivariate polynomials (dict (i,j) -> coeff); `one` is the coefficient 1."""
    c = lambda v: {(0, 0): one * v}
    we = l * (r - 1) / d
    D1 = _padd(_pmul(_pmul(w, _padd(w, c(-1))), _padd(w, c(-r))),
               _pscale(_pmul(_padd(w, c(-we)), _pmul(sig, sig)), -d))
    br = _padd(_padd(_pscale(_pmul(w, w), l + d - 1), _pscale(w, -(l + d + l * r - r))),
               _padd(c(l * r), _pscale(_pmul(sig, sig), -l)))
    D2 = _pscale(_pmul(sig, br), 1 / l)
    return D1, D2


def build_coeffs(d, l):
    """Exact normal-form coefficients at r = r*(d, l), in the variables x = W~, y = Sigma~ of the paper
    (section on the implosion system):  W = c- x + c+ y,  Sigma = x + y,
                x' = (-Delta_1 + c+ Delta_2)/(c+ - c-),  y' = (Delta_1 - c- Delta_2)/(c+ - c-).
    Returns exact QS numbers; raises Refuse unless, EXACTLY, P2 is an equilibrium, the linear part is
    diag(0, lam) with lam != 0, and the constant terms vanish."""
    d = int(d)
    l = Fraction(l)
    if d < 2 or l <= 0:
        raise Refuse("need integer d >= 2 and rational l > 0")
    one = QS(1, 0, d)
    sd = QS(0, 1, d)
    L = one * l
    r = (d + L) / (L + sd)                  # r*(d, l) = (d + l)/(l + sqrt d)
    s2 = sd / (L + sd)                      # sigma_2 = sqrt(d)/(l + sqrt d)
    w2 = 1 - s2                             # P2 lies on the sonic line sigma = 1 - w
    # stage 1: expansion in (S, W) = (Sigma, W) around P2
    S = {(1, 0): one}
    W = {(0, 1): one}
    D1, D2 = _deltas_poly(d, L, r, _padd({(0, 0): s2}, S), _padd({(0, 0): w2}, W), one)
    g = lambda p, i, j: p.get((i, j), one * 0)
    if not (g(D1, 0, 0).is_zero() and g(D2, 0, 0).is_zero()):
        raise Refuse("P2 is not an equilibrium (exact check failed)")
    c1, c3 = g(D1, 0, 1), g(D1, 1, 0)       # dDelta_1/dW, dDelta_1/dSigma
    c2, c4 = g(D2, 0, 1), g(D2, 1, 0)       # dDelta_2/dW, dDelta_2/dSigma
    det = c1 * c4 - c2 * c3
    if not det.is_zero():
        raise Refuse("det A(P2) != 0 at r*: not a saddle-node (exact check failed)")
    if c2.is_zero():
        raise Refuse("c2 = 0: eigenvectors not of the form (c, 1)")
    lam = c1 + c4                           # the non-zero eigenvalue (trace)
    cp = c1 / c2                            # eigenvector (c+, 1) for lam
    cm = -c4 / c2                           # eigenvector (c-, 1) for 0
    dc = cp - cm
    if lam.is_zero() or dc.is_zero():
        raise Refuse("degenerate linear part")
    # stage 2: expansion in (x, y)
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
    # mu+ = -d(lambda+)/dr at r* = -(d det A/dr)(r*)/lam, along the sonic root w2(r):
    #   Q(w, r) = (d-1) w^2 - (d - l + (l-1) r) w + l (r-1) = 0
    Q = (d - 1) * w2 * w2 - (d - L + (L - 1) * r) * w2 + L * (r - 1)
    if not Q.is_zero():
        raise Refuse("w2 is not a sonic root (exact check failed)")
    Qw = 2 * (d - 1) * w2 - (d - L + (L - 1) * r)
    if Qw.is_zero():
        raise Refuse("double sonic root")
    dw2 = ((L - 1) * w2 - L) / Qw
    zero = one * 0
    rj = Jet(r, one)
    w2j = Jet(w2, dw2)
    s2j = 1 - w2j
    onej = Jet(one, zero)
    D1j, D2j = _deltas_poly(d, Jet(L, zero), rj, _padd({(0, 0): s2j}, {(1, 0): onej}),
                            _padd({(0, 0): w2j}, {(0, 1): onej}), onej)
    detj = D1j[(0, 1)] * D2j[(1, 0)] - D2j[(0, 1)] * D1j[(1, 0)]
    if not (detj.v.is_zero() and D1j[(0, 0)].v.is_zero() and D1j[(0, 0)].dv.is_zero()
            and D2j[(0, 0)].v.is_zero() and D2j[(0, 0)].dv.is_zero()):
        raise Refuse("jet computation inconsistent")
    mu = -detj.dv / lam
    # closed forms (F.3), (F.4), (F.6) of the source paper; informational comparison only
    lam_F3 = -(d * (d - sd) + 2 * d + L * (d + sd)) / ((L + sd) * (L + sd))
    mu_F4 = -4 * d / (-d + d * sd + L + sd * (2 + L))
    cm_F6 = -2 * L * sd / (d * (sd - 1) + L * (sd + 1))
    info = {"lam==F3": (lam - lam_F3).is_zero(), "mu==F4": (mu - mu_F4).is_zero(),
            "c+==l": (cp - L).is_zero(), "c-==F6": (cm - cm_F6).is_zero(),
            "r*": float(r), "w2": float(w2), "sigma2": float(s2), "c+": float(cp), "c-": float(cm)}
    return Dc, Ec, lam, mu, info


def build_coeffs_ball(d, lb):
    """The computation of build_coeffs with l an arb ball lb.  For every real l in lb the exact
    normal-form coefficients at (d, l) lie in the returned balls (inclusion property of ball
    arithmetic).  The constant terms and the linear part are NOT taken from the balls: for every
    l > 0 they are exactly 0 and diag(0, lam), because Delta_1(P2) = Delta_2(P2) = det A(P2) = 0 are
    identities in (d, l) (scripts/identities.py, exact symbolic check) and the rest is linear algebra
    (Theorem 3 of the paper).  Here it is only checked that the corresponding balls contain these values.
    Raises Refuse if any ball is not finite or a quantity that must be non-zero is not separated from 0."""
    d = int(d)
    one = arb(1)
    sd = arb(d).sqrt()
    L = lb
    if not (d >= 2 and L > 0):
        raise Refuse("need integer d >= 2 and l > 0 on the whole interval")
    r = (d + L) / (L + sd)
    s2 = sd / (L + sd)
    w2 = 1 - s2
    S = {(1, 0): one}
    W = {(0, 1): one}
    D1, D2 = _deltas_poly(d, L, r, _padd({(0, 0): s2}, S), _padd({(0, 0): w2}, W), one)
    g = lambda p, i, j: p.get((i, j), arb(0))
    c1, c3 = g(D1, 0, 1), g(D1, 1, 0)
    c2, c4 = g(D2, 0, 1), g(D2, 1, 0)
    det = c1 * c4 - c2 * c3
    for name, v in (("Delta_1(P2)", g(D1, 0, 0)), ("Delta_2(P2)", g(D2, 0, 0)), ("det A(P2)", det)):
        if not (v.is_finite() and v.contains(0)):
            raise Refuse("ball for %s does not contain 0 (or is not finite)" % name)
    if not (abs(c2) > 0):
        raise Refuse("c2 != 0 not verified on the interval")
    lam = c1 + c4
    cp = c1 / c2
    cm = -c4 / c2
    dc = cp - cm
    if not (abs(lam) > 0 and abs(dc) > 0):
        raise Refuse("lam != 0 and c+ != c- not verified on the interval")
    X = {(1, 0): one}
    Y = {(0, 1): one}
    sig = _padd({(0, 0): s2}, _padd(X, Y))
    w = _padd({(0, 0): w2}, _padd(_pscale(X, cm), _pscale(Y, cp)))
    D1, D2 = _deltas_poly(d, L, r, sig, w, one)
    Xd = _pscale(_padd(_pscale(D1, -1), _pscale(D2, cp)), 1 / dc)
    Yd = _pscale(_padd(D1, _pscale(D2, -cm)), 1 / dc)
    must0 = [g(Xd, 0, 0), g(Xd, 1, 0), g(Xd, 0, 1), g(Yd, 0, 0), g(Yd, 1, 0), g(Yd, 0, 1) - lam]
    if not all(v.is_finite() and v.contains(0) for v in must0):
        raise Refuse("balls for the constant and linear terms do not contain (0; diag(0, lam))")
    for pol in (Xd, Yd):
        for (i, j), v in pol.items():
            if i + j > 3 and not v.is_zero():
                raise Refuse("unexpected term of degree > 3")
    Dc = {k: g(Xd, *k) for k in KEYS}
    Ec = {k: g(Yd, *k) for k in KEYS}
    Q = (d - 1) * w2 * w2 - (d - L + (L - 1) * r) * w2 + L * (r - 1)
    Qw = 2 * (d - 1) * w2 - (d - L + (L - 1) * r)
    if not (Q.contains(0) and abs(Qw) > 0):
        raise Refuse("sonic root not simple on the interval")
    dw2 = ((L - 1) * w2 - L) / Qw
    zero = arb(0)
    rj = Jet(r, one)
    w2j = Jet(w2, dw2)
    s2j = 1 - w2j
    onej = Jet(one, zero)
    D1j, D2j = _deltas_poly(d, Jet(L, zero), rj, _padd({(0, 0): s2j}, {(1, 0): onej}),
                            _padd({(0, 0): w2j}, {(0, 1): onej}), onej)
    detj = D1j[(0, 1)] * D2j[(1, 0)] - D2j[(0, 1)] * D1j[(1, 0)]
    mu = -detj.dv / lam
    allb = list(Dc.values()) + list(Ec.values()) + [lam, mu]
    if not all(v.is_finite() for v in allb):
        raise Refuse("non-finite coefficient ball")
    info = {"r*": r, "w2": w2, "sigma2": s2, "c+": cp, "c-": cm,
            "max_rad": max(float(v.rad()) for v in allb)}
    return Dc, Ec, lam, mu, info


def load_coeffs(path):
    """JSON file with string values for D20, D11, D02, D30, D21, D12, D03, E20, ..., E03, lam and,
    optionally, mu (for the S_infinity factor).  Each value is 'p/q' or anything arb() parses
    (a decimal string is enclosed by a ball)."""
    with open(path) as fh:
        js = json.load(fh)

    def conv(s):
        s = str(s).strip()
        if "/" in s:
            p, qq = s.split("/")
            return arb(fmpq(int(p), int(qq)))
        return arb(s)

    D = {k: conv(js.get("D%d%d" % k, "0")) for k in KEYS}
    E = {k: conv(js.get("E%d%d" % k, "0")) for k in KEYS}
    lam = conv(js["lam"])
    mu = conv(js["mu"]) if "mu" in js else None
    return D, E, lam, mu


# --------------------------------------------------------------------------------------------------
# Part 2.  The coefficients c_n (ball arithmetic).
# --------------------------------------------------------------------------------------------------
def series_coeffs(D, E, lam, N):
    """c_2..c_N from the coefficient of x^n in
       D20 x^2 h' + D30 x^3 h' + (D11 x + D21 x^2)(h^2)'/2 + (D02 + D12 x)(h^3)'/3 + D03 (h^4)'/4
         = lam h + E20 x^2 + E30 x^3 + (E11 x + E21 x^2) h + (E02 + E12 x) h^2 + E03 h^3."""
    z = arb(0)
    c = [z] * (N + 2)
    h2 = [z] * (N + 3)
    h3 = [z] * (N + 3)
    h4 = [z] * (N + 3)
    D20, D11, D02, D30, D21, D12, D03 = (D[k] for k in KEYS)
    E20, E11, E02, E30, E21, E12, E03 = (E[k] for k in KEYS)
    for n in range(2, N + 1):
        if n >= 4:                                   # (h^2)_n = sum_{i=2}^{n-2} c_i c_{n-i}
            s = arb(0)
            for i in range(2, (n - 1) // 2 + 1):
                s += c[i] * c[n - i]
            s = 2 * s
            if n % 2 == 0:
                s += c[n // 2] * c[n // 2]
            h2[n] = s
        if n >= 5:                                   # (h^3)_{n+1} = sum_{i=2}^{n-3} c_i (h^2)_{n+1-i}
            s = arb(0)
            for i in range(2, n - 2):
                s += c[i] * h2[n + 1 - i]
            h3[n + 1] = s
        if n >= 7:                                   # (h^4)_{n+1} = sum_{i=4}^{n-3} (h^2)_i (h^2)_{n+1-i}
            s = arb(0)
            m = n + 1
            for i in range(4, (m - 1) // 2 + 1):
                s += h2[i] * h2[m - i]
            s = 2 * s
            if m % 2 == 0:
                s += h2[m // 2] * h2[m // 2]
            h4[n + 1] = s
        rhs = (D20 * (n - 1) - E11) * c[n - 1] + (D30 * (n - 2) - E21) * c[n - 2]
        rhs += (D11 * n / 2 - E02) * h2[n] + (D21 * (n - 1) / 2 - E12) * h2[n - 1]
        rhs += D02 * (n + 1) / 3 * h3[n + 1] + (D12 * n / 3 - E03) * h3[n] + D03 * (n + 1) / 4 * h4[n + 1]
        if n == 2:
            rhs -= E20
        if n == 3:
            rhs -= E30
        c[n] = rhs / lam
    return c


# --------------------------------------------------------------------------------------------------
# Part 3.  Polynomial helpers (lists of arb, index = degree) and the lemma's constants.
# --------------------------------------------------------------------------------------------------
def _lmul(a, b):
    r = [arb(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x.is_zero():
            continue
        for j, y in enumerate(b):
            r[i + j] = r[i + j] + x * y
    return r


def _ladd(*ps):
    n = max(len(p) for p in ps)
    r = [arb(0)] * n
    for p in ps:
        for i, x in enumerate(p):
            r[i] = r[i] + x
    return r


def _lscale(p, s):
    return [x * s for x in p]


def _lshift(p, k):
    return [arb(0)] * k + list(p)


def _up(x):
    """exact dyadic upper bound of a ball, as an exact arb."""
    return x.upper()


def lemma_constants(D, E, lam, c, N, L, U):
    """Everything in the proof of Theorem 1 that depends on the coefficients, on c_2..c_N, on (N, L) and on U.
    Returns a dict of balls.  No inequality is checked here."""
    D20, D11, D02, D30, D21, D12, D03 = (D[k] for k in KEYS)
    E20, E11, E02, E30, E21, E12, E03 = (E[k] for k in KEYS)
    q = D20 / lam
    aq = abs(q)
    A3 = D30 + D11 * c[2]
    beta = (lam * A3 - D20 * E11) / (D20 * D20)
    # head polynomial p and the polynomials A, B, Pi1..Pi5 of the head/tail split in the paper
    p = [arb(0), arb(0)] + [c[i] for i in range(2, L + 1)]
    dp = [p[i] * i for i in range(1, L + 1)]
    p2 = _lmul(p, p)
    p3 = _lmul(p2, p)
    x1 = lambda a, b: [arb(0), a, b]                       # a x + b x^2
    A = _ladd([arb(0), arb(0), D20, D30], _lmul(x1(D11, D21), p), _lmul([D02, D12], p2), _lscale(p3, D03))
    F1 = _ladd(x1(D11, D21), _lmul([2 * D02, 2 * D12], p), _lscale(p2, 3 * D03))
    F2 = _ladd([D02, D12], _lscale(p, 3 * D03))
    G1 = _ladd(x1(E11, E21), _lmul([2 * E02, 2 * E12], p), _lscale(p2, 3 * E03))
    G2 = _ladd([E02, E12], _lscale(p, 3 * E03))
    B = _ladd(_lmul(dp, F1), _lscale(G1, -1))
    Pi = [(2, 1, F1), (2, 0, _ladd(_lmul(dp, F2), _lscale(G2, -1))), (3, 1, F2),
          (3, 0, _ladd(_lscale(dp, D03), [-E03])), (4, 1, [D03])]
    gamma = B[2] / lam - (A3 / D20) * q * beta
    one = arb(1)
    gam = {}

    def G(z):                                               # Gamma(z + beta), cached
        if z not in gam:
            gam[z] = (beta + z).gamma()
        return gam[z]

    wL1 = aq ** (L + 1) * G(L + 1)
    fact = {2: 2, 3: 6, 4: 24}

    def tail_sums(base):
        """base = 2 (lemmas 'linear terms' and 'the remainder') or 3 (lemma 'second-order remainder'):
             sum_{i=base+1}^{3L-1} sup_{n>N} (|A_{i+1}|(n-i) + |B_i|) w_{n-i}/w_{n-base}   and
             eps with |NL_n| <= eps U w_{n-base} for all n > N;
           also the margin min(s - b - base) over the terms (must be >= 0)."""
        sig_sum = arb(0)
        prod = arb(1)                                       # prod_{j=base+1}^{i-1} (N+1-j+beta)
        qp = 1 / aq                                         # |q|^(base-i) at i = base+1
        for i in range(base + 1, 3 * L):
            fac = N + 1 - i + beta                          # the factor j = i
            tau = one.max((N + 1 - i) / fac)
            Ai1 = abs(A[i + 1]) if i + 1 < len(A) else arb(0)
            Bi = abs(B[i]) if i < len(B) else arb(0)
            sig_sum += qp * (Ai1 * tau / prod + Bi / (prod * fac))
            prod = prod * fac
            qp = qp / aq
        eps = arb(0)
        smin = None
        for (b, e, pol) in Pi:
            tau_b = one.max((N + 2) / (N + 1 - base - b + beta))
            pref = U ** (b - 1) * wL1 ** (b - 1) * tau_b ** b / fact[b] / G(N + 1 - base - b)
            for j, cf in enumerate(pol):
                if cf.is_zero():
                    continue
                s = j - e + (b - 1) * (L + 1)
                if smin is None or s - (b + base) < smin:
                    smin = s - (b + base)
                eps += abs(cf) * pref * aq ** (base - s) * G(N + 1 - s)
        return sig_sum, eps, smin

    sig_sum, eps, smin = tail_sums(2)
    kappa = abs(A3 / D20) / (aq * (N - 2 + beta))
    C = abs(gamma) + (sig_sum + eps) / abs(lam)
    A4 = A[4] if len(A) > 4 else arb(0)
    B3 = B[3] if len(B) > 3 else arb(0)
    return dict(q=q, A3=A3, beta=beta, gamma=gamma, sig_sum=sig_sum, eps=eps, kappa=kappa,
                C=C, A=A, B=B, smin=smin, A4=A4, B3=B3, tail_sums=tail_sums)


def derived_D0(D, E, lam, c, N, L, U):
    """The lemma '(H2) from (H1)' of the paper: a number D0 with |delta_N| <= D0 U w_(N-2), obtained from (H1) alone.
    kappa-, C- are the constants of (H3) computed with N - 3 in place of N."""
    if not (N - 3 >= 4 * L + 2):
        raise Refuse("the (H2)-from-(H1) lemma needs N >= 4L + 5 (got N=%d, L=%d)" % (N, L))
    Km = lemma_constants(D, E, lam, c, N - 3, L, U)
    if Km["smin"] is not None and Km["smin"] < 0:
        raise Refuse("(H0) exponent condition s >= b+2 violated (L too small)")
    k, C, q, beta = Km["kappa"], Km["C"], Km["q"], Km["beta"]
    return C * (1 + k + k * k) + k ** 3 * 2 * q * q * (N - 4 + beta) * (N - 5 + beta)


def certify(D, E, lam, N, L=None, prec=1024, tamper_U=None, out=print, mu=None, tamper_Dd=None, order2=True,
            h2="direct", require_sign=True):
    """Checks the hypotheses of Theorem 1 of the paper.  Returns a dict with the enclosure of K (and
    of S_infinity when mu is given); raises Refuse if a hypothesis is not verified or if zero is not
    excluded by the Theorem 1 enclosure.  With order2, the extra hypotheses of Theorem 2 are tested
    as well and, if they hold, the second-order enclosure is reported (it never changes the verdict).
    h2 = "direct": (H2) is checked on the computed delta_N.  h2 = "derived": (H2) is obtained from
    the lemma '(H2) from (H1)' (D0 <= Ddelta), which uses (H1) only; this is the form used for parameter intervals.
    require_sign = False (used by continuity.py only): do not refuse when zero is not excluded."""
    ctx.prec = prec
    t0 = time.time()
    if h2 not in ("direct", "derived"):
        raise Refuse("h2 must be 'direct' or 'derived'")
    if L is None:
        L = (N - 2) // 4 if h2 == "direct" else (N - 5) // 4
    D20, E20, E11 = D[(2, 0)], E[(2, 0)], E[(1, 1)]
    # ---------------- (H0) structural hypotheses
    if not (L >= 3 and N >= 4 * L + 2):
        raise Refuse("(H0) needs L >= 3 and N >= 4L + 2 (got N=%d, L=%d)" % (N, L))
    if not (abs(lam) > 0 and abs(D20) > 0):
        raise Refuse("(H0) lam != 0 and D20 != 0 not verified")
    c = series_coeffs(D, E, lam, N)
    t1 = time.time()
    q = D20 / lam
    aq = abs(q)
    A3 = D[(3, 0)] + D[(1, 1)] * c[2]
    beta = (lam * A3 - D20 * E11) / (D20 * D20)
    if not (L + beta > 0):
        raise Refuse("(H0) L + beta > 0 not verified")
    out("  q = %s   beta = %s   A3/D20 = %s   c_2 = %s" % (q.str(15), beta.str(15), (A3 / D20).str(10), c[2].str(10)))
    # weights w_i = |q|^i Gamma(i+beta), i >= L, and t_i, u_i
    w = {}
    w[L] = aq ** L * (beta + L).gamma()
    for i in range(L + 1, N + 1):
        w[i] = w[i - 1] * aq * (i - 1 + beta)
    sgn = 1 if q > 0 else (-1 if q < 0 else None)
    if sgn is None:
        raise Refuse("sign of q undetermined")

    def t(i):
        v = c[i] / w[i]
        return v if (sgn > 0 or i % 2 == 0) else -v

    u = {i: abs(c[i]) / w[i] for i in range(L + 1, N + 1)}
    umax = arb(0)
    for i in range(L + 1, N + 1):
        if not u[i].is_finite():
            raise Refuse("non-finite ball at index %d (raise --prec, or narrow the parameter interval)" % i)
        umax = umax.max(_up(u[i]))
    umax = _up(umax)
    tN = t(N)
    deltaN = c[N] - q * (N - 1 + beta) * c[N - 1]
    out("  N = %d  L = %d  prec = %d   t_N = %s   max_{L<i<=N} u_i <= %s   rel. radius of c_N: %s"
        % (N, L, prec, tN.str(20), umax.str(12, radius=False), (c[N].rad() / abs(c[N])).str(3, radius=False)))
    # ---------------- choice of U and Ddelta (any choice is legitimate: the checks below decide)
    U = _up(umax * (1 + arb(2) ** -40))
    if not (U > 0):
        raise Refuse("U > 0 not verified: c_i = 0 (or unresolved) for all L < i <= N, so K = 0 cannot be excluded")
    Dd = None
    for _ in range(60):
        K_ = lemma_constants(D, E, lam, c, N, L, U)
        if not (K_["kappa"] < 1):
            raise Refuse("kappa < 1 not verified: N too small")
        dN = abs(deltaN) / (U * w[N - 2]) if h2 == "direct" else derived_D0(D, E, lam, c, N, L, U)
        Dd = _up(dN.max(K_["C"] / (1 - K_["kappa"])) * (1 + arb(2) ** -40))
        eta = Dd / (aq * aq * (N - 1 + beta))
        if not (eta < 1):
            raise Refuse("Ddelta/(q^2 (N-1+beta)) < 1 not verified (value %s): N too small for the "
                         "induction to close" % eta.str(6))
        need = _up(umax.max(u[N] / (1 - eta)) * (1 + arb(2) ** -40))
        if need <= U:
            break
        U = need
    else:
        raise Refuse("no admissible U found")
    if tamper_U is not None:
        U = _up(U * arb(str(tamper_U)))
        out("  !! negative control: U multiplied by %s after selection" % tamper_U)
    if tamper_Dd is not None:
        Dd = _up(Dd * arb(str(tamper_Dd)))
        out("  !! negative control: Ddelta multiplied by %s after selection" % tamper_Dd)
    K_ = lemma_constants(D, E, lam, c, N, L, U)
    # ---------------- final verification of (H0)-(H4) with the fixed exact numbers U, Dd
    checks = []
    if K_["smin"] is not None and K_["smin"] < 0:      # smin is None when F, G have no term of degree >= 2 in y
        raise Refuse("(H0) exponent condition s >= b+2 violated (L too small)")
    bad = [i for i in range(L + 1, N + 1) if not (abs(c[i]) <= U * w[i])]
    checks.append(("(H1) |c_i| <= U w_i for L < i <= N", len(bad) == 0,
                   "max u_i <= %s, U = %s%s" % (umax.str(12, radius=False), U.str(12, radius=False),
                                                "" if not bad else "  FAILS at %d indices, first i=%d" % (len(bad), bad[0]))))
    if h2 == "direct":
        dN = abs(deltaN) / (U * w[N - 2])
        checks.append(("(H2) |delta_N| <= Ddelta U w_(N-2)", bool(abs(deltaN) <= Dd * U * w[N - 2]),
                       "|delta_N|/(U w_(N-2)) = %s, Ddelta = %s" % (dN.str(10, radius=False), Dd.str(10, radius=False))))
    else:
        D0 = derived_D0(D, E, lam, c, N, L, U)
        checks.append(("(H2) from (H1): D0 <= Ddelta", bool(D0 <= Dd),
                       "D0 <= %s, Ddelta = %s" % (D0.upper().str(10, radius=False), Dd.str(10, radius=False))))
    lhs3 = K_["kappa"] * Dd + K_["C"]
    checks.append(("(H3) kappa Ddelta + C <= Ddelta", bool(lhs3 <= Dd),
                   "kappa = %s, C = %s = |gamma| %s + sigma/|lam| %s + eps_NL/|lam| %s"
                   % (K_["kappa"].str(6, radius=False), K_["C"].str(10, radius=False),
                      abs(K_["gamma"]).str(8, radius=False), (K_["sig_sum"] / abs(lam)).str(8, radius=False),
                      (K_["eps"] / abs(lam)).str(3, radius=False))))
    eta = Dd / (aq * aq * (N - 1 + beta))
    lhs4 = u[N] + eta * U
    checks.append(("(H4) u_N + Ddelta U/(q^2 (N-1+beta)) <= U", bool(lhs4 <= U),
                   "u_N = %s, eta = Ddelta/(q^2 (N-1+beta)) = %s" % (u[N].str(12, radius=False), eta.str(8, radius=False))))
    for name, ok, detail in checks:
        out("  %-48s %s   [%s]" % (name, "VERIFIED" if ok else "NOT VERIFIED", detail))
    failed = [name for name, ok, _ in checks if not ok]
    if failed:
        raise Refuse("hypothesis not verified: " + "; ".join(failed))
    # ---------------- conclusion
    err = _up(eta * U)
    Kb = tN + err * arb(0, 1)
    rho = Dd / (aq * aq)
    out("  proved: |K - t_N| <= Ddelta U/(q^2 (N-1+beta)) = %s   (rho := Ddelta/q^2 = %s; relative: %s)"
        % (err.str(8, radius=False), rho.str(8, radius=False), (err / abs(tN)).str(4, radius=False)))
    out("  K in [%s, %s]" % ((tN - err).lower().str(15, radius=False), (tN + err).upper().str(15, radius=False)))
    res = dict(K=Kb, tN=tN, err=err, U=U, Dd=Dd, rho=rho, beta=beta, q=q, c=c, w=w, N=N, L=L, consts=K_,
               time_series=t1 - t0, time_total=time.time() - t0)
    fac = None
    if mu is not None:
        fac = -(mu * mu / (D20 * E20)) * q ** 3
        Sb = fac * Kb
        res["S"] = Sb
        res["factor"] = fac
        out("  factor -(mu+^2/(D20 E20)) q^3 = %s   (mu+ = %s)" % (fac.str(15), mu.str(15)))
        out("  S_infinity in [%s, %s]" % (Sb.lower().str(15, radius=False), Sb.upper().str(15, radius=False)))
    # ---------------- second-order refinement: Theorem 2 of the paper
    res["K2"] = None
    if order2:
        try:
            if not (L >= 4):
                raise Refuse("(H0') L >= 4 not satisfied")
            deltaN1 = c[N - 1] - q * (N - 2 + beta) * c[N - 2]
            if not (abs(deltaN1) <= Dd * U * w[N - 3]):
                raise Refuse("(H2') |delta_(N-1)| <= Ddelta U w_(N-3) not verified")
            sig2, eps2, smin2 = K_["tail_sums"](3)
            if smin2 is not None and smin2 < 0:
                raise Refuse("(H0') exponent condition s >= b+3 violated")
            A4, B3 = K_["A4"], K_["B3"]
            gp = K_["gamma"] + A4 / (lam * q)                      # gamma'
            g = gp / (aq * aq)
            C2 = (abs(A3 / D20) * Dd + abs(A4 / (lam * q)) * Dd / (aq * (N - 3 + beta))
                  + abs(B3 - beta * A4) / abs(lam) + (sig2 + eps2) / abs(lam))
            Rbar = _up((abs(g) * Dd / (aq * aq) + C2 / aq ** 3) * U / (2 * (N - 1 + beta) * (N - 2 + beta)))
            den = 1 - g / (N - 1 + beta)
            if not (den > 0 or den < 0):
                raise Refuse("(H5) 1 - g/(N-1+beta) != 0 not verified")
            K2 = (tN + Rbar * arb(0, 1)) / den
            if not K2.overlaps(Kb):
                raise RuntimeError("internal inconsistency: the enclosures of Theorems 1 and 2 are disjoint")
            res.update(K2=K2, g=g, gamma_prime=gp, C2=C2, Rbar=Rbar)
            out("  (H0'),(H2'),(H5) VERIFIED   [g = (gamma + A_4/(lam q))/q^2 = %s, C2 = %s]"
                % (g.str(10, radius=False), C2.str(8, radius=False)))
            out("  proved (Theorem 2): |K (1 - g/(N-1+beta)) - t_N| <= %s" % Rbar.str(8, radius=False))
            out("  K in [%s, %s]   (second order; relative half-width %s)"
                % (K2.lower().str(18, radius=False), K2.upper().str(18, radius=False),
                   (K2.rad() / abs(K2)).str(3, radius=False)))
            if fac is not None:
                S2 = fac * K2
                res["S2"] = S2
                out("  S_infinity in [%s, %s]   (second order)"
                    % (S2.lower().str(18, radius=False), S2.upper().str(18, radius=False)))
        except Refuse as ex:
            out("  second-order refinement (Theorem 2) not available: %s" % ex)
    if Kb > 0:
        res["sign"] = +1
    elif Kb < 0:
        res["sign"] = -1
    elif require_sign:
        raise Refuse("all hypotheses verified, but the enclosure of K does not exclude zero")
    else:
        res["sign"] = 0
        out("  zero is not excluded on this parameter set (not required in this mode)")
        return res
    out("  ZERO EXCLUDED: sign(K) = %+d%s" % (res["sign"], "" if mu is None else
                                             ",  sign(S_infinity) = %+d" % (1 if res["S"] > 0 else -1)))
    return res


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--d", type=int)
    ap.add_argument("--l", type=str, help="rational, e.g. 1/10")
    ap.add_argument("--coeffs", type=str, help="JSON file of coefficients (instead of --d/--l)")
    ap.add_argument("--N", type=int, default=1000)
    ap.add_argument("--L", type=int, default=None)
    ap.add_argument("--prec", type=int, default=1024)
    ap.add_argument("--tamper-U", type=str, default=None)
    ap.add_argument("--tamper-Dd", type=str, default=None)
    ap.add_argument("--no-order2", action="store_true", help="skip the Theorem 2 refinement")
    ap.add_argument("--h2", type=str, default="direct", help="'direct' (default) or 'derived' (lemma (H2) from (H1))")
    a = ap.parse_args(argv)
    ctx.prec = a.prec
    try:
        if a.coeffs:
            D, E, lam, mu = load_coeffs(a.coeffs)
            print("=== coefficients from %s" % a.coeffs.replace("\\", "/").rsplit("/", 1)[-1])
        elif a.d is not None and a.l is not None:
            Dq, Eq, lamq, muq, info = build_coeffs(a.d, Fraction(a.l))
            D = {k: v.to_arb() for k, v in Dq.items()}
            E = {k: v.to_arb() for k, v in Eq.items()}
            lam, mu = lamq.to_arb(), muq.to_arb()
            print("=== d = %d, l = %s   (exact coefficients in Q(sqrt %d); linear part exactly diag(0, lam))"
                  % (a.d, a.l, a.d))
            print("  r* = %.12f  P2 = (sigma2, w2) = (%.12f, %.12f)  c+ = %.12f  c- = %.12f"
                  % (info["r*"], info["sigma2"], info["w2"], info["c+"], info["c-"]))
            print("  exact agreement with the closed forms of the source paper: lam (F.3) %s, mu+ (F.4) %s, c+ = l %s, c- (F.6) %s"
                  % (info["lam==F3"], info["mu==F4"], info["c+==l"], info["c-==F6"]))
            print("  lam = %s   mu+ = %s" % (lam.str(15), mu.str(15)))
            print("  D: " + "  ".join("D%d%d=%s" % (k[0], k[1], D[k].str(10, radius=False)) for k in KEYS))
            print("  E: " + "  ".join("E%d%d=%s" % (k[0], k[1], E[k].str(10, radius=False)) for k in KEYS))
        else:
            raise Refuse("give --d and --l, or --coeffs")
        res = certify(D, E, lam, a.N, L=a.L, prec=a.prec, tamper_U=a.tamper_U, mu=mu, tamper_Dd=a.tamper_Dd, order2=not a.no_order2,
                      h2=a.h2)
        print("  time: series %.1f s, total %.1f s" % (res["time_series"], res["time_total"]))
        print("RESULT: CERTIFIED")
        return 0
    except Refuse as ex:
        print("RESULT: REFUSED -- %s" % ex)
        return 1


if __name__ == "__main__":
    sys.exit(main())
