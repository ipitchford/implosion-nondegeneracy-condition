# Independent implementation, written from the text of the proofs only (the code of certify.py was not read).
# Library: exact Q(sqrt d) arithmetic, field construction, recursion (R), head polynomials (head/tail split),
# constants of Lemmas 5.1/5.2/6.4/8.1, hypotheses (H0)-(H4),(H0'),(H2'),(H5) as ball inequalities.
import sys
from fractions import Fraction
import flint
from flint import arb, fmpq, arb_poly


class Refuse(Exception):
    pass


# ---------------------------------------------------------------- exact numbers a + b*sqrt(d)
class QS:
    __slots__ = ("a", "b", "d")

    def __init__(s, a, b=0, d=None):
        s.a = Fraction(a); s.b = Fraction(b); s.d = d

    def _c(s, o):
        return o if isinstance(o, QS) else QS(o, 0, s.d)

    def __add__(s, o):
        o = s._c(o); return QS(s.a + o.a, s.b + o.b, s.d)
    __radd__ = __add__

    def __neg__(s):
        return QS(-s.a, -s.b, s.d)

    def __sub__(s, o):
        o = s._c(o); return QS(s.a - o.a, s.b - o.b, s.d)

    def __rsub__(s, o):
        return s._c(o) - s

    def __mul__(s, o):
        o = s._c(o); return QS(s.a * o.a + s.d * s.b * o.b, s.a * o.b + s.b * o.a, s.d)
    __rmul__ = __mul__

    def inv(s):
        n = s.a * s.a - s.d * s.b * s.b
        if n == 0:
            raise Refuse("QS division by zero (or square d with b != 0)")
        return QS(s.a / n, -s.b / n, s.d)

    def __truediv__(s, o):
        return s * s._c(o).inv()

    def __rtruediv__(s, o):
        return s._c(o) * s.inv()

    def is_zero(s):
        return s.a == 0 and s.b == 0

    def to_arb(s):
        return arb(fmpq(s.a.numerator, s.a.denominator)) + arb(fmpq(s.b.numerator, s.b.denominator)) * arb(s.d).sqrt()


def to_arb(v):
    if isinstance(v, arb):
        return v
    if isinstance(v, QS):
        return v.to_arb()
    v = Fraction(v)
    return arb(fmpq(v.numerator, v.denominator))


def exact_zero(v):
    if isinstance(v, QS):
        return v.is_zero()
    if isinstance(v, arb):
        return bool(v.mid() == 0) and bool(v.rad() == 0)
    return v == 0


# ---------------------------------------------------------------- bivariate polynomials as dicts
def padd(p, q):
    r = dict(p)
    for k, v in q.items():
        r[k] = r[k] + v if k in r else v
    return r


def pscale(p, c):
    return {k: v * c for k, v in p.items()}


def pmul(p, q):
    r = {}
    for (i, j), u in p.items():
        for (k, l), v in q.items():
            key = (i + k, j + l); t = u * v
            r[key] = r[key] + t if key in r else t
    return r


def deltas(w, sg, d, l, r, we, one):
    """Delta_1, Delta_2 of (1.10) as polynomials, w and sg being polynomials (dicts)."""
    cst = lambda c: {(0, 0): c}
    sg2 = pmul(sg, sg)
    D1 = padd(pmul(pmul(w, padd(w, cst(-one))), padd(w, cst(-r))),
              pscale(pmul(padd(w, cst(-we)), sg2), -one * d))
    inner = padd(padd(padd(pscale(pmul(w, w), l + d - one), pscale(w, -(l + d + l * r - r))), cst(l * r)),
                 pscale(sg2, -l))
    D2 = pscale(pmul(sg, inner), one / l)
    return D1, D2


NAMES = ["20", "11", "02", "30", "21", "12", "03"]


def build_field(d, l, s, one, exact):
    """d integer, l and s=sqrt(d) and one of the working type. Returns dict lam, Dij, Eij (+ extras)."""
    r = (l + d) / (l + s)
    sig2 = s / (l + s); w2 = one - sig2; we = l * (r - one) / d
    D1, D2 = deltas({(0, 0): w2, (1, 0): one}, {(0, 0): sig2, (0, 1): one}, d, l, r, we, one)
    z = one - one
    g = lambda P, k: P.get(k, z)
    c1, c3, c2, c4 = g(D1, (1, 0)), g(D1, (0, 1)), g(D2, (1, 0)), g(D2, (0, 1))
    lam = c1 + c4
    cp = c1 / c2; cm = -c4 / c2
    X1, X2 = deltas({(0, 0): w2, (1, 0): cm, (0, 1): cp}, {(0, 0): sig2, (1, 0): one, (0, 1): one}, d, l, r, we, one)
    den = cp - cm
    Fx = pscale(padd(pscale(X2, cp), pscale(X1, -one)), one / den)
    Fy = pscale(padd(X1, pscale(X2, -cm)), one / den)
    info = {}
    if exact:
        chk = {"Delta1(P2)": g(D1, (0, 0)), "Delta2(P2)": g(D2, (0, 0)), "det": c1 * c4 - c2 * c3,
               "Fx const": g(Fx, (0, 0)), "Fx x": g(Fx, (1, 0)), "Fx y": g(Fx, (0, 1)),
               "Fy const": g(Fy, (0, 0)), "Fy x": g(Fy, (1, 0)), "Fy y - lam": g(Fy, (0, 1)) - lam}
        for k, v in chk.items():
            if not exact_zero(v):
                raise Refuse("exact normal-form check failed: " + k)
        for P in (Fx, Fy):
            for (i, j), v in P.items():
                if i + j > 3 and not exact_zero(v):
                    raise Refuse("degree > 3 term present")
        if exact_zero(lam) or exact_zero(c2):
            raise Refuse("lam or c2 is zero")
        info["exact_checks"] = "P2 equilibrium, det=0, no constant term, linear part diag(0,lam): all exact zeros"
    co = {"lam": lam}
    for nm in NAMES:
        k = (int(nm[0]), int(nm[1]))
        co["D" + nm] = g(Fx, k); co["E" + nm] = g(Fy, k)
    info.update({"cp": cp, "cm": cm, "r": r, "sig2": sig2})
    return co, info


def field_exact(d, l):
    """(d, l) with l a Fraction: exact coefficients in Q(sqrt d)."""
    import math
    l = Fraction(l)
    rt = math.isqrt(d)
    if rt * rt == d:
        s = QS(rt, 0, d)
    else:
        s = QS(0, 1, d)
    return build_field(d, QS(l, 0, d), s, QS(1, 0, d), True)


def field_ball(d, lball):
    one = arb(1)
    return build_field(d, lball, arb(d).sqrt(), one, False)


# ---------------------------------------------------------------- recursion (R) of the paper
def series(co, N, zero):
    lam = co["lam"]
    D20, D11, D02, D30, D21, D12, D03 = (co["D" + k] for k in NAMES)
    E20, E11, E02, E30, E21, E12, E03 = (co["E" + k] for k in NAMES)
    need4 = not exact_zero(D03)
    need3 = need4 or not (exact_zero(D02) and exact_zero(D12) and exact_zero(E03))
    c = [zero] * (N + 1); h2 = [zero] * (N + 3); h3 = [zero] * (N + 3)
    for n in range(2, N + 1):
        acc = zero; i = 2
        while i < n - i:
            acc += c[i] * c[n - i]; i += 1
        acc = acc + acc
        if i == n - i:
            acc += c[i] * c[i]
        h2[n] = acc
        if need3:
            acc = zero
            for i in range(2, n - 2):
                acc += c[i] * h2[n + 1 - i]
            h3[n + 1] = acc
        h4 = zero
        if need4:
            acc = zero; i = 4
            while i < n + 1 - i:
                acc += h2[i] * h2[n + 1 - i]; i += 1
            acc = acc + acc
            if i == n + 1 - i:
                acc += h2[i] * h2[i]
            h4 = acc
        rhs = ((D20 * (n - 1) - E11) * c[n - 1] + (D30 * (n - 2) - E21) * c[n - 2]
               + (D11 * n / 2 - E02) * h2[n] + (D21 * (n - 1) / 2 - E12) * h2[n - 1]
               + D02 * (n + 1) / 3 * h3[n + 1] + (D12 * n / 3 - E03) * h3[n] + D03 * (n + 1) / 4 * h4)
        if n == 2:
            rhs = rhs - E20
        if n == 3:
            rhs = rhs - E30
        c[n] = rhs / lam
    return c


# ---------------------------------------------------------------- univariate polynomials (generic lists)
class GP:
    def __init__(s, a, zero):
        s.a = list(a); s.z = zero

    def __add__(s, o):
        n = max(len(s.a), len(o.a))
        return GP([(s.a[i] if i < len(s.a) else s.z) + (o.a[i] if i < len(o.a) else s.z) for i in range(n)], s.z)

    def __sub__(s, o):
        return s + o.scale(-1)

    def scale(s, k):
        return GP([v * k for v in s.a], s.z)

    def __mul__(s, o):
        if not s.a or not o.a:
            return GP([], s.z)
        r = [s.z] * (len(s.a) + len(o.a) - 1)
        for i, u in enumerate(s.a):
            if exact_zero(u):
                continue
            for j, v in enumerate(o.a):
                r[i + j] = r[i + j] + u * v
        return GP(r, s.z)

    def der(s):
        return GP([s.a[i] * i for i in range(1, len(s.a))], s.z)

    def coeffs(s, n):
        return [(s.a[i] if i < len(s.a) else s.z) for i in range(n)]


class AP:
    def __init__(s, a, zero=None):
        s.p = a if isinstance(a, arb_poly) else arb_poly(list(a))

    def __add__(s, o):
        return AP(s.p + o.p)

    def __sub__(s, o):
        return AP(s.p - o.p)

    def scale(s, k):
        return AP(s.p * k)

    def __mul__(s, o):
        return AP(s.p * o.p)

    def der(s):
        return AP(s.p.derivative())

    def coeffs(s, n):
        return [s.p[i] for i in range(n)]


def head(co, c, L, zero):
    """Polynomials of the head/tail split as coefficient lists: A (len 3L+1), B (3L), Pi1 (2L+1), Pi2 (2L), Pi3 (L+1), Pi4 (L)."""
    Pcls = AP if isinstance(zero, arb) else GP
    one = zero + 1
    mk = lambda lst: Pcls(lst, zero)
    D20, D11, D02, D30, D21, D12, D03 = (co["D" + k] for k in NAMES)
    E20, E11, E02, E30, E21, E12, E03 = (co["E" + k] for k in NAMES)
    p = mk([zero, zero] + [c[i] for i in range(2, L + 1)])
    dp = p.der(); p2 = p * p; p3 = p2 * p
    A = mk([zero, zero, D20, D30]) + mk([zero, D11, D21]) * p + mk([D02, D12]) * p2 + p3.scale(D03)
    F1 = mk([zero, D11, D21]) + (mk([D02, D12]) * p).scale(2) + p2.scale(D03 * 3)
    G1 = mk([zero, E11, E21]) + (mk([E02, E12]) * p).scale(2) + p2.scale(E03 * 3)
    F2 = mk([D02, D12]) + p.scale(D03 * 3)
    G2 = mk([E02, E12]) + p.scale(E03 * 3)
    B = dp * F1 - G1
    Pi2 = dp * F2 - G2
    Pi4 = dp.scale(D03) - mk([E03])
    return {"A": A.coeffs(3 * L + 1), "B": B.coeffs(3 * L), "Pi1": F1.coeffs(2 * L + 1), "Pi2": Pi2.coeffs(2 * L),
            "Pi3": F2.coeffs(L + 1), "Pi4": Pi4.coeffs(L), "Pi5": [D03 + zero],
            "over": {"A": A.coeffs(3 * L + 3)[3 * L + 1:], "B": B.coeffs(3 * L + 2)[3 * L:]}}


# ---------------------------------------------------------------- ball helpers
def lo(x):
    return x.lower()


def up(x):
    return x.upper()


def cert_le(a, b):
    """True only if a <= b for every point of the balls."""
    d = b - a
    if not d.is_finite():
        return False
    return bool(lo(d) >= 0)


def cert_lt(a, b):
    d = b - a
    if not d.is_finite():
        return False
    return bool(lo(d) > 0)


def ubmax(a, b):
    """an exact number >= max(a,b) for all points of the balls"""
    ua, ub = up(a), up(b)
    return ua if bool(ua >= ub) else ub


class Setup:
    """All N-independent data for one field: balls for coefficients, c_n, Gamma table."""

    def __init__(s, co, c, L):
        s.co = {k: to_arb(v) for k, v in co.items()}
        s.c = c                      # list of arb, index 0..Nmax
        s.L = L
        s.Nmax = len(c) - 1
        co = s.co
        s.lam = co["lam"]; s.D20 = co["D20"]
        for nm, v in (("lam", s.lam), ("D20", s.D20)):
            if v.contains(0) or not v.is_finite():
                raise Refuse("%s ball contains 0 or is not finite" % nm)
        s.q = s.D20 / s.lam
        s.aq = abs(s.q)
        s.A3 = co["D30"] + co["D11"] * c[2]
        s.beta = (s.lam * s.A3 - s.D20 * co["E11"]) / (s.D20 * s.D20)
        if not cert_lt(arb(0), s.beta + L):
            raise Refuse("(H0) L + beta > 0 not certified")
        s.hd = head(s.co, c, L, arb(0))
        s.absA = [abs(v) for v in s.hd["A"]]
        s.absB = [abs(v) for v in s.hd["B"]]
        # Gamma table G[m] = Gamma(m + beta), m = L+1 .. Nmax+2, by Gamma(z+1) = z Gamma(z)
        s.G = {}
        g = (s.beta + (L + 1)).gamma()
        s.G[L + 1] = g
        for m in range(L + 2, s.Nmax + 3):
            g = g * (s.beta + (m - 1)); s.G[m] = g
        # w_m = |q|^m Gamma(m+beta)
        s.w = {}
        wq = s.aq ** (L + 1)
        s.w[L + 1] = wq * s.G[L + 1]
        for m in range(L + 2, s.Nmax + 1):
            s.w[m] = s.w[m - 1] * s.aq * (s.beta + (m - 1))
        s.B2 = s.hd["B"][2]
        s.gamma = s.B2 / s.lam - (s.A3 / s.D20) * s.q * s.beta
        s.A4 = s.hd["A"][4]; s.B3 = s.hd["B"][3]

    def u(s, i):
        return abs(s.c[i]) / s.w[i]

    def t(s, i):
        v = s.c[i] / s.w[i]
        if cert_lt(s.q, arb(0)) and i % 2 == 1:
            v = -v
        elif not (cert_lt(arb(0), s.q) or cert_lt(s.q, arb(0))):
            raise Refuse("sign of q undetermined")
        return v

    def delta(s, n):
        return s.c[n] - s.q * (s.beta + (n - 1)) * s.c[n - 1]

    def tau(s, i, Nx):
        """upper bound for max(1, (Nx+1-i)/(Nx+1-i+beta))"""
        return ubmax(arb(1), arb(Nx + 1 - i) / (s.beta + (Nx + 1 - i)))

    def sigmas(s, Nx, shift):
        """shift=2: sum_{i=3}^{3L-1} sigma_i (lemma 'linear terms'), also returns sigma_3.
           shift=3: sum_{i=4}^{3L-1} sigma'_i (lemma 'second-order remainder')."""
        L = s.L; b = s.beta; aq = s.aq
        i0 = shift + 1
        tot = arb(0); first = None
        Pprev = arb(1)        # P_{i-1} for i = i0 (empty product)
        qpow = 1 / aq         # |q|^{shift-i} at i = i0
        for i in range(i0, 3 * L):
            Pi = Pprev * (b + (Nx + 1 - i))      # P_i = P_{i-1} * (Nx+1-i+beta)
            if not cert_lt(arb(0), b + (Nx + 1 - i)):
                raise Refuse("non-positive linear factor in P_i")
            term = qpow * (s.absA[i + 1] * s.tau(i, Nx) / Pprev + s.absB[i] / Pi)
            if first is None:
                first = term
            tot += term
            Pprev = Pi; qpow = qpow / aq
        return tot, first

    def eps_nl(s, Nx, U, shift):
        """shift=2: eps_NL of the lemma 'the remainder' with N -> Nx.  shift=3: eps'_NL of the lemma 'second-order remainder'."""
        L = s.L; b = s.beta; aq = s.aq
        wL1 = s.w[L + 1]
        tot = arb(0)
        fact = {2: 2, 3: 6, 4: 24}
        for (bb, e, key) in ((2, 1, "Pi1"), (2, 0, "Pi2"), (3, 1, "Pi3"), (3, 0, "Pi4"), (4, 1, "Pi5")):
            den_idx = Nx + 1 - shift - bb          # Gamma(Nx-1-b+beta) resp. Gamma(Nx-2-b+beta)
            if den_idx < L + 1:
                raise Refuse("Gamma argument out of table")
            taub = ubmax(arb(1), arb(Nx + 2) / (b + den_idx))
            if not cert_lt(arb(0), b + den_idx):
                raise Refuse("non-positive Gamma argument")
            pref = (U * wL1) ** (bb - 1) * taub ** bb / fact[bb] / s.G[den_idx]
            for j, pj in enumerate(s.hd[key]):
                sidx = j - e + (bb - 1) * (L + 1)
                m = Nx + 1 - sidx
                if m < L + 1:
                    raise Refuse("Gamma argument N+1-s out of range (s > 3L+2?)")
                tot += abs(pj) * pref * aq ** (shift - sidx) * s.G[m]
        return tot

    def kappa_C(s, Nx, U):
        kap = abs(s.A3) / (abs(s.D20) * s.aq * (s.beta + (Nx - 2)))
        sg, sg3 = s.sigmas(Nx, 2)
        eps = s.eps_nl(Nx, U, 2)
        C = abs(s.gamma) + (sg + eps) / abs(s.lam)
        return kap, C, {"sigma_sum": sg, "sigma3": sg3, "eps_NL": eps}


def certify(S, N, U=None, Dd=None, h2="computed", want_T2=True, log=print, inflate="1e-6"):
    """Checks (H0)-(H4) of Theorem 1 at N for the Setup S (head length S.L).
    U, Dd: exact arbs (zero radius) or None (then chosen here; the choice is afterwards tested).
    h2 = 'computed': (H2) from the ball of delta_N.  h2 = 'derived': D_0 <= D_delta (lemma '(H2) from (H1)'), needs N >= 4L+5.
    Raises Refuse on any hypothesis that is not certified. Returns dict of results."""
    L = S.L; b = S.beta
    if not (isinstance(N, int) and isinstance(L, int)):
        raise Refuse("N, L must be integers")
    if L < 3 or N < 4 * L + 2 or N > S.Nmax:
        raise Refuse("(H0) fails: need L >= 3, N >= 4L+2 (L=%d, N=%d)" % (L, N))
    if h2 == "derived" and N < 4 * L + 5:
        raise Refuse("the (H2)-from-(H1) lemma needs N >= 4L+5")
    if not cert_lt(arb(0), b + L):
        raise Refuse("(H0) L+beta>0 not certified")
    infl = 1 + arb(inflate)
    us = [S.u(i) for i in range(L + 1, N + 1)]
    for x in us:
        if not x.is_finite():
            raise Refuse("non-finite u_i")
    uN = us[-1]
    dN = abs(S.delta(N)); dN1 = abs(S.delta(N - 1))
    q2 = S.q * S.q
    chosen = Dd is None
    U_given = U
    if Dd is None:
        Umax = up(us[0])
        for x in us:
            Umax = ubmax(Umax, x)
        if U is None:
            U = up(Umax * infl)
            if not bool(U > 0):
                raise Refuse("all u_i are zero: choose U > 0 by hand")
        for it in range(6):
            kap, C, parts = S.kappa_C(N, U)
            if not cert_lt(kap, arb(1)):
                raise Refuse("kappa < 1 not certified: (H3) cannot hold")
            cands = [C / (1 - kap)]
            if h2 == "computed":
                cands.append(dN / (U * S.w[N - 2]))
                if want_T2:
                    cands.append(dN1 / (U * S.w[N - 3]))
            else:
                kapm, Cm, _ = S.kappa_C(N - 3, U)
                D0 = Cm * (1 + kapm + kapm * kapm) + kapm ** 3 * 2 * q2 * (b + (N - 4)) * (b + (N - 5))
                cands.append(D0)
            Dd_try = up(cands[0])
            for x in cands:
                Dd_try = ubmax(Dd_try, x)
            Dd_try = up(Dd_try * infl)
            eta = Dd_try / (q2 * (b + (N - 1)))
            if cert_le(uN + eta * U, U):
                Dd = Dd_try
                break
            if U_given is not None:
                raise Refuse("(H4) cannot be met with the given U")
            if not cert_lt(eta, arb(1)):
                raise Refuse("eta < 1 not certified: (H4) cannot hold at this N")
            U = up(ubmax(Umax, uN / (1 - eta)) * infl * infl)
        if Dd is None:
            raise Refuse("could not choose (U, D_delta) satisfying (H4)")
    if not (bool(U.rad() == 0) and bool(Dd.rad() == 0) and bool(U > 0) and bool(Dd >= 0)):
        raise Refuse("U, D_delta must be exact numbers with U > 0, D_delta >= 0")
    # ---- the tests proper
    for k, x in enumerate(us):
        if not cert_le(x, U):
            raise Refuse("(H1) fails or is undetermined at i=%d" % (L + 1 + k))
    kap, C, parts = S.kappa_C(N, U)
    if h2 == "computed":
        if not cert_le(dN, Dd * U * S.w[N - 2]):
            raise Refuse("(H2) fails or is undetermined")
    else:
        kapm, Cm, _ = S.kappa_C(N - 3, U)
        D0 = Cm * (1 + kapm + kapm * kapm) + kapm ** 3 * 2 * q2 * (b + (N - 4)) * (b + (N - 5))
        if not cert_le(D0, Dd):
            raise Refuse("D_0 <= D_delta ((H2) from (H1)) fails or is undetermined")
    if not cert_le(kap * Dd + C, Dd):
        raise Refuse("(H3) fails or is undetermined")
    e = Dd * U / (q2 * (b + (N - 1)))
    if not cert_le(uN + e, U):
        raise Refuse("(H4) fails or is undetermined")
    tN = S.t(N)
    K1 = (lo(tN - e), up(tN + e))
    res = {"N": N, "L": L, "U": U, "Dd": Dd, "kappa": kap, "C": C, "e": e, "tN": tN, "K1": K1, "parts": parts,
           "rho": Dd / q2, "gamma": S.gamma, "beta": b, "q": S.q, "h2": h2, "chosen": chosen}
    if h2 == "derived":
        res["D0"] = D0
    # ---- Theorem 2
    res["T2"] = None
    if want_T2 and h2 == "computed":
        ok = True; why = ""
        if L < 4:
            ok = False; why = "(H0') L >= 4 fails"
        elif not cert_le(dN1, Dd * U * S.w[N - 3]):
            ok = False; why = "(H2') not certified"
        if ok:
            aL = S.A4 / (S.lam * S.q)
            gp = S.gamma + aL
            g = gp / q2
            sgp, _ = S.sigmas(N, 3)
            epsp = S.eps_nl(N, U, 3)
            C2 = (abs(S.A3 / S.D20) * Dd + abs(aL) * Dd / (S.aq * (b + (N - 3))) + abs(S.B3 - b * S.A4) / abs(S.lam)
                  + (sgp + epsp) / abs(S.lam))
            Rbar = (abs(g) * Dd / q2 + C2 / S.aq ** 3) * U / (2 * (b + (N - 1)) * (b + (N - 2)))
            fac = 1 - g / (b + (N - 1))
            if fac.contains(0) or not fac.is_finite():
                ok = False; why = "(H5) not certified"
            else:
                Kb = (tN + Rbar * arb("0 +/- 1")) / fac
                res["T2"] = {"g": g, "gp": gp, "C2": C2, "Rbar": Rbar, "K2": (lo(Kb), up(Kb)), "fac": fac}
                if bool(lo(Kb) > K1[1]) or bool(up(Kb) < K1[0]):
                    raise Refuse("Theorem 1 and Theorem 2 enclosures are disjoint: something is wrong")
        if not ok:
            res["T2_why"] = why
    return res


def f(x, n=18):
    """short decimal string of an arb"""
    return x.str(n, radius=False) if isinstance(x, arb) else str(x)
