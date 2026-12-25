#!/usr/bin/env python
"""dict_check.py -- machine checks for the relation theorem (S_infinity = Lambda K) of the accompanying paper.

Paper: Merle, Raphael, Rodnianski, Szeftel, arXiv:1912.10998v1.  Every formula of the paper used here was
read from a page image of the arXiv PDF; the page is quoted next to each formula.

Parts
  A  generic symbols (sympy): the identities of the proof, for arbitrary coefficients D_ij, E_ij, lam, mu.
  B  symbolic in (s = sqrt(d), l): the system (1.9)-(1.11) at r = r*, P2; printed formulas of Appendix F
     against the derivation.
  C  the nine cases, exact in Q(sqrt d): sign conditions, beta = nu, a*w_o*q = 1, the factor.
  D  the nine cases, ball arithmetic: the paper's recursion (5.16) for theta_k against the invariant curve.

No assert statements.  Each check prints PASS or FAIL; any FAIL makes the exit status 1.
A check named "control" is a negative control: it PASSES when the tested expression is NOT zero.

usage: dict_check.py [--part A,B,C,D] [--K 450] [--prec 1600] [--cases 0,1,...] [--k-dir DIR]

--k-dir: folder holding certify_N12000_d*_l*.out (default: ../expected/full next to this script); check D5
reads the certified K enclosures from those files.
"""
import sys
import time
import argparse
from fractions import Fraction

import sympy as sp

FAILS = []
NCHECK = [0]
KDIR = [None]


def check(name, ok, detail=""):
    NCHECK[0] += 1
    tag = "PASS" if ok else "FAIL"
    print(f"  [{tag}] {name}" + (f"   {detail}" if detail else ""))
    sys.stdout.flush()
    if not ok:
        FAILS.append(name)


def is_zero(expr):
    """exact zero test for a rational expression in symbols: numerator expands to 0."""
    num, _ = sp.fraction(sp.together(expr))
    return sp.expand(num) == 0


# ---------------------------------------------------------------------------------------------------
# The limiting problem (5.4) (page 49) with the polynomials of (G.3), (G.4), (G.5) at b = 0 (page 161).
# sgn = -1: M12 = -Et03 x^2, the form given by (4.35) (page 46).  sgn = +1: M12 = +Et03 x^2 as printed
# in (G.5) and in the display after (4.39) (page 47).
# Returns LHS - RHS of (5.4).
# ---------------------------------------------------------------------------------------------------
def tilde_polys(Dt, Et, x, sgn):
    H10 = -(Et['11'] + Et['30']) + (Et['02'] + Et['21']) * x - Et['12'] * x**2 + Et['03'] * x**3
    H20 = (Dt['11'] + Dt['30']) * x - (Dt['02'] + Dt['21']) * x**2 + Dt['12'] * x**3 - Dt['03'] * x**4
    G1 = Et['11'] * x - (2 * Et['02'] + Et['21']) * x**2 + 2 * Et['12'] * x**3 - 3 * Et['03'] * x**4
    G2 = -Dt['11'] * x + (2 * Dt['02'] + Dt['21']) * x**2 - 2 * Dt['12'] * x**3 + 3 * Dt['03'] * x**4
    M11 = -Et['02'] * x + Et['12'] * x**2 - 3 * Et['03'] * x**3
    M12 = sgn * Et['03'] * x**2
    M21 = Dt['02'] * x - Dt['12'] * x**2 + 3 * Dt['03'] * x**3
    M22 = Dt['03'] * x**2
    return H10, H20, G1, G2, M11, M12, M21, M22


def limit_eq(Dt, Et, a, x, P, P1, sgn):
    H10, H20, G1, G2, M11, M12, M21, M22 = tilde_polys(Dt, Et, x, sgn)
    NL10 = -x * M11 * P**2 + x**2 * M12 * P**3
    NL20 = -x * M21 * P**2 + x**2 * M22 * P**3
    A = 1 + H20 + G2 * P + NL20
    lhs = A * (-x**2) * P1 + (-2 * x * A - a * (1 + G1) + 2 * x * G2) * P
    rhs = x * (a * H10 - 2 * (1 + H20)) + a * NL10 - 2 * x * NL20      # = x[aH10 - 2(1+H20) + a NL10/x - 2 NL20]
    return lhs - rhs


IJ = ['20', '11', '02', '30', '21', '12', '03']


def part_A():
    print("=== Part A: generic symbols (arbitrary D_ij, E_ij; lam = lambda_-, mu = mu_+, |lam| = -lam, |mu| = -mu)")
    D = {k: sp.Symbol('D' + k) for k in IJ}
    E = {k: sp.Symbol('E' + k) for k in IJ}
    lam, mu, x, P, P1 = sp.symbols('lam mu x P P1')
    amu, alam = -mu, -lam
    a = alam / amu                                   # (5.2), page 49: a = gamma b = |lambda_-|/|mu_+|
    wo = mu / D['20']                                # (4.16), page 41: (c+ - c-) mu+ / dt20
    pso = -E['20'] * mu / (D['20'] * lam)            # (4.16): -et20 mu+ / (dt20 lambda_-)
    q = D['20'] / lam
    c2 = -E['20'] / lam
    A3 = D['30'] + D['11'] * c2
    beta = (lam * A3 - D['20'] * E['11']) / D['20']**2
    # (G.1), page 161, with dt_ij/(c+ - c-) = D_ij, et_ij/(c+ - c-) = E_ij
    Dt = {'20': D['20'] * wo / amu, '11': D['11'] * pso * wo / amu, '02': D['02'] * pso**2 * wo / amu,
          '30': D['30'] * wo**2 / amu, '21': D['21'] * pso * wo**2 / amu, '12': D['12'] * pso**2 * wo**2 / amu,
          '03': D['03'] * pso**3 * wo**2 / amu}
    Et = {'20': E['20'] * wo / (alam * pso), '11': E['11'] * wo / alam, '02': E['02'] * pso * wo / alam,
          '30': E['30'] * wo**2 / (alam * pso), '21': E['21'] * wo**2 / alam, '12': E['12'] * pso * wo**2 / alam,
          '03': E['03'] * pso**2 * wo**2 / alam}
    nu = -a * (Dt['11'] + Dt['30'] - Et['11'])       # (5.2)
    check("A1  Dt20 = -1 and Et20 = 1 at b = 0", is_zero(Dt['20'] + 1) and is_zero(Et['20'] - 1))
    check("A2  beta = nu   (beta = (lam A3 - D20 E11)/D20^2, nu = -a(Dt11 + Dt30 - Et11))", is_zero(beta - nu))
    check("A3  a * w_o * q = 1", is_zero(a * wo * q - 1))
    Lam = -mu * D['20']**2 / (E['20'] * lam**2)
    check("A4  w_o^2 q^3 / psi_o = -mu D20^2/(E20 lam^2) =: Lambda", is_zero(wo**2 * q**3 / pso - Lam))
    check("A5  Lambda / a = -(mu^2/(D20 E20)) q^3", is_zero(Lam / a + mu**2 / (D['20'] * E['20']) * q**3))
    check("A6  c_2 = psi_o / w_o  (coefficient of x^2 in the change of variables)", is_zero(c2 - pso / wo))

    c3 = ((2 * D['20'] - E['11']) * c2 - E['30']) / lam          # recursion (1.2) at n = 3
    check("A6b theta_0 = Psi~_1 = c_3 w_o^2/psi_o = Et11 + Et30 + 2/a   [(H.1), page 162, prints Theta_0 = -Et11 - Et30 - 2/a]",
          is_zero(c3 * wo**2 / pso - (Et['11'] + Et['30'] + 2 / a)))
    # --- main identity: invariance equation of the curve  <=>  (5.4)
    Wt = -wo * x
    h = wo * pso * x**2 * (1 - P)
    dh = -pso * (2 * x * (1 - P) - x**2 * P1)        # dh/dWt = (dh/dx)/(dWt/dx)
    Ff = (D['20'] * Wt**2 + D['11'] * Wt * h + D['02'] * h**2 + D['30'] * Wt**3 + D['21'] * Wt**2 * h
          + D['12'] * Wt * h**2 + D['03'] * h**3)
    Gf = (E['20'] * Wt**2 + E['11'] * Wt * h + E['02'] * h**2 + E['30'] * Wt**3 + E['21'] * Wt**2 * h
          + E['12'] * Wt * h**2 + E['03'] * h**3)
    Inv = dh * Ff - lam * h - Gf
    EA = limit_eq(Dt, Et, a, x, P, P1, -1)
    EB = limit_eq(Dt, Et, a, x, P, P1, +1)
    kap = mu * wo * pso * x**2
    check("A7  h'F - lam h - G  =  -mu w_o psi_o x^2 * [LHS - RHS of (5.4)], M12 = -Et03 x^2  (identity in x, Psi, Psi')",
          is_zero(Inv + kap * EA))
    resB = sp.factor(sp.cancel(sp.together(Inv + kap * EB)))
    check("A7c control: the same with M12 = +Et03 x^2 as printed in (G.5) is NOT an identity", resB != 0,
          f"residual = {resB}")
    check("A7d the residual of A7c equals -mu w_o psi_o x^2 * (-2 a Et03 x^4 Psi^3)",
          is_zero(Inv + kap * EB - kap * (-2 * a * Et['03'] * x**4 * P**3)))
    # uniqueness of the formal solution of (5.4): coefficient structure
    pol = sp.Poly(sp.expand(sp.together(EA).as_numer_denom()[0]), x, P, P1)
    den = sp.together(EA).as_numer_denom()[1]
    check("A8  denominator of (5.4) after substitution is free of x, Psi, Psi'", not den.has(x) and not den.has(P) and not den.has(P1))
    # terms of x-degree 0: only -a*Psi
    deg0 = sp.cancel(sp.together(EA).subs(x, 0))
    check("A9  (5.4) at x = 0 reads -a Psi = 0", is_zero(deg0 + a * P), f"x^0 part = {sp.factor(deg0)}")
    # every monomial x^i Psi^j Psi'^k other than -a Psi has i >= 1, and i >= 2 if k >= 1
    okstruct = True
    for (i, j, k), _c in pol.terms():
        if (i, j, k) == (0, 1, 0):
            continue
        if i < 1 or (k >= 1 and i < 2) or k > 1:
            okstruct = False
    check("A10 in (5.4) every other monomial x^i Psi^j Psi'^k has i >= 1, k <= 1, and i >= 2 when k = 1 "
          "(so [x^m] determines Psi_m from Psi_1..Psi_{m-1})", okstruct)

    # --- conjugation of Lemma 5.3 (pages 50-52), free tilde symbols
    print("  -- conjugation (5.6)-(5.12), free symbols Dt_ij, Et_ij, a")
    Dts = {k: sp.Symbol('Dt' + k) for k in IJ}
    Ets = {k: sp.Symbol('Et' + k) for k in IJ}
    aa, T, T1, Mx = sp.symbols('a T T1 Mx')
    nus = -aa * (Dts['11'] + Dts['30'] - Ets['11'])
    H10, H20, G1, G2, M11, M12, M21, M22 = tilde_polys(Dts, Ets, x, -1)
    xi_printed = (aa / x**2 * (1 + Ets['11'] * x) * (1 / (1 + H20) - 1 + (Dts['11'] + Dts['30']) * x)
                  - aa * Ets['11'] * (Dts['11'] + Dts['30'])
                  + (aa * (G1 - Ets['11'] * x) - 2 * x * G2) / (x**2 * (1 + H20)))          # page 51
    xi_alt = (2 * x * (1 + H20) + aa * (1 + G1) - 2 * x * G2) / (x**2 * (1 + H20)) - aa / x**2 - (nus + 2) / x
    check("A11 xi as printed on page 51 = [2x(1+H20) + a(1+G1) - 2xG2]/(x^2(1+H20)) - a/x^2 - (nu+2)/x", is_zero(xi_printed - xi_alt))
    xinum = sp.cancel(sp.together(xi_printed * (1 + H20)))
    nn, dd = sp.fraction(xinum)
    check("A12 xi*(1+H20) is a polynomial in x (so xi is holomorphic where 1+H20 != 0, in particular at 0)", not dd.has(x),
          f"degree in x = {sp.Poly(nn, x).degree()}")
    xi0 = sp.cancel(xinum.subs(x, 0))
    xi0_formula = (aa * ((Dts['11'] + Dts['30'])**2 + Dts['02'] + Dts['21'] - Ets['11'] * (Dts['11'] + Dts['30'])
                         - 2 * Ets['02'] - Ets['21']) + 2 * Dts['11'])
    check("A13 xi(0) = a[(Dt11+Dt30)^2 + Dt02 + Dt21 - Et11(Dt11+Dt30) - 2Et02 - Et21] + 2 Dt11", is_zero(xi0 - xi0_formula))
    Pc = Mx * x * T
    P1c = Mx * (T + x * T1 - xi_printed * x * T)       # d/dx (M x Theta), M' = -xi M
    Econj = limit_eq(Dts, Ets, aa, x, Pc, P1c, -1)
    NL10 = -x * M11 * Pc**2 + x**2 * M12 * Pc**3
    NL20 = -x * M21 * Pc**2 + x**2 * M22 * Pc**3
    F0 = aa * H10 - 2 * (1 + H20)
    Fnl = aa * NL10 / x - 2 * NL20 + (G2 * Pc + NL20) * (2 * Pc + x * P1c)                 # page 51
    Gdef = -(F0 + Fnl) / (Mx * (1 + H20))
    check("A14 (5.4) with Psi = M x Theta  =  -x(1+H20) M [x^2 Theta' + (a + (nu+3)x) Theta - G],  G = -(F0+F)/(M(1+H20))",
          is_zero(Econj + x * (1 + H20) * Mx * (x**2 * T1 + (aa + (nus + 3) * x) * T - Gdef)))
    # g_0 and theta_0
    g0 = sp.cancel(sp.together(Gdef.subs(Mx, 1))).subs(x, 0)      # cancel the removable 1/x first
    check("A15 g_0 = G(0) = a(Et11 + Et30) + 2, so theta_0 = Et11 + Et30 + 2/a", is_zero(g0 - (aa * (Ets['11'] + Ets['30']) + 2)))
    # telescoping (5.16) -> (7.23)
    th0, th1, kk, G3 = sp.symbols('th0 th1 k G3')
    wk = aa**kk * th0 / G3
    wk1 = aa**(kk + 1) * th1 / ((nus + kk + 3) * G3)
    gk1 = (kk + nus + 3) * th0 + aa * th1
    check("A16 w_{k+1} + w_k = a^k g_{k+1}/Gamma(nu+k+4)  (from (5.16), (5.20); Gamma(z+1) = z Gamma(z))",
          sp.simplify(wk1 + wk - aa**kk * gk1 / ((nus + kk + 3) * G3)) == 0)

    # --- finite b: (3.16) -> (4.30) -> (4.34)/(4.36) -> (4.15)
    print("  -- finite b chain, pages 42-48 (free symbols)")
    b, u, Ph, Ps, Ps1, gam = sp.symbols('b u Ph Psi Psi1 gamma')
    cd, lm, mp, wos, pss = sp.symbols('cd lam_m mu_p w_o psi_o')     # cd = c+ - c-, lam_m = lambda_-, mu_p = mu_+
    dt = {k: sp.Symbol('dt' + k) for k in IJ}
    et = {k: sp.Symbol('et' + k) for k in IJ}
    amp, alm = -mp, -lm
    DT = {'20': dt['20'] * wos / (amp * cd), '11': dt['11'] * pss * wos / (amp * cd), '02': dt['02'] * pss**2 * wos / (amp * cd),
          '30': dt['30'] * wos**2 / (amp * cd), '21': dt['21'] * pss * wos**2 / (amp * cd),
          '12': dt['12'] * pss**2 * wos**2 / (amp * cd), '03': dt['03'] * pss**3 * wos**2 / (amp * cd)}
    ET = {'20': et['20'] * wos / (cd * alm * pss), '11': et['11'] * wos / (cd * alm), '02': et['02'] * pss * wos / (cd * alm),
          '30': et['30'] * wos**2 / (cd * alm * pss), '21': et['21'] * wos**2 / (cd * alm), '12': et['12'] * pss * wos**2 / (cd * alm),
          '03': et['03'] * pss**2 * wos**2 / (cd * alm)}
    phi = sp.Symbol('phi')

    def F1f(Ev, E20v, ph):      # page 44
        return ph - (E20v - b * Ev['11'] * ph + b**2 * Ev['02'] * ph**2) * u \
            - b * (-Ev['30'] + b * Ev['21'] * ph - b**2 * Ev['12'] * ph**2 + b**3 * Ev['03'] * ph**3) * u**2

    def F2f(Dv, absD20v, ph):   # page 44
        return 1 - (absD20v + b * Dv['11'] * ph - b**2 * Dv['02'] * ph**2) * u \
            - b * (Dv['30'] - b * Dv['21'] * ph + b**2 * Dv['12'] * ph**2 - b**3 * Dv['03'] * ph**3) * u**2

    Wt_b = -b * wos * u
    St_b = b**2 * wos * pss * u * phi
    G1p = cd * b * mp * Wt_b + (dt['20'] * Wt_b**2 + dt['11'] * Wt_b * St_b + dt['02'] * St_b**2 + dt['30'] * Wt_b**3
                                 + dt['21'] * Wt_b**2 * St_b + dt['12'] * Wt_b * St_b**2 + dt['03'] * St_b**3)
    G2p = cd * lm * St_b + (et['20'] * Wt_b**2 + et['11'] * Wt_b * St_b + et['02'] * St_b**2 + et['30'] * Wt_b**3
                            + et['21'] * Wt_b**2 * St_b + et['12'] * Wt_b * St_b**2 + et['03'] * St_b**3)
    check("A17 G1(Wt,St) = b^2 w_o (c+-c-) |mu+| u F2 in the variables (4.13)-(4.14), with (G.1), |Dt20| = -Dt20  [compare (4.31)]",
          is_zero(G1p - b**2 * wos * cd * amp * u * F2f(DT, -DT['20'], phi)))
    check("A18 G2(Wt,St) = -b^2 |lam-| psi_o w_o (c+-c-) u F1 in the variables (4.13)-(4.14), with (G.1)  [compare (4.31)]",
          is_zero(G2p + b**2 * alm * pss * wos * cd * u * F1f(ET, ET['20'], phi)))
    # (4.29) eliminates Et20 and |Dt20|
    E20c = 1 + b * (Ets['11'] + Ets['30']) - b**2 * (Ets['02'] + Ets['21']) + b**3 * Ets['12'] - b**4 * Ets['03']
    D20c = 1 - b * (Dts['11'] + Dts['30']) + b**2 * (Dts['02'] + Dts['21']) - b**3 * Dts['12'] + b**4 * Dts['03']
    xb = b * u
    H1b = (-(Ets['11'] + Ets['30']) + b * (Ets['02'] + Ets['21']) * (1 + u) - b**2 * Ets['12'] * (1 + u + u**2)
           + b**3 * Ets['03'] * (1 + u + u**2 + u**3))                                       # (4.35)
    H2b = (b * (Dts['11'] + Dts['30']) * u - b**2 * (Dts['02'] + Dts['21']) * u * (1 + u) + b**3 * Dts['12'] * u * (1 + u + u**2)
           - b**4 * Dts['03'] * u * (1 + u + u**2 + u**3))                                   # (4.37)
    _, _, G1x, G2x, M11x, M12m, M21x, M22x = tilde_polys(Dts, Ets, x, -1)
    G1b, G2b, M11b, M12b, M21b, M22b = [e.subs(x, xb) for e in (G1x, G2x, M11x, M12m, M21x, M22x)]

    def NL1f(sg, Phv):
        return b * M11b * Phv**2 + b**2 * (sg * Ets['03'] * xb**2) * Phv**3

    def NL2f(Phv):
        return b * M21b * Phv**2 + b**2 * M22b * Phv**3
    F1e = F1f(Ets, E20c, u + Ph)
    F2e = F2f(Dts, D20c, u + Ph)
    check("A19 (4.34): F1(u, u+Phi~) = u(1-u) b H1 + (1+G1(bu)) Phi~ + NL1 with M12 = -Et03 x^2  [the form of (4.35)]",
          is_zero(F1e - (u * (1 - u) * b * H1b + (1 + G1b) * Ph + NL1f(-1, Ph))))
    r19 = sp.factor(sp.expand(F1e - (u * (1 - u) * b * H1b + (1 + G1b) * Ph + NL1f(+1, Ph))))
    check("A19c control: with M12 = +Et03 x^2 [display after (4.39), (G.5)] the identity fails", r19 != 0, f"residual = {r19}")
    check("A20 (4.36): F2(u, u+Phi~) = (1-u)(1+H2) + G2(bu) Phi~ + NL2", is_zero(F2e - ((1 - u) * (1 + H2b) + G2b * Ph + NL2f(Ph))))
    # (4.15) with Phi~ = (1-u) Psi
    Phv = (1 - u) * Ps
    dPh = (1 - u) * Ps1 - Ps
    lhs_orbit = ((1 - u) * (1 + H2b) + G2b * Phv + NL2f(Phv)) * (u * (1 + dPh) + u + Phv) \
        - gam * (u * (1 - u) * b * H1b + (1 + G1b) * Phv + NL1f(-1, Phv))
    NLt1 = (b - xb) * M11b * Ps**2 + (b - xb)**2 * (-Ets['03'] * xb**2) * Ps**3
    NLt2 = (b - xb) * M21b * Ps**2 + (b - xb)**2 * M22b * Ps**3
    A415 = 1 + H2b + G2b * Ps + NLt2
    e415 = A415 * u * (1 - u) * Ps1 + ((1 - 2 * u) * A415 - gam * (1 + G1b) + 2 * u * G2b) * Ps \
        - u * (gam * b * H1b - 2 * (1 + H2b) + gam * b * NLt1 / xb - 2 * NLt2)
    check("A21 F2 (u phi' + phi) - gamma F1 = (1-u) * [LHS - RHS of (4.15)]  (phi = u + (1-u)Psi, signs of (4.35))",
          is_zero(lhs_orbit - (1 - u) * e415))
    # (5.1) and its b -> 0 form (5.4): substitute u = x/b, Psi' = b Psi~', gamma = a/b
    e51 = sp.together((b * e415).subs({u: x / b, Ps1: b * P1, Ps: P, gam: aa / b}))
    e51_0 = sp.cancel(e51).subs(b, 0)
    check("A22 b*(4.15) at u = x/b, gamma = a/b is polynomial in b and at b = 0 equals (5.4) with M12 = -Et03 x^2",
          is_zero(e51_0 - limit_eq(Dts, Ets, aa, x, P, P1, -1)))
    return


# ---------------------------------------------------------------------------------------------------
# Part B: symbolic in s = sqrt(d), l.
# ---------------------------------------------------------------------------------------------------
def part_B():
    print("=== Part B: symbolic in s = sqrt(d) and l; system (1.9)-(1.11) at r = r*, P2")
    s, l = sp.symbols('s l', positive=True)
    d = s**2
    r, w, sg, X, Y = sp.symbols('r w sigma X Y')
    we = l * (r - 1) / d                                                   # (1.11), page 5
    D1 = w * (w - 1) * (w - r) - d * (w - we) * sg**2                     # (1.10)
    D2 = (sg / l) * ((l + d - 1) * w**2 - w * (l + d + l * r - r) + l * r - l * sg**2)
    rs = (d + l) / (l + s)                                                 # (1.12)
    sig2 = s / (l + s)                                                     # (F.3), page 157
    w2 = 1 - sig2                                                          # page 22: w2 = 1 - sigma2
    at = {w: w2, sg: sig2, r: rs}
    Q = (d - 1) * w**2 - (l * (r - 1) + d - r) * w + l * (r - 1)
    check("B1  Delta1 = Delta2 = 0 at P2, r = r*", is_zero(D1.subs(at)) and is_zero(D2.subs(at)))
    check("B2  on the sonic line: Delta1(w, 1-w) = -(w-1) Q(w), Delta2(w, 1-w) = ((1-w)/l) Q(w); Q(w2, r*) = 0",
          is_zero(D1.subs(sg, 1 - w) + (w - 1) * Q) and is_zero(D2.subs(sg, 1 - w) - (1 - w) / l * Q) and is_zero(Q.subs(at)))
    wplus = s / (s + 1)
    check("B3  the other root of Q at r* is s/(s+1); w2 < s/(s+1) iff l < d  [s/(s+1) - w2 = (d-l)/((s+1)(l+s))]",
          is_zero(Q.subs({w: wplus, r: rs})) and is_zero(wplus - w2 - (d - l) / ((s + 1) * (l + s))))
    c1 = sp.diff(D1, w); c2 = sp.diff(D2, w); c3 = sp.diff(D1, sg); c4 = sp.diff(D2, sg)
    # (2.41), page 22
    c1p = 3 * w**2 - 2 * (r + 1) * w + r - d * sg**2
    c2p = sg / l * (2 * w * (l + d - 1) - (l + d + l * r - r))
    c3p = -2 * d * sg * w + 2 * l * (r - 1) * sg
    c4p = -2 * sg**2
    check("B4  (2.41): c1, c2, c3 are the partial derivatives; c4 = -2 sigma^2 + Delta2/sigma (equal at P2)",
          is_zero(c1 - c1p) and is_zero(c2 - c2p) and is_zero(c3 - c3p) and is_zero(c4 - c4p - D2 / sg))
    C1, C2, C3, C4 = [sp.cancel(e.subs(at)) for e in (c1, c2, c3, c4)]
    den = d * (s - 1) + l * (s + 1)
    F3 = {'c1': -s * den / (l + s)**2, 'c2': -s * den / (l * (l + s)**2), 'c3': -2 * l * d / (l + s)**2, 'c4': -2 * d / (l + s)**2}
    check("B5  (F.3): c1, c2, c3, c4 at r*", all(is_zero(a_ - b_) for a_, b_ in zip((C1, C2, C3, C4), (F3['c1'], F3['c2'], F3['c3'], F3['c4']))))
    check("B6  det A(P2) = c1 c4 - c2 c3 = 0 at r*; hence (c1-c4)^2 + 4 c2 c3 = (c1+c4)^2", is_zero(C1 * C4 - C2 * C3))
    lam = sp.cancel(C1 + C4)
    lamF = -(d * (d - s) + 2 * d + l * (d + s)) / (l + s)**2
    check("B7  lambda_- = c1 + c4 = -(d(d-s) + 2d + l(d+s))/(l+s)^2  (F.3)  [negative for d >= 1, l > 0]", is_zero(lam - lamF))
    cp = sp.cancel(C1 / C2)       # (2.44) with sqrt = |c1+c4| = -(c1+c4), |c2| = -c2
    cm = sp.cancel(-C4 / C2)
    cmF = -2 * l * s / den
    check("B8  c+ = c1/c2 = l,  c- = -c4/c2 = -2 l s/(d(s-1)+l(s+1))  (F.3), (F.6); (F.5) c- = -c3/c1",
          is_zero(cp - l) and is_zero(cm - cmF) and is_zero(cm + C3 / C1))
    check("B9  (2.45): c = (c1 c + c3)/(c2 c + c4) for c = c+;  c2 c- + c4 = 0 = lambda_+,  c2 c+ + c4 = lambda_-",
          is_zero(cp - (C1 * cp + C3) / (C2 * cp + C4)) and is_zero(C2 * cm + C4) and is_zero(C2 * cp + C4 - lam))
    check("B10 (F.3): 1 + c- = (s-1)(d-l)/(d(s-1)+l(s+1));  (F.7): 2 sigma2^2 l = c-(2 sigma2^2 + lambda_-)",
          is_zero(1 + cm - (s - 1) * (d - l) / den) and is_zero(2 * sig2**2 * l - cm * (2 * sig2**2 + lam)))
    cdiff = sp.cancel(cp - cm)
    check("B11 c+ - c- = l (d(s-1) + l(s+1) + 2s)/(d(s-1)+l(s+1))  [positive for d > 1]",
          is_zero(cdiff - l * (den + 2 * s) / den))
    # mu_+ by implicit differentiation along P2(r) = (1 - w_-(r), w_-(r))
    detw = (c1 * c4 - c2 * c3).subs(sg, 1 - w)
    wprime = -sp.diff(Q, r) / sp.diff(Q, w)
    ddet = (sp.diff(detw, r) + sp.diff(detw, w) * wprime).subs({w: w2, r: rs})
    muplus = sp.cancel(-ddet / lam)
    muF = -4 * d / (-d + s**3 + l + s * (2 + l))
    check("B12 mu_+ = -(d/dr)(det A(P2(r)))/lambda_- at r* equals (F.4): -4d/(-d + d^{3/2} + l + sqrt(d)(2+l))  [negative for d >= 1]",
          is_zero(muplus - muF))
    check("B12b dQ/dw at (w2, r*) = -(d - l)(s - 1)/(l + s)... nonzero for l != d  (P2 is a simple root)",
          is_zero(sp.diff(Q, w).subs({w: w2, r: rs}) + (d - l) * (s - 1) / (l + s)),
          f"dQ/dw = {sp.factor(sp.cancel(sp.diff(Q, w).subs({w: w2, r: rs})))}")

    # diagonalised polynomials
    Wv = cm * X + cp * Y
    Sv = X + Y
    sub = {w: w2 + Wv, sg: sig2 + Sv, r: rs}
    D1e = sp.expand(D1.subs(sub))
    D2e = sp.expand(D2.subs(sub))
    G1 = sp.Poly(sp.expand(-D1e + cp * D2e), X, Y)
    G2 = sp.Poly(sp.expand(D1e - cm * D2e), X, Y)

    def co(Pp, i, j):
        return sp.cancel(Pp.coeff_monomial(X**i * Y**j))
    lin_ok = all(is_zero(co(G1, i, j)) for (i, j) in [(0, 0), (1, 0), (0, 1)]) and is_zero(co(G2, 0, 0)) \
        and is_zero(co(G2, 1, 0)) and is_zero(co(G2, 0, 1) - cdiff * lam)
    check("B13 G1 = -Delta1 + c+ Delta2 has no constant and no linear term; G2 = Delta1 - c- Delta2 = (c+-c-) lambda_- St + O(2)   (3.17), (3.18)", lin_ok)
    check("B13b G1, G2 have total degree 3", G1.total_degree() == 3 and G2.total_degree() == 3)
    dtl = {k: co(G1, int(k[0]), int(k[1])) for k in IJ}
    etl = {k: co(G2, int(k[0]), int(k[1])) for k in IJ}
    # page 158 / 159 printed values
    d20F = -4 * l * d * (s - 1) * (d - l) * (d + l) / ((l + s) * den**2)
    cE20 = l**2 * (s - 1) - 2 * l * s * (1 + s)**2 + s**3 * (-2 + 5 * s - 3 * d)
    e20F = -l * (s - 1) * s * (1 + s) * (l + d) * cE20 / ((l + s) * den**3)
    check("B14 dt20 at r* = -4 l d (s-1)(d-l)(d+l)/((l+s)(d(s-1)+l(1+s))^2)  (page 159)  [negative for d > 1, 0 < l < d]",
          is_zero(dtl['20'] - d20F))
    check("B15 et20 at r* = -l(s-1)s(1+s)(l+d) E20cal/((l+s)(d(s-1)+l(1+s))^3)  (page 159)", is_zero(etl['20'] - e20F))
    check("B15b E20cal(0) = -3 d^{3/2}(s-1)(s-2/3) and dE20cal/dl = 2(s-1)(l - s(1+s)^2/(s-1))  (page 159)",
          is_zero(cE20.subs(l, 0) + 3 * s**3 * (s - 1) * (s - sp.Rational(2, 3)))
          and is_zero(sp.diff(cE20, l) - 2 * (s - 1) * (l - s * (1 + s)**2 / (s - 1))))
    check("B15c s(1+s)^2/(s-1) - d = s(3s+1)/(s-1)  [> 0 for s > 1, so E20cal decreases on [0,d]]",
          is_zero(s * (1 + s)**2 / (s - 1) - d - s * (3 * s + 1) / (s - 1)))
    Dl = {k: sp.cancel(dtl[k] / cdiff) for k in IJ}
    El = {k: sp.cancel(etl[k] / cdiff) for k in IJ}
    beta = sp.cancel((lam * Dl['30'] - Dl['11'] * El['20'] - Dl['20'] * El['11']) / Dl['20']**2)
    nu2 = -(etl['20'] * dtl['11'] + cdiff * (-lam) * dtl['30'] - etl['11'] * (-dtl['20'])) / dtl['20']**2     # (F.10) line 2
    N0 = (l**4 * (s - 1)**2 - l**3 * d * (1 + s)**2 - 4 * l**2 * d * (1 - s + 2 * d - s**3 + d**2)
          + l * d**2 * (4 - 12 * s + 3 * d + 2 * s**3 - d**2) + (s - 1)**2 * s**6 * (d - 4))
    nu3 = -(1 + s) / (2 * (s - 1) * (l + d) * d * (d - l)**2) * N0                                           # (F.10) line 3
    check("B16 beta = nu_infty as given in (F.10), second line", is_zero(beta - nu2))
    r16 = sp.factor(sp.cancel(beta - nu3))
    check("B17 beta = nu_infty as given in (F.10), third line (explicit formula)", r16 == 0, "" if r16 == 0 else f"difference = {r16}")

    # (F.1): quadratic coefficients of Delta1, Delta2 at P2 (general r), and their values at r* (page 158)
    W_, S_ = sp.symbols('W_ S_')
    D1g = sp.Poly(sp.expand(D1.subs({w: w + W_, sg: sg + S_})), W_, S_)
    D2g = sp.Poly(sp.expand(D2.subs({w: w + W_, sg: sg + S_})), W_, S_)
    F1c = {'d20': 3 * w - (r + 1), 'd11': -2 * d * sg, 'd02': l * (r - 1) - d * w,
           'e20': sg * (l + d - 1) / l, 'e11': (2 * w * (l + d - 1) - (l + d + l * r - r)) / l, 'e02': -3 * sg, 'e21': (l + d - 1) / l}
    okF1 = (is_zero(D1g.coeff_monomial(W_**2) - F1c['d20']) and is_zero(D1g.coeff_monomial(W_ * S_) - F1c['d11'])
            and is_zero(D1g.coeff_monomial(S_**2) - F1c['d02']) and is_zero(D2g.coeff_monomial(W_**2) - F1c['e20'])
            and is_zero(D2g.coeff_monomial(W_ * S_) - F1c['e11']) and is_zero(D2g.coeff_monomial(S_**2) - F1c['e02'])
            and is_zero(D2g.coeff_monomial(W_**2 * S_) - F1c['e21']) and is_zero(D2g.coeff_monomial(S_**3) + 1)
            and is_zero(D1g.coeff_monomial(W_**3) - 1) and is_zero(D1g.coeff_monomial(W_ * S_**2) + d)
            and is_zero(D1g.coeff_monomial(W_**2 * S_)) and is_zero(D1g.coeff_monomial(S_**3))
            and is_zero(D2g.coeff_monomial(W_**3)) and is_zero(D2g.coeff_monomial(W_ * S_**2)))
    check("B18 (F.1): d20, d11, d02, e20, e11, e02, e21 and the cubic parts W^3 - d W S^2, e21 W^2 S - S^3", okF1)
    p158 = {'d20': (-s - (d - l)) / (l + s), 'd11': -2 * d * s / (l + s), 'd02': (-d * s + (d - l) * s) / (l + s),
            'e20': ((2 * d - 1) * s - (d - l) * s) / (l * (l + s)), 'e11': (-2 * d * s + (1 + s) * (d - l)) / (l * (l + s)), 'e02': -3 * s / (s + l)}
    bad = [k for k in p158 if not is_zero(F1c[k].subs(at) - p158[k])]
    check("B19 page 158: values of d20, d11, d02, e20, e11, e02 at r*", not bad, "" if not bad else f"differ: {bad}; " +
          "; ".join(f"{k}: derived {sp.factor(sp.cancel(F1c[k].subs(at)))} printed {sp.factor(sp.cancel(p158[k]))}" for k in bad))

    # (F.2): generic symbols
    print("  -- (F.2), page 157, and page 35: generic symbols c+, c-, d_ij, e_ij, e21, d")
    cP, cM, dd_, e21 = sp.symbols('cp cm d e21')
    q1 = {k: sp.Symbol(k) for k in ['c1', 'c2', 'c3', 'c4', 'd20', 'd11', 'd02', 'e20', 'e11', 'e02']}
    Wg = cM * X + cP * Y
    Sg_ = X + Y
    De1 = q1['c1'] * Wg + q1['c3'] * Sg_ + q1['d20'] * Wg**2 + q1['d11'] * Wg * Sg_ + q1['d02'] * Sg_**2 + Wg**3 - dd_ * Wg * Sg_**2
    De2 = q1['c2'] * Wg + q1['c4'] * Sg_ + q1['e20'] * Wg**2 + q1['e11'] * Wg * Sg_ + q1['e02'] * Sg_**2 + e21 * Wg**2 * Sg_ - Sg_**3
    g1 = sp.Poly(sp.expand(-De1 + cP * De2), X, Y)
    g2 = sp.Poly(sp.expand(De1 - cM * De2), X, Y)
    d20, d11, d02, e20, e11, e02 = [q1[k] for k in ['d20', 'd11', 'd02', 'e20', 'e11', 'e02']]
    F2p = {
        'dt20': (cP * e20 - d20) * cM**2 + (cP * e11 - d11) * cM + cP * e02 - d02,
        'dt11': 2 * cM * cP * (cP * e20 - d20) + (cM + cP) * (cP * e11 - d11) + 2 * (cP * e02 - d02),
        'dt02': (cP * e20 - d20) * cP**2 + (cP * e11 - d11) * cP + cP * e02 - d02,
        'dt30': -(cM**3 - dd_ * cM) + cP * (e21 * cM**2 - 1),
        'dt21': -(3 * cM * cP**2 - dd_ * cM - 2 * dd_ * cP) + cP * (e21 * (2 * cM * cP + cP**2) - 3),      # as printed in (F.2)
        'dt12': -(3 * cM * cP**2 - dd_ * cM - 2 * dd_ * cP) + cP * (e21 * (2 * cM * cP + cP**2) - 3),
        'et20': (d20 - cM * e20) * cM**2 + (d11 - cM * e11) * cM + d02 - cM * e02,
        'et11': 2 * cM * cP * (d20 - cM * e20) + (cM + cP) * (d11 - cM * e11) + 2 * (d02 - cM * e02),
        'et02': (d20 - cM * e20) * cP**2 + (d11 - cM * e11) * cP + d02 - cM * e02,
        'et21': (3 * cM**2 * cP - 2 * dd_ * cM - dd_ * cP) - cM * (e21 * (cM**2 + 2 * cM * cP) - 3),
    }
    dt21_p35 = -(3 * cM**2 * cP - 2 * dd_ * cM - dd_ * cP) + cP * (e21 * (cM**2 + 2 * cM * cP) - 3)           # page 35
    for k in ['dt20', 'dt11', 'dt02', 'dt30', 'dt12', 'et20', 'et11', 'et02', 'et21']:
        Pp = g1 if k[0] == 'd' else g2
        i, j = int(k[2]), int(k[3])
        check(f"B20 (F.2) {k} = coefficient of Wt^{i} St^{j}", is_zero(Pp.coeff_monomial(X**i * Y**j) - F2p[k]))
    true21 = g1.coeff_monomial(X**2 * Y)
    check("B21 dt21 as on page 35 = coefficient of Wt^2 St in G1", is_zero(true21 - dt21_p35))
    r21 = sp.factor(sp.expand(true21 - F2p['dt21']))
    check("B21c control: dt21 as printed in (F.2) (same right-hand side as dt12) differs from the coefficient of Wt^2 St", r21 != 0,
          f"coefficient - printed = {r21}")
    unl = {'dt03': -(cP**3 - dd_ * cP) + cP * (e21 * cP**2 - 1), 'et30': (cM**3 - dd_ * cM) - cM * (e21 * cM**2 - 1),
           'et12': (3 * cM * cP**2 - dd_ * cM - 2 * dd_ * cP) - cM * (e21 * (2 * cM * cP + cP**2) - 3),
           'et03': (cP**3 - dd_ * cP) - cM * (e21 * cP**2 - 1)}
    oku = (is_zero(g1.coeff_monomial(Y**3) - unl['dt03']) and is_zero(g2.coeff_monomial(X**3) - unl['et30'])
           and is_zero(g2.coeff_monomial(X * Y**2) - unl['et12']) and is_zero(g2.coeff_monomial(Y**3) - unl['et03']))
    check("B22 coefficients not listed in (F.2): dt03, et30, et12, et03 (formulas in the comparison section of the paper)", oku)
    return dict(s=s, l=l, lam=lam, mu=muF, D=Dl, E=El, cp=cp, cm=cm, cdiff=cdiff, sig2=sig2, rs=rs, nu3=nu3)


# ---------------------------------------------------------------------------------------------------
# exact arithmetic in Q(sqrt d)
# ---------------------------------------------------------------------------------------------------
class QS:
    """a + b*sqrt(d), a, b rational, d a non-square positive integer (b = 0 always if d is a square)."""
    __slots__ = ('a', 'b', 'd')

    def __init__(self, a, b, d):
        self.a = Fraction(a); self.b = Fraction(b); self.d = d

    def _c(self, o):
        return o if isinstance(o, QS) else QS(o, 0, self.d)

    def __add__(self, o):
        o = self._c(o); return QS(self.a + o.a, self.b + o.b, self.d)
    __radd__ = __add__

    def __neg__(self):
        return QS(-self.a, -self.b, self.d)

    def __sub__(self, o):
        o = self._c(o); return QS(self.a - o.a, self.b - o.b, self.d)

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        o = self._c(o); return QS(self.a * o.a + self.b * o.b * self.d, self.a * o.b + self.b * o.a, self.d)
    __rmul__ = __mul__

    def inv(self):
        n = self.a * self.a - self.b * self.b * self.d
        if n == 0:
            raise ZeroDivisionError("QS inverse of zero")
        return QS(self.a / n, -self.b / n, self.d)

    def __truediv__(self, o):
        return self * self._c(o).inv()

    def __rtruediv__(self, o):
        return self._c(o) * self.inv()

    def __pow__(self, n):
        r_ = QS(1, 0, self.d)
        base = self if n >= 0 else self.inv()
        for _ in range(abs(n)):
            r_ = r_ * base
        return r_

    def is_zero(self):
        return self.a == 0 and self.b == 0

    def sign(self):
        sa = (self.a > 0) - (self.a < 0); sb = (self.b > 0) - (self.b < 0)
        if sb == 0:
            return sa
        if sa == 0 or sa == sb:
            return sb
        return sa if self.a * self.a > self.b * self.b * self.d else sb      # equality impossible: d is not a square

    def __float__(self):
        return float(self.a) + float(self.b) * self.d ** 0.5

    def __str__(self):
        return f"({self.a}) + ({self.b})*sqrt({self.d})"

    def to_arb(self):
        from flint import arb, fmpq
        return arb(fmpq(self.a.numerator, self.a.denominator)) + arb(fmpq(self.b.numerator, self.b.denominator)) * arb(self.d).sqrt()


def to_QS(expr, s, l, dval, lval):
    """evaluate a rational function of (s, l) exactly at s = sqrt(dval), l = lval."""
    import math
    e = sp.together(expr.subs(l, sp.Rational(lval.numerator, lval.denominator)))
    num, den = sp.fraction(e)
    rt = math.isqrt(dval)

    def red(pexpr):
        pp = sp.Poly(sp.expand(pexpr), s, domain='QQ')
        if rt * rt == dval:
            v = pp.eval(rt)
            return QS(Fraction(int(v.p), int(v.q)), 0, dval)
        rem = pp.rem(sp.Poly(s**2 - dval, s, domain='QQ'))
        c1_ = rem.coeff_monomial(s); c0_ = rem.coeff_monomial(1)
        return QS(Fraction(int(c0_.p), int(c0_.q)), Fraction(int(c1_.p), int(c1_.q)), dval)
    return red(num) / red(den)


CASES = [(2, Fraction(1, 10)), (3, Fraction(1, 10)), (5, Fraction(1, 2)), (5, Fraction(4, 9)), (6, Fraction(1)),
         (7, Fraction(4, 3)), (8, Fraction(2)), (9, Fraction(2)), (5, Fraction(3, 5))]
PRINTED = ['0.1236', '0.0948', '-0.0098', '-0.0119', '0.0012', '-0.0006', '6.1871e-6', '-0.00024', 'n/a']


def load_tail_module():
    """certify.py from this folder (no bytecode is written); None if it cannot be loaded."""
    import os
    import importlib.util
    sys.dont_write_bytecode = True
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'certify.py')
    try:
        spec = importlib.util.spec_from_file_location('certify_for_dict_check', path)
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod
    except Exception as exc:                     # reported as a failed check by the caller
        print(f"      could not load {path}: {exc!r}")
        return None


def part_C(Bres, idxs):
    print("=== Part C: the nine cases, exact arithmetic in Q(sqrt d)")
    s, l = Bres['s'], Bres['l']
    out = {}
    tail = load_tail_module()
    for ci in idxs:
        dval, lval = CASES[ci]
        print(f"--- case {ci + 1}: d = {dval}, l = {lval}")
        D = {k: to_QS(Bres['D'][k], s, l, dval, lval) for k in IJ}
        E = {k: to_QS(Bres['E'][k], s, l, dval, lval) for k in IJ}
        lam = to_QS(Bres['lam'], s, l, dval, lval)
        mu = to_QS(Bres['mu'], s, l, dval, lval)
        cdiff = to_QS(Bres['cdiff'], s, l, dval, lval)
        check("C1  0 < l < d", 0 < lval < dval)
        check("C2  lambda_- < 0", lam.sign() < 0, f"lambda_- = {float(lam):.15g}")
        check("C3  mu_+ < 0", mu.sign() < 0, f"mu_+ = {float(mu):.15g}")
        check("C4  D20 < 0 (dt20 < 0) and E20 > 0 (et20 > 0), c+ - c- > 0", D['20'].sign() < 0 and E['20'].sign() > 0 and cdiff.sign() > 0,
              f"D20 = {float(D['20']):.12g}, E20 = {float(E['20']):.12g}, c+ - c- = {float(cdiff):.12g}")
        a = lam / mu
        wo = mu / D['20']
        pso = -(E['20'] * mu) / (D['20'] * lam)
        q = D['20'] / lam
        beta = (lam * D['30'] - D['11'] * E['20'] - D['20'] * E['11']) / (D['20'] * D['20'])
        amu = -mu; alam = -lam
        Dt = {'20': D['20'] * wo / amu, '11': D['11'] * pso * wo / amu, '02': D['02'] * pso**2 * wo / amu,
              '30': D['30'] * wo**2 / amu, '21': D['21'] * pso * wo**2 / amu, '12': D['12'] * pso**2 * wo**2 / amu,
              '03': D['03'] * pso**3 * wo**2 / amu}
        Et = {'20': E['20'] * wo / (alam * pso), '11': E['11'] * wo / alam, '02': E['02'] * pso * wo / alam,
              '30': E['30'] * wo**2 / (alam * pso), '21': E['21'] * wo**2 / alam, '12': E['12'] * pso * wo**2 / alam,
              '03': E['03'] * pso**2 * wo**2 / alam}
        nu = -(a * (Dt['11'] + Dt['30'] - Et['11']))
        check("C5  a > 0, w_o > 0, psi_o > 0", a.sign() > 0 and wo.sign() > 0 and pso.sign() > 0,
              f"a = {float(a):.15g}, w_o = {float(wo):.12g}, psi_o = {float(pso):.12g}")
        check("C6  beta = nu exactly; nu > 0 (so nu + 3 >= 1)", (beta - nu).is_zero() and nu.sign() > 0, f"nu = {float(nu):.15g}")
        check("C7  a * w_o * q = 1 exactly", (a * wo * q - 1).is_zero())
        Lam = -(mu * D['20'] * D['20']) / (E['20'] * lam * lam)
        LamI = Lam / a
        check("C8  Lambda = w_o^2 q^3/psi_o = -mu D20^2/(E20 lam^2) exactly, and Lambda > 0",
              (wo * wo * q**3 / pso - Lam).is_zero() and Lam.sign() > 0, f"Lambda = {float(Lam):.15g}, Lambda/a = {float(LamI):.15g}")
        check("C9  Dt20 = -1, Et20 = 1 exactly", (Dt['20'] + 1).is_zero() and (Et['20'] - 1).is_zero())
        nu3 = to_QS(Bres['nu3'], s, l, dval, lval)
        check("C10 nu equals the explicit formula (F.10)", (nu - nu3).is_zero())
        # the vector field for which certify.py certifies K: exact comparison of all coefficients
        same = False
        if tail is not None:
            try:
                Dc, Ec, lam_t, mu_t, _info = tail.build_coeffs(dval, lval)

                def eq(mine, theirs):
                    return Fraction(mine.a) == Fraction(theirs.a) and Fraction(mine.b) == Fraction(theirs.b)
                same = eq(lam, lam_t) and eq(mu, mu_t) and all(eq(D[k], Dc[(int(k[0]), int(k[1]))]) for k in IJ) \
                    and all(eq(E[k], Ec[(int(k[0]), int(k[1]))]) for k in IJ)
            except Exception as exc:
                print(f"      comparison with certify.py failed to run: {exc!r}")
        check("C11 lam, mu+, D_ij, E_ij equal EXACTLY the coefficients built by certify.py (the field whose K it certifies)", same)
        out[ci] = dict(D=D, E=E, lam=lam, mu=mu, a=a, wo=wo, pso=pso, q=q, nu=nu, Dt=Dt, Et=Et, Lam=Lam, LamI=LamI)
        print(f"      exact: lambda_- = {lam};  mu_+ = {mu}")
        print(f"      exact: Lambda = {Lam}")
        print("      D: " + "  ".join(f"D{k}={float(D[k]):.10g}" for k in IJ))
        print("      E: " + "  ".join(f"E{k}={float(E[k]):.10g}" for k in IJ))
    return out


# ---------------------------------------------------------------------------------------------------
# Part D: ball arithmetic
# ---------------------------------------------------------------------------------------------------
def curve_coeffs(D, E, lam, N):
    """c_2..c_N of the formal invariant curve, recursion (R) of the paper."""
    from flint import arb
    c = [arb(0)] * (N + 3)
    h2 = [arb(0)] * (N + 3)
    h3 = [arb(0)] * (N + 3)
    h4 = [arb(0)] * (N + 3)
    for n in range(2, N + 1):
        # products that are needed at step n and exact from c_2..c_{n-1}: (h^2)_n, (h^2)_{n-1}, (h^3)_{n+1}, (h^3)_n, (h^4)_{n+1}
        for k in (n,):
            acc = arb(0)
            for i in range(2, k - 1):
                acc += c[i] * c[k - i]
            h2[k] = acc
        for k in (n + 1,):
            acc = arb(0)
            for i in range(2, k - 3):
                acc += c[i] * h2[k - i]
            h3[k] = acc
            acc = arb(0)
            for i in range(2, k - 5):
                acc += c[i] * h3[k - i]
            h4[k] = acc
        rhs = (D['20'] * (n - 1) - E['11']) * c[n - 1] + (D['30'] * (n - 2) - E['21']) * c[n - 2] \
            + (D['11'] * n / 2 - E['02']) * h2[n] + (D['21'] * (n - 1) / 2 - E['12']) * h2[n - 1] \
            + D['02'] * (n + 1) / 3 * h3[n + 1] + (D['12'] * n / 3 - E['03']) * h3[n] + D['03'] * (n + 1) / 4 * h4[n + 1]
        if n == 2:
            rhs -= E['20']
        if n == 3:
            rhs -= E['30']
        c[n] = rhs / lam
    return c


def paper_theta(Dt, Et, a, nu, K, sgn):
    """theta_0..theta_K by the paper's recursion (5.16): a th_0 = g_0, (k+nu+3) th_k + a th_{k+1} = g_{k+1}, where
    g = Taylor coefficients of G = -(F0 + F)/(M (1+H20)) (page 51), F evaluated on Psi~ = x M Theta.
    Returns theta (list), g (list), N = 1/M coefficients, M coefficients, xi(0)."""
    from flint import arb, arb_poly, arb_series, ctx
    n = K + 8
    ctx.cap = n
    zero = arb(0)

    def ser(co_):
        return arb_series(list(co_) + [zero] * 0, prec=n)
    H10c = [-(Et['11'] + Et['30']), Et['02'] + Et['21'], -Et['12'], Et['03']]
    H20c = [zero, Dt['11'] + Dt['30'], -(Dt['02'] + Dt['21']), Dt['12'], -Dt['03']]
    G1c = [zero, Et['11'], -(2 * Et['02'] + Et['21']), 2 * Et['12'], -3 * Et['03']]
    G2c = [zero, -Dt['11'], 2 * Dt['02'] + Dt['21'], -2 * Dt['12'], 3 * Dt['03']]
    M11c = [zero, -Et['02'], Et['12'], -3 * Et['03']]
    M12c = [zero, zero, sgn * Et['03']]
    M21c = [zero, Dt['02'], -Dt['12'], 3 * Dt['03']]
    M22c = [zero, zero, Dt['03']]
    invH = (1 / (1 + ser(H20c)))
    invHc = invH.coeffs()
    invHc = invHc + [zero] * (n - len(invHc))
    h1 = Dt['11'] + Dt['30']
    # xi as printed on page 51
    br = list(invHc)
    br[0] = br[0] - 1
    br[1] = br[1] + h1          # 1/(1+H20) - 1 + (Dt11+Dt30) x = O(x^2)
    t1 = arb_poly(br[2:])       # divided by x^2
    t1 = (t1 * arb_poly([a, a * Et['11']])).truncate(n)
    num3 = [a * G1c[k] - 2 * (G2c[k - 1] if k >= 1 else zero) for k in range(5)] + [-2 * G2c[4]]
    num3[1] = num3[1] - a * Et['11']        # a(G1 - Et11 x) - 2 x G2 = O(x^2)
    t3 = (arb_poly(num3[2:]) * arb_poly(invHc)).truncate(n)
    xi = t1 + t3 - a * Et['11'] * h1
    xic = xi.coeffs(); xic = xic + [zero] * (n - len(xic))
    xis = arb_series(xic[:n - 1], prec=n - 1)
    Nser = xis.integral().exp()
    Nc = Nser.coeffs(); Nc = Nc + [zero] * (n - len(Nc))
    Mser = (-xis.integral()).exp()
    Mc = Mser.coeffs(); Mc = Mc + [zero] * (n - len(Mc))
    Mp = arb_poly(Mc[:n]); Np = arb_poly(Nc[:n]); iHp = arb_poly(invHc[:n])
    NiH = (Np * iHp).truncate(n)
    F0p = arb_poly([a * H10c[k] - 2 * ((1 if k == 0 else 0) + H20c[k]) for k in range(4)] + [-2 * H20c[4]])
    G2p = arb_poly(G2c); M11p = arb_poly(M11c); M12p = arb_poly(M12c); M21p = arb_poly(M21c); M22p = arb_poly(M22c)
    theta = []
    g = []

    def Gof(theta_list, m):
        """G mod x^m from the known theta."""
        if theta_list:
            Psi = (Mp.truncate(m) * arb_poly(theta_list)).truncate(m).left_shift(1).truncate(m)
            Ps2 = (Psi * Psi).truncate(m)
            Ps3 = (Ps2 * Psi).truncate(m)
            xdPsi = Psi.derivative().left_shift(1).truncate(m)
            NL10_over_x = (-(M11p * Ps2) + (M12p * Ps3).left_shift(1)).truncate(m)
            NL20 = (-(M21p * Ps2).left_shift(1) + (M22p * Ps3).left_shift(2)).truncate(m)
            Fnl = (a * NL10_over_x - 2 * NL20 + ((G2p * Psi).truncate(m) + NL20) * (2 * Psi + xdPsi)).truncate(m)
        else:
            Fnl = arb_poly([0])
        tot = (F0p + Fnl).truncate(m)
        return (-(tot * NiH.truncate(m))).truncate(m)

    k = -1          # theta known for indices <= k
    while k < K:
        m = k + 4   # g_j exact for j <= k + 3
        Gp = Gof(theta, m)
        for j in range(k + 1, min(k + 3, K) + 1):
            gj = Gp[j]
            g.append(gj)
            if j == 0:
                theta.append(gj / a)
            else:
                theta.append((gj - (j - 1 + nu + 3) * theta[j - 1]) / a)
        k = len(theta) - 1
    return theta, g, Nc, Mc, xic[0]


def sci(v):
    """short decimal string of an arb (floats underflow below 1e-308)."""
    return v.str(3, radius=False)


def neville(xs_, ys_):
    """polynomial extrapolation to 0."""
    n = len(xs_)
    p = list(ys_)
    for m in range(1, n):
        for i in range(n - m):
            p[i] = (xs_[i] * p[i + 1] - xs_[i + m] * p[i]) / (xs_[i] - xs_[i + m])
    return p[0]


def tail_K(ci):
    """K enclosures printed by certify.py at N = 12000 (read from its output files; not re-proved here)."""
    import os
    import re
    dval, lval = CASES[ci]
    ltxt = f"{lval.numerator}" if lval.denominator == 1 else f"{lval.numerator}over{lval.denominator}"
    path = os.path.join(KDIR[0], f"certify_N12000_d{dval}_l{ltxt}.out")
    res = []
    try:
        with open(path) as fh:
            for line in fh:
                mm = re.match(r"\s*K in \[([-0-9.e]+), ([-0-9.e]+)\]", line)
                if mm:
                    res.append((mm.group(1), mm.group(2)))
    except OSError:
        return None
    return res or None


def part_D(Cres, idxs, K, prec):
    from flint import arb, ctx
    print(f"=== Part D: ball arithmetic, prec = {prec} bits, theta_k for k <= {K}")
    ctx.prec = prec
    summary = []
    for ci in idxs:
        dval, lval = CASES[ci]
        t0 = time.time()
        R = Cres[ci]
        print(f"--- case {ci + 1}: d = {dval}, l = {lval}")
        D = {k: R['D'][k].to_arb() for k in IJ}
        E = {k: R['E'][k].to_arb() for k in IJ}
        Dt = {k: R['Dt'][k].to_arb() for k in IJ}
        Et = {k: R['Et'][k].to_arb() for k in IJ}
        lam = R['lam'].to_arb(); a = R['a'].to_arb(); nu = R['nu'].to_arb(); q = R['q'].to_arb()
        wo = R['wo'].to_arb(); pso = R['pso'].to_arb(); Lam = R['Lam'].to_arb(); LamI = R['LamI'].to_arb()
        N = K + 4
        c = curve_coeffs(D, E, lam, N)
        # t_n = c_n/(q^n Gamma(n + beta)), beta = nu
        t = [None] * (N + 1)
        gam = (2 + nu).gamma()
        qp = q * q
        for nn in range(2, N + 1):
            t[nn] = c[nn] / (qp * gam)
            gam = gam * (nn + nu)
            qp = qp * q
        theta, g, Nc, Mc, xi0 = paper_theta(Dt, Et, a, nu, K, -1)
        # (a) Psi~ from the paper's side against the transform of the curve
        from flint import arb_poly
        Psi = (arb_poly(Mc[:K + 2]) * arb_poly(theta)).truncate(K + 1).left_shift(1)
        worst = arb(0)
        okA = True
        for m in range(1, K + 1):
            tr = (-1) ** (m + 1) * c[m + 2] * wo ** (m + 1) / pso
            diff = Psi[m] - tr
            if not diff.contains(0):
                okA = False
            rel = abs(diff).upper() / abs(tr).lower() if abs(tr).lower() > 0 else arb(1)
            if rel > worst:
                worst = rel
        check(f"D1  Psi~_m (paper: (5.16) then Psi~ = x M Theta) = (-1)^(m+1) c_(m+2) w_o^(m+1)/psi_o (curve), 1 <= m <= {K}",
              okA and worst < arb(10) ** (-30), f"max relative width of the difference {sci(worst)}; every difference ball contains 0")
        # (b) the exact finite-k identity
        w = []
        gm = (nu + 3).gamma()
        ap = arb(1)
        for k in range(K + 1):
            w.append(ap * theta[k] / gm)
            gm = gm * (nu + k + 3)
            ap = ap * a
        okB = True
        worst = arb(0)
        for k in range(K + 1):
            sgam = nu + k + 3
            ratio = arb(1)
            acc = arb(0)
            ma = arb(1)
            for j in range(k + 1):
                acc += Nc[j] * ma * t[k + 3 - j] * ratio
                ratio = ratio / (sgam - j - 1)
                ma = ma * (-a)
            lhs = (-1) ** k * w[k]
            diff = lhs - Lam * acc
            if not diff.contains(0):
                okB = False
            rel = abs(diff).upper() / abs(lhs).lower() if abs(lhs).lower() > 0 else arb(1)
            if rel > worst:
                worst = rel
        check(f"D2  (-1)^k w_k = Lambda * sum_j N_j (-a)^j t_(k+3-j) Gamma(nu+k+3-j)/Gamma(nu+k+3), 0 <= k <= {K}",
              okB and worst < arb(10) ** (-30), f"max relative width {sci(worst)}")
        # (b') the inverse relation, with M in place of N
        okB2 = True
        worst2 = arb(0)
        for k in range(K + 1):
            sgam = nu + k + 3
            ratio = arb(1)
            acc = arb(0)
            ma = arb(1)
            for j in range(k + 1):
                acc += Mc[j] * ma * ((-1) ** (k - j) * w[k - j]) * ratio
                ratio = ratio / (sgam - j - 1)
                ma = ma * (-a)
            rhs = Lam * t[k + 3]
            diff = rhs - acc
            if not diff.contains(0):
                okB2 = False
            rel = abs(diff).upper() / abs(rhs).lower() if abs(rhs).lower() > 0 else arb(1)
            if rel > worst2:
                worst2 = rel
        check(f"D2b Lambda t_(k+3) = sum_j M_j (-a)^j [(-1)^(k-j) w_(k-j)] Gamma(nu+k+3-j)/Gamma(nu+k+3), 0 <= k <= {K}",
              okB2 and worst2 < arb(10) ** (-30), f"max relative width {sci(worst2)}")
        # (c) telescoping: partial sums of (7.23) = (-1)^k w_k
        ps = arb(0)
        okC = True
        gm = (nu + 3).gamma()
        ma = arb(1)
        for j in range(K + 1):
            ps += ma * g[j] / gm / a
            gm = gm * (nu + j + 3)
            ma = ma * (-a)
            if not (ps - (-1) ** j * w[j]).contains(0):
                okC = False
        check("D3  partial sums of (7.23), (1/a) sum_{j<=k} (-1)^j a^j g_j/Gamma(nu+j+3), equal (-1)^k w_k for all k", okC)
        # (d) rate
        pred = -a * xi0
        print(f"      a = {float(a.mid()):.12g}  nu = {float(nu.mid()):.12g}  xi(0) = N_1 = {float(xi0.mid()):.12g}  predicted first-order constant -a*xi(0) = {float(pred.mid()):.10g}")
        rows = []
        for k in [kk for kk in (25, 50, 100, 200, 400, K) if kk <= K]:
            rk = (-1) ** k * w[k] - Lam * t[k + 3]
            rho = rk * (nu + k + 2) / (Lam * t[k + 2])
            rows.append((k, rho))
            print(f"      k = {k:4d}   (-1)^k w_k = {float(((-1) ** k * w[k]).mid()):+.12e}   Lambda t_(k+3) = {float((Lam * t[k + 3]).mid()):+.12e}"
                  f"   [(-1)^k w_k - Lambda t_(k+3)] (nu+k+2)/(Lambda t_(k+2)) = {float(rho.mid()):+.8f}")
        devs = [abs(float((rho - pred).mid())) for _, rho in rows]
        ks = [k for k, _ in rows]
        # the proof predicts deviation = O(1/k): k*dev bounded; test that k*dev at the last two k agree within a factor 2
        kd = [kk * dv for kk, dv in zip(ks, devs)]
        okrate = devs[-1] < devs[0] and (kd[-1] == 0 or 0.5 < kd[-1] / kd[-2] < 2.0)
        check("D4  rate: [(-1)^k w_k - Lambda t_(k+3)] (nu+k+2)/(Lambda t_(k+2)) -> -a xi(0) with deviation O(1/k)", okrate,
              "k*deviation: " + ", ".join(f"{kk}: {v:.4g}" for kk, v in zip(ks, kd)))
        # (e) values
        SK = (-1) ** K * w[K]
        st = max(1, K // 14)                 # 7 points between about K/2 and K
        xs_ = [arb(1) / (K - st * i + nu + 3) for i in range(7)]
        ys_ = [(-1) ** (K - st * i) * w[K - st * i] for i in range(7)]
        Sex = neville(xs_, ys_)
        tk = tail_K(ci)
        line = f"      S(7.23) at k = {K}: {float(SK.mid()):+.12e};  extrapolated (uncertified): {float(Sex.mid()):+.12e};  /a: {float((Sex / a).mid()):+.12e}"
        print(line)
        encl = None
        if tk:
            lo, hi = tk[0]
            Kb = arb(lo).union(arb(hi))
            S723 = Lam * Kb
            SI = LamI * Kb
            encl = (S723, SI)
            print(f"      K enclosure of certify.py (Theorem 1, N = 12000): [{lo}, {hi}]")
            print(f"      Lambda * K     in [{float(S723.lower()):+.12e}, {float(S723.upper()):+.12e}]   (S_infty, normalisation (7.23))")
            print(f"      (Lambda/a) * K in [{float(SI.lower()):+.12e}, {float(SI.upper()):+.12e}]   (S_infty, normalisation Appendix I)")
            check("D5  the extrapolated value of (-1)^k w_k lies in Lambda * [K enclosure of certify.py]; the enclosure excludes 0",
                  S723.contains(Sex.mid()) and not S723.contains(0))
            if len(tk) > 1:
                lo2, hi2 = tk[1]
                Kb2 = arb(lo2).union(arb(hi2))
                print(f"      second-order enclosure of certify.py: K in [{lo2}, {hi2}];  (Lambda/a) K in "
                      f"[{float((LamI * Kb2).lower()):+.14e}, {float((LamI * Kb2).upper()):+.14e}]")
        # (f) other readings (numbers only, uncertified)
        vals = {}
        Kv = min(K, 300)
        for name, sg_, swap in (('B: (G.5) as printed', +1, False), ('C0: dt21 as printed in (F.2), M12 = -', -1, True),
                                ('C: (G.5) and (F.2) as printed', +1, True)):
            Dt2 = dict(Dt)
            D2 = dict(D)
            if swap:
                # (F.2) prints for dt21 the right-hand side of dt12: D21 := D12 (value), so Dt21 := D12 psi_o w_o^2/|mu|
                D2['21'] = D['12']
                Dt2['21'] = D['12'] * pso * wo * wo / (-R['mu'].to_arb())
            th2, g2, Nc2, Mc2, _ = paper_theta(Dt2, Et, a, nu, Kv, sg_)      # nu does not involve Dt21
            nu2 = nu
            w2 = []
            gm = (nu2 + 3).gamma(); ap = arb(1)
            for k in range(Kv + 1):
                w2.append(ap * th2[k] / gm); gm = gm * (nu2 + k + 3); ap = ap * a
            st2 = max(1, Kv // 14)
            xs2 = [arb(1) / (Kv - st2 * i + nu2 + 3) for i in range(7)]
            ys2 = [(-1) ** (Kv - st2 * i) * w2[Kv - st2 * i] for i in range(7)]
            S2 = neville(xs2, ys2)
            vals[name] = S2
            if sg_ == +1 and not swap:
                # negative control for D1: with (G.5) as printed the series is not the transform of the curve
                PsiB = (arb_poly(Mc2[:Kv + 2]) * arb_poly(th2)).truncate(Kv + 1).left_shift(1)
                first = None
                for m in range(1, Kv + 1):
                    tr = (-1) ** (m + 1) * c[m + 2] * wo ** (m + 1) / pso
                    if not (PsiB[m] - tr).contains(0):
                        first = m
                        break
                check("D1c control: with M12 = +Et03 x^2 the series of (5.4) is NOT the transform of the curve", first is not None,
                      f"first index with a difference ball excluding 0: m = {first}")
            print(f"      reading {name}: extrapolated (uncertified) S(7.23) = {float(S2.mid()):+.10e},  /a = {float((S2 / a).mid()):+.10e}")
            if swap and sg_ == -1:
                # the dictionary is generic: with the modified field the identity D2 must hold again
                c2_ = curve_coeffs(D2, E, lam, Kv + 4)
                okg = True
                gam = (2 + nu).gamma(); qp = q * q
                t2 = [None] * (Kv + 5)
                for nn in range(2, Kv + 5):
                    t2[nn] = c2_[nn] / (qp * gam); gam = gam * (nn + nu); qp = qp * q
                for k in range(Kv + 1):
                    sgam = nu + k + 3; ratio = arb(1); acc = arb(0); ma = arb(1)
                    for j in range(k + 1):
                        acc += Nc2[j] * ma * t2[k + 3 - j] * ratio
                        ratio = ratio / (sgam - j - 1); ma = ma * (-a)
                    if not ((-1) ** k * w2[k] - Lam * acc).contains(0):
                        okg = False
                check("D6  reading C0 (modified coefficient D21 := D12): identity D2 holds for the modified vector field as well", okg)
        summary.append((ci, float(a.mid()), float(nu.mid()), float(Lam.mid()), float(LamI.mid()), float(Sex.mid()), float((Sex / a).mid()),
                        encl, {k_: (float(v.mid()), float((v / a).mid())) for k_, v in vals.items()}))
        print(f"      time {time.time() - t0:.1f} s")
    print("=== summary (reading A = M12 as in (4.35), dt21 as on page 35)")
    print("case  (d, l)       a            nu           Lambda        Lambda/a      S(7.23) extrap.   S(App. I) extrap.  printed App. I")
    for (ci, a_, nu_, L_, LI_, S_, SI_, encl, vals) in summary:
        dval, lval = CASES[ci]
        print(f"{ci + 1:3d}   ({dval}, {str(lval):>4})  {a_:.9f}  {nu_:.9f}  {L_:.9f}  {LI_:.9f}  {S_:+.9e}  {SI_:+.9e}   {PRINTED[ci]}")
    print("=== enclosures  Lambda*K and (Lambda/a)*K  from the K enclosures of certify.py (Theorem 1, N = 12000)")
    for (ci, a_, nu_, L_, LI_, S_, SI_, encl, vals) in summary:
        if encl:
            dval, lval = CASES[ci]
            print(f"{ci + 1:3d}   ({dval}, {str(lval):>4})  S(7.23) in [{float(encl[0].lower()):+.9e}, {float(encl[0].upper()):+.9e}]   "
                  f"S(App. I) in [{float(encl[1].lower()):+.9e}, {float(encl[1].upper()):+.9e}]")
    print("=== other readings, extrapolated, uncertified: S(7.23) | S(App. I)")
    for (ci, a_, nu_, L_, LI_, S_, SI_, encl, vals) in summary:
        dval, lval = CASES[ci]
        print(f"{ci + 1:3d}   ({dval}, {str(lval):>4})  " + "   ".join(f"{k_.split(':')[0]}: {v[0]:+.6e} | {v[1]:+.6e}" for k_, v in vals.items()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', default='A,B,C,D')
    ap.add_argument('--K', type=int, default=450)
    ap.add_argument('--prec', type=int, default=1600)
    ap.add_argument('--cases', default=','.join(str(i) for i in range(len(CASES))))
    ap.add_argument('--k-dir', default=None)
    args = ap.parse_args()
    import os
    KDIR[0] = args.k_dir or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'expected', 'full')
    parts = args.part.split(',')
    idxs = [int(v) for v in args.cases.split(',')]
    t0 = time.time()
    print(f"dict_check.py  parts = {parts}  K = {args.K}  prec = {args.prec}  sympy {sp.__version__}")
    if 'A' in parts:
        part_A()
        print(f"  (part A: {time.time() - t0:.1f} s)")
    Bres = None
    if 'B' in parts or 'C' in parts or 'D' in parts:
        t1 = time.time()
        Bres = part_B()
        print(f"  (part B: {time.time() - t1:.1f} s)")
    if 'C' in parts or 'D' in parts:
        t1 = time.time()
        Cres = part_C(Bres, idxs)
        print(f"  (part C: {time.time() - t1:.1f} s)")
    if 'D' in parts:
        t1 = time.time()
        part_D(Cres, idxs, args.K, args.prec)
        print(f"  (part D: {time.time() - t1:.1f} s)")
    print(f"checks run: {NCHECK[0]}   failed: {len(FAILS)}   total time {time.time() - t0:.1f} s")
    if FAILS:
        print("FAILED CHECKS:")
        for f in FAILS:
            print("   " + f)
        sys.exit(1)
    print("ALL CHECKS PASSED")
    sys.exit(0)


if __name__ == '__main__':
    main()
