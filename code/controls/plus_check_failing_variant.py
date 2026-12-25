#!/usr/bin/env python
# NEGATIVE CONTROL, NOT A CHECK SCRIPT: plus_check.py with the condition of PA14 replaced by the claim that all
# 18 entries, including (2,0), coincide.  Expected: PA14 FAILS and the exit status is 1.  It reads dict_check.py
# and certify_plus.py from the parent folder.
"""plus_check.py -- machine checks for the section 'The second critical speed' of the accompanying paper.

Source paper: Merle, Raphael, Rodnianski, Szeftel, arXiv:1912.10998v1.  Formulas of the source used here:
p.5 (1.9)-(1.11), p.15 (2.16), (2.18), p.22 (2.41), p.35, p.40 (4.11)-(4.13), p.41 (4.16), p.42,
p.49 (5.2), (5.4), p.53-54 (5.16), (5.20), p.78 (7.23), p.157 (F.1), (F.2), p.160 (F.11)-(F.15),
p.161 (G.1)-(G.5), p.167 (Appendix I).

Parts
  A  free symbols (sympy): the identities of the relation theorem at r_+ for arbitrary D_ij, E_ij, lam, mu under
     the two readings of |mu_+| ("continued": -mu; "literal": +mu when mu > 0).  The literal constants of the
     field F agree with the continued constants of the field F' (D20 replaced by -D20) in 17 of 18 entries and
     differ in the entry (2, 0) (PA10, PA10b, PA14); the limiting equation (5.4) and the recursion (5.16) do not
     contain that entry, and their inputs are the same for both (PA10c, PA10d, PA15).
  B  symbolic in t = sqrt(l) and d: the system (1.9)-(1.11) at r = r_+, P2; (F.11), (F.12), (F.14), (F.15), (F.2).
  C  the two points (d, l) = (2, 1/10), (3, 1/10), exact in Q(sqrt 10): comparison with build_plus of
     certify_plus.py (the field whose K that script certifies), signs, beta = nu_infty (F.15), the factor.
  D  the two points, ball arithmetic: the recursion (5.16) of the source at r_+ against the invariant curve;
     enclosures; the N = 12000 enclosures of K printed by certify_plus.py (read from --k-dir, not recomputed);
     the literal reading (the same theta_k for F and F', PD11; K' > 0 certified for F', PD12).

This file loads (no bytecode written) dict_check.py and certify_plus.py of this folder; certify_plus.py imports
certify.py of this folder.  No assert statements: the behaviour under python -O is the same as without it.
Each check prints PASS or FAIL.  Exit status: 0 = every check passed; 1 = at least one FAIL; 2 = a module could
not be loaded or a part raised.  A check named "control" is a negative control: it PASSES when the tested
expression is NOT zero / NOT equal.

usage: plus_check.py [--part A,B,C,D] [--K 450] [--prec 1600] [--ncert 1000] [--no-timing] [--k-dir DIR]
--no-timing: elapsed times are not printed, so that runs can be compared byte for byte.
--k-dir: folder holding certify_plus_N12000_d2_l1over10.out and certify_plus_N12000_d3_l1over10.out
         (default: ../expected/full next to this script); check PD8 FAILS if a file is missing.
"""
import sys
import os
import re
import time
import argparse
import traceback
from fractions import Fraction
import importlib.util

sys.dont_write_bytecode = True
import sympy as sp

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # the code folder (this file is in code/controls)
KDIR = [os.path.abspath(os.path.join(HERE, '..', 'expected', 'full'))]
FAILS = []
NCHECK = [0]
TIMING = [True]          # --no-timing sets it to False


def check(name, ok, detail=""):
    NCHECK[0] += 1
    tag = "PASS" if ok else "FAIL"
    print(f"  [{tag}] {name}" + (f"   {detail}" if detail else ""))
    sys.stdout.flush()
    if not ok:
        FAILS.append(name)


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


DC = load(os.path.join(HERE, 'dict_check.py'), 'dict_check_module')
is_zero, limit_eq, IJ, QS = DC.is_zero, DC.limit_eq, DC.IJ, DC.QS

POINTS = [(2, Fraction(1, 10)), (3, Fraction(1, 10))]
PRINTED = {2: '3.0557e-8', 3: '2.8518e-4'}          # Appendix I, page 167, "cases l > d"


def consts(D, E, lam, mu, amu, alam):
    """(5.2), (4.16), (G.1) with |mu_+| := amu, |lambda_-| := alam.  Works for sympy expressions and for arb."""
    a = alam / amu
    wo = mu / D['20']
    pso = -E['20'] * mu / (D['20'] * lam)
    Dt = {'20': D['20'] * wo / amu, '11': D['11'] * pso * wo / amu, '02': D['02'] * pso**2 * wo / amu,
          '30': D['30'] * wo**2 / amu, '21': D['21'] * pso * wo**2 / amu, '12': D['12'] * pso**2 * wo**2 / amu,
          '03': D['03'] * pso**3 * wo**2 / amu}
    Et = {'20': E['20'] * wo / (alam * pso), '11': E['11'] * wo / alam, '02': E['02'] * pso * wo / alam,
          '30': E['30'] * wo**2 / (alam * pso), '21': E['21'] * wo**2 / alam, '12': E['12'] * pso * wo**2 / alam,
          '03': E['03'] * pso**2 * wo**2 / alam}
    nu = -a * (Dt['11'] + Dt['30'] - Et['11'])
    return a, wo, pso, Dt, Et, nu


def invariance(D, E, lam, wo, pso, x, P, P1):
    """h'F - lam h - G on Wt = -w_o x, h = w_o psi_o x^2 (1 - Psi)."""
    Wt = -wo * x
    h = wo * pso * x**2 * (1 - P)
    dh = -pso * (2 * x * (1 - P) - x**2 * P1)
    Ff = (D['20'] * Wt**2 + D['11'] * Wt * h + D['02'] * h**2 + D['30'] * Wt**3 + D['21'] * Wt**2 * h
          + D['12'] * Wt * h**2 + D['03'] * h**3)
    Gf = (E['20'] * Wt**2 + E['11'] * Wt * h + E['02'] * h**2 + E['30'] * Wt**3 + E['21'] * Wt**2 * h
          + E['12'] * Wt * h**2 + E['03'] * h**3)
    return dh * Ff - lam * h - Gf


# ---------------------------------------------------------------------------------------------------
def part_A():
    print("=== Part A: free symbols D_ij, E_ij, lam, mu (no sign assumption)")
    D = {k: sp.Symbol('D' + k) for k in IJ}
    E = {k: sp.Symbol('E' + k) for k in IJ}
    lam, mu, x, P, P1 = sp.symbols('lam mu x P P1')
    q = D['20'] / lam
    c2 = -E['20'] / lam
    A3 = D['30'] + D['11'] * c2
    beta = (lam * A3 - D['20'] * E['11']) / D['20']**2
    print("  -- continued reading: |mu_+| := -mu, |lambda_-| := -lam (the rational functions that equal them for l > d)")
    a, wo, pso, Dt, Et, nu = consts(D, E, lam, mu, -mu, -lam)
    Lam = -mu * D['20']**2 / (E['20'] * lam**2)
    check("PA1  Dt20 = -1, Et20 = 1", is_zero(Dt['20'] + 1) and is_zero(Et['20'] - 1))
    check("PA2  nu = -a(Dt11 + Dt30 - Et11) equals beta = (lam A3 - D20 E11)/D20^2", is_zero(beta - nu))
    check("PA3  a * w_o * q = 1", is_zero(a * wo * q - 1))
    check("PA4  w_o^2 q^3/psi_o = -mu D20^2/(E20 lam^2) =: Lambda", is_zero(wo**2 * q**3 / pso - Lam))
    check("PA5  Lambda/a = -(mu^2/(D20 E20)) q^3  (even in mu)", is_zero(Lam / a + mu**2 / (D['20'] * E['20']) * q**3))
    check("PA6  c_2 = psi_o/w_o", is_zero(c2 - pso / wo))
    Inv = invariance(D, E, lam, wo, pso, x, P, P1)
    EA = limit_eq(Dt, Et, a, x, P, P1, -1)
    kap = mu * wo * pso * x**2
    check("PA7  h'F - lam h - G = -mu w_o psi_o x^2 [LHS - RHS of (5.4)], M12 = -Et03 x^2 (identity in x, Psi, Psi')",
          is_zero(Inv + kap * EA))
    EB = limit_eq(Dt, Et, a, x, P, P1, +1)
    check("PA7c control: with M12 = +Et03 x^2 as printed in (G.5) it is NOT an identity", not is_zero(Inv + kap * EB))
    print("  -- sign of mu (choice of the branch of b = sqrt(r_+ - r)): mu -> -mu")
    a2, wo2, pso2, Dt2, Et2, nu2 = consts(D, E, lam, -mu, mu, -lam)
    okf = (is_zero(a2 + a) and is_zero(wo2 + wo) and is_zero(pso2 + pso) and is_zero(nu2 - nu)
           and all(is_zero(Dt2[k] - (-1)**int(k[0]) * Dt[k]) for k in IJ)
           and all(is_zero(Et2[k] - (-1)**int(k[0]) * Et[k]) for k in IJ))
    check("PA8  under mu -> -mu: a, w_o, psi_o change sign, Dt_ij, Et_ij are multiplied by (-1)^i, nu is unchanged", okf)
    check("PA8b under mu -> -mu: Lambda changes sign, Lambda/a is unchanged; q, beta, c_n, K do not involve mu",
          is_zero(Lam.subs(mu, -mu) + Lam) and is_zero((Lam / a).subs(mu, -mu) - Lam / a)
          and not q.has(mu) and not beta.has(mu))
    print("  -- literal reading: |mu_+| := +mu (its value when mu > 0), |lambda_-| := -lam")
    aL, woL, psoL, DtL, EtL, nuL = consts(D, E, lam, mu, mu, -lam)
    check("PA9  literal constants: a^L = -a, w_o, psi_o unchanged, Dt^L_ij = -Dt_ij, Et^L_ij = Et_ij; so Dt^L_20 = +1",
          is_zero(aL + a) and is_zero(woL - wo) and is_zero(psoL - pso) and all(is_zero(DtL[k] + Dt[k]) for k in IJ)
          and all(is_zero(EtL[k] - Et[k]) for k in IJ) and is_zero(DtL['20'] - 1))
    check("PA9b nu^L - nu = 2 E11/D20", is_zero(nuL - nu - 2 * E['11'] / D['20']))
    Dp = dict(D)
    Dp['20'] = -D['20']
    mup = -mu
    a3, wo3, pso3, Dt3, Et3, nu3 = consts(Dp, E, lam, mup, -mup, -lam)
    okm = (is_zero(a3 - aL) and is_zero(wo3 - woL) and is_zero(pso3 - psoL) and is_zero(nu3 - nuL)
           and all(is_zero(Dt3[k] - DtL[k]) for k in IJ if k != '20') and all(is_zero(Et3[k] - EtL[k]) for k in IJ)
           and is_zero(Dt3['20'] + 1))
    check("PA10 the literal constants (a, nu, w_o, psi_o, Dt_ij (ij != 20), Et_ij) are the continued constants of the field "
          "with D20 replaced by -D20 and mu by -mu", okm)
    EL = limit_eq(DtL, EtL, aL, x, P, P1, -1)
    # the (2,0) entry, and why the limiting equation is nevertheless the same
    check("PA10b control: the entry (i,j) = (2,0) is NOT part of the identification of PA10: literal Dt^L_20 = +1, "
          "continued Dt'_20 of the modified field = -1",
          is_zero(DtL['20'] - 1) and is_zero(Dt3['20'] + 1) and not is_zero(DtL['20'] - Dt3['20']))
    Z1, Z2 = sp.symbols('Z1 Z2')
    DtZ = dict(DtL); DtZ['20'] = Z1
    EtZ = dict(EtL); EtZ['20'] = Z2
    EZ = limit_eq(DtZ, EtZ, aL, x, P, P1, -1)
    check("PA10c (5.4) with (G.3)-(G.5) contains neither Dt20 nor Et20: with free symbols in their places the equation is unchanged "
          "(their normalised values |Dt20| = 1, Et20 = 1 are the constants 1 of the equation)",
          (not EZ.has(Z1)) and (not EZ.has(Z2)) and is_zero(EZ - EL))
    E3 = limit_eq(Dt3, Et3, a3, x, P, P1, -1)
    dL = sp.Poly(sp.expand(EL), x, P, P1).as_dict()
    d3 = sp.Poly(sp.expand(E3), x, P, P1).as_dict()
    okterm = set(dL) == set(d3) and len(dL) > 0 and all(is_zero(dL[m_] - d3[m_]) for m_ in dL)
    check(f"PA10d (5.4) with the literal constants of the field and (5.4) with the continued constants of the modified field "
          f"coincide term by term ({len(dL)} monomials x^i Psi^j Psi'^k, each coefficient compared)", okterm)
    dA = sp.Poly(sp.expand(EA), x, P, P1).as_dict()
    ndiff = sum(1 for m_ in set(dL) | set(dA) if not is_zero(dL.get(m_, 0) - dA.get(m_, 0)))
    check("PA10e control: (5.4) with the literal constants does NOT coincide term by term with (5.4) with the continued "
          "constants of the field itself", ndiff > 0, f"{ndiff} monomials have different coefficients")
    Invp = invariance(Dp, E, lam, woL, psoL, x, P, P1)
    check("PA11 (5.4) with the literal constants is the transform of the invariance equation of the field with D20 -> -D20",
          is_zero(Invp + mup * woL * psoL * x**2 * EL))
    check("PA12 control: (5.4) with the literal constants is NOT a multiple (+-mu w_o psi_o x^2) of the invariance "
          "equation of the field itself", (not is_zero(Inv + kap * EL)) and (not is_zero(Inv - kap * EL)))
    betap = (lam * A3 + D['20'] * E['11']) / D['20']**2
    Lamp = mu * D['20']**2 / (E['20'] * lam**2)
    check("PA13 nu^L = beta' := (lam A3 + D20 E11)/D20^2; Lambda' := -mu' D20^2/(E20 lam^2) = +mu D20^2/(E20 lam^2); "
          "Lambda'/a^L = Lambda/a",
          is_zero(nuL - betap) and is_zero(Lamp + Lam) and is_zero(Lamp / aL - Lam / a))
    # ---- entry-by-entry comparison and the inputs of (5.4), (5.16).  Exact: rational functions of the free
    # symbols D_ij, E_ij, lam, mu; equality = the numerator of the difference expands to 0 (is_zero).
    print("  -- literal constants of the field F (|mu_+| := +mu) against the continued constants of F' "
          "(D20 -> -D20, mu' = -mu, |mu'| := -mu'), entry by entry (exact, free symbols)")
    rows = [('a', aL, a3), ('nu', nuL, nu3), ('w_o', woL, wo3), ('psi_o', psoL, pso3)]
    rows += [('Dt' + k, DtL[k], Dt3[k]) for k in IJ] + [('Et' + k, EtL[k], Et3[k]) for k in IJ]
    differ = []
    for nm, vL, v3 in rows:
        eq = is_zero(vL - v3)
        if not eq:
            differ.append(nm)
        print(f"      {nm:<6} literal, F: {sp.factor(sp.cancel(vL))}    continued, F': {sp.factor(sp.cancel(v3))}    "
              f"{'equal' if eq else 'DIFFER'}")
    check("PA14 entry by entry (18 entries: a, nu, w_o, psi_o, Dt_ij, Et_ij): the literal constants of F equal the continued "
          "constants of F' in every entry except exactly one, (i,j) = (2,0), where Dt^L_20 = +1 and Dt'_20 = -1",
          differ == [] and is_zero(DtL['20'] - Dt3['20']),   # NEGATIVE CONTROL: the claim that all 18 entries coincide
          f"entries that differ: {differ}")
    names8 = ['H10', 'H20', 'G1', 'G2', 'M11', 'M12', 'M21', 'M22']
    polL = DC.tilde_polys(DtL, EtL, x, -1)
    pol3 = DC.tilde_polys(Dt3, Et3, x, -1)
    polZ = DC.tilde_polys(DtZ, EtZ, x, -1)        # Dt20, Et20 replaced by the free symbols Z1, Z2 (from PA10c)
    ncoef = 0
    badp = []
    for nm, pL, p3, pZ in zip(names8, polL, pol3, polZ):
        eL = sp.expand(pL); e3 = sp.expand(p3)
        degs = [n_ for n_ in range(0, 6) if not (is_zero(eL.coeff(x, n_)) and is_zero(e3.coeff(x, n_)))]
        for n_ in range(0, 6):
            ncoef += 1
            if not is_zero(eL.coeff(x, n_) - e3.coeff(x, n_)):
                badp.append(f"{nm}[x^{n_}]")
        if pZ.has(Z1) or pZ.has(Z2):
            badp.append(f"{nm} contains Dt20 or Et20")
        print(f"      {nm:<4} non-zero coefficients at x^{degs}: literal (F) and continued (F') compared at x^0..x^5")
    check("PA15 (G.3)-(G.5): the eight polynomials H10, H20, G1, G2, M11, M12, M21, M22 (with a and nu the only inputs of (5.4) "
          "and of the recursion (5.16)) are the same for the literal constants of F and the continued constants of F', "
          "coefficient by coefficient, and contain neither Dt20 nor Et20",
          not badp, f"{ncoef} coefficients compared" + (f"; differ: {badp}" if badp else ""))


# ---------------------------------------------------------------------------------------------------
def part_B():
    print("=== Part B: symbolic in t = sqrt(l) and d; system (1.9)-(1.11) at r = r_+, P2")
    t, d = sp.symbols('t d', positive=True)
    l = t**2
    r, w, sg, X, Y = sp.symbols('r w sigma X Y')
    we = l * (r - 1) / d
    D1 = w * (w - 1) * (w - r) - d * (w - we) * sg**2
    D2 = (sg / l) * ((l + d - 1) * w**2 - w * (l + d + l * r - r) + l * r - l * sg**2)
    rp = 1 + (d - 1) / (1 + t)**2                         # page 40 and F.4 heading, page 159
    sig2 = 1 / (1 + t)
    w2 = t / (1 + t)                                      # (F.11), page 160
    at = {w: w2, sg: sig2, r: rp}
    Q = (d - 1) * w**2 - (l * (r - 1) + d - r) * w + l * (r - 1)
    check("PB1  Delta1 = Delta2 = 0 at P2 = (sigma2, w2) = (1/(1+t), t/(1+t)), r = r_+",
          is_zero(D1.subs(at)) and is_zero(D2.subs(at)))
    check("PB2  on the sonic line Delta1 = -(w-1)Q, Delta2 = ((1-w)/l)Q; at r_+ : Q(w2) = 0 and dQ/dw(w2) = 0 (double root)",
          is_zero(D1.subs(sg, 1 - w) + (w - 1) * Q) and is_zero(D2.subs(sg, 1 - w) - (1 - w) / l * Q)
          and is_zero(Q.subs(at)) and is_zero(sp.diff(Q, w).subs(at)))
    disc = (l * (r - 1) + d - r)**2 - 4 * (d - 1) * l * (r - 1)
    check("PB2b the discriminant of Q in w vanishes at r_+ = 1 + (d-1)/(1+t)^2 and at r_- = 1 + (d-1)/(1-t)^2 (page 40)",
          is_zero(disc.subs(r, rp)) and is_zero(disc.subs(r, 1 + (d - 1) / (1 - t)**2)))
    c1 = sp.diff(D1, w); c2 = sp.diff(D2, w); c3 = sp.diff(D1, sg); c4 = sp.diff(D2, sg)
    C1, C2, C3, C4 = [sp.cancel(e.subs(at)) for e in (c1, c2, c3, c4)]
    F11 = [-2 * t * (d + t) / (1 + t)**3, -2 / (1 + t)**2, -2 * t * (d + t) / (1 + t)**3, -2 / (1 + t)**2]
    bad = [f"c{i + 1}: derived {sp.factor(a_)}, printed {sp.factor(b_)}" for i, (a_, b_) in enumerate(zip((C1, C2, C3, C4), F11))
           if not is_zero(a_ - b_)]
    check("PB3  (F.11): c1, c2, c3, c4 at r_+", not bad, "; ".join(bad))
    lam = sp.cancel(C1 + C4)
    lamF = -2 * (l + (d + 1) * t + 1) / (1 + t)**3
    cp = sp.cancel(C1 / C2)
    cm = sp.cancel(-C4 / C2)
    check("PB4  det A(P2) = c1 c4 - c2 c3 = 0; lambda_- = c1 + c4 = -2(l + (d+1)t + 1)/(1+t)^3 (F.11); lambda_+ = c2 c- + c4 = 0",
          is_zero(C1 * C4 - C2 * C3) and is_zero(lam - lamF) and is_zero(C2 * cm + C4) and is_zero(C2 * cp + C4 - lam))
    check("PB5  (F.11): c- = -c4/c2 = -1, c+ = c1/c2 = t(d+t)/(1+t); c+ - c- = (l + (d+1)t + 1)/(1+t) > 0",
          is_zero(cm + 1) and is_zero(cp - t * (d + t) / (1 + t)) and is_zero(cp - cm - (l + (d + 1) * t + 1) / (1 + t)))
    cdiff = sp.cancel(cp - cm)
    # (F.14) against the Taylor coefficients of Delta1, Delta2 at P2
    W_, S_ = sp.symbols('W_ S_')
    D1g = sp.Poly(sp.expand(D1.subs({w: w2 + W_, sg: sig2 + S_, r: rp})), W_, S_)
    D2g = sp.Poly(sp.expand(D2.subs({w: w2 + W_, sg: sig2 + S_, r: rp})), W_, S_)
    F14 = {'d20': (l - t - d - 1) / (1 + t)**2, 'd11': -2 * d / (1 + t), 'd02': (-l - d * t) / (1 + t)**2,
           'e20': (l + d - 1) / (l * (1 + t)), 'e11': -2 / (1 + t), 'e02': -3 / (1 + t), 'e21': (l + d - 1) / l}
    der = {'d20': D1g.coeff_monomial(W_**2), 'd11': D1g.coeff_monomial(W_ * S_), 'd02': D1g.coeff_monomial(S_**2),
           'e20': D2g.coeff_monomial(W_**2), 'e11': D2g.coeff_monomial(W_ * S_), 'e02': D2g.coeff_monomial(S_**2),
           'e21': D2g.coeff_monomial(W_**2 * S_)}
    bad = [f"{k}: derived {sp.factor(sp.cancel(der[k]))}, printed {sp.factor(F14[k])}" for k in F14 if not is_zero(der[k] - F14[k])]
    check("PB6  (F.14): d20, d11, d02, e20, e11, e02, e21 at r_+ are the Taylor coefficients of Delta1, Delta2 at P2",
          not bad, "; ".join(bad))
    check("PB6b cubic parts at r_+: Delta1 has W^3 - d W S^2, Delta2 has e21 W^2 S - S^3, and no other cubic term",
          is_zero(D1g.coeff_monomial(W_**3) - 1) and is_zero(D1g.coeff_monomial(W_ * S_**2) + d)
          and is_zero(D1g.coeff_monomial(W_**2 * S_)) and is_zero(D1g.coeff_monomial(S_**3))
          and is_zero(D2g.coeff_monomial(S_**3) + 1) and is_zero(D2g.coeff_monomial(W_**3))
          and is_zero(D2g.coeff_monomial(W_ * S_**2)))
    # diagonalised field, (3.17)-(3.18): W = c- X + c+ Y, Sigma = X + Y; (c+ - c-) X' = G1, (c+ - c-) Y' = G2
    sub = {w: w2 + cm * X + cp * Y, sg: sig2 + X + Y, r: rp}
    D1e = sp.expand(D1.subs(sub)); D2e = sp.expand(D2.subs(sub))
    G1 = sp.Poly(sp.expand(-D1e + cp * D2e), X, Y)
    G2 = sp.Poly(sp.expand(D1e - cm * D2e), X, Y)
    oklin = (is_zero(G1.coeff_monomial(1)) and is_zero(G1.coeff_monomial(X)) and is_zero(G1.coeff_monomial(Y))
             and is_zero(G2.coeff_monomial(1)) and is_zero(G2.coeff_monomial(X)) and is_zero(G2.coeff_monomial(Y) - cdiff * lam)
             and G1.total_degree() <= 3 and G2.total_degree() <= 3)
    check("PB7  at r_+ : G1 has no constant or linear term, G2 = (c+ - c-) lambda_- Y + higher order; degree <= 3", oklin)
    dtl = {k: sp.cancel(G1.coeff_monomial(X**int(k[0]) * Y**int(k[1]))) for k in IJ}
    etl = {k: sp.cancel(G2.coeff_monomial(X**int(k[0]) * Y**int(k[1]))) for k in IJ}
    dt20p = -(d - 1) * (l - d) / (t * (1 + t)**2)          # page 160, after (F.14)
    et20p = (d - 1) * (l + 1) / (l * (1 + t))
    check("PB8  page 160: dt20 = -(d-1)(l-d)/(sqrt(l)(1+sqrt l)^2), et20 = (d-1)(l+1)/(l(1+sqrt l)) are the X^2 coefficients",
          is_zero(dtl['20'] - dt20p) and is_zero(etl['20'] - et20p))
    # (F.2), page 157, evaluated with the printed (F.11), (F.14)
    cP, cM, dd_ = cp, cm, d
    d20, d11, d02, e20, e11, e02, e21 = [F14[k] for k in ('d20', 'd11', 'd02', 'e20', 'e11', 'e02', 'e21')]
    F2p = {
        'dt20': (cP * e20 - d20) * cM**2 + (cP * e11 - d11) * cM + cP * e02 - d02,
        'dt11': 2 * cM * cP * (cP * e20 - d20) + (cM + cP) * (cP * e11 - d11) + 2 * (cP * e02 - d02),
        'dt02': (cP * e20 - d20) * cP**2 + (cP * e11 - d11) * cP + cP * e02 - d02,
        'dt30': -(cM**3 - dd_ * cM) + cP * (e21 * cM**2 - 1),
        'dt12': -(3 * cM * cP**2 - dd_ * cM - 2 * dd_ * cP) + cP * (e21 * (2 * cM * cP + cP**2) - 3),
        'et20': (d20 - cM * e20) * cM**2 + (d11 - cM * e11) * cM + d02 - cM * e02,
        'et11': 2 * cM * cP * (d20 - cM * e20) + (cM + cP) * (d11 - cM * e11) + 2 * (d02 - cM * e02),
        'et02': (d20 - cM * e20) * cP**2 + (d11 - cM * e11) * cP + d02 - cM * e02,
        'et21': (3 * cM**2 * cP - 2 * dd_ * cM - dd_ * cP) - cM * (e21 * (cM**2 + 2 * cM * cP) - 3),
    }
    bad = [k for k in F2p if not is_zero((dtl if k[0] == 'd' else etl)[k[2:]] - F2p[k])]
    check("PB9  (F.2) (nine lines other than dt21), with (F.11), (F.14) inserted, give the coefficients of the field at r_+",
          not bad, "differ: " + ", ".join(bad) if bad else "")
    dt21_F2 = F2p['dt12']                                   # (F.2) prints for dt21 the right-hand side of dt12
    dt21_p35 = -(3 * cM**2 * cP - 2 * dd_ * cM - dd_ * cP) + cP * (e21 * (cM**2 + 2 * cM * cP) - 3)
    check("PB10 dt21 in the form of page 35 is the coefficient of X^2 Y at r_+", is_zero(dtl['21'] - dt21_p35))
    r21 = sp.factor(sp.cancel(dtl['21'] - dt21_F2))
    check("PB10c control: dt21 as printed in (F.2) differs from the coefficient of X^2 Y at r_+ as well", r21 != 0,
          f"coefficient - printed = {r21}")
    # mu_+ : b = sqrt(r_+ - r) (4.11); P2 = the root w_- of (2.18) (the smaller root in w)
    detw = (c1 * c4 - c2 * c3).subs(sg, 1 - w)
    sder = sp.cancel(sp.diff(detw, w).subs({w: w2, r: rp}))
    Qr = sp.cancel(sp.diff(Q, r).subs({w: w2, r: rp}))
    Qww = sp.diff(Q, w, 2)
    check("PB11 dQ/dr = sqrt(l) and d^2Q/dw^2 = 2(d-1) at (w2, r_+): w_-(r_+ - b^2) = w2 - b l^(1/4)/sqrt(d-1) + O(b^2)",
          is_zero(Qr - t) and is_zero(Qww - 2 * (d - 1)))
    # mu_+ = kappa * d(det)/dw / lambda_-, kappa = -l^(1/4)/sqrt(d-1);  (F.12)/kappa is rational in (t, d):
    F12_over_kappa = 2 * (d - 1) * (l - d) / ((1 + t) * t * (1 + (d + 1) * t + l))
    check("PB12 (F.12): mu_+ = -2 sqrt(d-1)(l-d)/((1+sqrt l) l^(1/4) (1+(d+1)sqrt l+l)) equals kappa (d/dw)det A/lambda_- "
          "with kappa = -l^(1/4)/sqrt(d-1), for every l > 0 (sign included)", is_zero(sder / lam - F12_over_kappa),
          f"(d/dw) det A at P2 = {sp.factor(sder)}")
    mu2 = 4 * (d - 1) * (l - d)**2 / ((1 + t)**2 * t * (1 + (d + 1) * t + l)**2)
    check("PB12b mu_+^2 = (sqrt(l)/(d-1)) ((d/dw)det A/lambda_-)^2 = 4(d-1)(l-d)^2/((1+t)^2 t (1+(d+1)t+l)^2)",
          is_zero(t / (d - 1) * (sder / lam)**2 - mu2))
    Dl = {k: sp.cancel(dtl[k] / cdiff) for k in IJ}
    El = {k: sp.cancel(etl[k] / cdiff) for k in IJ}
    beta = sp.cancel((lam * Dl['30'] - Dl['11'] * El['20'] - Dl['20'] * El['11']) / Dl['20']**2)
    nu15 = 2 / ((d - 1) * (l - d)**2) * (d**3 * (l + 2) + d**2 * (l**2 + 2 * t**3 - 2 * l + 2 * t - 2)
                                         + d * (2 * t**5 + 5 * l**2 + 4 * t**3 + 7 * l + 2 * t + 1)
                                         + l * (l**2 + 2 * t**3 + l + 2 * t + 1))
    r15 = sp.factor(sp.cancel(beta - nu15))
    check("PB13 beta = (lam D30 - D11 E20 - D20 E11)/D20^2 at r_+ equals nu_infty of (F.15), identically in (t, d)", r15 == 0,
          "" if r15 == 0 else f"difference = {r15}")
    qq = sp.factor(sp.cancel(Dl['20'] / lam))
    LamI = sp.factor(sp.cancel(-mu2 * qq**3 / (Dl['20'] * El['20'])))
    print(f"      D20 = {sp.factor(Dl['20'])}")
    print(f"      E20 = {sp.factor(El['20'])}")
    print(f"      q = D20/lambda_- = {qq}")
    print(f"      Lambda/a = -mu^2 q^3/(D20 E20) = {LamI}")
    check("PB14 closed forms: q = (l-d)(d-1)(1+t)^2/(2t(l+(d+1)t+1)^2)  [q < 0 < D20 iff l < d];  "
          "Lambda/a = (d-l)^4 (d-1)^2 (1+t)^5/(2t(l+1)(l+(d+1)t+1)^6)  [> 0 for every l > 0, l != d]",
          is_zero(qq - (l - d) * (d - 1) * (1 + t)**2 / (2 * t * (l + (d + 1) * t + 1)**2))
          and is_zero(LamI - (d - l)**4 * (d - 1)**2 * (1 + t)**5 / (2 * t * (l + 1) * (l + (d + 1) * t + 1)**6))
          and is_zero(Dl['20'] - dt20p / cdiff))
    e3 = sp.factor(sp.cancel(lam * El['30'] - (2 * Dl['20'] + El['11']) * El['20']))
    check("PB15 at r_+ : lambda_- E30 = (2 D20 + E11) E20 identically in (t, d); hence c'_3 = 0 for the field with D20 -> -D20 "
          "and theta_0 = 0 in the literal reading (used only to interpret PD9 at k = 0)", e3 == 0, "" if e3 == 0 else f"difference = {e3}")
    return dict(t=t, d=d, lam=lam, D=Dl, E=El, cp=cp, cm=cm, cdiff=cdiff, mu2=mu2, nu15=nu15, beta=beta, dtl=dtl,
                dt21_F2=dt21_F2)


# ---------------------------------------------------------------------------------------------------
def to_Q(expr, tsym, dsym, dval, lval):
    """evaluate a rational function of (t, d) exactly at t = sqrt(lval), d = dval; result in Q(sqrt(p q)), l = p/q."""
    p_, q_ = lval.numerator, lval.denominator
    m = p_ * q_
    e = sp.together(expr.subs(dsym, dval))
    num, den = sp.fraction(e)
    modp = sp.Poly(tsym**2 - sp.Rational(p_, q_), tsym, domain='QQ')

    def red(pe):
        pp = sp.Poly(sp.expand(pe), tsym, domain='QQ').rem(modp)
        c1_ = pp.coeff_monomial(tsym); c0_ = pp.coeff_monomial(1)
        # t = sqrt(p/q) = sqrt(p q)/q
        return QS(Fraction(int(c0_.p), int(c0_.q)), Fraction(int(c1_.p), int(c1_.q)) / q_, m)
    return red(num) / red(den)


def load_builder():
    """certify_plus.py of this folder: build_plus (the exact field at r_+) and, as attribute C, certify.py."""
    return load(os.path.join(HERE, 'certify_plus.py'), 'certify_plus_module')


def part_C(B, PS):
    print("=== Part C: the two points, exact in Q(sqrt 10)")
    t, d = B['t'], B['d']
    out = {}
    for (dval, lval) in POINTS:
        print(f"--- d = {dval}, l = {lval}, r = r_+")
        ev = lambda e_: to_Q(e_, t, d, dval, lval)
        Dq = {k: ev(B['D'][k]) for k in IJ}
        Eq = {k: ev(B['E'][k]) for k in IJ}
        lam = ev(B['lam'])
        Dc, Ec, lamc, info = PS.build_plus(dval, lval)

        def same(a_, b_):
            return a_.a == b_.a and a_.b == b_.b and (a_.b == 0 or a_.d == b_.D)
        okD = all(same(Dq[k], Dc[(int(k[0]), int(k[1]))]) for k in IJ)
        okE = all(same(Eq[k], Ec[(int(k[0]), int(k[1]))]) for k in IJ)
        check("PC1  exact equality of the 14 coefficients D_ij, E_ij and of lambda_- with build_plus(d, l) of certify_plus.py",
              okD and okE and same(lam, lamc), f"flags of build_plus: {[k for k, v in info.items() if v is True]}")
        Dc2, Ec2, lamc2, _ = PS.build_plus(dval, Fraction(1, 5))
        m2 = 5
        check("PC1c control: build_plus at l = 1/5 is NOT equal to the paper-side coefficients at l = 1/10",
              not all(Dq[k].a == Dc2[(int(k[0]), int(k[1]))].a and Dq[k].b == Dc2[(int(k[0]), int(k[1]))].b for k in IJ))
        q = Dq['20'] / lam
        cdiff = ev(B['cdiff'])
        mu2 = ev(B['mu2'])
        beta = (lam * Dq['30'] - Dq['11'] * Eq['20'] - Dq['20'] * Eq['11']) / (Dq['20'] * Dq['20'])
        nu15 = ev(B['nu15'])
        check("PC2  signs: lambda_- < 0, D20 > 0, E20 > 0, q < 0, c+ - c- > 0, mu_+^2 > 0",
              lam.sign() < 0 and Dq['20'].sign() > 0 and Eq['20'].sign() > 0 and q.sign() < 0 and cdiff.sign() > 0 and mu2.sign() > 0,
              f"lambda_- = {float(lam):.12g}, D20 = {float(Dq['20']):.12g}, E20 = {float(Eq['20']):.12g}, q = {float(q):.12g}")
        check("PC3  beta = nu_infty of (F.15), exactly; beta > 0, hence nu_infty + 3 >= 1 and nu_infty > -2",
              (beta - nu15).is_zero() and beta.sign() > 0, f"beta = {float(beta):.14g}")
        LamI = -(mu2 * q * q * q) / (Dq['20'] * Eq['20'])
        check("PC4  Lambda/a = -mu_+^2 q^3/(D20 E20) > 0 (exact; does not depend on the sign of mu_+)", LamI.sign() > 0,
              f"Lambda/a = {float(LamI):.14g}")
        betaL = beta + 2 * Eq['11'] / Dq['20']
        print(f"      (information, not a check) literal reading: nu^L = beta + 2 E11/D20 = {float(betaL):.14g}, E11 = {float(Eq['11']):.12g}")
        out[dval] = dict(D=Dq, E=Eq, lam=lam, q=q, beta=beta, mu2=mu2, LamI=LamI, betaL=betaL, Dc=Dc, Ec=Ec, lamc=lamc,
                         dt21F2=ev(B['dt21_F2'] / B['cdiff']))
    return out


# ---------------------------------------------------------------------------------------------------
def read_K(dval):
    """the N = 12000 enclosures [lower, upper] of K (Theorem 1, then Theorem 2) printed by certify_plus.py,
    read from its output file in KDIR (not recomputed here); None if the file or the two lines are missing."""
    name = f"certify_plus_N12000_d{dval}_l1over10.out"
    res = []
    try:
        with open(os.path.join(KDIR[0], name)) as fh:
            for line in fh:
                mm = re.match(r"\s*K in \[([-0-9.e]+), ([-0-9.e]+)\]", line)
                if mm:
                    res.append((mm.group(1), mm.group(2)))
    except OSError:
        return name, None
    return name, (res[:2] if len(res) >= 2 else None)


def wseq(theta, a, nu, K):
    from flint import arb
    w = []
    gm = (nu + 3).gamma()
    ap = arb(1)
    for k in range(K + 1):
        w.append(ap * theta[k] / gm)
        gm = gm * (nu + k + 3)
        ap = ap * a
    return w


def extrap(w, nu, K):
    from flint import arb
    st = max(1, K // 14)
    xs_ = [arb(1) / (K - st * i + nu + 3) for i in range(7)]
    ys_ = [(-1) ** (K - st * i) * w[K - st * i] for i in range(7)]
    return DC.neville(xs_, ys_)


def tseq(c, q, nu, N):
    t = [None] * (N + 1)
    gam = (2 + nu).gamma()
    qp = q * q
    for nn in range(2, N + 1):
        t[nn] = c[nn] / (qp * gam)
        gam = gam * (nn + nu)
        qp = qp * q
    return t


def rel_D2(w, t, Nc, a, nu, Lam, K):
    """exact finite-k relation (-1)^k w_k = Lambda sum_j N_j (-a)^j t_(k+3-j) Gamma(nu+k+3-j)/Gamma(nu+k+3)."""
    from flint import arb
    ok = True
    worst = arb(0)
    for k in range(K + 1):
        sgam = nu + k + 3
        ratio = arb(1); acc = arb(0); ma = arb(1)
        for j in range(k + 1):
            acc += Nc[j] * ma * t[k + 3 - j] * ratio
            ratio = ratio / (sgam - j - 1)
            ma = ma * (-a)
        lhs = (-1) ** k * w[k]
        diff = lhs - Lam * acc
        if not diff.contains(0):
            ok = False
        # relative width; when the left side is 0 (ball containing 0) the scale is the j = 0 term Lambda t_(k+3)
        scale = abs(lhs).lower()
        if not scale > 0:
            scale = abs(Lam * t[k + 3]).lower()
        # if both are balls containing 0 (a term that vanishes exactly), the absolute width of the difference is used
        rel = abs(diff).upper() / scale if scale > 0 else abs(diff).upper()
        if rel > worst:
            worst = rel
    return ok, worst


def part_D(Cres, PS, K, prec, ncert):
    from flint import arb, ctx, arb_poly
    sci = DC.sci
    print(f"=== Part D: ball arithmetic, prec = {prec} bits, theta_k for k <= {K}; certificate rerun at N = {ncert}")
    summary = []
    for (dval, lval) in POINTS:
        t0 = time.time()
        R = Cres[dval]
        print(f"--- d = {dval}, l = {lval}, r = r_+")
        # ---- K: rerun of certify() of certify.py on the exact coefficients of build_plus (Theorems 1 and 2)
        Cmod = PS.C
        Cmod.ctx.prec = 1024
        Kb1 = Kb2 = None
        try:
            Dk = {k: v.to_arb() for k, v in R['Dc'].items()}
            Ek = {k: v.to_arb() for k, v in R['Ec'].items()}
            res = Cmod.certify(Dk, Ek, R['lamc'].to_arb(), ncert, mu=None, out=lambda *a_: None, require_sign=False)
            Kb1 = res.get('K'); Kb2 = res.get('K2')
            print(f"      certify() rerun, N = {ncert}: K (Theorem 1) in {Kb1.str(12)};  K (Theorem 2) in "
                  f"{Kb2.str(12) if Kb2 is not None else None};  q = {res['q'].str(12)}  beta = {res['beta'].str(12)}")
        except Exception as exc:
            print(f"      certify() rerun did not return an enclosure: {exc!r}")
        check(f"PD0  certify() of certify.py rerun at N = {ncert}: hypotheses (H0)-(H4) verified and the Theorem 1 enclosure of K excludes 0, K > 0",
              Kb1 is not None and Kb1 > 0)
        # literal reading: the field with D20 -> -D20
        KbL = KbL2 = None
        try:
            Dk2 = dict(Dk); Dk2[(2, 0)] = -Dk[(2, 0)]
            resL = Cmod.certify(Dk2, Ek, R['lamc'].to_arb(), ncert, mu=None, out=lambda *a_: None, require_sign=False)
            KbL = resL.get('K'); KbL2 = resL.get('K2')
            print(f"      field with D20 -> -D20 (literal reading), N = {ncert}: K' (Theorem 1) in {KbL.str(12)};  K' (Theorem 2) in "
                  f"{KbL2.str(12) if KbL2 is not None else None};  q' = {resL['q'].str(12)}  beta' = {resL['beta'].str(12)}")
        except Exception as exc:
            print(f"      field with D20 -> -D20: certify() did not return an enclosure at N = {ncert}: {str(exc)[:200]}")
        ctx.prec = prec
        D = {k: R['D'][k].to_arb() for k in IJ}
        E = {k: R['E'][k].to_arb() for k in IJ}
        lam = R['lam'].to_arb(); q = R['q'].to_arb(); beta = R['beta'].to_arb(); LamI = R['LamI'].to_arb()
        lv = arb(lval.numerator) / lval.denominator
        tt = lv.sqrt()
        mu = -2 * arb(dval - 1).sqrt() * (lv - dval) / ((1 + tt) * tt.sqrt() * (1 + (dval + 1) * tt + lv))      # (F.12)
        check("PD1  mu_+ from (F.12) is positive at this point and its square is the exact mu_+^2 of part C",
              mu > 0 and (mu * mu).overlaps(R['mu2'].to_arb()) and (mu * mu - R['mu2'].to_arb()).rad() < arb(10) ** (-100),
              f"mu_+ = {float(mu.mid()):.14g}")
        # ---- continued reading
        a, wo, pso, Dt, Et, nu = consts(D, E, lam, mu, -mu, -lam)
        Lam = -mu * D['20'] ** 2 / (E['20'] * lam ** 2)
        check("PD2  continued reading: a < 0, w_o > 0, psi_o > 0, nu = beta, a w_o q = 1, Lambda < 0, Lambda/a > 0",
              a < 0 and wo > 0 and pso > 0 and nu.overlaps(beta) and (a * wo * q).contains(1) and Lam < 0
              and (Lam / a).overlaps(LamI) and LamI > 0,
              f"a = {float(a.mid()):.12g}, nu = {float(nu.mid()):.12g}, Lambda = {float(Lam.mid()):.12g}, Lambda/a = {float(LamI.mid()):.12g}")
        N = K + 4
        c = DC.curve_coeffs(D, E, lam, N)
        t = tseq(c, q, beta, N)
        theta, g, Nc, Mc, xi0 = DC.paper_theta(Dt, Et, a, beta, K, -1)
        Psi = (arb_poly(Mc[:K + 2]) * arb_poly(theta)).truncate(K + 1).left_shift(1)
        worst = arb(0); okA = True
        for m in range(1, K + 1):
            tr = (-1) ** (m + 1) * c[m + 2] * wo ** (m + 1) / pso
            diff = Psi[m] - tr
            if not diff.contains(0):
                okA = False
            rel = abs(diff).upper() / abs(tr).lower() if abs(tr).lower() > 0 else arb(1)
            if rel > worst:
                worst = rel
        check(f"PD3  Psi~_m from (5.16) at r_+ (continued reading) = (-1)^(m+1) c_(m+2) w_o^(m+1)/psi_o (curve), 1 <= m <= {K}",
              okA and worst < arb(10) ** (-30), f"max relative width of the difference {sci(worst)}")
        w = wseq(theta, a, beta, K)
        okB, worstB = rel_D2(w, t, Nc, a, beta, Lam, K)
        check(f"PD4  (-1)^k w_k = Lambda sum_j N_j (-a)^j t_(k+3-j) Gamma(nu+k+3-j)/Gamma(nu+k+3), 0 <= k <= {K}",
              okB and worstB < arb(10) ** (-30), f"max relative width {sci(worstB)}")
        ps = arb(0); okC = True
        gm = (beta + 3).gamma(); ma = arb(1)
        for j in range(K + 1):
            ps += ma * g[j] / gm / a
            gm = gm * (beta + j + 3)
            ma = ma * (-a)
            if not (ps - (-1) ** j * w[j]).contains(0):
                okC = False
        check("PD5  partial sums of (7.23) equal (-1)^k w_k for all k", okC)
        pred = -a * xi0
        rows = []
        for k in [kk for kk in (25, 50, 100, 200, 400, K) if kk <= K]:
            rk = (-1) ** k * w[k] - Lam * t[k + 3]
            rho = rk * (beta + k + 2) / (Lam * t[k + 2])
            rows.append((k, rho))
            print(f"      k = {k:4d}   (-1)^k w_k = {float(((-1) ** k * w[k]).mid()):+.12e}   Lambda t_(k+3) = {float((Lam * t[k + 3]).mid()):+.12e}"
                  f"   scaled difference = {float(rho.mid()):+.8f}")
        devs = [abs(float((rho - pred).mid())) for _, rho in rows]
        ks = [k for k, _ in rows]
        kd = [kk * dv for kk, dv in zip(ks, devs)]
        check("PD6  rate: [(-1)^k w_k - Lambda t_(k+3)] (nu+k+2)/(Lambda t_(k+2)) -> -a xi(0) with deviation O(1/k)",
              devs[-1] < devs[0] and (kd[-1] == 0 or 0.5 < kd[-1] / kd[-2] < 2.0),
              f"-a xi(0) = {float(pred.mid()):.10g}; k*deviation: " + ", ".join(f"{kk}: {v:.4g}" for kk, v in zip(ks, kd)))
        Sex = extrap(w, beta, K)
        prv = arb(PRINTED[dval])
        kx = None
        for k in range(1, K + 1):
            if abs(w[k - 1]) < prv and abs(w[k]) > prv:
                kx = k
        if kx is not None:
            print(f"      (information) |(-1)^k w_k| passes the printed value {PRINTED[dval]} between k = {kx - 1} and k = {kx}: "
                  f"{float(abs(w[kx - 1]).mid()):.6e}, {float(abs(w[kx]).mid()):.6e}")
        else:
            print(f"      (information) |(-1)^k w_k| does not pass the printed value {PRINTED[dval]} for k <= {K}: at k = {K} it is "
                  f"{float(abs(w[K]).mid()):.6e}")
        print(f"      continued reading, reading A: extrapolated (uncertified) S(7.23) = {float(Sex.mid()):+.12e},  S(App. I) = S/a = {float((Sex / a).mid()):+.12e}")
        encl = None
        if Kb1 is not None:
            S723 = Lam * Kb1; SI = LamI * Kb1
            encl = [S723, SI, None, None]
            print(f"      Lambda * K     in [{float(S723.lower()):+.10e}, {float(S723.upper()):+.10e}]   (normalisation (7.23); Theorem 1 enclosure, N = {ncert})")
            print(f"      (Lambda/a) * K in [{float(SI.lower()):+.10e}, {float(SI.upper()):+.10e}]   (normalisation Appendix I)")
            check("PD7  the extrapolated limit of (-1)^k w_k lies in Lambda * [K enclosure]; the enclosure excludes 0: S(7.23) < 0 < S(App. I)",
                  S723.contains(Sex.mid()) and S723 < 0 and SI > 0)
            if Kb2 is not None:
                encl[2] = Lam * Kb2; encl[3] = LamI * Kb2
                print(f"      Theorem 2 enclosure, N = {ncert}: Lambda K in [{float(encl[2].lower()):+.12e}, {float(encl[2].upper()):+.12e}];  "
                      f"(Lambda/a) K in [{float(encl[3].lower()):+.12e}, {float(encl[3].upper()):+.12e}]")
        kname, sk = read_K(dval)
        if not sk:
            print(f"      {kname}: not found in the K directory, or without the two enclosures of K")
            check("PD8  the N = 12000 enclosures printed by certify_plus.py overlap the rerun enclosure, and Lambda*[Thm 1 ball] contains the extrapolated limit",
                  False, "the N = 12000 output is missing")
        if sk:
            K12a = arb(sk[0][0]).union(arb(sk[0][1]))
            K12b = arb(sk[1][0]).union(arb(sk[1][1]))
            print(f"      {kname} (N = 12000; read, not recomputed): K (Thm 1) in [{sk[0][0]}, {sk[0][1]}], K (Thm 2) in [{sk[1][0]}, {sk[1][1]}]")
            print(f"        with the Theorem 2 ball: Lambda K in [{float((Lam * K12b).lower()):+.10e}, {float((Lam * K12b).upper()):+.10e}];  "
                  f"(Lambda/a) K in [{float((LamI * K12b).lower()):+.10e}, {float((LamI * K12b).upper()):+.10e}]")
            check("PD8  the N = 12000 enclosures printed by certify_plus.py overlap the rerun enclosure, and Lambda*[Thm 1 ball] contains the extrapolated limit",
                  Kb1 is not None and K12a.overlaps(Kb1) and K12b.overlaps(Kb1) and (Lam * K12a).contains(Sex.mid()))
        # ---- other readings, continued and literal (numbers only, uncertified)
        vals = {}
        Kv = min(K, 300)
        aL, woL, psoL, DtL, EtL, nuL = consts(D, E, lam, mu, mu, -lam)
        betaL = R['betaL'].to_arb()
        d21p = R['dt21F2'].to_arb()                       # (F.2) as printed: value of dt21/(c+ - c-)
        for conv, (aa, Dtt, Ett, nn, amu_) in (('continued', (a, Dt, Et, beta, -mu)), ('literal', (aL, DtL, EtL, betaL, mu))):
            for name, sg_, swap in (('A', -1, False), ('B', +1, False), ('C0', -1, True), ('C', +1, True)):
                Dt2 = dict(Dtt)
                if swap:
                    Dt2['21'] = d21p * pso * wo * wo / amu_
                th2, g2, Nc2, Mc2, _ = DC.paper_theta(Dt2, Ett, aa, nn, Kv, sg_)
                w2 = wseq(th2, aa, nn, Kv)
                S2 = extrap(w2, nn, Kv)
                vals[(conv, name)] = (S2, S2 / aa)
                if conv == 'continued' and name == 'B':
                    PsiB = (arb_poly(Mc2[:Kv + 2]) * arb_poly(th2)).truncate(Kv + 1).left_shift(1)
                    first = None
                    for m in range(1, Kv + 1):
                        tr = (-1) ** (m + 1) * c[m + 2] * wo ** (m + 1) / pso
                        if not (PsiB[m] - tr).contains(0):
                            first = m
                            break
                    check("PD3c control: with M12 = +Et03 x^2 the series of (5.4) is NOT the transform of the curve", first is not None,
                          f"first index with a difference ball excluding 0: m = {first}")
                if conv == 'literal' and name == 'A':
                    # PA10/PA11 numerically: dictionary with the field D20 -> -D20 (q' = -q, beta' = nu^L, Lambda' = -Lambda)
                    Dp = dict(D); Dp['20'] = -D['20']
                    cL = DC.curve_coeffs(Dp, E, lam, Kv + 4)
                    tL = tseq(cL, -q, nn, Kv + 4)
                    okL, worstL = rel_D2(w2, tL, Nc2, aa, nn, -Lam, Kv)
                    check(f"PD9  literal reading: (-1)^k w^L_k = Lambda' sum_j N_j (-a^L)^j t'_(k+3-j) Gamma(..)/Gamma(..) with the curve of the "
                          f"field D20 -> -D20, 0 <= k <= {Kv}", okL and worstL < arb(10) ** (-30), f"max relative width {sci(worstL)}")
                    okX, _ = rel_D2(w2, t, Nc2, aa, nn, -Lam, min(Kv, 12))
                    okX2, _ = rel_D2(w2, t, Nc2, aa, nn, Lam, min(Kv, 12))
                    check("PD9c control: the same relation with the curve of the field itself (t_n, either sign of Lambda) does NOT hold",
                          (not okX) and (not okX2))
                    if KbL is not None:
                        SL = -Lam * KbL
                        print(f"      literal reading: Lambda' K' in [{float(SL.lower()):+.10e}, {float(SL.upper()):+.10e}] (7.23);  "
                              f"/a^L in [{float((SL / aa).lower()):+.10e}, {float((SL / aa).upper()):+.10e}] (App. I)   (Theorem 1 enclosure of K', N = {ncert})")
                        check("PD10 literal reading: the extrapolated limit lies in Lambda' * [K' enclosure]", SL.contains(S2.mid()),
                              f"K' excludes 0: {bool(KbL > 0 or KbL < 0)}")
                    # (5.16) with the continued constants of F' (Dt'_20 = -1) against the literal
                    # constants of F (Dt^L_20 = +1): the same theta_k, because (5.16) does not read Dt20, Et20 (PA15)
                    a3_, wo3_, pso3_, Dt3_, Et3_, nu3_ = consts(Dp, E, lam, -mu, mu, -lam)
                    th3, _, _, _, _ = DC.paper_theta(Dt3_, Et3_, a3_, nn, Kv, -1)
                    okT = len(th3) == len(th2) and all((u_ - v_).contains(0) for u_, v_ in zip(th2, th3))
                    okK = aa.overlaps(a3_) and nn.overlaps(nu3_) and nu3_.overlaps(nuL)
                    print(f"      inputs: Dt^L_20 (literal, F) = {float(DtL['20'].mid()):+.6f},  Dt'_20 (continued, F') = "
                          f"{float(Dt3_['20'].mid()):+.6f};  a^L = {float(aa.mid()):.12g}, a' = {float(a3_.mid()):.12g};  "
                          f"nu^L = {float(nuL.mid()):.12g}, nu' = {float(nu3_.mid()):.12g}")
                    check(f"PD11 literal reading at this point: (5.16) run with the literal constants of F and with the continued "
                          f"constants of F' gives the same theta_k for 0 <= k <= {Kv} (difference balls contain 0); a and nu agree",
                          okT and okK, f"{len(th2)} terms compared")
                    check(f"PD12 literal reading at this point: certify() applied to F' (D20 -> -D20, q' = -q > 0) verified (H0)-(H4) "
                          f"at N = {ncert} and its Theorem 1 enclosure of K' excludes 0 (K' > 0)",
                          KbL is not None and KbL > 0, f"K' in {KbL.str(6) if KbL is not None else None}")
        pr = float(PRINTED[dval])
        print(f"      printed in Appendix I (page 167): S_infty = {PRINTED[dval]}")
        print("      reading      convention   S (7.23) extrap.     S (App. I) = S/a     printed/S(7.23)   printed/S(App. I)")
        hit = []
        for (conv, name), (s1, s2) in vals.items():
            f1 = float(s1.mid()); f2 = float(s2.mid())
            print(f"      {name:<3}          {conv:<10}  {f1:+.10e}   {f2:+.10e}   {pr / f1:+.6f}        {pr / f2:+.6f}")
            for nm, f in (('7.23', f1), ('App. I', f2)):
                if abs(abs(pr / f) - 1) < 2e-3:
                    hit.append(f"{name}/{conv}/{nm} (ratio {pr / f:+.5f})")
        print("      readings within 0.2% of the printed value in absolute value: " + (", ".join(hit) if hit else "none"))
        summary.append((dval, float(a.mid()), float(beta.mid()), float(Lam.mid()), float(LamI.mid()), encl, vals, hit))
        print(f"      time {time.time() - t0:.1f} s" if TIMING[0] else "      time (not printed: --no-timing)")
    print("=== summary, continued reading, reading A (M12 as in (4.35), dt21 as on page 35)")
    for (dval, a_, nu_, L_, LI_, encl, vals, hit) in summary:
        print(f"  d = {dval}, l = 1/10: a = {a_:.10f}  nu = {nu_:.10f}  Lambda = {L_:.10f}  Lambda/a = {LI_:.10f}")
        if encl:
            print(f"     S_infty^+ (7.23)   in [{float(encl[0].lower()):+.9e}, {float(encl[0].upper()):+.9e}]   (Theorem 1 enclosure of K)")
            print(f"     S_infty^+ (App. I) in [{float(encl[1].lower()):+.9e}, {float(encl[1].upper()):+.9e}]   printed: {PRINTED[dval]}")
            if encl[2] is not None:
                print(f"     Theorem 2: (7.23) in [{float(encl[2].lower()):+.11e}, {float(encl[2].upper()):+.11e}];  "
                      f"(App. I) in [{float(encl[3].lower()):+.11e}, {float(encl[3].upper()):+.11e}]")
        print("     printed value reproduced (0.2%) by: " + (", ".join(hit) if hit else "none of the eight readings in either normalisation"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--part', default='A,B,C,D')
    ap.add_argument('--K', type=int, default=450)
    ap.add_argument('--prec', type=int, default=1600)
    ap.add_argument('--ncert', type=int, default=1000)
    ap.add_argument('--no-timing', action='store_true', help='do not print elapsed times (byte-for-byte comparable output)')
    ap.add_argument('--k-dir', default=None)
    args = ap.parse_args()
    TIMING[0] = not args.no_timing
    if args.k_dir:
        KDIR[0] = args.k_dir
    parts = args.part.split(',')
    t0 = time.time()
    print(f"plus_check.py  parts={args.part}  K={args.K}  prec={args.prec}  ncert={args.ncert}")
    print(f"python {sys.version.split()[0]}, sympy {sp.__version__}")
    try:
        if 'A' in parts:
            part_A()
        Bres = Cres = PS = None
        if any(p in parts for p in 'BCD'):
            Bres = part_B()
        if any(p in parts for p in 'CD'):
            try:
                PS = load_builder()
            except Exception as exc:
                print(f"could not load certify_plus.py: {exc!r}")
                return 2
            Cres = part_C(Bres, PS)
        if 'D' in parts:
            part_D(Cres, PS, args.K, args.prec, args.ncert)
    except Exception:
        traceback.print_exc()
        print("RESULT: a part raised an exception; exit status 2")
        return 2
    print(f"total time {time.time() - t0:.1f} s" if TIMING[0] else "total time (not printed: --no-timing)")
    print(f"checks run: {NCHECK[0]};  failed: {len(FAILS)}")
    if FAILS:
        for f in FAILS:
            print(f"  FAILED: {f}")
        print("RESULT: FAIL (exit status 1)")
        return 1
    print("RESULT: all checks passed (exit status 0)")
    return 0


if __name__ == '__main__':
    sys.exit(main())
