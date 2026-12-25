# Grid scan: certified sign of K(d, l) (and of the factor times K) at grid points of l, using the certify module.
# usage: scan_sign.py CODE_DIR d n N   (grid l = d k/n, k = 1..n-1).
# The flags nu>0 and nu>-2 are decided by ball comparisons on beta = nu_infinity (yes / no / undecided):
# the relation theorem of the paper gives sign S_infinity = sign K where nu>-2 is 'yes'. Each point is a separate rigorous statement at that rational l; nothing is claimed between points.
import sys, time
from fractions import Fraction
sys.dont_write_bytecode = True
sys.path.insert(0, sys.argv[1])
import certify as C
d = int(sys.argv[2]); num = int(sys.argv[3]); N = int(sys.argv[4])
t0 = time.time()
prev = None
for k in range(1, num):
    l = Fraction(d * k, num)
    try:
        Dq, Eq, lamq, muq, info = C.build_coeffs(d, l)
        D = {kk: v.to_arb() for kk, v in Dq.items()}; E = {kk: v.to_arb() for kk, v in Eq.items()}
        res = C.certify(D, E, lamq.to_arb(), N, mu=muq.to_arb(), out=lambda *a: None, require_sign=False)
        Sb = res.get("S2") or res["S"]
        sg = 1 if Sb > 0 else (-1 if Sb < 0 else 0)
        flag = "" if prev in (None, sg) or sg == 0 else "   <-- sign change"
        bb = res["beta"]
        pos = "yes" if bb > 0 else ("no" if bb <= 0 else "undecided")
        ge2 = "yes" if bb > -2 else ("no" if bb <= -2 else "undecided")
        print("d=%d l=%-7s (%.4f)  S in %s  sign %+d  beta=%.3f q=%.3f  nu>0:%s  nu>-2:%s%s" % (d, l, float(l), Sb.str(8), sg, float(bb.mid()), float(res["q"].mid()), pos, ge2, flag), flush=True)
        if sg: prev = sg
    except C.Refuse as ex:
        print("d=%d l=%-7s (%.4f)  REFUSED: %s" % (d, l, float(l), str(ex)[:90]), flush=True)
print("seconds %.0f" % (time.time() - t0))
