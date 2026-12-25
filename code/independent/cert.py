# Independent certificate: checks (H0)-(H4) of Theorem 1 (and (H0'),(H2'),(H5) of Theorem 2) in ball arithmetic.
# Written from the text of the proofs only.  Exit status: 0 certified and K excludes 0; 1 refused; 2 certified but 0 in enclosure.
import sys, time, argparse
from fractions import Fraction
import flint
from flint import arb
from lib import Refuse, field_exact, to_arb, series, Setup, certify, f, up, lo

CASES = [(2, "1/10"), (3, "1/10"), (5, "1/2"), (5, "4/9"), (6, "1"), (7, "4/3"), (8, "2"), (9, "2"), (5, "3/5")]


def compute(d, l, N, prec):
    flint.ctx.prec = prec
    co, info = field_exact(d, Fraction(l))
    coa = {k: to_arb(v) for k, v in co.items()}
    c = series(coa, N, arb(0))
    return co, coa, c, info


def report(tag, res, log=print):
    log("== %s  N=%d L=%d  h2=%s" % (tag, res["N"], res["L"], res["h2"]))
    log("   q=%s beta=%s gamma=%s" % (f(res["q"]), f(res["beta"]), f(res["gamma"])))
    log("   U=%s D_delta=%s rho=D_delta/q^2=%s" % (f(res["U"], 25), f(res["Dd"], 25), f(res["rho"], 8)))
    p = res["parts"]
    log("   kappa=%s C=%s sigma3/|lam|-part: sigma_sum=%s eps_NL=%s" % (f(res["kappa"], 8), f(res["C"], 12), f(p["sigma_sum"], 12), f(p["eps_NL"], 5)))
    log("   (H0)-(H4): all certified.  t_N=%s" % f(res["tN"], 45))
    log("   e=%s" % f(res["e"], 8))
    log("   Theorem 1: K in [%s, %s]" % (f(res["K1"][0], 40), f(res["K1"][1], 40)))
    if res["T2"]:
        T = res["T2"]
        log("   Theorem 2: g=%s C2=%s Rbar=%s" % (f(T["g"], 12), f(T["C2"], 8), f(T["Rbar"], 8)))
        log("   Theorem 2: K in [%s, %s]" % (f(T["K2"][0], 40), f(T["K2"][1], 40)))
    else:
        log("   Theorem 2: not available (%s)" % res.get("T2_why", "not requested"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--d", type=int, required=True)
    ap.add_argument("--l", required=True)
    ap.add_argument("--N", type=int, default=4000)
    ap.add_argument("--L", type=int, default=None)
    ap.add_argument("--prec", type=int, default=1024)
    ap.add_argument("--h2", default="computed")
    ap.add_argument("--control", default=None, help="Usmall | Dsmall | Lbig : negative controls, must be refused")
    a = ap.parse_args()
    t0 = time.time()
    try:
        co, coa, c, info = compute(a.d, a.l, a.N, a.prec)
        L = a.L if a.L is not None else ((a.N - 2) // 4 if a.h2 == "computed" else (a.N - 5) // 4)
        if a.control == "Lbig":
            L = a.N // 4 + 1          # violates N >= 4L+2
        S = Setup(coa, c, L)
        if a.control in ("Usmall", "Dsmall"):
            good = certify(S, a.N, h2=a.h2)
            if a.control == "Usmall":
                U = up(good["U"] * arb("0.999")); Dd = good["Dd"]
            else:
                U = good["U"]; Dd = up(good["Dd"] * arb("0.5"))
            print("control %s: re-running with U=%s D_delta=%s (valid values were U=%s D_delta=%s)" % (a.control, f(U), f(Dd), f(good["U"]), f(good["Dd"])))
            res = certify(S, a.N, U=U, Dd=Dd, h2=a.h2)
        else:
            res = certify(S, a.N, h2=a.h2)
    except Refuse as ex:
        print("REFUSED (d=%d, l=%s, N=%d): %s" % (a.d, a.l, a.N, ex))
        sys.exit(1)
    report("d=%d l=%s" % (a.d, a.l), res)
    print("   time %.1fs prec %d" % (time.time() - t0, a.prec))
    K = res["T2"]["K2"] if res["T2"] else res["K1"]
    if bool(res["K1"][0] > 0) or bool(res["K1"][1] < 0):
        print("   VERDICT: certified, K != 0, sign %s" % ("+" if bool(res["K1"][0] > 0) else "-"))
        sys.exit(0)
    print("   VERDICT: certified enclosure contains 0")
    sys.exit(2)


if __name__ == "__main__":
    main()
