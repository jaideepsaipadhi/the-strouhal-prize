"""bud_budget.py (161) -- per-k-band Y (defect) budget in ONE norm pair, and its translation into (p, M, K).

Norm (154 not present at run time -> 161 fallback): X = ||zeta||_{L2(r dr dtheta), sum_k} (140 sec.1, k=0 weighted a=1/2),
Y = 140's projected-L2 residual norm, core edge = Oseen-DtN at R2 = 100 (C_k values are 140's Dirichlet-edge
numbers used as proxies -- see 161 R1).

Budget (X-space NK form, 116 Thm 116-1 with A_3 = C sigma_3 per band b):
   Y_X := sqrt(sum_b (G_b Y_b)^2) <= (1-Z)^2 / (2 L Gmax),   G_b := ||C_b|| sigma_b,  Gmax := max_b G_b
 => with shares w_b (sum w_b^2 = 1):  Y_b^max = w_b (1-Z)^2 / (2 L Gmax G_b).
Uniform-in-k (140's) budget is the special case Y_b <= (1-Z)^2/(2 L Gmax^2) for all b.

Usage:  python3 bud_budget.py [sigma_core] [C_core]      (defaults: sweep)
"""
import json, math, os, sys
D = os.path.dirname(os.path.abspath(__file__))
rm = json.load(open(os.path.join(D, "res_model.json")))

Z, L = 0.5, 5.56                      # 140: Z target, L <= S_inf(M=160,K=16) in the 140 pair
Y_PER_RAW = 8.35e-13 / 4.82e-11       # 140 trr_ynorm: Y / packed(raw) = 0.0173
Y_PER_SCALED = 8.35e-13 / 3.49e-12    # 141 scaled root residual 3.49e-12 <-> same root: 0.239

# k bands: (name, kset, ||C_b|| (140), sigma_3 (138, y=1.03, measured r), share of |c|_k (140 trr_ynorm))
def bands(sig_core, C_core):
    return [
        ("core |k|<=2 (bordered)", (0, 2), C_core, sig_core, 1.0),
        ("k=3-4",                  (3, 4), 16.7, 3.73, 0.028),
        ("k=5-8",                  (5, 8), 8.2, 3.2, 7e-4),     # sigma interpolated 3.73 -> 2.77
        ("k=9-16",                 (9, 16), 4.75, 2.77, 3.4e-6),
        ("k=17-K",                 (17, 99), 4.75, 2.77, 8e-9),  # C, sigma frozen at k=16 values
    ]

def budget(sig_core, C_core, shares=None):
    B = bands(sig_core, C_core)
    G = [b[2] * b[3] for b in B]
    Gmax = max(G)
    if shares is None:
        # optimal shares for a GIVEN defect vector are proportional to G_b Y_b; with unknown defects use
        # the resolution-weighted choice: core gets almost everything (its defect is the hard one)
        shares = [0.99] + [math.sqrt((1 - 0.99 ** 2) / (len(B) - 1))] * (len(B) - 1)
    out = []
    for (name, ks, C, s, sh), g, w in zip(B, G, shares):
        out.append(dict(band=name, C=C, sigma=s, G=g, w=w, Ymax=w * (1 - Z) ** 2 / (2 * L * Gmax * g),
                        Yuniform=(1 - Z) ** 2 / (2 * L * Gmax ** 2), kshare=sh))
    return out, Gmax

# ---- defect models (141), converted to Y; per band via where the defect lives -----------------------------
def defect_time(K, unit="raw"):      # the band k in (K, inf): geometric tail q per harmonic from K=16
    t = rm["time_" + unit]
    return t["d16"] * t["q"] ** (K - 16) * (Y_PER_RAW if unit == "raw" else Y_PER_SCALED)
def defect_angle(M, f=1.0):          # Gaussian wake, amplitude calibrated at M=48 (res_model); raw units
    a = rm["angle_f%.1f" % f]; sig = a["sig"]
    return a["M160"] * math.exp(-0.5 * sig ** 2 * (M ** 2 - 160 ** 2)) * Y_PER_RAW
def defect_radial_doc80(dp, Uc="0.88"):  # doc80 last elements, +dp degrees; ~x2.92/degree (141: 2.1e-9 -> 3.4e-12 in 6)
    r = rm["radialR_Uc" + Uc]; d0 = r["doc80"]
    rate = (d0 / 3.4e-12) ** (1.0 / r["doc80_dp_need"])
    return d0 * rate ** (-dp) * Y_PER_RAW

def need(fun, target, lo, hi):
    for n in range(lo, hi + 1):
        if fun(n) <= target: return n
    return None

def resolution(sig_core, C_core, f=1.0, Uc="0.88", R_gal=None):
    out, Gmax = budget(sig_core, C_core)
    core, k34, k58, k916, ktail = out
    # where each defect lives (141): angular -> k-bands in proportion to |c|_k (core dominates);
    # radial doc80 -> worst harmonic k=9 (res_model doc80_worst) => band 9-16; time -> band 17-K.
    ang_target = core["Ymax"] / math.sqrt(2)          # core shares with Galerkin residual
    M = need(lambda m: defect_angle(m, f), ang_target, 48, 2000)
    dp = need(lambda d: defect_radial_doc80(d, Uc), k916["Ymax"], -30, 60)
    K = need(lambda k: defect_time(k, "raw"), ktail["Ymax"], 16, 200)
    Rgal = core["Ymax"] / math.sqrt(2) / Y_PER_RAW    # packed |R| allowance
    return dict(sig=sig_core, C=C_core, Gmax=Gmax, Y_core=core["Ymax"], Y_916=k916["Ymax"], Y_tail=ktail["Ymax"],
                Y_uniform=core["Yuniform"], M_need=M, dp_last=dp, K_need=K, R_packed=Rgal, f=f, Uc=Uc)

if __name__ == "__main__":
    grid_s = [float(sys.argv[1])] if len(sys.argv) > 1 else [60.5, 44, 20, 7.9, 4.97]
    grid_C = [float(sys.argv[2])] if len(sys.argv) > 2 else [470, 3000, 1.72e4]
    print("L=%.2f Z=%.2f  Y/raw=%.4f  Y/scaled=%.3f" % (L, Z, Y_PER_RAW, Y_PER_SCALED))
    out, Gmax = budget(60.5, 1.72e4)
    print("\nper-band budget at sigma_core=60.5, C_core=1.72e4:")
    for o in out: print("  %-24s C=%8.3g sig=%5.2f G=%9.3g  Ymax=%9.2e  (uniform %9.2e)" % (o["band"], o["C"], o["sigma"], o["G"], o["Ymax"], o["Yuniform"]))
    res = []
    print("\n%6s %8s %9s %9s %9s %9s %9s | %5s %5s %5s | %9s" % ("sigma", "C_core", "Gmax", "Y_core", "Y_9-16", "Y_tail", "Y_unif", "M", "dp", "K", "|R|pack"))
    for s in grid_s:
        for C in grid_C:
            for f in (1.0, 1.3):
                r = resolution(s, C, f=f); res.append(r)
                print("%6.2f %8.3g %9.3g %9.2e %9.2e %9.2e %9.2e | %5s %5s %5s | %9.2e  f=%.1f" % (
                    s, C, r["Gmax"], r["Y_core"], r["Y_916"], r["Y_tail"], r["Y_uniform"], r["M_need"], r["dp_last"], r["K_need"], r["R_packed"], f))
    json.dump(res, open(os.path.join(D, "bud_budget.json"), "w"), indent=1)
