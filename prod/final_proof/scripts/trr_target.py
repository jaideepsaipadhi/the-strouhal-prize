"""trr_target.py (140) -- NK target F* = tau (1-Z)^2 / (2 L ||C||^2) with the measured ||C|| (trr_core.log),
the 127/116 sigma_3 loss factors and Lip constants; Y budget in the 140 Y-norm and in packed |R| units
(conversion factor from trr_ynorm.log).  Pure arithmetic; reads trr_core.log, trr_ynorm.log, trr_lip.log.
Usage: python3 trr_target.py
"""
import json, os
D = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(l) for l in open(os.path.join(D, "trr_core.log")) if l.startswith("{")]
yn = json.loads("".join(l for l in open(os.path.join(D, "trr_ynorm.log")).read().split("\n{\"windows")[0].splitlines()
                        if not l.startswith("[")))
lip = [json.loads(l) for l in open(os.path.join(D, "trr_lip.log")) if l.startswith("{")]

Z = 0.5
# ||C||: sup over k of the finest available resolution; k=0 in the weighted norm (a=1/2, data r^{+1/2}) and unweighted
def finest(pred):
    c = [r for r in rows if pred(r)]
    return max(c, key=lambda r: r["M"]) if c else None

Ck = {}
for k in (1, 2, 4, 8, 16):
    r = finest(lambda r, k=k: r["mode"] == "diag" and r["k"] == k)
    if r: Ck[k] = (r["normC"], r["M"])
k0w = finest(lambda r: r["mode"] == "diag" and r["k"] == 0 and r.get("data_weight") == "r^0.5")
k0u = finest(lambda r: r["mode"] == "diag" and r["k"] == 0 and r["a"] == 0.0)
cb = finest(lambda r: r["mode"] == "coupled" and r.get("bordered") is True and "normC" in r)
cu = finest(lambda r: r["mode"] == "coupled" and r.get("bordered") is False and "normC" in r)
print("per-k ||C_k|| (finest M):", Ck)
print("k=0 unweighted:", k0u and (k0u["normC"], k0u["M"]), " k=0 weighted a=1/2:", k0w and (k0w["normC"], k0w["M"]))
print("coupled |k|<=2 bordered:", cb and (cb["normC"], cb["M"]), " unbordered:", cu and (cu["normC"], cu["M"]))

Cnorm_cands = {"diag k=1 M=16 (unbordered, diverging)": Ck[1][0],"sup_k diag (k>=1) + k0 weighted": max([v[0] for v in Ck.values()] + [k0w["normC"] if k0w else 0]),
               "coupled bordered |k|<=2 (low M)": cb["normC"] if cb else float("nan"),
               "placeholder 109": 3000.0}
taus = {"R3 (127, R2=1e4 layout)": 0.29, "sigma3=7.94 (127-Y, k=1)": 1 / 7.94 ** 2, "sigma3=49.9 (no 127-Y, R2=100)": 1 / 49.9 ** 2}
Ls = {"L_c=454 (102/109 norm)": 454.0}
sinf = [json.loads(l) for l in open(os.path.join(D, "trr_sinf.log")) if l.startswith("{")]
if sinf:
    Ls["L<=S_inf(M=160,K=16) 140-norm"] = max(x["S_inf"] for x in sinf)
if lip:
    Ls["L_disc 140-norm (lower bd)"] = max(max(l.get("L_disc_lower_random", 0), l.get("L_disc_lower_structured", 0)) for l in lip)
ratio = yn["Y_over_packed"]
print("\nY-norm / packed|R| at pol_k16 = %.3g  (pol_k16: packed %.2e -> Y %.2e)" % (ratio, yn["packed_R_field"], yn["Y_norm_galerkin_rows"]))
print("\n%-34s %-32s %-28s %10s %12s" % ("||C||", "tau", "L", "F*=Y-budget", "packed |R| eq"))
out = []
for cn, C in Cnorm_cands.items():
    for tn, t in taus.items():
        for ln, L in Ls.items():
            F = t * (1 - Z) ** 2 / (2 * L * C ** 2)
            out.append(dict(C=cn, Cval=C, tau=tn, L=ln, Lval=L, F=F, packed=F / ratio))
            print("%-34s %-32s %-28s %10.2e %12.2e" % ("%s=%.3g" % (cn[:22], C), tn, ln, F, F / ratio))
print("\nS2 (16,14,160,16, |R|~1e-10): Y ~ %.1e (if same ratio);  S3 (doc80, |R|~1e-4): Y ~ %.1e" % (1e-10 * ratio, 1e-4 * ratio))
json.dump(out, open(os.path.join(D, "trr_target.json"), "w"), indent=1)
