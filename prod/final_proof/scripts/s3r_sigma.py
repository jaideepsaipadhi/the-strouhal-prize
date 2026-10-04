"""s3r_sigma.py -- 138 §3: sigma3 and the route-R3 Z2 loss at the R2 = 100 layout (20, 37, 50), with rho_R' MEASURED
(s3r_rhoR json) instead of 127's placeholder, and with the edge reflection rho_R (117-R/126) as explicit d-words.
Same conventions as s3w_sigma.py (127): ||A_c|| = ||A_e|| = ||Xhat|| = 1, data norm max(|c|, th|e|), output unweighted.
  r = ||YX|| <= y * rho_R'(S1)          (Lemma 127-Y; rho_R' measured directly ON S1, so no extra (rho0/rc')^2 factor)
  sigma3 = min_th max(1 + x/th, th*y + 1 + r)
  R3 with d-words: ||A3||_th <= (1 + y)(1 + rho_R) + (1 + rho_R')/th            (138 §3.2)
x = P0/0.736 from 116's rows (computed at (20, 1e4): NOT re-measured at this layout -- flagged); y scenarios: 0.736 (116) and
the Lemma-116-F floor at this layout (rho_b/rc)/sqrt(1 - (rc'/rc)^2).
usage: python3 s3r_sigma.py rhoR.json [rho_b=34.7]  FLOAT < 5 s."""
import sys, json, math, numpy as np
J = json.load(open(sys.argv[1])); RB = float(sys.argv[2]) if len(sys.argv) > 2 else 34.7
RCP, RC = J['S1']
ths = np.geomspace(1e-2, 1e6, 3001)
rows = {1: 47.9, 2: 11.0, 4: 5.15, 16: 2.14}
yfloor = (RB/RC)/math.sqrt(1 - (RCP/RC)**2)
rp = {int(k): max(v.values()) for k, v in J['rho'].items()}
print(f"layout S1 = [{RCP},{RC}], rho_b = {RB}: 116-F floor y >= {yfloor:.3f};  measured rho_R'(S1) max over families: {rp}")
def rpk(k): return rp.get(k, rp[max(rp)])     # k > 2: use the largest measured k (IND; potential families are k-flat)
def s116(x, y, r, th): return max(1 + x/th, th*y + 1 + r)
def best(A3, Lam=1, eta=1):
    ph = [max(1, t*Lam)*A3(t)**2*max(1, t*eta) for t in ths]
    f1 = min(max(1, t*Lam)*(1 + 1/t)**2*max(1, t*eta) for t in ths)
    i = int(np.argmin(ph)); return f1/ph[i], ths[i]
out = {}
for y in (0.736, yfloor):
    print(f"\n=== y = {y:.3f} ===")
    print(" k  P0     x      rho_R'  | r=||YX||   sigma3(P0: 127/116)  sigma3(r)  1+sqrt(P0) | R3 loss (rho_R = 0 / 1e-2 / 0.1 / 0.5)   [127: 0.29]")
    for k, P in rows.items():
        x = P/0.736; P0 = x*y; rR = rpk(k); r = y*rR
        s_old = min(s116(x, y, P0, t) for t in ths); s_new = min(s116(x, y, r, t) for t in ths)
        loss = [best(lambda t, d=d: (1 + y)*(1 + d) + (1 + rR)/t)[0] for d in (0, 1e-2, 0.1, 0.5)]
        print(f"{k:2d} {P0:6.2f} {x:6.2f} {rR:.3e} | {r:.3e}   {s_old:7.2f}            {s_new:7.3f}   {1+math.sqrt(P0):6.3f}   | " + " / ".join(f"{v:.3f}" for v in loss))
        out[f"{y:.3f}_{k}"] = dict(P0=P0, r=r, sigma3_P0=s_old, sigma3=s_new, R3=loss)
json.dump(out, open('s3r_sigma.json', 'w'), indent=1)
