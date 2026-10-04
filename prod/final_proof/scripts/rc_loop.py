"""rc_loop.py -- 112 §5: assemble the ring loop from rc_ring.json (FLOAT, INDICATIVE).  <1 s.
Per (k, layout, R1, R2), with t := w/(1-w) (w = wake Neumann factor of 110/111, measured in Y_e at the chosen lambda):
  E^2 route (Thm 105-NK(iii)):  Pi(w) = a * [ (b_S1 + cw_S1) + t * max(lam*(b_flux+cw_flux), lam*(b_om+cw_om), b_loc+cw_loc) ]
  Perron route (2x2 M, theta free): z_ce*z_ec = a * max(lam*(b_flux+cw_flux), lam*(b_om+cw_om), b_loc+cw_loc) / (1-w)
  lam* = (b_loc+cw_loc)/max(b_flux+cw_flux, b_om+cw_om)  (largest lambda_O with no loss; w must then be measured at lam <= lam*)
  w*_E2, w*_P = largest w keeping each < 1."""
import json, sys
d = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'rc_ring.json'))
rows = []
for key, r in d.items():
    a = r['a']; S = r['b_S1'] + r['cw_S1']; B = r['b_loc'] + r['cw_loc']
    F = max(r['b_flux'] + r['cw_flux'], r['b_om'] + r['cw_om'], 1e-300); lam = B/F
    Pi0 = a*S; P0 = a*B
    tE = (1/a - S)/B if a*S < 1 else -1; wE = tE/(1 + tE) if tE > 0 else float('nan')
    wP = 1 - P0 if P0 < 1 else float('nan')
    E3 = Pi0*(r['a_p']*B)**0.5          # Perron norm of E^3 (theta-optimised): ||XYX||^(1/2)||YXY||^(1/2) <= Pi_c sqrt(a_p B), w=0
    rows.append((r['k'], r['lay'], r['R1'], r['R2'], a, S, B, lam, Pi0, P0, wE, wP, E3))
print("k  layout R1   R2     |  a        bS1+cw   bloc+cw  lam*     | loop E2 (w=0)  Perron a*b (w=0) | w* (E2)  w* (Perron) | E^3 Perron (w=0)")
for k in sorted(set(x[0] for x in rows)):
    for x in sorted([x for x in rows if x[0] == k], key=lambda x: (x[1], x[2], x[3])):
        print(f"{x[0]:2d} {x[1]:6s} {x[2]:3d} {x[3]:7g} | {x[4]:8.3g} {x[5]:8.3g} {x[6]:8.3g} {x[7]:8.3g} | {x[8]:10.3g}    {x[9]:10.3g}     | {x[10]:7.3f} {x[11]:7.3f} | {x[12]:8.3g}")
    best = min([x for x in rows if x[0] == k], key=lambda x: x[8])
    bestP = min([x for x in rows if x[0] == k], key=lambda x: x[9])
    print(f"   BEST k={k}: E2 loop {best[8]:.3g} at {best[1]} ({best[2]},{best[3]:g}), w*={best[10]:.3f} | Perron {bestP[9]:.3g} at {bestP[1]} ({bestP[2]},{bestP[3]:g})\n")
