#!/usr/bin/env python3
"""93 (QF v2) -- window thresholds in (C_TA, E_x) against 78's exact assembly (P5, z_ce x14). FLOAT, IND.
Run: OMP_NUM_THREADS=2 python3 scripts/qf2_threshold.py > scripts/qf2_threshold.log"""
import sys, os; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import a4b_assemble as AS
P5 = dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01, kappa_ct=0.3, beta=0.3, lam_tc=0.3, lam_gc=0.3, z_ce=0.7)
def run(cta, ex):
    v, D = AS.make_vals(P5); v.update(C_TA=cta, E_x=ex); th, r = AS.scan(v)
    if r['Z0'] >= 1: return r['Z0'], None, None
    Yt = (1-r['Z0'])**2/(2*r['Z2']); a = r['a']; FT = 0.5*Yt/max(a['ST'], a['TT'], a['GT']); return r['Z0'], Yt, FT
print("C_TA  E_x | Z0 | Y_tgt | F_T^max")
for ex in (10., 254., 5.29e3):
    for cta in (10., 39.7, 100., 200., 400., 700., 1e3, 1.61e4):
        z, y, f = run(cta, ex); print(f"{cta:8g} {ex:8g} | {z:.3g} | " + ("no window" if y is None else f"{y:.3g} | {f:.3g}"), flush=True)
