#!/usr/bin/env python3
"""93 (QF v2), part 1 -- the QF / route-P tail budget recomputed against 78's exact 3x3 assembly (a4b_assemble.evaluate).
FLOAT, INDICATIVE.  Run: OMP_NUM_THREADS=2 python3 scripts/qf2_budget.py > scripts/qf2_budget.log   (~1-3 min)

For each scenario (placeholder set x exterior-norm choice) the (theta_T, theta_g, theta_l) scan of 78 is rerun; then
  Y_tgt   = (1 - Z0)^2 / (2 Z2)                              (Y0 level; X = max of rows S, T, G)
  F_T^max = s_T * Y_tgt / max_i a_iT                         (route P: the whole datum is F_T = (I-Q)F(xbar_G); F_S ~ refinement floor)
  F_S^max = s_S * Y_tgt / max_i a_iS
  route-W QF overshoot (eta = 1, ||f~|| = F_T^max) = max_i a_iS * F_T^max / (s_S * Y_tgt)
Shares: s_T = 0.5 (route P: tail), s_S = 0.45 (82's core share); the rest to enclosure/exterior/E_coef.
"""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import a4b_assemble as AS

P4 = dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01)
P5 = dict(P4, kappa_ct=0.3, beta=0.3, lam_tc=0.3, lam_gc=0.3)
# exterior-norm parametrisation (79 / REFEREE 78-79):
#  N12 : 12's l1(1+|k|) exterior, alpha = 1/2 -> E_x = infinity (referee); the "derived" row is 78's finite E_x = 254, kept only as the as-computed number
#  NW  : weighted l2_{(1+|k|)^s}, s = 1: C_TA per-harmonic route (ii) <= 39.7 (Lambda = 6.03), reverse edge c<-e pays sqrt(2K-1) ~ 14 (z_ce 0.05 -> 0.7)
SCEN = [
    ("A  N12 derived (C_TA 97.6, E_x 254), P4, eps 1e-6", P4, {}),
    ("B  NW s=1, C_TA 39.7, E_x 254, z_ce x14, P4",        dict(P4, z_ce=0.7), dict(C_TA=39.7)),
    ("C  NW s=1, C_TA 39.7, E_x 254, z_ce x14, P5",        dict(P5, z_ce=0.7), dict(C_TA=39.7)),
    ("D  NW s=1, C_TA = E_x = 10, z_ce x14, P5",           dict(P5, z_ce=0.7), dict(C_TA=10.0, E_x=10.0)),
    ("E  78 closure point: C_TA = E_x = 10, P5 (z_ce .05)", P5, dict(C_TA=10.0, E_x=10.0)),
    ("F  optimistic: C_TA = E_x = 1, P5",                  P5, dict(C_TA=1.0, E_x=1.0)),
    ("G  E with eps = 3e-4",                               dict(P5, Ep_X=3e-4), dict(C_TA=10.0, E_x=10.0)),
]
# v22: A0's provisional exterior-norm choice (scripts/extnorm_choice.json), split l1/l2_s norm, s = alpha = 1, K_E = 290
import json
try:
    EN = json.load(open(os.path.join(HERE, 'extnorm_choice.json')))['constants']
    for tag, base in (("P4", P4), ("P5", P5)):
        SCEN.append((f"H{tag[1]} A0 extnorm (C_TA {EN['C_TA']:.3g}, E_x {EN['E_x']:.3g}, K_E 290), z_ce x14, {tag}",
                     dict(base, z_ce=0.7), dict(C_TA=EN['C_TA'], E_x=EN['E_x'])))
except Exception as ex:
    print("extnorm_choice.json unreadable:", ex)
# parametric sweep in (C_TA, E_x) at P5, z_ce x14 (for when 83 finalises)
for cta, ex in ((100., 100.), (1e3, 1e3), (1.61e4, 1.0), (1.0, 5.29e3), (3e3, 3e3)):
    SCEN.append((f"S  sweep C_TA={cta:g}, E_x={ex:g}, P5, z_ce x14", dict(P5, z_ce=0.7), dict(C_TA=cta, E_x=ex)))
sT, sS = 0.5, 0.45
print("qf2_budget: route-P tail slot and route-W QF overshoot vs 78's exact assembly (FLOAT, IND)")
print(f"shares s_T = {sT}, s_S = {sS}\n")
rows = []
for lab, over, dov in SCEN:
    vals, D = AS.make_vals(over); vals.update(dov)
    th, r = AS.scan(vals)
    if r['Z0'] >= 1:
        print(f"{lab}\n   Z0 = {r['Z0']:.3g} >= 1  (no window) -> no budget\n"); rows.append((lab, None)); continue
    Yt = (1 - r['Z0'])**2/(2*r['Z2'])
    a = r['a']
    aT = max(a['ST'], a['TT'], a['GT']); aS = max(a['SS'], a['TS'], a['GS'])
    FT = sT*Yt/aT; FS = sS*Yt/aS
    over_W = aS*FT/(sS*Yt)
    print(f"{lab}\n   theta=({th[0]:.3g},{th[1]:.3g},{th[2]:.3g})  Z0={r['Z0']:.3g}  Z2={r['Z2']:.3g}  ||A||={r['An']:.3g}  Y_tgt={Yt:.3g}  (78 'target' = {r['tgt']:.3g})")
    print(f"   a_ST={a['ST']:.3g} a_TT={a['TT']:.3g} a_GT={a['GT']:.3g} | a_SS={a['SS']:.3g} a_TS={a['TS']:.3g} a_GS={a['GS']:.3g}")
    print(f"   ROUTE P slot F_T^max = {FT:.3g}   (x 0.9/0.5 if F_S is exactly at the floor: {FT*0.9/0.5:.3g})")
    print(f"   F_S^max = {FS:.3g};  ROUTE W no-margin overshoot (eta=1) = x{over_W:.3g};  eta needed at 10% of core slot = {0.1*sS*Yt/(aS*FT):.3g}\n")
    rows.append((lab, (Yt, FT, FS, over_W, r['An'])))
# stale references for comparison
print("stale references: 76 (Y_S 2.9e-9, tail 9.9e-12, A_core 3.88e3) -> overshoot x%.3g;  82 z_gg=.5 (CF_c 1.29e-8, F^_T 8.3e-12) -> x%.3g; 82 z_gg=.1 -> x%.3g"
      % (3.88e3*9.9e-12/2.9e-9, 3.88e3*8.3e-12/1.29e-8, 3.88e3*2.5e-11/3.88e-8))
print("\nSUMMARY  scenario | Y_tgt | F_T^max (route P) | route-W overshoot")
for lab, v in rows:
    print(f"  {lab[:52]:52s} | " + ("no window" if v is None else f"{v[0]:.3g} | {v[1]:.3g} | x{v[3]:.3g}"))
