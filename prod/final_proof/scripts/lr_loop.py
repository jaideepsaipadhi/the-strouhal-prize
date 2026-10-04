"""115 (lr_loop): assemble the core-side loop Pi_c = ||E_{e->c} E_{c->e}||_{Y_c->Y_c} with a base-flow-carrying core inverse.
FLOAT / INDICATIVE.  < 1 s.  Inputs: lr_ring.json, lr_near_*.json, lr_wake_*.json, rc_ring.json (b_loc, cw_loc for w*).
  u1 = C_true f = C_prox(f - B u) on D (B = L(Ubar) - L(e1), supported where Ubar != e1; near part in r <= R_D computed by lr_near).
  (A, crude)  a_true <= K_Y * M_near * (kappa_T*aG_Y + aP_Y)                       [treats the effective source as if at rho_b]
  (B, split)  a_true <= K_Y * [ kappa_T*aG_Y + aP_Y + (M_near + 1) * a(r<=R_D) ]    [||P_D B u|| <= (M_near+1)||f||; B u sits in r<=R_D]
  Pi_c(w) <= a_true * [ (b_S1 + cw_S1_111) + t*(b_loc + cw_loc) ],  t = w/(1-w);  w* = largest w with Pi_c(w) < 1 (route B).
columns: 112 (proxy, no K_Y) | +K_Y (Lemma 112-Y, data radius shifted) | +base flow (M_near, kappa_T, 111 remnant) | w*."""
import json, os, glob
H = os.path.dirname(os.path.abspath(__file__)); J = lambda f: json.load(open(os.path.join(H, f)))
ring = J('lr_ring.json'); rc = J('rc_ring.json')
near = {}
import re
for f in ('lr_near_R40_k12.log', 'lr_near_R40_k4.log', 'lr_near_R10.log'):
    p = os.path.join(H, f)
    if not os.path.exists(p): continue
    for line in open(p):
        m = re.search(r"R_D=(\S+) .* k=\s*(\d+): .*M_near=\s*([0-9.e+-]+)", line)
        if m: near.setdefault(int(m.group(2)), (f"R_D={m.group(1)}", dict(M_near=float(m.group(3)))))
wake = {}
p = os.path.join(H, 'lr_wake_R20_1000_ny161.json')
wk_log = {1: 1.026, 2: 0.996, 4: 1.027}          # lr_wake_20_1000.log (k=16: aG = 0, irrelevant)
print(f"{'k':>2} {'R1':>3} {'R2':>6} | {'Pi_112':>8} | {'K_Y':>5} {'Pi_KY':>8} | {'M_near':>7} {'kapT':>5} {'Pi_A':>9} {'a_B':>7} {'Pi_B':>8} | {'w*':>7}  [near-core source]")
out = {}
for key, r in ring.items():
    k, R1, R2 = r['k'], r['R1'], r['R2']
    S_old = r['b_S1'] + r['cw_S1_old']; S_new = r['b_S1'] + r['cw_S1_111']
    Pi112 = r['a']*S_old
    PiKY = r['KY']*r['aY']*S_new
    M = near[k][1]['M_near'] if k in near else float('nan'); src = near[k][0] if k in near else '-'
    kT = wk_log.get(k, 1.0) if R2 < 5e3 else 1.0
    aeff = kT*r['aGY'] + r['aPY']
    PiA = r['KY']*M*aeff*S_new
    RD = 10.0 if k >= 16 else 40.0
    aB = r['KY']*(aeff + (M + 1)*r[f'aD{RD:g}']); Pi = aB*S_new
    rr = rc[f"{k},equal,{R1},{R2:g}"]; B = rr['b_loc'] + rr['cw_loc']
    ws = float('nan')
    if Pi < 1:
        t = (1/aB - S_new)/B; ws = t/(1 + t)
    out[key] = dict(k=k, R1=R1, R2=R2, Pi112=Pi112, KY=r['KY'], PiKY=PiKY, M_near=M, kappa_T=kT, Pi_A=PiA, a_B=aB, Pi_B=Pi, w_star=ws)
    print(f"{k:2d} {R1:3d} {R2:6g} | {Pi112:8.3g} | {r['KY']:5.2f} {PiKY:8.3g} | {M:7.3g} {kT:5.3f} {PiA:9.3g} {aB:7.3g} {Pi:8.3g} | {ws:7.3g}  [{src}]")
json.dump(out, open(os.path.join(H, 'lr_loop.json'), 'w'), indent=1)
