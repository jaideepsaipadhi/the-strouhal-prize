#!/usr/bin/env python3
"""352: joint Z1 with the O17/O16 normalisation re-derived (352_O17_NORM.md).
tau_eff := G_A(D_w data -> N0, current Theorem A) / 5.26  (5.26 = the n0 already embedded in c_N's chain, cn320 --n0 default).
s_w correction: s_w = 0.049 + 0.0519*rho (261 row 1), rho = sqrt(N1/N0) = 1.30 at the r280 w_R (ledger v81)  -> factor SWF vs 0.10.
kappa, ell_S0 scale linearly with s_w; kappa vs tau interpolated from joint348 M1 (linear through 0 below tau=1).
Weighted joint norm: kappa and the loop are invariant under diagonal rescaling (A vs S), t is already the optimal weight (346), so
no weight reduces the failing term -- printed as a check (Perron root of [[0,l0S],[lS0,0]] = sqrt(l0S lS0) for every weight).
Pure float => IND.  usage (from scripts/): python3 a352/o17norm352.py"""
import os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
ns = {}; exec(open(os.path.join(os.path.dirname(SC), 'assemble82.py')).read().split('out = []')[0], ns); v, zmax = ns['v'], ns['zmax']
J = json.load(open(os.path.join(SC, 'a348', 'joint348_K3_n160.json')))['M1']
jm = json.load(open(os.path.join(SC, 'a346', 'joint346_K3_n160_cn0.544.json')))
BUD = zmax(4*v['b']*v['Z2_A']*v['Y_int']); fp = 0.939890610659838; z_A = 0.0655; SMAX = 0.95
eAS = jm['Z_it_blocks']['AS']/jm['ell_0S']; eSA = jm['Z_it_blocks']['SA']/jm['ell_S0']; AA = jm['Z_it_blocks']['AA']
taus = np.array(sorted(float(t) for t in J)); key = {float(t): t for t in J}
def interp(field, tau):
    ys = np.array([J[key[t]][field] for t in taus])
    if tau <= 1: return ys[0]*tau if field in ('kappa', 'ell_0S') else ys[0]
    return float(np.interp(tau, taus, ys))
def ydir(tau):
    ys = np.array([max(val for k, val in J[key[t]]['y_dir'].items() if k != 'const') for t in taus]); return float(np.interp(max(tau, 1), taus, ys))
RHO = 1.30; SWF = (0.049 + 0.0519*RHO)/0.10
def z1(tau, swf, zs):
    l0S = interp('ell_0S', tau)*fp; lS0 = J['1.0']['ell_S0']*fp*swf
    kap = interp('kappa', tau)*fp**2*swf; gAS = interp('G_joint_AS_rel', tau)*fp
    ESA = eSA*lS0 + lS0*1.045*z_A; t = ESA/(SMAX-zs); Z1A = z_A + AA + t*eAS*l0S; kt = kap + t*gAS; y = ydir(tau)
    return 1-(1-Z1A)/math.sqrt((1+kt)*y), kap, t, kt, l0S, lS0
cases = [('n0 per N3, level 2, no loop (2.89/5.26)', 2.89/5.26), ('346 status quo (n0 = 5.26 still valid)', 1.0),
         ('break-even', None), ('n0 per L2_w, no loop (17.67/5.26)', 17.67/5.26), ('n0/(1-loop) per N3 (25.8/5.26)', 25.8/5.26),
         ('348 reading (tau 2.89, double count)', 2.89), ('wrong "full-state s_w" reading (0.75)', 0.75)]
out = [f"== 352: joint Z1 with re-derived O16/O17 units ; budget {BUD:.4f} ; s_w factor {SWF:.4f} (rho {RHO}) =="]
out.append(f"{'case':44s} {'tau_eff':>7s} {'Z_Sig':>8s} {'kappa':>7s} {'t':>6s} {'kappa_t':>8s} {'Z1eff':>8s} {'Z1eff(s_w .10)':>14s}")
for name, tau in cases:
    if tau is None:
        lo, hi = 0.3, 6.0
        for _ in range(60):
            mid = (lo+hi)/2; lo, hi = (mid, hi) if z1(mid, SWF, 0.0983)[0] < BUD else (lo, mid)
        out.append(f"{'break-even tau_eff (K1 n480, s_w corrected)':44s} {lo:7.3f}"); continue
    for zn, zs in (('K1 n480', 0.0983), ('K3 n320', 0.216)):
        r = z1(tau, SWF, zs); r0 = z1(tau, 1.0, zs)
        out.append(f"{name:44s} {tau:7.3f} {zn:>8s} {r[1]:7.4f} {r[2]:6.3f} {r[3]:8.4f} {r[0]:8.4f}{'*' if r[0] >= BUD else ' '} {r0[0]:13.4f}{'*' if r0[0] >= BUD else ' '}")
# weighted-norm check: loop Perron root and kappa invariant under A/S rescaling w
l0S, lS0 = J['2.89']['ell_0S'], J['2.89']['ell_S0']
pr = [max(abs(np.linalg.eigvals(np.array([[0, l0S*w], [lS0/w, 0]])))) for w in (0.1, 0.5, 1, 2, 10)]
out.append(f"weight check (tau 2.89): Perron root of [[0,l0S w],[lS0/w,0]] for w in 0.1..10 = {', '.join(f'{p:.4f}' for p in pr)} (invariant)")
out.append("(* = FAIL vs budget)  IND")
txt = "\n".join(out); print(txt); open(os.path.join(HERE, 'o17norm352.log'), 'w').write(txt+"\n")
