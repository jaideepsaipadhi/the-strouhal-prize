#!/usr/bin/env python3
"""assemble348.py -- assemble346 rerun with the k=0 block calibrated to Theorem A (joint348 M1, scalar transfer TAU).
kappa_t, E_AS, t now measured at each TAU (joint348 json); Y_A recomputed with the joint inverse: factor y_dir (smooth k=0 residual
profile, worst over {x^-1/2, e^-s/2, x^-1, trace}; 'const' reported separately) instead of (1+kappa_t).
NK: (1 - Z1_A^J)^2 (1-eta) >= thr K_tr (1+kappa_t) * y   =>  Z1_eff = 1 - (1-Z1_A^J)/sqrt((1+kappa_t) y)  vs budget 0.1327.
Pure float => IND."""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); A346 = os.path.join(os.path.dirname(HERE), 'a346')
ns = {}; exec(open(os.path.join(os.path.dirname(os.path.dirname(HERE)), 'assemble82.py')).read().split('out = []')[0], ns); v, zmax = ns['v'], ns['zmax']
J = json.load(open(os.path.join(HERE, 'joint348_K3_n160.json'))); jm = json.load(open(os.path.join(A346, 'joint346_K3_n160_cn0.544.json')))
BUD = zmax(4*v['b']*v['Z2_A']*v['Y_int']); fprop = 0.939890610659838; z_A = 0.0655; SMAX = 0.95
eAS = jm['Z_it_blocks']['AS']/jm['ell_0S']; eSA = jm['Z_it_blocks']['SA']/jm['ell_S0']; AA = jm['Z_it_blocks']['AA']
ZS = {'K1 n480': 0.0983, 'K3 n320': 0.216}
out = [f"== assemble348: Theorem-A-calibrated k=0 block (scalar transfer TAU) ; budget {BUD:.4f} =="]
out.append(f"{'TAU':>7s} {'Z_Sig':>8s} {'l0S':>7s} {'kappa':>7s} {'t':>6s} {'Z1_A^J':>7s} {'kappa_t':>8s} {'y_dir':>6s} {'Z1eff(y)':>9s} {'Z1eff p1':>9s} {'Z1eff p2':>9s}")
for ts, r in J['M1'].items():
    tau = float(ts); l0S = r['ell_0S']*fprop; lS0 = r['ell_S0']*fprop
    # kappa scales with the product amplitude: measured at A1 0.113; propagated amplitude => factor fprop^2 to first order
    kap = r['kappa']*fprop**2; gAS = r['G_joint_AS_rel']*fprop
    y = max(val for k, val in r['y_dir'].items() if k != 'const')
    for zn, zs in ZS.items():
        ESA = eSA*lS0+lS0*1.045*z_A; t = ESA/(SMAX-zs); EAS = eAS*l0S; Z1A = z_A+AA+t*EAS
        kt = kap+t*gAS   # kappa_t = kappa + t ||L_A^-1 B Sigma^-1||/b  (346 convention)
        ze = lambda f: 1-(1-Z1A)/math.sqrt(f)
        flag = lambda z: '*' if z >= BUD else ' '
        z_y, z1, z2 = ze((1+kt)*y), ze(1+kt), ze((1+kt)**2)
        out.append(f"{tau:7.2f} {zn:>8s} {l0S:7.3f} {kap:7.4f} {t:6.3f} {Z1A:7.4f} {kt:8.4f} {y:6.3f} {z_y:9.4f}{flag(z_y)} {z1:9.4f}{flag(z1)} {z2:9.4f}{flag(z2)}")
# threshold TAU* (linear interpolation of Z1eff(y) at K1 n480)
out.append("(* = FAIL)  Z1eff(y): b_J once in Z2-term, Y_A direct with joint inverse (factor y_dir); p1/p2 as in 346")
txt = "\n".join(out); print(txt); open(os.path.join(HERE, 'assemble348.log'), 'w').write(txt+"\n")
