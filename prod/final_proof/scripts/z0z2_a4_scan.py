#!/usr/bin/env python3
"""69: theta_g scan (the assembler scans only theta_T, sigma_b) over sensitivity cases of z0z2_inputs_a4.json. Float. ~3 min.
Run: python3 scripts/z0z2_a4_scan.py scripts/z0z2_inputs_a4.json > scripts/z0z2_a4_scan.log"""
import sys, json, math, io, contextlib
sys.path.insert(0, '/root/cyl/prod/final_proof/scripts')
import z0z2_assemble as Z
cfg0 = json.load(open(sys.argv[1] if len(sys.argv) > 1 else '/root/cyl/prod/final_proof/scripts/z0z2_inputs_a4.json'))
def run(sets, label):
    best = None
    for x in range(-24, 25, 2):
        th = 10**(x/8)
        cfg = json.loads(json.dumps(cfg0))
        for k, v in list(sets.items()) + [('theta_g', th)]:
            cfg['params'][k]['value'] = v
        vals, stat, miss = Z.resolve(cfg['params'], True)
        for t in [10**(y/8) for y in range(-16, 41, 2)]:
            for sb in [10**(y/16) for y in range(-16, 49, 4)]:
                r = Z.assemble(cfg, vals, t, sb)
                m = Z.margin(r)
                key = (m, -r['Z0'])
                if best is None or key > best[0]:
                    best = (key, th, t, sb, r)
    (m, nz), th, t, sb, r = best
    Anorm = max(r['A'].values())
    tgt = (1-r['Z0'])**2/(2*r['Z2']*Anorm) if r['Z0'] < 1 else float('nan')
    rows = ", ".join(f"{k}={v:.3g}" for k, v in r['rows'].items())
    print(f"{label:48s} theta_g*={th:.3g} theta_T*={t:.3g} sigma_b*={sb:.3g} Z0={r['Z0']:.3g} [{rows}] Z2={r['Z2']:.3g} target={tgt:.3g} {'PASS' if m>0 else 'FAIL'}")
    return r
L10={'Sg': 0.379, 'beta_gt': 0.273, 'Lam_P': 10.0, 'rho': 0.234, 'mu_gt': 7.58, 'Sg_Tchain': 0.117}
L6={'Sg': 0.675, 'beta_gt': 0.585, 'Lam_P': 6.03, 'rho': 0.431, 'mu_gt': 14.0, 'Sg_Tchain': 0.215}
good=dict(kappa_QB=4.0, kappa_ctB=0.1, Ep_X=0.01)
cases = [
 ({}, "A1 joint, all plug-ins (kQB=1e3, kctB=2, Lam=4)"),
 ({'joint': 0}, "A0 GS,    all plug-ins"),
 (dict(L10, kappa_QB=4.0), "B1 joint, kQB=4, Lam=10"),
 (dict(L10, **good), "C1 joint, Lam=10, kQB=4, kctB=.1, Ep=.01"),
 (dict(L10, joint=0, **good), "C0 GS,    Lam=10, kQB=4, kctB=.1, Ep=.01"),
 (dict(L10, S_norm=0.3, **good), "D1 = C1 + ||S||=0.3"),
 (dict(L10, S_norm=0.3, z_ge=0.0, **good), "E1 = D1 + z_ge=0"),
 (dict(L6, S_norm=0.3, **good), "F1 = D1 at Lam=6.03"),
 (dict(L10, S_norm=0.3, **dict(good, kappa_QB=30.0)), "G1 = D1 with kQB=30"),
 (dict(L10, S_norm=0.3, E_collar_free=0, **good), "H1 = D1, design I (E up to R1)"),
]
for s_, l in cases: run(s_, l)
