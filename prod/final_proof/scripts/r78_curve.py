#!/usr/bin/env python3
"""84 (r78) -- best target F*(f) as the collar constants (C_TA, E_x) are scaled by f -> 0, chosen norm SP1, alpha = 1.
Shows the zero-collar CEILING and its binding Z2 terms.  FLOAT, INDICATIVE.   Run: python3 scripts/r78_curve.py 290 > scripts/r78_curve_290.log
"""
import sys, os, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r78_param as R, r78_nk as N, r78_thresh as T, r78_main as M
K = int(sys.argv[1]) if len(sys.argv) > 1 else 290
r = R.run(1.0, K, 'SP1')
print(f"84 r78_curve.py K_E={K} SP1 alpha=1: C_TA={r['C_TA']:.4g} E_x={r['E_x']:.4g}")
for eps in (1e-5, 1e-7):
    for ov in ({}, dict(lam_tc=0.3, lam_gc=0.3, kappa_ct=0.3, beta=0.3)):
        for f in (1.0, 1e-1, 1e-2, 1e-3, 1e-4, 0.0):
            v = N.vals_for(r, dict(N.P4, Ep_X=eps, **ov)); v['cP'] = 0.0; v['MPf'] = 1.0
            v = T.scaled(v, f, f); b = M.best(v)
            lt = M.lipS_terms(v, b['th']); top = sorted(lt.items(), key=lambda x: -x[1])[:3]
            print(f"  eps={eps:.0e} {'P5-type' if ov else 'P4'} f={f:.0e}: Z0={b['Z0']:.3g} F*={b['F']:.3g} Z2={b['Z2']:.3g} (S {b['z2']['S']:.3g}, T {b['z2']['T']:.3g}, G {b['z2']['G']:.3g}) "
                  f"||A||={b['An']:.3g} th={tuple(round(x, 3) for x in b['th'])} a_SS={b['a']['SS']:.3g} Lip S/T/E={b['lip']['S']:.3g}/{b['lip']['T']:.3g}/{b['lip']['E']:.3g} top Lip_S: " +
                  ", ".join(f"{k}={x:.3g}" for k, x in top), flush=True)
