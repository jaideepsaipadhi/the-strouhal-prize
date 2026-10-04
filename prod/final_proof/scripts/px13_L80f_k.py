#!/usr/bin/env python3
"""181: 109's T* composites (lam_tcB, kap_c, r1) on L80f at k MATCHING the ratio measurements (env KS), m over env MS;
rho^ at X = 86*ratio.  Uses px13_tstar's functions with sigct_proxy.make_basis patched to L80f.  Float, IND."""
import sys, os, math, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'gal'))
import sigct_proxy as sp_, gal_basis as gb
from tailsplit_layout_defs import lay
E, p, _M = lay('L80f')
sp_.make_basis = lambda pfar=1.0: gb.RadialBasis(list(zip(E[:-1], E[1:])), [int(q) for q in p], lift_delta=1/128, lift_p=5)
import px13_tstar as px
from sigct_proxy import Setup, composites, Om
import a13b_fc_kp as fk
ks = [int(x) for x in os.environ.get('KS', '25,50,100,200,289').split(',')]
ms = [int(x) for x in os.environ.get('MS', '0,1,10,100,400,603').split(',')]
Su = Setup(80.5, 8); G_, CU = fk.MAIN[0], fk.MAIN[2]
print(f"# L80f T* composites, nJ={len(Su.keep)} nT={Su.T[0].shape[1]}", flush=True)
for k in ks:
    sup = dict(r1=0, r0=0, rho1=0, rho0=0)
    for m in ms:
        Mt = Su.mats(m); c = composites(Mt, k*Om); s = px.tstar(Mt, k*Om)
        for x in ('r1', 'r0'): sup[x] = max(sup[x], c[x])
        for x in ('rho1', 'rho0'): sup[x] = max(sup[x], s[x])
    lam = CU*sup['r1'] + G_*sup['r0']; kc = CU*sup['rho1'] + G_*sup['rho0']
    print(f"k={k:3d}: r1={sup['r1']:.4f} r0={sup['r0']:.4f} rho1'={sup['rho1']:.4f} rho0'={sup['rho0']:.4f} -> lam_tcB={lam:.3f} kap_c={kc:.3f} | "
          + "  ".join(f"rho^(X={X:.0f})={px.rho_hat(lam, kc, sup['r1'], X):.3f}" for X in (86, 98, 101)), flush=True)
