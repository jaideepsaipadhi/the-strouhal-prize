#!/usr/bin/env python3
"""181: rho^ on L80f as a function of the time-tail threshold K (the joint T+E-hat block starts at k = K - 25):
composites at k = K - 25 (the band's worst, r1 ~ k^-1/2), a13b_fc_kp.K set to K, X = 86 (T*_L ratio ~1 for k >= 100). IND."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'gal'))
import sigct_proxy as sp_, gal_basis as gb
from tailsplit_layout_defs import lay
E, p, _M = lay('L80f')
sp_.make_basis = lambda pfar=1.0: gb.RadialBasis(list(zip(E[:-1], E[1:])), [int(q) for q in p], lift_delta=1/128, lift_p=5)
import px13_tstar as px, a13b_fc_kp as fk
from sigct_proxy import Setup, composites, Om
Su = Setup(80.5, 8); G_, CU = fk.MAIN[0], fk.MAIN[2]
for K in [int(x) for x in os.environ.get('KL', '126,150,191,240,290').split(',')]:
    k = K - 25; sup = dict(r1=0, r0=0, rho1=0, rho0=0)
    for m in (0, 1, 10, 100, 400, 603):
        Mt = Su.mats(m); c = composites(Mt, k*Om); s = px.tstar(Mt, k*Om)
        for x in ('r1', 'r0'): sup[x] = max(sup[x], c[x])
        for x in ('rho1', 'rho0'): sup[x] = max(sup[x], s[x])
    lam = CU*sup['r1'] + G_*sup['r0']; kc = CU*sup['rho1'] + G_*sup['rho0']
    fk.K = K
    print(f"K={K:3d} (k={k}): lam_tcB={lam:.3f} kap_c={kc:.3f} r1={sup['r1']:.4f} | rho^(X=86)={px.rho_hat(lam, kc, sup['r1'], 86.0):.3f}  rho^(X=98)={px.rho_hat(lam, kc, sup['r1'], 98.0):.3f}", flush=True)
