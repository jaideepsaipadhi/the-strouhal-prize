#!/usr/bin/env python3
"""118 (tsb): transfer constant from T_B to T* for the tail inverse.
rc2 = lambda_max(GT', GT) = sup_{t in T_B} ||A(t - Jc t)||^2 / ||A t||^2   (Pi*: T_B -> T*, t -> t - J c(t)).
Lemma 118-A: g_T(T*) <= rc2 * g_T(T_B)  (one rc from output, one from datum pull-back). Also reports
lambda_min(GT',GT), sin2, and rho^ at X = rc2*86. Float, IND (proxy of 109 sec 1.3).
Run: OMP_NUM_THREADS=1 python3 scripts/tsb_ratio.py [pfar] > scripts/tsb_ratio_p<pfar>.log"""
import sys, os, math, time, warnings
import numpy as np, scipy.linalg as sl
warnings.filterwarnings('ignore')
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sigct_proxy import Setup, composites, Om, nu
import a13b_fc_kp as fk
from px13_tstar import tstar, rho_hat

def rc(Mt, kOm):
    G, GT, V, M1 = Mt['G'], Mt['GT'], Mt['V'], Mt['M1']
    S = Mt['S']; Bm = 1j*kOm*S + nu*V; L = 1j*kOm*M1 + nu*G
    C = np.conj(sl.solve(L, Bm.T)); VC = V @ C
    GTp = GT - VC - VC.conj().T + C.conj().T @ G @ C; GTp = (GTp + GTp.conj().T)/2
    ev = sl.eigh(GTp, (GT + GT.T)/2, eigvals_only=True).real
    return ev.max(), ev.min()

if __name__ == '__main__':
    pfar = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    t0 = time.time(); Su = Setup(pfar, 8)
    rmax = 0; sup = dict(r1=0, r0=0, rho1=0, rho0=0); smin = 1
    for m in (0, 100, 219, 400, 603):
        Mt = Su.mats(m)
        for k in (200, 240, 265, 289):
            a, b = rc(Mt, k*Om); c = composites(Mt, k*Om); s = tstar(Mt, k*Om)
            rmax = max(rmax, a); smin = min(smin, s['sin2'])
            for x in ('r1', 'r0'): sup[x] = max(sup[x], c[x])
            for x in ('rho1', 'rho0'): sup[x] = max(sup[x], s[x])
            print(f"k={k} m={m:3d}  rc2={a:.4f}  lmin={b:.4f}  sin2={s['sin2']:.3f}", flush=True)
    G_, CU = fk.MAIN[0], fk.MAIN[2]
    lam = CU*sup['r1'] + G_*sup['r0']; kc = CU*sup['rho1'] + G_*sup['rho0']
    print(f"# max rc2 = {rmax:.4f}; lam={lam:.3f} kap_c={kc:.3f} min sin2={smin:.3f}")
    for X in (fk.gT, fk.gT*math.sqrt(rmax), fk.gT*rmax):
        print(f"  rho^(X={X:.1f}) = {rho_hat(lam, kc, sup['r1'], X):.3f}")
    print(f"# {time.time()-t0:.0f}s")
