#!/usr/bin/env python3
"""143 (tail choice): 91's proxy composites on the ENERGY-ORTHOGONAL tail T_perp (a-orthogonal complement of J, 97),
side by side with T_B and T* (109), on doc80's J and 91's truncated bubble tail (Lt=8).  Same Setup / formulas as
px13_tstar; only the tail representative changes:  C_perp = G^{-1} V^T (a-projection), t' = t - J C_perp, so
   V' = V - C^T G = 0      (nu-part of the Stokes cross vanishes: 97 item 7)
   S' = S - C^T M1         (b1 cross; the ik Om part survives)
   GT' = GT - V C - (V C)^T + C^T G C
and composites(Mt', kOm) gives sig, lamS, kapS, rho1, rho0 on T_perp.  rho^ via 91's recursion with
lam_tcB = lamS + C_U r1 + G r0, kap_c = kapS + C_U rho1 + G rho0, X = g_T (sin^2 = 1: no angle inflation).
Run: OMP_NUM_THREADS=1 python3 scripts/tc_rho_perp.py > scripts/tc_rho_perp.log  (~4 min). Float, IND."""
import sys, os, time, math
import numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sigct_proxy import Setup, composites, Om
import a13b_fc_kp as fk
from px13_tstar import rho_hat, tstar

def perp(Mt):
    G, GT, S, V, M1 = (Mt[x] for x in ('G', 'GT', 'S', 'V', 'M1'))
    C = sl.solve(G, V.T, assume_a='pos')
    VC = V @ C
    GTp = GT - VC - VC.T + C.T @ G @ C; GTp = (GTp + GTp.T)/2
    out = dict(Mt); out.update(GT=GTp, S=S - C.T @ M1, V=np.zeros_like(V))
    return out, np.abs(V - C.T @ G).max()/np.abs(V).max()

if __name__ == '__main__':
    pfar = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    t0 = time.time(); Su = Setup(pfar, 8)
    print(f"# T_perp vs T_B vs T* composites, doc80 p x{pfar}; setup {time.time()-t0:.0f}s", flush=True)
    G_, CU = fk.MAIN[0], fk.MAIN[2]
    keys = ('r1', 'r0', 'sig', 'lamS', 'kapS', 'rho1', 'rho0')
    sup = {t: {k: 0.0 for k in keys} for t in ('B', 'perp')}
    for m in (0, 400):
        Mt = Su.mats(m); Mp, res = perp(Mt)
        for k in (240, 289):
            cB = composites(Mt, k*Om); cP = composites(Mp, k*Om); s = tstar(Mt, k*Om)
            print(f"  k={k} m={m:3d} | T_B: " + " ".join(f"{x}={cB[x]:.4f}" for x in keys[2:]) +
                  f" | T_perp: " + " ".join(f"{x}={cP[x]:.4f}" for x in keys[2:]) + f" (a-cross resid {res:.1e})"
                  f" | T*: sig'={s['sig']:.3f} rho1'={s['rho1']:.4f} rho0'={s['rho0']:.4f} sin2={s['sin2']:.3f}", flush=True)
            for t, c in (('B', cB), ('perp', cP)):
                for x in keys: sup[t][x] = max(sup[t][x], c[x])
    for t in ('B', 'perp'):
        s = sup[t]; lam = s['lamS'] + CU*s['r1'] + G_*s['r0']; kc = s['kapS'] + CU*s['rho1'] + G_*s['rho0']
        lo, hi = 1.0, 5000.0
        for _ in range(50):
            mid = math.sqrt(lo*hi); (lo, hi) = (mid, hi) if rho_hat(lam, kc, s['r1'], mid) < 1 else (lo, mid)
        print(f"# {t}: sup " + " ".join(f"{x}={s[x]:.4f}" for x in keys) +
              f"\n#   lam_tcB={lam:.3f} kap_c={kc:.3f} rho^(g_T=86)={rho_hat(lam, kc, s['r1'], fk.gT):.3f}  X*(rho^=1)={lo:.1f}")
    print(f"# total {time.time()-t0:.0f}s")
