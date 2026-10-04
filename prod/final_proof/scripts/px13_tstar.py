#!/usr/bin/env python3
"""109 (px13): 91's proxy composites on the ADJOINT-STOKES-ORTHOGONAL tail T* (91 sec 3.6(a)) -- the numbers REFEREE v22
(99/91 item 5) says are missing from the '0.84' variant: rho1, rho0 on T*, sigma_ct', and the a-angle sin^2(J, T*).
T* = { t - J c(t) : <(ik Om + nu A) y, A t'> = 0  for all y in J },  t in 91's truncated bubble tail (Lt).
With Bm = ik Om S + nu V (tail rows x core cols, 91's matrix), L = ik Om M1 + nu G (core Stokes matrix):
   conj(C) = L^{-1} Bm^T  (nJ x nT);   t' = t - J C
   GT'  = GT - V C - (V C)^H + C^H G C                  (a-Gram of T*)
   Bm'  = Bm - C^T L                                    (forward cross <(ikOm+nuA)t', A y>, the L_ct^S datum)
   check: adjoint cross (L_tc^S)  Bm^T - L conj(C) ... = 0
   sin^2 = lambda_min( (GT - V G^-1 V^T) , GT' )        (a-angle between J and T*)
   rho_i' = ||M_i^{1/2} L^{-1} Bm'^T GT'^{-1/2}||, sig' = ||GT'^{-1/2} Bm' G^{-1/2}||, lamS' = kapS' = 0.
Then rho^ via 91's recursion (a13b_rho_v3) with kap_c = C_U rho1' + G rho0', lam_tcB = C_U r1 + G r0,
and g_T inflated by 1/sin (62-type oblique bound) and 1/sin^2 (pessimistic).
Run: OMP_NUM_THREADS=1 python3 scripts/px13_tstar.py [pfar] > scripts/px13_tstar_p<pfar>.log  (~3-6 min). Float, IND."""
import sys, os, math, time
import numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from sigct_proxy import Setup, half, composites, Om, nu
import a13b_fc_kp as fk
from a13b_rho_v3 import bandY3

def tstar(Mt, kOm):
    G, GT, S, V, M1, M0 = (Mt[x] for x in ('G', 'GT', 'S', 'V', 'M1', 'M0'))
    Bm = 1j*kOm*S + nu*V; L = 1j*kOm*M1 + nu*G
    lu = sl.lu_factor(L)
    C = np.conj(sl.lu_solve(lu, Bm.T))
    adj = Bm.T - L @ np.conj(C)                                  # must vanish
    VC = V @ C
    GTp = GT - VC - VC.conj().T + C.conj().T @ G @ C; GTp = (GTp + GTp.conj().T)/2
    Bmp = Bm - C.T @ L
    Sch = GT - V @ sl.solve(G, V.T); Sch = (Sch + Sch.T)/2
    sin2 = sl.eigh(Sch, GTp, eigvals_only=True).min().real
    LTp = sl.cholesky(GTp, lower=True)
    iLT = lambda A: sl.solve_triangular(LTp, A, lower=True)
    LG, L1, L0 = half(G), half(M1), half(M0)
    nrm = lambda A: np.linalg.norm(A, 2)
    sig = nrm(iLT(Bmp) @ sl.solve_triangular(LG, np.eye(G.shape[0]), lower=True).T)
    Y = sl.lu_solve(lu, iLT(Bmp).T)
    return dict(sig=sig, rho1=nrm(L1.T @ Y), rho0=nrm(L0.T @ Y), sin2=sin2,
                adj=np.abs(adj).max()/max(np.abs(Bm).max(), 1e-300))

def rho_hat(lam, kc, r1, X):
    Y, kp = bandY3(fk.MAIN, lam, kc, X=X)
    cnn = r1*math.sqrt(fk.nu*(fk.K-25)*fk.Om)
    return fk.loop(fk.MAIN, Y[0], Y[1], lam, cnn, X=X)['rho']

if __name__ == '__main__':
    pfar = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    t0 = time.time(); Su = Setup(pfar, 8)
    print(f"# T* composites, doc80 p x{pfar} on r>=28, nJ={len(Su.keep)}, nT={Su.T[0].shape[1]}; setup {time.time()-t0:.0f}s", flush=True)
    G_, CU = fk.MAIN[0], fk.MAIN[2]
    sup = dict(r1=0, r0=0, rho1=0, rho0=0, sig=0, rho1B=0, rho0B=0); smin = 1.0
    for m in (0, 100, 400, 603):
        Mt = Su.mats(m)
        for k in (240, 289):
            c = composites(Mt, k*Om); s = tstar(Mt, k*Om)
            print(f"  k={k} m={m:3d} | T_B: sig={c['sig']:.3f} lamS={c['lamS']:.3f} kapS={c['kapS']:.3f} rho1={c['rho1']:.4f} rho0={c['rho0']:.4f}"
                  f" | T*: sig'={s['sig']:.3f} rho1'={s['rho1']:.4f} rho0'={s['rho0']:.4f} sin2={s['sin2']:.3f} (adj-cross resid {s['adj']:.1e})"
                  f" | r1={c['r1']:.4f} r0={c['r0']:.4f}", flush=True)
            for x in ('r1', 'r0'): sup[x] = max(sup[x], c[x])
            for x in ('rho1', 'rho0', 'sig'): sup[x] = max(sup[x], s[x])
            sup['rho1B'] = max(sup['rho1B'], c['rho1']); sup['rho0B'] = max(sup['rho0B'], c['rho0'])
            smin = min(smin, s['sin2'])
    lam = CU*sup['r1'] + G_*sup['r0']; kc = CU*sup['rho1'] + G_*sup['rho0']
    kcB = CU*sup['rho1B'] + G_*sup['rho0B']
    print(f"\n# sup: r1={sup['r1']:.4f} r0={sup['r0']:.4f} | T*: rho1'={sup['rho1']:.4f} rho0'={sup['rho0']:.4f} sig'={sup['sig']:.3f} min sin2={smin:.3f}")
    print(f"# lam_tcB (T*: lamS=0) = {lam:.3f};  kap_c(T*) = {kc:.3f}  [91's 0.84 row used T_B's rho: kap_c = {kcB:.3f}]")
    for lab, X in (("g_T (as 91's 0.84 row)", fk.gT), ("g_T/sin", fk.gT/math.sqrt(smin)), ("g_T/sin^2", fk.gT/smin)):
        print(f"   rho^ [{lab}, X={X:.1f}] = {rho_hat(lam, kc, sup['r1'], X):.3f}   (with T_B rho's: {rho_hat(lam, kcB, sup['r1'], X):.3f})")
    print(f"# total {time.time()-t0:.0f}s")
