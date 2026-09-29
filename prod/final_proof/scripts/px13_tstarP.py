#!/usr/bin/env python3
"""109 (px13): Poincare constant on T* vs T_B (proxy, truncated tail Lt=8): Lam = 1/sqrt(sup ||grad t||^2/||A t||^2),
b1(t,t) = <zeta_t, zeta_t> (91 identity <u, A u> = ||grad u||^2 = <zeta,zeta>). This is the g_T input that 78-T/71 use
(X <= g_T ||f||, Z_n <= Y_n / Lam_P).  Run: OMP_NUM_THREADS=1 python3 scripts/px13_tstarP.py [pfar] (~2-4 min). Float, IND."""
import sys, numpy as np, scipy.linalg as sl, scipy.sparse as sps
from sigct_proxy import Setup, Om, nu
pfar = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
Su = Setup(pfar, 8)
for m in (0, 400):
    Mt = Su.mats(m); D = sps.diags; r = Su.r
    F = Su.T; zT = -(F[2] + D(1/r) @ F[1] - D(m*m/r**2) @ F[0]); W = D(Su.w)
    STT = (zT.T @ W @ zT).toarray()
    G, GT, S, V, M1 = (Mt[x] for x in ('G', 'GT', 'S', 'V', 'M1'))
    for k in (240, 289):
        kOm = k*Om; Bm = 1j*kOm*S + nu*V; L = 1j*kOm*M1 + nu*G
        C = np.conj(sl.solve(L, Bm.T))
        VC = V @ C; GTp = GT - VC - VC.conj().T + C.conj().T @ G @ C; GTp = (GTp+GTp.conj().T)/2
        SC = S @ C; B1p = STT - SC - SC.conj().T + C.conj().T @ M1 @ C; B1p = (B1p+B1p.conj().T)/2
        lb = sl.eigh(STT, GT, eigvals_only=True).max(); ls = sl.eigh(B1p, GTp, eigvals_only=True).max()
        print(f"p x{pfar} m={m} k={k}: Lam(T_B)={1/np.sqrt(lb):.2f}  Lam(T*)={1/np.sqrt(ls):.2f}", flush=True)
