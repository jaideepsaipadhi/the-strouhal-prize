"""D3 closeout run: k=2 (and k=0) certificates with the wake-resolving angular grid, R = 100, 150, 200.
Reports unweighted ||A^{-1}P|| and the weighted one (om-row data weighted by (1+r)^-2, i.e. physical forcing)."""
import sys, os, numpy as np, scipy.sparse as sp, d5fast
Nr, Nt, Re, Om = 64, int(sys.argv[2]), 47.86, 0.3696
for Rn in map(float, sys.argv[1].split(',')):
    for k in (0, 2):
        A = d5fast.J_at(Nr, Nt, Rn, Re, 1j*k*Om); n = Nr*Nt
        r = np.repeat(np.exp(np.linspace(0, np.log(Rn), Nr)), Nt)
        N, kk, rho, b, dt = d5fast.certify(A, Nt)
        W = sp.diags(np.concatenate([np.ones(n), 1/(1+r)**2, [1.0]]))          # data weight
        N, kk, rho2, bw, dt2 = d5fast.certify((sp.diags(1/W.diagonal()) @ A).tocsc(), Nt)  # (W^-1 A)^-1 = A^-1 W
        print("R%-4g Nt=%d k=%d  N=%d  rho<=%.1e  ||A^-1 P|| <= %.4g   weighted <= %.4g  (%.0fs)" % (Rn, Nt, k, N, max(rho, rho2), b, bw, dt+dt2), flush=True)
