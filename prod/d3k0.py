import sys, numpy as np, scipy.sparse as sp, d5fast
Nr, Nt, Re = 64, 48, 47.86
for Rn in map(float, sys.argv[1].split(',')):
    A = d5fast.J_at(Nr, Nt, Rn, Re, 0.0); n = Nr*Nt
    r = np.repeat(np.exp(np.linspace(0, np.log(Rn), Nr)), Nt)
    for lab, p in (("psi/r", 1), ("psi/(r log(e+r))", 2)):
        dc = np.concatenate([r if p == 1 else r*np.log(np.e + r), np.ones(n), [1.0]])
        dr = np.concatenate([np.ones(n), (1+r)**2, [1.0]])
        N, kk, rho, b, dt = d5fast.certify((sp.diags(dr) @ A @ sp.diags(dc)).tocsc(), Nt)
        print("R%-4g k=0  output %-18s data om*(1+r)^-2   bound <= %.4g  (rho %.1e, %.0fs)" % (Rn, lab, b, rho, dt), flush=True)
