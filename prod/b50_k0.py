"""b50 item: certified ||J(0)^-1 P|| (k=0 block, same scaled pair as b23sweep48) about the STEADY solution
at Re in argv (default 46.34444 50.0). Identical to b23sweep48.py for k=0 except Re. PROPOSED only; not run by b50."""
import sys, time, numpy as np, scipy.sparse as sp, steadyom, hopfpt, d5fast
Nr, Nt, Rn = 64, 48, 100.0
for Re in [float(x) for x in (sys.argv[1:] or ["46.34444", "50.0"])]:
    t = time.time()
    a, psi, om, D, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=0.75)
    F = hopfpt.fields(a, psi, om); n = a.n; rv = np.repeat(a.r, Nt)
    x1 = rv*np.cos(np.tile(a.th, Nr)); Wt = np.sqrt(1+rv)*np.sqrt(1+rv-x1)
    Dr = sp.diags(np.concatenate([np.ones(n), Wt**4, [1.0]])); Dc = sp.diags(np.concatenate([rv, np.ones(n), [1.0]]))
    N, kk, rho, b, dt = d5fast.certify((Dr @ hopfpt.Jl(a, F, 0j) @ Dc).tocsc(), Nt)
    print("Re=%.5f rho<=%.1e b0<=%.2f %s (%.0fs)" % (Re, rho, b, "INVERTIBLE" if rho < 1 else "FAIL", time.time()-t), flush=True)
