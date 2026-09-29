import sys, numpy as np, scipy.sparse as sp, d5fast
Nr, Nt, Re = 64, 48, 47.86
for Rn in (100.0, 200.0):
    A = d5fast.J_at(Nr, Nt, Rn, Re, 0.0); n = Nr*Nt
    rr = np.exp(np.linspace(0, np.log(Rn), Nr)); r = np.repeat(rr, Nt); th = np.tile(np.arange(Nt), Nr)
    dc = np.concatenate([r, np.ones(n), [1.0]]); dr = np.concatenate([np.ones(n), (1+r)**2, [1.0]])
    S = np.abs(np.linalg.inv((sp.diags(dr) @ A @ sp.diags(dc)).toarray())); S[:, :Nt] = 0
    rs = S.sum(1); i = int(np.argmax(rs)); typ = ["psi/r", "om", "D"][min(i//n, 2)]
    print("R%g worst %.1f  output %s at r=%.1f  |  top-5 row types: %s" % (Rn, rs[i], typ, r[i % n] if i < 2*n else 0,
          [(["psi/r","om","D"][min(j//n,2)], round(float(r[j % n]),1) if j < 2*n else 0, round(float(rs[j]),1)) for j in np.argsort(-rs)[:5]]))
    m = S[i, n:2*n].reshape(Nr, Nt).sum(1); p = S[i, :n].reshape(Nr, Nt).sum(1)
    print("   data mass: om %.1f (half by r<=%.1f), psi %.1f, D-row %.1f" % (m.sum(), rr[np.searchsorted(np.cumsum(m)/m.sum(), .5)], p.sum(), S[i, -1]))
