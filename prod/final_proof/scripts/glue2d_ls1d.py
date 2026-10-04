# 62 §4: 1-D calibration of the Schur Peclet rule, Galerkin core vs LEAST-SQUARES core, at level 1 (H1, as 47) and level 2 (H2).
# Model of 47 §5.3 (zero-mean U = dU cos(x/R), R = 20, sig = 0.044): L u = i sig u - nu u'' + (U u)'.
# LS core: C = (L J)^+ in the Y-norm (Y = H^-1 at level 1, L2 at level 2); I - C L = 0 on J still holds, so Z0 = max(kct/thT, ||S||).
# Prints ||S|| exact and the certifiable bound ||L_tc C L|_T|| / gamma_T.  FLOAT, INDICATIVE.  < 2 min.
import numpy as np
nu = 2/65
def run(R, dU, M, lev, core, B=120, mean=0.0):
    Mb = M+B; m = np.arange(-Mb, Mb+1); xi = m/R; n = len(m)
    L = np.diag(1j*0.044 + nu*xi**2 + 1j*xi*mean).astype(complex)
    for s in (1, -1):
        idx = np.arange(n); j = idx-s; ok = (j >= 0) & (j < n); L[idx[ok], j[ok]] += 1j*xi[idx[ok]]*dU/2
    h = np.maximum(np.abs(xi), 1/R)**lev          # X-weight (H^lev), Y-weight = X-weight / xi^2 ; use scaled operator
    Ah = (L/ (np.maximum(np.abs(xi),1/R)**(2-lev))[:, None]) / h[None, :]   # Y->l2 scaling (H^{lev-2}), X->l2 (H^lev)
    c = np.abs(m) <= M; t = ~c
    Acc, Act, Atc, Att = Ah[np.ix_(c, c)], Ah[np.ix_(c, t)], Ah[np.ix_(t, c)], Ah[np.ix_(t, t)]
    if core == "G":
        X = np.linalg.solve(Acc, Act)
    else:
        Z = np.linalg.pinv(Ah[:, c]); X = Z @ Ah[:, t]
    P = Atc @ X; S = np.linalg.solve(Att, P)
    gam = np.linalg.eigvalsh((Att+Att.conj().T)/2)[0]
    return np.linalg.norm(S, 2), np.linalg.norm(P, 2)/gam
print("zero-mean U = dU cos(x/R), R = 20, dU = 1.  Pe_D = dU/(nu Lam)")
print(" lev core |  Lam=4 (Pe 8.1)   Lam=8 (4.1)   Lam=16 (2.0)  Lam=32 (1.0)   [||S|| exact / certifiable]")
for lev in (1, 2):
    for core in ("G", "LS"):
        row = []
        for Lam in (4, 8, 16, 32):
            s, b = run(20, 1.0, int(Lam*20)-1, lev, core); row.append(f"{s:6.3f}/{b:6.3f}")
        print(f"  {lev}   {core:2s}  | " + "   ".join(row), flush=True)
print("mean + variation U = 1 + cos (47 row 1), level 2")
for core in ("G", "LS"):
    row = []
    for Lam in (4, 8, 16, 32):
        s, b = run(20, 1.0, int(Lam*20)-1, 2, core, mean=1.0); row.append(f"{s:6.3f}/{b:6.3f}")
    print(f"  2   {core:2s}  | " + "   ".join(row), flush=True)
