# 79_OUTER_EDGE_V2 §2: inverse bound of the high-m trace-lift sector on the REAL annulus (polar geometry, U = U0 e1
# with its true theta-dependence, all modes m > M_far coupled through cos/sin theta).  FLOAT, INDICATIVE.
#
# Model (66 §4.3 'D', block-triangular Dirichlet lift): unknown vorticity zeta = -Lap psi on r in [100-Y, 100],
#   psi = psi_r = 0 at r = 100 (the lift carries the trace; psi'' = omega(100) is FREE), psi = psi_r = 0 at 100-Y,
#   g = (i om + U.grad - nu Lap) zeta,  modes m = M+1 .. M+Nm (the sector compression P_{>M} L P_{>M}),
#   C := sup ||grad zeta||_{L2} / ||g||_{H^-1_0}  >=  sup ||Delta u|| / ||f||_{L2}   (g = curl f, ||curl f||_{-1} <= ||f||).
#   H^-1_0 is the dual of H^1_0 of the computational annulus (smaller than the whole-plane H^-1: conservative).
# U = grad^perp(U0 r s(r) sin theta): U_r = U0 s cos(theta), U_theta = -U0 (s + r s') sin(theta), div U = 0 exactly;
#   s = 1 on y = 100 - r <= 1, quintic taper to 0 on y in [1, 2]: the inner boundary then has U.n = 0 (no artificial
#   outflow layer at r = 100 - Y); the high-m fields live in y < 0.2 (e^{-kappa y}, kappa >= 6), so the taper region
#   only receives data placed there, whose response obeys the boundary-term-free energy identity (<= 1/nu).
# Checks: (i) coupling off, U_r frozen = U0 per mode (the flat 'D' model + curvature) must reproduce a1_flat's 111.6
#   at kappa = 6.03, U_n = 1; (ii) N and Nm convergence.
# Usage: python3 a1b_lift.py     (~6-9 min on the 2-core box)
import sys, time
import numpy as np, scipy.linalg as sl, scipy.sparse as sp
from scipy.sparse.linalg import eigsh
nu = 2/65; Om = 0.42

def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N); c = np.ones(N+1); c[0] = c[-1] = 2; c *= (-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T; dX = X - X.T; D = np.outer(c, 1/c)/(dX + np.eye(N+1)); D -= np.diag(D.sum(1)); return x, D
def ccw(N):
    th = np.pi*np.arange(N+1)/N; w = np.zeros(N+1); v = np.ones(N-1)
    if N % 2 == 0:
        w[0] = w[-1] = 1/(N**2-1)
        for k in range(1, N//2): v -= 2*np.cos(2*k*th[1:-1])/(4*k**2-1)
        v -= np.cos(N*th[1:-1])/(N**2-1)
    else:
        w[0] = w[-1] = 1/N**2
        for k in range(1, (N-1)//2+1): v -= 2*np.cos(2*k*th[1:-1])/(4*k**2-1)
    w[1:-1] = 2*v/N; return w

def taper(y):
    t = np.clip(y - 1.0, 0, 1); S = 10*t**3 - 15*t**4 + 6*t**5; dS = 30*t**2 - 60*t**3 + 30*t**4
    return 1 - S, dS          # s(y), and ds/dy = -dS  ->  ds/dr = +dS (r = 100 - y)

def lift_bound(M, Nm, U0, om, N=80, Y=2.5, coupled=True, nev=2):
    x, Dx = cheb(N); y = (1 - x)*Y/2; r = 100 - y
    D = (2/Y)*Dx; D2 = D@D; I = np.eye(N+1)
    w = ccw(N)*Y/2*r                                  # r dr weights
    s, dsdr = taper(y)
    if not coupled: s = np.ones_like(s); dsdr = np.zeros_like(s)
    T = s + r*dsdr
    ms = np.arange(M + 1, M + Nm + 1)
    inner = np.arange(1, N)                           # H^1_0 test nodes
    Zs, Ss, Bs = [], [], []
    for m in ms:
        C = np.zeros((N + 1 + 4, 2*(N + 1)))
        C[:N+1, :N+1] = D2 + np.diag(1/r)@D - np.diag(m*m/r**2); C[:N+1, N+1:] = I
        C[N+1, 0] = 1; C[N+2, :N+1] = D[0]; C[N+3, N] = 1; C[N+4, :N+1] = D[N]
        Z = sl.null_space(C)[N+1:]                    # zeta-part of the admissible (psi, zeta)
        Zs.append(Z)
        Sm = D.T@np.diag(w)@D + np.diag(w*m*m/r**2)
        Ss.append(Z.conj().T@Sm@Z)
        K = (D.T@np.diag(w)@D + np.diag(w*m*m/r**2))[np.ix_(inner, inner)]
        Wi = np.diag(w)[inner]                        # (N-1) x (N+1): g -> weighted interior values
        Bs.append(Wi.T@np.linalg.solve(K, Wi))       # g^H B g = ||g||^2_{H^-1_0}
    nz = Zs[0].shape[1]; n = Nm*nz
    # operator blocks  g_m = sum_m' L_{m m'} zeta_m'
    rows = []
    for i, m in enumerate(ms):
        diag = 1j*om*I + (U0*s[:, None]*D if not coupled else 0) - nu*(D2 + np.diag(1/r)@D - np.diag(m*m/r**2))
        blk = {i: diag@Zs[i]}
        if coupled:
            if i > 0:
                blk[i-1] = (0.5*U0*s[:, None]*D - np.diag(U0*T*(m - 1)/(2*r)))@Zs[i-1]
            if i < Nm - 1:
                blk[i+1] = (0.5*U0*s[:, None]*D + np.diag(U0*T*(m + 1)/(2*r)))@Zs[i+1]
        rows.append(blk)
    # G = Lop^H B Lop, assembled blockwise (bandwidth 2 in m)
    Gb = {}
    for i in range(Nm):
        for a_, A in rows[i].items():
            BA = Bs[i]@A
            for b_, Bm in rows[i].items():
                Gb[(b_, a_)] = Gb.get((b_, a_), 0) + Bm.conj().T@BA
    G = sp.bmat([[sp.csr_matrix(Gb[(p, q_)]) if (p, q_) in Gb else None for q_ in range(Nm)] for p in range(Nm)], format='csc')
    S = sp.block_diag(Ss, format='csc')
    G = (G + G.conj().T)/2; S = (S + S.conj().T)/2
    vals = eigsh(G, k=nev, M=S, sigma=0, which='LM', return_eigenvectors=False)
    lmin = np.min(vals.real)
    return 1/np.sqrt(lmin)

if __name__ == "__main__":
    t0 = time.time()
    print("nu = %.5f  1/nu = %.3f" % (nu, 1/nu))
    print("\n[1] validation: coupling off, U_r frozen = U0 on every mode (flat 'D' model + curvature, one mode block)")
    for M in (602,):
        for U0 in (1.0,):
            c = lift_bound(M, 1, U0, 0.0, coupled=False)
            print(f"   m={M+1} (kappa={(M+1)/100:.2f}) U_n={U0}: C = {c:.3f}   (a1_flat 'D': 111.606)   ({time.time()-t0:.0f}s)", flush=True)
    print("\n[2] REAL annulus, all modes m > M_far coupled by U = U0 e1 (theta-dependent U_n = U0 cos theta)")
    print("   M_far   Nm    N   U0    k   |  C (sup ||grad zeta|| / ||g||_{H^-1_0})")
    runs = [(603, 60, 80, 1.0, 0), (603, 120, 80, 1.0, 0), (603, 200, 80, 1.0, 0), (603, 120, 110, 1.0, 0),
            (603, 120, 80, 1.25, 0), (603, 120, 80, 1.0, 100), (400, 120, 80, 1.0, 0)]
    for (M, Nm, N, U0, k) in runs:
        c = lift_bound(M, Nm, U0, Om*k, N=N)
        print(f"   {M:5d} {Nm:5d} {N:4d} {U0:5.2f} {k:4d}   |  {c:9.3f}   ({time.time()-t0:.0f}s)", flush=True)
    print("done %.0fs" % (time.time() - t0))
