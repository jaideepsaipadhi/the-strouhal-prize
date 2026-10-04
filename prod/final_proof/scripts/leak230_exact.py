"""230: exact per-mode norm of Pi_1 and Pi_2 on ring fields z supported in S2 (float FD, IND). Log grid x = log r on [0, log R2],
H = {eta: eta = eta_x = 0 at both ends}, ||v||^2 = 2pi int e^{-2x}(eta_xx - m^2 eta)^2 dx (= ||grad v||^2, v = grad^perp(eta e^{im th})).
Z = functionals depending on eta|S2 only; class Gram S = Schur complement. Pi_2 z = A(z) g, A(z) = z(t) (t = phi_m on S2),
g(v) = -2pi int chit2 h (Delta_m eta) r dr, h = r^{-m} (m>=1), 1 (m=0).  Reports kappa=sqrt(t'St), ||g||, ||Pi_2||=kappa||g||,
||Pi_1|| = sqrt(max gen. eig), triangle 1+kappa||g||.  usage: python3 leak230_exact.py [n=6000] [edgeN]"""
import numpy as np, scipy.linalg as sl, sys
n = int(sys.argv[1]) if len(sys.argv) > 1 else 6000
R2 = 100.; a0, a1, ra, rb = 20., 24., 28.9, 34.7; L = np.log(rb/ra)
X = np.log(R2); h = X/n; x = np.linspace(0, X, n+1); r = np.exp(x)
t = np.clip((x - np.log(ra))/L, 0, 1); chit2 = 3*t*t - 2*t**3
xi = x[2:-2]; ri = r[2:-2]; N = n - 3            # unknowns nodes 2..n-2; clamped: eta_0 = eta_1 = 0 at both ends (1st-order eta_x = 0)
def ops(m):
    # rows: nodes 1..n-1 (Delta eta evaluated there, eta_0=eta_1=eta_{n-1}=eta_n=0); cols: unknown nodes 2..n-2 -> codim-2 range
    Lm = np.zeros((n-1, N)); j = np.arange(N)
    Lm[j+1, j] = -2/h**2 - m*m; Lm[j, j] += 1/h**2; Lm[j+2, j] += 1/h**2
    w = 2*np.pi*np.exp(-2*x[1:-1])*h                  # energy weight at row nodes
    K = Lm.T @ (w[:, None]*Lm)
    return Lm, K
for m in [int(s) for s in (sys.argv[2:] or ['0','1','2','3','4','5','6','8','10','12'])]:
    Lm, K = ops(m)
    hh = np.ones(N) if m == 0 else ri**(-m)
    hr = np.ones(n-1) if m == 0 else r[1:-1]**(-m)
    gvec = -2*np.pi*h*(Lm.T @ (chit2[1:-1]*hr))   # g(v) = gvec . eta   (r dr = e^{2x} dx, Delta = e^{-2x} Lm)
    Sidx = np.where((ri >= a0*np.exp(-h*1.01)) & (ri <= a1*np.exp(h*1.01)))[0]
    Oidx = np.setdiff1d(np.arange(N), Sidx)
    KSS, KSO, KOO = K[np.ix_(Sidx, Sidx)], K[np.ix_(Sidx, Oidx)], K[np.ix_(Oidx, Oidx)]
    S = KSS - KSO @ sl.solve(KOO, KSO.T, assume_a='pos')
    tS = np.log(ri[Sidx])/(2*np.pi) if m == 0 else (ri[Sidx]**m - ri[Sidx]**-m)/(4*np.pi*m)
    eg = sl.solve(K, gvec, assume_a='pos'); G = gvec @ eg; bS = eg[Sidx]
    kap = np.sqrt(tS @ S @ tS)
    Sinv = sl.inv(S); Sinv = (Sinv + Sinv.T)/2
    Q = Sinv - (np.outer(tS, bS) + np.outer(bS, tS)) + G*np.outer(tS, tS)
    lam = sl.eigh(Q, Sinv, eigvals_only=True)[-1]
    lam2 = sl.eigh(G*np.outer(tS, tS), Sinv, eigvals_only=True)[-1]
    print(f"m={m:3d}: kappa {kap:.5g}  ||g|| {np.sqrt(G):.5g}  ||Pi2|| {np.sqrt(lam2):.4f} (=kappa||g|| {kap*np.sqrt(G):.4f})  "
          f"||Pi1|| {np.sqrt(lam):.4f}  triangle {1+kap*np.sqrt(G):.4f}", flush=True)
