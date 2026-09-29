"""A4 + A5 -- IS THE LADDER RESIDUAL CONSISTENT WITH THE VALIDATED ROWS, AND IS ladjac ITS DERIVATIVE?

A5 (rows): orbit.resid builds the harmonic-k rows at lam_e = i k Om; after this session's patches (j2-
consistent symbol, 2nd-order Woods) nothing has checked them. A4 (Jacobian): ladjac.analytic_J assembles
every field block from omann.assemble (validated by D2). If J equals the real-direction derivative of
orbit.resid, then (i) ladjac is right and (ii) resid's rows ARE the validated assemble rows -- one test
closes both.

THE PREVIOUS VERIFICATION'S BLIND SPOT, AVOIDED: jverify's seed test had om_2 = 0, so every coupling
through U[k+j], O[k+j] with k+j=2 was multiplied by zero. Here EVERY harmonic is populated with a random
smooth field, so all couplings are live. Real-direction central differences (resid is not holomorphic:
it contains conj for negative harmonics), sampled per block, worst relative column error per block.
"""
import numpy as np, omann, steadyom, orbit, ladjac

K = 2; Nr, Nt, Rn, AM = 16, 16, 8.0, 0.60
orbit.K = K; orbit.Nr = Nr; orbit.Nt = Nt; orbit.Rn = Rn; orbit.AM = AM
rng = np.random.default_rng(1)
Re, Om = 40.0, 0.40
a, psi0, om0, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
n = a.n; N = 2*n*(K+1) + 3

def smooth(amp):
    XI, T = np.meshgrid(a.xi, a.th, indexing='ij')
    f = np.zeros_like(XI, dtype=complex)
    for p in range(1, 4):
        c = rng.standard_normal(2) + 1j*rng.standard_normal(2)
        f += (c[0]*np.cos(p*T) + c[1]*np.sin(p*T))*np.exp(-XI)*(1 - np.exp(-2*XI))
    return amp*f

X = np.zeros(N, complex)
X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
for k in (1, 2):
    X[2*n*k:2*n*k+n] = smooth(0.05/k).ravel()
    X[2*n*k+n:2*n*(k+1)] = smooth(0.2/k).ravel()
X[-3] = D0; X[-2] = Om; X[-1] = Re
phi = X[3*n:4*n]/np.linalg.norm(X[3*n:4*n])

F = lambda Y: orbit.resid(a, Y, 0.0, phi)
J = ladjac.analytic_J(a, X, 0.0, phi, K).tocsc()
print("||om_2||/||om_1|| = %.3f  (second harmonic populated)" % (np.linalg.norm(X[5*n:6*n])/np.linalg.norm(X[3*n:4*n])))

blocks = [("psi_0", 0), ("om_0", n), ("psi_1", 2*n), ("om_1", 3*n), ("psi_2", 4*n), ("om_2", 5*n)]
print("\n block    worst rel. column error (analytic J vs central FD, 12 sampled columns)")
for name, off in blocks:
    worst = 0.0
    cols = off + rng.choice(np.arange(n//4, n - n//4), 12, replace=False)
    for c in cols:
        h = 1e-6*max(1.0, abs(X[c]))
        e = np.zeros(N, complex); e[c] = h
        fd = (F(X + e) - F(X - e))/(2*h)
        an = J[:, c].toarray().ravel()
        worst = max(worst, np.linalg.norm(an - fd)/max(np.linalg.norm(fd), 1e-300))
    print("  %-6s   %.3e" % (name, worst), flush=True)
for name, c in (("D", N-3), ("Om", N-2), ("Re", N-1)):
    h = 1e-6*max(1.0, abs(X[c])); e = np.zeros(N, complex); e[c] = h
    fd = (F(X + e) - F(X - e))/(2*h); an = J[:, c].toarray().ravel()
    print("  %-6s   %.3e" % (name, np.linalg.norm(an - fd)/max(np.linalg.norm(fd), 1e-300)), flush=True)
