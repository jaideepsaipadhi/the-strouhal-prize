import scipy.sparse as sp
"""C1 + C2 + C3(core): THE PERIODIC ORBIT FROM Re_c TO Re = 50 BY AMPLITUDE CONTINUATION, ON THE VALIDATED OPERATOR.

C1  Seed from the analytic bordered root (hopfpt): Re_c, Om_0 and the null vector q of J(Re_c; i Om_0),
    normalised so <phi, q_om> = 1 with phi = q_om/|q_om|.
C2  orbit.resid already carries Galdi's eps-parametrisation: the complex amplitude row <phi, om_1> = eps
    fixes BOTH Om and Re, so the branch is a graph over eps (no sqrt fold). Each step: secant predictor in eps,
    CHORD Newton with the verified analytic Jacobian (ladjac, A4) factored once per step by sparse LU;
    the Jacobian is refreshed once if chord stalls; step halves on failure. Stop at Re >= 50, then a secant
    in eps puts Re = 50 exactly.
C3  Along the branch: |om_2|/|om_1| and |om_3|/|om_2| (near onset each ~ eps: the k-th harmonic enters at
    order eps^k). At Re = 50 the same point is re-solved with K+1 harmonics and the change in (Om, D, top
    harmonic) is reported -- the core truncation check. The middle band K < k <= k_0 is handled by
    c3tail.py (block-diagonal certificates about the mean flow), the far tail by Lemma 1.
USAGE: python3 -u corb.py Nr Nt Rn Rec K
"""
import sys, time, numpy as np, scipy.sparse.linalg as spla, scipy.sparse as sp
import steadyom, hopfom, hopfpt, orbit, ladjac

Nr, Nt, Rn, Rec, K = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5])
AM = 0.75
orbit.K = K; orbit.Nr = Nr; orbit.Nt = Nt; orbit.Rn = Rn; orbit.AM = AM
t0 = time.time()

# ---------- C1: seed
a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Rec, verbose=False, amap=AM)
F = hopfpt.fields(a, psi, om); B = hopfom.Bmat(a)
v, V = spla.eigs(hopfpt.Jl(a, F, 0.0), k=10, M=B, sigma=0.02+0.40j, which='LM')
i0 = [q for q in np.argsort(-v.real) if v[q].imag > 0.05][0]
b = B @ V[:, i0]; c = V[:, i0]
lam = hopfpt.root_lam(a, F, v[i0], b, c)
J = hopfpt.Jl(a, F, lam)
M = sp.bmat([[J, sp.csc_matrix(b[:, None])], [sp.csc_matrix(c.conj()[None, :]), None]]).tocsc()
rhs = np.zeros(M.shape[0], complex); rhs[-1] = 1.0
q = spla.spsolve(M, rhs)[:-1]
n = a.n
phi = q[n:2*n]/np.linalg.norm(q[n:2*n])
q = q/np.vdot(phi, q[n:2*n])
print("C1 seed: Re_c = %.6f  lam = %+.2e %+.8fi  St = %.6f  |J q|/|q| = %.1e  (%.0f s)"
      % (Rec, lam.real, lam.imag, lam.imag/np.pi, np.linalg.norm(J @ q)/np.linalg.norm(q), time.time()-t0), flush=True)

def pack(Kk, psi0, om0, ks, D, Om, Re):
    X = np.zeros(2*n*(Kk+1) + 3, complex)
    X[0:n] = psi0.ravel(); X[n:2*n] = om0.ravel()
    for k, (pk, ok) in ks.items():
        X[2*n*k:2*n*k+n] = pk; X[2*n*k+n:2*n*(k+1)] = ok
    X[-3], X[-2], X[-1] = D, Om, Re
    return X

def realify(X):
    X[0:2*n] = X[0:2*n].real; X[-3:] = X[-3:].real; return X

def realstep(J, Fv, Kk, X=None, eps=None):
    """Newton step over REAL unknowns u = [Re X ; Im X_harm]. ladjac's J is the REAL-direction derivative;
    the IMAGINARY-direction derivative is not i*J (conj couplings). Preconditioner = real-ified J;
    operator = exact directional derivative by central differences (F quadratic in fields); GMRES."""
    N = J.shape[0]; hc = np.arange(2*n, 2*n*(Kk+1))
    Jr = J.real.tocsc(); Ji = J.imag.tocsc()
    M = sp.vstack([sp.hstack([Jr, -Ji[:, hc]]), sp.hstack([Ji[hc, :], Jr[hc][:, hc]])]).tocsc()
    lu = spla.splu(M)
    def unpack(u):
        d = u[:N].astype(complex); d[hc] += 1j*u[N:]; return d
    def rpack(F): return np.concatenate([F.real, F.imag[hc]])
    rhs = -rpack(Fv)
    if X is None: return unpack(lu.solve(rhs))
    xs = max(np.abs(X).max(), 1.0)
    def Av(u):
        d = unpack(u); nd = np.abs(d).max()
        if nd == 0: return np.zeros_like(u)
        t = 1e-4*xs/nd
        return rpack(orbit.resid(a, X + t*d, eps, phi) - orbit.resid(a, X - t*d, eps, phi))/(2*t)
    A = spla.LinearOperator((len(rhs),)*2, matvec=Av); P = spla.LinearOperator((len(rhs),)*2, matvec=lu.solve)
    u, info = spla.gmres(A, rhs, M=P, rtol=1e-11, restart=30, maxiter=3)
    return unpack(u)

def newton(X, eps, Kk, maxit=8):
    """Full Newton (J refreshed every iteration). Converged when the STEP is at round-off relative to X and
    |F| < 1e-6: an absolute |F| < 1e-8 test sits at the residual floor set by the FD Re-column (~3e-8,
    A4) times cond(J) ~ 1e6/eps, and rejected good steps before."""
    orbit.K = Kk; Fv = orbit.resid(a, X, eps, phi); xs = np.abs(X).max(); trace = []
    for it in range(maxit):
        dX = realstep(ladjac.analytic_J(a, X, eps, phi, Kk).tocsr(), Fv, Kk, X, eps)
        X = realify(X + dX); Fv = orbit.resid(a, X, eps, phi)
        trace.append((np.abs(Fv).max(), np.abs(dX).max()/xs))
        if np.abs(dX).max() < 1e-6*xs and np.abs(Fv).max() < 1e-6:
            return X, np.abs(Fv).max(), it + 1
    print("      newton trace |F|, |dX|/|X|: " + "  ".join("%.1e/%.1e" % t for t in trace), flush=True)
    return X, 1.0, maxit

def norms(X, Kk):
    return [np.linalg.norm(X[2*n*k+n:2*n*(k+1)]) for k in range(Kk+1)]

# ---------- C2: eps continuation
X = pack(K, psi, om, {1: (0*q[:n], 0*q[n:2*n])}, D0, lam.imag, Rec)
hist = []; eps = 0.0; deps = 0.02
print("\nC2  eps-continuation (K=%d, N=%d)" % (K, 2*n*(K+1)+3))
print("   eps        Re          Om         St        C_D       |F|      |w2|/|w1|  |w3|/|w2|  its   t")
while True:
    e1 = eps + deps
    if len(hist) >= 2:
        (ea, Xa), (eb, Xb) = hist[-2], hist[-1]
        Xp = realify(Xb + (Xb - Xa)*(e1 - eb)/(eb - ea))
    elif len(hist) == 1:
        Xp = X.copy(); Xp[2*n:3*n] = e1*q[:n]; Xp[3*n:4*n] = e1*q[n:2*n]
    else:
        Xp = X.copy(); Xp[2*n:3*n] = e1*q[:n]; Xp[3*n:4*n] = e1*q[n:2*n]   # eps=0 is singular (Galdi divides by eps)
    Xn, res, its = newton(Xp, e1, K)
    if res > 1e-6:
        deps *= 0.5
        print("   step to eps=%.4f failed (|F|=%.1e), halving" % (e1, res), flush=True)
        if deps < 1e-4: print("   STALLED"); break
        continue
    eps = e1; hist.append((eps, Xn)); nm = norms(Xn, K)
    print("  %.4f  %10.5f  %.7f  %.6f  %.5f  %.1e   %.3e  %s  %2d  %4.0f"
          % (eps, Xn[-1].real, Xn[-2].real, Xn[-2].real/np.pi, Xn[-3].real, res, nm[2]/nm[1],
             ("%.3e" % (nm[3]/nm[2])) if K >= 3 else "   -    ", its, time.time()-t0), flush=True)
    if Xn[-1].real >= 50.0: break
    if len(hist) >= 3 and Xn[-1].real < hist[-2][1][-1].real:
        print("   Re DECREASING along the branch -> subcritical near here"); 
    deps = min(deps*1.5, 0.3)

# ---------- hit Re = 50 exactly (secant in eps)
if hist[-1][1][-1].real >= 50.0 and len(hist) >= 2:
    (ea, Xa), (eb, Xb) = hist[-2], hist[-1]
    for _ in range(8):
        e = ea + (50.0 - Xa[-1].real)*(eb - ea)/(Xb[-1].real - Xa[-1].real)
        Xe, res, _ = newton(realify(Xa + (Xb - Xa)*(e - ea)/(eb - ea)), e, K)
        ea, Xa, eb, Xb = eb, Xb, e, Xe
        if abs(Xe[-1].real - 50.0) < 1e-8: break
    nm = norms(Xe, K)
    print("\n*** ORBIT AT Re = %.8f : eps = %.6f  Om = %.8f  St = %.6f  C_D(mean) = %.6f  |F| = %.1e ***"
          % (Xe[-1].real, e, Xe[-2].real, Xe[-2].real/np.pi, Xe[-3].real, res), flush=True)
    print("    harmonic norms |om_k|: " + "  ".join("%.3e" % x for x in nm), flush=True)
    np.save("orbit_Re50_%dx%d_R%d_K%d.npy" % (Nr, Nt, int(Rn), K), Xe)
    np.save("orbit_Re50_phi_%dx%d_R%d.npy" % (Nr, Nt, int(Rn)), phi)
    # ---------- C3 core check: resolve with K+1
    K2 = K + 1; orbit.K = K2
    X2 = np.zeros(2*n*(K2+1) + 3, complex); X2[:2*n*(K+1)] = Xe[:-3]; X2[-3:] = Xe[-3:]
    X2, res2, _ = newton(X2, e, K2)
    nm2 = norms(X2, K2)
    print("\nC3 core check, K=%d -> %d at the same eps:" % (K, K2))
    print("    dOm = %.2e   dRe = %.2e   dC_D = %.2e   |om_%d| = %.3e (new top harmonic)   |F| = %.1e"
          % (abs(X2[-2]-Xe[-2]), abs(X2[-1]-Xe[-1]), abs(X2[-3]-Xe[-3]), K2, nm2[K2], res2), flush=True)
    print("    harmonic norms |om_k|: " + "  ".join("%.3e" % x for x in nm2), flush=True)
print("\n(total %.0f s)" % (time.time() - t0))
