"""85 (A1 part 1): K_E from the mean-flow-relative Neumann theorem (85 Thm 1), INDICATIVE.
theta(k) = (1+delta)*(Ct*rho1(k) + Gt*rho0(k)),  rho1 <= sqrt((rho0 + Gs_bar*rho0^2)/nu)   [85 Lemma 2, PROVED]
rho0(k) = ||L_k(Ubar)^{-1}||_{H->H}: model = kappa * Oseen symbol bound (free stream speed Uinf=1), kappa = non-normality factor.
Also: Kbar = start of the analytic Ubar-only energy tail (85 Lemma 3) where no rho0 certificate is needed."""
import numpy as np, sys
nu, Om, alpha = 2/65, 0.42, 0.5
def rho_oseen(w, U=1.0):
    # sup over xi of 1/|i w + i U xi1 + nu |xi|^2|, and of |xi|/|..| (whole-plane symbol; xi2 = 0 is optimal for rho0)
    if (w, U) in _C: return _C[(w, U)]
    x1 = np.linspace(-3*w/U - 5, 3*w/U + 5, 40001); d1 = np.abs(1j*(w + U*x1) + nu*x1**2)
    x1c = np.linspace(-3*w/U - 5, 3*w/U + 5, 1201); x2 = np.linspace(0, 3*np.sqrt(w/nu) + 3*w/U, 301)
    X1, X2 = np.meshgrid(x1c, x2, indexing='ij'); d = np.abs(1j*(w + U*X1) + nu*(X1**2 + X2**2))
    _C[(w, U)] = ((1/d1).max(), (np.hypot(X1, X2)/d).max()); return _C[(w, U)]
_C = {}
def energy_rho0(k, G, Gs, C):
    # 85 Lemma 3 (= 59 level 0 for a single harmonic, Ubar only): rho0 <= sqrt(1+s^2)/(s(kOm - c(s)))
    best = np.inf
    for s in np.geomspace(1e-3, 1e2, 400):
        c = G + Gs/s + s*C**2/(4*nu)
        if k*Om > c: best = min(best, np.sqrt(1+s*s)/(s*(k*Om - c)))
    return best
def theta(k, Ct, Gt, Gsb, kappa, K):
    r0, _ = rho_oseen(k*Om); r0 *= kappa
    r1 = np.sqrt((r0 + Gsb*r0**2)/nu)
    dlt = (1 + 25/K)**alpha - 1
    return (1+dlt)*(Ct*r1 + Gt*r0), r0, r1
if __name__ == '__main__':
    print("[0] Oseen symbol rho0, rho1 vs k (Uinf=1):")
    for k in (10, 20, 30, 40, 60, 80, 120, 200):
        a, b = rho_oseen(k*Om); print("  k=%4d w=%6.2f rho0=%.4f (1/w=%.4f) rho1=%.3f (1/(nu w)=%.3f, 1/(2sqrt(nu w))=%.3f)" % (k, k*Om, a, 1/(k*Om), b, 1/(nu*k*Om), .5/np.sqrt(nu*k*Om)))
    print("[1] K_E(q) = min K s.t. sup_{k>=K} theta(k) <= q; model rho0 = kappa*Oseen; rho1 from Lemma 2")
    ks = np.arange(8, 400)
    rows = []
    for Ct, Gt in ((0.25, 1.0), (0.25, 2.0), (0.4, 2.0), (0.5, 2.0), (0.5, 3.0)):
        for Gsb in (3.3, 6.0):
            for kappa in (1, 2, 4, 8):
                out = []
                for q in (0.5, 0.75):
                    th = np.array([theta(k, Ct, Gt, Gsb, kappa, max(k, 26))[0] for k in ks])
                    ok = [K for K in ks if th[ks >= K].max() <= q]
                    out.append(ok[0] if ok else None)
                print("  Ct=%.2f Gt=%.1f Gs_bar=%.1f kappa=%d : K_E(1/2)=%s K_E(3/4)=%s" % (Ct, Gt, Gsb, kappa, out[0], out[1]), flush=True)
    print("[2] Kbar: start of the Ubar-only analytic energy tail (rho0 cert needed only on [K_E, Kbar)); need theta(k)<=q with energy rho0")
    for Gb, Gsb, Cb in ((6.6, 3.3, 1.5), (7.0, 6.0, 1.5), (12, 12, 1.75)):
        for Ct, Gt in ((0.25, 2.0), (0.5, 2.0)):
            Kb = None
            for k in range(20, 1500):
                r0 = energy_rho0(k, Gb, Gsb, Cb)
                if not np.isfinite(r0): continue
                r1 = np.sqrt((r0 + Gsb*r0**2)/nu); th = ((1+25/k)**alpha)*(Ct*r1 + Gt*r0)
                if th <= 0.5: Kb = k; break
            cstar = Gb + Cb*np.sqrt(Gsb/nu)
            print("  Gbar=%.1f Gs_bar=%.1f Cbar=%.2f Ct=%.2f Gt=%.1f: c*=%.1f (kOm=c* at k=%d); Kbar(theta<=1/2)=%s; energy rho0(Kbar)=%.4f" % (
                Gb, Gsb, Cb, Ct, Gt, cstar, int(cstar/Om), Kb, energy_rho0(Kb, Gb, Gsb, Cb) if Kb else np.nan), flush=True)
