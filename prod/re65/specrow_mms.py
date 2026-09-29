"""specrow_: manufactured-solution checks of the NON-interior rows of spec_core.Spec.resid
(wall psi, wall psi_xi, outer G (potential DtN + far field), outer F (Oseen DtN), drag, amplitude, phase/Re rows)
plus band-edge dealiasing of Spec.prod in phi and t.  Few-second run.  Does not modify spec_core.
"""
import numpy as np, sys
from scipy.special import kve
from spec_core import Spec
import omann

Re = 50.0; nu = 2/Re; lam = 1/(2*nu); Om = 0.3825

def field(S, fpsi, fom, D=0.0, Omv=Om, Rev=Re):
    """fpsi, fom: callables (t, xi, th) -> array on (NT,Nx,Np) mesh; th = theta(xi,phi)."""
    t = 2*np.pi*np.arange(S.NT)/S.NT
    T = t[:, None, None]; X = S.xi[None, :, None]; TH = S.theta[None, :, :]
    T, X, TH = np.broadcast_arrays(T, X, TH)
    return S.pack(fpsi(T, X, TH), fom(T, X, TH), D, Omv, Rev), T, X, TH

def rows(S, x, **kw):
    R = S.resid(x, **kw); nf = S.nf; s = (S.NT, S.Nx, S.Np)
    return R[:nf].reshape(s), R[nf:2*nf].reshape(s), R[2*nf:]

M = 3  # potential harmonic
# psi: uniform-stream far field + decaying potential harmonic (exact for the outer G row) + wall-matching pieces
def fpsi(T, X, TH):
    r = np.exp(X)
    return r*np.sin(TH) + (1+0.3*np.cos(T))*r**(-M)*np.sin(M*TH) + 0.2*np.sin(T)*r**(-1)*np.cos(TH)
def psi_xi_wall(T, TH):  # exact d/dxi at fixed theta, r = 1
    return np.sin(TH) - M*(1+0.3*np.cos(T))*np.sin(M*TH) - 0.2*np.sin(T)*np.cos(TH)
def psi_wall(T, TH): return fpsi(T, 0*T, TH)

def test_wall_and_outerG(N, Np, K):
    S = Spec(N, Np, K)
    x, T, X, TH = field(S, fpsi, lambda T, X, TH: 0*T)
    G, F, ex = rows(S, x, mode='steady')
    ew = np.abs(G[:, 0, :] - psi_wall(T[:, 0, :], TH[:, 0, :])).max()   # row should equal psi exactly... minus 0
    # the psi wall row is psi itself (target 0); compare to exact psi value
    ewx = np.abs(F[:, 0, :] - psi_xi_wall(T[:, 0, :], TH[:, 0, :])).max()
    eoG = np.abs(G[:, -1, :]).max()   # exact value 0 (D=0)
    # D column: exact contribution -Rn*ssrc*D
    x1 = x.copy(); x1[2*S.nf] = 1.0
    G1, _, _ = rows(S, x1, mode='steady')
    eD = np.abs((G1[:, -1, :] - G[:, -1, :]) + S.Rn*S.ssrc(Re)[None, :]).max()
    return ew, ewx, eoG, eD

def oseen_ring(S, k, m):
    """Exact Oseen vorticity e^{i k tau} e^{lam x} K_m(mu r) e^{i m th} (scaled), value and r d_r at r=Rn,
    on the outer ring theta grid.  lam_e = i k Om."""
    R = S.Rn; th = S.thL; mu = omann.mu_of(lam, 1j*k*Om)
    Km = kve(m, mu*R); Kp = -(kve(m-1, mu*R) + kve(m+1, mu*R))/2
    W = np.exp(lam*R*np.cos(th) - lam*R)*np.exp(1j*m*th)*Km * np.exp(-(mu-lam)*R)
    Wx = (lam*R*np.cos(th) + mu*R*Kp/Km)*W
    return W, Wx, mu

def test_outerF(N, Np, K, k=1, m=1):
    S = Spec(N, Np, K)
    W, Wx, mu = oseen_ring(S, k, m)
    sc = 1/np.abs(W).max(); W *= sc; Wx *= sc
    # om = Re[e^{ik tau}(W + (xi-L) Wx)] -- linear in xi, so Chebyshev d_xi exact; theta-dependence exact Oseen trace
    # (the wake map a(xi) varies with xi, so evaluate W as a function of theta, not phi): use analytic theta-interp
    def fom(T, X, TH):
        R = S.Rn; mu_ = mu
        Km = kve(m, mu_*R); Kp = -(kve(m-1, mu_*R) + kve(m+1, mu_*R))/2
        w = np.exp(lam*R*(np.cos(TH)-1))*np.exp(1j*m*TH)*Km*np.exp(-(mu_-lam)*R)*sc
        wx = (lam*R*np.cos(TH) + mu_*R*Kp/Km)*w
        return np.real(np.exp(1j*k*T)*(w + (X-S.L)*wx))
    x, T, X, TH = field(S, lambda T, X, TH: 0*T, fom)
    _, F, _ = rows(S, x, mode='steady')
    # exact-formula row: rs_k (om_xi - q2 om - tsin D_th om - cc D_th^2 om) with analytic theta derivatives
    th = S.thL; Rr = S.Rn
    lnW_th = -lam*Rr*np.sin(th) + 1j*m
    lnW_thth = -lam*Rr*np.cos(th)
    Wt = lnW_th*W; Wtt = (lnW_thth + lnW_th**2)*W
    q2, tsin, rs, cc = S.symbol(Re, 1j*k*Om)
    # symbol for harmonic k only; the -k harmonic is the conjugate (realness)
    rowk = rs*(Wx - q2*W - tsin*Wt - cc*Wtt)
    t = 2*np.pi*np.arange(S.NT)/S.NT
    exact = np.real(np.exp(1j*k*t)[:, None]*rowk[None, :])
    err = np.abs(F[:, -1, :] - exact).max()
    model = np.abs(rowk).max()/np.abs(rs*Wx).max()   # asymptotic-DtN modelling residual (relative), N-independent
    return err, model

def test_drag_amp(N, Np, K):
    S = Spec(N, Np, K)
    b, g = 0.7, -1.3
    fom = lambda T, X, TH: (b + g*X)*(np.sin(TH) + 0.4*np.sin(2*TH) + 0.5*np.cos(TH))*(1 + np.cos(T)) \
        + np.sin(T)*np.cos(3*TH)*(1+X)
    Dv = 0.123
    x, T, X, TH = field(S, lambda T, X, TH: 0*T, fom, D=Dv)
    _, _, ex = rows(S, x, mode='steady')
    rd_exact = Dv - nu*np.pi*(g - b)       # <(1+cos t)>_t = 1; int sin^2 = pi; other terms orthogonal
    e_drag = abs(ex[0] - rd_exact)
    e_ph = abs(ex[1] - Om) + abs(ex[2])     # steady mode: [rd, Om-0, Re-Retarget(=50)]
    # amplitude row: om = Re[e^{it} Z], hat_1 = Z/2
    rng = np.random.default_rng(1)
    phiref = rng.standard_normal(S.nf//S.NT) + 1j*rng.standard_normal(S.nf//S.NT)
    Zf = lambda X, TH: (1+X)*np.exp(1j*2*TH) + X**2*np.cos(TH)
    x2, T, X, TH = field(S, lambda T, X, TH: 0*T, lambda T, X, TH: np.real(np.exp(1j*T)*Zf(X, TH)), D=0.0)
    eps = 0.05
    _, _, ex2 = rows(S, x2, mode='eps', eps=eps, phiref=phiref)
    Z = Zf(X[0], TH[0]).ravel()/2
    a_ex = np.vdot(phiref, Z) - eps
    e_amp = abs(ex2[1] - a_ex.real) + abs(ex2[2] - a_ex.imag)
    _, _, ex3 = rows(S, x2, mode='Re', eps=eps, phiref=phiref, Retarget=47.0)
    e_re = abs(ex3[1] - (Re-47.0)) + abs(ex3[2] - a_ex.imag)
    return e_drag, e_ph, e_amp, e_re

def test_dealias(N, Np, K):
    S = Spec(N, Np, K); Mp = (Np-1)//2
    t = 2*np.pi*np.arange(S.NT)/S.NT; T = t[:, None, None]; P = S.phi[None, None, :]
    worst = 0.0
    for (p, q) in [(Mp, 0), (Mp, 1), (Mp//2, Mp - Mp//2), (Mp//2+1, Mp - Mp//2), (Mp, Mp), (Mp, -Mp+1), (Mp-1, Mp)]:
        for (kk, ll) in [(0, 0), (K, 0), (K, 1), (K, K), (K//2, K-K//2), (K, -K)]:
            A = np.cos(p*P + kk*T) + 0*S.xi[None, :, None]; B = np.cos(q*P + ll*T) + 0*S.xi[None, :, None]
            # exact: 0.5[cos((p+q)P+(k+l)T) + cos((p-q)P+(k-l)T)], keep only terms inside the band
            ex = 0*A
            for (sp_, st_) in [(p+q, kk+ll), (p-q, kk-ll)]:
                if abs(sp_) <= Mp and abs(st_) <= K: ex = ex + 0.5*np.cos(sp_*P + st_*T)
            worst = max(worst, np.abs(S.prod(A, B) - ex).max())
    return worst

if __name__ == '__main__':
    K = 3
    print("wall/outerG: N Np | psi-wall row | psi_xi-wall row | outer G (exact 0) | D column")
    for N, Np in [(12, 31), (16, 47), (24, 63), (32, 79), (40, 95)]:
        print(N, Np, " ".join("%.2e" % v for v in test_wall_and_outerG(N, Np, K)))
    print("outer F (Oseen trace, k=1,m=1 and k=0,m=2 and k=2,m=1): Np | disc err (vs exact formula) | rel DtN model resid")
    for Np in [31, 47, 63, 79, 95, 127]:
        out = [test_outerF(16, Np, K, k, m) for (k, m) in [(1, 1), (0, 2), (2, 1)]]
        print(Np, " ".join("%.2e/%.2e" % o for o in out))
    print("border: N Np | drag | Om,Re rows(steady) | amp | Re-mode")
    for N, Np in [(12, 31), (24, 63), (40, 95)]:
        print(N, Np, " ".join("%.2e" % v for v in test_drag_amp(N, Np, K)))
    print("dealias band edge: Np K | max err")
    for Np, KK in [(31, 3), (47, 5), (63, 4), (95, 7)]:
        print(Np, KK, "%.2e" % test_dealias(8, Np, KK))
