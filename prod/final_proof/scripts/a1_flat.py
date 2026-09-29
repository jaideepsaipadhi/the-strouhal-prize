# 66_OUTER_EDGE §4: flat-collar per-mode model of the high-m sector at r = 100. FLOAT, INDICATIVE (model).
# y = 100 - r (inward), tangential wavenumber kappa = m/100, constant U with outflow component U_n = U.n_out,
# time frequency om = Omega*k.  Vorticity form: zeta = -(psi'' - kappa^2 psi),
#     g = (i(om + kappa U_t) + U_y d_y - nu(d_y^2 - kappa^2)) zeta,  U_y = -U_n.
# C = sup ||grad zeta||_{L2(0,Y)} / ||g 1_[0,Y]||_{H^-1(R)}; ||curl f||_{H^-1} <= ||f|| so C bounds L2(f) -> ||Delta u||.
# BC at y=0:  'T' transparent (exact flat exterior DtN: match the two decaying exterior modes),
#             'D' Dirichlet psi = psi' = 0 (the energy tail + a velocity lift, no psi'' freedom),
#             'D3' psi = psi' = psi'' = 0 (the C1(b) tail alone; over-determined -> reported as a PG check).
# BC at y=Y: transparent into the interior (no artificial layer).
# Usage: python3 a1_flat.py      (~1 min)
import numpy as np, scipy.linalg as sl
nu = 2/65; a = 1/(2*nu); Om = 0.42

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

def roots(kap, Un, Ut, om):
    Uy = -Un; ac = 1j*(om + kap*Ut)
    d = np.sqrt(Uy**2 + 4*nu*(ac + nu*kap**2) + 0j)
    s1 = (Uy + d)/(2*nu); s2 = (Uy - d)/(2*nu)
    sp = s1 if s1.real > 0 else s2; sm = s2 if s1.real > 0 else s1
    return sp, sm

def model(kap, Un, Ut, om, bc0='T', N=110, Y=None):
    Y = Y or max(2.0, 14.0/kap)
    x, D = cheb(N); y = (1 - x)*Y/2          # y[0]=0 ... y[N]=Y
    D = -D*2/Y; D2 = D@D; I = np.eye(N+1); w = ccw(N)*Y/2
    Uy = -Un; ac = 1j*(om + kap*Ut)
    Z = np.zeros((N+1, N+1))
    # unknowns w=(psi, zeta)
    E1 = np.hstack([D2 - kap**2*I, I])                      # zeta + (psi''-k^2 psi) = 0
    Lz = ac*I + Uy*D - nu*(D2 - kap**2*I)
    sp, sm = roots(kap, Un, Ut, om)
    def trace_rows(i):  # rows giving (psi, psi', zeta, zeta') at node i
        R = np.zeros((4, 2*(N+1)), complex)
        R[0, i] = 1; R[1, :N+1] = D[i]; R[2, N+1+i] = 1; R[3, N+1:] = D[i]; return R
    def transp(i, s, kk):
        v1 = np.array([1, kk, 0, 0], complex); v2 = np.array([1, s, -(s**2 - kap**2), -s*(s**2 - kap**2)])
        V = np.stack([v1, v2], 1); Nn = sl.null_space(V.T)          # rows n with n.v = 0
        return Nn.T @ trace_rows(i)
    if bc0 == 'T':
        B0 = transp(0, sp, kap)
    elif bc0 == 'D':
        B0 = trace_rows(0)[:2]
    elif bc0 == 'D3':
        R = trace_rows(0); B0 = np.vstack([R[0], R[1], R[2] + 0])   # psi''(0)=0 <=> zeta(0)=0 when psi(0)=0
    BY = transp(N, sm, -kap)
    C = np.vstack([E1.astype(complex), B0, BY])
    Nsp = sl.null_space(C)
    if Nsp.shape[1] == 0: return np.nan
    zeta = Nsp[N+1:]; g = Lz @ zeta
    # data norm: <g, K^{-1} g>_w, K = -D2 + k^2 Dirichlet
    # whole-line H^-1 of g*1_[0,Y]: the optimal test decays like e^{-kappa|y|} outside -> Robin ends
    # (weak Galerkin form: exterior tails contribute kappa|phi(0)|^2 + kappa|phi(Y)|^2)
    K = D.T @ (w[:, None]*D) + kap**2*np.diag(w); K[0, 0] += kap; K[-1, -1] += kap
    Wg = w[:, None]*g
    G = Wg.conj().T @ np.linalg.solve(K, Wg); G = (G + G.conj().T)/2
    dz = D @ zeta
    S = dz.conj().T @ (w[:, None]*dz) + kap**2*zeta.conj().T @ (w[:, None]*zeta); S = (S + S.conj().T)/2
    ev = sl.eigh(G, S, eigvals_only=True)          # min ||g||^2/||grad zeta||^2
    return 1/np.sqrt(max(ev.min().real, 1e-300))

if __name__ == "__main__":
    print("nu = %.5f, 1/nu = %.3f, a = 1/(2nu) = %.3f" % (nu, 1/nu, a))
    print("\n[1] orbit angular content at r=100, Oseen-wake Gaussian model: |w_m|/|w|_max ~ exp(-m^2/(2 a r))")
    for mm in (100, 200, 300, 400, 600, 800, 1000):
        print("   m=%5d  exp(-m^2/(2ar)) = %.2e" % (mm, np.exp(-mm**2/(2*a*100))))
    print("\n[2] dropping psi''=0 at r=100 for the angular tail: outflow boundary term / viscous term <= 1/(sqrt2 nu kappa)")
    for mm in (400, 603, 1000, 3000, 11500):
        print("   m=%6d  kappa=%7.2f  ratio=%.3f  (needs <~0.2)" % (mm, mm/100, 1/(np.sqrt(2)*nu*mm/100)))
    print("\n[3] flat per-mode inverse bound C (sup ||grad zeta|| / ||g||_-1); whole-line value is exactly 1/nu = %.2f" % (1/nu))
    print("   kappa   U_n    k*Om  |  T (transparent)   D (psi=psi'=0)   D/T")
    for kap in (4.0, 6.03, 10.0, 20.0, 60.0):
        for Un, Ut in ((1.0, 0.0), (0.0, 1.0), (-1.0, 0.0), (0.7071, 0.7071)):
            for om in (0.0, 42.0):
                cT = model(kap, Un, Ut, om, 'T'); cD = model(kap, Un, Ut, om, 'D')
                print("  %6.2f  %5.2f  %5.1f  |  %10.3f       %12.3f   %8.2f" % (kap, Un, om, cT, cD, cD/cT), flush=True)
    print("\n[4] resolution check (kappa=6.03, U_n=1, om=0):", [round(model(6.03, 1.0, 0.0, 0.0, 'D', N=n), 3) for n in (70, 110, 150)],
          [round(model(6.03, 1.0, 0.0, 0.0, 'T', N=n), 3) for n in (70, 110, 150)])
    print("\n[5] lift self-term: psi''-lift of width delta has outflow/viscous ratio ~ delta*|U_n|/(2 nu) = %.2f*delta -> delta <= %.4f for 0.3" % (1/(2*nu), 0.3*2*nu))
