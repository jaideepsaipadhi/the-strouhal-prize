import sys, numpy as np
sys.path.insert(0,'/root/cyl/prod'); import spec_core
def mkS(N, K=1, warp=True):
    S = spec_core.Spec(N, N+1, K); S.set_conj(on=False)
    if not warp:
        S.a[:] = 0; S.a1[:] = 0; A=S.a[:,None]; cp=np.cos(S.phi)[None]; S.Th = 1-A*cp; S.c = 0*S.Th; S.theta = S.phi[None]+0*A
    return S
def ops(S):
    Nx, Np = S.Nx, S.Np; n = Nx*Np
    Dx = np.kron(S.Dx, np.eye(Np))
    Dp = np.kron(np.eye(Nx), S.Dphi)
    Th = S.Th.ravel(); c = S.c.ravel()
    Dt = Dp/Th[:,None]; Dxt = Dx + c[:,None]*Dp
    return Dxt, Dt
def linop(S, k, Om, nu, base='pot', wall='orig', PW=None):
    Nx, Np = S.Nx, S.Np; n = Nx*Np
    Dxt, Dt = ops(S); L2 = Dxt@Dxt + Dt@Dt
    th = S.theta.ravel(); xi = np.repeat(S.xi, Np); E2 = np.exp(2*xi)
    if PW is not None: P0, W0 = PW
    elif base == 'pot': P0 = 2*np.sinh(xi)*np.sin(th); W0 = 0*xi
    else: P0 = 0*xi; W0 = 0*xi
    P0x, P0t, W0x, W0t = Dxt@P0, Dt@P0, Dxt@W0, Dt@W0
    I = np.eye(n)
    G = np.hstack([L2, np.diag(E2)])
    Fo = nu*L2/E2[:,None] - (P0t[:,None]*Dxt - P0x[:,None]*Dt)/E2[:,None] - 1j*k*Om*I
    Fp = -(W0x[:,None]*Dt - W0t[:,None]*Dxt)/E2[:,None]
    F = np.hstack([Fp, Fo]).astype(complex)
    A = np.vstack([G.astype(complex), F])
    w = np.arange(Np); o = n + w; ow = n*0
    A[w] = 0; A[w, w] = 1                     # psi=0 at wall
    A[n+w] = 0; A[n+w, :n] = Dxt[w]           # psi_xi = 0
    ot = (Nx-1)*Np + w
    A[ot] = 0; A[ot, ot] = 1; A[n+ot] = 0; A[n+ot, n+ot] = 1
    return A
