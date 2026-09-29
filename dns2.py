"""psi-omega DNS for flow past a unit cylinder (rebuild of the lost dns.py).
s = ln r uniform, 4th-order FD in s; Fourier in theta (2/3 dealiased); CN viscous + AB2 advection.
Coupled (psi, omega) solve per theta-mode with psi = psi_r = 0 at r=1 (no-slip), psi = free stream, omega = 0 at r=R.
Sponge sigma(r) (omega -> 0) on r > 0.6 R.  nu = 2/Re (radius-based Re)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla

def d_mats(n, h):
    """4th-order first/second derivative matrices on a uniform grid (one-sided near ends)."""
    D1 = sp.lil_matrix((n, n)); D2 = sp.lil_matrix((n, n))
    c1 = np.array([1, -8, 0, 8, -1]) / 12; c2 = np.array([-1, 16, -30, 16, -1]) / 12
    o1 = np.array([-25, 48, -36, 16, -3]) / 12; o2 = np.array([35, -104, 114, -56, 11]) / 12
    b1 = np.array([-3, -10, 18, -6, 1]) / 12;  b2 = np.array([11, -20, 6, 4, -1]) / 12
    for i in range(n):
        if 2 <= i <= n - 3:
            for j, c in enumerate(c1): D1[i, i - 2 + j] = c
            for j, c in enumerate(c2): D2[i, i - 2 + j] = c
        elif i == 0:
            for j, c in enumerate(o1): D1[i, j] = c
            for j, c in enumerate(o2): D2[i, j] = c
        elif i == 1:
            for j, c in enumerate(b1): D1[i, j] = c
            for j, c in enumerate(b2): D2[i, j] = c
        elif i == n - 2:
            for j, c in enumerate(b1): D1[i, n - 1 - j] = -c
            for j, c in enumerate(b2): D2[i, n - 1 - j] = c
        else:
            for j, c in enumerate(o1): D1[i, n - 1 - j] = -c
            for j, c in enumerate(o2): D2[i, n - 1 - j] = c
    return D1.tocsr() / h, D2.tocsr() / h**2

class DNS:
    def __init__(s_, Nr, Nt, R, Re, dt, sponge=0.6, sigmax=1.0):
        s_.Nr, s_.Nt, s_.R, s_.nu, s_.dt = Nr, Nt, R, 2.0 / Re, dt
        s_.s = np.linspace(0, np.log(R), Nr); s_.h = s_.s[1] - s_.s[0]; s_.r = np.exp(s_.s)
        s_.th = 2 * np.pi * np.arange(Nt) / Nt; s_.m = np.fft.rfftfreq(Nt, 1 / Nt)
        s_.D1, s_.D2 = d_mats(Nr, s_.h)
        h = s_.h; V = np.array([[(k * h) ** p for p in (2, 3, 4, 5)] for k in (1, 2, 3, 4)])
        s_.wc = 2 * np.linalg.inv(V)[0]                          # psi_ss(0) = 2 a2 = wc . (psi_1..psi_4)
        x = (s_.r - sponge * R) / ((1 - sponge) * R); s_.sig = sigmax * np.clip(x, 0, 1) ** 2
        s_.mcut = Nt // 3
        s_.build()
    def build(s_):
        Nr, nu, dt = s_.Nr, s_.nu, s_.dt
        e2 = sp.diags(np.exp(-2 * s_.s)); I = sp.eye(Nr); S = sp.diags(s_.sig)
        s_.lu = []
        for m in s_.m:
            Lap = e2 @ (s_.D2 - m * m * I)
            A = (I / dt - 0.5 * nu * Lap + 0.5 * S).tolil()      # omega rows
            Bm = sp.lil_matrix((Nr, Nr))                         # psi coupling in omega rows (none)
            P = Lap.tolil(); Q = I.tolil()                       # psi rows: Lap psi + omega = 0
            # BCs: row 0 of omega-block -> psi_s(0)=0 (no-slip, uses psi); row 0 of psi-block -> psi(0)=0
            # outer: omega(R)=0 ; psi(R)=given
            A[0, :] = 0; A[0, 0] = 1                              # wall: omega_0 + psi_ss(0) = 0, psi_ss(0) from
            for jj, c in enumerate(s_.wc): Bm[0, jj + 1] = c       # psi_0 = psi_s(0) = 0 and psi_1..psi_4 (quintic fit)
            A[Nr - 1, :] = 0; A[Nr - 1, Nr - 1] = 1
            P[0, :] = 0; P[0, 0] = 1; Q[0, :] = 0
            P[Nr - 1, :] = 0; P[Nr - 1, Nr - 1] = 1; Q[Nr - 1, :] = 0
            M = sp.bmat([[A, Bm], [Q, P]]).tocsc()
            s_.lu.append(spla.splu(M))
        s_.Lap_ops = [e2 @ (s_.D2 - m * m * I) for m in s_.m]
    def phys(s_, a): return np.fft.irfft(a, n=s_.Nt, axis=1) * s_.Nt
    def spec(s_, f): a = np.fft.rfft(f, axis=1) / s_.Nt; a[:, s_.mcut + 1:] = 0; return a
    def nonlin(s_, ph, wh):
        """ spectral coeffs of u.grad(omega) = e^{-2s}(psi_th omega_s - psi_s omega_th) """
        im = 1j * s_.m[None, :]
        ps = s_.D1 @ ph; ws = s_.D1 @ wh
        N = s_.phys(im * ph) * s_.phys(ws) - s_.phys(ps) * s_.phys(im * wh)
        return s_.spec(N * np.exp(-2 * s_.s)[:, None])
    def rhs_lin(s_, wh):
        out = np.empty_like(wh)
        for j in range(len(s_.m)):
            out[:, j] = wh[:, j] / s_.dt + 0.5 * s_.nu * (s_.Lap_ops[j] @ wh[:, j]) - 0.5 * s_.sig * wh[:, j]
        return out
    def step(s_, ph, wh, Nold=None):
        N = s_.nonlin(ph, wh)
        adv = N if Nold is None else 1.5 * N - 0.5 * Nold
        rhs = s_.rhs_lin(wh) - adv
        pnew = np.empty_like(ph); wnew = np.empty_like(wh); Nr = s_.Nr
        for j, m in enumerate(s_.m):
            b = np.concatenate([rhs[:, j], np.zeros(Nr, complex)])
            b[0] = 0; b[Nr - 1] = 0; b[Nr] = 0
            b[2 * Nr - 1] = (-0.5j * s_.R) if m == 1 else 0     # psi = R sin(th) = Im part of m=1 coefficient
            if j > s_.mcut: pnew[:, j] = 0; wnew[:, j] = 0; continue
            x = s_.lu[j].solve(b.real) + 1j * s_.lu[j].solve(b.imag)
            wnew[:, j] = x[:Nr]; pnew[:, j] = x[Nr:]
        return pnew, wnew, N
    def init_potential(s_):
        ph = np.zeros((s_.Nr, len(s_.m)), complex); r = s_.r
        ph[:, 1] = -0.5j * (r - 1 / r)       # psi = (r - 1/r) sin th
        return ph, np.zeros_like(ph)
    def forces(s_, ph, wh):
        """C_D, C_L (diameter-based, U=1) from wall vorticity: pressure+friction via omega at r=1."""
        w0 = s_.phys(wh)[0]; dws = s_.phys(s_.D1 @ wh)[0]; th = s_.th; nu = s_.nu
        # friction: tau = nu*omega (r=1); pressure gradient along wall dp/dth = nu * d omega/dr
        p = np.cumsum(nu * dws) * (2 * np.pi / s_.Nt); p -= p.mean()
        Fx = np.sum(-p * np.cos(th) - nu * w0 * np.sin(th)) * (2 * np.pi / s_.Nt)
        Fy = np.sum(-p * np.sin(th) + nu * w0 * np.cos(th)) * (2 * np.pi / s_.Nt)
        return Fx, Fy        # per unit dynamic pressure*diameter: C = F/(0.5*1*2) = F
