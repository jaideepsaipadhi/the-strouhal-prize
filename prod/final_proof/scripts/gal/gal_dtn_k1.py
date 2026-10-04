"""gal_dtn_k1.py -- deficit-coupled exterior operator for the odd harmonic k = +-1 at r = R (doc 224).

Model exterior problem (x > R, wake strip; harmonic e^{i k Omega t}; mean flow = Oseenlet similarity wake):
    nu (w_xx + w_yy) - U w_x - V w_y - i k Omega w - u_k Wb_x - v_k Wb_y = 0,
    U = 1 - eps(x) G(eta),  V = -eps sqrt(nu x) eta G / (2x)   (continuity),  eta = y / sqrt(nu x),
    eps(x) = D / (2 sqrt(pi nu x)),  G = exp(-eta^2/4),  Wb = -dU/dy = eps G'(eta)/sqrt(nu x)  (mean vorticity),
    (u_k, v_k) = (psi_y, -psi_x),  psi = G_a * w  (transverse Green function of -d_yy + a^2, a = |Im lam_k|,
    lam_k = exact Oseen flux root): the local-wavenumber Biot-Savart closure, v_k = -G_a w_x, u_k = D_y G_a w.
One-way (downstream-decaying) factorisation with coefficients frozen per x:  w_x = Lam(x) w,
    nu Lam^2 - (U - Wb_y G_a) Lam + (nu D_yy - V D_y - i k Omega - Wb_x D_y G_a) = 0,
Lam = the root with the n eigenvalues of smallest real part (the other n sit near U/nu ~ 32: upstream branch),
from the companion pencil (Schur/eig).  eps = 0 gives Lam0 (uniform Oseen, one-way; its flux mode decays at
exactly Re lam_k).  Marching in similarity variables: w_x|_eta = Lam w + (eta / 2x) D_eta w.

Outputs in the pipeline basis (m-coefficients |m| <= M on the ring r = R, as gal_bc.Closure):
  E  (n, N):  m-coeffs -> strip samples at theta_j = arcsin(y_j/R), y_j = sqrt(nu R) eta_j, times window chi_j
  F  (N, n):  strip samples -> m-coeffs  (quadrature, d theta = dy / (R cos theta))
  dB (N, N) = F diag(cos th) (Lam_def(R) - Lam0(R)) E      (row-B correction: om_r += dB om)
  S  (N, N) = Q E, Q_mj = (1/2pi) int_{x>R} (R/rho)^|m| e^{-i m phi} [P(x) e_j] dA   (row-A exterior-vorticity
             source: R psi_r + |m| psi = S om; S_{m=0} = 0 (log mode is r-constant inside rho))
The patched rows (gal_bc_k1patch):  rowA -= S om,  rowB -= R dB om.
Units: om is the TOTAL k-harmonic vorticity trace coefficient vector.  Status: model/IND (doc 224).
"""
import numpy as np
from scipy.linalg import expm, eig, solve

NU65 = 2.0 / 65.0


def flux_root(nu, k, Om):
    return (1 - np.sqrt(1 + 4j * nu * k * Om)) / (2 * nu)


def _fd(n, h):
    """4th-order central D1, D2 on a uniform grid, homogeneous Dirichlet outside (2nd order in the 2 edge rows)."""
    D1 = np.zeros((n, n)); D2 = np.zeros((n, n))
    for i in range(n):
        if 2 <= i <= n - 3:
            for o, c1, c2 in ((-2, 1 / 12, -1 / 12), (-1, -8 / 12, 16 / 12), (0, 0, -30 / 12), (1, 8 / 12, 16 / 12), (2, -1 / 12, -1 / 12)):
                D1[i, i + o] += c1 / h; D2[i, i + o] += c2 / h ** 2
        else:
            for o, c1, c2 in ((-1, -0.5, 1.0), (0, 0.0, -2.0), (1, 0.5, 1.0)):
                if 0 <= i + o < n:
                    D1[i, i + o] += c1 / h; D2[i, i + o] += c2 / h ** 2
    return D1, D2


class K1Wake:
    def __init__(self, R=200.0, nu=NU65, D=1.3635, Omega=0.4365432, k=1, eta_max=12.0, n_eta=161,
                 deficit=True, coupling=True, alpha=None):
        self.R, self.nu, self.D, self.Om, self.k = float(R), float(nu), float(D), float(Omega), int(k)
        self.deficit, self.coupling = deficit, coupling
        self.eta = np.linspace(-eta_max, eta_max, n_eta)
        self.h = self.eta[1] - self.eta[0]
        self.n = n_eta
        self.D1, self.D2 = _fd(n_eta, self.h)
        self.lam = flux_root(self.nu, self.k, self.Om)
        self.alpha = abs(self.lam.imag) if alpha is None else float(alpha)
        self.gap = np.inf

    # --- mean wake at x (y-coordinates on the scaled grid)
    def mean(self, x):
        nu, e = self.nu, self.eta
        G = np.exp(-e ** 2 / 4); Gp = -e / 2 * G; Gpp = (e ** 2 / 4 - 0.5) * G
        eps = self.D / (2 * np.sqrt(np.pi * nu * x)) if self.deficit else 0.0
        sc = np.sqrt(nu * x)
        U = 1 - eps * G
        V = -eps * sc * e * G / (2 * x)
        Wy = eps * Gpp / (nu * x)                       # d/dy of mean vorticity eps G'/sc
        Wx = eps / sc * (-(Gp) / x - e / (2 * x) * Gpp)  # d/dx at fixed y
        return U, V, Wx, Wy, sc

    def Lam(self, x):
        """frozen one-way operator in y-coordinates (n x n), at station x."""
        U, V, Wx, Wy, sc = self.mean(x)
        n, nu = self.n, self.nu
        Dy, Dyy = self.D1 / sc, self.D2 / sc ** 2
        y = sc * self.eta
        a = self.alpha
        Ga = np.exp(-a * np.abs(y[:, None] - y[None, :])) / (2 * a) * (sc * self.h)
        Bc = np.diag(U).astype(complex)
        Ac = nu * Dyy - V[:, None] * Dy - 1j * self.k * self.Om * np.eye(n)
        if self.coupling and self.deficit:
            Bc = Bc - Wy[:, None] * Ga
            Ac = Ac - Wx[:, None] * (Dy @ Ga)
        # companion: [w; w_x]' = C [w; w_x],  nu w_xx = Bc w_x - Ac w
        C = np.zeros((2 * n, 2 * n), complex)
        C[:n, n:] = np.eye(n)
        C[n:, :n] = -Ac / nu
        C[n:, n:] = Bc / nu
        ev, VV = eig(C)
        idx = np.argsort(ev.real)
        self.gap = min(self.gap, ev.real[idx[n]] - ev.real[idx[n - 1]])
        V1, V2 = VV[:n, idx[:n]], VV[n:, idx[:n]]
        return solve(V1.T, V2.T).T                      # V2 V1^{-1}

    def march_step_matrix(self, x):
        """w_x|_eta = Bm w  (similarity coordinates)."""
        return self.Lam(x) + (self.eta / (2 * x))[:, None] * self.D1

    def source_Q(self, M, s_end=None, dx0=0.05, grow=1.08, frac=0.02, decay=1e-9):
        """Q (N, n): exterior-vorticity -> Laplace-DtN source functional, from the marched propagator."""
        R, nu = self.R, self.nu
        if s_end is None:
            s_end = np.log(1 / decay) / max(-self.lam.real, 1e-6)
        m = np.arange(-M, M + 1)
        am = np.abs(m).astype(float)
        P = np.eye(self.n, dtype=complex)
        Q = np.zeros((2 * M + 1, self.n), complex)
        x, dx = R, dx0
        while x < R + s_end:
            dx = min(dx * grow, frac * x) if x > R else dx0
            xm = x + dx / 2
            Bm = self.march_step_matrix(xm)
            E1 = expm(Bm * dx)
            # phi1(B dx) dx = int_0^dx e^{Bt} dt
            try:
                Phi = solve(Bm, E1 - np.eye(self.n))
            except Exception:
                Phi = dx * np.eye(self.n)
            sc = np.sqrt(nu * xm)
            y = sc * self.eta
            rho = np.hypot(xm, y)
            phi = np.arctan2(y, xm)
            with np.errstate(under="ignore"):
                Kw = np.exp(am[:, None] * np.log(R / rho)[None, :] - 1j * m[:, None] * phi[None, :])
            Kw *= (sc * self.h) / (2 * np.pi)
            Kw[M] = 0.0
            Q += Kw @ (Phi @ P)
            P = E1 @ P
            x += dx
        self.P_end = P
        return Q

    def ring_maps(self, M, eta1=8.0, eta2=11.0):
        R, nu = self.R, self.nu
        y = np.sqrt(nu * R) * self.eta
        th = np.arcsin(y / R)
        m = np.arange(-M, M + 1)
        ae = np.abs(self.eta)
        chi = np.where(ae <= eta1, 1.0, np.where(ae >= eta2, 0.0,
                       0.5 * (1 + np.cos(np.pi * (ae - eta1) / (eta2 - eta1)))))
        E = chi[:, None] * np.exp(1j * th[:, None] * m[None, :])
        w = np.sqrt(nu * R) * self.h / (R * np.cos(th))
        F = np.exp(-1j * m[:, None] * th[None, :]) * (w * chi)[None, :] / (2 * np.pi)
        return E, F, th, chi


_OPS = {}


def k1_ops(M, R, nu, D, Omega, k=1, **kw):
    """(dB, S): (N, N) row-B and row-A corrections for harmonic k at (M, R, nu, D, Omega).  Memoised."""
    key = (int(M), float(R), float(nu), float(D), float(Omega), int(k), tuple(sorted(kw.items())))
    if key in _OPS:
        return _OPS[key]
    kk = abs(int(k))
    wd = K1Wake(R, nu, D, Omega, kk, **kw)
    w0 = K1Wake(R, nu, D, Omega, kk, deficit=False, **{a: b for a, b in kw.items() if a in ("eta_max", "n_eta")})
    E, F, th, chi = wd.ring_maps(M)
    dL = wd.Lam(R) - w0.Lam(R)
    dB = F @ (np.cos(th)[:, None] * dL) @ E
    Q = wd.source_Q(M)
    S = Q @ E
    if k < 0:                       # harmonic -k = complex conjugate with m -> -m
        dB = dB[::-1, ::-1].conj(); S = S[::-1, ::-1].conj()
    _OPS[key] = (dB, S, wd)
    return _OPS[key]


# ============================================================ self-test (doc 224 sec. 5)
def _direct_solve(R, nu, D, Om, k, y, h_in, Lx, dx, deficit, coupling, alpha):
    """Direct elliptic solve of the SAME model PDE (no one-way / no frozen-coefficient approximation) on
    [R, R+Lx] x y-grid: Dirichlet trace at x = R, w = 0 at |y| = Y, w_xx = 0 at outflow.  Returns w (Nx+1, ny)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spl
    ny = len(y); dy = y[1] - y[0]
    D1, D2 = _fd(ny, dy)
    Nx = int(round(Lx / dx))
    xs = R + dx * np.arange(Nx + 1)
    a = alpha
    Ga = np.exp(-a * np.abs(y[:, None] - y[None, :])) / (2 * a) * dy
    I = np.eye(ny)
    rows = []   # block (i, i+o) for unknown lines 1..Nx
    blocks = {}
    rhs = np.zeros((Nx, ny), complex)
    for i in range(1, Nx + 1):
        x = xs[i]
        sc = np.sqrt(nu * x); e = y / sc
        G = np.exp(-e ** 2 / 4); Gp = -e / 2 * G; Gpp = (e ** 2 / 4 - 0.5) * G
        eps = D / (2 * np.sqrt(np.pi * nu * x)) if deficit else 0.0
        U = 1 - eps * G; V = -eps * sc * e * G / (2 * x)
        Wy = eps * Gpp / (nu * x); Wx = eps / sc * (-Gp / x - e / (2 * x) * Gpp)
        Bc = np.diag(U).astype(complex)
        Ac = nu * D2 - V[:, None] * D1 - 1j * k * Om * I
        if coupling and deficit:
            Bc = Bc - Wy[:, None] * Ga
            Ac = Ac - Wx[:, None] * (D1 @ Ga)
        # nu w_xx - Bc w_x + Ac w = 0, central differences
        cm = nu / dx ** 2 * I + Bc / (2 * dx)
        c0 = -2 * nu / dx ** 2 * I + Ac
        cp = nu / dx ** 2 * I - Bc / (2 * dx)
        if i == Nx:     # ghost w_{N+1} = 2 w_N - w_{N-1}
            c0 = c0 + 2 * cp; cm = cm - cp; cp = None
        blocks[(i, i)] = c0
        if i > 1:
            blocks[(i, i - 1)] = cm
        else:
            rhs[0] -= cm @ h_in
        if cp is not None:
            blocks[(i, i + 1)] = cp
    Bl = [[None] * Nx for _ in range(Nx)]
    for (i, j), b in blocks.items():
        Bl[i - 1][j - 1] = sp.csr_matrix(b)
    A = sp.bmat(Bl, format="csc")
    w = spl.spsolve(A, rhs.ravel()).reshape(Nx, ny)
    return xs, np.vstack([h_in[None, :], w])


def selftest(R=200.0, nu=NU65, D=1.3635, Om=0.4365432, k=1, Lx=120.0, dx=0.5, Y=24.0, ny=121, verbose=True):
    """(T0) one-way uniform Lam0 vs EXACT uniform-Oseen exterior solutions e^{lam x} K_n(mu r) e^{in th}.
       (T1) Lam_def and Lam0 vs a direct 2-D elliptic solve of the same model PDE (deficit + coupling on/off);
            the injected quantity dLam w is compared with the direct (w_x^def - w_x^0) at x = R.
       (T2) source functional Q (march truncated at s = Lx) vs direct quadrature of the direct field."""
    from scipy.special import kve
    out = {}
    # ---------- T0
    w0 = K1Wake(R, nu, D, Om, k, eta_max=11.0, n_eta=121, deficit=False)
    L0 = w0.Lam(R)
    lamO = 1 / (2 * nu); mu = np.sqrt(lamO ** 2 + 1j * k * Om / nu)
    y = np.sqrt(nu * R) * w0.eta
    th = np.arcsin(y / R); xr = R * np.cos(th)
    Dy = w0.D1 / np.sqrt(nu * R)
    errs = []
    for n in (0, 1, 2, 3):
        # exact field on the line x = R (not the ring): w = e^{lam x} K_n(mu r) cos(n th') (even in y)
        def f(x, yy):
            r = np.hypot(x, yy); t = np.arctan2(yy, x)
            return np.exp(lamO * x - mu * r) * kve(n, mu * r) * np.cos(n * t)
        hx = 1e-3
        wl = f(R, y); wx = (f(R + hx, y) - f(R - hx, y)) / (2 * hx)
        s = np.abs(wl).max()
        errs.append(np.abs(L0 @ wl - wx).max() / (s * abs(w0.lam)))
    out["T0_rel"] = errs
    # ---------- T1 / T2
    sc = np.sqrt(nu * R)
    yg = np.linspace(-Y, Y, ny)
    eta_max = Y / sc
    alpha = abs(flux_root(nu, k, Om).imag)
    e = yg / sc
    ins = {"G": np.exp(-e ** 2 / 4), "eta2G": (e ** 2 / 2 - 1) * np.exp(-e ** 2 / 4) + 0.3 * np.exp(-e ** 2 / 8)}
    Ms = (1, 2, 5)
    res = {}
    for dfc in (False, True):
        wm = K1Wake(R, nu, D, Om, k, eta_max=eta_max, n_eta=ny, deficit=dfc, alpha=alpha)
        Lm = wm.Lam(R)
        Qm = wm.source_Q(max(Ms), s_end=Lx, frac=0.01)
        for nm, h in ins.items():
            xs, W = _direct_solve(R, nu, D, Om, k, yg, h, Lx, dx, dfc, True, alpha)
            wx_d = (-25 * W[0] + 48 * W[1] - 36 * W[2] + 16 * W[3] - 3 * W[4]) / (12 * dx)
            # direct source on the fixed y-grid (trapezoid in x)
            wt = np.full(len(xs), dx); wt[0] = wt[-1] = dx / 2
            Sd = {}
            for m in Ms:
                rho = np.hypot(xs[:, None], yg[None, :]); ph = np.arctan2(yg[None, :], xs[:, None])
                Sd[m] = np.sum(wt[:, None] * (R / rho) ** m * np.exp(-1j * m * ph) * W) * (yg[1] - yg[0]) / (2 * np.pi)
            Sm = {m: (Qm[max(Ms) + m] @ h) for m in Ms}
            res[(dfc, nm)] = (Lm @ h, wx_d, Sm, Sd)
    for nm, h in ins.items():
        md, dd = res[(True, nm)][0] - res[(False, nm)][0], res[(True, nm)][1] - res[(False, nm)][1]
        e_abs = np.abs(res[(True, nm)][0] - res[(True, nm)][1]).max() / np.abs(res[(True, nm)][1]).max()
        e_dl = np.abs(md - dd).max() / np.abs(dd).max()
        sm = [abs(res[(True, nm)][2][m] - res[(True, nm)][3][m]) / abs(res[(True, nm)][3][m]) for m in Ms]
        sd = [abs((res[(True, nm)][2][m] - res[(False, nm)][2][m]) - (res[(True, nm)][3][m] - res[(False, nm)][3][m]))
              / abs(res[(True, nm)][3][m] - res[(False, nm)][3][m]) for m in Ms]
        shift = [abs(res[(True, nm)][3][m] - res[(False, nm)][3][m]) / abs(res[(False, nm)][3][m]) for m in Ms]
        out[nm] = dict(wx_rel=e_abs, dLam_rel=e_dl, dLam_size=np.abs(dd).max() / np.abs(res[(False, nm)][1]).max(),
                       S_rel=sm, dS_rel=sd, deficit_shift_of_S=shift)
    if verbose:
        for kk, v in out.items():
            print(kk, v, flush=True)
    return out


if __name__ == "__main__":
    import sys
    if "--selftest" in sys.argv:
        selftest()
    if "--build" in sys.argv:          # python3 gal_dtn_k1.py --build M R D Omega  -> k1ops_*.npz
        M, R, D, Om = int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
        dB, S, wd = k1_ops(M, R, NU65, D, Om, 1)
        fn = "k1ops_M%d_R%g_D%g_Om%.7f.npz" % (M, R, D, Om)
        np.savez(fn, dB=dB, S=S, gap=wd.gap)
        print("wrote", fn, "||dB||_2", np.linalg.norm(dB, 2), "||S||_2", np.linalg.norm(S, 2), "gap", wd.gap)
