"""gal_mms.py -- self-contained reference Galerkin solver for the FULL nonlinear time-periodic
stream-function operator, used for manufactured-solution (MMS) studies and as a stand-in
backend for gal_checks.py while gal_core.py is not available.

    F(psi) = Omega d_tau Lap psi + J(psi, Lap psi) - nu Lap^2 psi - f = 0,   nu = 2/65,
    J(a,b) = (a_r b_theta - a_theta b_r)/r,  r in [1, R] (default R = 100).

Discretisation (conforming, Bubnov-Galerkin, test = trial basis):
    psi = sum_{|k|<=K,|m|<=M} sum_j c[k,m,j] e^{ik tau} e^{im theta} phi_j(r)
    phi_j = gal_basis.RadialBasis interior dofs (psi=psi_r=0 at r=1 built in; the three r=R
    trace dofs are REMOVED, i.e. psi=psi_r=psi_rr=0 at R; the MMS psi* is ~1e-40 there).
    Row (k,m,i) = int_1^R  F_hat_{k,m}(r) phi_i(r) r dr, with the viscous term integrated by parts
    twice:  <Lap^2 psi, phi> = <Lap_m psi, Lap_m phi>_{r dr}  (exact for C^2 trial/test with
    phi = phi_r = 0 at both ends).  J is Fourier-truncated exactly (gal_fourier.product, alias-free),
    radially by Gauss quadrature with npts = p + 8 per element (1/r weights: spectrally accurate).
Coefficient layout = gal_fourier's (2K+1, 2M+1, n).  Omega is a fixed parameter here.

NOTE: this is NOT gal_core's weak form (gal_core documents the Stokes pairing); it is an
independent reference for the SAME strong operator, so it validates the ingredients
(basis, Fourier products, Newton) and serves the MMS convergence study.
"""
import os, sys, time
import numpy as np
import scipy.sparse.linalg as spla
import scipy.linalg as sla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_basis
import gal_fourier as gf

NU = 2.0 / 65.0
OMEGA = np.pi * 0.1395            # St = Omega/pi (00_THEOREM); St ~ 0.1395


def default_elems(R=100.0):
    return [(1.0, 3.75), (3.75, 6.5), (6.5, 9.25), (9.25, 12.0), (12.0, R)] if R > 12 else \
        [(1 + (R - 1) * i / 4, 1 + (R - 1) * (i + 1) / 4) for i in range(4)]


class MMSProblem:
    def __init__(self, elems, p, K, M, Omega=OMEGA, nu=NU, npts=None):
        self.B = gal_basis.RadialBasis(elems, p)
        self.K, self.M, self.Omega, self.nu, self.p = K, M, Omega, nu, p
        self.idx = self.B.interior_idx
        self.n = len(self.idx)
        self.rq, self.wq = self.B.quad(npts or (self.B.deg + 8))
        self.V = [self.B.eval(self.rq, d)[:, self.idx] for d in range(4)]
        r, w = self.rq, self.wq * self.rq
        self.W = w
        mv = gf.mvec(M).astype(float)
        self.A1, self.A2, self.Lm = [], [], []
        for m in mv:
            L = self.V[2] + self.V[1] / r[:, None] - m * m * self.V[0] / r[:, None] ** 2
            self.Lm.append(L)
            self.A1.append(self.V[0].T @ (w[:, None] * L))
            self.A2.append(L.T @ (w[:, None] * L))
        self.A1, self.A2 = np.array(self.A1), np.array(self.A2)   # (2M+1, n, n)
        self.f = np.zeros((2 * K + 1, 2 * M + 1, self.n), complex)
        self._pc = None

    # ---------------------------------------------------------------- fields at quadrature pts
    def fields(self, c):
        """psi, psi_r, q=Lap psi, q_r at radial quadrature points, shape (2K+1,2M+1,nq)."""
        r = self.rq
        m2 = (gf.mvec(self.M) ** 2).astype(float)[None, :, None]
        ps, p1, p2, p3 = (c @ Vd.T for Vd in self.V)
        q = p2 + p1 / r - m2 * ps / r ** 2
        qr = p3 + p2 / r - p1 / r ** 2 - m2 * p1 / r ** 2 + 2 * m2 * ps / r ** 3
        return ps, p1, q, qr

    def jac_bracket(self, a, b):
        """Galerkin (Fourier-truncated) coefficients of J(psi_a, Lap psi_b) at quad pts."""
        pa, pa1, _, _ = a
        _, _, qb, qbr = b
        K, M = self.K, self.M
        t1 = gf.product(pa1, gf.d_theta(qb), K, M, real=False)
        t2 = gf.product(gf.d_theta(pa), qbr, K, M, real=False)
        return (t1 - t2) / self.rq

    def linear(self, c):
        k = gf.kvec(self.K)[:, None, None]
        a1 = np.einsum('mij,kmj->kmi', self.A1, c)
        a2 = np.einsum('mij,kmj->kmi', self.A2, c)
        return 1j * k * self.Omega * a1 - self.nu * a2

    def test(self, g):
        """rows int g(r) phi_i r dr for g at quad points."""
        return (g * self.W) @ self.V[0]

    def residual(self, c):
        fc = self.fields(c)
        return self.linear(c) + self.test(self.jac_bracket(fc, fc)) - self.f

    def jac(self, c, v):
        fc, fv = self.fields(c), self.fields(v)
        return self.linear(v) + self.test(self.jac_bracket(fc, fv) + self.jac_bracket(fv, fc))

    # ---------------------------------------------------------------- preconditioner
    def pc(self):
        if self._pc is None:
            ks = gf.kvec(self.K)
            self._pc = [[sla.lu_factor(1j * k * self.Omega * self.A1[mi] - self.nu * self.A2[mi])
                         for mi in range(2 * self.M + 1)] for k in ks]
        return self._pc

    def pc_apply(self, rr):
        P = self.pc()
        out = np.empty_like(rr)
        for ki in range(rr.shape[0]):
            for mi in range(rr.shape[1]):
                out[ki, mi] = sla.lu_solve(P[ki][mi], rr[ki, mi])
        return out

    def solve(self, c0=None, tol=1e-11, maxit=20, verbose=False):
        sh = (2 * self.K + 1, 2 * self.M + 1, self.n)
        N = int(np.prod(sh))
        c = np.zeros(sh, complex) if c0 is None else c0.copy()
        hist = []
        fn = np.linalg.norm(self.f) or 1.0
        for it in range(maxit):
            R = self.residual(c)
            hist.append(np.linalg.norm(R))
            if verbose:
                print(f"    newton {it}: |R|/|f| = {hist[-1]/fn:.3e}")
            if hist[-1] <= tol * fn:
                break
            A = spla.LinearOperator((N, N), dtype=complex,
                                    matvec=lambda v: self.jac(c, self.pc_apply(v.reshape(sh))).ravel())
            y, info = spla.gmres(A, -R.ravel(), rtol=min(1e-3, 1e-2 * hist[-1] / fn),
                                 atol=0, restart=80, maxiter=4)
            d = self.pc_apply(y.reshape(sh))
            lam = 1.0
            for _ in range(10):                      # Armijo backtracking on |R|
                cn = c + lam * d
                if np.linalg.norm(self.residual(cn)) < (1 - 1e-4 * lam) * hist[-1]:
                    break
                lam *= 0.5
            c = cn
            if verbose:
                print(f"      gmres info {info}, step {lam}")
        return c, hist

    # ---------------------------------------------------------------- evaluation
    def eval_grid(self, c, Nt, Nth, r):
        """psi on (Nt, Nth, len(r))."""
        Vr = self.B.eval(r, 0)[:, self.idx]
        return gf.to_grid(gf.make_real(c @ Vr.T), Nt, Nth, real=True)


# -------------------------------------------------------------------- manufactured solution
def manufactured(A=0.3, rho_t=0.15, rho_th=0.15, Omega=OMEGA, nu=NU):
    """psi*(tau,theta,r) = A g(r) u(theta) w(tau), analytic; geometric Fourier decay rho_th in m,
    rho_t in k.  g = (r-1)^2 exp(-(r-1)^2/2)(1 + (r-1)/3): psi=psi_r=0 at r=1, <1e-40 for r>15.
    Returns numpy callables psi(tau,theta,r) and f(tau,theta,r) = F(psi*) on the tensor grid of
    1-D arrays (output shape (len tau, len theta, len r)).  Separable exact formulas: the 1-D
    factors and their derivatives come from sympy; f is assembled by broadcasting (no 3-D sympy)."""
    import sympy as s
    t, th, r = s.symbols('tau theta r', real=True)
    at = (1 + rho_t ** 2) / (2 * rho_t); ath = (1 + rho_th ** 2) / (2 * rho_th)
    g = (r - 1) ** 2 * s.exp(-(r - 1) ** 2 / 2) * (1 + (r - 1) / 3)
    u = (s.sin(th) + s.Rational(3, 10)) / (ath - s.cos(th - s.Rational(2, 5)))
    w = (1 + s.cos(t) / 2) / (at - s.cos(t + s.Rational(1, 3)))
    G2 = s.diff(g, r, 2) + s.diff(g, r) / r
    h = g / r ** 2
    Lr = lambda e: s.diff(e, r, 2) + s.diff(e, r) / r
    L = lambda e, v: s.lambdify(v, e, 'numpy')
    R_ = {n: L(e, r) for n, e in dict(g=g, g1=s.diff(g, r), G2=G2, G2r=s.diff(G2, r), h=h, hr=s.diff(h, r),
                                        LG2=Lr(G2), Lh=Lr(h)).items()}
    U_ = {d: L(s.diff(u, th, d), th) for d in range(5)}
    W_ = {d: L(s.diff(w, t, d), t) for d in range(2)}

    def fac(tau, the, rr):
        ev = lambda fn, x: np.broadcast_to(np.asarray(fn(x), float), x.shape)
        Rv = {n: ev(fn, rr)[None, None, :] for n, fn in R_.items()}
        Uv = {d: ev(fn, the)[None, :, None] for d, fn in U_.items()}
        Wv = {d: ev(fn, tau)[:, None, None] for d, fn in W_.items()}
        return Rv, Uv, Wv

    def psi(tau, the, rr):
        Rv, Uv, Wv = fac(tau, the, rr)
        return A * Wv[0] * Rv['g'] * Uv[0]

    def f(tau, the, rr):
        Rv, Uv, Wv = fac(tau, the, rr)
        x = rr[None, None, :]
        q = A * Wv[0] * (Rv['G2'] * Uv[0] + Rv['h'] * Uv[2])
        qt = A * Wv[1] * (Rv['G2'] * Uv[0] + Rv['h'] * Uv[2])
        qth = A * Wv[0] * (Rv['G2'] * Uv[1] + Rv['h'] * Uv[3])
        qr = A * Wv[0] * (Rv['G2r'] * Uv[0] + Rv['hr'] * Uv[2])
        lapq = A * Wv[0] * (Rv['LG2'] * Uv[0] + Rv['G2'] * Uv[2] / x ** 2
                            + Rv['Lh'] * Uv[2] + Rv['h'] * Uv[4] / x ** 2)
        pr = A * Wv[0] * Rv['g1'] * Uv[0]
        pth = A * Wv[0] * Rv['g'] * Uv[1]
        return Omega * qt + (pr * qth - pth * qr) / x - nu * lapq
    return psi, f


def grid1(Nt, Nth):
    return 2 * np.pi * np.arange(Nt) / Nt, 2 * np.pi * np.arange(Nth) / Nth


def set_forcing(prob, ffun, Nf=64):
    tau, th = grid1(Nf, Nf)
    prob.f = prob.test(gf.from_grid(np.ascontiguousarray(ffun(tau, th, prob.rq)), prob.K, prob.M))


def project_exact(prob, psifun, Nf=64):
    """L2(r dr) projection of psi* onto the discrete space (Newton initial guess)."""
    tau, th = grid1(Nf, Nf)
    ch = gf.from_grid(np.ascontiguousarray(psifun(tau, th, prob.rq)), prob.K, prob.M)
    Mm = prob.V[0].T @ (prob.W[:, None] * prob.V[0])
    return np.linalg.solve(Mm, prob.test(ch).reshape(-1, prob.n).T).T.reshape(ch.shape[:2] + (prob.n,))


def mms_error(prob, c, psifun, Nf=48, nr=400):
    r = np.linspace(1.0, min(prob.B.nodes[-1], 20.0), nr)
    tau, th = grid1(Nf, Nf)
    ex = psifun(tau, th, r)
    ap = prob.eval_grid(c, Nf, Nf, r)
    return np.abs(ap - ex).max() / np.abs(ex).max()
