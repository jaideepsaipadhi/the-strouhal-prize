"""spec_ops: spectral operators for Route B, item C1b.

Coordinates: xi = ln r in [0, L], L = ln R, Chebyshev (CGL nodes, i=0 is the wall xi=0);
phi in [0,2pi) Np (odd) uniform nodes; tau = Om t in [0,2pi), NT = 2K+1 nodes.  Arrays are (NT, Nx, Np) as in spec_core.
Sine wake map theta = phi - a(xi) sin phi, a = 1 - delta(xi), delta a POLYNOMIAL in xi (exact map, no approximation).
  Th  = d theta/d phi = 1 - a cos phi  (>= delta > 0)
  c   = d phi/d xi |_theta = a' sin phi / Th          (a' = -delta')
  d_theta        = Th^{-1} d_phi
  d_xi|_theta    = d_xi + c d_phi
  r^2 Lap        = (d_xi|_th)^2 + d_theta^2
                 = f_xixi + 2c f_xiphi + c^2 f_phiphi + (c_xi + c c_phi) f_phi + Th^-2 f_phiphi - a sin(phi) Th^-3 f_phi
  with c_xi = a'' sin/Th + a'^2 sin cos/Th^2,  c_phi = a'(cos phi - a)/Th^2      (all a', a'' terms exact).
Equations (as spec_core interior, psi = total streamfunction, nu = 2/Re):
  G = r^2(Lap psi + om),   F = nu e^{-2xi} r^2 Lap om - e^{-2xi}(psi_th om_xi - psi_xi om_th) - Om om_tau.
Fix(S) parity (ASM_R7_PARITY, pseudoscalar handled there): om_k(r,-theta) = -(-1)^k om_k(r,theta); same for psi.
The sine map is odd (theta(-phi) = -theta(phi)), so the parity in phi equals the parity in theta:
  k even (incl. 0): psi_k, om_k ODD in phi  -> sin(m phi), m >= 1
  k odd           : psi_k, om_k EVEN in phi -> cos(m phi), m >= 0
Both cos(k tau) and sin(k tau) are free for k >= 1 (the S time shift is accounted for by (-1)^k).
"""
import numpy as np
from numpy.polynomial import polynomial as P


def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N)
    c = np.hstack([2, np.ones(N-1), 2])*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1/c)/(dX + np.eye(N+1))
    return D - np.diag(D.sum(1)), x


def delta_poly(L=np.log(100.0), deg=4):
    """Monomial coefficients (in xi) of THE delta polynomial spec_core.DCHEB (deg-4 fit of 0.25 e^{-0.3 xi}, C3).
    Round 2: there is one definition only; `deg` is kept for call compatibility and must be 4."""
    import spec_core
    assert deg == 4          # for L != ln 100 (operator tests only) the same polynomial in xi is used on [0, L]
    return spec_core.delta_monomial()


class Ops:
    def __init__(self, N, Np, K, R=100.0, dcoef=None, nu=0.04, Om=0.382):
        assert Np % 2 == 1
        self.N, self.Np, self.K, self.R, self.nu, self.Om = N, Np, K, R, nu, Om
        self.NT = 2*K+1; self.L = np.log(R)
        Dc, x = cheb(N)
        self.xi = self.L*(1 - x)/2
        self.Dx = -(2/self.L)*Dc
        self.phi = 2*np.pi*np.arange(Np)/Np
        self.tau = 2*np.pi*np.arange(self.NT)/self.NT
        self.dcoef = delta_poly(self.L) if dcoef is None else np.asarray(dcoef, float)
        d = P.polyval(self.xi, self.dcoef)
        assert d.min() > 0 and d.max() < 1, "delta must lie in (0,1)"
        self.a = 1 - d
        self.a1 = -P.polyval(self.xi, P.polyder(self.dcoef))
        self.a2 = -P.polyval(self.xi, P.polyder(self.dcoef, 2))
        A, A1, A2 = (v[None, :, None] for v in (self.a, self.a1, self.a2))
        cp, sn = np.cos(self.phi)[None, None, :], np.sin(self.phi)[None, None, :]
        self.Th = 1 - A*cp
        self.c = A1*sn/self.Th
        self.c_xi = A2*sn/self.Th + A1**2*sn*cp/self.Th**2
        self.c_phi = A1*(cp - A)/self.Th**2
        self.asn = A*sn
        self.theta = self.phi[None, None, :] - A*sn
        self.kp = np.round(np.fft.fftfreq(Np, 1.0/Np))
        self.kt = np.round(np.fft.fftfreq(self.NT, 1.0/self.NT))
        self.e2 = np.exp(-2*self.xi)[None, :, None]

    # ---- elementary derivatives
    def dxi(self, f): return np.einsum('ij,ljk->lik', self.Dx, f)
    def dph(self, f, n=1): return np.real(np.fft.ifft((1j*self.kp)**n*np.fft.fft(f, axis=-1), axis=-1))
    def dtau(self, f): return np.real(np.fft.ifft(1j*self.kt[:, None, None]*np.fft.fft(f, axis=0), axis=0))
    # ---- mapped derivatives
    def Dth(self, f): return self.dph(f)/self.Th
    def Dxt(self, f): return self.dxi(f) + self.c*self.dph(f)
    def L2(self, f):
        """r^2 Lap by composition."""
        return self.Dxt(self.Dxt(f)) + self.Dth(self.Dth(f))
    def L2x(self, f):
        """r^2 Lap, expanded form with explicit a', a'' coefficients (independent check of L2)."""
        fp = self.dph(f); fpp = self.dph(f, 2); fx = self.dxi(f)
        return (self.dxi(fx) + 2*self.c*self.dph(fx) + self.c**2*fpp + (self.c_xi + self.c*self.c_phi)*fp
                + fpp/self.Th**2 - self.asn*fp/self.Th**3)

    # ---- residual and Jacobian (interior rows; boundary rows are in spec_core)
    def F(self, psi, om):
        G = self.L2(psi) + np.exp(2*self.xi)[None, :, None]*om
        Fo = (self.nu*self.e2*self.L2(om) - self.e2*(self.Dth(psi)*self.Dxt(om) - self.Dxt(psi)*self.Dth(om))
              - self.Om*self.dtau(om))
        return G, Fo

    def J(self, psi, om, dpsi, dom):
        """Exact Frechet derivative DF(psi,om)[dpsi,dom] (Om fixed; the Om column is -dtau(om))."""
        G = self.L2(dpsi) + np.exp(2*self.xi)[None, :, None]*dom
        adv = (self.Dth(dpsi)*self.Dxt(om) + self.Dth(psi)*self.Dxt(dom)
               - self.Dxt(dpsi)*self.Dth(om) - self.Dxt(psi)*self.Dth(dom))
        Fo = self.nu*self.e2*self.L2(dom) - self.e2*adv - self.Om*self.dtau(dom)
        return G, Fo

    # ---- Fix(S) parity
    def S(self, f):
        """(S f)(phi,tau) = -f(-phi, tau+pi) at the level of the k-harmonics: -(-1)^k f_k(-phi)."""
        fh = np.fft.fft(f, axis=0)
        fh = fh*(-(-1.0)**self.kt)[:, None, None]
        g = np.real(np.fft.ifft(fh, axis=0))
        return g[..., (-np.arange(self.Np)) % self.Np]
    def projS(self, f): return 0.5*(f + self.S(f))

    def basis_index(self):
        """Independent real unknowns per xi node in Fix(S): list of (k, trig_tau, m, trig_phi)."""
        out = []
        M = (self.Np-1)//2
        for k in range(self.K+1):
            ms = range(1, M+1) if k % 2 == 0 else range(0, M+1)
            tt = ['c'] if k == 0 else ['c', 's']
            ph = 's' if k % 2 == 0 else 'c'
            out += [(k, t, m, ph) for t in tt for m in ms]
        return out
