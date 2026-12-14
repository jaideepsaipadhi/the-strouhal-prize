"""871: H^1 (velocity u = curl psi) Gram on gal's packed layout and on the galred reduced space.
Gx: X (nS x n) -> per packed row p: mu_p * G_{|m_p|} X[p];  G_red v = Q^T Gx(Q v);  G_red^{-1} by PCG with Q^T Gx^{-1} Q."""
import numpy as np, gal_fourier as gf, gal_jac as GJ, scipy.linalg as sla

class H1Gram:
    def __init__(self, R):
        C = R.C; K, M, n = R.K, R.M, R.n; self.R = R
        rq, wq = C.rq, C.wq; E = [np.asarray(C.basis.eval(rq, d)) for d in range(3)]
        W = 2*np.pi*wq*rq; ir = 1/rq
        f0, f1, f2 = E
        A = lambda a, b: (a*W[:, None]).T @ b
        base0 = A(f1, f1) + A(f2, f2) + A(f1*ir[:, None], f1*ir[:, None])          # m-independent pieces
        a = f0*(ir**2)[:, None]; b = f1*ir[:, None]
        mono2 = A(a, a) + A(b - a, b - a)*1 + A(a, a)*0                         # m^2 coefficient pieces
        mono2 = A(f0*ir[:, None], f0*ir[:, None]) + A(b - a, b - a) + A(a - b, a - b)
        cross = -(A(a, b) + A(b, a))                                             # from |-m^2 a + b|^2
        mono4 = A(a, a)
        self.G = {}
        for m in range(M + 1):
            G = base0 + m*m*mono2 + m*m*cross + m**4*mono4
            G = 0.5*(G + G.T) + 1e-14*np.trace(G)/n*np.eye(n)
            self.G[m] = (G, sla.cho_factor(G))
        # packed-row |m| and weights
        nS = R.nS; self.mrow = np.zeros(nS, int)
        for p in range(nS):
            X = np.zeros((nS, 1)); X[p, 0] = 1
            c = gf.unpack(X, K, M, -1)[:, :, 0]; kk, mm = np.nonzero(np.abs(c) > 0)
            self.mrow[p] = abs(mm[0] - M)
        self.mu = GJ.pack_adjoint(gf.unpack(np.ones((nS, 1)), K, M, -1), -1).reshape(nS, 1)[:, 0]
    def Gx(self, X, inv=False):
        Y = np.empty_like(X)
        for p in range(X.shape[0]):
            G, cf = self.G[self.mrow[p]]
            Y[p] = (sla.cho_solve(cf, X[p])/self.mu[p]) if inv else self.mu[p]*(G @ X[p])
        return Y
    def _Q(self, v):
        R = self.R; X = np.zeros((R.nS, R.n))
        for Qk, J, I in R.groups: X[:, J] = Qk @ v[I]
        return X
    def _QT(self, X, last):
        R = self.R; out = np.zeros(R.N)
        for Qk, J, I in R.groups: out[I] = Qk.T @ X[:, J]
        out[-1] = last; return out
    wO2 = 1.0                                                     # Omega-coordinate weight^2 (set to ||d_t x||_G^2)
    def G_red(self, v): return self._QT(self.Gx(self._Q(v)), self.wO2*v[-1])
    def Pinv(self, v): return self._QT(self.Gx(self._Q(v), inv=True), v[-1]/self.wO2)
    def solve(self, b, tol=1e-10, maxit=500):
        x = np.zeros_like(b); r = b.copy(); z = self.Pinv(r); p = z.copy(); rz = r @ z; nb = np.linalg.norm(b)
        for it in range(maxit):
            Ap = self.G_red(p); al = rz/(p @ Ap); x += al*p; r -= al*Ap
            if np.linalg.norm(r) < tol*nb: return x, it + 1
            z = self.Pinv(r); rz2 = r @ z; p = z + (rz2/rz)*p; rz = rz2
        return x, maxit
