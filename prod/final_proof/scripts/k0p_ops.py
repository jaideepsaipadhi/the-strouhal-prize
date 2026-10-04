"""k0p_ops.py -- 150: k=0 exterior reference operator WITH the production term (similarity wake), FLOAT, IND.

Reference:  L_P u = (d1 - nu Lap) u + grad p + e1 d2( wsim * Pi_N u2 ),   wsim = -F chi G_sigma(x)(y),
            G_sigma = exp(-eta^2)/(sqrt(pi) sigma), eta = y/sigma, sigma^2 = 4 nu x   (self-similar Oseen wake),
            Pi_N u2 = sum_{n<N} g_n(eta) T_n u,  T_n u(x) = int chi G g_n u2 dy,  g_n = Hermite, orthonormal in L^2(G dy).
So L_P = L_A (I + A T) with T: L^2 -> l^2(x; C^N) and A c = S_A div(e12 * (-F h(c))), h(c) = chi G sum c_n g_n.
Inverse:  (I + A T)^{-1} = I - A (I + T A)^{-1} T  -- the 1-D-in-x (Hermite-in-eta) family; T A is an (N nx)^2 matrix.
Lemma P (150): Re <T A c, c> = F (2pi)^-2 int |h^|^2 xi1^2 xi2^2 / (|xi|^2 |D|^2) >= 0  => ||(I+TA)^{-1}|| <= 1.
Perturbation: B_rem = B(real mean wake) - production_ref, 4-slot flux G_ab (f_a = d_b G_ab):
            G11 = 2w1u1, G12 = w1u2+w2u1 - wsim Pi_N u2, G21 = w1u2+w2u1, G22 = 2w2u2.
Measured:   ||(I+AT)^{-1} S_A B_rem||_{L2sigma -> L2(R^2)}  (the contraction constant in the P-reference).
Discretisation as 130 (periodic box, P=3 padding, low-frequency cell-averaged form); here ALSO the first moment
Mbar (cell average of M) is used for the internal trace T S_A (a pairing with smooth window-supported data)."""
import numpy as np, scipy.fft as sf, scipy.sparse.linalg as sla, sys, os
from numpy.polynomial.hermite import hermval
from math import factorial
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k0b_ops as B0
nu = B0.nu; fft = B0.fft; ifft = B0.ifft

class Box4(B0.Box):
    def _symbols(s):
        K1, K2 = s.K1, s.K2; q = K1**2 + K2**2; q0 = np.where(q == 0, 1, q)
        D0 = np.where(q == 0, 1, 1j*K1 + nu*q)
        s.P11 = np.where(q == 0, 1, 1 - K1*K1/q0); s.P12 = np.where(q == 0, 0, -K1*K2/q0); s.P22 = np.where(q == 0, 1, 1 - K2*K2/q0)
        Z = np.zeros_like(K1)
        Xi = np.array([[K1, K2, Z, Z], [Z, Z, K1, K2]])            # slots (G11,G12,G21,G22)
        Pm = np.array([[s.P11, s.P12], [s.P12, s.P22]])
        s.M = 1j*np.einsum('ab...,bc...->ac...', Pm, Xi)/D0; s.M[:, :, q == 0] = 0
        s.Mbar = s.M.copy()
        d1 = 2*np.pi/s.Lx; d2 = 2*np.pi/s.Ly; x2c = np.sqrt(6*d1/nu)
        i1 = np.where(np.abs(s.k1) <= 40*d1)[0]; i2 = np.where(np.abs(s.k2) <= max(x2c, 3*d2))[0]
        g1, gw1 = np.polynomial.legendre.leggauss(48); g2, gw2 = np.polynomial.legendre.leggauss(8)
        s.avg_i = (i1, i2)
        R = np.zeros((len(i1), len(i2), 4, 4), complex); Mb = np.zeros((len(i1), len(i2), 2, 4), complex)
        for c0 in range(0, len(i1), 4):
            i1c = i1[c0:c0+4]
            x2 = s.k2[i2][None, :, None, None] + 0.5*d2*g2[None, None, :, None]
            lo = s.k1[i1c][:, None, None, None] - 0.5*d1; hi = lo + d1
            aa = np.maximum(nu*x2*x2, 1e-14)
            p0, p1 = np.arctan(lo/aa), np.arctan(hi/aa)
            phi = 0.5*(p0+p1) + 0.5*(p1-p0)*g1[None, None, None, :]
            x1 = aa*np.tan(phi); jac = aa/np.cos(phi)**2*0.5*(p1-p0)
            x2b = np.broadcast_to(x2, x1.shape)
            qq = x1*x1 + x2b*x2b; Dd = 1j*x1 + nu*qq
            P = np.array([[1-x1*x1/qq, -x1*x2b/qq], [-x1*x2b/qq, 1-x2b*x2b/qq]])
            Zz = np.zeros_like(x1)
            Xm = np.array([[x1, x2b, Zz, Zz], [Zz, Zz, x1, x2b]])
            Mm = 1j*np.einsum('ab...,bc...->ac...', P, Xm)/Dd
            wt = np.broadcast_to(0.5*gw2[None, None, :, None]*gw1[None, None, None, :]*jac/d1, x1.shape)
            Q = np.einsum('abkl,oiabkl,ojabkl->abij', wt, Mm.conj(), Mm)
            Mb[c0:c0+4] = np.einsum('abkl,ojabkl->aboj', wt, Mm)
            ev, V = np.linalg.eigh(Q); ev = np.clip(ev, 0, None)
            R[c0:c0+4] = np.einsum('abik,abk,abjk->abij', V, np.sqrt(ev), V.conj())
        s.Ravg = R
        s.mask_avg = np.zeros(K1.shape, bool); s.mask_avg[np.ix_(i1, i2)] = True
        tmp = s.Mbar[:, :, i1]; tmp[:, :, :, i2] = np.moveaxis(Mb, (2, 3), (0, 1)); s.Mbar[:, :, i1] = tmp

    def outmap(s, Th):
        v = np.einsum('ac...,c...->a...', s.M, Th); v[:, s.mask_avg] = 0
        i1, i2 = s.avg_i
        vb = np.einsum('abij,jab->iab', s.Ravg, Th[:, i1][:, :, i2])
        return v, vb
    def outmap_H(s, v, vb):
        Th = np.einsum('ac...,a...->c...', s.M.conj(), v)
        i1, i2 = s.avg_i; Th[:, s.mask_avg] = 0
        add = np.einsum('abji,jab->iab', s.Ravg.conj(), vb)
        tmp = Th[:, i1]; tmp[:, :, i2] += add; Th[:, i1] = tmp
        return Th
    def v2bar(s, Th):          # second component of S div(G) as a field (first-moment cell average)
        return np.real(ifft(np.einsum('c...,c...->...', s.Mbar[1], Th)))
    def v2bar_H(s, f):
        return np.real(ifft(s.Mbar[1].conj()[None]*fft(f)[None]))

class PRef:
    """similarity-wake production reference: T, A, C = (I+TA)^{-1}."""
    def __init__(s, b, F, N=1, x0=0.0, build=True):
        s.b = b; s.F = F; s.N = N
        X, Y = b.X, b.Y; xs = X - x0
        ok = b.win & (xs > 1e-6)
        sig = np.sqrt(4*nu*np.where(ok, xs, 1.0)); eta = Y/sig
        G = np.where(ok, np.exp(-eta**2)/(np.sqrt(np.pi)*sig), 0.0)
        s.cols = np.where(ok.any(1))[0]; s.nc = len(s.cols)
        s.phi = np.array([G*hermval(eta, np.eye(n+1)[n])/np.sqrt(2.0**n*factorial(n)) for n in range(N)])  # chi G g_n
        s.phi = s.phi[:, s.cols, :]
        s.wsim = -F*G
        if build: s.build()
    def T(s, u2):              # field (nx,ny) -> c (N, nc)
        return np.einsum('nij,ij->ni', s.phi, u2[s.cols])*s.b.hy
    def h(s, c):               # c (N,nc) -> field chi G sum c_n g_n  (nx,ny)
        f = np.zeros(s.b.X.shape); f[s.cols] = np.einsum('nij,ni->ij', s.phi, c); return f
    def Th(s, f):              # adjoint of h in (field l2, c l2 with weight 1): c = sum_j phi f
        return np.einsum('nij,ij->ni', s.phi, f[s.cols])
    def slot12(s, f):
        Z = np.zeros((4,) + f.shape); Z[1] = f; return Z
    def build(s):
        b = s.b; n = s.N*s.nc; TA = np.zeros((n, n))
        for m in range(s.N):
            for k in range(s.nc):
                c = np.zeros((s.N, s.nc)); c[m, k] = 1
                v2 = b.v2bar(fft(s.slot12(-s.F*s.h(c))))
                TA[:, m*s.nc + k] = s.T(v2).ravel()
        s.TA = TA
        Hs = 0.5*(TA + TA.T); s.lam_min_herm = float(np.linalg.eigvalsh(Hs).min())
        s.C = np.linalg.inv(np.eye(n) + TA)
        s.normC = float(np.linalg.norm(s.C, 2))
        return s

class Kp:
    """u (L2sigma box) -> (I+AT)^{-1} S_A B_rem u ;  what='comp' (default), 'rem' (no inverse), 'ACT' (A C T alone)."""
    def __init__(s, b, w1, w2, pr, what='comp'):
        s.b = b; s.pr = pr; s.what = what
        s.w1 = np.where(b.win, w1, 0.0); s.w2 = np.where(b.win, w2, 0.0)
        s.n = 2*b.nx*b.ny
    def _P(s, u):
        b = s.b; uh = fft(u)
        return np.real(ifft(np.array([b.P11*uh[0] + b.P12*uh[1], b.P12*uh[0] + b.P22*uh[1]])))
    def Theta(s, u):
        pr = s.pr
        if s.what == 'ACT':
            c = (pr.C @ pr.T(u[1]).ravel()).reshape(pr.N, pr.nc)
            return pr.slot12(-pr.F*pr.h(c))
        w1, w2 = s.w1, s.w2
        G12ref = -pr.F*pr.h(pr.T(u[1]))            # wsim * Pi_N u2  = -F chi G sum g_n T_n u
        Th = np.array([2*w1*u[0], w1*u[1] + w2*u[0] - G12ref, w1*u[1] + w2*u[0], 2*w2*u[1]])
        if s.what == 'comp':
            tau = pr.T(s.b.v2bar(fft(Th))).ravel()
            c = (pr.C @ tau).reshape(pr.N, pr.nc)
            Th[1] += pr.F*pr.h(c)
        return Th
    def ThetaH(s, g):          # adjoint of Theta (real fields, 4 slots) -> u (2,nx,ny)
        pr = s.pr; b = s.b
        if s.what == 'ACT':
            c = pr.C.T @ pr.Th(-pr.F*g[1]).ravel()
            u = np.zeros((2,) + b.X.shape); u[1][pr.cols] = np.einsum('nij,ni->ij', pr.phi, c.reshape(pr.N, pr.nc))*b.hy
            return u
        g = g.copy()
        if s.what == 'comp':
            c = pr.C.T @ pr.Th(pr.F*g[1]).ravel()              # adjoint of c-branch
            tauH = np.zeros(b.X.shape); tauH[pr.cols] = np.einsum('nij,ni->ij', pr.phi, c.reshape(pr.N, pr.nc))*b.hy
            gh = np.real(ifft(np.einsum('c...,...->c...', b.Mbar[1].conj(), fft(tauH))))
            g = g + gh
        w1, w2 = s.w1, s.w2
        u0 = 2*w1*g[0] + w2*g[1] + w2*g[2]
        u1 = w1*g[1] + w1*g[2] + 2*w2*g[3]
        # -G12ref term:  +F chi G sum g_n T_n u  in slot 1
        cc = pr.Th(pr.F*g[1])
        u1 = u1.copy(); u1[pr.cols] += np.einsum('nij,ni->ij', pr.phi, cc)*b.hy
        return np.array([u0, u1])
    def fwd(s, x):
        return s.b.outmap(fft(s.Theta(s._P(x.reshape(2, s.b.nx, s.b.ny)))))
    def adj(s, v, vb):
        g = np.real(ifft(s.b.outmap_H(v, vb)))
        return s._P(s.ThetaH(g)).ravel()
    def norm(s, tol=1e-4, seed=0, k=1):
        op = sla.LinearOperator((s.n, s.n), matvec=lambda x: s.adj(*s.fwd(x)), dtype=float)
        ev = sla.eigsh(op, k=k, which='LA', tol=tol, ncv=max(10, 2*k+4), v0=np.random.default_rng(seed).standard_normal(s.n),
                       return_eigenvectors=False)
        return sorted(np.sqrt(np.clip(ev, 0, None)))[::-1]

def selftest():
    b = Box4(10., 40., 10., 0.5, 0.5, P=3)
    w1 = 0.1*np.exp(-((b.X-20)**2 + b.Y**2)/20); w2 = 0.05*np.exp(-((b.X-15)**2 + (b.Y-2)**2)/10)
    pr = PRef(b, 1.4, N=2)
    print(f"TA size {pr.TA.shape}, min eig Herm(TA) = {pr.lam_min_herm:.3e}, ||C|| = {pr.normC:.4f}")
    # conj-symmetry of Mbar (real-field consistency)
    f = np.random.default_rng(3).standard_normal(b.X.shape)
    z = ifft(np.einsum('c...,c...->...', b.Mbar[1], fft(pr.slot12(f))))
    print(f"imag/real of Mbar-field: {np.abs(z.imag).max()/np.abs(z.real).max():.2e}")
    for what in ('comp', 'rem', 'ACT'):
        K = Kp(b, w1, w2, pr, what); rng = np.random.default_rng(1)
        x = rng.standard_normal(K.n); v, vb = K.fwd(x)
        y = rng.standard_normal(v.shape) + 1j*rng.standard_normal(v.shape); yb = rng.standard_normal(vb.shape) + 1j*rng.standard_normal(vb.shape)
        lhs = np.real(np.vdot(y, v) + np.vdot(yb, vb)); rhs = np.dot(K.adj(y, yb), x)
        print(f"adjoint {what}: rel {abs(lhs-rhs)/abs(lhs):.2e}")

if __name__ == '__main__':
    selftest()
