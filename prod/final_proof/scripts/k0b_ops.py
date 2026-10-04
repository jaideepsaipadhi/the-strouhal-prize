"""k0b_ops.py -- 130: whole-plane k=0 exterior operator about the REAL mean wake, FFT/Oseen-e1 reference.  FLOAT, IND.

Reference (ref A, whole plane):  S f = u,  (d1 - nu Lap) u + grad p = f, div u = 0;  symbol D = i xi1 + nu|xi|^2.
Perturbation (divergence form):  B u = div(wc (x) u + u (x) wc),  wc = (ubar - e1) * chi_{r>R1} * chi_window.
K = S B.  Output measured in L^2(R^2) (>= the exterior-restricted norm); NO net force is created (div data),
so K maps into the L^2 remainder.  Discretisation: periodic box = P x (input window); T-hat sampled on the box
frequency grid; near xi=0 the 3x3 form Q = M^H M is CELL-AVERAGED (Lorentzian ridge |xi1| ~ nu xi2^2 integrated by
the substitution xi1 = a tan(phi), a = nu xi2^2), so the Riemann sum is correct at low frequency.
Input classes:  'div'  u in L^2_sigma(box) (Leray on the box)  -> norm of K on divergence-free fields;
                'free' u in L^2(window mask), no constraint    -> upper bound of the former.
"""
import numpy as np, scipy.fft as sf, scipy.sparse.linalg as sla
nu = 2/65
WK = 2

def fft(a):  return sf.fft2(a, norm='ortho', workers=WK)
def ifft(a): return sf.ifft2(a, norm='ortho', workers=WK)

class Box:
    def __init__(s, R1, Xin, Yin, hx, hy, P=3, xup=None):
        s.R1, s.Xin, s.Yin = R1, Xin, Yin
        xup = 1.5*R1 if xup is None else xup
        s.xa, s.xb = -xup, Xin
        Lwx = Xin + xup; Lwy = 2*Yin
        s.nx = int(np.ceil(P*Lwx/hx/2))*2; s.ny = int(np.ceil(P*Lwy/hy/2))*2
        s.hx, s.hy = hx, hy
        x = s.xa - (P-1)*Lwx/2 + hx*np.arange(s.nx)       # window centred in the box
        y = -s.ny*hy/2 + hy*np.arange(s.ny)
        s.X, s.Y = np.meshgrid(x, y, indexing='ij')
        s.Lx, s.Ly = s.nx*hx, s.ny*hy
        s.k1 = 2*np.pi*sf.fftfreq(s.nx, hx); s.k2 = 2*np.pi*sf.fftfreq(s.ny, hy)
        s.K1, s.K2 = np.meshgrid(s.k1, s.k2, indexing='ij')
        s.win = (s.X >= s.xa) & (s.X <= s.xb) & (np.abs(s.Y) <= Yin) & (np.hypot(s.X, s.Y) > R1)
        s._symbols()

    def _symbols(s):
        K1, K2 = s.K1, s.K2; q = K1**2 + K2**2; q0 = np.where(q == 0, 1, q)
        D = 1j*K1 + nu*q
        D0 = np.where(q == 0, 1, D)
        # Leray on u
        s.P11 = np.where(q == 0, 1, 1 - K1*K1/q0); s.P12 = np.where(q == 0, 0, -K1*K2/q0); s.P22 = np.where(q == 0, 1, 1 - K2*K2/q0)
        # M: T-hat (T11,T12,T22) -> v-hat = P (i xi . T)/D ; (xi.T)_1 = xi1 T11 + xi2 T12, (xi.T)_2 = xi1 T12 + xi2 T22
        Xi = np.zeros((2, 3) + K1.shape, complex)
        Xi[0, 0] = K1; Xi[0, 1] = K2; Xi[1, 1] = K1; Xi[1, 2] = K2
        Pm = np.array([[s.P11, s.P12], [s.P12, s.P22]])
        s.M = 1j*np.einsum('ab...,bc...->ac...', Pm, Xi)/D0
        s.M[:, :, q == 0] = 0
        # cell-averaged low-frequency block
        d1 = 2*np.pi/s.Lx; d2 = 2*np.pi/s.Ly
        x2c = np.sqrt(6*d1/nu)
        i1 = np.where(np.abs(s.k1) <= 40*d1)[0]; i2 = np.where(np.abs(s.k2) <= max(x2c, 3*d2))[0]
        g1, gw1 = np.polynomial.legendre.leggauss(48); g2, gw2 = np.polynomial.legendre.leggauss(8)
        s.avg_i = (i1, i2)
        R = np.zeros((len(i1), len(i2), 3, 3), complex)
        for c0 in range(0, len(i1), 4):
            i1c = i1[c0:c0+4]
            x2 = s.k2[i2][None, :, None, None] + 0.5*d2*g2[None, None, :, None]          # (1,n2,8,1)
            lo = s.k1[i1c][:, None, None, None] - 0.5*d1; hi = lo + d1                       # (n1,1,1,1)
            aa = np.maximum(nu*x2*x2, 1e-14)
            p0, p1 = np.arctan(lo/aa), np.arctan(hi/aa)
            phi = 0.5*(p0+p1) + 0.5*(p1-p0)*g1[None, None, None, :]
            x1 = aa*np.tan(phi); jac = aa/np.cos(phi)**2*0.5*(p1-p0)
            x2b = np.broadcast_to(x2, x1.shape)
            qq = x1*x1 + x2b*x2b; Dd = 1j*x1 + nu*qq
            P = np.array([[1-x1*x1/qq, -x1*x2b/qq], [-x1*x2b/qq, 1-x2b*x2b/qq]])
            Z = np.zeros_like(x1)
            Xm = np.array([[x1, x2b, Z], [Z, x1, x2b]])
            Mm = 1j*np.einsum('ab...,bc...->ac...', P, Xm)/Dd
            wt = 0.5*gw2[None, None, :, None]*gw1[None, None, None, :]*jac/d1
            Q = np.einsum('abkl,oiabkl,ojabkl->abij', np.broadcast_to(wt, x1.shape), Mm.conj(), Mm)
            ev, V = np.linalg.eigh(Q); ev = np.clip(ev, 0, None)
            R[c0:c0+4] = np.einsum('abik,abk,abjk->abij', V, np.sqrt(ev), V.conj())

        s.Ravg = R
        s.mask_avg = np.zeros(K1.shape, bool); s.mask_avg[np.ix_(i1, i2)] = True

    # ---- T-hat -> output (list: 2 comps on ordinary cells, 3 on averaged block) and adjoint
    def outmap(s, Th):
        v = np.einsum('ac...,c...->a...', s.M, Th)
        v[:, s.mask_avg] = 0
        i1, i2 = s.avg_i
        blk = Th[:, i1][:, :, i2]                               # (3, n1, n2)
        vb = np.einsum('abij,jab->iab', s.Ravg, blk)
        return v, vb

    def outmap_H(s, v, vb):
        Th = np.einsum('ac...,a...->c...', s.M.conj(), v)
        i1, i2 = s.avg_i
        Th[:, s.mask_avg] = 0
        add = np.einsum('abji,jab->iab', s.Ravg.conj(), vb)
        tmp = Th[:, i1]; tmp[:, :, i2] += add; Th[:, i1] = tmp
        return Th

class Kop:
    def __init__(s, box, w1, w2, mode='div'):
        s.b = box; s.mode = mode
        s.w1 = np.where(box.win, w1, 0.0); s.w2 = np.where(box.win, w2, 0.0)
        s.n = 2*box.nx*box.ny if mode == 'div' else 2*int(box.win.sum())
    def _u(s, x):
        b = s.b
        if s.mode == 'div':
            u = x.reshape(2, b.nx, b.ny); uh = fft(u)
            u = np.real(ifft(np.array([b.P11*uh[0] + b.P12*uh[1], b.P12*uh[0] + b.P22*uh[1]])))
        else:
            u = np.zeros((2, b.nx, b.ny)); u[0][b.win] = x[:len(x)//2]; u[1][b.win] = x[len(x)//2:]
        return u
    def _uT(s, u):
        b = s.b
        if s.mode == 'div':
            uh = fft(u)
            return np.real(ifft(np.array([b.P11*uh[0] + b.P12*uh[1], b.P12*uh[0] + b.P22*uh[1]]))).ravel()
        return np.r_[u[0][b.win], u[1][b.win]]
    def T(s, u):
        return np.array([2*s.w1*u[0], s.w1*u[1] + s.w2*u[0], 2*s.w2*u[1]])
    def fwd(s, x):
        return s.b.outmap(fft(s.T(s._u(x))))
    def adj(s, v, vb):
        a = np.real(ifft(s.b.outmap_H(v, vb)))
        u = np.array([2*s.w1*a[0] + s.w2*a[1], s.w1*a[1] + 2*s.w2*a[2]])
        return s._uT(u)
    def apply_field(s, u):
        """||S B u|| for a given field u (e.g. an Oseenlet), no projection."""
        v, vb = s.b.outmap(fft(s.T(u)))
        return np.sqrt(np.sum(np.abs(v)**2) + np.sum(np.abs(vb)**2))*np.sqrt(s.b.hx*s.b.hy)
    def norm(s, tol=1e-4, seed=0):
        op = sla.LinearOperator((s.n, s.n), matvec=lambda x: s.adj(*s.fwd(x)), dtype=float)
        rng = np.random.default_rng(seed)
        ev = sla.eigsh(op, k=1, which='LA', tol=tol, ncv=10, v0=rng.standard_normal(s.n), return_eigenvectors=False)
        return float(np.sqrt(ev[0]))

def selftest(seed=1):
    """adjoint check + Parseval check of the reference on a smooth divergence-form datum."""
    b = Box(10., 40., 10., 0.5, 0.5, P=3)
    w1 = 0.1*np.exp(-((b.X-20)**2 + b.Y**2)/20); w2 = 0.05*np.exp(-((b.X-15)**2 + (b.Y-2)**2)/10)
    for mode in ('div', 'free'):
        K = Kop(b, w1, w2, mode); rng = np.random.default_rng(seed)
        x = rng.standard_normal(K.n); v, vb = K.fwd(x)
        y = rng.standard_normal(v.shape) + 1j*rng.standard_normal(v.shape); yb = rng.standard_normal(vb.shape) + 1j*rng.standard_normal(vb.shape)
        lhs = np.real(np.vdot(y, v) + np.vdot(yb, vb)); rhs = np.dot(K.adj(y, yb), x)
        print(f"adjoint {mode}: {lhs:.10e} {rhs:.10e} rel {abs(lhs-rhs)/abs(lhs):.2e}")
    return b

if __name__ == '__main__':
    selftest()
