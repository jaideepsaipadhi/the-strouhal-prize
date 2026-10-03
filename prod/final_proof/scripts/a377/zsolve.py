"""377: reusable annulus solver (least squares in r, Chebyshev nodal unknowns, block Jacobian) for the hybrid OUTER zone or a
Fourier INNER annulus; boundary rows: 'data' (psi, psi_r given), 'soft' (zeta_r = 0, psi given), 'dtn' (gal_bc closure rows A,B)."""
import numpy as np, sys, os
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), 'gal')]
import hbasis as hb, hres_b, jblock2
def mm(A, B):
    """fast (...,n)@(n,p) via reshape (stacked complex matmul is ~100x slower)"""
    return (A.reshape(-1, A.shape[-1]) @ B).reshape(A.shape[:-1] + (B.shape[-1],))
NU = 2/65; OM = 0.4392314457
def cheb(Nr, a, b):
    j = np.arange(Nr); xc = np.cos(np.pi*j/(Nr-1))[::-1]; rn = a + (b-a)*(xc+1)/2
    cc = np.ones(Nr); cc[0] = cc[-1] = 2; cc *= (-1)**j
    X = np.tile(xc, (Nr, 1)).T; dX = X - X.T; D = np.outer(cc, 1/cc)/(dX + np.eye(Nr)); D -= np.diag(D.sum(1)); D *= 2/(b-a)
    wb = (-1.0)**j*np.r_[0.5, np.ones(Nr-2), 0.5]
    return rn, D, wb
def base_d(r, th):
    f = [r - 2 + 1/r, 1 - 1/r**2, 2/r**3, -6/r**4, 24/r**5]; return [fq*np.sin(th) for fq in f]
class Annulus:
    def __init__(self, a, b, K, Nr, NT, basis, UC=1.0, NQ=None, bc_a=None, bc_b=None, WBC=30.0):
        self.a, self.b, self.K, self.Nr, self.NT, self.UC, self.WBC = a, b, K, Nr, NT, UC, WBC
        self.th = 2*np.pi*np.arange(NT)/NT - np.pi
        self.basis = basis
        self.rn, self.D, wb = cheb(Nr, a, b)
        NQ = NQ or 2*Nr; xg, wg = np.polynomial.legendre.leggauss(NQ)
        self.rq = a + (b-a)*(xg+1)/2; self.wq = wg*(b-a)/2
        def irow(r):
            d_ = r - self.rn
            if np.min(np.abs(d_)) < 1e-13: return (np.abs(d_) < 1e-13).astype(float)
            L = wb/d_; return L/L.sum()
        self.irow = irow; self.IQ = np.array([irow(r) for r in self.rq])
        self.Bd = [basis(r, self.th) for r in self.rn]; self.BQ = [basis(r, self.th) for r in self.rq]
        self.Nb = self.Bd[0][0].shape[0]
        def tq(B_): Q, _ = np.linalg.qr(B_[0].T); return Q.conj().T
        self.Tst = [tq(B_) for B_ in self.Bd]; self.TQ = [tq(B_) for B_ in self.BQ]
        self.BASEQ = [base_d(r, self.th) for r in self.rq]
        self.DpK = []
        for k in range(K+1):
            ph = -1j*k*OM/UC; Dk = self.D + ph*np.eye(Nr); E = np.exp(ph*(self.rn-a))[:, None]; L_ = [np.eye(Nr)]
            for q in range(4): L_.append(Dk @ L_[-1])
            self.DpK.append([E*Lq for Lq in L_])
        self.N = 2*(K+1)*Nr*self.Nb
        self.bc_a, self.bc_b = bc_a, bc_b
        self.JBC = None
        self.force = None      # optional list over rq of (K+1, NT) forcing subtracted from the residual (manufactured tests)
    # ---- fields
    def _sm(self, Ak):   # Ak (B,K+1,Nr,Nb)
        return [np.stack([np.exp(1j*k*OM/self.UC*(self.rn-self.a))[None, :, None]*(self.DpK[k][q] @ Ak[:, k]) for k in range(self.K+1)], 1) for q in range(5)]
    def _full(self, v_):
        K = self.K; B_ = v_.shape[0]; fl = np.zeros((B_, 2*K+1, self.NT), complex); fl[:, K:] = v_; fl[:, :K] = np.conj(v_[:, 1:][:, ::-1]); return fl
    def fields_at(self, X, r, Bmat=None):
        """psi_d (d=0..4) of the perturbation at radius r (any r in [a,b]); X (B,N) real -> list of (B,2K+1,NT)"""
        Ak = X.view(complex).reshape(X.shape[0], self.K+1, self.Nr, self.Nb); sm = self._sm(Ak)
        Bm = Bmat if Bmat is not None else self.basis(r, self.th); w = self.irow(r)
        ph = np.exp(-1j*np.arange(self.K+1)*OM/self.UC*(r-self.a))[None, :, None]
        loc = [ph*np.tensordot(sm[q], w, axes=([2], [0])) for q in range(5)]
        return [self._full(sum(comb(d, q)*mm(loc[q], Bm[d-q]) for q in range(d+1))) for d in range(5)]
    # ---- boundary rows (linear in X given fixed data / D)
    def _bc_side(self, X, side):
        spec = self.bc_a if side == 'a' else self.bc_b
        r = self.a if side == 'a' else self.b; ii = 0 if side == 'a' else self.Nr-1
        P = self.fields_at(X, r, self.Bd[ii]); K, NT = self.K, self.NT; T = self.Tst[ii]; s = np.sqrt(2*np.pi/NT)
        kind = spec[0]; rows = []
        if kind == 'data':                   # spec[1](d) -> (K+1, NT) target psi^(d), d = 0, 1
            for d in (0, 1): rows.append(self.WBC*mm(P[d][:, K:] - spec[1](d)[None], T.T)*s)
        elif kind == 'soft':                 # psi given (spec[1](0)), zeta_r = 0
            rows.append(self.WBC*mm(P[0][:, K:] - spec[1](0)[None], T.T)*s)
            m = np.fft.fftfreq(NT, 1/NT); d2 = lambda f: np.fft.ifft(-m**2*np.fft.fft(f, axis=-1), axis=-1)
            z1 = -(P[3] + P[2]/r - P[1]/r**2 + d2(P[1])/r**2 - 2*d2(P[0])/r**3)
            rows.append(self.WBC*mm(z1[:, K:]*r**2, T.T)*s)
        elif kind == 'dtn':                  # gal_bc closure rows A (m != 0), B (all m) on the Fourier trace, D fixed = spec[1]
            import gal_bc as gb
            Mt = spec[2]; cl = spec[3]; D = spec[1]
            th0 = self.th + np.pi                    # FFT expects theta from 0; shift grid
            mvec = np.arange(-Mt, Mt+1); Ef = np.exp(-1j*np.outer(mvec, self.th))/NT     # Fourier coefficients on our theta grid
            out = []
            for k in range(K+1):
                Tk = np.stack([mm(P[q][:, K+k], Ef.T) for q in range(4)], 1)            # (B, 4, 2Mt+1)
                if k == 0: Tk = Tk + spec[4][None]
                rr = []
                for bI in range(Tk.shape[0]):
                    A, Bw = cl.rows(k, OM, Tk[bI], D); nz = mvec != 0
                    rr.append(np.concatenate([A[nz], Bw]))
                out.append(np.array(rr))
            rows.append(self.WBC*np.stack(out, 1)*spec[5])
        return [q_.reshape(X.shape[0], -1) for q_ in rows]
    def bc_rows(self, X):
        return np.concatenate(self._bc_side(X, 'a') + self._bc_side(X, 'b'), 1)
    # ---- residual rows
    def res_rows(self, X):
        K, NT = self.K, self.NT; out = []
        Ak = X.view(complex).reshape(X.shape[0], K+1, self.Nr, self.Nb); sm = self._sm(Ak)
        for iq, r in enumerate(self.rq):
            ph = np.exp(-1j*np.arange(K+1)*OM/self.UC*(r-self.a))[None, :, None]
            loc = [ph*np.tensordot(sm[q], self.IQ[iq], axes=([2], [0])) for q in range(5)]
            P = [self._full(sum(comb(d, q)*mm(loc[q], self.BQ[iq][d-q]) for q in range(d+1))) for d in range(5)]
            R = hres_b.residual_b(P, r, K, OM, NU, NT, base=self.BASEQ[iq])
            if self.force is not None: R = R.copy(); R[:, K:] -= self.force[iq][None]
            out.append(mm(R[:, K:], self.TQ[iq].T)*np.sqrt(2*np.pi/NT*self.wq[iq]))
        return np.concatenate([q_.reshape(X.shape[0], -1) for q_ in out], 1)
    def F(self, x):
        X = x[None]; return np.concatenate([self.res_rows(X), self.bc_rows(X)], 1)[0].view(float)
    def J(self, x):
        g = dict(K=self.K, Nr=self.Nr, Nb=self.Nb, NT=self.NT, rq=self.rq, IQ=self.IQ, BQ=self.BQ, TQ=self.TQ, wq=self.wq,
                 Om=OM, nu=NU, UC=self.UC, a=self.a, rn=self.rn, DpK=self.DpK, D=self.D, BASEQ=self.BASEQ)
        Jr = jblock2.assemble(g, x)
        # BC rows are affine in x (data enters only the constant): J_BC by differences from 0, cached per data change
        if self.JBC is None:
            z0 = self.bc_rows(np.zeros((1, self.N)))[0].view(float); cols = []
            for c0 in range(0, self.N, 256):
                c1 = min(self.N, c0+256); E_ = np.zeros((c1-c0, self.N)); E_[np.arange(c1-c0), np.arange(c0, c1)] = 1.0
                cols.append((self.bc_rows(E_).view(float) - z0[None]).T)
            self.JBC = np.hstack(cols)
        return np.vstack([Jr, self.JBC])
    def solve(self, x0=None, its=4, log=print):
        x = np.zeros(self.N) if x0 is None else x0.copy(); f = self.F(x)
        for it in range(its):
            Jm = self.J(x); dx = np.linalg.lstsq(Jm, -f, rcond=None)[0]
            lam = 1.0; nf = np.linalg.norm(f)
            while lam > 1e-3:
                fn = self.F(x + lam*dx)
                if np.linalg.norm(fn) <= nf*(1+1e-12): break
                lam /= 2
            x = x + lam*dx; f = fn
            log(f"   GN {it}: |F| {np.linalg.norm(f):.3e} (lam {lam})")
            if abs(np.linalg.norm(f) - nf) < 1e-4*nf: break
        self.x = x; return x
    def strong_residual(self, x, radii):
        """true strong residual / max|zeta_k| at given radii (any r, incl. between nodes)"""
        out = []
        for r in radii:
            P = self.fields_at(x[None], r)
            base = base_d(r, self.th)
            R = hres_b.residual_b(P, r, self.K, OM, NU, self.NT, base=base)[0]
            m = np.fft.fftfreq(self.NT, 1/self.NT); d2 = lambda f: np.fft.ifft(-m**2*np.fft.fft(f, axis=-1), axis=-1)
            z = -(P[2][0] + P[1][0]/r + d2(P[0][0])/r**2)
            out.append([np.abs(R[self.K+k]).max()/max(np.abs(z[self.K+k]).max(), 1e-300) for k in range(self.K+1)])
        return np.array(out)
def hybrid(m0, n, s=0.8):
    return lambda r, th: hb.basis_rderivs(r, th, m0, n, s, NU)
def fourier(M):
    def f(r, th):
        Fo = np.exp(1j*np.outer(np.arange(-M, M+1), th)); return [Fo] + [np.zeros_like(Fo)]*4
    return f
