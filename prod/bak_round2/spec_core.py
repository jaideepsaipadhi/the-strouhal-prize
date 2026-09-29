"""spec_: SPECTRAL ORBIT PIPELINE (ROUTE_B_RESIDUAL rounds 3-5).

Discretisation (collocation / pseudo-spectral, time-grid form, all REAL unknowns):
  xi = ln r in [0, L], L = ln Rn, Chebyshev-Gauss-Lobatto nodes xi_i = L(1 - cos(pi i/N))/2 (i = 0 wall).
  phi in [0, 2pi), Np uniform nodes (Np ODD: no Nyquist ambiguity), Fourier.
  tau = Om t in [0, 2pi), NT = 2K+1 uniform nodes, Fourier (harmonics |k| <= K).
  Wake sine map with r-dependent strength:  theta = phi - a(xi) sin phi,  a = 1 - delta,
  delta(xi) = 0.25 e^{-xi/2}  (0.25 at the wall = omann/corb AM = 0.75; 0.025 at r = 100).
Metric (round 3): Th = 1 - a cos phi,  D_th = Th^{-1} d_phi,  D_xi|th = d_xi + c d_phi,  c = a' sin phi / Th.
Equations = orbit.py / omann.py, continuum form (psi = TOTAL streamfunction, nu = 2/Re):
  G = D_xi^2 psi + D_th^2 psi + e^{2xi} om                                 (= r^2 (Lap psi + om))
  F = nu e^{-2xi}(D_xi^2 + D_th^2) om - e^{-2xi}(psi_th om_xi - psi_xi om_th) - Om d_tau om
  wall  (xi=0): psi = 0 (G row),  psi_xi = 0 (F row)      [the continuum no-slip pair; omann's Woods row is its FD form]
  outer (xi=L): G: psi_xi + Lam psi - Rn(sin th + Lam sin th) - Rn s_src(Re) D
                F: harmonic k: rs_k(om_xi - q2_k om - tsin_k D_th om - j2_k/(2 z_k) D_th^2 om)   (omann fix=True rows)
  drag: D - nu <closed_int (om_xi - om) sin th dth>_t ;  amplitude: <phiref, om_hat_1> = eps (complex).
Products psi_th*om_xi etc. are DEALIASED in (phi, t) by 3/2 padding (quadratic products exact in phi,t).
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, time
import omann


def delta(xi): return 0.25*np.exp(-xi/2)


def cheb(N):
    x = np.cos(np.pi*np.arange(N+1)/N)
    c = np.hstack([2, np.ones(N-1), 2])*(-1)**np.arange(N+1)
    X = np.tile(x, (N+1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1/c)/(dX + np.eye(N+1))
    D = D - np.diag(D.sum(1))
    return D, x


def fdw(x0, xs, m):
    """Fornberg-type weights for derivative m at x0 from nodes xs (small Vandermonde solve)."""
    n = len(xs); A = np.vander(xs - x0, n, increasing=True).T
    b = np.zeros(n); b[m] = [1, 1, 2][m]
    return np.linalg.solve(A, b)


class Spec:
    def __init__(self, N, Np, K, Rn=100.0):
        self.N, self.Np, self.K, self.Rn = N, Np, K, Rn
        self.Nx = N+1; self.NT = 2*K+1
        self.L = np.log(Rn)
        Dc, x = cheb(N)
        self.xi = self.L*(1 - x)/2
        self.Dx = -(2/self.L)*Dc
        self.r = np.exp(self.xi)
        self.phi = 2*np.pi*np.arange(Np)/Np; self.dphi = 2*np.pi/Np
        d = delta(self.xi); self.a = 1 - d; self.a1 = 0.5*d
        A = self.a[:, None]; A1 = self.a1[:, None]
        cp, snp = np.cos(self.phi)[None, :], np.sin(self.phi)[None, :]
        self.Th = 1 - A*cp
        self.c = A1*snp/self.Th
        self.theta = self.phi[None, :] - A*snp
        self.kp = np.round(np.fft.fftfreq(Np, 1.0/Np)).astype(int)
        self.kt = np.round(np.fft.fftfreq(self.NT, 1.0/self.NT)).astype(int)
        self.E2 = np.exp(2*self.xi)[None, :, None]
        # padded sizes for dealiasing (odd)
        self.NTp = 3*K + 1 + (3*K) % 2 if K > 0 else 1
        if self.NTp % 2 == 0: self.NTp += 1
        M = (Np-1)//2; self.Npp = 3*M + 1
        if self.Npp % 2 == 0: self.Npp += 1
        # outer ring (constant a = a(L)): omann's Lam, Dth, border
        self.aL = self.a[-1]
        self.thL = self.phi - self.aL*np.sin(self.phi)
        self.th0 = self.phi - self.a[0]*np.sin(self.phi)
        self._ann = omann.Ann(4, Np, Rn, 2.0/50.0, 0.0, a=self.aL)
        assert np.allclose(self._ann.th, self.thL)
        self.Lam = self._ann.Lam.copy()
        self.DthL = self._ann.Dth.copy(); self.D2thL = self.DthL @ self.DthL
        self._ssrc_cache = {}
        self.cheb_s = None
        # Fourier diff matrix in phi (for border rows)
        F = np.fft.fft(np.eye(Np), axis=0)
        self.Dphi = np.real(np.fft.ifft(1j*self.kp[:, None]*F, axis=0))

    # ---------------- s_src(Re): exact from omann.border, or a Chebyshev interpolant on [Rlo, Rhi]
    def ssrc_exact(self, Re):
        key = float(Re)
        if key not in self._ssrc_cache:
            an = omann.Ann(4, self.Np, self.Rn, 2.0/Re, 0.0, a=self.aL)
            self._ssrc_cache[key] = an.s_src.copy()
        return self._ssrc_cache[key]

    def build_ssrc_interp(self, Rlo, Rhi, n=12):
        j = np.arange(n); xs = np.cos(np.pi*(2*j+1)/(2*n))
        Rs = (Rlo+Rhi)/2 + (Rhi-Rlo)/2*xs
        vals = np.array([self.ssrc_exact(R) for R in Rs])
        self.cheb_s = (Rlo, Rhi, np.polynomial.chebyshev.chebfit(xs, vals, n-1))
        Rm = 0.5*(Rs[0]+Rs[1]); v = self.ssrc_exact(Rm)
        err = np.abs(self.ssrc(Rm, force_interp=True) - v).max()
        return err

    def ssrc(self, Re, force_interp=False):
        if self.cheb_s is not None and (force_interp or float(Re) not in self._ssrc_cache):
            Rlo, Rhi, C = self.cheb_s
            if Rlo <= Re <= Rhi:
                return np.polynomial.chebyshev.chebval((2*Re-Rlo-Rhi)/(Rhi-Rlo), C)
        return self.ssrc_exact(Re)

    # ---------------- outer symbol (omann.symbol fix=True, verbatim formulas)
    def symbol(self, Re, lam_e):
        nu = 2.0/Re; lam = 1.0/(2*nu)
        mu = omann.mu_of(lam, lam_e); z = mu*self.Rn; t = lam/mu
        th = self.thL; c = np.cos(th); s2 = np.sin(th)**2; j2 = 1.0 - 1.0/z
        q2 = z*(t*c - 1.0) - 0.5 + j2/(8*z) + j2*(z*t*t*s2/2.0 + (t/2)*c)
        tsin = j2*t*np.sin(th); rs = 1.0/(1.0 - q2)
        return q2, tsin, rs, j2/(2*z)

    # ---------------- spectral operators on arrays (NT, Nx, Np)
    def dph(self, f):
        return np.real(np.fft.ifft(1j*self.kp*np.fft.fft(f, axis=-1), axis=-1))

    def dxi(self, f): return np.einsum('ij,ljk->lik', self.Dx, f)
    def Dth(self, f): return self.dph(f)/self.Th
    def Dxt(self, f): return self.dxi(f) + self.c*self.dph(f)
    def L2(self, f): return self.Dxt(self.Dxt(f)) + self.Dth(self.Dth(f))
    def dtau(self, f):
        if self.NT == 1: return np.zeros_like(f)
        return np.real(np.fft.ifft(1j*self.kt[:, None, None]*np.fft.fft(f, axis=0), axis=0))

    def _pad(self, f):
        """values on (NT,.,Np) -> values on (NTp,.,Npp) by exact trig interpolation."""
        H = np.fft.fft(np.fft.fft(f, axis=0), axis=2)
        P = np.zeros((self.NTp, f.shape[1], self.Npp), complex)
        it = self.kt % self.NTp; ip = self.kp % self.Npp
        P[np.ix_(it, np.arange(f.shape[1]), ip)] = H
        return np.real(np.fft.ifft(np.fft.ifft(P, axis=0), axis=2))*(self.NTp*self.Npp)/(self.NT*self.Np)

    def _trunc(self, g):
        H = np.fft.fft(np.fft.fft(g, axis=0), axis=2)
        it = self.kt % self.NTp; ip = self.kp % self.Npp
        Q = H[np.ix_(it, np.arange(g.shape[1]), ip)]
        return np.real(np.fft.ifft(np.fft.ifft(Q, axis=0), axis=2))*(self.NT*self.Np)/(self.NTp*self.Npp)

    def prod(self, A, B):
        return self._trunc(self._pad(A)*self._pad(B))

    # ---------------- unknown layout
    @property
    def nf(self): return self.NT*self.Nx*self.Np
    def unpack(self, x):
        s = (self.NT, self.Nx, self.Np); nf = self.nf
        return x[:nf].reshape(s), x[nf:2*nf].reshape(s), x[2*nf], x[2*nf+1], x[2*nf+2]
    def pack(self, psi, om, D, Om, Re):
        return np.concatenate([psi.ravel(), om.ravel(), [D, Om, Re]])

    # ---------------- residual
    def resid(self, x, mode='eps', eps=0.0, phiref=None, Retarget=50.0, parts=False):
        psi, om, D, Om, Re = self.unpack(x)
        nu = 2.0/Re
        psx = self.Dxt(psi); pst = self.Dth(psi); omx = self.Dxt(om); omt = self.Dth(om)
        G = self.Dxt(psx) + self.Dth(pst) + self.E2*om
        adv = self.prod(pst, omx) - self.prod(psx, omt)
        F = nu*(self.Dxt(omx) + self.Dth(omt))/self.E2 - adv/self.E2 - Om*self.dtau(om)
        if parts:
            return G.copy(), F.copy()
        G[:, 0, :] = psi[:, 0, :]
        F[:, 0, :] = psx[:, 0, :]
        ss = self.ssrc(Re)
        fs = self.Rn*(np.sin(self.thL) + self.Lam @ np.sin(self.thL)) + self.Rn*ss*D
        G[:, -1, :] = psx[:, -1, :] + psi[:, -1, :] @ self.Lam.T - fs[None, :]
        w = om[:, -1, :]; wx = omx[:, -1, :]
        wh = np.fft.fft(w, axis=0); wxh = np.fft.fft(wx, axis=0)
        out = np.zeros_like(wh)
        for q, k in enumerate(self.kt):
            q2, tsin, rs, cc = self.symbol(Re, 1j*k*Om)
            out[q] = rs*(wxh[q] - q2*wh[q] - tsin*(self.DthL @ wh[q]) - cc*(self.D2thL @ wh[q]))
        F[:, -1, :] = np.real(np.fft.ifft(out, axis=0))
        wgt = np.sin(self.th0)*self.Th[0]*self.dphi
        rd = D - nu*np.mean(np.sum((omx[:, 0, :] - om[:, 0, :])*wgt[None, :], axis=1))
        if mode == 'steady':
            ex = [rd, Om - 0.0, Re - Retarget]
        else:
            w1 = np.fft.fft(om, axis=0)[1]/self.NT
            amp = np.vdot(phiref, w1.ravel()) - eps
            ex = [rd, amp.real, amp.imag] if mode == 'eps' else [rd, Re - Retarget, amp.imag]
        return np.concatenate([G.ravel(), F.ravel(), ex])

    # ---------------- FD preconditioner (Orszag): 3-point nonuniform xi, 2nd-order periodic phi, exact d_tau,
    # linearised about the current iterate at every time node (harmonic coupling kept), exact border columns.
    def precond(self, x, mode, eps, phiref, Retarget=50.0):
        t0 = time.time()
        psi, om, D, Om, Re = self.unpack(x)
        nu = 2.0/Re
        NT, Nx, Np, nf = self.NT, self.Nx, self.Np, self.nf
        xi = self.xi; Th = self.Th; dp = self.dphi
        Pxi = self.Dxt(psi); Pth = self.Dth(psi); Oxi = self.Dxt(om); Oth = self.Dth(om)
        rows, cols, vals = [], [], []
        L = np.arange(NT)[:, None, None]; I = np.arange(Nx)[None, :, None]; J = np.arange(Np)[None, None, :]
        def ip(l, i, j): return (l*Nx + i)*Np + (j % Np)
        def add(r, c, v):
            r, c, v = np.broadcast_arrays(r, c, v)
            rows.append(r.ravel()); cols.append(c.ravel()); vals.append(v.ravel().astype(float))
        # xi stencils (interior)
        w1 = np.zeros((Nx, 3)); w2 = np.zeros((Nx, 3))
        for i in range(1, Nx-1):
            xs = xi[i-1:i+2]
            w1[i] = fdw(xi[i], xs, 1); w2[i] = fdw(xi[i], xs, 2)
        Ii = np.arange(1, Nx-1)[None, :, None]
        ThI = Th[1:-1][None]
        Thp = (1 - self.a[1:-1, None]*np.cos(self.phi + dp/2))[None]
        Thm = (1 - self.a[1:-1, None]*np.cos(self.phi - dp/2))[None]
        wp = 1.0/(ThI*dp*dp*Thp); wm = 1.0/(ThI*dp*dp*Thm); wd = 1.0/(2*dp*ThI)
        E2 = np.exp(2*xi)[1:-1][None, :, None]
        W1 = w1[1:-1][None, :, :]; W2 = w2[1:-1][None, :, :]
        rP = ip(L, Ii, J); rO = nf + rP
        # G rows
        for s in range(3):
            add(rP, ip(L, Ii+s-1, J), W2[:, :, s:s+1] + 0*rP)
        add(rP, ip(L, Ii, J), -(wp+wm)); add(rP, ip(L, Ii, J+1), wp); add(rP, ip(L, Ii, J-1), wm)
        add(rP, nf + ip(L, Ii, J), E2 + 0*rP)
        # F rows: diffusion
        for s in range(3):
            add(rO, nf + ip(L, Ii+s-1, J), nu*W2[:, :, s:s+1]/E2 + 0*rO)
        add(rO, nf + ip(L, Ii, J), -nu*(wp+wm)/E2); add(rO, nf + ip(L, Ii, J+1), nu*wp/E2)
        add(rO, nf + ip(L, Ii, J-1), nu*wm/E2)
        # advection linearised: -(Pth dOxi - Pxi dOth + Oxi dPth - Oth dPxi)/E2
        pt = Pth[:, 1:-1]; px = Pxi[:, 1:-1]; ox = Oxi[:, 1:-1]; ot = Oth[:, 1:-1]
        for s in range(3):
            add(rO, nf + ip(L, Ii+s-1, J), -pt*W1[:, :, s:s+1]/E2)
            add(rO, ip(L, Ii+s-1, J), ot*W1[:, :, s:s+1]/E2)
        add(rO, nf + ip(L, Ii, J+1), px*wd/E2); add(rO, nf + ip(L, Ii, J-1), -px*wd/E2)
        add(rO, ip(L, Ii, J+1), -ox*wd/E2); add(rO, ip(L, Ii, J-1), ox*wd/E2)
        # d_tau (exact, dense in time per node)
        if NT > 1:
            Ft = np.fft.fft(np.eye(NT), axis=0)
            Dt = np.real(np.fft.ifft(1j*self.kt[:, None]*Ft, axis=0))
            for l in range(NT):
                for l2 in range(NT):
                    if abs(Dt[l, l2]) > 1e-15:
                        add(nf + ip(l, Ii, J), nf + ip(l2, Ii, J), -Om*Dt[l, l2] + 0*Ii*J)
        # wall rows
        I0 = 0
        add(ip(L, I0, J), ip(L, I0, J), 1.0 + 0*J*L)
        ww = fdw(xi[0], xi[0:3], 1)
        for s in range(3):
            add(nf + ip(L, I0, J), ip(L, s, J), ww[s] + 0*J*L)
        # outer psi rows
        iN = Nx-1; wo = fdw(xi[iN], xi[iN-2:iN+1], 1)
        for s in range(3):
            add(ip(L, iN, J), ip(L, iN-2+s, J), wo[s] + 0*J*L)
        LamR = self.Lam
        jj, jj2 = np.nonzero(np.abs(LamR) > 1e-14)
        for l in range(NT):
            add(ip(l, iN, jj), ip(l, iN, jj2), LamR[jj, jj2])
        ss = self.ssrc(Re)
        add(ip(L, iN, J), 2*nf + 0*J*L, -self.Rn*ss[None, None, :] + 0*L)
        # outer om rows: M = Fi diag_k(Op_k) F over (t, phi), Op_k = rs_k(d_xi - q2 - tsin Dth - cc D2th)
        Ft = np.fft.fft(np.eye(NT), axis=0); Fi = np.fft.ifft(np.eye(NT), axis=0)
        syms = [self.symbol(Re, 1j*k*Om) for k in self.kt]
        Bxi = np.zeros((NT, Np, NT), complex)     # [l, j, l2] multiplier on om_xi(l2, j)
        B0 = np.zeros((NT*Np, NT*Np), complex)
        for q in range(NT):
            q2, tsin, rs, cc = syms[q]
            Opk = -np.diag(rs*q2) - (rs*tsin)[:, None]*self.DthL - cc*rs[:, None]*self.D2thL
            B0 += np.einsum('l,m,jk->ljmk', Fi[:, q], Ft[q, :], Opk).reshape(NT*Np, NT*Np)
            Bxi += np.einsum('l,m,j->ljm', Fi[:, q], Ft[q, :], rs)
        B0 = np.real(B0); Bxi = np.real(Bxi)
        rr, cc_ = np.nonzero(np.abs(B0) > 1e-14)
        lr, jr = rr // Np, rr % Np; lc, jc = cc_ // Np, cc_ % Np
        add(nf + ip(lr, iN, jr), nf + ip(lc, iN, jc), B0[rr, cc_])
        for s in range(3):
            l_, j_, l2_ = np.nonzero(np.abs(Bxi) > 1e-14)
            add(nf + ip(l_, iN, j_), nf + ip(l2_, iN-2+s, j_), wo[s]*Bxi[l_, j_, l2_])
        # border rows: drag (exact linear functional), amp / fixed rows
        wgt = np.sin(self.th0)*Th[0]*dp
        cD = np.zeros((Nx, Np))
        cD += -nu*np.outer(self.Dx[0], wgt)
        cD[0] += -nu*(self.c[0]*wgt) @ self.Dphi + nu*wgt
        cD /= NT
        for l in range(NT):
            add(2*nf + 0*I*J, nf + ip(l, I, J), cD[None])
        add(np.array([2*nf]), np.array([2*nf]), np.array([1.0]))
        if mode == 'steady':
            add(np.array([2*nf+1, 2*nf+2]), np.array([2*nf+1, 2*nf+2]), np.array([1.0, 1.0]))
        else:
            e = np.exp(-2j*np.pi*np.arange(NT)/NT)/NT
            co = np.conj(phiref.reshape(Nx, Np))[None]*e[:, None, None]
            idx = nf + ip(L, I, J)
            if mode == 'eps':
                add(2*nf+1 + 0*idx, idx, co.real)
            else:
                add(np.array([2*nf+1]), np.array([2*nf+2]), np.array([1.0]))
            add(2*nf+2 + 0*idx, idx, co.imag)
        # Om and Re columns: exact, by central differences of the spectral residual
        Ntot = 2*nf + 3
        for col in (2*nf+1, 2*nf+2):
            if mode == 'steady' and col == 2*nf+1: continue
            h = 1e-6*max(1.0, abs(x[col])); e_ = np.zeros(Ntot); e_[col] = h
            cvec = (self.resid(x+e_, mode, eps, phiref, Retarget) - self.resid(x-e_, mode, eps, phiref, Retarget))/(2*h)
            cvec[2*nf:] = 0.0
            nz = np.nonzero(np.abs(cvec) > 1e-14)[0]
            add(nz, col + 0*nz, cvec[nz])
        A = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(Ntot, Ntot))
        lu = spla.splu(A, permc_spec='COLAMD')
        self.pc_info = dict(nnz=A.nnz, nnzLU=lu.L.nnz + lu.U.nnz, t=time.time()-t0)
        return lu, A


def newton(S, x, mode, eps=0.0, phiref=None, Retarget=50.0, tol=1e-10, maxit=12, gtol=1e-11,
           verbose=True, restart=60, maxiter=4, return_first=False):
    """Newton-GMRES, right-preconditioned by the FD LU (refreshed every iteration). Jv by central
    differences (exact for the quadratic field part up to rounding)."""
    R = S.resid(x, mode, eps, phiref, Retarget); hist = []
    first = None
    for it in range(maxit):
        nr = np.abs(R).max(); hist.append(nr)
        if verbose: print("      it %d |R|_inf = %.3e" % (it, nr), flush=True)
        if nr < tol: break
        lu, _ = S.precond(x, mode, eps, phiref, Retarget)
        xs = max(1.0, np.abs(x).max()); cnt = [0]
        def Av(y):
            v = lu.solve(y); cnt[0] += 1
            nv = np.abs(v).max()
            if nv == 0: return np.zeros_like(v)
            t = 1e-4*xs/nv
            return (S.resid(x+t*v, mode, eps, phiref, Retarget) - S.resid(x-t*v, mode, eps, phiref, Retarget))/(2*t)
        Aop = spla.LinearOperator((len(R),)*2, matvec=Av)
        y, info = spla.gmres(Aop, -R, rtol=gtol, atol=0.0, restart=restart, maxiter=maxiter)
        dx = lu.solve(y)
        if first is None: first = np.abs(dx).max()
        if verbose: print("         gmres its=%d info=%d |dx|=%.2e  (LU nnz %.2e, %.1fs)"
                          % (cnt[0], info, np.abs(dx).max(), S.pc_info['nnzLU'], S.pc_info['t']), flush=True)
        x = x + dx
        R = S.resid(x, mode, eps, phiref, Retarget)
    nr = np.abs(R).max(); hist.append(nr)
    if return_first: return x, nr, hist, first
    return x, nr, hist


# ---------------- spectral interpolation between resolutions
def cheb_coeffs(f, axis=1):
    """values at CGL nodes (i = 0 at x = +1) -> Chebyshev coefficients along axis."""
    f = np.moveaxis(f, axis, 0); N = f.shape[0]-1
    ext = np.concatenate([f, f[-2:0:-1]], axis=0)
    c = np.real(np.fft.fft(ext, axis=0))[:N+1]/N
    c[0] /= 2; c[-1] /= 2
    return np.moveaxis(c, 0, axis)


def cheb_eval(c, s, axis=1):
    c = np.moveaxis(c, axis, -1)
    T = np.cos(np.outer(np.arccos(np.clip(s, -1, 1)), np.arange(c.shape[-1])))
    return np.moveaxis(c @ T.T, -1, axis)


def fourier_resample(f, n, axis):
    m = f.shape[axis]
    if m == n: return f.copy()
    H = np.fft.fft(f, axis=axis)
    k = np.round(np.fft.fftfreq(m, 1.0/m)).astype(int)
    keep = np.abs(k) <= (min(m, n)-1)//2
    sh = list(f.shape); sh[axis] = n
    P = np.zeros(sh, complex)
    src = [slice(None)]*f.ndim; dst = [slice(None)]*f.ndim
    src[axis] = np.nonzero(keep)[0]; dst[axis] = k[keep] % n
    P[tuple(dst)] = H[tuple(src)]
    return np.real(np.fft.ifft(P, axis=axis))*n/m


def prolong(S1, x1, S2):
    """exact spectral prolongation/restriction (Chebyshev in xi, Fourier in phi and t)."""
    p, o, D, Om, Re = S1.unpack(x1)
    out = []
    s2 = np.cos(np.pi*np.arange(S2.N+1)/S2.N)
    for f in (p, o):
        g = cheb_eval(cheb_coeffs(f, 1), s2, 1)
        g = fourier_resample(g, S2.Np, 2)
        g = fourier_resample(g, S2.NT, 0)
        out.append(g)
    return S2.pack(out[0], out[1], D, Om, Re)
