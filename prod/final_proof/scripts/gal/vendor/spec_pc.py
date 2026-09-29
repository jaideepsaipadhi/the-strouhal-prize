"""spec_pc.py -- Group C round 2, item (B): harmonic-block preconditioner for spec_core.Spec.resid (C2 Newton-GMRES).

DIAGNOSIS (C_ROUND2.md sec B; tiny test N16 Np21 K2, exact Jacobian J by columns, eigenvalues of A^-1 J):
  the old preconditioners (spec_core.precond "Orszag FD", spec_newton.PcFD "FD orbit Jacobian") discretise d_phi by
  2nd-order central differences on the sine-mapped grid (Th = 1 - a cos phi from delta to 2-delta).  For the
  advection and the Th^-2 d_phi^2 terms this is NOT spectrally equivalent to the Fourier operator: A^-1 J has 71
  eigenvalues with Re < 0 and |ev| in [0.17, 34]; GMRES stalls at rel 1e-2..1e-5 (restart 40..200).
  Replacing ONLY d_phi by the exact Fourier matrix (FD xi kept) removes most of it; exact xi AND phi, with the
  coefficients frozen at their TIME MEAN (harmonics decoupled), gives |ev| in [0.2, 6.6], 4 eigenvalues Re<0,
  GMRES rel 1e-6 in ~30 its.  The FD-xi error, the missing c = a' sin/Th cross terms, the one-sided FD boundary
  stencils and the time coupling are secondary.

PRECONDITIONER P ("harm"): P^-1 = bordered solve with
  B_k (k = 0..K, complex, size 2 Nx Np):  exact spectral linearisation of the interior G, F rows about the
      TIME-MEAN coefficient fields (Dth psi, Dxt psi, Dth om, Dxt om averaged over tau), d_tau -> i k Om;
      wall rows psi = 0, Dxt psi = 0 and outer rows (Dxt psi + Lam psi; rs_k(om_xi - q2_k om - tsin_k D_th om
      - cc_k D_th^2 om)) EXACT (these are harmonic-diagonal in spec_core.resid).
      xi='exact': Chebyshev D in xi (dense block LU)   [low res only: memory 16 (2 Nx Np)^2 bytes per k]
      xi='fd'   : 3-point FD in xi for interior rows, exact boundary rows (sparse LU, natural xi-major order)
  border (3 scalar unknowns D, Om, Re and the 3 extra rows drag / amplitude / Re): EXACT columns (central
      differences of resid, exact for the linear part), exact rows (explicit linear functionals), 3x3 Schur
      complement: 3 extra block solves at set-up.
  Negative harmonics by conjugation (real fields).  Equivariant under Fix(S) (time mean commutes with S).
"""
import time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, scipy.linalg as sla
import spec_core


_PC_ONE = None
def _pc_call(k): return _PC_ONE(k)


def _fdm(xs, m, w):
    """w-point (w odd) finite-difference matrix of derivative m on the nodes xs (centred, one-sided near the ends)."""
    n = len(xs); D = np.zeros((n, n)); h = w//2
    for i in range(n):
        s = min(max(i-h, 0), n-w); D[i, s:s+w] = spec_core.fdw(xs[i], xs[s:s+w], m)
    return D


def _fd1(xs, w=3): return _fdm(xs, 1, w)
def _fd2(xs, w=3): return _fdm(xs, 2, w)


class PcHarm:
    def __init__(self, S, T, x, mode, eps, phiref, Retarget=50.0, xi='exact', parity=True, dtype=np.complex128,
                 width=7, keep_raw=None, dealias=False, ring_lowpass=None, sponge=None, wake_closure=False):
        """parity=True: each B_k is restricted to its Fix(S) phi-parity subspace (f_k(-phi) = -(-1)^k f_k(phi)),
        halving the block (x1/4 memory, x1/8 LU flops).  Exact on Fix(S) vectors; newton() applies S_proj anyway.
        dtype=np.complex64 stores the dense factors in single precision (x1/2 memory); GMRES keeps the exact matvec."""
        t0 = time.time()
        self.S, self.mode, self.eps, self.phiref, self.Ret = S, mode, eps, phiref, Retarget
        self.keep_raw = keep_raw; self.raw = {}; self.dealias = dealias; self.ring_lowpass = ring_lowpass; self.sponge = sponge; self.wake_closure = wake_closure or getattr(type(self), "WAKE_DEFAULT", False)
        psi, om, D, Om, Re = S.unpack(x); nu = 2.0/Re
        Nx, Np, NT, nf = S.Nx, S.Np, S.NT, S.nf; n2 = Nx*Np
        self.nf, self.n2 = nf, n2
        mean = lambda f: f.mean(0)
        pt, px, ot, ox = (mean(v).ravel() for v in (S.Dth(psi), S.Dxt(psi), S.Dth(om), S.Dxt(om)))
        dense = (xi == 'exact')
        Ix, Ip = sp.identity(Nx, format='csr'), sp.identity(Np, format='csr')
        Dp = sp.csr_matrix(S.Dphi)
        XiE = sp.kron(sp.csr_matrix(S.Dx), Ip, format='csr')
        Ph = sp.kron(Ix, Dp, format='csr')
        dg = lambda a: sp.diags(np.broadcast_to(a, (Nx, Np)).ravel())
        cC, iTh = dg(S.c), dg(1/S.Th)
        Dth = iTh @ Ph
        DxtE = XiE + cC @ Ph
        if dense:
            L2 = DxtE @ DxtE + Dth @ Dth; Dxt = DxtE
        else:
            XiF = sp.kron(sp.csr_matrix(_fd1(S.xi, width)), Ip, format='csr')
            X2F = sp.kron(sp.csr_matrix(_fd2(S.xi, width)), Ip, format='csr')
            Dxt = XiF + cC @ Ph
            L2 = X2F + XiF @ cC @ Ph + cC @ Ph @ XiF + cC @ Ph @ cC @ Ph + Dth @ Dth
        E2 = np.exp(2*S.xi)
        iE = dg(1/E2[:, None]).tocsr(); E2d = dg(E2[:, None]).tocsr()
        G_ps, G_om = L2.tocsr(), E2d
        F_ps = (-iE @ (sp.diags(ox) @ Dth - sp.diags(ot) @ Dxt)).tocsr()
        F_om0 = nu*iE @ L2 - iE @ (sp.diags(pt) @ Dxt - sp.diags(px) @ Dth)
        # boundary rows (exact)
        idx = np.arange(n2).reshape(Nx, Np); w0, wN = idx[0], idx[-1]
        Pw = sp.csr_matrix((np.ones(Np), (np.arange(Np), w0)), shape=(Np, n2))          # psi at wall
        DxtW = DxtE[w0]; DxtN = DxtE[wN]
        PN = sp.csr_matrix((np.ones(Np), (np.arange(Np), wN)), shape=(Np, n2))
        GoutPs = DxtN + sp.csr_matrix(S.Lam) @ PN
        interior = np.setdiff1d(np.arange(n2), np.concatenate([w0, wN]))
        Z = lambda r: sp.csr_matrix((r, n2))
        self.blocks = {}; self.kind = 'dense' if dense else 'sparse'; self.parity = parity; self._Qc = {}; self.scal = {}
        nnz = 0
        if dense and parity:            # lean path: assemble the parity-reduced blocks directly as dense matrices
            self._lean(S, DxtE, Dth, pt, px, ot, ox, nu, Re, Om, dtype)
            nnz = sum(v[0].size for v in self.blocks.values())
        if getattr(S, 'CONJ', False) and not (dense and parity):
            raise NotImplementedError("phase conjugation is implemented only in the lean (dense, parity) path")
        for k in (range(0, S.K+1) if not (dense and parity) else []):
            q2, tsin, rs, cc = S.symbol(Re, 1j*k*Om*float(getattr(S, 'RING_S', 1.0)))
            Fk = (F_om0 - 1j*k*Om*sp.identity(n2)).tocsr()
            FoutOm = sp.diags(rs) @ (DxtN - sp.diags(q2) @ PN - sp.diags(tsin) @ sp.csr_matrix(S.DthL) @ PN
                                     - sp.csr_matrix(S.ring_m(cc)) @ PN)
            # row blocks in the SAME order as spec_core.resid: G rows (i-major), then F rows
            Gps = sp.vstack([Pw, G_ps[interior], GoutPs]).tocsr(); Gom = sp.vstack([Z(Np), G_om[interior], Z(Np)]).tocsr()
            Fps = sp.vstack([DxtW, F_ps[interior], Z(Np)]).tocsr(); Fom = sp.vstack([Z(Np), Fk[interior], FoutOm]).tocsr()
            perm = np.concatenate([w0, interior, wN])            # rows were stacked wall, interior, outer
            inv = np.empty(n2, int); inv[perm] = np.arange(n2)
            Gps, Gom, Fps, Fom = (M[inv] for M in (Gps, Gom, Fps, Fom))
            B = sp.bmat([[Gps, Gom], [Fps, Fom]]).tocsc().astype(complex)
            nnz += B.nnz
            if parity:
                Q = self._Q(k); B = (Q.T @ B @ Q).tocsc()
            if dense:
                # two-sided equilibration (rows then columns, max-norm) before the LU: needed for complex64
                Bd = B.toarray()
                rsc = 1.0/np.abs(Bd).max(1); Bd *= rsc[:, None]
                csc = 1.0/np.abs(Bd).max(0); Bd *= csc[None, :]
                self.scal[k] = (rsc, csc)
                self.blocks[k] = sla.lu_factor(Bd.astype(dtype), overwrite_a=True, check_finite=False)
                del Bd
            else:
                self.blocks[k] = spla.splu(B, permc_spec='COLAMD')
        # border: exact scalar columns (FD of resid; linear part exact), exact rows
        Ntot = 2*nf + 3; U = np.zeros((Ntot, 3))
        for c_, col in enumerate(range(2*nf, 2*nf+3)):
            h = 1e-6*max(1.0, abs(x[col])); e_ = np.zeros(Ntot); e_[col] = h
            U[:, c_] = (S.resid(x+e_, mode, eps, phiref, Retarget) - S.resid(x-e_, mode, eps, phiref, Retarget))/(2*h)
        self.U, self.C = U[:2*nf], U[2*nf:]
        V = np.zeros((3, 2*nf))
        wgt = np.sin(S.th0)*S.Th[0]*S.dphi
        cD = np.zeros((Nx, Np))
        cD += -nu*np.outer(S.Dx[0], wgt)
        cD[0] += -nu*(S.c[0]*wgt) @ S.Dphi + nu*wgt
        V[0, nf:] = np.tile((cD/NT).ravel(), NT)
        if mode != 'steady':
            e = np.exp(-2j*np.pi*np.arange(NT)/NT)/NT
            pr = np.conj(phiref.reshape(Nx, Np))
            if getattr(S, 'CONJ', False): pr = pr*np.exp(-1j*S.Phi)            # amplitude row pairs phiref with physical w1
            co = (pr[None]*e[:, None, None]).ravel()
            if mode == 'eps': V[1, nf:] = co.real
            V[2, nf:] = co.imag
        self.V = V
        self._sgs_prep(x)
        self.W = np.stack([self._binv(self.U[:, c]) for c in range(3)], 1)
        self.Sc = self.C - self.V @ self.W
        self.info = dict(nnzLU=nnz, t=time.time()-t0, n=Ntot)

    def _Q1(self, sg):
        """one field: orthonormal nodal basis of {f(-phi) = sg f(phi)}, columns ordered (xi node, j-pair)."""
        S = self.S; Nx, Np = S.Nx, S.Np; M = (Np-1)//2
        rows, cols, vals = [], [], []; c = 0
        for i in range(Nx):
            base = i*Np
            if sg == 1: rows.append(base); cols.append(c); vals.append(1.0); c += 1
            for j in range(1, M+1):
                rows += [base+j, base+Np-j]; cols += [c, c]; vals += [2**-0.5, sg*2**-0.5]; c += 1
        return sp.csr_matrix((vals, (rows, cols)), shape=(Nx*Np, c))

    def _dealias_node(self, S, a):
        """Np x Np real matrix of B -> trunc(pad(a) pad(B)) in phi (spec_core._pad/_trunc, phi part only)."""
        Np, Npp = S.Np, S.Npp
        ip = S.kp % Npp
        Fn = np.fft.fft(np.eye(Np), axis=0)                          # values -> coeffs (Np)
        E = np.zeros((Npp, Np), complex); E[ip, np.arange(Np)] = 1.0
        Pm = np.fft.ifft(E @ Fn, axis=0)*(Npp/Np)                     # values(Np) -> padded values(Npp)
        Fp = np.fft.fft(np.eye(Npp), axis=0)
        Tm = np.fft.ifft(E.T @ Fp, axis=0)*(Np/Npp)                   # padded values -> truncated values (Np)
        M = Tm @ (np.diag(Pm @ a) @ Pm)
        return np.real(M)

    def _lean(self, S, DxtE, Dth, pt, px, ot, ox, nu, Re, Om, dtype):
        """B_k restricted to parity sg_k = -(-1)^k, assembled from dense reduced real operators (size Nx*mn):
        Dxt, a (even) and c (odd) keep parity, d_phi flips it; peak memory ~ one complex block + O(Nx Np)^2 reals."""
        Nx, Np = S.Nx, S.Np
        E2 = np.exp(2*S.xi)
        red = {}
        conj = getattr(S, 'CONJ', False)
        PX = S.Phi_xi.ravel() if conj else np.zeros(Nx*Np)
        PT = S.Phi_th.ravel() if conj else np.zeros(Nx*Np)
        for sg in (1, -1):
            Qp, Qm = self._Q1(sg), self._Q1(-sg); mn = Qp.shape[1]//Nx
            node = np.repeat(np.arange(Nx), mn)
            Dx_p = (Qp.T @ DxtE @ Qp).toarray()
            Dt_pm = (Qm.T @ Dth @ Qp).toarray(); Dt_mp = (Qp.T @ Dth @ Qm).toarray()
            if getattr(self, 'dealias', False):
                # EXACT linearisation of spec_core.prod (3/2-rule dealiased product in phi) about a steady base:
                # per xi-node, B -> trunc(pad(a) * pad(B)) = Tm diag(Pm a) Pm B  (block-diagonal over nodes)
                _dl = self.dealias
                _sel = (lambda nm, i: True) if _dl is True else \
                       (lambda nm, i: (nm in _dl.get('coefs', {'ox', 'ot', 'pt', 'px'})) and
                        (_dl.get('rmin', 0.0) <= S.r[i] < _dl.get('rmax', 1e9)))
                Mop = lambda a, nm='': sp.block_diag([self._dealias_node(S, a.reshape(Nx, Np)[i]) if _sel(nm, i)
                                                      else sp.diags(a.reshape(Nx, Np)[i]) for i in range(Nx)], format='csr')
            else:
                Mop = lambda a, nm='': sp.diags(a)
            ev = lambda a, nm='': (Qp.T @ Mop(a, nm) @ Qp).tocsr()     # even coefficient, p -> p (node-local)
            od = lambda a, nm='': (Qp.T @ Mop(a, nm) @ Qm).tocsr()     # odd coefficient, -p -> p
            # conjugation terms (Phi even in phi => Phi_xi even (p->p), Phi_th odd (p->-p and -p->p))
            PXe = (Qp.T @ sp.diags(PX) @ Qp).tocsr()                     # conjugation terms: POINTWISE (as resid)
            PTpm = (Qm.T @ sp.diags(PT) @ Qp).tocsr(); PTmp = (Qp.T @ sp.diags(PT) @ Qm).tocsr()
            Pn = self._Q1(sg)[:Np, :mn].toarray()                        # per-node parity basis (Np x mn)
            red[sg] = dict(mn=mn, node=node, Dx=Dx_p, Dtpm=Dt_pm, Dtmp=Dt_mp, PXe=PXe, PTpm=PTpm, PTmp=PTmp,
                           odox=od(ox, 'ox'), evot=ev(ot, 'ot'), evpt=ev(pt, 'pt'), odpx=od(px, 'px'), Pn=Pn, E2=E2[node])
        PhL = S.PhiL if conj else np.zeros(Np)
        last = {sg: max([k for k in range(S.K+1) if -(-1)**(k % 2) == sg], default=-1) for sg in (1, -1)}
        def _one(k):
            sg = -(-1)**(k % 2); R = red[sg]; mn, node, Pn = R['mn'], R['node'], R['Pn']; m = len(node)
            w0 = np.nonzero(node == 0)[0]; wN = np.nonzero(node == Nx-1)[0]
            Dx = R['Dx'] - 1j*k*R['PXe'].toarray(); Dtpm = R['Dtpm'] - 1j*k*R['PTpm'].toarray()
            Dtmp = R['Dtmp'] - 1j*k*R['PTmp'].toarray()
            L2 = Dx @ Dx + Dtmp @ Dtpm
            iE = (1/R['E2'])[:, None]
            Fps = -iE*np.asarray(R['odox'] @ Dtpm - R['evot'] @ Dx)
            Fom = nu*iE*L2 - iE*np.asarray(R['evpt'] @ Dx - R['odpx'] @ Dtpm)
            B = np.zeros((2*m, 2*m), complex)
            B[:m, :m] = L2; B[:m, m:] = np.diag(R['E2'])
            B[m:, :m] = Fps; B[m:, m:] = Fom - 1j*k*Om*np.eye(m)
            if getattr(self, 'sponge', None) is not None and k >= 1:
                # DIAGNOSTIC absorbing buffer (CAUSAL_OUTFLOW.md round 2): -sigma*omega on k>=1 vorticity rows,
                # sigma = s0 * (1 + tanh((x - Rb)/w))/2  (analytic ramp), x = r cos(theta)
                Rb, s0, wr = self.sponge
                X = (S.r[:, None]*np.cos(S.theta)).ravel()
                sgm = s0*0.5*(1 + np.tanh((X - Rb)/wr))
                par_ = -(-1)**(k % 2); SGr = (self._Q1(par_).T @ sp.diags(sgm) @ self._Q1(par_)).toarray()
                B[m:, m:] -= SGr
            # wall rows: psi = 0 (G), Dxt psi = 0 (F)   (Phi = 0 at the wall)
            B[w0, :] = 0; B[w0, w0] = 1.0
            B[m+w0, :] = 0; B[m+w0, :m] = Dx[w0]
            # outer rows on PHYSICAL ring harmonics, mapped back: Ek = diag(e^{-ik PhiL})
            ph = np.exp(-1j*k*PhL); Lk = (np.conj(ph)[:, None]*S.Lam)*ph[None, :]
            # SAME ring symbol as resid (spec_core._ringsym): homotopy factor RING_S on lambda_e = ik Om. Without it the
            # preconditioner's outer-ring omega rows used the exact symbol while stage-0 resid used the steady one: measured
            # rho(I - J P^-1) = 426 at N=72, error 100% in the outer-ring omega rows, growing with k (k=8: 34).
            q2, tsin, rs, cc = S.symbol(Re, 1j*k*Om*float(getattr(S, 'RING_S', 1.0)))
            ring = -np.diag(q2) - tsin[:, None]*S.DthL - S.ring_m(cc)
            ringk = (np.conj(ph)[:, None]*(rs[:, None]*ring))*ph[None, :]
            B[wN, :] = 0; B[wN, :m] = Dx[wN]; B[np.ix_(wN, wN)] += Pn.T @ Lk @ Pn
            if self.wake_closure and k >= 1:
                # EXTERIOR WAKE CLOSURE (PHI_RESOLUTION.md, mechanism section): the psi ring row Dxi psi + Lam psi = 0 assumes the
                # exterior r > Rn is irrotational. The k-th harmonic's wake vorticity leaves through the ring and keeps inducing psi.
                # Exact exterior splitting psi = psi_h + G*omega_ext gives Dxi psi + Lam psi = C[omega_ring] with
                # C(th) = (1/2pi) int_ext K(th; r',th') omega dA',  K = sum_m (Rn/r')^|m| e^{im(th-th')} (full Poisson kernel; m=0 = circulation, Kelvin),
                # omega_ext advected (U=1, s = ik Om) along y = const from the outflow half of the ring.
                Ck = self._wake_C(k, Om)*float(getattr(S, 'WAKE_S', 1.0))    # homotopy strength, as in resid
                wf = getattr(self, 'wake_flux', None)
                if wf is not None:
                    # EXACT m=0 row (referee): ikOm int_ext omega = F_k = oint [U_n om' + u'_n Om_b] R dth  (diffusive part ~0.1 Re, dropped)
                    # replaces the modelled m=0 column of C.  wf = dict(Un=ring base normal velocity or None(->cos th), Omb=ring base vorticity or None)
                    Sx = self.S; Rr = Sx.Rn; wq = (1 - Sx.aL*np.cos(Sx.phi))*2*np.pi/Sx.Np; s_ = 1j*k*Om
                    Ck = Ck - np.ones((Sx.Np, 1)) @ ((wq/(2*np.pi))[None, :] @ Ck)                # strip the theta-mean (m=0) of the modelled C
                    Un = np.cos(Sx.thL) if wf.get('Un') is None else wf['Un']
                    Ck = Ck + np.ones((Sx.Np, 1)) @ (wq*Rr*Un)[None, :]/(2*np.pi*s_)
                    if wf.get('Omb') is not None:
                        Dk = np.ones((Sx.Np, 1)) @ ((wq*wf['Omb'])[None, :] @ Sx.DthL)/(2*np.pi*s_)
                        Dkp = (np.conj(ph)[:, None]*Dk)*ph[None, :]
                        B[np.ix_(wN, wN)] -= Pn.T @ Dkp @ Pn
                Ckp = (np.conj(ph)[:, None]*Ck)*ph[None, :]
                B[np.ix_(wN, m+wN)] -= Pn.T @ Ckp @ Pn
            B[m+wN, :] = 0
            B[m+wN, m:] = (Pn.T @ (rs[:, None]*Pn)) @ Dx[wN]
            B[np.ix_(m+wN, m+wN)] += Pn.T @ ringk @ Pn
            if getattr(self, 'ring_lowpass', None) is not None:
                # DIAGNOSTIC ring filter: omega ring row = P_L (old row) + (I - P_L) omega_ring  (high phi-modes of ring omega -> 0)
                mc = self.ring_lowpass
                F_ = np.fft.fft(np.eye(Np), axis=0); kp_ = np.round(np.fft.fftfreq(Np, 1.0/Np)).astype(int)
                PL = np.real(np.fft.ifft(np.where(np.abs(kp_)[:, None] <= mc, F_, 0), axis=0))
                PLr = Pn.T @ PL @ Pn; IL = np.eye(PLr.shape[0]) - PLr
                old_rows = B[m+wN, :].copy()
                B[m+wN, :] = PLr @ old_rows
                B[np.ix_(m+wN, m+wN)] += IL
            del Dx, Dtpm, Dtmp, L2, Fps, Fom
            raw_k = None
            if getattr(self, 'keep_raw', None) is not None and k in self.keep_raw:
                raw_k = (B.copy(), np.concatenate([np.zeros(m), np.isin(np.arange(m), np.concatenate([w0, wN]), invert=True).astype(float)]))
            rsc = 1.0/np.abs(B).max(1); B *= rsc[:, None]
            csc = 1.0/np.abs(B).max(0); B *= csc[None, :]
            return k, (rsc, csc), sla.lu_factor(B.astype(dtype, copy=False), overwrite_a=True, check_finite=False), raw_k
        # harmonic blocks are independent: build them in parallel processes (PC_WORKERS env var; fork shares red/base data)
        import os
        nw = int(os.environ.get('PC_WORKERS', '1'))
        if nw > 1 and S.K > 0:
            global _PC_ONE
            _PC_ONE = _one
            import multiprocessing as mp
            with mp.get_context('fork').Pool(min(nw, S.K + 1)) as pool:
                res = pool.map(_pc_call, range(S.K + 1), chunksize=1)
            _PC_ONE = None
        else:
            res = [_one(k) for k in range(S.K + 1)]
        for k, sc, lu, rw in res:
            self.scal[k] = sc; self.blocks[k] = lu
            if rw is not None: self.raw[k] = rw
        del res, red

    def _wake_C(self, k, Om, T=4000.0, t0=0.001, q=1.005):
        """exterior-wake kernel matrix C_k(Om) (see wake_closure). Filon quadrature of int_0^T K(t) e^{-st} dt on a geometric
        t-grid (K piecewise linear, e^{-st} integrated exactly) + analytic tail K ~ 1 + b/t: e^{-sT}/s + b E1(sT).
        The geometric kernel K (independent of k and Om) is built ONCE per grid and cached on S, so C_k(Om) is exact for
        every Om at the cost of one (Np x Np x nt) contraction (no Om-interpolation cache)."""
        from scipy.special import exp1
        S = self.S; Np = S.Np
        key = (T, t0, q)
        cache = getattr(S, '_wakeK', None)
        if cache is None or cache[0] != key:
            R = S.Rn; th = S.thL
            w = (1 - S.aL*np.cos(S.phi))*2*np.pi/Np
            n = int(np.ceil(np.log(T/t0)/np.log(q))) + 1
            t = np.concatenate([[0.0], t0*q**np.arange(n)]); t[-1] = T
            Kall = np.zeros((Np, Np, len(t))); bt = np.zeros((Np, Np)); sc = np.zeros(Np)
            for j in range(Np):
                c = np.cos(th[j])
                if c <= 1e-3: continue
                x0, y = R*c, R*np.sin(th[j]); x = x0 + t; rp = np.hypot(x, y); tp = np.arctan2(y, x); rho = R/rp
                al = th[:, None] - tp[None, :]
                e2 = (0.5*c*w[j])**2   # strip half-width regularisation (line source -> strip of width R c w_j)
                Kall[:, j, :] = (1 - rho**2)/(1 - 2*rho*np.cos(al) + rho**2 + e2)   # FULL Poisson kernel (m=0 incl.)
                bt[:, j] = T*(Kall[:, j, -1] - 1.0)
                sc[j] = R*c*w[j]/(2*np.pi)
            S._wakeK = cache = (key, t, Kall, bt, sc)
        _, t, Kall, bt, sc = cache
        Uc = getattr(self, 'wake_Uc', 1.0); s = 1j*k*Om/Uc
        e = np.exp(-s*t); h = np.diff(t); de = e[:-1] - e[1:]
        c2 = de/(h*s*s)
        a = de/s + e[1:]/s - c2; b = -e[1:]/s + c2
        wt = np.zeros(len(t), complex); wt[:-1] += a; wt[1:] += b
        KW = Kall @ wt.real + 1j*(Kall @ wt.imag)        # real matmuls: Kall @ complex upcast-copied Kall every call
        C = (KW + bt*exp1(s*t[-1]) + (np.exp(-s*t[-1])/s)*(sc > 0)[None, :])*sc[None, :]
        return C

    def _Q(self, k):
        """orthonormal nodal basis (sparse, 2 Nx Np x dim) of {f: f(-phi) = sg f(phi)}, sg = -(-1)^k, for (psi, om)."""
        sg = -(-1)**(k % 2)
        if sg in self._Qc: return self._Qc[sg]
        S = self.S; Nx, Np = S.Nx, S.Np; M = (Np-1)//2
        rows, cols, vals = [], [], []; c = 0
        for f in range(2):
            for i in range(Nx):
                base = f*Nx*Np + i*Np
                if sg == 1: rows.append(base); cols.append(c); vals.append(1.0); c += 1
                for j in range(1, M+1):
                    rows += [base+j, base+Np-j]; cols += [c, c]; vals += [2**-0.5, sg*2**-0.5]; c += 1
        Q = sp.csr_matrix((vals, (rows, cols)), shape=(2*Nx*Np, c)); self._Qc[sg] = Q
        return Q

    def _bsolve(self, k, b):
        if self.parity:
            Q = self._Q(k); b = Q.T @ b
        if self.kind == 'dense':
            rsc, csc = self.scal[k]
            z = csc*sla.lu_solve(self.blocks[k], (rsc*b).astype(self.blocks[k][0].dtype), check_finite=False)
        else:
            z = self.blocks[k].solve(b)
        z = z.astype(complex)
        return Q @ z if self.parity else z

    # ---------------- SYMMETRIC BLOCK GAUSS-SEIDEL over the harmonics (SGS_SWEEPS > 0; 0 = old block-diagonal P)
    # The diagonal blocks linearise advection about the TIME-MEAN flow only; the neglected part E is the advection
    # linearised about the fluctuation (psi - mean, om - mean), which couples harmonic k to k+-1, k+-2, ...  With O(1)
    # shedding that part is not small: on the exact Jacobian (N=20, K=4) block-diagonal P gave rho(I - J P^-1) = 1.97 and
    # 56-73 GMRES steps; SGS (one forward + one backward sweep over k, using the SAME factorised diagonal blocks and exact
    # E matvecs) gave 22 (tridiagonal-exact: 13). E is applied with S.prod, i.e. exactly the dealiased bilinear form resid
    # uses, restricted to interior F rows (wall/ring rows carry no advection).
    SGS_SWEEPS = 0   # measured in production (N=20,K=4): only ~15% fewer GMRES steps at ~4x cost per apply -> off
    def _sgs_prep(self, x):
        S = self.S; psi, om = S.unpack(x)[:2]
        fl = lambda f: f - f.mean(0, keepdims=True)
        Dx = S.Dxh if getattr(S, 'CONJ', False) else S.Dxt; Dt = S.Dthh if getattr(S, 'CONJ', False) else S.Dth
        self._Dx, self._Dt = Dx, Dt
        self._fl = (fl(Dt(psi)), fl(Dx(psi)), fl(Dt(om)), fl(Dx(om)))       # pt', px', ot', ox'
    def _Eapply(self, zG, zF):
        """harmonic (fft) rows of E z, z given as harmonic arrays (NT, Nx*Np) of psi and om."""
        S = self.S; NT, Nx, Np = S.NT, S.Nx, S.Np
        p = np.real(np.fft.ifft(zG, axis=0)).reshape(NT, Nx, Np); o = np.real(np.fft.ifft(zF, axis=0)).reshape(NT, Nx, Np)
        ptf, pxf, otf, oxf = self._fl
        dpt, dpx, dot, dox = self._Dt(p), self._Dx(p), self._Dt(o), self._Dx(o)
        dadv = S.prod(ptf, dox) + S.prod(dpt, oxf) - S.prod(pxf, dot) - S.prod(dpx, otf)
        EF = np.zeros((NT, Nx, Np)); EF[:, 1:-1, :] = -(dadv/S.E2)[:, 1:-1, :]
        return np.fft.fft(EF.reshape(NT, Nx*Np), axis=0)
    def _binv(self, rf):
        if self.SGS_SWEEPS <= 0 or not hasattr(self, '_fl'): return self._binv0(rf)
        S = self.S; nf = self.nf; NT, Nx, Np = S.NT, S.Nx, S.Np; m = Nx*Np
        rG = np.fft.fft(rf[:nf].reshape(NT, m), axis=0); rF = np.fft.fft(rf[nf:].reshape(NT, m), axis=0)
        zG = np.zeros_like(rG); zF = np.zeros_like(rF); kt = list(S.kt)
        ks = [k for k in kt if k >= 0]; ks.sort()
        for _ in range(self.SGS_SWEEPS):
            for order in (ks, ks[::-1]):
                for k in order:
                    q = kt.index(k); EF = self._Eapply(zG, zF)
                    z = self._bsolve(k, np.concatenate([rG[q], rF[q] - EF[q]]))
                    zG[q], zF[q] = z[:m], z[m:]
                    if k > 0:
                        qn = kt.index(-k); zG[qn], zF[qn] = np.conj(z[:m]), np.conj(z[m:])
                    else:
                        zG[q] = zG[q].real; zF[q] = zF[q].real
        return np.concatenate([np.real(np.fft.ifft(zG, axis=0)).ravel(), np.real(np.fft.ifft(zF, axis=0)).ravel()])

    def _binv0(self, rf):
        S = self.S; nf = self.nf; NT, Nx, Np = S.NT, S.Nx, S.Np
        rG = np.fft.fft(rf[:nf].reshape(NT, Nx*Np), axis=0); rF = np.fft.fft(rf[nf:].reshape(NT, Nx*Np), axis=0)
        zG = np.zeros_like(rG); zF = np.zeros_like(rF)
        for q, k in enumerate(S.kt):
            if k < 0: continue
            b = np.concatenate([rG[q], rF[q]])
            z = self._bsolve(k, b)
            zG[q], zF[q] = z[:Nx*Np], z[Nx*Np:]
            if k > 0:
                qn = list(S.kt).index(-k); zG[qn], zF[qn] = np.conj(z[:Nx*Np]), np.conj(z[Nx*Np:])
        return np.concatenate([np.real(np.fft.ifft(zG, axis=0)).ravel(), np.real(np.fft.ifft(zF, axis=0)).ravel()])

    def solve(self, r):
        nf = self.nf
        z0 = self._binv(r[:2*nf])
        s = np.linalg.solve(self.Sc, r[2*nf:] - self.V @ z0)
        return np.concatenate([z0 - self.W @ s, s])
