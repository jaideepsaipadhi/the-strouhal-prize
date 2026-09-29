"""spec_pc2.py -- HARMONIC-COUPLED preconditioner 'harm2' for spec_core.Spec.resid (32_POD_DERISK.md sec 2).

WHY: spec_pc.PcHarm ('harm') inverts the Jacobian linearised about the TIME-MEAN flow, harmonic by harmonic.  The dropped
part E (advection linearised about the fluctuation psi - <psi>, om - <om>) couples harmonic k to k +- j for every j the
orbit carries.  At Re = 65 the k = 1 shedding content is O(1) relative to the mean, so rho(I - J P^-1) > 1 (measured 1.97
at N20/K4 in spec_pc's SGS note) and GMRES stagnates (pod: 1807 its to rel 8e-6 at N72/K8).  Block Gauss-Seidel over k
(spec_pc.SGS_SWEEPS) only removes part of it.

WHAT: 'harm2' = the EXACT harmonic-coupled Jacobian on the core harmonics 0..Kc (default Kc = K, i.e. everything),
restricted to Fix(S) (per-harmonic phi-parity, as PcHarm), written as ONE REAL dense matrix and LU-factored:
  unknowns   y_0 (real, k = 0 block) , (Re z_k, Im z_k) k = 1..Kc     (negative harmonics = conjugates)
  diagonal   B_k = PcHarm's raw time-mean block (exact wall / ring / DtN / wake rows, same as 'harm')
  off-diag   interior F rows:  -(1/E2) [ pt_j Dxt om + ox_j Dth psi - px_j Dth om - ot_j Dxt psi ]_{k' = k - j}
             for every base harmonic j != 0 (|j| <= K), pointwise in phi (the pc's only approximations are the phi/tau
             dealiasing of these products and the modelled wake flux row, both as in 'harm').
Harmonics Kc < k <= K (if any) keep 'harm''s time-mean diagonal blocks (two-level: block Jacobi between core and rest).
The 3 scalar unknowns / extra rows are bordered exactly as in PcHarm (3x3 Schur complement), recomputed with this solve.

SIZE: n = sum_k dim_k ~ (2Kc+1) * Nx * Np (both fields, parity halves), real.  N72/Np73/K8: n = 90 593 -> 65.7 GB (float64)
      or 32.8 GB (PC2_DTYPE=float32), LU 2n^3/3 = 5.0e14 flop (minutes on 128 cores); each apply reads the factor once.
USAGE: import spec_pc2 (registers spec_newton.PCS['harm2']); then newton(S, x, 'fixRe', 'harm2', ...).
  env PC2_KC (core size, default K), PC2_DTYPE (float64|float32), PC_WORKERS (parallel build of the diagonal blocks).
"""
import os, time, numpy as np, scipy.sparse as sp, scipy.linalg as sla
import spec_pc


class PcCoupled(spec_pc.PcHarm):
    def __init__(self, S, T, x, mode, eps, phiref, Retarget=50.0, Kc=None, dtype=None, verbose=True, dealias=True):
        if getattr(S, 'CONJ', False): raise NotImplementedError("harm2: CONJ must be off")
        Kc = S.K if Kc is None else min(int(Kc), S.K)
        dtype = np.dtype(dtype or os.environ.get('PC2_DTYPE', 'float64'))
        self._core = None; self.Kc = Kc; t0 = time.time()
        self._dl = dealias
        super().__init__(S, T, x, mode, eps, phiref, Retarget, xi='exact', parity=True, keep_raw=set(range(Kc+1)),
                         dealias=dealias)
        t1 = time.time()
        self._build_core(S, x, dtype)
        t2 = time.time()
        # border again, now with the coupled solve
        self.W = np.stack([self._binv(self.U[:, c]) for c in range(3)], 1)
        self.Sc = self.C - self.V @ self.W
        self.info.update(t=time.time()-t0, t_harm=t1-t0, t_core=t2-t1, ncore=self.ncore,
                         nnzLU=float(self.ncore)**2, core_GB=self.ncore**2*dtype.itemsize/1e9)
        if verbose:
            print("  [harm2] Kc=%d ncore=%d (%.2f GB %s) build: harm %.1fs core %.1fs (LU %.1fs)" %
                  (Kc, self.ncore, self.info['core_GB'], dtype.name, t1-t0, t2-t1, self.t_lu), flush=True)

    # ---------------------------------------------------------------- assembly
    def _build_core(self, S, x, dtype):
        Nx, Np, NT, K, Kc = S.Nx, S.Np, S.NT, S.K, self.Kc
        psi, om = S.unpack(x)[:2]
        # nodal operators, identical to PcHarm.__init__
        Ip = sp.identity(Np, format='csr'); Dp = sp.csr_matrix(S.Dphi)
        XiE = sp.kron(sp.csr_matrix(S.Dx), Ip, format='csr'); Ph = sp.kron(sp.identity(Nx, format='csr'), Dp, format='csr')
        dg = lambda a: sp.diags(np.broadcast_to(a, (Nx, Np)).ravel())
        Dth = (dg(1/S.Th) @ Ph).tocsr(); Dxt = (XiE + dg(S.c) @ Ph).tocsr()
        # base coefficient harmonics c_j = (1/NT) fft(coef)_j  (unnormalised fft on z, as _binv0)
        H = lambda f: np.fft.fft(f.reshape(NT, Nx*Np), axis=0)/NT
        pt, px, ot, ox = H(S.Dth(psi)), H(S.Dxt(psi)), H(S.Dth(om)), H(S.Dxt(om))
        kl = list(S.kt)
        iE = np.repeat(np.exp(-2*S.xi), Np)
        inter = np.ones(Nx*Np); inter[:Np] = 0; inter[-Np:] = 0          # interior rows only (wall/ring rows harmonic-diagonal)
        rw = iE*inter
        Q1 = {sg: self._Q1(sg) for sg in (1, -1)}
        par = lambda k: -(-1)**(abs(k) % 2)
        m = {k: self.raw[k][0].shape[0]//2 for k in range(Kc+1)}          # per-field reduced size
        # phi 3/2-rule (EXACTLY spec_core.prod restricted to phi; tau is handled by the exact truncated convolution)
        Npp = S.Npp; ip = S.kp % Npp
        def pad(Y):          # values (Nx, Np, ...) -> padded values (Nx, Npp, ...)
            H_ = np.fft.fft(Y, axis=1); P_ = np.zeros((Y.shape[0], Npp) + Y.shape[2:], complex); P_[:, ip] = H_
            return np.fft.ifft(P_, axis=1)*(Npp/Np)
        def trunc(Y):
            return np.fft.ifft(np.fft.fft(Y, axis=1)[:, ip], axis=1)*(Np/Npp)
        dl = bool(self._dl)
        def mult(c, Yp, Y):  # (c * Y) per xi node, dealiased or pointwise
            if dl: return trunc(pad(c.reshape(Nx, Np))[:, :, None]*Yp).reshape(Nx*Np, -1)
            return c[:, None]*Y
        DxQ = {sg: (Dxt @ Q1[sg]).toarray() for sg in (1, -1)}; DtQ = {sg: (Dth @ Q1[sg]).toarray() for sg in (1, -1)}
        DxP = {sg: pad(DxQ[sg].reshape(Nx, Np, -1)) if dl else None for sg in (1, -1)}
        DtP = {sg: pad(DtQ[sg].reshape(Nx, Np, -1)) if dl else None for sg in (1, -1)}
        # ring data for the exact wake-flux row (resid WAKE branch, dealiased as in 28_DEALIAS_PATCH)
        wake = getattr(S, 'WAKE', False) and S.K > 0; WS = float(getattr(S, 'WAKE_S', 1.0)); Om = x[-2]; nu = 2.0/x[-1]
        Pn = {sg: Q1[sg][:Np, :].toarray()[:, :Q1[sg].shape[1]//Nx] for sg in (1, -1)}
        if wake:
            HL = lambda f: np.fft.fft(f, axis=0)/NT
            Abar = HL(psi[:, -1, :] @ S.DthL.T); Bbar = HL(om[:, -1, :])           # (NT, Np): d_th psi_L, om_L
            wq = S._wq
            PnP = {sg: pad(Pn[sg][None])[0] for sg in (1, -1)}; DPnP = {sg: pad((S.DthL @ Pn[sg])[None])[0] for sg in (1, -1)}
            fl = lambda c, Yp: wq @ trunc((pad(c[None])[0][:, None]*Yp)[None])[0]   # wq^T trunc(pad c pad Y)
            DxN = {sg: np.asarray((Dxt[(Nx-1)*Np:] @ Q1[sg]).todense()) for sg in (1, -1)}
        # real layout
        off = {}; o = 0
        for k in range(Kc+1):
            off[k] = o; o += (2 if k else 1)*2*m[k]
        n = o; self.ncore = n; self.coff = off; self.cm = m
        A = np.zeros((n, n), dtype=dtype, order='F')    # Fortran order: getrf factors in place (no 2nd copy)

        def put(k, kp, M):
            """add complex block M (rows harmonic k >= 0, cols harmonic kp in [-Kc, Kc]) to the real matrix."""
            r0 = off[k]; d = 2*m[k]; q = abs(kp); c0 = off[q]; e = 2*m[q]
            Mr, Mi = M.real, M.imag
            s = 1.0 if kp >= 0 else -1.0                 # z_{-q} = conj(z_q) = a - i b
            A[r0:r0+d, c0:c0+e] += Mr
            if q: A[r0:r0+d, c0+e:c0+2*e] += -s*Mi
            if k:
                A[r0+d:r0+2*d, c0:c0+e] += Mi
                if q: A[r0+d:r0+2*d, c0+e:c0+2*e] += s*Mr

        for k in range(Kc+1):
            B = self.raw[k][0].astype(complex); mk = m[k]; sg = par(k); P = Pn[sg]; wN = np.arange(mk - P.shape[1], mk)
            if wake and k >= 1:
                if self.wake_closure:                     # remove 'harm''s MODELLED closure (full Poisson kernel C_k, m=0 incl.)
                    B[np.ix_(wN, mk+wN)] += P.T @ (spec_pc.PcHarm._wake_C(self, k, Om)*WS) @ P
                B[np.ix_(wN, mk+wN)] -= WS*(P.T @ S.wake_Cm(k, Om) @ P)          # resid's exact m != 0 part
            put(k, k, B)
        self.raw = {}
        for k in range(Kc+1):
            sk = par(k); QkT = Q1[sk].T; mk = m[k]
            for kp in range(-Kc, Kc+1):
                j = k - kp
                if abs(j) > K: continue
                q = kl.index(j); sp_ = par(kp); mq = m[abs(kp)]
                M = np.zeros((2*mk, 2*mq), complex); nz = False
                if j != 0:   # interior F-row advection coupling (the j = 0 part is already in B_k)
                    Fps = rw[:, None]*(-mult(ox[q], DtP[sp_], DtQ[sp_]) + mult(ot[q], DxP[sp_], DxQ[sp_]))
                    Fom = rw[:, None]*(-mult(pt[q], DxP[sp_], DxQ[sp_]) + mult(px[q], DtP[sp_], DtQ[sp_]))
                    M[mk:, :mq] = QkT @ Fps; M[mk:, mq:] = QkT @ Fom; nz = True
                if wake and k >= 1:
                    # G ring rows: -WS * flux_k / (2 pi i k Om), flux = wq . [ trunc(pad(d_th psi_L) pad(om_L)) - nu om_xi,L ]_k
                    Pk = Pn[sk]; wNk = np.arange(mk - Pk.shape[1], mk); wNq = np.arange(mq - Pn[sp_].shape[1], mq)
                    rom = np.zeros(mq, complex); rps = np.zeros(mq, complex)
                    rom[wNq] = fl(Abar[q], PnP[sp_]); rps[wNq] = fl(Bbar[q], DPnP[sp_])
                    if j == 0: rom = rom - nu*(wq @ DxN[sp_])
                    cf = -WS/(2*np.pi*1j*k*Om)*(Pk.T @ np.ones(Np))
                    M[wNk, :mq] += cf[:, None]*rps[None, :]; M[wNk, mq:] += cf[:, None]*rom[None, :]; nz = True
                if nz: put(k, kp, M)
        if getattr(self, 'KEEP_A', False): self.A_raw = A.copy()
        # equilibrate (rows, then columns; max norm) in column chunks (no full-size temporaries), then factor in place
        ch = max(1, int(2e8//max(n, 1)))
        rmax = np.zeros(n)
        for c0 in range(0, n, ch): rmax = np.maximum(rmax, np.abs(A[:, c0:c0+ch]).max(1))
        rsc = 1.0/np.where(rmax > 0, rmax, 1.0); csc = np.empty(n)
        for c0 in range(0, n, ch):
            blk = A[:, c0:c0+ch]; blk *= rsc[:, None].astype(dtype)
            cm_ = np.abs(blk).max(0); csc[c0:c0+ch] = 1.0/np.where(cm_ > 0, cm_, 1.0); blk *= csc[None, c0:c0+ch].astype(dtype)
        self.csc_ = (rsc, csc)
        tl = time.time()
        self._core = sla.lu_factor(A, overwrite_a=True, check_finite=False)
        self.t_lu = time.time() - tl
        del A

    # ---------------------------------------------------------------- solve
    def _binv(self, rf):
        if self._core is None: return self._binv0(rf)
        S = self.S; nf = self.nf; NT, Nx, Np = S.NT, S.Nx, S.Np; mm = Nx*Np; kl = list(S.kt)
        rG = np.fft.fft(rf[:nf].reshape(NT, mm), axis=0); rF = np.fft.fft(rf[nf:].reshape(NT, mm), axis=0)
        zG = np.zeros_like(rG); zF = np.zeros_like(rF)
        b = np.zeros(self.ncore)
        for k in range(self.Kc+1):
            q = kl.index(k); v = self._Q(k).T @ np.concatenate([rG[q], rF[q]]); o = self.coff[k]; d = len(v)
            b[o:o+d] = v.real
            if k: b[o+d:o+2*d] = v.imag
        rsc, csc = self.csc_; lu = self._core
        y = csc*sla.lu_solve(lu, (rsc*b).astype(lu[0].dtype), check_finite=False)
        for k in range(self.Kc+1):
            o = self.coff[k]; d = 2*self.cm[k]
            v = y[o:o+d] + (1j*y[o+d:o+2*d] if k else 0)
            z = self._Q(k) @ v
            q = kl.index(k); zG[q], zF[q] = z[:mm], z[mm:]
            if k: qn = kl.index(-k); zG[qn], zF[qn] = np.conj(z[:mm]), np.conj(z[mm:])
        for k in range(self.Kc+1, S.K+1):               # two-level: time-mean blocks outside the core
            q = kl.index(k); z = self._bsolve(k, np.concatenate([rG[q], rF[q]]))
            zG[q], zF[q] = z[:mm], z[mm:]; qn = kl.index(-k); zG[qn], zF[qn] = np.conj(z[:mm]), np.conj(z[mm:])
        return np.concatenate([np.real(np.fft.ifft(zG, axis=0)).ravel(), np.real(np.fft.ifft(zF, axis=0)).ravel()])


def PcHarm2(S, T, x, mode, eps, phiref):
    kc = os.environ.get('PC2_KC'); return PcCoupled(S, T, x, mode, eps, phiref, 50.0, Kc=int(kc) if kc else None)


def size(N, Np, K, Kc=None, itemsize=8):
    """core dimension / memory / LU flops for Spec(N, Np, K) without building anything."""
    Nx = N+1; M = (Np-1)//2; Kc = K if Kc is None else Kc
    m = lambda k: Nx*((M+1) if -(-1)**(k % 2) == 1 else M)
    n = 2*m(0) + sum(4*m(k) for k in range(1, Kc+1))
    return dict(n=n, GB=n*n*itemsize/1e9, lu_flop=2*n**3/3, solve_flop=2*n*n)


import spec_newton as _SN
_SN.PCS['harm2'] = PcHarm2
