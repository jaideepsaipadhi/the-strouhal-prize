"""spec_core_se.py -- S1 of 33_RESOLUTION_REDESIGN.md: drop-in replacement for spec_core.Spec with
  (i)   RADIAL MULTI-ELEMENT Chebyshev: E elements with breakpoints rb (in r), per-element degree N_e, basis
        polynomial in r ('r', default, 33 option a1) or in xi = ln r ('xi'). Nodes are element-local CGL nodes,
        interface nodes DUPLICATED. C^1 by INTERFACE ROWS (per field, per time node, per phi node):
            row at left copy : f_e(end) - f_{e+1}(start)            = 0     (C^0)
            row at right copy: d_xi f_e(end) - d_xi f_{e+1}(start)  = 0     (C^1, element-local derivatives)
        psi's pair replaces the G rows, om's pair the F rows.  S.Dx is BLOCK-DIAGONAL (element-local), so the
        Jacobian stays sparse in xi (no dense N_tot x N_tot coupling).  E = 1, basis 'xi' == spec_core exactly.
  (ii)  ANGULAR MAP  theta = phi - a(xi) sin phi :  amap='sine' (spec_core's a = 1 - delta(xi), DCHEB),
        amap='const' (a = a0 constant, 33: mild map a0 <= 0.5; ring symbol then uses the same a), a0 = 0 is uniform theta.
  (iii) the DEALIASED wake ring flux (28_DEALIAS_PATCH.md / spec_core_dealias.patch) -- built in.
Equations, ring/outer rows, wake closure, drag row, phase/amplitude rows: spec_core.Spec.resid VERBATIM apart from
(iii) and the interface rows.  Public interface unchanged: pack/unpack/nf/NT/Nx/Np/r/theta/kt/resid(x, mode, eps, phiref,
Retarget)/set_wake/wake_Cm/prod; spec_newton.S_apply/S_proj work unchanged (every map is odd in phi).
Phase conjugation (CONJ) is NOT supported (production runs use set_conj(on=False)).
Also here: prolong(S1, x1, S2) between ANY pair of spec_core.Spec / SpecSE grids (maps may differ), and PcHarmSE,
the exact time-mean per-harmonic sparse-LU preconditioner with 3x3 bordering (registered as spec_newton.PCS['harmse']).
"""
import os, sys, time, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla
_here = os.path.dirname(os.path.abspath(__file__))
for _p in (os.getcwd(), os.path.join(_here, '..', '..'), '/root/cyl/prod'):
    if os.path.isfile(os.path.join(_p, 'spec_core.py')) and _p not in sys.path: sys.path.append(_p)
import spec_core, omann
from spec_core import cheb, delta, ddelta, cheb_coeffs, cheb_eval, fourier_resample


def default_breaks(E, Rn=100.0):
    """33 (a1) layout scaled to E: wall elements [1, 1.5, 2.5, 4] then equal r-elements to Rn (E = 15: 8-unit)."""
    wall = [1.0, 1.5, 2.5, 4.0]
    if E <= 3: return list(np.geomspace(1.0, Rn, E + 1))
    return wall + list(np.linspace(4.0, Rn, E - 3 + 1)[1:])


class SpecSE(spec_core.Spec):
    def __init__(self, Ne, Np, K, rb=None, basis='r', amap='const', a0=0.5, Rn=100.0):
        """Ne: int (same degree in every element) or list of per-element degrees; rb: breakpoints in r (len E+1,
        rb[0] = 1, rb[-1] = Rn); default E = len(Ne) elements via default_breaks."""
        if rb is None:
            E = len(Ne) if np.iterable(Ne) else 1
            rb = default_breaks(E, Rn)
        rb = np.asarray(rb, float); E = len(rb) - 1
        Ne = list(Ne) if np.iterable(Ne) else [int(Ne)]*E
        assert len(Ne) == E and abs(rb[0] - 1) < 1e-15 and abs(rb[-1] - Rn) < 1e-12*Rn and np.all(np.diff(rb) > 0)
        self.E, self.Ne, self.rb, self.basis, self.amap, self.a0 = E, Ne, rb, basis, amap, float(a0)
        self.Np, self.K, self.Rn = Np, K, Rn
        self.NT = 2*K + 1; self.L = np.log(Rn)
        xi, blocks, self.elems = [], [], []
        i0 = 0
        for e in range(E):
            N = Ne[e]; Dc, x = cheb(N)                          # x = cos(pi i/N): i = 0 at the element's inner end
            if basis == 'r':
                lo, hi = rb[e], rb[e+1]; u = lo + (hi - lo)*(1 - x)/2
                D = np.diag(u) @ (-(2/(hi - lo))*Dc)            # d_xi = r d_r
                xe = np.log(u)
            elif basis == 'xi':
                lo, hi = np.log(rb[e]), np.log(rb[e+1]); xe = lo + (hi - lo)*(1 - x)/2
                D = -(2/(hi - lo))*Dc
            else: raise ValueError(basis)
            xe[0] = np.log(rb[e]) if basis == 'r' else xe[0]; xe[-1] = np.log(rb[e+1]) if basis == 'r' else xe[-1]
            xi.append(xe); blocks.append(D); self.elems.append((i0, i0 + N + 1, lo, hi)); i0 += N + 1
        self.xi = np.concatenate(xi); self.Nx = len(self.xi); self.N = self.Nx - 1
        from scipy.linalg import block_diag
        self.Dx = block_diag(*blocks); self.Dxs = sp.csr_matrix(self.Dx)
        self.iface = [(self.elems[e][1] - 1, self.elems[e+1][0]) for e in range(E - 1)]
        self.r = np.exp(self.xi)
        self.phi = 2*np.pi*np.arange(Np)/Np; self.dphi = 2*np.pi/Np
        self.a = self.amap_f(self.xi); self.a1 = self.damap_f(self.xi)
        A = self.a[:, None]; A1 = self.a1[:, None]
        cp, snp = np.cos(self.phi)[None, :], np.sin(self.phi)[None, :]
        self.Th = 1 - A*cp; self.c = A1*snp/self.Th; self.theta = self.phi[None, :] - A*snp
        self.kp = np.round(np.fft.fftfreq(Np, 1.0/Np)).astype(int)
        self.kt = np.round(np.fft.fftfreq(self.NT, 1.0/self.NT)).astype(int)
        self.E2 = np.exp(2*self.xi)[None, :, None]
        self.NTp = 3*K + 1 + (3*K) % 2 if K > 0 else 1
        if self.NTp % 2 == 0: self.NTp += 1
        M = (Np-1)//2; self.Npp = 3*M + 1
        if self.Npp % 2 == 0: self.Npp += 1
        self.aL = self.a[-1]
        self.thL = self.phi - self.aL*np.sin(self.phi)
        self.th0 = self.phi - self.a[0]*np.sin(self.phi)
        self._ann = omann.Ann(4, Np, Rn, 2.0/50.0, 0.0, a=float(self.aL))
        assert np.allclose(self._ann.th, self.thL)
        self.Lam = self._ann.Lam.copy()
        self.DthL = self._ann.Dth.copy(); self.D2thL = self.DthL @ self.DthL
        self.RESUM = True; self._ssrc_cache = {}; self.cheb_s = None
        F = np.fft.fft(np.eye(Np), axis=0)
        self.Dphi = np.real(np.fft.ifft(1j*self.kp[:, None]*F, axis=0))
        spec_core.Spec.set_conj(self, on=False)

    # ---------------- angular map
    def amap_f(self, xi):
        xi = np.asarray(xi, float)
        if self.amap == 'sine':
            assert abs(self.L - spec_core.LDEF) < 1e-14, "DCHEB is defined for Rn = 100 only"
            return 1 - delta(xi)
        if self.amap == 'const': return self.a0 + 0*xi
        raise ValueError(self.amap)
    def damap_f(self, xi):
        return -ddelta(xi) if self.amap == 'sine' else 0*np.asarray(xi, float)
    def set_conj(self, on=True, **pars):
        if on: raise NotImplementedError("SpecSE: phase conjugation not supported (use set_conj(on=False))")
        spec_core.Spec.set_conj(self, on=False)

    def dxi(self, f): return np.einsum('ij,ljk->lik', self.Dx, f)      # block-diagonal: element-local derivative

    # ---------------- residual: spec_core.resid + dealiased flux + interface rows
    def resid(self, x, mode='eps', eps=0.0, phiref=None, Retarget=50.0, parts=False):
        psi, om, D, Om, Re = self.unpack(x)
        nu = 2.0/Re
        psx = self.Dxh(psi); pst = self.Dthh(psi); omx = self.Dxh(om); omt = self.Dthh(om)
        G = self.Dxh(psx) + self.Dthh(pst) + self.E2*om
        adv = self.prod(pst, omx) - self.prod(psx, omt)
        F = nu*(self.Dxh(omx) + self.Dthh(omt))/self.E2 - adv/self.E2 - Om*self.dtau(om)
        if parts:
            return G.copy(), F.copy()
        if self.iface:
            iL = np.array([p[0] for p in self.iface]); iR = np.array([p[1] for p in self.iface])
            dps = self.dxi(psi); dom = self.dxi(om)
            G[:, iL, :] = psi[:, iL, :] - psi[:, iR, :]; G[:, iR, :] = dps[:, iL, :] - dps[:, iR, :]
            F[:, iL, :] = om[:, iL, :] - om[:, iR, :];   F[:, iR, :] = dom[:, iL, :] - dom[:, iR, :]
        G[:, 0, :] = psi[:, 0, :]
        F[:, 0, :] = psx[:, 0, :]
        ss = self.ssrc(Re)
        fs = self.Rn*(np.sin(self.thL) + self.Lam @ np.sin(self.thL)) + self.Rn*ss*D
        pLh = self._ringphase(np.fft.fft(psi[:, -1, :], axis=0), -1); pxLh = self._ringphase(np.fft.fft(psx[:, -1, :], axis=0), -1)
        GL = pxLh + pLh @ self.Lam.T; GL[0] -= self.NT*fs
        if getattr(self, 'WAKE', False):
            psL = np.real(np.fft.ifft(pLh, axis=0)); omL = np.real(np.fft.ifft(self._ringphase(np.fft.fft(om[:, -1, :], axis=0), -1), axis=0))
            omxL = np.real(np.fft.ifft(self._ringphase(np.fft.fft(omx[:, -1, :], axis=0), -1), axis=0))
            cv = self.prod((psL @ self.DthL.T)[:, None, :], omL[:, None, :])[:, 0, :]   # DEALIASED (28)
            flux = np.fft.fft(cv - nu*omxL, axis=0) @ self._wq
            whL = self._ringphase(np.fft.fft(om[:, -1, :], axis=0), -1)
            for q, k in enumerate(self.kt):
                if k == 0: continue
                Cm = self.wake_Cm(k, Om)
                GL[q] -= float(getattr(self, 'WAKE_S', 1.0))*(Cm @ whL[q] + flux[q]/(2*np.pi*1j*k*Om))
        G[:, -1, :] = np.real(np.fft.ifft(self._ringphase(GL, +1), axis=0))
        wh = self._ringphase(np.fft.fft(om[:, -1, :], axis=0), -1); wxh = self._ringphase(np.fft.fft(omx[:, -1, :], axis=0), -1)
        out = np.zeros_like(wh)
        for q, k in enumerate(self.kt):
            q2, tsin, rs, Rm = self._ringsym(Re, k, Om)
            out[q] = rs*(wxh[q] - q2*wh[q] - tsin*(self.DthL @ wh[q]) - Rm @ wh[q])
        F[:, -1, :] = np.real(np.fft.ifft(self._ringphase(out, +1), axis=0))
        wgt = np.sin(self.th0)*self.Th[0]*self.dphi
        rd = D - nu*np.mean(np.sum((omx[:, 0, :] - om[:, 0, :])*wgt[None, :], axis=1))
        if mode == 'steady':
            ex = [rd, Om - 0.0, Re - Retarget]
        else:
            w1 = np.fft.fft(om, axis=0)[1]/self.NT
            amp = np.vdot(phiref, w1.ravel()) - eps
            ex = [rd, amp.real, amp.imag] if mode == 'eps' else [rd, Re - Retarget, amp.imag]
        return np.concatenate([G.ravel(), F.ravel(), ex])

    def precond(self, *a, **k):
        raise NotImplementedError("SpecSE: use PcHarmSE ('harmse')")


# ---------------------------------------------------------------- grid description of either class
def _grid(S):
    if isinstance(S, SpecSE):
        return S.elems, S.basis, S.amap_f
    return [(0, S.Nx, 0.0, S.L)], 'xi', (lambda xi: 1 - delta(xi))


def radial_eval(S, f, xi_t):
    """f: (..., Nx, Np) nodal on S; values at xi_t (per target the element containing it)."""
    elems, basis, _ = _grid(S)
    f = np.moveaxis(f, -2, 0); out = np.zeros((len(xi_t),) + f.shape[1:])
    u_t = np.exp(xi_t) if basis == 'r' else np.asarray(xi_t)
    ed = [(i0, i1, lo, hi) for (i0, i1, lo, hi) in elems]
    for n, u in enumerate(u_t):
        for (i0, i1, lo, hi) in ed:
            if u <= hi*(1 + 1e-13) or (i0, i1, lo, hi) == ed[-1]: break
        s = np.clip(1 - 2*(u - lo)/(hi - lo), -1, 1)
        c = cheb_coeffs(f[i0:i1], 0)
        out[n] = cheb_eval(c, np.array([s]), 0)[0]
    return np.moveaxis(out, 0, -2)


def prolong(S1, x1, S2):
    """spectral transfer S1 -> S2 (any of spec_core.Spec / SpecSE; elements, bases and maps may differ): radial
    element-wise Chebyshev evaluation, then the angular field re-evaluated at the SAME physical theta
    (phi1 = phi*(theta2) solving phi - a1 sin phi = theta), then exact Fourier resampling in t."""
    p, o, D, Om, Re = S1.unpack(x1)
    _, _, a1f = _grid(S1); _, _, a2f = _grid(S2)
    a1 = a1f(S2.xi); a2 = a2f(S2.xi)
    out = []
    for f in (p, o):
        g = radial_eval(S1, f, S2.xi)                               # (NT1, Nx2, Np1)
        if np.allclose(a1, a2, atol=1e-15, rtol=0):
            g = fourier_resample(g, S2.Np, 2)
        else:
            H = np.fft.fft(g, axis=2)/S1.Np
            th = S2.phi[None, :] - a2[:, None]*np.sin(S2.phi)[None, :]
            ph = th.copy()
            for _ in range(60): ph = ph - (ph - a1[:, None]*np.sin(ph) - th)/(1 - a1[:, None]*np.cos(ph))
            M1 = (S1.Np - 1)//2; kk = S1.kp
            if S1.Np % 2 == 0: raise ValueError("odd Np only")
            Ek = np.exp(1j*kk[None, None, :]*ph[:, :, None])          # (Nx2, Np2, Np1)
            g = np.real(np.einsum('tim,ijm->tij', H, Ek))
        out.append(fourier_resample(g, S2.NT, 0))
    return S2.pack(out[0], out[1], D, Om, Re)


# ---------------------------------------------------------------- preconditioner: exact time-mean harmonic blocks
class PcHarmSE:
    """B_k = Jacobian of SpecSE.resid at the TIME-MEAN coefficients (psi_bar, om_bar), harmonic k, assembled sparse
    (xi: element-local blocks; phi: dense per radial node incl. the 3/2-dealiased multiplication operators), with
    wall, interface, ring, ring-flux and wake rows EXACT; complex sparse LU (splu) per k = 0..K; -k by conjugation.
    Border (drag/amp/Re rows x D/Om/Re columns) by a 3x3 Schur complement. EXACT Jacobian at time-independent states.
    Harmonic coupling of the fluctuations is left to GMRES (as spec_pc 'harm')."""
    def __init__(self, S, T, x, mode, eps, phiref, Retarget=50.0, parity=True, permc=None):
        t0 = time.time(); self.S = S; self.mode, self.phiref = mode, phiref; self.parity = parity
        permc = permc or os.environ.get('SE_PERMC', 'COLAMD')
        psi, om, D, Om, Re = S.unpack(x); nu = 2.0/Re; self.nu = nu
        Nx, Np, NT, nf = S.Nx, S.Np, S.NT, S.nf; n1 = Nx*Np
        pb = psi.mean(0)[None]; ob = om.mean(0)[None]
        pst, psx, omx, omt = [a[0] for a in (S.Dthh(pb), S.Dxh(pb), S.Dxh(ob), S.Dthh(ob))]
        I1 = sp.identity(n1, format='csr')
        Dxi = sp.kron(S.Dxs, sp.identity(Np), format='csr')
        Dph = sp.kron(sp.identity(Nx), sp.csr_matrix(S.Dphi), format='csr')
        Dxt = Dxi + sp.diags(S.c.ravel()) @ Dph; Dth = sp.diags((1/S.Th).ravel()) @ Dph
        L2 = Dxt @ Dxt + Dth @ Dth
        E2 = sp.diags(np.repeat(np.exp(2*S.xi), Np)); iE2 = sp.diags(np.repeat(np.exp(-2*S.xi), Np))
        # 3/2-dealiased multiplication operator in phi (time-constant factor: time padding is exact)
        P = np.zeros((S.Npp, Np)); Tm = np.zeros((Np, S.Npp))
        Fi = np.fft.fft(np.eye(Np), axis=0); Pc = np.zeros((S.Npp, Np), complex); Pc[S.kp % S.Npp] = Fi
        P = np.real(np.fft.ifft(Pc, axis=0))*S.Npp/Np
        Fo = np.fft.fft(np.eye(S.Npp), axis=0); Tm = np.real(np.fft.ifft(Fo[S.kp % S.Npp], axis=0))*Np/S.Npp
        self.P, self.Tm = P, Tm
        def Mop(a):   # a (Nx, Np) -> block-diag of Tm diag(P a_i) P
            return sp.block_diag([Tm @ ((P @ a[i])[:, None]*P) for i in range(a.shape[0])], format='csr')
        dadv_w = Mop(pst) @ Dxt - Mop(psx) @ Dth          # d adv / d om
        dadv_p = Mop(omx) @ Dth - Mop(omt) @ Dxt          # d adv / d psi  (adv = pst*omx - psx*omt)
        Fp = -iE2 @ dadv_p; Fw0 = nu*iE2 @ L2 - iE2 @ dadv_w
        # row surgery (selection matrices on node rings)
        def sel(i): return sp.csr_matrix((np.ones(Np), (np.arange(Np), i*Np + np.arange(Np))), shape=(Np, n1))
        Z = sp.csr_matrix((Np, n1))
        keep = np.ones(n1); rep_rows = []   # (ring index, Gpsi, Gom, Fpsi, Fom) blocks
        S0 = sel(0); SL = sel(Nx - 1)
        for (iL, iR) in S.iface:
            SLi, SRi = sel(iL), sel(iR); keep[iL*Np:(iL+1)*Np] = 0; keep[iR*Np:(iR+1)*Np] = 0
            rep_rows.append((iL, SLi - SRi, Z, Z, SLi - SRi))
            dd = (SLi - SRi) @ Dxi
            rep_rows.append((iR, dd, Z, Z, dd))
        keep[:Np] = 0; keep[-Np:] = 0
        self._parts = (Dxt, Dth, L2, E2, iE2, Fp, Fw0, S0, SL, keep, rep_rows, sel)
        self.blocks = {}; wq = getattr(S, '_wq', None); WS = float(getattr(S, 'WAKE_S', 1.0))
        omL = ob[0, -1]; dpsL = S.DthL @ pb[0, -1]
        for k in range(S.K + 1):
            Fw = Fw0 - 1j*k*Om*I1
            rows_ring = []
            # wall
            GpW, GwW, FpW, FwW = S0, Z, S0 @ Dxt, Z
            # ring psi row
            GpR = SL @ Dxt + sp.csr_matrix(S.Lam) @ SL; GwR = sp.csr_matrix((Np, n1), dtype=complex)
            if getattr(S, 'WAKE', False) and k != 0:
                Cm = S.wake_Cm(k, Om)
                Mo = Tm @ ((P @ omL)[:, None]*P); Md = Tm @ ((P @ dpsL)[:, None]*P)
                fp = wq @ (Mo @ S.DthL)                        # d flux / d psi_L
                fw = wq @ Md                                   # d flux / d om_L (convective)
                one = np.ones((Np, 1)); c0 = WS/(2*np.pi*1j*k*Om)
                GpR = GpR - c0*sp.csr_matrix(one @ fp[None, :]) @ SL
                GwR = GwR - WS*sp.csr_matrix(Cm) @ SL - c0*(sp.csr_matrix(one @ fw[None, :]) @ SL
                                                              - nu*sp.csr_matrix(one @ wq[None, :]) @ SL @ Dxt)
            q2, tsin, rs, Rm = S._ringsym(Re, k, Om)
            FpR = Z; FwR = sp.diags(rs) @ (SL @ Dxt - sp.diags(q2) @ SL - sp.diags(tsin) @ sp.csr_matrix(S.DthL) @ SL
                                           - sp.csr_matrix(Rm) @ SL)
            Kd = sp.diags(keep)
            def assemble(rows, bulk, col):   # rows: list of (i, block)
                out = Kd @ bulk
                for i, B in rows:
                    Si = sel(i); out = out + Si.T @ B
                return out
            GP = assemble([(0, GpW), (Nx-1, GpR)] + [(i, a) for (i, a, b, c, d) in rep_rows], L2, 0)
            GW = assemble([(0, GwW), (Nx-1, GwR)] + [(i, b) for (i, a, b, c, d) in rep_rows], E2, 1)
            FP = assemble([(0, FpW), (Nx-1, FpR)] + [(i, c) for (i, a, b, c, d) in rep_rows], Fp, 0)
            FW = assemble([(0, FwW), (Nx-1, FwR)] + [(i, d) for (i, a, b, c, d) in rep_rows], Fw, 1)
            B = sp.bmat([[GP, GW], [FP, FW]], format='csc').astype(complex)
            self.blocks[k] = B
        # Fix(S) parity (resid is S-equivariant to 1e-15, test t3): B_k preserves {f_k(-phi) = -(-1)^k f_k(phi)};
        # factor Q^T B_k Q (half size: ~1/4 memory, ~1/8 flops). Exact on Fix(S) vectors; newton() applies S_proj.
        self.Q = {k: self._Qk(k) for k in self.blocks} if parity else {k: None for k in self.blocks}
        self.lus = {k: spla.splu(B if self.Q[k] is None else (self.Q[k].T @ B @ self.Q[k]).tocsc(), permc_spec=permc)
                    for k, B in self.blocks.items()}
        # bordering: scalar columns U (central differences of resid) and the linear border functional C
        n = len(x); self.nf = nf; U = np.zeros((n, 3))
        for c in range(3):
            h = 1e-6*max(1.0, abs(x[2*nf+c])); e = np.zeros(n); e[2*nf+c] = h
            U[:, c] = (S.resid(x+e, mode, eps, phiref, Retarget) - S.resid(x-e, mode, eps, phiref, Retarget))/(2*h)
        self.Y = np.stack([self._ainv(U[:2*nf, c]) for c in range(3)], 1)
        self.Sm = U[2*nf:, :] - np.stack([self._C(self.Y[:, c]) for c in range(3)], 1)
        self.info = dict(nnzLU=sum(l.L.nnz + l.U.nnz for l in self.lus.values()), t=time.time() - t0)

    def _Qk(self, k):
        S = self.S; Nx, Np = S.Nx, S.Np; M = (Np-1)//2; sg = -(-1)**(k % 2)
        rows, cols, vals = [], [], []; c = 0
        for f in range(2):
            for i in range(Nx):
                base = f*Nx*Np + i*Np
                if sg == 1: rows.append(base); cols.append(c); vals.append(1.0); c += 1
                for j in range(1, M+1):
                    rows += [base+j, base+Np-j]; cols += [c, c]; vals += [2**-0.5, sg*2**-0.5]; c += 1
        return sp.csr_matrix((vals, (rows, cols)), shape=(2*Nx*Np, c))

    def _bsolve(self, k, b):
        Q = self.Q[k]
        return self.lus[k].solve(b) if Q is None else Q @ self.lus[k].solve(Q.T @ b)

    def _C(self, vf):
        S = self.S; nf = self.nf; w = vf[nf:2*nf].reshape(S.NT, S.Nx, S.Np)
        wx = S.Dxh(w); wgt = np.sin(S.th0)*S.Th[0]*S.dphi
        dr = -self.nu*np.mean(np.sum((wx[:, 0, :] - w[:, 0, :])*wgt[None, :], axis=1))
        if self.mode == 'steady': return np.array([dr, 0.0, 0.0])
        amp = np.vdot(self.phiref, (np.fft.fft(w, axis=0)[1]/S.NT).ravel())
        return np.array([dr, amp.real, amp.imag]) if self.mode == 'eps' else np.array([dr, 0.0, amp.imag])

    def matvec_k(self, k, z):   # for tests
        return self.blocks[k] @ z

    def _ainv(self, rf):
        S = self.S; nf = self.nf; sh = (S.NT, S.Nx*S.Np)
        rG = np.fft.fft(rf[:nf].reshape(sh), axis=0); rF = np.fft.fft(rf[nf:2*nf].reshape(sh), axis=0)
        zG = np.zeros_like(rG); zF = np.zeros_like(rF); n1 = S.Nx*S.Np
        for q, k in enumerate(S.kt):
            if k < 0: continue
            z = self._bsolve(k, np.concatenate([rG[q], rF[q]]))
            zG[q], zF[q] = z[:n1], z[n1:]
            if k > 0: qm = list(S.kt).index(-k); zG[qm], zF[qm] = np.conj(z[:n1]), np.conj(z[n1:])
        return np.concatenate([np.real(np.fft.ifft(zG, axis=0)).ravel(), np.real(np.fft.ifft(zF, axis=0)).ravel()])

    def solve(self, r):
        nf = self.nf; y1 = self._ainv(r[:2*nf])
        z = np.linalg.solve(self.Sm, r[2*nf:] - self._C(y1))
        return np.concatenate([y1 - self.Y @ z, z])


def _register():
    try:
        import spec_newton as SN
        SN.PCS['harmse'] = lambda S, T, x, mode, eps, phiref: PcHarmSE(S, T, x, mode, eps, phiref)
    except Exception as e:   # pragma: no cover
        print("spec_core_se: could not register harmse:", e)
_register()
