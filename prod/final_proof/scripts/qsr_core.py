#!/usr/bin/env python3
"""139 (qsr): q* on the REAL transport core (time-mean of the Re=65 orbit pol_k16), coupled in m, per harmonic k.

Model (per k, all m in [-Mq, Mq] coupled by the mean flow):
  rich space V = C^2 piecewise polys of degree p_e + Lt on the layout's elements (hierarchical: gal_basis bubbles);
  core J = the layout's own space (vertex dofs + bubbles n <= p_e-6), tail T_B = bubbles p_e-5 .. p_e+Lt-6;
  trace dofs psi(100), psi'(100) removed (homogeneous; as sigct_proxy / 118).
  Rows/cols in gal_core's pairing  <F, A y>,  A = -P Delta (pressure pi from 72 P0; gal_core.test_fields):
     L(k) = ik Om Mk + nu Vis  (Stokes, m-diagonal)  +  Tr  (linearisation about c_0 + base, gal_jac.block formula, all
     mean modes |d| <= 48 of pol_k16, i.e. exactly gal_jac.time_mean_blocks restricted to V, with no closure rows).
  a-Gram Ga = <A y_i, A y_j> (= Vis, checked).
  T* = {t - J c(t): <(ik Om + nu A) y, A t'> = 0 for y in J}: columns E = [-C; I], C = S_cc^{-H} S_tc^H (per m).
  P*  = E^H Tr[:,J] L_JJ^{-1} L[J,:] E          (= B_tc L_cc^{-1} L_ct; E^H S[:,J] = 0 so L_tc = B_tc)
  Sig* = E^H L E - P*                           (the exact T* Schur complement)
  q_raw = lambda_max(herm P*, E^H Ga E);  q* = q_raw / gamma_T, gamma_T = 1/73.1 (118/78 normalisation, per ||Au||^2).
  also: gam_tt = lambda_min(herm(E^H L E), Gt) (tail block coercivity incl. transport), gam_S = lambda_min(herm Sig*, Gt),
        g_T,model = ||Sig*^{-1}|| in the a-norm, and the same three for T_B (for comparison).
Float, IND.  Imported by qsr_run.py."""
import sys, os, math, time
import numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'gal')); sys.path.insert(0, HERE)
import gal_core as gc
from gal_basis import RadialBasis, uniform_geometric

POL = '/root/cyl/dnsval/pol_k16.npz'; POL_SIZE = '16,10,48,16'
nu = 2/65; GAMMA_T = 1/73.1


def layout(name):
    """(elems, p list) of the core layout."""
    if name == 'L80f':                      # 97's recommended layout (28 elements, zone-target p)
        from tailsplit_layout_defs import lay as _lay
        E, p, _M = _lay('L80f'); return list(zip(E[:-1], E[1:])), [int(q) for q in p]
    if name.startswith('doc80'):
        b = RadialBasis.from_layout(name, delta=None)
    else:                                   # 'E,p' uniform_geometric
        E, p = (int(s) for s in name.split(','))
        b = RadialBasis(uniform_geometric(E), p)
    return list(b.elems), [int(x) for x in b.p]


class MeanFlow:
    def __init__(self, path=POL, size=POL_SIZE):
        z = np.load(path, allow_pickle=True)
        c, self.Om = gc.unpack_x(z['x'], size)
        Cp = gc._core_for(size); K = Cp.K
        self.core = gc.Core(Cp.basis, 0, Cp.M, nu=nu, base=True, use_bc_rows=False)
        self.c0 = c[K:K+1].copy(); self.M = Cp.M

    def at(self, r):
        ur, ut, z, _ = self.core.fields(self.c0, r)
        br, bt, bz, _ = self.core.base_fields(r)
        return ur[0] + br[0], ut[0] + bt[0], z[0] + bz[0]      # (2M+1, nr), index d + M


class Model:
    def __init__(self, lay, Lt, Mq, mean, dmax=None, zero_mean=False):
        elems, p = layout(lay)
        self.B = B = RadialBasis(elems, [q + Lt for q in p])
        self.Mq = Mq; nm = 2*Mq + 1; self.nm = nm
        cr = gc.Core(B, 0, Mq, nu=nu, base=False, use_bc_rows=False)
        n = B.n
        keep = np.setdiff1d(np.arange(n), B.trace_idx[:2])
        isT = np.zeros(n, bool)
        for (e, k), j in B.bubble_idx.items():
            if k > p[e] - 6: isT[j] = True
        self.cidx = [j for j in keep if not isT[j]]; self.tidx = [j for j in keep if isT[j]]
        nc, nt = len(self.cidx), len(self.tidx); self.nc, self.nt = nc, nt
        Md = mean.M; dmax = min(2*Mq, Md) if dmax is None else dmax
        loc = np.array(self.cidx + self.tidx); self.nl = nl = nc + nt
        Tr = np.zeros((nm, nm, nl, nl), complex) if not zero_mean else None
        Mk = np.zeros((nm, nl, nl), complex); Vis = np.zeros((nm, nl, nl), complex); Ga = np.zeros((nm, nl, nl), complex)
        mv = np.arange(-Mq, Mq+1)
        for s in range(0, len(cr.rq), cr.chunk):
            r, w = cr.rq[s:s+cr.chunk], cr.wq[s:s+cr.chunk]; ri = 1/r
            Ar, At = cr.test_fields(r); Ar, At = Ar[:, :, loc], At[:, :, loc]
            W = (2*np.pi*w*r)[None, :, None]
            ArW, AtW = Ar.conj()*W, At.conj()*W
            P0, P1, P2, P3 = (B.eval(r, dd)[:, loc] for dd in range(4))
            m_ = mv[:, None, None]
            dur = 1j*m_*P0[None]*ri[None, :, None]
            dut = -np.repeat(P1[None], nm, 0)
            dz = -(P2[None] + P1[None]*ri[None, :, None] - m_**2*P0[None]*ri[None, :, None]**2)
            dz1 = -(P3[None] + P2[None]*ri[None, :, None] - P1[None]*ri[None, :, None]**2
                    - m_**2*P1[None]*ri[None, :, None]**2 + 2*m_**2*P0[None]*ri[None, :, None]**3)
            ArWt = np.ascontiguousarray(np.transpose(ArW, (0, 2, 1))); AtWt = np.ascontiguousarray(np.transpose(AtW, (0, 2, 1)))
            vr = 1j*m_*dz*ri[None, :, None]
            for q in range(nm):
                Mk[q] += ArWt[q] @ dur[q] + AtWt[q] @ dut[q]
                Vis[q] += ArWt[q] @ vr[q] - AtWt[q] @ dz1[q]
                Ga[q] += ArWt[q] @ Ar[q] + AtWt[q] @ At[q]
            if zero_mean: continue
            Ur, Ut, Z = mean.at(r)
            for d in range(-dmax, dmax+1):
                a = d + Md
                lo, hi = max(-Mq, -Mq + d), min(Mq, Mq + d)
                if lo > hi: continue
                mo = np.arange(lo, hi+1) + Mq; mi = mo - d
                zd, Urd, Utd = Z[a][None, :, None], Ur[a][None, :, None], Ut[a][None, :, None]
                gr = -(zd*dut[mi] + dz[mi]*Utd); gt = zd*dur[mi] + dz[mi]*Urd
                for q in range(len(mo)):
                    Tr[mo[q], mi[q]] += ArWt[mo[q]] @ gr[q] + AtWt[mo[q]] @ gt[q]
        self.Mk, self.Vis, self.Ga, self.Tr = Mk, Vis, Ga, Tr
        self.hermerr = max(np.abs(Vis - np.conj(np.transpose(Vis, (0, 2, 1)))).max(), np.abs(Vis - Ga).max()) / np.abs(Ga).max()

    def dense_T(self):
        nm, nl = self.nm, self.nl
        return np.transpose(self.Tr, (0, 2, 1, 3)).reshape(nm*nl, nm*nl)

    def run(self, k, Om, want_B=True, T=None):
        """block-structured (per-m E): O(nm^2 nl^2 nt) + dense core LU."""
        nm, nl, nc, nt = self.nm, self.nl, self.nc, self.nt
        Tr = self.Tr if self.Tr is not None else np.zeros((nm, nm, nl, nl), complex)
        Sm = [1j*k*Om*self.Mk[m] + nu*self.Vis[m] for m in range(nm)]
        Es = []
        for m in range(nm):
            Scc, Stc = Sm[m][:nc, :nc], Sm[m][nc:, :nc]
            C = sl.solve(Scc.conj().T, Stc.conj().T)
            Es.append(np.vstack([-C, np.eye(nt)]))
        Lcc = np.zeros((nm*nc, nm*nc), complex)
        for a in range(nm):
            for b in range(nm):
                Lcc[a*nc:(a+1)*nc, b*nc:(b+1)*nc] = Tr[a, b][:nc, :nc] + (Sm[a][:nc, :nc] if a == b else 0)
        lu = sl.lu_factor(Lcc)
        EB = np.vstack([np.zeros((nc, nt)), np.eye(nt)])
        out = {}
        h = lambda A: (A + A.conj().T)/2
        for tag, EE in ((('*', Es), ('B', [EB]*nm)) if want_B else (('*', Es),)):
            Lct = np.zeros((nm*nc, nm*nt), complex); Ltc = np.zeros((nm*nt, nm*nc), complex)
            Btc = np.zeros((nm*nt, nm*nc), complex); Ltt = np.zeros((nm*nt, nm*nt), complex); Stt = np.zeros_like(Ltt)
            Lg = np.zeros((nm*nt, nm*nt), complex); adj = 0.0
            for a in range(nm):
                Ea = EE[a]; EaH = Ea.conj().T; ra = slice(a*nt, (a+1)*nt); ca = slice(a*nc, (a+1)*nc)
                G = EaH @ self.Ga[a] @ Ea; Lg[ra, ra] = sl.cholesky((G + G.conj().T)/2, lower=True)
                SE = EaH @ Sm[a]
                adj = max(adj, np.abs(SE[:, :nc]).max()/np.abs(Sm[a]).max())
                Stt[ra, ra] = SE @ Ea
                for b in range(nm):
                    Tab = Tr[a, b]; rb = slice(b*nt, (b+1)*nt); cb = slice(b*nc, (b+1)*nc)
                    if a != b and not Tab.any(): continue
                    Lab = Tab + Sm[a] if a == b else Tab
                    LE = Lab @ EE[b]
                    Lct[ca, rb] = LE[:nc]
                    Btc[ra, cb] = EaH @ Tab[:, :nc]
                    Ltc[ra, cb] = Btc[ra, cb] + (SE[:, :nc] if a == b else 0)
                    Ltt[ra, rb] = EaH @ LE
            Y = sl.lu_solve(lu, Lct)
            P = Btc @ Y; Pf = Ltc @ Y; Sig = Ltt - Pf
            nrm = lambda A: sl.solve_triangular(Lg, sl.solve_triangular(Lg, A, lower=True).conj().T, lower=True).conj().T
            Pn, Sn, Tn = nrm(P), nrm(Sig), nrm(Ltt)
            ev = np.linalg.eigvalsh(h(Pn))
            out[tag] = dict(qraw=ev[-1], qmin=ev[0], gam_tt=np.linalg.eigvalsh(h(Tn))[0],
                            gam_S=np.linalg.eigvalsh(h(Sn))[0], gT=1/np.sqrt(max(np.linalg.eigvalsh(Sn.conj().T @ Sn)[0], 1e-300)),
                            Pnorm=np.linalg.norm(Pn, 2), adj=adj, gam_St=np.linalg.eigvalsh(h(nrm(Stt)))[0])
            if tag == '*': self.last = dict(Pn=Pn, Sn=Sn)
        return out

    def run_L(self, k, Om):
        """LEVER: the TRANSPORT-adjoint tail T*_L = {t - Jc: <L y, A t'> = 0 for all y in J} (full L incl. mean-flow
        transport, m-coupled).  Then L_tc = 0 exactly, the Schur loss vanishes (q* = 0 by construction) and
        Sig = L_tt on T*_L.  Reports gam_tt/nu, nu*g_T = nu*||L_tt^{-1}||_a, sin^2_a(J, T*_L), and the same angle for
        the Stokes T* (per m).  Dense; float, IND."""
        nm, nl, nc, nt = self.nm, self.nl, self.nc, self.nt
        N = nm*nl
        ic = np.concatenate([m*nl + np.arange(nc) for m in range(nm)])
        it = np.concatenate([m*nl + nc + np.arange(nt) for m in range(nm)])
        L = self.dense_T() if self.Tr is not None else np.zeros((N, N), complex)
        Ga = np.zeros((N, N), complex)
        for m in range(nm):
            s_ = slice(m*nl, (m+1)*nl)
            L[s_, s_] += 1j*k*Om*self.Mk[m] + nu*self.Vis[m]; Ga[s_, s_] = self.Ga[m]
        C = sl.solve(L[np.ix_(ic, ic)].conj().T, L[np.ix_(it, ic)].conj().T)
        E = np.zeros((N, len(it)), complex); E[ic] = -C; E[it, np.arange(len(it))] = 1.0
        adj = np.abs(E.conj().T @ L[:, ic]).max()/np.abs(L).max()
        Gt = E.conj().T @ Ga @ E; Gt = (Gt + Gt.conj().T)/2; Lg = sl.cholesky(Gt, lower=True)
        nrm = lambda A: sl.solve_triangular(Lg, sl.solve_triangular(Lg, A, lower=True).conj().T, lower=True).conj().T
        Tn = nrm(E.conj().T @ L @ E)
        h = lambda A: (A + A.conj().T)/2
        Gp = Ga[np.ix_(it, it)] - Ga[np.ix_(it, ic)] @ sl.solve(Ga[np.ix_(ic, ic)], Ga[np.ix_(ic, it)]); Gp = (Gp + Gp.conj().T)/2
        sin2 = sl.eigh(Gp, Gt, eigvals_only=True)[0]
        return dict(gam_tt=np.linalg.eigvalsh(h(Tn))[0], gT=1/np.sqrt(np.linalg.eigvalsh(Tn.conj().T @ Tn)[0]),
                    sin2=sin2, adj=adj, Cnorm=np.linalg.norm(C, 2))
