#!/usr/bin/env python3
"""128 (qs): q* = lambda_max(sym B_tc L_cc^-1 L_ct ; ||A.||^2 on T*) / gamma_T on the REAL transport core.

Transport = linearisation about the TIME-MEAN of the converged Re=65 orbit /root/cyl/dnsval/pol_k16.npz
(size 16,10,48,16, |R| = 4.8e-11) PLUS the gal_bc base flow (r - 2 + 1/r) sin th:
    B u = zbar z^ x u + zeta_u z^ x Ubar      (velocity form of gal_core.momentum, gradients annihilated by A y)
Space per angular mode m (|m| <= Mc):  V_m = J_m (doc80 layout scaled, lift, minus the r=R psi,psi' dofs)
                                            + T_m (bubbles of degree p_e+1..p_e+Lt on every element; truncated tail).
All forms are volume integrals  <F, A z> = int (F_r conj(Az)_r + F_th conj(Az)_th) r dr  (2 pi dropped: common factor),
Gauss quadrature on the UNION of the doc80 nodes and the orbit mesh nodes.
Stokes S_k = ik Om <u, A z> + nu <curl(zeta z^), A z>  (block diagonal in m).
T*_m = { t + J X_m t : S_k[T*, J] = 0 }  (tail rows x core cols of the Stokes form vanish).
Schur on T*: Sigma = L_tt - L_tc L_cc^-1 L_ct,  L = S_k + B;  L_tc = B_tc on T* (checked).
Reports p = lambda_max(sym P*, GT'), P* = B_tc L_cc^-1 L_ct,  q* = gT0 * p (gT0 = 73.1),
and coer = lambda_min(sym Sigma, GT') (full tail coercivity incl. B_tt on the truncated tail, cf. nu).
Float, IND.  Usage: python3 qs_core.py scale Lt Mc k1,k2,..  [Mb]"""
import sys, os, time, math
import numpy as np, scipy.sparse as sps, scipy.sparse.linalg as spla, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'gal')); sys.path.insert(0, HERE)
import gal_core as gc, gal_bc
from gal_basis import RadialBasis
from sigct_doc80 import tail_eval

nu = 2/65; R = 100.0; GT0 = 73.1
ORBIT = os.environ.get('QS_ORBIT', '/root/cyl/dnsval/pol_k16.npz'); OSIZE = '16,10,48,16'


def load_mean():
    d = np.load(ORBIT, allow_pickle=True)
    c, Om = gc.unpack_x(d['x'], OSIZE)
    Bs = gc.make_basis(OSIZE)
    K = (c.shape[0]-1)//2; M = (c.shape[1]-1)//2
    return Bs, c[K], M, Om


def union_quad(B, Bs, npts):
    nodes = np.unique(np.round(np.concatenate([B.nodes, Bs.nodes]), 12))
    x, w = np.polynomial.legendre.leggauss(npts)
    r = np.concatenate([(a+b)/2 + (b-a)/2*x for a, b in zip(nodes[:-1], nodes[1:])])
    ww = np.concatenate([(b-a)/2*w for a, b in zip(nodes[:-1], nodes[1:])])
    return r, ww


class Model:
    def __init__(self, scale, Lt, Mc, Mb=None, pfar=1.0):
        B = RadialBasis.from_layout('doc80', scale=scale)
        if pfar != 1.0:     # far-element p lever (elements 18.. = r >= 28)
            p = [q if i < 18 or i == len(B.p)-1 else int(math.ceil(pfar*q)) for i, q in enumerate(B.p)]
            B = RadialBasis(B.elems, p)  # lift element kept (same elems list incl. lift; p=5 there)
        self.B = B
        Bs, c0, Ms, self.Om = load_mean()
        self.Mc = Mc; self.Mb = min(Ms, Mb if Mb is not None else 2*Mc)
        r, w = union_quad(B, Bs, max(B.p) + Lt + 14)
        self.r, self.w = r, w*r
        keep = np.setdiff1d(np.arange(B.n), B.trace_idx[:2])
        F = [sps.csr_matrix(np.hstack([B.eval(r, d)[:, keep], tail_eval(B, r, Lt, d)])) for d in range(4)]
        self.nJ, self.nT = len(keep), F[0].shape[1] - len(keep)
        # pressure coefficients of each V function (zeta at r=1,R), per m
        E = [np.hstack([B.eval(np.array([1.0, R]), d)[:, keep], tail_eval(B, np.array([1.0+1e-15, R-1e-15]), Lt, d)*0])
             for d in range(3)]
        self.F, self.E = F, E
        # mean flow fields per m' (total = orbit mean + base), at r
        P = [Bs.eval(r, d) for d in range(4)]
        ps = {mp: [P[d] @ c0[Ms+mp] for d in range(4)] for mp in range(-self.Mb, self.Mb+1)}
        for mp, g in gal_bc.base_modes(r).items():
            for d in range(4): ps[mp][d] = ps[mp][d] + g[d]
        self.U = {}
        for mp, (p0, p1, p2, p3) in ps.items():
            ur = 1j*mp*p0/r; ut = -p1
            z = -(p2 + p1/r - mp**2*p0/r**2)
            self.U[mp] = (ur, ut, z)
        self.ms = list(range(-Mc, Mc+1))
        self.fields = {m: self._fields(m) for m in self.ms}

    def _fields(self, m):
        r = self.r; F0, F1, F2, F3 = self.F; D = sps.diags; ri = 1/r
        z = -(F2 + D(ri) @ F1 - D(m*m*ri**2) @ F0)
        z1 = -(F3 + D(ri) @ F2 - D(ri**2) @ F1 - D(m*m*ri**2) @ F1 + D(2*m*m*ri**3) @ F0)
        ur = D(1j*m*ri) @ F0; ut = -F1
        # pressure harmonic of the test function (72 P0), as gal_core.Core._pi_coef (only columns with zeta(1 or R) != 0)
        E0, E1, E2 = self.E; rr = np.array([1.0, R])[:, None]
        zb = -(E2 + E1/rr - m*m*E0/rr**2)
        mu = abs(m); Ar = D(1j*m*ri) @ z; At = -z1
        if mu > 0:
            cols = np.nonzero(np.abs(zb).max(0) > 0)[0]
            g1 = -1j*m*zb[0, cols]; gR = -1j*m*zb[1, cols]/R; eps = R**(-mu); det = mu**2/R*(1 - eps**2)
            a = (g1*(-mu*eps/R) + mu*gR)/det; b = (mu*eps*gR - mu/R*g1)/det
            with np.errstate(under='ignore'):
                q1 = (r/R)[:, None]**mu; q2 = r[:, None]**(-mu)
            pi = a[None]*q1 + b[None]*q2; dpi = mu*(a[None]*q1 - b[None]*q2)*ri[:, None]
            n = F0.shape[1]
            P = lambda X: sps.csr_matrix((X.ravel(), (np.repeat(np.arange(len(r)), len(cols)), np.tile(cols, len(r)))), shape=(len(r), n))
            Ar = Ar + P(dpi); At = At + P(1j*m*ri[:, None]*pi)
        return dict(ur=ur.tocsr(), ut=ut.tocsr(), z=z.tocsr(), z1=z1.tocsr(), Ar=Ar.tocsr(), At=At.tocsr())

    def ip(self, Xr, Xt, Ar, At):
        W = sps.diags(self.w)
        return (Ar.conj().T @ (W @ Xr) + At.conj().T @ (W @ Xt)).tocsr()

    def stokes_parts(self, m):
        f = self.fields[m]
        Mm = self.ip(f['ur'], f['ut'], f['Ar'], f['At'])
        Vv = self.ip(sps.diags(1j*m/self.r) @ f['z'], -f['z1'], f['Ar'], f['At'])
        Gm = self.ip(f['Ar'], f['At'], f['Ar'], f['At'])
        return Mm, Vv, Gm

    def transport(self):
        """global sparse B (rows = test (mo, a), cols = trial (mi, b))."""
        nV = self.nJ + self.nT; ms = self.ms; idx = {m: i for i, m in enumerate(ms)}
        rows, cols, vals = [], [], []
        for mi in ms:
            fi = self.fields[mi]
            for mo in ms:
                mp = mo - mi
                if abs(mp) > self.Mb: continue
                ur, ut, zb = self.U[mp]; fo = self.fields[mo]
                D = sps.diags
                Nr = -(D(zb) @ fi['ut'] + D(ut) @ fi['z'])
                Nt = D(zb) @ fi['ur'] + D(ur) @ fi['z']
                blk = self.ip(Nr, Nt, fo['Ar'], fo['At']).tocoo()
                rows.append(blk.row + idx[mo]*nV); cols.append(blk.col + idx[mi]*nV); vals.append(blk.data)
        N = nV*len(ms)
        return sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))


def run(Mo, ks, Btr=None, verbose=True, per_m=False):
    nJ, nT = Mo.nJ, Mo.nT; nV = nJ + nT; ms = Mo.ms; nm = len(ms)
    parts = {m: Mo.stokes_parts(m) for m in ms}
    Btr = Mo.transport() if Btr is None else Btr
    Jg = np.concatenate([i*nV + np.arange(nJ) for i in range(nm)])
    Tg = np.concatenate([i*nV + nJ + np.arange(nT) for i in range(nm)])
    out = []
    for k in ks:
        kOm = k*Mo.Om
        Sblk, Wblk, Gblk = [], [], []
        for m in ms:
            Mm, Vv, Gm = parts[m]; S = 1j*kOm*Mm + nu*Vv
            X = -spla.splu(S[:nJ, :nJ].conj().T.tocsc()).solve(S[nJ:, :nJ].conj().T.toarray())      # nJ x nT
            pass
            Sblk.append(S); Wblk.append(np.vstack([X, np.eye(nT)])); Gblk.append(Gm)
        S = sps.block_diag(Sblk, format='csr'); W = sps.block_diag(Wblk, format='csr'); G = sps.block_diag(Gblk, format='csr')
        L = (S + Btr).tocsr()
        LJ = L[Jg]; Lcc = LJ[:, Jg].tocsc()
        Lct = (LJ @ W).toarray()                         # core rows x T* cols
        Wh = W.conj().T
        LtcS = (Wh @ S[:, Jg]).toarray(); Btc = (Wh @ Btr[:, Jg]).toarray()
        adj = np.abs(LtcS).max()/np.abs(Btc).max()
        lu = spla.splu(Lcc, permc_spec="MMD_AT_PLUS_A")
        Y = lu.solve(Lct)
        Pm = Btc @ Y
        GTp = (Wh @ G @ W).toarray(); GTp = (GTp + GTp.conj().T)/2
        Ltt = (Wh @ L @ W).toarray()
        Sig = Ltt - Btc @ Y
        Hs = (Pm + Pm.conj().T)/2
        dsc = 1/np.sqrt(np.diag(GTp).real)
        Lc = sl.cholesky(GTp*dsc[:, None]*dsc[None, :], lower=True)/dsc[:, None]     # Jacobi-scaled: GTp = Lc Lc^H
        cond = np.linalg.cond(GTp*dsc[:, None]*dsc[None, :])
        ic = lambda A: sl.solve_triangular(Lc, sl.solve_triangular(Lc, A, lower=True).conj().T, lower=True).conj().T
        evP = np.linalg.eigvalsh(ic(Hs))
        evS = np.linalg.eigvalsh(ic((Sig + Sig.conj().T)/2))
        evLtt = np.linalg.eigvalsh(ic((Ltt + Ltt.conj().T)/2))
        StS = Ltt - (Wh @ Btr @ W).toarray()             # Stokes tail block: coercivity must be nu
        evSt = np.linalg.eigvalsh(ic((StS + StS.conj().T)/2))
        # crude (no cancellation) bound: ||GT'^-1/2 B_tc|| ||L_cc^-1 L_ct GT'^-1/2|| in A-norms -- for reference
        LcH = Lc.conj().T
        gdir = np.linalg.norm(LcH @ np.linalg.solve(Sig, Lc), 2)        # ||Sigma^-1||: Y_T* -> A-norm
        # split of P*: Stokes-datum part (forward cross L^S_ct) and transport-datum part (B_ct)
        LctS = (S[Jg] @ W).toarray(); YS = lu.solve(LctS)
        pS = np.linalg.eigvalsh(ic((Btc @ YS + (Btc @ YS).conj().T)/2))[-1]
        pB = np.linalg.eigvalsh(ic((Btc @ (Y - YS) + (Btc @ (Y - YS)).conj().T)/2))[-1]
        # relative loss: q_rel = lambda_max(sym P*, sym L_tt)  (needs sym L_tt > 0 on T*; then coer(Sig) >= (1-q_rel) coer(L_tt))
        HL = (Ltt + Ltt.conj().T)/2
        try:
            qrel = sl.eigh(Hs, HL, eigvals_only=True)[-1] if evLtt[0] > 0 else float('nan')
        except Exception:
            qrel = float('nan')
        res = dict(k=k, qrel=qrel, p=evP[-1], pmin=evP[0], q=GT0*max(evP[-1], 0), coer=evS[0], stokes=evSt[0], adj=adj,
                   g=gdir, qS=GT0*pS, qB=GT0*pB, coerLtt=evLtt[0])
        if os.environ.get('QS_TL') == '1':   # adjoint-L-orthogonal tail T_L: L_tc = 0 exactly, Sigma = L_tt
            LTJ = L[Tg][:, Jg].tocsc()
            XLh = spla.splu(Lcc.conj().T.tocsc()).solve(LTJ.conj().T.toarray())   # = -X_L  (nJ_tot x nT_tot)
            WL = sps.lil_matrix((L.shape[0], len(Tg)), dtype=complex)
            WLd = np.zeros((L.shape[0], len(Tg)), complex); WLd[Jg] = -XLh; WLd[Tg] = np.eye(len(Tg))
            SigL = WLd.conj().T @ (L @ WLd); GL = WLd.conj().T @ (G @ WLd); GL = (GL + GL.conj().T)/2
            LL = sl.cholesky(GL, lower=True)
            res['gL'] = np.linalg.norm(LL.conj().T @ np.linalg.solve(SigL, LL), 2)
            res['LtcL'] = np.abs(WLd.conj().T @ (L[:, Jg].toarray())).max()
        if per_m:   # per-m restriction of the tail (T* of one m): diagonal Rayleigh bound
            res['pm'] = {}
            for i, m in enumerate(ms):
                s = slice(i*nT, (i+1)*nT)
                H = Hs[s, s]; Gq = GTp[s, s]
                res['pm'][m] = sl.eigh(H, Gq, eigvals_only=True)[-1]
        if os.environ.get('QS_PERE') == '1':   # tail restricted to the bubbles of one element (all m): Rayleigh lower bound
            Lt = nT//len(Mo.B.elems); res['pe'] = {}
            for e in range(len(Mo.B.elems)):
                sel = np.concatenate([i*nT + e*Lt + np.arange(Lt) for i in range(nm)])
                res['pe'][e] = GT0*sl.eigh(Hs[np.ix_(sel, sel)], GTp[np.ix_(sel, sel)], eigvals_only=True)[-1]
        out.append(res)
        if verbose:
            print(f"  k={k:4d}: p={res['p']:.3e} (min {res['pmin']:.2e})  q*={res['q']:.4f} | coer(Sig)/nu={res['coer']/nu:.4f}"
                  f" coer(Ltt)/nu={res['coerLtt']/nu:.4f} Stokes coer/nu={res['stokes']/nu:.4f} | adj-cross {adj:.1e} | g(T*)=||Sig^-1||={gdir:.1f}"
                  f" | q_rel={res['qrel']:.4f} | cond(GT' scaled)={cond:.1e} | q_S={res['qS']:.4f} q_B={res['qB']:.4f}" + (f" | T_L: g={res['gL']:.1f} (Ltc {res['LtcL']:.1e})" if 'gL' in res else ''), flush=True)
            if 'pe' in res:
                print("        per-element q (tail on element e only): " + " ".join(f"{e}:{v:.3f}" for e, v in res['pe'].items()), flush=True)
            if per_m:
                top = sorted(res['pm'].items(), key=lambda t: -t[1])[:4]
                print("        per-m diag p: " + ", ".join(f"m={m}:{GT0*v:.4f}" for m, v in top), flush=True)
    return out


if __name__ == '__main__':
    scale = float(sys.argv[1]); Lt = int(sys.argv[2]); Mc = int(sys.argv[3])
    ks = [int(x) for x in sys.argv[4].split(',')]
    Mb = int(sys.argv[5]) if len(sys.argv) > 5 else None
    pfar = float(os.environ.get('QS_PFAR', '1.0'))
    t0 = time.time()
    Mo = Model(scale, Lt, Mc, Mb, pfar)
    print(f"# qs_core scale={scale} Lt={Lt} Mc={Mc} Mb={Mo.Mb} pfar={pfar}: nJ/m={Mo.nJ} nT/m={Mo.nT} nq={len(Mo.r)}"
          f" p_max={max(Mo.B.p)} Om={Mo.Om:.6f}; setup {time.time()-t0:.0f}s", flush=True)
    run(Mo, ks, per_m=os.environ.get('QS_PERM') == '1')
    print(f"# total {time.time()-t0:.0f}s")
