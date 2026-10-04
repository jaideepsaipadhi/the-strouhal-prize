#!/usr/bin/env python3
"""91 v3 -- per-(k,m) composites of Lemma 91-T' on doc 80's layout with the STOKES Galerkin core as proxy for C.

Core (proxy): rows <(ik Om + nu A)w, A y_j>, y_j in J  ->  L = ik Om M1 + nu G  (M1 = <grad.,grad.> = <zeta,zeta>,
G = <A.,A.> with the Leray pressure).  Data norm Y_S (A-dual over J): ||f||^2 = b^* G^{-1} b, b_j = <f, A y_j>.
Tail T = bubbles of degree p_e+1..p_e+Lt (truncated: lower bounds for the doc80 tail); Y_T = A-dual over T.
Stokes cross matrix Bm[t,j] = <(ik Om+nu A)t, A y_j> = ik Om S + nu V (same matrix for the adjoint direction).

Per (k,m):
  r1  = ||M1^{1/2} L^-1 G^{1/2}||       (core grad response, Y_S data)      [<= 1/sqrt(nu k Om) PROVED, energy]
  r0  = ||M0^{1/2} L^-1 G^{1/2}||       (core L2 response)
  r2  = ||G^{1/2}  L^-1 G^{1/2}||       (core A response)                     [<= 1/nu PROVED]
  sig = ||GT^{-1/2} Bm GJ^{-1/2}||      (sigma_ct)
  lamS = ||GT^{-1/2} Bm L^-1 G^{1/2}||  (Stokes part of lambda_tc^B, composite)
  kapS = ||GT^{-1/2} Bm L^-1 Bm^T GT^{-1/2}||   (pure Stokes Schur term L_tc^S C L_ct^S, per ||Au||)
  rho1 = ||M1^{1/2} L^-1 Bm^T GT^{-1/2}||, rho0 likewise with M0  (core response to the Stokes cross datum)
Run: python3 scripts/sigct_proxy.py [pfar_scale] [Lt] > scripts/sigct_proxy[_pX].log
   pfar_scale s: p_e -> ceil(s p_e) on elements 19..28 (r >= 28) -- the radial-resolution lever.
"""
import sys, os, json, time, math
import numpy as np
import scipy.linalg as sl
import scipy.sparse as sps
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'gal'))
sys.path.insert(0, HERE)
import gal_basis as gb
from sigct_doc80 import tail_eval, press_form, R, nu

Om = 0.44


def make_basis(pfar=1.0):
    nodes = np.array(gb._DOC80_NODES); nodes[1:-1] = np.round(nodes[1:-1]*2**10)/2**10
    p = list(gb._DOC80_P)
    p = [q if i < 18 else int(math.ceil(pfar*q)) for i, q in enumerate(p)]
    return gb.RadialBasis(list(zip(nodes[:-1], nodes[1:])), p, lift_delta=1/128, lift_p=5)


class Setup:
    def __init__(self, pfar=1.0, Lt=8, extra=8):
        self.B = B = make_basis(pfar)
        rq, wq = B.quad(max(B.p) + Lt + extra)
        self.r, self.w = rq, wq*rq
        keep = np.setdiff1d(np.arange(B.n), B.trace_idx[:2]); self.keep = keep
        cache = os.path.join(HERE, f'.sigct_pcache_{pfar}_{Lt}_{extra}.npz')
        if os.path.exists(cache):
            z = np.load(cache); Jd = [z[f'J{d}'] for d in range(4)]; Td = [z[f'T{d}'] for d in range(4)]
        else:
            Jd = [B.eval(rq, d)[:, keep] for d in range(4)]
            Td = [tail_eval(B, rq, Lt, d) for d in range(4)]
            np.savez(cache, **{f'J{d}': Jd[d] for d in range(4)}, **{f'T{d}': Td[d] for d in range(4)})
        self.J = [sps.csc_matrix(x) for x in Jd]; self.T = [sps.csc_matrix(x) for x in Td]
        self.Jend = [B.eval(np.array([1.0, R]), d)[:, keep] for d in range(3)]

    def mats(self, m):
        D = sps.diags; r = self.r
        def zeta(F):
            z = -(F[2] + D(1/r) @ F[1] - D(m*m/r**2) @ F[0])
            dz = -(F[3] + D(1/r) @ F[2] - D((1 + m*m)/r**2) @ F[1] + D(2*m*m/r**3) @ F[0])
            return sps.csc_matrix(z), sps.csc_matrix(dz)
        zJ, dzJ = zeta(self.J); zT, dzT = zeta(self.T)
        W = D(self.w); Wr = D(self.w/r**2)
        ip = lambda f, g, WW=W: (f.T @ WW @ g).toarray()
        G = ip(dzJ, dzJ) + m*m*ip(zJ, zJ, Wr)
        GT = ip(dzT, dzT) + m*m*ip(zT, zT, Wr)
        S = ip(zT, zJ); V = ip(dzT, dzJ) + m*m*ip(zT, zJ, Wr)
        M1 = ip(zJ, zJ)
        M0 = ip(self.J[1], self.J[1]) + m*m*ip(self.J[0], self.J[0], Wr)
        if m > 0:
            E0, E1, E2 = self.Jend; rr = np.array([1.0, R])[:, None]
            Z = -(E2 + E1/rr - m*m*E0/rr**2)
            G = G - (Z.T @ press_form(m) @ Z).real
        return dict(G=G, GT=GT, S=S, V=V, M1=M1, M0=M0)


def half(Mx):
    """symmetric square root factor F with F F^T = Mx (Jacobi-scaled Cholesky); returns (F)."""
    d = 1/np.sqrt(np.abs(np.diag(Mx))); d[~np.isfinite(d)] = 1.0
    Ls = sl.cholesky(Mx*d[:, None]*d[None, :], lower=True)
    return Ls/d[:, None]


def composites(Mt, kOm):
    G, GT, S, V, M1, M0 = (Mt[x] for x in ('G', 'GT', 'S', 'V', 'M1', 'M0'))
    LG = half(G); LT = half(GT); L1 = half(M1); L0 = half(M0)
    Bm = 1j*kOm*S + nu*V
    L = 1j*kOm*M1 + nu*G
    lu = sl.lu_factor(L)
    X = sl.lu_solve(lu, LG)                       # L^-1 G^{1/2}
    nrm = lambda A: np.linalg.norm(A, 2)
    iLT = lambda A: sl.solve_triangular(LT, A, lower=True)
    r1 = nrm(L1.T @ X); r0 = nrm(L0.T @ X); r2 = nrm(LG.T @ X)
    sig = nrm(iLT(Bm) @ sl.solve_triangular(LG, np.eye(G.shape[0]), lower=True).T)
    lamS = nrm(iLT(Bm @ X))
    Y = sl.lu_solve(lu, iLT(Bm).T)               # L^-1 Bm^T GT^{-1/2}
    kapS = nrm(iLT(Bm @ Y))
    rho1 = nrm(L1.T @ Y); rho0 = nrm(L0.T @ Y)
    return dict(r1=r1, r0=r0, r2=r2, sig=sig, lamS=lamS, kapS=kapS, rho1=rho1, rho0=rho0,
                r1_energy=1/math.sqrt(nu*kOm))


if __name__ == '__main__':
    pfar = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
    Lt = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    ks = [int(x) for x in os.environ.get('KS', '240,289').split(',')]
    ms = [int(x) for x in os.environ.get('MS', '0,1,3,10,30,100,300,603').split(',')]
    t0 = time.time()
    Su = Setup(pfar, Lt)
    print(f"# proxy composites, doc80 with p x{pfar} on r >= 28 (p = {Su.B.p}), nJ = {len(Su.keep)}, nT = {Su.T[0].shape[1]}"
          f" (Lt={Lt}), Om={Om}; setup {time.time()-t0:.0f}s", flush=True)
    keys = ('r1', 'r0', 'r2', 'sig', 'lamS', 'kapS', 'rho1', 'rho0')
    print("    k    m | " + " ".join(f"{k:>8s}" for k in keys) + " | 1/sqrt(nu k Om)")
    sup = {k: 0.0 for k in keys}; arg = {}
    rows = []
    for m in ms:
        Mt = Su.mats(m)
        for k in ks:
            c = composites(Mt, k*Om)
            rows.append(dict(k=k, m=m, **c))
            for x in keys:
                if c[x] > sup[x]: sup[x] = c[x]; arg[x] = (k, m)
            print(f"  {k:4d} {m:4d} | " + " ".join(f"{c[x]:8.4f}" for x in keys) + f" | {c['r1_energy']:.4f}", flush=True)
    print("\n# sup over sampled (k,m): " + ", ".join(f"{x}={sup[x]:.4f}@{arg[x]}" for x in keys))
    json.dump(dict(pfar=pfar, Lt=Lt, p=Su.B.p, rows=rows, sup=sup), open(os.path.join(HERE, f'sigct_proxy_p{pfar}.json'), 'w'), indent=1)
    print(f"# total {time.time()-t0:.0f}s")
