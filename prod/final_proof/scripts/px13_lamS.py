#!/usr/bin/env python3
"""109 (px13) -- A13 joint-block composites under the PARAMETRIX architecture (core on 1<=r<=R2, exact Oseen exterior).
FLOAT, INDICATIVE (Stokes Galerkin core proxy, exactly as 91 §3.4 / sigct_proxy.py, imported unmodified).
Layout: doc80 nodes truncated at R2 (Dirichlet psi,psi' at R2 = the core-inverse BC of a parametrix); optional p scale on all
elements (pall) -- the "tail inside the certified core" lever, affordable because only the annulus is core.
Tails: 'B'  = hierarchical bubbles p_e+1..p_e+Lt (91's T);
       'S*' = adjoint-Stokes-orthogonal T*_k = {v in J+T_B : <(ik Om+nu A)y, A v> = 0 for all y in J} (91 §3.6a)
              -> lamS = kapS = 0 exactly (checked numerically), rho1/rho0 recomputed (REFEREE v22 item 5), and the A-angle
              sin^2(J,T*) (feeds g_T).
Run: python3 scripts/px13_lamS.py R2 [pall] [Lt]   (KS, MS env as in sigct_proxy)
"""
import sys, os, math, json, time
import numpy as np, scipy.linalg as sl
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, 'gal'))
import gal_basis as gb
import sigct_doc80 as SD
import sigct_proxy as SP

R2 = float(sys.argv[1]) if len(sys.argv) > 1 else 28.0
pall = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
Lt = int(sys.argv[3]) if len(sys.argv) > 3 else 8
SD.R = R2; SP.R = R2
nu, Om = SP.nu, SP.Om

def make_basis():
    nodes = np.array(gb._DOC80_NODES); nodes[1:-1] = np.round(nodes[1:-1]*2**10)/2**10
    p = list(gb._DOC80_P)
    ne = int(np.searchsorted(nodes, R2 - 1e-9))
    nodes = list(nodes[:ne]) + [R2]
    p = [int(math.ceil(pall*q)) for q in p[:ne]]
    return gb.RadialBasis(list(zip(nodes[:-1], nodes[1:])), p, lift_delta=1/128, lift_p=5)

class Setup(SP.Setup):
    def __init__(self):
        B = make_basis(); self.B = B
        rq, wq = B.quad(max(B.p) + Lt + 8); self.r, self.w = rq, wq*rq
        keep = np.setdiff1d(np.arange(B.n), B.trace_idx[:2]); self.keep = keep
        import scipy.sparse as sps
        self.J = [sps.csc_matrix(B.eval(rq, d)[:, keep]) for d in range(4)]
        self.T = [sps.csc_matrix(SD.tail_eval(B, rq, Lt, d)) for d in range(4)]
        self.Jend = [B.eval(np.array([1.0, R2]), d)[:, keep] for d in range(3)]
        self.nT = self.T[0].shape[1]

def mats_full(Su, m):
    """forms on V = J (+) T_B: M1V (<grad,grad>), GV (A-Gram), M0 on J."""
    Mt = Su.mats(m)
    D = __import__('scipy.sparse', fromlist=['diags']).diags; r = Su.r
    def zeta(F):
        return -(F[2] + D(1/r) @ F[1] - D(m*m/r**2) @ F[0])
    zT = zeta(Su.T); ip = lambda f, g: (f.T @ D(Su.w) @ g).toarray()
    M1T = ip(zT, zT)
    return Mt, M1T

def star(Mt, M1T, kOm):
    G, GT, S, V, M1, M0 = (Mt[x] for x in ('G', 'GT', 'S', 'V', 'M1', 'M0'))
    nJ, nT = G.shape[0], GT.shape[0]
    # adjoint condition: (-i kOm M1 + nu G) c + (-i kOm S^T + nu V^T) t = 0
    Lm = -1j*kOm*M1 + nu*G
    Cmap = -sl.solve(Lm, -1j*kOm*S.T + nu*V.T)               # (nJ, nT)
    P = np.vstack([Cmap, np.eye(nT)])
    GV = np.block([[G, V.T], [V, GT]]); M1V = np.block([[M1, S.T], [S, M1T]])
    Gs = P.conj().T @ GV @ P; Gs = 0.5*(Gs + Gs.conj().T)
    FV = 1j*kOm*M1V + nu*GV
    Ltc = P.conj().T @ FV[:, :nJ]                           # tail rows (test T*) of core fields  -> should vanish
    Bct = FV[:nJ, :] @ P                                    # core rows of T* fields (J x nT)
    LG = SP.half(G); L1 = SP.half(M1); L0 = SP.half(M0); LS = sl.cholesky(Gs, lower=True)
    L = 1j*kOm*M1 + nu*G; lu = sl.lu_factor(L)
    Y = sl.lu_solve(lu, sl.solve_triangular(LS, Bct.conj().T, lower=True).conj().T)   # L^-1 Bct Gs^{-1/2}
    nrm = lambda A: np.linalg.norm(A, 2)
    rho1, rho0 = nrm(L1.T @ Y), nrm(L0.T @ Y)
    iLS = lambda A: sl.solve_triangular(LS, A, lower=True)
    lamS_chk = nrm(iLS(Ltc) @ sl.solve_triangular(LG, np.eye(nJ), lower=True).T)
    cr = sl.solve_triangular(LG, (GV[:nJ, :] @ P), lower=True)        # G^{-1/2} G_{J,T*}
    cos2 = nrm(iLS(cr.conj().T))**2
    # B-tail angle for comparison
    crB = sl.solve_triangular(LG, V.T, lower=True); cos2B = nrm(sl.solve_triangular(SP.half(GT), crB.T, lower=True))**2
    return dict(rho1=rho1, rho0=rho0, lamS_chk=lamS_chk, sin2=1 - cos2, sin2B=1 - cos2B)

if __name__ == '__main__':
    ks = [int(x) for x in os.environ.get('KS', '240,289').split(',')]
    ms = [int(x) for x in os.environ.get('MS', '0,100,400,603').split(',')]
    t0 = time.time(); Su = Setup()
    print(f"# px13 R2={R2} pall={pall} Lt={Lt}: elements {len(Su.B.p)}, p={Su.B.p}, nJ={len(Su.keep)}, nT={Su.nT}", flush=True)
    keys = ('r1', 'r0', 'sig', 'lamS', 'kapS', 'rho1', 'rho0')
    print("    k    m | " + " ".join(f"{k:>7s}" for k in keys) + " || T*: rho1   rho0   |Ltc*|  sin2*  sin2B")
    rows = []
    for m in ms:
        Mt, M1T = mats_full(Su, m)
        for k in ks:
            c = SP.composites(Mt, k*Om); s = star(Mt, M1T, k*Om)
            rows.append(dict(k=k, m=m, **{x: float(c[x]) for x in keys}, **{'s_' + x: float(v) for x, v in s.items()}))
            print(f"  {k:4d} {m:4d} | " + " ".join(f"{c[x]:7.4f}" for x in keys)
                  + f" || {s['rho1']:.4f} {s['rho0']:.4f} {s['lamS_chk']:.1e} {s['sin2']:.3f} {s['sin2B']:.3f}", flush=True)
    sup = {x: max(r[x] for r in rows) for x in rows[0] if x not in ('k', 'm')}
    sup['s_sin2'] = min(r['s_sin2'] for r in rows); sup['s_sin2B'] = min(r['s_sin2B'] for r in rows)
    print("# sup: " + ", ".join(f"{x}={v:.4g}" for x, v in sup.items()) + f"  ({time.time()-t0:.0f}s)")
    json.dump(dict(R2=R2, pall=pall, Lt=Lt, rows=rows, sup=sup), open(os.path.join(HERE, f'px13_lamS_R{R2:g}_p{pall:g}.json'), 'w'), indent=1)
