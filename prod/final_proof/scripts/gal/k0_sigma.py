"""k0_sigma.py -- smallest singular values/vectors of the k=0 Galerkin block L0 (time-mean Jacobian).
Read-only use of gal_core/gal_jac/gal_bc/gal_seed_spec.  FLOAT, INDICATIVE.

  python3 k0_sigma.py STATE E p M [--orbit PATH N Np K] [--nsv 4] [--Om 0.8]
STATE: 'base' (c = 0: steady base flow psi_base only) or 'orbit' (time mean of projected spec orbit).
Variants per run:
  Lel  = gal_jac.block(k=0)  (drag D eliminated into the trace rows: rows += U_D V_D^T, as gal_jac does)
  Lraw = Lel - U_D V_D^T     (unbordered L0)
  LB   = [[Lraw, U_D],[-V_D, 1]]  (drag-bordered arrowhead; Schur = Lel)
Also a diagonally row/col-equilibrated copy of Lel (scaling-independence check).
"""
import sys, os, time, argparse, warnings
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.path.append('/root/cyl/prod')
warnings.simplefilter('ignore')
import gal_basis, gal_core as gc, gal_jac as gj, gal_bc as bc


def small_sv(A, nsv):
    if A.shape[0] > DENSE_MAX:
        return small_sv_sparse(A, nsv)
    return small_sv_dense(A, nsv)


def small_sv_sparse(A, nsv):
    """shift-invert (sigma=0) on the Hermitian augmentation [[0,A],[A^H,0]] (cond not squared)."""
    A = sp.csc_matrix(A); n = A.shape[0]
    H = sp.bmat([[None, A], [A.conj().T, None]]).tocsc()
    lu = sla.splu(H, permc_spec='COLAMD')
    op = sla.LinearOperator(H.shape, matvec=lu.solve, dtype=complex)
    ev, W = sla.eigsh(op, k=2 * nsv, which='LA', tol=1e-12)   # 1/sigma, positive branch
    o = np.argsort(-ev)[:nsv]; ev, W = ev[o], W[:, o]
    s = 1 / ev
    U = W[:n] * np.sqrt(2); V = W[n:] * np.sqrt(2)
    small_sv.smax = sla.norm(A, 2) if False else sla.svds(A, k=1, return_singular_vectors=False)[0]
    res = [np.linalg.norm(A.conj().T @ U[:, i] - s[i] * V[:, i]) / s[i] / np.linalg.norm(V[:, i]) for i in range(nsv)]
    return s, V, U, res


DENSE_MAX = 2000


def small_sv_dense(A, nsv):
    """dense SVD (no squaring of the condition number)."""
    Ad = A.toarray() if sp.issparse(A) else np.asarray(A)
    Uf, sf, Vh = __import__('scipy.linalg', fromlist=['svd']).svd(Ad, lapack_driver='gesdd')
    s = sf[::-1][:nsv]; V = Vh.conj().T[:, ::-1][:, :nsv]; U = Uf[:, ::-1][:, :nsv]
    A = sp.csc_matrix(Ad)
    small_sv.smax = sf[0]
    res = [np.linalg.norm(A.conj().T @ U[:, i] - s[i] * V[:, i]) / s[i] for i in range(nsv)]
    return s, V, U, res


def structure(v, core, M, n):
    """m-energy distribution, dominant m, and radial location of |psi| max for the dominant m."""
    X = v[:(2 * M + 1) * n].reshape(2 * M + 1, n)
    b = core.basis
    r = np.geomspace(1, 100, 400)
    P = b.eval(r, 0); P2 = b.eval(r, 2)
    psi = X @ P.T                         # (nm, nr)
    E = np.sum(np.abs(psi) ** 2 * r * np.gradient(r), 1); E = E / E.sum()
    mv = np.arange(-M, M + 1)
    top = np.argsort(-E)[:4]
    md = top[0]
    rpk = r[np.argmax(np.abs(psi[md]))]
    ti = b.trace_idx
    trace_frac = np.linalg.norm(X[:, ti]) / np.linalg.norm(X)
    # fraction of coefficient mass at r>=50 (psi weight)
    far = np.sum((np.abs(psi) ** 2 * r * np.gradient(r))[:, r > 50]) / np.sum(np.abs(psi) ** 2 * r * np.gradient(r))
    return dict(mtop=[(int(mv[i]), round(float(E[i]), 3)) for i in top], rpk=float(rpk),
                trace=float(trace_frac), far=float(far))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('state'); ap.add_argument('E', type=int); ap.add_argument('p', type=int); ap.add_argument('M', type=int)
    ap.add_argument('--orbit', nargs=4, default=['/root/cyl/prod/orbit65_N40_Np49_K3.npy', '40', '49', '3'])
    ap.add_argument('--nsv', type=int, default=4); ap.add_argument('--Om', type=float, default=None)
    ap.add_argument('--bm', type=int, default=None)
    ap.add_argument('--dump', default=None)
    ap.add_argument('--R', type=float, default=100.0)
    ap.add_argument('--vars', default='Lraw,LB,LGraw,LGB')
    a = ap.parse_args()
    global VARS; VARS = a.vars.split(',')
    t0 = time.time()
    B = gal_basis.RadialBasis(gal_basis.uniform_geometric(a.E, R=a.R), a.p)
    core = gc.Core(B, 1, a.M)
    n, M, nm = B.n, a.M, 2 * a.M + 1
    c = np.zeros((3, nm, n), complex); Om = 0.8 if a.Om is None else a.Om; D = 0.0
    if a.state == 'orbit':
        import gal_seed_spec as g, spec_core as sc
        S = sc.Spec(int(a.orbit[1]), int(a.orbit[2]), int(a.orbit[3]))
        out = g.project(S, np.load(a.orbit[0]), M=a.M, basis=B, Kg=1)
        c[1] = out['c'][1]; Om = out['Omega'] if a.Om is None else a.Om; D = out['D']
        print(f"proj_err={out['proj_err']:.2e} Om={Om:.5f} D={D:.4f}")
    Lel = gj.block(core, c, Om, 0, 0, a.bm).tocsc()
    U, V = bc.bordered_k0(core)
    ti0 = B.trace_idx[0]
    u = np.zeros(nm * n, complex)
    for mo in range(nm):
        if mo != M:
            u[mo * n + ti0] = U[mo, ti0]
    v = V.ravel()
    Lraw = (Lel - sp.csc_matrix(u[:, None]) @ sp.csr_matrix(v[None, :])).tocsc() if np.any(u) else Lel
    # (outer product is dense-ish only on trace rows; fine)
    LB = sp.bmat([[Lraw, sp.csc_matrix(u[:, None])], [sp.csr_matrix(-v[None, :]), sp.csc_matrix([[1.0]])]]).tocsc()
    # Lflux: m=0 flux dof psi_0(R) (free, Galerkin row) pinned: its row replaced by e_j^T (scaled to ||Lel||_max)
    jf = M * n + ti0
    Lf = Lel.tolil(); Lf[jf, :] = 0; Lf[jf, jf] = abs(Lel).max(); Lflux = Lf.tocsc()
    d = np.sqrt(np.asarray(abs(Lel).max(1).todense()).ravel()); d[d == 0] = 1
    Dr = sp.diags(1 / d); Leq = Dr @ Lel
    dc = np.asarray(abs(Leq).max(0).todense()).ravel(); dc[dc == 0] = 1
    Leq = (Leq @ sp.diags(1 / dc)).tocsc()
    print(f"E={a.E} p={a.p} M={M} n={n} dim={nm*n} nnz={Lel.nnz} build {time.time()-t0:.1f}s")
    # NOTE: an H2-energy (Stokes Gram) normalisation was tried and dropped: the per-m Gram
    # int|Delta_m phi|^2 r dr is numerically singular for |m| >= 3 (the growing harmonic (r/R)^|m|
    # lives on the r=R trace dofs), so it is not a norm on the trace-carrying space.
    LGraw = LG = LGB = None
    back = lambda x: x
    for name, A, gm in [(nm_, A_, g_) for nm_, A_, g_ in (('Lraw', Lraw, 0), ('Lel', Lel, 0), ('Leq', Leq, 0), ('LB', LB, 0), ('Lflux', Lflux, 0), ('LGraw', LGraw, 1), ('LG', LG, 1), ('LGB', LGB, 1)) if nm_ in VARS and A_ is not None]:
        t1 = time.time(); s, Vv, Uu, res = small_sv(A, a.nsv); print(f'   svd {time.time()-t1:.1f}s', flush=True)
        nrmA = small_sv.smax
        vv, uu = (back(Vv[:, 0]), back(Uu[:, 0])) if gm else (Vv[:, 0], Uu[:, 0])
        st = structure(vv, core, M, n); stL = structure(uu, core, M, n)
        print(f"[{name}] smax={nrmA:.3e} sigma={' '.join(f'{x:.3e}' for x in s)} iso={s[1]/s[0]:.2f} res={max(res):.1e}")
        print(f"   right: m-top={st['mtop']} r_peak={st['rpk']:.2f} trace_frac={st['trace']:.2e} far(r>50)={st['far']:.2f}")
        if name in ('Lel', 'Lflux'):
            print(f"   |v_min[flux dof]|={abs(Vv[jf,0]):.3e}  |u_min[flux row]|={abs(Uu[jf,0]):.3e}")
        print(f"   left : m-top={stL['mtop']} trace_frac={stL['trace']:.2e}")
        if a.dump and name == 'Lel':
            np.savez(a.dump, s=s, V=Vv, U=Uu, n=n, M=M, E=a.E, p=a.p, R=a.R)
        if name == 'Lraw':
            print(f"   |u_min.U_D|/|U_D|={abs(np.vdot(Uu[:,0], u))/max(np.linalg.norm(u),1e-300):.2e}  "
                  f"|v_min.V_D|/|V_D|={abs(np.vdot(Vv[:,0].conj(), v))/np.linalg.norm(v):.2e}")
    print(f"total {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
