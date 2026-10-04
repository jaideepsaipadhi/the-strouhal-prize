"""bc_svd.py -- doc 123.  Bordered-Jacobian conditioning about a converged gal orbit.

usage: python3 bc_svd.py ORBIT.npz [SIZE] [--out J.json] [--nsv 4]
Computes (ell^2 on the packed Fix(S) coefficient vector [pack(c), Omega]):
  * exact dense J_b (assembly checked vs gal_jac.jac_action), |R(x)|
  * smallest nsv singular values of J_b and of the unbordered A (field block), sigma_max, cond
  * the minimal right singular vector: |k|-energy split, cosines with the translation mode t = d_tau c,
    the Landau amplitude vector a = |k| c_k, and the branch tangent y = dx/dRe (J_b y = -dR/dRe)
  * block-Jacobi splittings  P = blockdiag(core group, per-harmonic |k| groups):  spectral radius and
    ell^2 norm of P^{-1}(J_b - P), per-block inverse norms, for cores {1}(+border), {0,1}, {0,1,2}, {0,1,2,3}
"""
import sys, json, time, argparse
import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla
import bc_lib as B


def smallest_sv(M, nsv):
    lu = sla.lu_factor(M)
    N = M.shape[0]
    op = spla.LinearOperator((N, N), dtype=float,
                             matvec=lambda v: sla.lu_solve(lu, sla.lu_solve(lu, v, trans=1)))
    w, V = spla.eigsh(op, k=nsv, which="LM", tol=1e-10)
    o = np.argsort(-w)
    return 1.0 / np.sqrt(w[o]), V[:, o], lu


def largest_sv(M):
    N = M.shape[0]
    op = spla.LinearOperator((N, N), dtype=float, matvec=lambda v: M.T @ (M @ v))
    w = spla.eigsh(op, k=1, which="LA", tol=1e-8, return_eigenvectors=False)
    return float(np.sqrt(w[0]))


def kenergy(v, kk, K):
    e = {str(k): float(np.sum(v[kk == k] ** 2)) for k in range(K + 1)}
    e["Om"] = float(v[-1] ** 2)
    return e


def cos(a, b):
    return float(abs(a @ b) / (np.linalg.norm(a) * np.linalg.norm(b) + 1e-300))


def blockjac(Jb, idx, luJ, vecs):
    """P = blockdiag(Jb[I_g,I_g]).  Returns rho(P^-1 Off), ||P^-1 Off||_2, per-block ||inv||_2,
    gain = ||P Jb^-1||_2 (= ||(I + Off P^-1)^-1||: the factor the coupling adds on top of the block inverses),
    lam_min = smallest |eig| of P^-1 Jb and cosines of its eigenvector with the named vectors."""
    N = Jb.shape[0]
    lus, ninv = [], []
    for I in idx:
        Bk = Jb[np.ix_(I, I)]
        lu = sla.lu_factor(Bk)
        lus.append(lu)
        w = spla.eigsh(spla.LinearOperator((len(I),) * 2, dtype=float,
                                           matvec=lambda v, lu=lu: sla.lu_solve(lu, sla.lu_solve(lu, v, trans=1))),
                       k=1, which="LA", tol=1e-8, return_eigenvectors=False)
        ninv.append(float(np.sqrt(w[0])))
    Pd = [Jb[np.ix_(I, I)] for I in idx]

    def Pinv(v, trans=False):
        v = np.asarray(v, float).ravel()
        out = np.zeros_like(v)
        for I, lu in zip(idx, lus):
            out[I] = sla.lu_solve(lu, v[I], trans=1 if trans else 0)
        return out

    def Pmul(v, trans=False):
        v = np.asarray(v, float).ravel()
        out = np.zeros_like(v)
        for I, Bk in zip(idx, Pd):
            out[I] = (Bk.T if trans else Bk) @ v[I]
        return out

    def offmul(v, trans=False):
        v = np.asarray(v, float).ravel()
        return ((Jb.T @ v) if trans else (Jb @ v)) - Pmul(v, trans)

    Jinv = lambda v, tr=0: sla.lu_solve(luJ, np.asarray(v, float).ravel(), trans=tr)
    L = lambda f: spla.LinearOperator((N, N), dtype=float, matvec=f)
    v0 = np.ones(N) / np.sqrt(N)
    ev = spla.eigs(L(lambda v: Pinv(offmul(v))), k=3, which="LM", tol=1e-6, v0=v0, return_eigenvectors=False)
    nrm = spla.eigsh(L(lambda v: offmul(Pinv(Pinv(offmul(v)), True), True)), k=1, which="LA", tol=1e-6,
                     v0=v0, return_eigenvectors=False)[0]
    gain = spla.eigsh(L(lambda v: Jinv(Pmul(Pmul(Jinv(v), False), True), 1)), k=1, which="LA", tol=1e-6,
                      v0=v0, return_eigenvectors=False)[0]
    gainL = spla.eigsh(L(lambda v: Pmul(Jinv(Jinv(Pmul(v), 0), 1), True)), k=1, which="LA", tol=1e-6,
                       v0=v0, return_eigenvectors=False)[0]
    mu, W = spla.eigs(L(lambda v: Jinv(Pmul(v))), k=2, which="LM", tol=1e-8, v0=v0)
    o = np.argsort(-np.abs(mu))
    lam = 1.0 / mu[o]
    w = W[:, o[0]]
    w = np.real(w * np.exp(-1j * np.angle(w[np.argmax(np.abs(w))])))
    q = []
    for I in idx:
        def fq(v, I=I):
            z = Pinv(offmul(v)); m = np.zeros_like(z); m[I] = z[I]
            return offmul(Pinv(m, True), True)
        q.append(float(np.sqrt(spla.eigsh(L(fq), k=1, which="LA", tol=1e-6, v0=v0,
                                           return_eigenvectors=False)[0])))
    res = dict(q_rows=q, rho=float(np.max(np.abs(ev))), ev=[repr(complex(e)) for e in ev], norm=float(np.sqrt(nrm)),
               inv_norms=ninv, gain=float(np.sqrt(gain)), gainL=float(np.sqrt(gainL)), lam_min=[repr(complex(l)) for l in lam],
               w_cos={k: cos(w, u) for k, u in vecs.items()})
    return res, w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("orbit"); ap.add_argument("size", nargs="?")
    ap.add_argument("--out"); ap.add_argument("--nsv", type=int, default=4)
    ap.add_argument("--noblock", action="store_true")
    ap.add_argument("--noA", action="store_true", help="skip the unbordered-A check (memory)")
    ap.add_argument("--equil", action="store_true",
                    help="analyse Dr J_b Dc (row- then column-max equilibration, as gal_pc); x-vectors -> x/Dc")
    a = ap.parse_args()
    t0 = time.time()
    x, size, meta = B.load_orbit(a.orbit, a.size)
    B.remember_ref(x, size)
    C = B.gc._core_for(size)
    K = C.K
    R = B.gc.residual(x, size)
    cp = a.orbit.replace(".npz", "_Jb.npz")
    try:
        z = np.load(cp); Jb, kk, mm = z["Jb"], z["kk"], z["mm"]; err = float(z["err"])
    except Exception:
        Jb, kk, mm = B.assemble(x, size)
        err = B.check_assembly(Jb, x, size)
        np.savez(cp, Jb=Jb, kk=kk, mm=mm, err=err)
    N = Jb.shape[0]
    dr = np.ones(N); dc = np.ones(N)
    if a.equil:
        dr = 1.0 / np.maximum(np.abs(Jb).max(axis=1), 1e-300); Jb *= dr[:, None]
        dc = 1.0 / np.maximum(np.abs(Jb).max(axis=0), 1e-300); Jb *= dc[None, :]
    out = dict(equil=bool(a.equil), orbit=a.orbit, size=size, N=N, resid=float(np.linalg.norm(R)), assembly_relerr=err,
               Omega=float(x[-1]), t_assemble=time.time() - t0)
    print(json.dumps(out), flush=True)
    s, V, lu = smallest_sv(Jb, a.nsv)
    smax = largest_sv(Jb)
    if a.noA:
        sA, VA = np.array([np.nan, np.nan]), np.zeros((N - 1, 2))
    else:
        A = Jb[:-1, :-1]
        sA, VA, _ = smallest_sv(A, 2)
        del A
    t = B.translation(x, size) / dc; am = B.amp_vector(x, size) / dc
    y = -sla.lu_solve(lu, dr * B.dR_dRe(x, size))
    v = V[:, 0]
    out.update(sv_min=list(map(float, s)), sv_max=smax, cond=smax / s[0], inv_norm=1.0 / s[0],
               svA_min=list(map(float, sA)), cosA_t=cos(VA[:, 0], t[:-1]),
               vmin_kenergy=kenergy(v, kk, K),
               cos_vmin_t=cos(v, t), cos_vmin_amp=cos(v, am), cos_vmin_dxdRe=cos(v, y),
               dxdRe_norm=float(np.linalg.norm(y)), dxdRe_kenergy=kenergy(y / np.linalg.norm(y), kk, K),
               amp_residual=float(np.linalg.norm(Jb @ am) / np.linalg.norm(am)),
               dxdRe_Om=float(y[-1]),
               cos_v2_t=cos(V[:, 1], t), cos_v2_amp=cos(V[:, 1], am), v2_kenergy=kenergy(V[:, 1], kk, K))
    print(json.dumps({k: out[k] for k in ("sv_min", "sv_max", "cond", "svA_min", "cos_vmin_t", "cos_vmin_amp",
                                          "cos_vmin_dxdRe", "vmin_kenergy")}), flush=True)
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    if not a.noblock:
        blk = {}
        groups = {"per_k": [[k] for k in range(K + 1)],
                  "core01": [[0, 1]] + [[k] for k in range(2, K + 1)],
                  "core012": [[0, 1, 2]] + [[k] for k in range(3, K + 1)]}
        if K >= 4:
            groups["core0123"] = [[0, 1, 2, 3]] + [[k] for k in range(4, K + 1)]
        for name, g in groups.items():
            if len(g) < 2:
                continue
            blk[name], w = blockjac(Jb, B.group_index(kk, g), lu, dict(t=t, amp=am, dxdRe=y, vmin=v))
            blk[name]["w_kenergy"] = kenergy(w / np.linalg.norm(w), kk, K)
            blk[name]["groups"] = g
            print(name, json.dumps(blk[name]), flush=True)
            out["block"] = blk
            if a.out:
                json.dump(out, open(a.out, "w"), indent=1)
        out["block"] = blk
    out["t_total"] = time.time() - t0
    if a.out:
        json.dump(out, open(a.out, "w"), indent=1)
    print("done", out["t_total"], flush=True)


if __name__ == "__main__":
    main()
