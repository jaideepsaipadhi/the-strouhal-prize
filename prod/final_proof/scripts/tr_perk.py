"""tr_perk.py M k1,k2,...  -- per-harmonic core inverse norms about the REAL orbit (time-mean linearisation).

For each k: J_k = fast_block(k,k) (= gal_jac.block(k,k): Oseen about the real time-mean flow c_0 + base, full m
coupling, the r = 100 closure rows exactly as in the Newton Jacobian; k = 0 incl. the drag border).  Norms:
  L2  : sup |u|_{L2(1<r<100)} / |f|_{L2}   (f momentum data in the PDE rows, dual norm via the test Gram; trace rows 0)
  WS  : sup_nodes W|u|  /  sup_nodes W^2|G|  with f = div G  (12/07's k = 0 pair; componentwise sup, see 129 sec.1)
        estimated by Hager/Higham power iteration for the inf-norm (a certified LOWER bound of the discrete norm;
        several starts; exact for the attained row).
Writes tr_perk_M<M>.json and prints a log line per k.
"""
import sys, json, time, numpy as np, scipy.linalg as sl
from scipy.sparse.linalg import LinearOperator, svds
import tr_common as T

M = int(sys.argv[1])
ks = [int(v) for v in sys.argv[2].split(",")]
K = max(max(ks), 2)
core, c, Om, size = T.load(M, K)
n, nm = core.n, 2 * M + 1
N = n * nm
I = T.pde_rows(core)
Su, SA = T.grams(core)
Su_bd = T.blockdiag(Su)
keep = np.setdiff1d(np.arange(n), np.asarray(core.basis.trace_idx)[:2])
# SA lives on the pde-row index set; I enumerates (m, keep) in m-major order, same as blockdiag(SA)
SA_bd = T.blockdiag(SA)
F = T.FluxOps(core, weighted=True)
F1 = T.FluxOps(core, weighted=False)
out = {"size": size, "Omega": Om, "N": N, "rows_pde": len(I), "k": {}}
print("[tr_perk] %s N=%d pde rows=%d Om=%.10f" % (size, N, len(I), Om), flush=True)


def hager_inf(Kop, KHop, nin, nout, starts=4, it=6, seed=0):
    """Lower bound for ||K||_inf = max_i sum_j |K_ij| via Hager on K^H (1-norm)."""
    rng = np.random.default_rng(seed)
    best = 0.0
    for s in range(starts):
        x = np.ones(nout) / nout if s == 0 else np.abs(rng.standard_normal(nout)); x /= x.sum()
        for _ in range(it):
            y = KHop(x)                                   # K^H x, length nin
            est = np.abs(y).sum()
            best = max(best, est)
            xi = np.where(np.abs(y) > 0, y / np.maximum(np.abs(y), 1e-300), 1.0)
            z = Kop(xi)                                   # (K^H)^H xi = K xi, length nout
            j = int(np.argmax(np.abs(z)))
            if np.abs(z[j]) <= np.real(np.vdot(z, x)) + 1e-14 * est:
                break
            x = np.zeros(nout); x[j] = 1.0
        # exact row sum of the best row found
    return best


for k in ks:
    t0 = time.time()
    J = T.fast_block(core, c, Om, k, k)
    ta = time.time() - t0
    lu = sl.lu_factor(J, overwrite_a=True, check_finite=False)
    del J
    tl = time.time() - t0 - ta

    def sol(b):
        return sl.lu_solve(lu, b, check_finite=False)

    def solH(b):
        return sl.lu_solve(lu, b, trans=2, check_finite=False)

    def mv(g):
        g = np.ravel(g); b = np.zeros(N, complex); b[I] = SA_bd @ g
        return Su_bd @ sol(b)

    def rmv(y):
        z = solH(Su_bd.conj().T @ np.ravel(y))
        return SA_bd.conj().T @ z[I]

    sgn = -1.0 * (-1.0) ** k                               # Fix(S), parity -1: c[k,-m] = -(-1)^k c[k,m]

    def PS(v):
        v = np.ravel(v); V = v.reshape(nm, n)
        return (0.5 * (V + sgn * V[::-1])).ravel()
    PSI = np.zeros(N, bool); PSI[I] = True

    def PSrows(g):                                         # P_S on data given on the pde rows (row set is m-symmetric)
        b = np.zeros(N, complex); b[I] = np.ravel(g); return PS(b)[I]
    res = {}
    for tag, proj in (("L2", False), ("L2S", True)):
        def mv(g, proj=proj):
            g = np.ravel(g)
            if proj: g = PSrows(SA_bd @ g); b = np.zeros(N, complex); b[I] = g
            else: b = np.zeros(N, complex); b[I] = SA_bd @ g
            return Su_bd @ sol(b)

        def rmv(y, proj=proj):
            z = solH(Su_bd.conj().T @ np.ravel(y))[I]
            if proj: z = PSrows(z)
            return SA_bd.conj().T @ z
        op = LinearOperator((N, len(I)), matvec=mv, rmatvec=rmv, dtype=complex)
        res[tag] = float(svds(op, k=1, which="LM", return_singular_vectors=False, tol=1e-6, maxiter=400)[0])
    for tag, FF, proj in (("WS", F, False), ("WSS", F, True), ("SS", F1, True)):
        nin = 4 * len(FF.r) * FF.Nth
        nout = 2 * len(FF.r) * FF.Nth

        def Kop(g, FF=FF, proj=proj):
            b = FF.P(g); bb = np.zeros(N, complex); bb[I] = b[I]
            if proj: bb = PS(bb)
            return FF.S(sol(bb))

        def KHop(y, FF=FF, proj=proj):
            z = solH(FF.SH(y)); zz = np.zeros(N, complex); zz[I] = z[I]
            if proj: zz = PS(zz)
            return FF.PH(zz)
        res[tag] = float(hager_inf(Kop, KHop, nin, nout))
    L2 = res["L2"]
    res["t_assemble"], res["t_lu"], res["t_total"] = ta, tl, time.time() - t0
    out["k"][k] = res
    print("[tr_perk] M=%d k=%2d  L2 %.4e L2|FixS %.4e | WS %.4e WS|FixS %.4e | unweighted sup|FixS %.4e  (%.0fs)"
          % (M, k, res["L2"], res["L2S"], res["WS"], res["WSS"], res["SS"], res["t_total"]), flush=True)
    json.dump(out, open("tr_perk_M%d_k%s.json" % (M, sys.argv[2].replace(",", "-")), "w"), indent=1)
