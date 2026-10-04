"""rs_schur.py (157) -- radial split of the bordered coupled core k in {-2..2} about pol_k16, stage-1 radial basis 16,10
(M-section, Dirichlet edge at r = 100 as in 140).  Split at a mesh vertex r_s:
   n = dofs supported in r < r_s,   G = the 3 vertex dofs at r_s (psi, psi', psi'') per (k, m)  + the (Omega, phase) border,
   f = dofs supported in r > r_s (trace dofs at r = 100 removed).
Far reference J^R_ff (exterior-type, Galerkin proxy):  R1 = time-mean transport only (q = k - k' = 0: k-diagonal, the 111/113
reference per k);  R2 = q in {0, +-1} (k-TRIDIAGONAL: mean + u_1-harmonic transport).  Near block is exact and m-dense.
Reports (X/Y = the 140 norms, grams restricted to the sub-space; border weight 1):
  C      = ||J^{-1}||                      full bordered core (reference value, = 140's 'coupled' number)
  Cn     = ||J_nn^{-1}||                   near core, homogeneous Dirichlet at r_s
  df_R   = ||(J^R_ff)^{-1} (J_ff - J^R_ff)||_X_f        far Neumann ratio
  rho_R  = ||J_R^{-1} (J - J_R)||_X        global split Neumann ratio  (J_R = J with ff replaced)  <1 => split certifiable
  CR     = ||J_R^{-1}||
  S      : Schur complement on G, exact and with R;  nG, ||S^{-1}||_2, ||S||_2 (coefficient l2), sig_S = ||S_R^{-1}(S - S_R)||_2
Usage: OMP_NUM_THREADS=2 python3 rs_schur.py M [r_s list]    e.g. rs_schur.py 6 3.176,5.649,10.041,17.842,31.695
"""
import os, sys, time, json
os.environ.setdefault("OMP_NUM_THREADS", "2")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, "gal"))
import numpy as np, scipy.linalg as sla, scipy.sparse.linalg as spla
import trr_core as T
import gal_jac as gj

KS = [-2, -1, 0, 1, 2]


def classify(b, rs):
    """per radial dof j: 0 near, 1 interface, 2 far, -1 trace."""
    nodes = np.asarray(b.nodes)
    vs = int(np.argmin(abs(nodes - rs)))
    cls = np.full(b.n, 2)
    for (v, q), j in b.vertex_idx.items():
        cls[j] = 0 if v < vs else (1 if v == vs else 2)
    for j in range(b.n):
        if all(j != jj for jj in b.vertex_idx.values()):
            cls[j] = 0 if b.elem_of(j) < vs else 2
    cls[np.asarray(b.trace_idx)] = -1
    return cls, float(nodes[vs])


def svmax(mv, rmv, N):
    op = spla.LinearOperator((N, N), matvec=mv, rmatvec=rmv, dtype=complex)
    return float(spla.svds(op, k=1, which="LM", tol=1e-4, return_singular_vectors=False)[0])


def chol_sub(G, idx_blocks):
    """block-diag Cholesky of G[m] restricted to index subsets; returns list of (L, size) per (k,m) block."""
    out = []
    for G_m, sub in idx_blocks:
        g = G_m[np.ix_(sub, sub)]
        out.append(np.linalg.cholesky(0.5 * (g + g.conj().T)))
    return out


class BD:
    """block-diagonal L over consecutive segments (plus trailing identity for border)."""
    def __init__(self, Ls, extra=0):
        self.Ls, self.extra = Ls, extra
        self.off = np.cumsum([0] + [L.shape[0] for L in Ls]); self.N = self.off[-1] + extra

    def mul(self, v, herm=False, inv=False):
        o = np.empty(self.N, complex)
        for i, L in enumerate(self.Ls):
            s = slice(self.off[i], self.off[i + 1])
            A = L.conj().T if herm else L
            o[s] = sla.solve_triangular(A, v[s], lower=not herm) if inv else A @ v[s]
        o[self.off[-1]:] = v[self.off[-1]:]
        return o


def main(M, rs_list):
    t00 = time.time()
    core, c, Om, _ = T.load(M, 16)
    n, nm = core.n, 2 * core.M + 1
    ti = np.asarray(core.basis.trace_idx)
    keep = np.setdiff1d(np.arange(n), ti); nk = len(keep)
    sel = np.concatenate([b * n + keep for b in range(nm)])
    nb = nm * nk; NB = len(KS) * nb; N = NB + 1
    # --- assemble bordered J, and the q-label of every (row-block, col-block)
    J = np.zeros((N, N), complex)
    for i, k in enumerate(KS):
        for j, kp in enumerate(KS):
            J[i * nb:(i + 1) * nb, j * nb:(j + 1) * nb] = T.block(core, c, Om, k, kp)[np.ix_(sel, sel)]
    dom = gj._domega(core, c, Om=Om)
    J[:NB, NB] = np.concatenate([dom[core.K + k].reshape(nm, n)[:, keep].ravel() for k in KS])
    t = np.concatenate([(1j * k * c[core.K + k])[:, keep].ravel() for k in KS]); t /= np.linalg.norm(t)
    J[NB, :NB] = t.conj()
    kidx = np.repeat(np.arange(len(KS)), nb)
    print(json.dumps(dict(M=M, N=N, t_assemble=round(time.time() - t00, 1))), flush=True)
    GX, GY = T.grams(core, 0.0)
    jpos = np.tile(keep, len(KS) * nm)                     # radial dof of each unknown
    mpos = np.tile(np.repeat(np.arange(nm), nk), len(KS))
    # full-space norms
    LXf = BD([np.linalg.cholesky(0.5 * (GX[m][np.ix_(keep, keep)] + GX[m][np.ix_(keep, keep)].conj().T)) for _ in KS for m in range(nm)], 1)
    LYf = BD([np.linalg.cholesky(0.5 * (GY[m][np.ix_(keep, keep)] + GY[m][np.ix_(keep, keep)].conj().T)) for _ in KS for m in range(nm)], 1)
    lu = sla.lu_factor(J, check_finite=False)
    Cfull = svmax(lambda v: LXf.mul(sla.lu_solve(lu, LYf.mul(v)), herm=True),
                  lambda w: LYf.mul(sla.lu_solve(lu, LXf.mul(w), trans=2), herm=True), N)
    del lu
    print(json.dumps(dict(M=M, C_full=Cfull)), flush=True)
    res = []
    for rs in rs_list:
        cls, rsv = classify(core.basis, rs)
        cu = np.append(cls[jpos], 1)                           # border -> interface
        In, Ig, If = (np.nonzero(cu == z)[0] for z in (0, 1, 2))
        rec = dict(M=M, r_s=round(rsv, 3), n_near=len(In), n_G=len(Ig), n_far=len(If), C_full=Cfull)

        def sub_BD(G, I, extra):
            Ls = []
            for kk in range(len(KS)):
                for m in range(nm):
                    s = I[(I < NB) & (kidx[np.minimum(I, NB - 1)] == kk) & (mpos[np.minimum(I, NB - 1)] == m)]
                    if len(s):
                        jj = jpos[s]
                        g = G[m][np.ix_(jj, jj)]
                        Ls.append(np.linalg.cholesky(0.5 * (g + g.conj().T)))
            return BD(Ls, extra)
        # I is ordered (k, m, j) already, matching sub_BD's segment order
        # near core
        Jnn = J[np.ix_(In, In)]
        LXn, LYn = sub_BD(GX, In, 0), sub_BD(GY, In, 0)
        lun = sla.lu_factor(Jnn, check_finite=False)
        rec["Cn"] = svmax(lambda v: LXn.mul(sla.lu_solve(lun, LYn.mul(v)), herm=True),
                          lambda w: LYn.mul(sla.lu_solve(lun, LXn.mul(w), trans=2), herm=True), len(In))
        JnG = sla.lu_solve(lun, J[np.ix_(In, Ig)]); del Jnn
        S_near = J[np.ix_(Ig, Ig)] - J[np.ix_(Ig, In)] @ JnG
        del lun, JnG
        Jff = J[np.ix_(If, If)]
        LXF, LYF = sub_BD(GX, If, 0), sub_BD(GY, If, 0)
        luf = sla.lu_factor(Jff, check_finite=False)
        S = S_near - J[np.ix_(Ig, If)] @ sla.lu_solve(luf, J[np.ix_(If, Ig)])
        rec["Cf"] = svmax(lambda v: LXF.mul(sla.lu_solve(luf, LYF.mul(v)), herm=True),
                          lambda w: LYF.mul(sla.lu_solve(luf, LXF.mul(w), trans=2), herm=True), len(If))
        del luf
        sv = np.linalg.svd(S, compute_uv=False)
        rec.update(S_norm=float(sv[0]), S_inv=float(1 / sv[-1]), S_cond=float(sv[0] / sv[-1]))
        kf = kidx[If]
        for lab, qmax in (("R1", 0), ("R2", 1)):
            mask = abs(kf[:, None] - kf[None, :]) <= qmax
            JR = np.where(mask, Jff, 0)
            dJ = Jff - JR
            lur = sla.lu_factor(JR, check_finite=False)
            rec["df_" + lab] = svmax(lambda v: LXF.mul(sla.lu_solve(lur, dJ @ LXF.mul(v, herm=True, inv=True)), herm=True),
                                     lambda w: LXF.mul(dJ.conj().T @ sla.lu_solve(lur, LXF.mul(w), trans=2), inv=True),
                                     len(If))
            SR = S_near - J[np.ix_(Ig, If)] @ sla.lu_solve(lur, J[np.ix_(If, Ig)])
            del lur
            svr = np.linalg.svd(SR, compute_uv=False)
            rec["S_inv_" + lab] = float(1 / svr[-1])
            rec["sig_S_" + lab] = float(np.linalg.norm(np.linalg.solve(SR, S - SR), 2))
            # global: J_R = J with ff replaced;  rho = ||J_R^{-1}(J - J_R)||_X, C_R = ||J_R^{-1}||
            JRg = J.copy(); JRg[np.ix_(If, If)] = JR
            DG = np.zeros_like(J); DG[np.ix_(If, If)] = dJ
            lug = sla.lu_factor(JRg, overwrite_a=True, check_finite=False); del JRg
            rec["rho_" + lab] = svmax(lambda v: LXf.mul(sla.lu_solve(lug, DG @ LXf.mul(v, herm=True, inv=True)), herm=True),
                                      lambda w: LXf.mul(DG.conj().T @ sla.lu_solve(lug, LXf.mul(w), trans=2), inv=True), N)
            rec["C_" + lab] = svmax(lambda v: LXf.mul(sla.lu_solve(lug, LYf.mul(v)), herm=True),
                                    lambda w: LYf.mul(sla.lu_solve(lug, LXf.mul(w), trans=2), herm=True), N)
            del lug, DG, JR, dJ
        del Jff
        rec["t"] = round(time.time() - t00, 1)
        print(json.dumps(rec), flush=True)
        res.append(rec)
    return res


if __name__ == "__main__":
    M = int(sys.argv[1])
    rs = [float(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [3.176, 5.649, 10.041, 17.842, 31.695]
    main(M, rs)
