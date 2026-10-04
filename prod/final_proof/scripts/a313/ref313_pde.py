"""313 (a) REFERENCE: k = 0 DtN for band-limited data by a direct PDE solve, independent of the Bessel closed form.

Solve (nu Delta - d_x) om = 0 on the annulus R < r < R + L, Fourier |m| <= Mref (om_{+-(Mref+1)} = 0), Chebyshev in r
(Nr + 1 Gauss-Lobatto points, both ends Dirichlet):  om_m(R) = delta_{m m'} for |m'| <= M,  om_m(R + L) = 0.
In m-space (U = e_1;  -d_x om = -cos om_r + (sin/r) om_th):
   nu (om_m'' + om_m'/r - m^2 om_m/r^2) - (om'_{m-1} + om'_{m+1})/2 + ((m-1) om_{m-1} - (m+1) om_{m+1})/(2r) = 0.
Block-tridiagonal in m (blocks Nr-1), solved by block LU (Thomas) with all 2M+1 data columns at once.
Reference DtN column m':  Xref[m, m'] = om_m'(R), |m| <= M.  The outer Dirichlet edge is an outflow/characteristic edge;
its influence is checked by varying L (and Nr, Mref): the reported reference error is the spread over those variations.
usage: python3 ref313_pde.py M R [Re=65] [--L=3,6] [--Nr=48,64] [--Mref=512,768] [--table=FILE]
"""
import sys, os, time, json
import numpy as np


def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N)
    c = np.hstack([2, np.ones(N - 1), 2]) * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T
    dX = X - X.T
    D = np.outer(c, 1 / c) / (dX + np.eye(N + 1))
    D -= np.diag(D.sum(1))
    return D, x


def ref_dtn(M, R, Re=65.0, L=3.0, Nr=48, Mref=512):
    nu = 2.0 / Re
    D, x = cheb(Nr)
    r = R + L * (1 - x) / 2                     # r[0] = R, r[Nr] = R + L
    D1 = -(2.0 / L) * D
    D2 = D1 @ D1
    ir = 1.0 / r
    I_ = slice(1, Nr)                           # interior rows / unknowns
    nb = Nr - 1
    ms = np.arange(-Mref, Mref + 1)
    nm = len(ms)
    ncol = 2 * M + 1
    # full-column blocks (rows interior, columns all Nr+1 points)
    def diag_blk(m):
        return nu * (D2 + ir[:, None] * D1 - (m * m) * np.diag(ir ** 2))[I_, :]

    def lo_blk(m):   # coefficient of om_{m-1}
        return (-0.5 * D1 + np.diag(0.5 * (m - 1) * ir))[I_, :]

    def up_blk(m):   # coefficient of om_{m+1}
        return (-0.5 * D1 - np.diag(0.5 * (m + 1) * ir))[I_, :]

    # boundary data: om_m(R) = delta_{m m'} -> value at column index 0 of block m; outer value 0
    def bdry(mm):
        b = np.zeros((1, ncol))
        if abs(mm) <= M:
            b[0, M + mm] = 1.0
        return b
    # Thomas: unknown u_i (nb x ncol) for i = 0..nm-1;  L_i u_{i-1} + A_i u_i + U_i u_{i+1} = f_i
    Cp = [None] * nm
    Fp = [None] * nm
    prevC = None
    prevF = None
    for i, m in enumerate(ms):
        A = diag_blk(m)
        f = -A[:, [0]] @ bdry(m)
        Lb = lo_blk(m)
        Ub = up_blk(m)
        if i > 0:
            f = f - Lb[:, [0]] @ bdry(m - 1)
        if i < nm - 1:
            f = f - Ub[:, [0]] @ bdry(m + 1)
        Ai = A[:, I_]
        if i > 0:
            Li = Lb[:, I_]
            Ai = Ai - Li @ prevC
            f = f - Li @ prevF
        lu = np.linalg.inv(Ai)
        Cp[i] = lu @ Ub[:, I_] if i < nm - 1 else None
        Fp[i] = lu @ f
        prevC, prevF = Cp[i], Fp[i]
    U = [None] * nm
    U[-1] = Fp[-1]
    for i in range(nm - 2, -1, -1):
        U[i] = Fp[i] - Cp[i] @ U[i + 1]
    X = np.zeros((ncol, ncol))
    Xall = np.zeros((nm, ncol))                 # om_r(R) on ALL |m| <= Mref (rows), for the out-of-band coupling
    for i, mm in enumerate(ms):
        full = np.zeros((Nr + 1, ncol))
        full[0] = bdry(mm)[0]
        full[I_] = U[i]
        Xall[i] = D1[0] @ full
        if abs(mm) <= M:
            X[M + mm] = Xall[i]
    ref_dtn.Xall = Xall
    # residual check of the assembled system (relative)
    res = 0.0
    for i, m in enumerate(ms[1:-1], start=1):
        def full_of(j, mmm):
            F = np.zeros((Nr + 1, ncol)); F[0] = bdry(mmm)[0]; F[I_] = U[j]; return F
        rr = diag_blk(m) @ full_of(i, m) + lo_blk(m) @ full_of(i - 1, m - 1) + up_blk(m) @ full_of(i + 1, m + 1)
        res = max(res, np.abs(rr).max())
    return X, res


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--"))
    M, R = int(args[0]), float(args[1])
    Re = float(args[2]) if len(args) > 2 else 65.0
    Ls = [float(v) for v in opts.get("L", "3,6").split(",")]
    Nrs = [int(v) for v in opts.get("Nr", "48,64").split(",")]
    Mrefs = [int(v) for v in opts.get("Mref", "512,768").split(",")]
    tab = opts.get("table")
    Xt = None
    if tab:
        d = np.load(tab, allow_pickle=True)
        Xt, Xr = d["X"], d["Xrad"]
        print("[313 ref] table %s  meta %s" % (tab, str(d["meta"])[:200]), flush=True)
    refs = {}
    for L in Ls:
        for Nr in Nrs:
            for Mr in Mrefs:
                t = time.time()
                X, res = ref_dtn(M, R, Re, L, Nr, Mr)
                refs[(L, Nr, Mr)] = X
                line = "[313 ref] M=%d R=%g L=%g Nr=%d Mref=%d  |X|max %.5g  residual %.2e  [%.1fs]" % (
                    M, R, L, Nr, Mr, np.abs(X).max(), res, time.time() - t)
                if Xt is not None:
                    d = np.abs(X - Xt)
                    line += "  max|Xref - Xtab| = %.3e (rel to max|X| %.3e; per-column rel max %.3e)" % (
                        d.max(), d.max() / np.abs(Xt).max(), (d.max(0) / np.abs(Xt).max(0)).max())
                print(line, flush=True)
    keys = list(refs)
    spread = max(np.abs(refs[a] - refs[b]).max() for a in keys for b in keys) if len(keys) > 1 else float("nan")
    print("[313 ref] reference self-spread over (L, Nr, Mref) variations: %.3e" % spread, flush=True)
