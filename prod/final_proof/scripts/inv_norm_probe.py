"""inv_norm_probe.py (204) -- DIRECT inverse-norm probe of the DtN-closed, (Omega, phase)-bordered Galerkin Jacobian
J = DF_G(xbar) of gal_core/gal_jac, in the 140 norms:
   X = ||zeta||_{L2(r dr dth), sum_k}  (Gram GX of trr_core.grams, k=0 weight r^{-2a})  + wOm |dOmega|^2
   Y = Riesz norm of the Galerkin rows on the kept (non-trace) test functions (Gram GY)   + wT |trace rows|^2 + |phase|^2
beta := ||J^{-1}||_{Y->X}.   IND only (float, Krylov/Ritz => LOWER bound on beta; `dense` mode exact sigma_max for small n).

Modes (env PROBE_MODE):
  ritz  (default)  inverse-iteration Krylov space  B = span{b0, J^-1 b0, J^-2 b0, ...} (NB random starts),
                   beta_lb = sigma_max( W_X J^{-1} W_Y^{-1} restricted to B )  (Rayleigh-Ritz, monotone in nit).
  step             gamma = ||J^{-1} r||_X / ||r||_Y for r = rows of a residual file (RHS_NPZ, key 'r' packed) or the
                   Galerkin residual of xbar itself: the DIRECT Y0 of the in-space part (no beta factor).
  dense            assemble J column by column (n <= DENSE_MAX), exact sigma_max (validates ritz on small sizes).
Solves: right-preconditioned gal_newton.gmres_defl with gal_pc.make_pc (GAL_PC_MODE / GAL_PC_BM as for Newton), rtol PROBE_RTOL.

usage:  [PROBE_MODE=ritz PROBE_NIT=12 PROBE_NB=3 PROBE_A=0.5 PROBE_WT=1 PROBE_RTOL=1e-9] \
        python3 inv_norm_probe.py x.npz SIZE [out.json]
smoke:  SMOKE_FROM=/root/cyl/dnsval/pol_k8.npz SMOKE_SRC=16,10,48,8 python3 inv_norm_probe.py - 8,6,6,1   (prolonged, not a root)
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "gal"))
import numpy as np

def psd_chol(g, rel=1e-13):
    """Cholesky with eigen-floor fallback (Gram may be numerically semidefinite). Reports clipped count."""
    import numpy as _np
    g = 0.5 * (g + g.conj().T)
    try:
        return _np.linalg.cholesky(g)
    except _np.linalg.LinAlgError:
        w, V = _np.linalg.eigh(g); fl = rel * max(w.max(), 1e-300); nclip = int((w < fl).sum())
        print(f"[psd_chol] clipped {nclip}/{len(w)} eigenvalues (min {w.min():.3e}, floor {fl:.3e})", flush=True)
        L = V * _np.sqrt(_np.maximum(w, fl))
        q, r = _np.linalg.qr(L.conj().T); d = _np.sign(_np.diag(r).real); d[d == 0] = 1
        return (r * d[:, None]).conj().T
import gal_core as gc, gal_fourier as gf, gal_jac as gj, gal_bc, gal_newton as gn
from trr_core import grams

E = os.environ.get
MODE, NIT, NB = E("PROBE_MODE", "ritz"), int(E("PROBE_NIT", "12")), int(E("PROBE_NB", "3"))
A_W, WT, WOM = float(E("PROBE_A", "0.5")), float(E("PROBE_WT", "1.0")), float(E("PROBE_WOM", "1.0"))
RTOL = float(E("PROBE_RTOL", "1e-9"))
gc.set_re(float(E("GAL_RE", "65")))

src, size = sys.argv[1], gc.size_str(sys.argv[2])
out = sys.argv[3] if len(sys.argv) > 3 else None
if src == "-":                                            # smoke: prolong a converged orbit to a tiny size
    d = np.load(E("SMOKE_FROM"), allow_pickle=True)
    x = gn.prolong_gal(d["x"], E("SMOKE_SRC"), size); meta = {}
else:
    d = np.load(src, allow_pickle=True); x = d["x"]
    meta = json.loads(str(d["meta"])) if "meta" in d.files else {}
    if len(x) != gc.x_len(size):
        x = gn.prolong_gal(x, gc.size_str(meta["size"]), size)
gal_bc.set_dtn_anchor(meta.get("dtn_anchor", float(gal_bc.dtn_anchor(float(x[-1])))))
core = gc._core_for(size); K, M, n = core.K, core.M, core.n
xref = d["xref"] if ("xref" in getattr(d, "files", []) and len(d["xref"]) == len(x)) else x
gc.set_phase_ref(size, gc.unpack_x(xref, size)[0])

# ---------------------------------------------------------------- norms (whitening maps)
GX, GY = grams(core, 0.0)
GX0, GY0 = grams(core, A_W)                              # k = 0 weighted (140: X0 = ||r^-a zeta||, Y0 = ||r^a f||)
ti = np.asarray(core.basis.trace_idx); keep = np.setdiff1d(np.arange(n), ti)
chol = lambda g: psd_chol(0.5 * (g + g.conj().T))
LX = [[chol(G[mi]) for mi in range(2 * M + 1)] for G in (GX, GX0)]
LY = [[chol(G[mi][np.ix_(keep, keep)]) for mi in range(2 * M + 1)] for G in (GY, GY0)]
wk = lambda k: 1 if k == 0 else 0

def wX(v):
    """packed state increment -> whitened complex vector, |wX(v)| = ||v||_X."""
    c = gf.unpack(np.asarray(v[:-1]).reshape(-1, n), K, M, -1); o = []
    for kk in range(-K, K + 1):
        for mi in range(2 * M + 1):
            o.append(LX[wk(kk)][mi].conj().T @ c[K + kk, mi])
    o.append(np.array([np.sqrt(WOM) * v[-1]])); o = np.concatenate(o); return np.concatenate([o.real, o.imag])

def wY(b):
    """packed rows -> whitened vector, |wY(b)| = ||b||_Y (Riesz on kept rows, wT on trace rows, phase)."""
    R = gf.unpack(np.asarray(b[:-1]).reshape(-1, n), K, M, -1); o = []
    for kk in range(-K, K + 1):
        for mi in range(2 * M + 1):
            o.append(np.linalg.solve(LY[wk(kk)][mi], R[K + kk, mi, keep]))
            o.append(np.sqrt(WT) * R[K + kk, mi, ti])
    o.append(np.array([b[-1]])); o = np.concatenate(o); return np.concatenate([o.real, o.imag])  # realified

Jv = lambda v: gj.jac_action(x, v, size)
t0 = time.time()
if os.environ.get("GAL_PC", "") == "none":
    P = None
else:
    import gal_pc
    P = gal_pc.make_pc(x, size)
print(f"[probe] size={size} N={len(x)} pc={getattr(P, 'name', type(P).__name__)} build {time.time()-t0:.0f}s", flush=True)
defl = gn.Deflation(int(E("PROBE_DEFL", "60")))
pa = (lambda v: v) if P is None else P.apply

def solve(b):
    s, its, rel = gn.gmres_defl(lambda z: Jv(pa(z)), b, RTOL, restart=int(E("PROBE_RESTART", "300")),
                                maxiter=int(E("PROBE_MAXIT", "1500")), defl=defl)
    y = pa(s); tr = np.linalg.norm(Jv(y) - b) / np.linalg.norm(b)
    return y, its, tr

def _col(j):
    return Jv(np.eye(1, len(x), j).ravel())

res = dict(size=size, mode=MODE, a=A_W, wT=WT, wOm=WOM, rtol=RTOL, N=len(x))
if MODE == "dense":
    N = len(x)
    if N > int(E("DENSE_MAX", "6000")):
        raise SystemExit(f"dense: N = {N} too large")
    nw = int(E("PROBE_WORKERS", "1"))
    col = lambda j: Jv(np.eye(1, N, j).ravel())
    if nw > 1:                                           # fork: workers inherit x, core, closure caches
        import multiprocessing as mp
        with mp.get_context("fork").Pool(nw) as pool:
            J = np.column_stack(pool.map(_col, range(N), chunksize=64))
    else:
        J = np.column_stack([col(j) for j in range(N)])
    Jinv = np.linalg.inv(J)
    WXm = np.column_stack([wX(e) for e in np.eye(N)]); WYm = np.column_stack([wY(e) for e in np.eye(N)])
    Ly = psd_chol(WYm.T @ WYm); Lx = psd_chol(WXm.T @ WXm)   # real Grams (b real)
    T = Lx.T @ Jinv @ np.linalg.inv(Ly.T)
    sv = np.linalg.svd(T, compute_uv=False)
    res.update(beta=float(sv[0]), top=sv[:6].tolist(), cond_J=float(np.linalg.cond(J)))
elif MODE == "ritz":
    rng = np.random.default_rng(int(E("PROBE_SEED", "1")))
    Bw, Yw, hist, cur = [], [], [], [rng.standard_normal(len(x)) for _ in range(NB)]
    for it in range(NIT):
        nxt = []
        for b in cur:
            b = b / np.linalg.norm(b)
            y, its, tr = solve(b)
            Bw.append(wY(b)); Yw.append(wX(y)); nxt.append(y)
        Q, Rr = np.linalg.qr(np.column_stack(Bw))
        keepc = np.abs(np.diag(Rr)) > 1e-12 * np.abs(Rr[0, 0])
        T = np.column_stack(Yw)[:, keepc] @ np.linalg.pinv(Rr[np.ix_(keepc, keepc)])
        blb = float(np.linalg.svd(T, compute_uv=False)[0])
        hist.append(dict(it=it, dim=int(keepc.sum()), beta_lb=blb, gmres_its=its, true_rel=float(tr),
                         t=round(time.time() - t0)))
        print(json.dumps(hist[-1]), flush=True)
        cur = nxt
    res.update(beta_lb=hist[-1]["beta_lb"], hist=hist)
elif MODE == "step":
    if E("RHS_NPZ"):
        r = np.load(E("RHS_NPZ"))["r"]
    else:
        r = gc.residual(x, size)
    y, its, tr = solve(r)
    ny, nr = float(np.linalg.norm(wY(r))), float(np.linalg.norm(wX(y)))
    res.update(Y_rhs=ny, X_step=nr, gamma=nr / max(ny, 1e-300), packed_rhs=float(np.linalg.norm(r)), gmres_its=its,
               true_rel=float(tr))
res["t"] = round(time.time() - t0)
print(json.dumps({k: v for k, v in res.items() if k != "hist"}), flush=True)
if out:
    json.dump(res, open(out, "w"), indent=1)
