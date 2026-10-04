"""gal_newton_ext.py -- opt-in extensions to gal_newton (v61; every feature OFF unless its env flag is set).

GAL_OMEGA_COL=1   Omega column of the Newton Jacobian taken from a central FD of the FULL residual in Omega:
                  J v = J_field(x) [v_c, 0] + v_Om * (F(x + h e_Om) - F(x - h e_Om)) / (2h),  h = GAL_OMEGA_COL_H
                  (default 1e-6) * max(|Om|, 1).  Anchor handling: F is evaluated exactly as the residual is
                  (same frozen gal_bc anchor, if any), so the column is dF/dOm of the F Newton actually drives
                  to zero.  Cost: 2 residual evaluations per Newton iterate (cached on x).
GAL_DEFL_SAVE=p   after every GMRES solve, write the recycled deflation space (Z, Y + meta n, size, Omega, Re,
                  it) atomically to p (.npz).
GAL_DEFL_LOAD=p   at the start of newton_krylov, load Z from p if n and size match; Y = (J P) Z is RECOMPUTED
                  with the current Jacobian and the freshly built PC (k matvecs) unless GAL_DEFL_STALE_Y=1.
"""
import os, json
import numpy as np


def omega_col_on():
    return os.environ.get("GAL_OMEGA_COL", "0") not in ("", "0")


def wrap_jac_omega_col(residual, jac, log=print):
    """Return jac'(x, v) with the Omega column replaced by the FD of residual in x[-1]."""
    hrel = float(os.environ.get("GAL_OMEGA_COL_H", "1e-6"))
    cache = {"x": None, "u": None}

    def u_of(x):
        if cache["x"] is None or cache["x"].shape != x.shape or not np.array_equal(cache["x"], x):
            h = hrel * max(abs(float(x[-1])), 1.0)
            xp = np.array(x, dtype=float); xm = xp.copy()
            xp[-1] += h; xm[-1] -= h
            cache["u"] = (residual(xp) - residual(xm)) / (2 * h)
            cache["x"] = np.array(x, copy=True)
        return cache["u"]

    def jac2(x, v):
        v = np.asarray(v)
        vo = float(v[-1])
        vf = v.copy(); vf[-1] = 0.0
        out = jac(x, vf)
        if vo != 0.0:
            out = out + vo * u_of(x)
        return out
    log("[gal_newton] GAL_OMEGA_COL=1: Omega column = central FD of the full residual in Omega "
        f"(h = {hrel:g} max(|Om|,1))")
    jac2.omega_col = u_of
    return jac2


def defl_save(path, defl, n, meta, x):
    if not path or defl is None or defl.Z is None:
        return False
    tmp = "%s.%d.tmp.npz" % (path, os.getpid())
    m = dict(n=int(n), k=int(defl.k), size=meta.get("size_spec"), Re=meta.get("Re"), Omega=float(x[-1]),
             it=meta.get("it"))
    np.savez(tmp, Z=defl.Z, Y=defl.Y, meta=json.dumps(m, default=float))
    os.replace(tmp, path)
    return True


def defl_load(path, defl, n, meta, AP, log=print):
    """Fill defl from path; returns number of vectors loaded (0 if absent / mismatched)."""
    if not path or not os.path.exists(path) or defl.kmax <= 0:
        return 0
    try:
        with np.load(path, allow_pickle=False) as z:
            Z, Y, m = z["Z"].copy(), z["Y"].copy(), json.loads(str(z["meta"]))
    except Exception as e:
        log(f"[gal_newton] GAL_DEFL_LOAD {path}: unreadable ({type(e).__name__}: {e}); ignored")
        return 0
    if int(m.get("n", -1)) != n or Z.shape[0] != n or (meta.get("size_spec") and m.get("size")
                                                      and m["size"] != meta.get("size_spec")):
        log(f"[gal_newton] GAL_DEFL_LOAD {path}: n/size mismatch ({m.get('n')}/{m.get('size')} vs "
            f"{n}/{meta.get('size_spec')}); ignored")
        return 0
    Z = Z[:, :defl.kmax]
    Q, R = np.linalg.qr(Z)                               # re-orthonormalise (cheap, guards float drift)
    ok = np.abs(np.diag(R)) > 1e-10 * np.abs(R[0, 0])
    Z = Q[:, ok]
    if os.environ.get("GAL_DEFL_STALE_Y", "0") not in ("", "0") and Y.shape == Z.shape and ok.all():
        Y = Y[:, :Z.shape[1]] @ np.linalg.inv(R[:Z.shape[1], :Z.shape[1]])
    else:
        Y = np.column_stack([AP(Z[:, i]) for i in range(Z.shape[1])])    # exact for the current (J, P)
    T = Z.T @ Y
    if not np.all(np.isfinite(T)) or np.linalg.cond(T) > 1e12:
        log(f"[gal_newton] GAL_DEFL_LOAD {path}: T ill-conditioned (cond {np.linalg.cond(T):.1e}); ignored")
        return 0
    defl.Z, defl.Y, defl.Ti = Z, Y, np.linalg.inv(T)
    log(f"[gal_newton] GAL_DEFL_LOAD {path}: {Z.shape[1]} deflation vectors loaded (saved at Om={m.get('Omega')}, "
        f"it={m.get('it')}; Y {'stale' if os.environ.get('GAL_DEFL_STALE_Y', '0') not in ('', '0') else 'recomputed'})")
    return Z.shape[1]
