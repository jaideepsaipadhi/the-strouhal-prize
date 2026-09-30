"""gal_bc_k1patch.py -- wraps gal_bc.Closure with the deficit-coupled k = +-1 exterior operator (doc 224).
gal_bc.py itself is NOT modified.  apply() monkeypatches, in the imported gal_bc module:
  Closure.rows_from_omega(k, ...)  : row B  -= R * dB_k om           (|k| in KSET)
  Closure.rows(k, ...)             : row A  -= S_k om                 (|k| in KSET; exterior-vorticity source)
  Closure.dense_blocks(k, ...)     : A[d]   -= S_k diag(a_d)  (B[d] follows from the patched rows_from_omega)
  Closure.rows_from_omega_dOmega   : unchanged (the correction is evaluated at the frozen/grid anchor
                                     gal_bc.dtn_anchor(Omega), so it is Omega-constant inside a cell; see 224 sec.4)
Everything that goes through a Closure object is covered: gal_core.boundary_rows (residual), gal_jac (dense
blocks), gal_dns, gal_checks.  NOT covered: defect_dd.closure_rows (certificate tables build row A/B from their
own tables) -- a certificate run with the k = 1 operator needs defect_dd tables for dB, S (224 sec.6, OPEN).
Environment:  GAL_K1_D (mean-wake drag, default 1.3635; use the orbit's C_d), GAL_K1_KSET ("1"; "1,3" adds k=3),
              GAL_K1_ROWA (1: add the row-A source; 0: row-B correction only), GAL_K1_OFF (1: no-op).
Runner:  python3 gal_bc_k1patch.py <script.py> [args...]   == apply(), then run <script.py> as __main__.
"""
import os, sys, runpy
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gal_bc
import gal_dtn_k1

_ORIG = {}


def _cfg():
    return dict(D=float(os.environ.get("GAL_K1_D", "1.3635")),
                kset=tuple(int(s) for s in os.environ.get("GAL_K1_KSET", "1").split(",") if s.strip()),
                rowA=os.environ.get("GAL_K1_ROWA", "1") != "0")


def ops_for(cl, k, Omega):
    cfg = _cfg()
    Oa = gal_bc.dtn_anchor(Omega) if k != 0 else 0.0
    dB, S, _ = gal_dtn_k1.k1_ops(cl.M, cl.R, cl.nu, cfg["D"], Oa, int(k))
    return dB, S, cfg


def apply():
    if os.environ.get("GAL_K1_OFF", "0") == "1" or _ORIG:
        return
    C = gal_bc.Closure
    _ORIG.update(rows_from_omega=C.rows_from_omega, rows=C.rows, dense_blocks=C.dense_blocks)

    def rows_from_omega(self, k, Omega, om, omr):
        out = _ORIG["rows_from_omega"](self, k, Omega, om, omr)
        if abs(int(k)) in _cfg()["kset"]:
            dB, _, _ = ops_for(self, k, Omega)
            out = out - self.R * (np.asarray(om) @ dB.T)
        return out

    def rows(self, k, Omega, T, D=0.0):
        A, B = _ORIG["rows"](self, k, Omega, T, D)
        cfg = _cfg()
        if abs(int(k)) in cfg["kset"] and cfg["rowA"]:
            _, S, _ = ops_for(self, k, Omega)
            om, _ = gal_bc.omega_from_psi(T, self.R, self.M)
            A = A - S @ om
        return A, B

    def dense_blocks(self, k, Omega):
        A, B = _ORIG["dense_blocks"](self, k, Omega)
        cfg = _cfg()
        if abs(int(k)) in cfg["kset"] and cfg["rowA"]:
            _, S, _ = ops_for(self, k, Omega)
            for d in range(4):
                T = np.zeros((4, self.N), complex); T[d] = 1.0
                a, _ = gal_bc.omega_from_psi(T, self.R, self.M)
                A[d] = A[d] - S * a[None, :]
        return A, B

    C.rows_from_omega, C.rows, C.dense_blocks = rows_from_omega, rows, dense_blocks
    print("[gal_bc_k1patch] deficit-coupled k in %s DtN active (D=%g, rowA=%s)" %
          (_cfg()["kset"], _cfg()["D"], _cfg()["rowA"]), file=sys.stderr, flush=True)


def remove():
    if _ORIG:
        C = gal_bc.Closure
        C.rows_from_omega, C.rows, C.dense_blocks = _ORIG["rows_from_omega"], _ORIG["rows"], _ORIG["dense_blocks"]
        _ORIG.clear()


def orbit_report(xbar, size=None):
    """Size of the k = +-1 correction on a converged orbit: |dRowA|, |dRowB| vs the rows' scale (no Newton)."""
    import gal_core
    z = np.load(xbar, allow_pickle=True)
    meta = z["meta"].item() if "meta" in z else {}
    size = size or meta.get("size")
    Cc = gal_core._core_for(size)
    c, Om = gal_core.unpack_x(z["x"], size)
    b, K, M = Cc.basis, Cc.K, Cc.M
    cl = gal_bc.closure_for(M, b.nodes[-1], 2.0 / Cc.nu)
    T = gal_bc.trace_coeffs(b, c, b.nodes[-1])
    for kk in (1, -1):
        Tk = T[K + kk].T.copy()
        om, omr = gal_bc.omega_from_psi(Tk, cl.R, M)
        dB, S, cfg = ops_for(cl, kk, Om)
        A0, B0 = _ORIG.get("rows", gal_bc.Closure.rows)(cl, kk, Om, Tk, 0.0)
        dA, dBr = S @ om, cl.R * (dB @ om)
        print("k=%+d R=%g M=%d Om=%.7f  |om|=%.3e |omr|=%.3e  |rowA|=%.3e |dA|=%.3e  |R omr|=%.3e |rowB|=%.3e |dB om R|=%.3e"
              % (kk, cl.R, M, Om, np.linalg.norm(om), np.linalg.norm(omr), np.linalg.norm(A0), np.linalg.norm(dA),
                 cl.R * np.linalg.norm(omr), np.linalg.norm(B0), np.linalg.norm(dBr)), flush=True)


def selftest_patch(M=40, R=200.0):
    """consistency: patched rows == patched dense_blocks applied to T (linearity), and patch/unpatch round trip."""
    os.environ.setdefault("GAL_DTN", "symbol")
    cl = gal_bc.Closure(M, R, 65.0, wake_source=False, dtn="symbol")
    rng = np.random.default_rng(1)
    T = rng.standard_normal((4, cl.N)) + 1j * rng.standard_normal((4, cl.N))
    T *= np.exp(-np.abs(np.arange(-M, M + 1)) / 8.0)[None, :]
    Om = 0.4365
    A0, B0 = cl.rows(1, Om, T)
    apply()
    A1, B1 = cl.rows(1, Om, T)
    Ad, Bd = cl.dense_blocks(1, Om)
    A2 = sum(Ad[d] @ T[d] for d in range(4)); B2 = sum(Bd[d] @ T[d] for d in range(4))
    remove()
    A3, B3 = cl.rows(1, Om, T)
    print("patch: |dA|/|A| %.3e  |dB|/|B| %.3e  dense-vs-rows A %.2e B %.2e  unpatch %.1e" % (
        np.linalg.norm(A1 - A0) / np.linalg.norm(A0), np.linalg.norm(B1 - B0) / np.linalg.norm(B0),
        np.linalg.norm(A2 - A1) / np.linalg.norm(A1), np.linalg.norm(B2 - B1) / np.linalg.norm(B1),
        np.linalg.norm(A3 - A0) + np.linalg.norm(B3 - B0)))


if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "--selftest":
        selftest_patch()
    elif len(sys.argv) >= 3 and sys.argv[1] == "--orbit":
        orbit_report(sys.argv[2], sys.argv[3] if len(sys.argv) > 3 else None)
    elif len(sys.argv) >= 2:
        apply()
        script = sys.argv[1]
        sys.argv = sys.argv[1:]
        runpy.run_path(script if os.path.isabs(script) else os.path.join(HERE, script), run_name="__main__")
    else:
        print(__doc__)
