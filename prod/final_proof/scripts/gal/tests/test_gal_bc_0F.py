"""v62 test: gal_bc m = 0 swirl edge convention (docs 240/241).  python3 scripts/gal/tests/test_gal_bc_0F.py  (~1 s)
1. c1 for the edge each GAL_BC_M0 mode implements (c1_240_arb.py m = 0 closed forms, arb): 0F -> edge 'D' 1.34236,
   DTN -> edge 'N' 1.40899.  (This checks the convention -> constant map; gal_bc itself does not compute c1.)
2. m != 0 rows (A, B, dense blocks, dOmega) bit-identical to gal_bc.py.bak_v62; GAL_BC_M0=DTN reproduces .bak fully.
3. 0F: m = 0 row B == R psi_0'(R); dense_blocks consistent with rows; boundary_rows keeps the m = 0 flux row and
   writes R psi_0'(R) in q = 1; boundary_rows_dOmega m = 0 row == 0."""
import os, sys, re, subprocess, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.join(HERE, "..")
sys.path.insert(0, GAL)
import gal_bc as B

import importlib.machinery
_ld = importlib.machinery.SourceFileLoader("gal_bc_bak_v62", os.path.join(GAL, "gal_bc.py.bak_v62"))
spec = importlib.util.spec_from_loader(_ld.name, _ld)
OLD = importlib.util.module_from_spec(spec); spec.loader.exec_module(OLD)

OK = []
def check(name, cond, info=""):
    print(("PASS " if cond else "FAIL ") + name + ("  " + info if info else "")); OK.append(bool(cond))


def t_c1():
    out = subprocess.run([sys.executable, os.path.join(GAL, "..", "c1_240_arb.py"), "0"],
                         capture_output=True, text=True, timeout=120, env=dict(os.environ, OMP_NUM_THREADS="1")).stdout
    val = {}
    for e in ("D", "N"):
        m = re.search(r"m=0 edge %s:.*?\n\s*\|\|Pi1\|\| in \[([0-9.]+)" % e, out)
        val[e] = float(m.group(1)) if m else float("nan")
    edge = {"0F": "D", "DTN": "N"}
    os.environ.pop("GAL_BC_M0", None)
    check("default mode is DTN (v67)", B.m0_edge() == "DTN")
    os.environ["GAL_BC_M0"] = "0F"
    c = val[edge[B.m0_edge()]]
    check("c1(0F) = 1.34235915305", abs(c - 1.34235915305) < 1e-10, "%.11f" % c)
    check("c1(DTN edge) = 1.40899391969 (pre-v62)", abs(val["N"] - 1.40899391969) < 1e-10, "%.11f" % val["N"])


def closures(M=8):
    return B.Closure(M, wake_source=False, dtn="symbol"), OLD.Closure(M, wake_source=False, dtn="symbol")


def t_rows(mode):
    os.environ["GAL_BC_M0"] = mode
    cn, co = closures()
    M, N, R = cn.M, cn.N, cn.R
    rng = np.random.default_rng(1)
    nz = np.arange(N) != M
    wA = wB = wBm0 = wD = wBl = wdO = 0.0
    for k in (0, 1, 3, -2):
        Om = 0.44
        T = rng.standard_normal((4, N)) + 1j * rng.standard_normal((4, N))
        An, Bn = cn.rows(k, Om, T, 1.3)
        Ao, Bo = co.rows(k, Om, T, 1.3)
        wA = max(wA, np.abs(An - Ao).max())
        wB = max(wB, np.abs(Bn[nz] - Bo[nz]).max())
        target = R * T[1][M] if mode == "0F" else Bo[M]
        wBm0 = max(wBm0, abs(Bn[M] - target))
        dAn, dBn = cn.dense_blocks(k, Om); dAo, dBo = co.dense_blocks(k, Om)
        for d in range(4):
            wD = max(wD, np.abs(dAn[d] - dAo[d]).max(), np.abs(dBn[d][nz] - dBo[d][nz]).max())
            if mode == "DTN":
                wD = max(wD, np.abs(dBn[d] - dBo[d]).max())
        Blin = sum(dBn[d] @ T[d] for d in range(4))       # row B is linear in the trace
        wBl = max(wBl, np.abs(Blin - Bn).max() / max(1.0, np.abs(Bn).max()))
        om, _ = B.omega_from_psi(T, R, M)
        dn = cn.rows_from_omega_dOmega(k, Om, om); do = co.rows_from_omega_dOmega(k, Om, om)
        wdO = max(wdO, np.abs(dn - do).max())
    check("[%s] row A unchanged vs .bak (all m)" % mode, wA == 0.0, "%.1e" % wA)
    check("[%s] row B m!=0 bit-identical vs .bak" % mode, wB == 0.0, "%.1e" % wB)
    check("[%s] row B m=0 == %s" % (mode, "R psi_0'(R)" if mode == "0F" else ".bak row B"), wBm0 == 0.0, "%.1e" % wBm0)
    check("[%s] dense_blocks m!=0 (and A) identical vs .bak" % mode, wD == 0.0, "%.1e" % wD)
    check("[%s] dense_blocks reproduce rows (row B)" % mode, wBl < 1e-12, "%.1e" % wBl)
    check("[%s] Closure.rows_from_omega_dOmega identical vs .bak (all m)" % mode, wdO == 0.0, "%.1e" % wdO)


def t_hook(mode):
    """End-to-end gal_bc.boundary_rows / boundary_rows_dOmega on test_bc's small setup vs .bak."""
    import test_bc as TB
    os.environ["GAL_BC_M0"] = mode
    K, M = 2, 4
    b, c = TB.small_setup(K, M)
    core = TB._Core(b, K, M)
    ti = b.trace_idx
    Rn = B.boundary_rows(core, c, np.zeros_like(c)); Ro = OLD.boundary_rows(core, c, np.zeros_like(c))
    nz = np.arange(2 * M + 1) != M
    d_nz = np.abs(Rn[:, nz] - Ro[:, nz]).max()
    d_flux = np.abs(Rn[:, M, ti[0]] - Ro[:, M, ti[0]]).max()
    T = B.trace_coeffs(b, c, b.nodes[-1])
    want = 100.0 * T[:, M, 1] if mode == "0F" else Ro[:, M, ti[1]]
    d_m0 = np.abs(Rn[:, M, ti[1]] - want).max()
    Dn = B.boundary_rows_dOmega(core, c, 0.44); Do = OLD.boundary_rows_dOmega(core, c, 0.44)
    d_dO = max(np.abs(Dn[:, nz] - Do[:, nz]).max(),
               np.abs(Dn[:, M]).max() if mode == "0F" else np.abs(Dn[:, M] - Do[:, M]).max())
    check("[%s] boundary_rows m!=0 identical vs .bak" % mode, d_nz == 0.0, "%.1e" % d_nz)
    check("[%s] boundary_rows m=0 flux row (q=0) untouched" % mode, d_flux == 0.0, "%.1e" % d_flux)
    check("[%s] boundary_rows m=0 q=1 == %s" % (mode, "R psi_0'(R)" if mode == "0F" else ".bak"), d_m0 < 1e-13, "%.1e" % d_m0)
    check("[%s] boundary_rows_dOmega m!=0 identical, m=0 %s" % (mode, "zero" if mode == "0F" else "identical"),
          d_dO == 0.0, "%.1e" % d_dO)


def t_bad_flag():
    os.environ["GAL_BC_M0"] = "0Z"
    try:
        B.m0_edge(); check("invalid GAL_BC_M0 raises", False)
    except ValueError:
        check("invalid GAL_BC_M0 raises", True)
    os.environ["GAL_BC_M0"] = "0F"


if __name__ == "__main__":
    os.environ.pop("GAL_BC_M0", None)
    t_c1()
    t_rows("0F")
    t_rows("DTN")
    sys.path.insert(0, HERE)
    t_hook("0F")
    t_hook("DTN")
    t_bad_flag()
    print("%d/%d passed" % (sum(OK), len(OK)))
    sys.exit(0 if all(OK) else 1)
