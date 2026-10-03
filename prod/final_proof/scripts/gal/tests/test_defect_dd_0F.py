#!/usr/bin/env python3
"""v62b: defect_dd.closure_rows follows gal_bc.m0_edge() (GAL_BC_M0 = 0F | DTN).
Run:  python3 scripts/gal/tests/test_defect_dd_0F.py   (~1 min)
For each mode, at two small sizes (symbol DtN, the auto mode there):
  1. float gal_core (rows from gal_bc) vs arb pipeline (defect_dd.closure_rows, same float rule): all rows,
     and specifically the m = 0 q = 1 row, within 100 u T_R;
  2. dd (DDDefect.residual) vs arb, m = 0 q = 1 row: rel <= 1e-29;
  3. 0F: arb m = 0 q = 1 row == R psi_0'(R) from the float trace (to u); DTN: it differs from that (not vacuous)
     and the two modes differ only in the m = 0 q = 1 rows.
Also: GAL_R=200 core (R taken from the mesh) - float vs arb sync in 0F."""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from flint import acb                            # noqa: E402
import defect_dd as DD                           # noqa: E402
import gal_bc                                    # noqa: E402
from gal_core import Core                        # noqa: E402
from gal_basis import RadialBasis, uniform_geometric   # noqa: E402

U = 2.0 ** -53
OK = []


def check(name, cond, msg=""):
    print(("PASS " if cond else "FAIL ") + name + ("  " + msg if msg else ""))
    OK.append(bool(cond))


def core_of(K, M, E, p, R=100.0):
    return Core(RadialBasis(uniform_geometric(E, R=R), p), K, M)


def err_rows(Ra, Rf):
    E = np.zeros(Ra.shape)
    for idx, v in np.ndenumerate(Ra):
        z = Rf[idx]
        E[idx] = float(abs(acb(float(z.real), float(z.imag)) - acb(v)).upper())
    return E


def mid(Ra):
    f = np.vectorize(lambda v: complex(float(acb(v).real.mid()), float(acb(v).imag.mid())))
    return f(Ra)


def run(mode, K, M, E, p, R=100.0, dd=True):
    os.environ["GAL_BC_M0"] = mode
    core = core_of(K, M, E, p, R)
    ti = core.basis.trace_idx
    ch, cl = DD.make_state(core)
    Om = 0.42
    Rf = core.residual(ch, Om)
    Ra, _ = DD.arb_reference(core, ch, 0 * ch, (Om, 0.0), None, rule="float", ssrc="float")
    Dd = DD.DDDefect(core, conv="direct")
    T, _, _ = Dd.abs_residual(DD.CD(ch.real, None, ch.imag, None), (Om, 0.0))
    Ef = err_rows(Ra, Rf)
    tag = f"[{mode} R={R:g}] K={K} M={M} E={E} p={p}"
    check(f"{tag}: float gal_core vs arb defect_dd, all rows", np.max(Ef / (U * T)) < 100,
          f"max err/(u T_R) {np.max(Ef / (U * T)):.1f}")
    e0 = np.max(Ef[:, M, ti[1]] / (U * T[:, M, ti[1]]))
    check(f"{tag}: m=0 q=1 row float vs arb", e0 < 100, f"{e0:.1f}")
    Rm = mid(Ra)
    tr = gal_bc.trace_coeffs(core.basis, ch, core.basis.nodes[-1])       # (2K+1, 2M+1, 4)
    want = core.basis.nodes[-1] * tr[:, M, 1]
    d = np.max(np.abs(Rm[:, M, ti[1]] - want)) / max(1.0, np.max(np.abs(want)))
    if mode == "0F":
        check(f"{tag}: arb m=0 q=1 row == R psi_0'(R)", d < 1e-13, f"rel {d:.1e}")
    else:
        check(f"{tag}: DTN m=0 q=1 row != R psi_0'(R) (not vacuous)", d > 1e-8, f"rel {d:.1e}")
    if dd:
        Omd = (Om, Om * 2.0 ** -55)
        Rd, _ = Dd.residual(DD.CD(ch.real, cl.real, ch.imag, cl.imag), Omd)
        Ra2, _ = DD.arb_reference(core, ch, cl, Omd, None)
        mask = np.zeros(Ra2.shape, bool); mask[:, M, ti[1]] = True
        e, _, _, mx, _ = DD.compare(Ra2, Rd, rows=mask)
        check(f"{tag}: dd vs arb, m=0 q=1 row rel <= 1e-29", e / mx < 1e-29, f"rel {e/mx:.1e}")
    return Rm, ti


if __name__ == "__main__":
    os.environ.pop("GAL_BC_M0", None)
    check("default gal_bc mode is DTN (v67)", gal_bc.m0_edge() == "DTN")
    for (K, M, E, p) in ((2, 4, 2, 6), (1, 6, 3, 8)):
        A, ti = run("0F", K, M, E, p)
        B, _ = run("DTN", K, M, E, p)
        mask = np.ones(A.shape, bool); mask[:, M, ti[1]] = False
        d = np.max(np.abs(A[mask] - B[mask]))
        check(f"K={K} M={M}: 0F and DTN differ only in m=0 q=1 rows", d == 0.0, f"{d:.1e}")
    run("0F", 2, 4, 2, 6, R=200.0, dd=False)
    os.environ.pop("GAL_BC_M0", None)
    print("%d/%d passed" % (sum(OK), len(OK)))
    sys.exit(0 if all(OK) else 1)
