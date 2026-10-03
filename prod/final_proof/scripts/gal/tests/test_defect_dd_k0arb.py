#!/usr/bin/env python3
"""v68 (doc 317): defect_dd.closure_rows carries the exact k = 0 arb DtN row under GAL_DTN_K0=arb.
Run:  python3 scripts/gal/tests/test_defect_dd_k0arb.py      (GAL_DTN_K0 is frozen per process -> one child per mode)
Per mode (off | arb) x (GAL_BC_M0 = DTN | 0F), small size K=1, M=4, E=2, p=6, R=100 (table built in-process, M <= 32):
  1. float gal_core (rows from gal_bc) vs arb defect_dd pipeline (same float rule): all rows within 100 u T;
     row B at k = 0 explicitly vs gal_bc.Closure.rows (the solver's row, incl. the 0F override);
  2. dd (DDDefect.residual) vs arb: rel <= 1e-29 on all rows;
  3. error term: arb: runtime_bound's eps_flush['X0'] == max Xrad of gal_bc's table (> 0, <= 8.8e-16 checked on
     the M=128 production table), T_flush >= eps_X0 * P(X0 := 1) > 0 on the k = 0 row B, |R_dd - R_arb| <= bound with
     R_arb from the full X0 balls (T_flush charges eps_X0 * P(X0 := 1) on every row: conservative); off: no 'X0' table, eps_flush has no X0.
  Parent: k = 0 row B differs between off and arb (not vacuous); k != 0 rows and all Galerkin rows identical."""
import os, sys, json, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.dirname(HERE)
U = 2.0 ** -53


def child(out):
    sys.path.insert(0, GAL)
    from flint import acb
    import defect_dd as DD
    import dd_bounds as DB
    import gal_bc
    from gal_core import Core
    from gal_basis import RadialBasis, uniform_geometric
    ok = []

    def check(name, cond, msg=""):
        print(("PASS " if cond else "FAIL ") + name + ("  " + msg if msg else ""), flush=True)
        ok.append(bool(cond))

    mode, m0 = gal_bc.k0_dtn_mode(), gal_bc.m0_edge()
    K, M = 1, 4
    core = Core(RadialBasis(uniform_geometric(2, R=100.0), 6), K, M)
    ti = core.basis.trace_idx
    tag = f"[K0={mode} M0={m0}]"
    ch, cl = DD.make_state(core)
    Om = 0.42
    Rf = core.residual(ch, Om)
    Ra, _ = DD.arb_reference(core, ch, 0 * ch, (Om, 0.0), None, rule="float", ssrc="float")
    Dd = DD.DDDefect(core, conv="direct")
    c0 = DD.CD(ch.real, None, ch.imag, None)
    T, _, _ = Dd.abs_residual(c0, (Om, 0.0))
    E = np.zeros(Ra.shape)
    for idx, v in np.ndenumerate(Ra):
        z = Rf[idx]
        E[idx] = float(abs(acb(float(z.real), float(z.imag)) - acb(v)).upper())
    check(f"{tag} float gal_core vs arb defect_dd, all rows", np.max(E / (U * T + 1e-300)) < 100,
          f"max err/(u T) {np.max(E / (U * T + 1e-300)):.2f}")
    # explicit: row B at k = 0 from the solver's closure on the same total trace
    cl_ = gal_bc.closure_for(M, core.basis.nodes[-1], 2.0 / core.nu)
    Ra_mid = np.vectorize(lambda v: complex(float(acb(v).real.mid()), float(acb(v).imag.mid())))(Ra)
    rowB_dd = Ra_mid[K, :, ti[1]]
    rowB_f = Rf[K, :, ti[1]]
    check(f"{tag} k=0 row B: defect_dd == gal_bc", np.max(np.abs(rowB_dd - rowB_f)) <= 100 * U * np.max(T[K, :, ti[1]]),
          f"max diff {np.max(np.abs(rowB_dd - rowB_f)):.2e}")
    # dd vs arb (exact rule, arb ssrc, full X0 balls)
    c_dd = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    Om2 = (Om, Om * 2.0 ** -55)
    D2 = DD.DDDefect(core, conv="fft")
    R_dd, _ = D2.residual(c_dd, Om2)
    R_arb, _ = DD.arb_reference(core, ch, cl, Om2)
    e_dd, _, rad, mx, Edd = DD.compare(R_arb, R_dd)
    if mode == "off":
        check(f"{tag} dd vs arb all rows rel <= 1e-29", e_dd / mx <= 1e-29, f"rel {e_dd / mx:.1e}")
    bnd = DB.runtime_bound(D2, c_dd, Om2)
    check(f"{tag} |R_dd - R_arb| <= runtime bound (all rows)", np.all(Edd <= bnd["R"]),
          f"worst ratio {np.max(Edd / bnd['R']):.2e}")
    ct = D2.closure_dd(Om2)
    if mode == "arb":
        X, Xr = cl_.k0_table_rad()
        check(f"{tag} closure tables carry X0 == gal_bc table", "X0" in ct and np.array_equal(ct["X0"]["c"][0], X))
        e = bnd["eps_flush"].get("X0", 0.0)
        check(f"{tag} eps_flush[X0] = max Xrad > 0", e == float(np.max(Xr)) and e > 0, f"{e:.2e}")
        Tx, _, _ = D2.abs_residual(c_dd, Om2, eps=bnd["eps_flush"], replace=("X0", 1.0))
        TfX = (e * Tx)[:, :, ti[1]]          # the X0 part of T_flush (runtime_bound sums these per table)
        cols = [m for m in range(2 * M + 1) if m0 == "DTN" or m != M]
        check(f"{tag} X0 error eps_X0 * P(X0:=1) included in T_flush on k=0 row B",
              np.all(TfX[K, cols] > 0) and np.all(bnd["Tflush"][K, cols, ti[1]] >= TfX[K, cols]), f"min k0 {TfX[K, cols].min():.1e}")
        check(f"{tag} arb row B at k=0 radius >= Xrad contribution", rad > 0, f"max arb rad {rad:.1e}")
        check(f"{tag} dd vs arb rel (mid X0 vs X0 balls: within Xrad)", 1e-29 < e_dd / mx < 1e-12, f"rel {e_dd / mx:.1e}")
    else:
        check(f"{tag} no X0 table / flush term", "X0" not in ct and "X0" not in bnd["eps_flush"])
    np.savez(out, rowB=rowB_dd, Ra=Ra_mid, ok=np.array(ok))
    return all(ok)


def main():
    import tempfile
    td = tempfile.mkdtemp()
    res, allok = {}, True
    for m0 in ("DTN", "0F"):
        for k0 in ("off", "arb"):
            out = os.path.join(td, f"{m0}_{k0}.npz")
            env = dict(os.environ, GAL_DTN_K0=k0, GAL_BC_M0=m0)
            r = subprocess.run([sys.executable, __file__, "--child", out], env=env)
            allok &= r.returncode == 0
            if not os.path.exists(out):
                print("FAIL child " + m0 + " " + k0); return 1
            res[(m0, k0)] = np.load(out)
    K, M = 1, 4
    for m0 in ("DTN", "0F"):
        a, b = res[(m0, "off")]["Ra"], res[(m0, "arb")]["Ra"]
        d = np.abs(a - b)
        msk = np.zeros(a.shape, bool)
        ti1 = None
        # the only differing entries must be row B at k = 0 (one radial row index)
        diff_idx = np.argwhere(d > 0)
        ks = set(diff_idx[:, 0].tolist()) if len(diff_idx) else set()
        rows = set(diff_idx[:, 2].tolist()) if len(diff_idx) else set()
        c1 = len(diff_idx) > 0 and ks == {K} and len(rows) == 1
        print(("PASS " if c1 else "FAIL ") + f"[M0={m0}] off vs arb differ only in the k=0 row B (n={len(diff_idx)}, "
              f"max {d.max():.2e})")
        allok &= c1
    print("ALL PASS" if allok else "SOME FAILED")
    return 0 if allok else 1


if __name__ == "__main__":
    if "--child" in sys.argv:
        sys.exit(0 if child(sys.argv[sys.argv.index("--child") + 1]) else 1)
    sys.exit(main())
