#!/usr/bin/env python3
"""tests for defect_dd.py / dd_tables.py / dd_bounds.runtime_bound (round v22, B12 part 1).
Run:  python3 scripts/gal/tests/test_defect_dd.py      (~2 min, 2 cores)"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import flint                                     # noqa: E402
from flint import arb, acb                       # noqa: E402
import defect_dd as DD                           # noqa: E402
import dd_tables as DT                           # noqa: E402
import dd_bounds as DB                           # noqa: E402
import gal_fourier as gf                         # noqa: E402
import gal_core                                  # noqa: E402
from gal_core import Core                        # noqa: E402
from gal_basis import RadialBasis, uniform_geometric, _HC   # noqa: E402

U = 2.0 ** -53
OK = []


def check(name, cond, msg=""):
    print(("PASS " if cond else "FAIL ") + name + ("  " + msg if msg else ""))
    OK.append(bool(cond))


def core_of(K, M, E, p, **kw):
    return Core(RadialBasis(uniform_geometric(E, R=100.0), p), K, M, **kw)


def err_rows(Ra, Rf):
    E = np.zeros(Ra.shape)
    for idx, v in np.ndenumerate(Ra):
        v = acb(v)
        z = Rf[idx]
        E[idx] = float(abs(acb(float(z.real), float(z.imag)) - v).upper())
    return E


def err_rows_dd(Ra, R):
    return DD.compare(Ra, R)[4]


def t_tables():
    # exact Hermite == gal_basis float solve to ~u
    H = np.array([[float(x) for x in row] for row in DT._HX])
    check("hermite exact vs gal_basis._HC", np.max(np.abs(H - _HC)) < 1e-14, f"{np.max(np.abs(H - _HC)):.1e}")
    core = core_of(1, 5, 3, 9)
    T = DT.arb_tables(core, "float")
    b, r = core.basis, core.rq
    P = [b.eval(r, d) for d in range(4)]
    mid = np.vectorize(lambda x: float(arb(x).mid()))
    ok = True
    for name, F in (("Pr", P[0] / r[:, None]), ("P1", P[1]), ("S0", -(P[2] + P[1] / r[:, None])),
                    ("S1", P[0] / r[:, None] ** 2)):
        e = np.max(np.abs(mid(T[name]) - F)) / np.max(np.abs(F))
        ok &= e < 1e-13
    check("arb basis (exact C^2 basis) vs gal_basis.eval at float nodes", ok)
    cm = np.vectorize(lambda x: complex(float(acb(x).real.mid()), float(acb(x).imag.mid())))
    e = np.max(np.abs(cm(T["pa"]) - core.pa)) / np.max(np.abs(core.pa))
    check("arb pressure coefficients pa vs gal_core float 2x2 solve", e < 1e-12, f"rel {e:.1e}")
    # bubbles: normalised Jacobi vs scipy
    from gal_basis import _bubble
    xs = [arb("0.3"), arb("-0.77")]
    v = DT._bubbles(4, xs[0])
    fl = [_bubble(n, np.array([0.3]), d)[0] for n in range(5) for d in range(4)]
    ar = [float(v[n][d].mid()) for n in range(5) for d in range(4)]
    check("arb bubbles vs gal_basis._bubble", np.max(np.abs(np.array(fl) - ar)) < 1e-12)
    # rounding error bounds, cache roundtrip
    t = time.time()
    D1 = DT.load_or_build(core, cache=True)
    D2 = DT.load_or_build(core, cache=True)
    same = all(np.array_equal(D1[k]["c"][i], D2[k]["c"][i]) for k in D1 if k != "__meta__" and not k.startswith("c_")
               for i in range(4))
    worst = max(v[0] for v in D1["__meta__"]["err"].values())
    check("dd tables: max rounding err <= 1.5 u^2 (relative, modulus), cache roundtrip identical",
          worst <= 1.5 and same, f"worst {worst:.3f} u^2 ({time.time()-t:.1f}s)")
    # the exact Gauss rule vs numpy leggauss (the 92 blocker, reproduced)
    xs, ws = DT.gauss_rule_arb(24)
    xf, wf = np.polynomial.legendre.leggauss(24)
    dw = max(float((abs(arb(float(wf[i])) - ws[i]) / ws[i]).upper()) for i in range(24))
    check("leggauss weights are NOT u-accurate (92 §4)", dw > 100 * U, f"max rel {dw:.1e}")


def t_sync():
    """(3) float gal_core == arb pipeline (all rows: Galerkin with total vorticity, closure rows A/B, phase)."""
    for (K, M, E, p) in ((2, 4, 2, 6), (1, 6, 3, 8)):
        core = core_of(K, M, E, p)
        ch, _ = DD.make_state(core)
        Om = 0.42
        Rf = core.residual(ch, Om)
        t = gf.d_tau(ch)
        ref = 1j * t / np.vdot(t, t).real
        Ra, pha = DD.arb_reference(core, ch, 0 * ch, (Om, 0.0), ref, rule="float", ssrc="float")
        Dd = DD.DDDefect(core, conv="direct")
        T, _, _ = Dd.abs_residual(DD.CD(ch.real, None, ch.imag, None), (Om, 0.0))
        Ef = err_rows(Ra, Rf)
        rat = np.max(Ef / (U * T))
        mx = np.max(np.abs(Rf))
        check(f"sync K={K} M={M} E={E} p={p}: float gal_core vs arb (same float rule), all rows",
              rat < 100, f"max err/(u T_R) = {rat:.1f}; max err {Ef.max():.1e} = {Ef.max()/mx:.1e} of max|R|")
        # base vorticity matters: dropping it is O(1)-visible
        ph_f = gal_core.phase_row(ch, ref, K)
        e = abs(float(acb(np.asarray(pha, dtype=object).item()).real.mid()) - ph_f)
        check(f"sync phase row K={K}", e < 1e-15, f"{e:.1e}")
    # gauss rule vs float rule differ at first order in u (the 92 blocker is real in the sync'd code)
    core = core_of(2, 4, 2, 6)
    ch, _ = DD.make_state(core)
    Rg, _ = DD.arb_reference(core, ch, 0 * ch, (0.42, 0.0), None, rule="gauss")
    Rfl, _ = DD.arb_reference(core, ch, 0 * ch, (0.42, 0.0), None, rule="float")
    d = max(float(abs(acb(a) - acb(b)).upper()) for a, b in zip(Rg.ravel(), Rfl.ravel()))
    check("exact-rule vs float-rule residual (both in arb) differ at O(u T_R)", d > 1e-17, f"{d:.1e}")


def t_dd():
    """dd vs arb (exact rule) ~1e-30, inside the run-time bound; k Omega uses Omega_lo; refinement regime."""
    K, M, E, p = 2, 4, 2, 6
    core = core_of(K, M, E, p)
    ch, cl = DD.make_state(core)
    t = gf.d_tau(ch)
    ref = 1j * t / np.vdot(t, t).real
    Om = (0.42, 0.42 * 2.0 ** -55)
    T = DT.arb_tables(core, "gauss")
    Ra, pha = DD.arb_reference(core, ch, cl, Om, ref, T=T)
    c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    for conv in ("fft", "direct"):
        Dd = DD.DDDefect(core, conv=conv)
        R, ph = Dd.residual(c, Om, ref)
        Ee = err_rows_dd(Ra, R)
        mx = max(float(abs(acb(v)).mid()) for v in Ra.ravel())
        b = DB.runtime_bound(Dd, c, Om, ref)
        check(f"dd vs arb ({conv}): rel <= 1e-29 and elementwise <= run-time bound",
              Ee.max() / mx < 1e-29 and np.all(Ee <= b["R"]),
              f"max {Ee.max():.1e} (rel {Ee.max()/mx:.1e}); max ratio to bound {np.max(Ee/b['R']):.1e}; T_R {b['T'].max():.1e}")
    # (2) k Omega in dd: Omega_lo visible and exact
    Dd = DD.DDDefect(core, conv="fft")
    R0, _ = Dd.residual(c, (Om[0], 0.0))
    Ra0, _ = DD.arb_reference(core, ch, cl, (Om[0], 0.0), None, T=T)
    dR = R - R0 if False else (Dd.residual(c, Om)[0] - R0)
    ea = 0.0
    mxd = 0.0
    for idx, v in np.ndenumerate(Ra):
        w = acb(v) - acb(Ra0[idx])
        mxd = max(mxd, float(abs(w).mid()))
        z = acb(arb(float(dR.rh[idx])) + arb(float(dR.rl[idx])), arb(float(dR.ih[idx])) + arb(float(dR.il[idx])))
        ea = max(ea, float(abs(z - w).upper()))
    check("k*Omega in dd: R(Om_h+Om_l) - R(Om_h) matches arb", mxd > 0 and ea / mxd < 1e-10,
          f"|dR| {mxd:.1e}, err {ea:.1e}")
    # refinement regime: perturbation only in lo
    rng = np.random.default_rng(7)
    dl = gf.make_real((rng.standard_normal(ch.shape) + 1j * rng.standard_normal(ch.shape)) * np.abs(ch) * 2.0 ** -70)
    c2 = c + DD.CD(0 * ch.real, dl.real, 0 * ch.imag, dl.imag)
    R2, _ = Dd.residual(c2, Om)
    Ra2, _ = DD.arb_reference(core, ch, cl + dl, Om, None, T=T)
    dR = R2 - Dd.residual(c, Om)[0]
    e = mxd = 0.0
    for idx, v in np.ndenumerate(Ra2):
        w = acb(v) - acb(Ra[idx])
        mxd = max(mxd, float(abs(w).mid()))
        z = acb(arb(float(dR.rh[idx])) + arb(float(dR.rl[idx])), arb(float(dR.ih[idx])) + arb(float(dR.il[idx])))
        e = max(e, float(abs(z - w).upper()))
    check("refinement regime (delta ~ 2^-70 rel in lo only)", e / mxd < 1e-6, f"|dR| {mxd:.1e}, err {e:.1e}")
    # packed vector == gal_core.residual layout
    size = f"{E},{p},{M},{K}"
    old = gal_core.uniform_geometric
    C = gal_core._core_for(size)
    x = gal_core.pack_x(ch, Om[0])
    ch2, _ = gal_core.unpack_x(x, size)
    gal_core.PHASE_REF[gal_core.size_str(size)] = ref
    rf = gal_core.residual(x, size)
    Dg = DD.DDDefect(C, conv="fft", ssrc="float")          # layout check vs float gal_core (scipy ssrc)
    hi, lo = Dg.residual_vec(DD.CD(ch2.real, None, ch2.imag, None), (Om[0], 0.0), ref)
    d = np.max(np.abs(hi + lo - rf)) / np.max(np.abs(rf))
    check("residual_vec layout == gal_core.residual(x, size) (to float agreement)", d < 1e-12 and len(hi) == len(rf),
          f"rel {d:.1e}")
    del old


def t_exact_dtn():
    """v23: closure_rows synced with gal_bc's DtN mode.  Default at small M resolves to 'symbol' (auto);
    the exact branch is exercised in a subprocess with GAL_DTN=exact (so gal_core, defect_dd and the arb
    reference all resolve to it): float gal_core vs arb (sync), dd vs arb inside the run-time bound."""
    import subprocess
    Dd = DD.DDDefect(core_of(1, 4, 2, 6))
    check("auto mode at M=4: defect_dd resolves to symbol (same as gal_bc)", Dd.dtn == "symbol")
    env = dict(os.environ, GAL_DTN="exact")
    r = subprocess.run([sys.executable, os.path.abspath(__file__), "--exact-body"], env=env,
                       capture_output=True, text=True, timeout=900)
    for line in r.stdout.splitlines():
        if line.startswith(("PASS", "FAIL")):
            check(line[5:].split("  ")[0], line.startswith("PASS"), line[5:].partition("  ")[2])
    if r.returncode not in (0, 1):
        check("exact-mode subprocess ran", False, r.stderr[-400:])


def _exact_body():
    K, M, E, p = 1, 6, 2, 6
    core = core_of(K, M, E, p)
    ch, cl = DD.make_state(core)
    Om = 0.4412
    import gal_bc
    Dd = DD.DDDefect(core, conv="fft")
    check("GAL_DTN=exact: defect_dd and gal_bc both exact", Dd.dtn == "exact"
          and gal_bc.closure_for(M, 100.0, 65.0).dtn == "exact")
    Rf = core.residual(ch, Om)
    Ra, _ = DD.arb_reference(core, ch, 0 * ch, (Om, 0.0), None, rule="float", ssrc="float")
    T, _, _ = Dd.abs_residual(DD.CD(ch.real, None, ch.imag, None), (Om, 0.0))
    Ef = err_rows(Ra, Rf)
    ti = core.basis.trace_idx
    rat = np.max(Ef / (U * T))
    check("exact DtN sync: float gal_core vs arb (same float rule), all rows", rat < 100,
          f"max err/(u T_R) = {rat:.1f}; row-B max err {Ef[:, :, ti[1]].max():.1e}")
    # the symbol row really differs (so the sync above is not vacuous)
    Rs, _ = DD.arb_reference(core, ch, 0 * ch, (Om, 0.0), None, rule="float", ssrc="float", dtn="symbol")
    d = max(float(abs(acb(a) - acb(b)).upper()) for a, b in zip(Rs[:, :, ti[1]].ravel(), Ra[:, :, ti[1]].ravel()))
    check("exact vs symbol row B differ (sync not vacuous)", d > 1e-6, f"{d:.1e}")
    c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    Omd = (Om, Om * 2.0 ** -55)
    R, _ = Dd.residual(c, Omd)
    Ra2, _ = DD.arb_reference(core, ch, cl, Omd, None)
    Ee = err_rows_dd(Ra2, R)
    mx = max(float(abs(acb(v)).mid()) for v in Ra2.ravel())
    b = DB.runtime_bound(Dd, c, Omd)
    check("exact DtN: dd vs arb rel <= 1e-29 and inside run-time bound",
          Ee.max() / mx < 1e-29 and np.all(Ee <= b["R"]),
          f"max {Ee.max():.1e} (rel {Ee.max()/mx:.1e}); ratio {np.max(Ee/b['R']):.1e}")
    _anchor_body(core, ch, Om, Dd)


def _anchor_body(core, ch, Om, Dd):
    """REVIEW2 M4: a checkpoint's meta['dtn_anchor'] is frozen by defect_dd.load_xbar, and the certificate
    paths (float gal_core, arb reference, dd) all evaluate row B at that anchor."""
    import gal_bc, json, tempfile
    import gal_newton
    ti = core.basis.trace_idx
    Rgrid = core.residual(ch, Om)
    size = "%d,%d,%d,%d" % (2, 6, core.M, core.K)
    x = gal_core.pack_x(ch, Om)
    Oa = 0.440                                   # grid anchor of Om=0.4412 is 0.441 -> must change row B
    with tempfile.TemporaryDirectory() as d:
        f = os.path.join(d, "xb.npz")
        gal_newton.save_checkpoint(f, x, {"size_spec": size, "dtn_anchor": Oa, "Re": 65.0})
        try:
            c2, Om2, meta = DD.load_xbar(f)
            check("load_xbar freezes meta dtn_anchor", gal_bc.get_dtn_anchor() == Oa and abs(Om2 - Om) < 1e-15
                  and np.array_equal(gal_core.pack_x(c2, Om2), x))
            Rf = core.residual(ch, Om)
            dB = np.max(np.abs(Rf[:, :, ti[1]] - Rgrid[:, :, ti[1]]))
            check("frozen anchor changes row B (test not vacuous)", dB > 1e-12, f"{dB:.1e}")
            T, _, _ = Dd.abs_residual(DD.CD(ch.real, None, ch.imag, None), (Om, 0.0))
            Ra, _ = DD.arb_reference(core, ch, 0 * ch, (Om, 0.0), None, rule="float", ssrc="float")
            rat = np.max(err_rows(Ra, Rf) / (U * T))
            check("frozen anchor: float gal_core vs arb certificate path in sync", rat < 100, f"{rat:.1f}")
        finally:
            gal_bc.set_dtn_anchor(None)


def test_apply_meta_anchor():
    """pytest: meta with / without dtn_anchor (dict and JSON forms)."""
    import gal_bc
    try:
        assert DD.apply_meta_anchor({"x": 1}) is None
        assert DD.apply_meta_anchor('{"dtn_anchor": 0.441}') == 0.441
        assert gal_bc.get_dtn_anchor() == 0.441
    finally:
        gal_bc.set_dtn_anchor(None)


def test_exact_dtn_anchor_subprocess():
    """pytest entry for the GAL_DTN=exact body (incl. the checkpoint-anchor certificate sync)."""
    import subprocess
    env = dict(os.environ, GAL_DTN="exact", GAL_RE="65")
    r = subprocess.run([sys.executable, os.path.abspath(__file__), "--exact-body"], env=env,
                       capture_output=True, text=True, timeout=1200)
    assert r.returncode == 0 and "FAIL" not in r.stdout, r.stdout[-3000:] + r.stderr[-2000:]


def t_misc():
    # range precondition fires
    a = DD.CD(np.array([2.0 ** -500]), None, None, None)
    try:
        a * a
        fired = False
    except DD.RangeError:
        fired = True
    check("range check: product below 2^-900 raises", fired)
    # ABS FFT conv is an upper bound of the exact abs conv
    rng = np.random.default_rng(3)
    K, M = 2, 7
    a = np.abs(rng.standard_normal((2 * K + 1, 2 * M + 1, 3)))
    b = np.abs(rng.standard_normal((2 * K + 1, 2 * M + 1, 3)))
    c, e = DD.conv_abs_fft(a, b, K, M)
    ex = DD.conv_direct_g(DD.ABS(conv="direct"), a, b, K, M)
    check("conv_abs_fft >= exact nonneg conv, slack ~ bound", np.all(c >= ex) and np.max(c - ex) < 1e-10,
          f"bound {e.max():.1e}")
    # m-chunked ABS pairing == unchunked
    core = core_of(1, 5, 2, 6)
    ch, _ = DD.make_state(core)
    Dd = DD.DDDefect(core)
    c = DD.CD(ch.real, None, ch.imag, None)
    T1, _, _ = Dd.abs_residual(c, (0.42, 0.0))
    T2, _, _ = Dd.abs_residual(c, (0.42, 0.0), mchunk=3)
    check("ABS m-chunked pairing == unchunked", np.max(np.abs(T1 - T2) / T1.max()) < 1e-14)
    # depth count sanity (production)
    dc = DB.depth_count(1452, 3886, 1207, 25, 603)
    check("depth count at production", dc["L"] < 80, str(dc))


def t_flush():
    """flush path: FLUSH raised to 2^-60 so the pressure/closure tables flush at M = 10; bound must still hold."""
    old = DT.FLUSH
    DT.FLUSH = 2.0 ** -60
    try:
        core = core_of(1, 10, 2, 6)
        ch, cl = DD.make_state(core)
        Om = (0.42, 0.0)
        Dd = DD.DDDefect(core, conv="fft")
        c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
        R, _ = Dd.residual(c, Om)
        b = DB.runtime_bound(Dd, c, Om)
        Ra, _ = DD.arb_reference(core, ch, cl, Om)
        Ee = err_rows_dd(Ra, R)
        check("flushed tables (FLUSH=2^-60, M=10): dd vs arb inside bound incl. T_flush",
              len(b["eps_flush"]) > 0 and np.all(Ee <= b["R"]),
              f"flushed {sorted(b['eps_flush'])}; max err {Ee.max():.1e}; T_flush {b['Tflush'].max():.1e}; ratio {np.max(Ee/b['R']):.1e}")
    finally:
        DT.FLUSH = old


def t_ssrc():
    """v27 B12 (147 §2): the certified closure row uses the ARB-enclosed Oseen wake source; the float gal_bc
    ssrc (scipy quad) differs from it by ~1e-13, which moves row A at k = 0 by R |ds| |D| -- visible, so it
    must not be treated as exact.  dd(arb ssrc) vs arb(arb ssrc) stays inside the run-time bound."""
    import gal_bc
    M = 12
    S = DT.ssrc_arb(M)
    f = gal_bc.closure_for(M, 100.0, 65.0).ssrc
    gap = max(float(abs(acb(complex(f[i]).real, complex(f[i]).imag) - S[i]).upper()) for i in range(2 * M + 1))
    rad = max(float(acb(v).imag.rad()) for v in S)
    check("ssrc: arb enclosure tight (radius <= 1e-30) and float scipy ssrc NOT exact (gap > 1e-16)",
          rad <= 1e-30 and gap > 1e-16, f"radius {rad:.1e}; |float - arb| {gap:.1e}")
    core = core_of(1, 6, 2, 6)
    ch, cl = DD.make_state(core)
    Om = (0.42, 0.0)
    c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    Dd = DD.DDDefect(core, conv="fft")
    R, _ = Dd.residual(c, Om)
    Ra, _ = DD.arb_reference(core, ch, cl, Om)
    Ee = err_rows_dd(Ra, R)
    b = DB.runtime_bound(Dd, c, Om)
    check("ssrc=arb: dd vs arb inside run-time bound", np.all(Ee <= b["R"]), f"ratio {np.max(Ee/b['R']):.1e}")
    Rf, _ = DD.arb_reference(core, ch, cl, Om, ssrc="float")
    d = max(float(abs(acb(a) - acb(b_)).upper()) for a, b_ in zip(Ra.ravel(), Rf.ravel()))
    check("ssrc arb vs float changes the residual (row A, k=0) above the dd bound", d > 100 * b["R"].max(),
          f"{d:.1e} vs bound {b['R'].max():.1e}")


def t_ozaki():
    """v27 B12 (147 §3): error-free Ozaki contraction path (memory O(ns (P+Q) n)); dd-Ozaki vs arb inside the
    run-time bound (which charges the Ozaki coefficient as extra depth); exactness of the slice decomposition."""
    rng = np.random.default_rng(11)
    X = rng.standard_normal((7, 50)) * np.exp(-0.4 * np.arange(50))
    Xl = X * U * rng.uniform(-1, 1, X.shape)
    X, Xl = DD.fast_two_sum(X, Xl)
    rho = DD._oz_rho(50)
    sl, ns, emin = DD._oz_split_dd(X, Xl, rho)
    from fractions import Fraction
    ok = all(sum(Fraction(float(s[i, j])) for s in sl) == Fraction(float(X[i, j])) + Fraction(float(Xl[i, j]))
             for i in range(7) for j in range(50))
    ok2 = all(np.all(np.abs(s) <= 2 * (np.abs(X) + np.abs(Xl)) + 0) for s in sl)
    check("ozaki slices: exact decomposition of dd rows; |s_t| <= 2|x| elementwise", ok and ok2, f"ns={ns}")
    for (K, M, E, p) in ((2, 4, 2, 6), (1, 7, 3, 7)):
        core = core_of(K, M, E, p)
        ch, cl = DD.make_state(core)
        t = gf.d_tau(ch)
        ref = 1j * t / np.vdot(t, t).real
        Om = (0.42, 0.42 * 2.0 ** -55)
        c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
        Ra, _ = DD.arb_reference(core, ch, cl, Om, ref)
        Dd = DD.DDDefect(core, conv="fft", contract="ozaki")
        R, _ = Dd.residual(c, Om, ref, mchunk=3)
        Ee = err_rows_dd(Ra, R)
        mx = max(float(abs(acb(v)).mid()) for v in Ra.ravel())
        b = DB.runtime_bound(Dd, c, Om, ref, mchunk=3)
        R2, _ = DD.DDDefect(core, conv="fft").residual(c, Om, ref)
        dd2 = np.max(np.abs(R.c128() - R2.c128()))
        check(f"ozaki K={K} M={M}: dd-ozaki vs arb rel <= 1e-29, inside bound; agrees with dd tree path",
              Ee.max() / mx < 1e-29 and np.all(Ee <= b["R"]) and dd2 <= 1e-28 * mx,
              f"rel {Ee.max()/mx:.1e}; ratio {np.max(Ee/b['R']):.1e}; ozaki dL {b['depth']['ozaki_dL']} "
              f"(ns {b['depth']['ozaki']}); |oz - tree| {dd2:.1e}")


def t_velocity_form():
    """v27 B12 (103 l.39, 107 §3.3): the D rows are in VELOCITY form -- no P~ / 1_A term exists in the evaluated
    residual, and adding any gradient field grad pi (pi smooth, any m; pressure-slot perturbation) to (F_r, F_th)
    leaves every Galerkin row unchanged (tests Ay have f.n = 0 on both boundaries and are div-free), checked in
    ARB with the exact tables; plus a source audit that defect_dd has no pressure unknown."""
    import inspect
    src = inspect.getsource(DD.galerkin_rows) + inspect.getsource(DD.full_residual)
    check("velocity form: galerkin_rows/full_residual contain no P~/pressure-slot term",
          not any(w in src for w in ("Ptil", "ptil", "P_tilde", "1_A", "press")))
    core = core_of(0, 5, 3, 7)
    T = DT.arb_tables(core, "gauss")
    B = DD.ARB()
    Tb = DD.backend_tables(B, T=T)
    Ar, At = DD.test_fields_g(B, Tb, core.M)
    rq = [acb(v).real for v in DT.arb_tables(core, "gauss")["ri"]]
    W = Tb["W"]
    worst = 0.0
    scale = 0.0
    for m in (1, 2, 5):
        for kind in ("poly", "exp", "harm"):
            Fr = np.empty(len(rq), dtype=object)
            Ft = np.empty(len(rq), dtype=object)
            for q, ri in enumerate(rq):
                r = 1 / ri
                if kind == "poly":
                    pi, dpi = (r - 1) ** 2 * (100 - r), 2 * (r - 1) * (100 - r) - (r - 1) ** 2
                elif kind == "exp":
                    pi, dpi = (-r / 7).exp(), -(-r / 7).exp() / 7
                else:
                    pi, dpi = ri ** m, -m * ri ** (m + 1)
                Fr[q] = acb(dpi) * W[q]
                Ft[q] = acb(0, m) * pi * ri * W[q]
            R = np.sum(Fr[:, None] * B.conj(Ar[core.M + m]) + Ft[:, None] * B.conj(At[core.M + m]), axis=0)
            A_ = np.sum(np.vectorize(lambda z: abs(acb(z)))(Fr[:, None] * B.conj(Ar[core.M + m]))
                        + np.vectorize(lambda z: abs(acb(z)))(Ft[:, None] * B.conj(At[core.M + m])), axis=0)
            worst = max(worst, max(float(abs(acb(v)).upper()) for v in R))
            scale = max(scale, max(float(arb(v).mid()) for v in A_))
    check("velocity form: <grad pi, Ay> = 0 for all Galerkin test rows (arb, exact Gauss rule)",
          worst <= 1e-12 * scale, f"max |<grad pi, Ay>| {worst:.1e} vs |.|-scale {scale:.1e} "
          f"(ratio {worst/scale:.1e}; quadrature-exactness level, not roundoff)")


if __name__ == "__main__":
    if "--exact-body" in sys.argv:
        _exact_body()
        sys.exit(0 if all(OK) else 1)
    t0 = time.time()
    for f in (t_tables, t_misc, t_sync, t_dd, t_flush, t_exact_dtn, t_ssrc, t_ozaki, t_velocity_form):
        t = time.time()
        f()
        print(f"  ({f.__name__}: {time.time()-t:.1f}s)")
    print(f"{sum(OK)}/{len(OK)} passed ({time.time()-t0:.1f}s)")
    sys.exit(0 if all(OK) else 1)
