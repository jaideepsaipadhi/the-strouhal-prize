"""326 (a): EXACT k != 0 row-B DtN table at r = R, arb-enclosed -- the k != 0 extension of a313/dtnk0_313.py.

Object.  Harmonic k of the exterior Oseen vorticity: (nu Delta - d_x - i k Omega) om = 0 on r > R, om -> 0.  With
om = e^{lam x} W (lam = Re/4): (Delta - mu^2) W = 0, mu^2 = lam^2 + i k Omega / nu (Re mu > 0; gal_bc.mu_of), so
W = sum_n w_n K_n(mu r) e^{in th}.  Jacobi-Anger is applied to e^{+-lam R cos th} exactly as at k = 0 (the conjugation is by
the REAL lam, only G changes):
    X_k = lam C + T+ diag(G_n) T-,   G_n = mu K_n'(w)/K_n(w),  w = mu R,   (T+-) as in 313 (I_j(lam R), real),
and X_{k,M} := P_M X_k P_M is the exact DtN on band-limited traces (well-posed exterior Dirichlet problem, every k).
G is complex, X_k is complex; G is linear in X, so X_k = lam C + X[Re G] + i X[Im G] with the 313 machinery run twice
(real arb matrices, identical precision schedule).  Optional --deriv: dX_k/dOmega = X[Re dG] + i X[Im dG] (no lam C),
    dG_n/dOmega = (i k Re / (4 mu)) (w (1 - f_n^2) + n^2 / w),  f_n = G_n / mu    (Riccati form of the Bessel ODE).
Omega is the EXACT double given (meta 'Omega_hex'); the table is exact at that Omega only.

Bessel values (acb).  K_0(w), K_1(w) at boosted precision until rel_accuracy_bits >= top + 8 (cross-check: Wronskian
I_0 K_1 + I_1 K_0 = 1/w must overlap), then forward recurrence K_{n+1} = K_{n-1} + (2n/w) K_n (dominant direction; arb
tracks the error), checked against direct values at n = 2 and M.
TAIL (|n| > N, N >= |w|):  rho_n := K_{n+1}/K_n satisfies rho_n = 1/rho_{n-1} + 2n/w; if |rho_N| >= 1 (checked in arb)
then by induction |rho_n| >= 2n/|w| - 1 >= 1 for n > N, and |G_n| = |mu| |1/rho_{n-1} + rho_n| / 2 <= |mu| (1 + n/|w|).
With I_{j+1} <= (z/(2(j+1))) I_j (z = lam R) as in 313:
    sum_{|n|>N} <= 2 |mu| I_{N-M}^2 [ (1+N/|w|) x/(1-x) + x/(|w| (1-x)^2) ],  x = q^2, q = z/(2(N-M+1)),
and for dG:  |dG_n| <= (k Re/(4|mu|)) (|w| (1 + (1+n/|w|)^2) + n^2/|w|)  (|f_n| <= 1 + n/|w|), summed against x^i in closed
form.  Each bound is added to the radius of both the real and imaginary parts.
Output npz: X, Xrad (|X_true - X| <= Xrad entrywise, complex modulus), [dX, dXrad], meta.  Name: table_name(M,R,Re,k,Omega).

usage:  python3 dtnk_326.py build M R k Omega [Re=65] [--procs=2] [--deriv] [--out=FILE]
        python3 dtnk_326.py polytest M R [Re=65]   (complex G_n = lam((a+ia') + (b+ib') n^2): exact closed form, as 313)
"""
import sys, os, time, math, json
import numpy as np
from flint import arb, acb, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "a313"))
import dtnk0_313 as D0

LN2 = math.log(2.0)
VERSION = 1


def table_name(M, R, Re, k, Omega):
    return "dtnKarb_v%d_M%d_R%r_Re%r_k%d_Om%s.npz" % (VERSION, int(M), float(R), float(Re), int(k), float(Omega).hex())


def _sumpoly(c, N, x):
    """sum_{i>=1} P(N+i) x^i for P(n) = c0 + c1 n + c2 n^2 (all arb, 0 < x < 1)."""
    S0 = x / (1 - x)
    S1 = x / (1 - x) ** 2
    S2 = x * (1 + x) / (1 - x) ** 3
    c0, c1, c2 = c
    return (c0 + c1 * N + c2 * N * N) * S0 + (c1 + 2 * c2 * N) * S1 + c2 * S2


def _assemble(PE, PO, I, G0, M, lamC, tail):
    half = arb(1) / 2
    Xa = {}
    for m in range(M + 1):
        for mp in range(M + 1):
            n0 = I[m] * G0 * I[mp] * (1 if mp % 2 == 0 else -1)
            vp = n0 + half * (PE[m][mp] + PO[m][mp])
            vm = n0 + half * (PE[m][mp] - PO[m][mp])
            for (mm, val) in ((mp, vp), (-mp, vm)):
                if lamC is not None and abs(m - mm) == 1:
                    val = val + lamC * half
                Xa[(m, mm)] = val + arb(0, tail)
    for m in range(1, M + 1):
        for mm in range(-M, M + 1):
            Xa[(-m, -mm)] = Xa[(m, mm)]
    return Xa


def _products(G, I, M, top, groups, procs):
    D0._S.update(I=I, G=G, M=M, top=top)
    res = D0._run_chunks(groups, procs)
    ctx.prec = top
    PE = [[arb(0)] * (M + 1) for _ in range(M + 1)]
    PO = [[arb(0)] * (M + 1) for _ in range(M + 1)]
    for (se, so) in res:
        for i in range(M + 1):
            for j in range(M + 1):
                PE[i][j] = PE[i][j] + arb(se[i][j])
                PO[i][j] = PO[i][j] + arb(so[i][j])
    return PE, PO


def _to_float(XR, XI, M):
    Nn = 2 * M + 1
    Xm = np.zeros((Nn, Nn), complex)
    Xr = np.zeros((Nn, Nn))
    for (m, mm), vr in XR.items():
        vi = XI[(m, mm)]
        fr, fi = float(vr.mid()), float(vi.mid())
        Xm[M + m, M + mm] = complex(fr, fi)
        er = float(abs(vr - arb(fr)).upper())
        ei = float(abs(vi - arb(fi)).upper())
        Xr[M + m, M + mm] = math.hypot(er, ei) * (1 + 1e-12) + 1e-300
    return Xm, Xr


def build(M, R, k, Omega, Re=65.0, procs=2, deriv=False, gpoly=None, verbose=True, chunk=256):
    t0 = time.time()
    M, k, Omega = int(M), int(k), float(Omega)
    Rs, Res = repr(float(R)), repr(float(Re))
    zf = float(Re) * float(R) / 4.0
    lamf = float(Re) / 4
    muf = complex(np.sqrt(lamf * lamf + 1j * k * Omega * float(Re) / 2 + 0j))
    wf = abs(muf) * float(R)
    N = max(M + int(zf / 2) + 2, int(wf) + 2)
    while 2 * D0.logI(N - M, zf) + math.log(4 * abs(muf) * (1 + N / wf) * (1 + (k * float(Re) * wf if deriv else 0))) > -100 * LN2:
        N += 16
    J = N + M + 2
    top = int(2 * zf / LN2 + 2 * math.log2(N + 2) + 240)
    ctx.prec = top
    lam = arb(Res) / 4
    z = lam * arb(Rs)
    Om = arb(Omega)                                   # exact double
    I = [None] * (J + 2)
    I[J + 1] = z.bessel_i(J + 1)
    I[J] = z.bessel_i(J)
    for j in range(J, 0, -1):
        I[j - 1] = I[j + 1] + (2 * j) * I[j] / z
    for jj in (0, 1, M, min(J, 2 * M + 7)):
        if not z.bessel_i(jj).overlaps(I[jj]):
            raise RuntimeError("I_%d recurrence does not overlap direct arb value" % jj)
    if gpoly is None:
        mu = (acb(lam * lam) + acb(0, k * Om * arb(Res) / 2)).sqrt()      # principal sqrt: Re mu > 0
        if not mu.real > 0:
            raise RuntimeError("Re mu not > 0")
        w = mu * arb(Rs)
        bp = top + int(2 * zf / LN2) + 64
        while True:
            ctx.prec = bp
            mub = (acb(arb(Res) / 4) ** 2 + acb(0, k * arb(Omega) * arb(Res) / 2)).sqrt()
            wb = mub * arb(Rs)
            K0, K1 = wb.bessel_k(0), wb.bessel_k(1)
            if K0.rel_accuracy_bits() >= top + 8 and K1.rel_accuracy_bits() >= top + 8:
                break
            bp += int(zf / LN2) + 64
            if bp > 8 * top:
                raise RuntimeError("acb bessel_k did not reach the required accuracy")
        I0w, I1w = wb.bessel_i(0), wb.bessel_i(1)
        wr = I0w * K1 + I1w * K0 - 1 / wb
        ctx.prec = top
        if not wr.overlaps(acb(0)):
            raise RuntimeError("Wronskian check failed")
        K = [None] * (N + 2)
        K[0], K[1] = +K0, +K1
        for n in range(1, N + 1):
            K[n + 1] = K[n - 1] + (2 * n) * K[n] / w
        for nn in (2, M):
            ctx.prec = bp
            kd = wb.bessel_k(nn)
            ctx.prec = top
            if not kd.overlaps(K[nn]):
                raise RuntimeError("K_%d recurrence does not overlap direct value" % nn)
        rhoN = K[N + 1] / K[N]
        if not (abs(rhoN) >= 1) or not (N >= wf + 1):
            raise RuntimeError("tail induction hypothesis fails (|rho_N| >= 1, N >= |w|)")
        Gc = [-mu * K[1] / K[0]] + [-mu * (K[n - 1] + K[n + 1]) / (2 * K[n]) for n in range(1, N + 1)]
        del K
        amu, aw = abs(mu), abs(w)
        if deriv:
            pref = acb(0, k * arb(Res) / 4) / mu
            dGc = [pref * (w * (1 - (g / mu) ** 2) + acb(n * n) / w) for n, g in enumerate(Gc)]
    else:
        (a, ai), (b, bi) = gpoly
        Gc = [lam * (acb(a, ai) + acb(b, bi) * n * n) for n in range(N + 1)]
        deriv = False
    q = z / (2 * (N - M + 1))
    if not (q < 1):
        raise RuntimeError("tail ratio q >= 1")
    x = q * q
    if gpoly is None:
        tail = 2 * amu * I[N - M] ** 2 * ((1 + arb(N) / aw) * x / (1 - x) + x / (aw * (1 - x) ** 2))
        if deriv:
            cf = arb(k) * arb(Res) / (4 * amu)       # |dG_n| <= cf (|w|(1 + (1+n/|w|)^2) + n^2/|w|) = c0 + c1 n + c2 n^2
            c0, c1, c2 = cf * 2 * aw, cf * 2, cf * 2 / aw
            dtail = 2 * I[N - M] ** 2 * _sumpoly((c0, c1, c2), arb(N), x)
    else:
        ga, gb = abs(acb(a, ai)), abs(acb(b, bi))
        tail = 2 * I[N - M] ** 2 * lam * _sumpoly((ga, arb(0), gb), arb(N), x)
    tail_f = float(tail.upper())
    dtail_f = float(dtail.upper()) if deriv else 0.0
    if verbose:
        print("[326 build] M=%d R=%s Re=%s k=%d Omega=%r (%s) z=%.6g |w|=%.6g N=%d top=%d bits tail<=%.2e%s [%.1fs]"
              % (M, Rs, Res, k, Omega, Omega.hex(), zf, wf, N, top, tail_f,
                 (" dtail<=%.2e" % dtail_f) if deriv else "", time.time() - t0), flush=True)
    gscale = abs(muf) / lamf * (1 + (k * float(Re) * wf if deriv else 0))
    chunks = []
    na = 1
    while na <= N:
        nb = min(N, na + chunk - 1)
        jmin = max(0, na - M)
        mag = 2 * D0.logI(jmin, zf) + math.log(4 * lamf * gscale * (1 + nb / min(zf, wf)) ** 2 * (nb - na + 1) + 1)
        p = int(min(top, max(160, mag / LN2 + 180)))
        chunks.append((na, nb, p))
        na = nb + 1
    cost = lambda c: (c[1] - c[0] + 1) * c[2] ** 1.6
    groups = [[] for _ in range(max(1, procs))]
    load = [0.0] * len(groups)
    for c in sorted(chunks, key=cost, reverse=True):
        i = int(np.argmin(load))
        groups[i].append(c)
        load[i] += cost(c)
    comps = [("X.re", [g.real for g in Gc], lam, tail_f), ("X.im", [g.imag for g in Gc], None, tail_f)]
    if deriv:
        comps += [("dX.re", [g.real for g in dGc], None, dtail_f), ("dX.im", [g.imag for g in dGc], None, dtail_f)]
    A = {}
    for name, G, lC, tl in comps:
        t1 = time.time()
        PE, PO = _products(G, I, M, top, groups, procs)
        A[name] = _assemble(PE, PO, I, G[0], M, lC, tl)
        if verbose:
            print("[326 build]   %s: %d chunks prec %d..%d, %d procs [%.1fs]" % (name, len(chunks), min(c[2] for c in chunks),
                  max(c[2] for c in chunks), len(groups), time.time() - t1), flush=True)
    Xm, Xr = _to_float(A["X.re"], A["X.im"], M)
    out = dict(X=Xm, Xrad=Xr)
    if deriv:
        dXm, dXr = _to_float(A["dX.re"], A["dX.im"], M)
        out.update(dX=dXm, dXrad=dXr)
    meta = dict(M=M, R=float(R), Re=float(Re), k=k, Omega=Omega, Omega_hex=Omega.hex(), z=zf, absw=wf, N=N, J=J,
                top_prec=top, tail=tail_f, dtail=dtail_f, deriv=bool(deriv), version=VERSION,
                gpoly=[list(gpoly[0]), list(gpoly[1])] if gpoly is not None else None, seconds=time.time() - t0,
                max_rad=float(Xr.max()), max_abs=float(np.abs(Xm).max()))
    if deriv:
        meta.update(max_drad=float(out["dXrad"].max()), max_dabs=float(np.abs(out["dX"]).max()))
    if verbose:
        print("[326 build] done: max|X| %.6g  max rad %.3e%s  [%.1fs]" % (meta["max_abs"], meta["max_rad"],
              ("  max|dX| %.4g max drad %.3e" % (meta["max_dabs"], meta["max_drad"])) if deriv else "", meta["seconds"]),
              flush=True)
    return out, meta, A


def save(fn, out, meta):
    os.makedirs(os.path.dirname(os.path.abspath(fn)), exist_ok=True)
    tmp = fn[:-4] + ".%d.tmp.npz" % os.getpid()
    np.savez(tmp, meta=json.dumps(meta), **out)
    os.replace(tmp, fn)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a.split("=")[0]: (a.split("=")[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    procs = int(opts.get("--procs", "2"))
    if not args:
        print(__doc__)
        sys.exit(2)
    if args[0] == "build":
        M, R, k = int(args[1]), float(args[2]), int(args[3])
        Om = float.fromhex(args[4]) if args[4].lower().startswith(('0x', '-0x')) else float(args[4])
        Re = float(args[5]) if len(args) > 5 else 65.0
        out, meta, _ = build(M, R, k, Om, Re, procs=procs, deriv="--deriv" in opts)
        fn = opts.get("--out") or os.path.join(D0.default_cache(), table_name(M, R, Re, k, Om))
        save(fn, out, meta)
        print("[326 build] wrote", fn, flush=True)
    elif args[0] == "polytest":
        M, R = int(args[1]), float(args[2])
        Re = float(args[3]) if len(args) > 3 else 65.0
        zf = Re * R / 4
        gp = ((-1.0, 0.3), (0.5 / zf ** 2, -0.2 / zf ** 2))
        out, meta, A = build(M, R, 1, 0.0, Re, procs=procs, gpoly=gp)
        ctx.prec = meta["top_prec"]
        lam = arb(repr(Re)) / 4
        z = lam * arb(repr(R))
        Er = D0.poly_exact(M, z, lam, gp[0][0], gp[1][0])               # real part incl. lam C
        Ei = D0.poly_exact(M, z, lam, gp[0][1], gp[1][1])               # imag part (subtract its lam C)
        ok, err = True, 0.0
        for key in Er:
            ei = Ei[key] - (lam / 2 if abs(key[0] - key[1]) == 1 else 0)
            ok &= A["X.re"][key].overlaps(Er[key]) and A["X.im"][key].overlaps(ei)
            err = max(err, float(abs(A["X.re"][key] - Er[key]).upper()), float(abs(A["X.im"][key] - ei).upper()))
        print("[326 polytest] M=%d R=%g complex G_n = lam((%g%+gi) + (%.3e%+.3ei) n^2): all entries overlap exact: %s; "
              "max |X_arb - X_exact| <= %.3e (rigorous); max rad %.3e; max|X| %.4g" % (
                  M, R, gp[0][0], gp[0][1], gp[1][0], gp[1][1], ok, err, meta["max_rad"], meta["max_abs"]), flush=True)
    else:
        print(__doc__)
        sys.exit(2)
