"""313 (a): EXACT k = 0 row-B DtN table at r = R, arb-enclosed (python-flint), for gal_bc GAL_DTN_K0=arb.

Object.  k = 0 exterior Oseen vorticity: (nu Delta - d_x) om = 0 on r > R, om -> 0.  With om = e^{lam x} W, lam = Re/4,
(Delta - lam^2) W = 0, W = sum_n w_n K_n(lam r) e^{in th}.  On r = R (z = lam R):
    om_r = lam cos(th) om + e^{z cos th} (G W),   W = e^{-z cos th} om,   G = diag(G_n),  G_n = lam K_n'(z)/K_n(z).
Jacobi-Anger: e^{+-z cos th} = sum_j (+-1)^j I_j(z) e^{ij th}.  Hence, on Fourier coefficients (all n in Z),
    X = lam C + T+ G T-,   C = (shift_+1 + shift_-1)/2,  (T+)_{mn} = I_{|m-n|}(z),  (T-)_{nm'} = (-1)^{n-m'} I_{|n-m'|}(z).
The table is X_M := P_M X P_M (|m|, |m'| <= M): for EVERY band-limited trace om (|m| <= M) the decaying exterior field with
that trace (the exterior Dirichlet problem is well posed) has P_M om_r = X_M om EXACTLY.  So row B := R (om_r - X_M om) is
exact on the Galerkin trace space; nothing is fitted, no pseudo-inverse, no rank truncation (contrast exact_dtn).

Evaluation.  The n-sum cancels from e^{2z}/(2 pi z) to O(lam) (T+ T- = I), so it is done in arb at
prec ~ 2z/ln2 + 160 bits (z = 4875 at R = 300, Re = 65: ~14.3k bits), with n folded (+-n) into even/odd blocks
(X commutes with th -> -th; X real).  Truncation |n| <= N is bounded rigorously (tail, sec. TAIL) and added to every
radius.  I_j by backward recurrence from arb bessel_i(J), bessel_i(J+1) (all terms positive: no cancellation), K_n by
forward recurrence from arb bessel_k(0), bessel_k(1) (positive), both cross-checked against direct arb values.
TAIL:  for |n| > N >= M + z/2:  |G_n| <= lam (1 + n/z)  [K_{n-1} <= K_n <= K_{n+1} = K_{n-1} + (2n/z) K_n],
       I_{j+1} <= z/(2(j+1)) I_j  [I_j - I_{j+2} = (2(j+1)/z) I_{j+1} > 0],  I_j decreasing in j, |m-n|, |n-m'| >= n - M:
       sum_{|n|>N} <= 2 lam I_{N-M}(z)^2 [ (1+N/z) q^2/(1-q^2) + q^2/(z (1-q^2)^2) ],  q = z/(2(N-M+1)).
Output (npz): X (2M+1)^2 float64 = midpoints rounded, Xrad = rigorous upper bound of |X_true - X| entrywise (arb radius +
tail + float rounding), meta.  gal_bc loads it from GAL_DTN_CACHE as dtnK0arb_v1_M{M}_R{R}_Re{Re}.npz.

usage:  python3 dtnk0_313.py build M R [Re=65] [--procs 2] [--out FILE]
        python3 dtnk0_313.py polytest M R [Re=65]    (same machinery with G_n := lam(a + b n^2): exact closed form known)
"""
import sys, os, time, math, json
import numpy as np
from flint import arb, arb_mat, ctx

HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.join(HERE, "..", "gal")
LN2 = math.log(2.0)
VERSION = 1


def logI(j, z):
    """float Debye estimate of log I_j(z) (only used to choose N and the per-chunk precision; rigour comes from arb)."""
    s = math.hypot(j, z)
    return s - j * math.asinh(j / z) - 0.5 * math.log(2 * math.pi * s)


def table_name(M, R, Re):
    return "dtnK0arb_v%d_M%d_R%r_Re%r.npz" % (VERSION, int(M), float(R), float(Re))


def default_cache():
    return os.environ.get("GAL_DTN_CACHE", os.path.join(GAL, "_dtncache"))


# ------------------------------------------------------------------ worker state (inherited through fork)
_S = {}


def _chunk_products(chunks):
    """sum over the given n-chunks of E E' and O O' ((M+1)x(M+1) arb matrices at top precision) -> serialised."""
    I, G, M, top = _S["I"], _S["G"], _S["M"], _S["top"]
    PE = PO = None
    for (na, nb, p) in chunks:
        ctx.prec = p
        ns = range(na, nb + 1)
        E = arb_mat([[+(I[abs(m - n)] + I[m + n]) for n in ns] for m in range(M + 1)])
        O = arb_mat([[+(I[abs(m - n)] - I[m + n]) for n in ns] for m in range(M + 1)])
        Ep, Op = [], []
        for n in ns:
            g = G[n] if (n % 2 == 0) else -G[n]
            re, ro = [], []
            for mp in range(M + 1):
                s = g if (mp % 2 == 0) else -g
                a, b = I[abs(n - mp)], I[n + mp]
                re.append(s * (a + b))
                ro.append(s * (a - b))
            Ep.append(re)
            Op.append(ro)
        CE = E * arb_mat(Ep)
        CO = O * arb_mat(Op)
        ctx.prec = top
        PE = CE if PE is None else PE + CE
        PO = CO if PO is None else PO + CO
    dig = int(top * 0.30103) + 12
    ser = lambda A: [[A[i, j].str(dig, radius=True, more=True) for j in range(M + 1)] for i in range(M + 1)]
    return ser(PE), ser(PO)


def _run_chunks(groups, procs):
    if procs <= 1:
        return [_chunk_products(g) for g in groups]
    import multiprocessing as mp
    with mp.get_context("fork").Pool(procs) as pool:
        return pool.map(_chunk_products, groups)


def build(M, R, Re=65.0, procs=2, gpoly=None, verbose=True, chunk=256):
    """returns (Xmid float (2M+1)^2, Xrad float (2M+1)^2, meta dict, Xarb list-of-lists of arb (rows m=-M..M))."""
    t0 = time.time()
    M = int(M)
    Rs, Res = repr(float(R)), repr(float(Re))
    zf = float(Re) * float(R) / 4.0
    # ---- choose N (float estimate; the tail is then bounded in arb and must come out < 2^-100)
    N = M + int(zf / 2) + 2
    while 2 * logI(N - M, zf) + math.log(4 * (float(Re) / 4) * (1 + N / zf)) > -100 * LN2:
        N += 16
    J = N + M + 2
    top = int(2 * zf / LN2 + 2 * math.log2(N + 2) + 200)
    ctx.prec = top
    lam = arb(Res) / 4
    z = lam * arb(Rs)
    # ---- I_j(z), j = 0..J+1: backward recurrence (positive terms), checked against direct values
    I = [None] * (J + 2)
    I[J + 1] = z.bessel_i(J + 1)
    I[J] = z.bessel_i(J)
    for j in range(J, 0, -1):
        I[j - 1] = I[j + 1] + (2 * j) * I[j] / z
    for jj in (0, 1, M, min(J, 2 * M + 7)):
        d = z.bessel_i(jj)
        if not d.overlaps(I[jj]):
            raise RuntimeError("I_%d recurrence does not overlap direct arb value" % jj)
    # ---- G_n, n = 0..N
    if gpoly is None:
        K = [None] * (N + 2)
        # arb's K_nu(z) loses ~2z/ln2 bits at large z (internal cancellation): evaluate the two seeds at boosted
        # precision until their relative radius is below 2^-(top-8), then recur at top precision.
        # (arb's bessel_k at integer order 1 can stall near prec ~ 2z/ln2, so K_1 comes from the Wronskian
        #  I_0 K_1 + I_1 K_0 = 1/z, which has no cancellation: both terms ~ 1/(2z).)
        bp = top + int(2 * zf / LN2) + 64
        while True:
            ctx.prec = bp
            zb = (arb(Res) / 4) * arb(Rs)
            K0 = zb.bessel_k(0)
            if K0.rel_accuracy_bits() >= top + 8:
                break
            bp += int(zf / LN2) + 64
        ctx.prec = top
        K[0] = +K0
        K[1] = (1 / z - I[1] * K[0]) / I[0]
        for n in range(1, N + 1):
            K[n + 1] = K[n - 1] + (2 * n) * K[n] / z
        for nn in (2, M):
            ctx.prec = bp
            kd = zb.bessel_k(nn)
            ctx.prec = top
            if not kd.overlaps(K[nn]):
                raise RuntimeError("K_%d recurrence does not overlap direct arb value" % nn)
        G = [-lam * K[1] / K[0]] + [-lam * (K[n - 1] + K[n + 1]) / (2 * K[n]) for n in range(1, N + 1)]
        gsup = lambda n: lam * (1 + arb(n) / z)
    else:
        a, b = gpoly
        G = [lam * (arb(a) + arb(b) * n * n) for n in range(N + 1)]
        gsup = lambda n: lam * (abs(arb(a)) + abs(arb(b)) * n * n)
    # ---- rigorous tail |n| > N (for gpoly the polynomial growth is absorbed by a cruder geometric bound)
    q = z / (2 * (N - M + 1))
    if not (q < 1):
        raise RuntimeError("tail ratio q >= 1")
    q2 = q * q
    if gpoly is None:
        tail = 2 * lam * I[N - M] ** 2 * ((1 + arb(N) / z) * q2 / (1 - q2) + q2 / (z * (1 - q2) ** 2))
    else:
        s = arb(0)
        qq = arb(1)
        for i in range(1, 400):
            qq = qq * q2
            s = s + gsup(N + i) * qq
        tail = 2 * I[N - M] ** 2 * (s + gsup(N + 400) * qq * q2 / (1 - q2) * 400 ** 2)
    tail_f = float(tail.upper())
    if verbose:
        print("[313 build] M=%d R=%s Re=%s z=%.6g  N=%d J=%d top prec=%d bits  tail <= %.3e   [%.1fs]"
              % (M, Rs, Res, zf, N, J, top, tail_f, time.time() - t0), flush=True)
    # ---- chunk schedule n = 1..N with per-chunk precision
    chunks = []
    na = 1
    while na <= N:
        nb = min(N, na + chunk - 1)
        jmin = max(0, na - M)
        mag = 2 * logI(jmin, zf) + math.log(4 * (float(Re) / 4) * (1 + nb / zf) * (nb - na + 1) + 1) if gpoly is None else \
            2 * logI(jmin, zf) + math.log(4 * (float(Re) / 4) * (abs(gpoly[0]) + abs(gpoly[1]) * nb * nb) * (nb - na + 1) + 1)
        p = int(min(top, max(128, mag / LN2 + 140)))
        chunks.append((na, nb, p))
        na = nb + 1
    # balance by cost ~ (M+1)^2 * size * p^1.6
    cost = lambda c: (c[1] - c[0] + 1) * c[2] ** 1.6
    groups = [[] for _ in range(max(1, procs))]
    load = [0.0] * len(groups)
    for c in sorted(chunks, key=cost, reverse=True):
        i = int(np.argmin(load))
        groups[i].append(c)
        load[i] += cost(c)
    _S.update(I=I, G=G, M=M, top=top)
    if verbose:
        print("[313 build] %d chunks, prec %d..%d bits, %d procs" % (len(chunks), min(c[2] for c in chunks),
              max(c[2] for c in chunks), len(groups)), flush=True)
    res = _run_chunks(groups, procs)
    ctx.prec = top
    PE = [[arb(0)] * (M + 1) for _ in range(M + 1)]
    PO = [[arb(0)] * (M + 1) for _ in range(M + 1)]
    for (se, so) in res:
        for i in range(M + 1):
            for j in range(M + 1):
                PE[i][j] = PE[i][j] + arb(se[i][j])
                PO[i][j] = PO[i][j] + arb(so[i][j])
    # ---- assemble rows m = 0..M, columns m' = -M..M, then m -> -m by symmetry
    half = arb(1) / 2
    Xa = {}
    for m in range(M + 1):
        for mp in range(M + 1):
            n0 = I[m] * G[0] * I[mp] * (1 if mp % 2 == 0 else -1)
            vp = n0 + half * (PE[m][mp] + PO[m][mp])
            vm = n0 + half * (PE[m][mp] - PO[m][mp])
            for (mm, val) in ((mp, vp), (-mp, vm)):
                if abs(m - mm) == 1:
                    val = val + lam * half
                Xa[(m, mm)] = val + arb(0, tail_f)          # tail added to the radius
    for m in range(1, M + 1):
        for mm in range(-M, M + 1):
            Xa[(-m, -mm)] = Xa[(m, mm)]
    Nn = 2 * M + 1
    Xmid = np.zeros((Nn, Nn))
    Xrad = np.zeros((Nn, Nn))
    for (m, mm), v in Xa.items():
        f = float(v.mid())
        Xmid[M + m, M + mm] = f
        Xrad[M + m, M + mm] = float(abs(v - arb(f)).upper()) * (1 + 1e-12) + 1e-300
    meta = dict(M=M, R=float(R), Re=float(Re), z=zf, N=N, J=J, top_prec=top, tail=tail_f, version=VERSION,
                gpoly=list(gpoly) if gpoly is not None else None, seconds=time.time() - t0,
                max_rad=float(Xrad.max()), max_abs=float(np.abs(Xmid).max()))
    if verbose:
        print("[313 build] done: max|X| = %.6g  max rad = %.3e  [%.1fs]" % (meta["max_abs"], meta["max_rad"],
              meta["seconds"]), flush=True)
    return Xmid, Xrad, meta, Xa


def save(fn, Xmid, Xrad, meta):
    os.makedirs(os.path.dirname(os.path.abspath(fn)), exist_ok=True)
    tmp = fn[:-4] + ".%d.tmp.npz" % os.getpid()
    np.savez(tmp, X=Xmid, Xrad=Xrad, meta=json.dumps(meta))
    os.replace(tmp, fn)


def poly_exact(M, z, lam, a, b):
    """exact X for G_n = lam (a + b n^2):  lam C + lam (a I + b Dt^2),  Dt = e^{z cos} D e^{-z cos} = D - i z sin(th),
    D = diag(m).  In m-space (-i z sin) f)_m = -(z/2)(f_{m-1} - f_{m+1}).  Computed in arb on |m| <= M+1, exact."""
    P = M + 1
    idx = range(-P, P + 1)
    Dt = {}
    for m in idx:
        for mm in idx:
            v = arb(m) if m == mm else arb(0)
            if mm == m - 1:
                v = v - z / 2
            if mm == m + 1:
                v = v + z / 2
            Dt[(m, mm)] = v
    out = {}
    for m in range(-M, M + 1):
        for mm in range(-M, M + 1):
            s = sum((Dt[(m, k)] * Dt[(k, mm)] for k in range(max(-P, m - 1), min(P, m + 1) + 1)), arb(0))
            v = lam * (arb(b) * s + (arb(a) if m == mm else arb(0)))
            if abs(m - mm) == 1:
                v = v + lam / 2
            out[(m, mm)] = v
    return out


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = {a.split("=")[0]: (a.split("=")[1] if "=" in a else "1") for a in sys.argv[1:] if a.startswith("--")}
    procs = int(opts.get("--procs", "2"))
    if not args:
        print(__doc__)
        sys.exit(2)
    mode, M, R = args[0], int(args[1]), float(args[2])
    Re = float(args[3]) if len(args) > 3 else 65.0
    if mode == "build":
        Xmid, Xrad, meta, _ = build(M, R, Re, procs=procs)
        fn = opts.get("--out") or os.path.join(default_cache(), table_name(M, R, Re))
        save(fn, Xmid, Xrad, meta)
        print("[313 build] wrote", fn, flush=True)
    elif mode == "polytest":
        zf = Re * R / 4
        a, b = -1.0, 0.5 / zf ** 2
        Xmid, Xrad, meta, Xa = build(M, R, Re, procs=procs, gpoly=(a, b))
        ctx.prec = meta["top_prec"]
        lam = arb(repr(Re)) / 4
        z = lam * arb(repr(R))
        Ex = poly_exact(M, z, lam, a, b)
        err = max(float(abs(Xa[k] - Ex[k]).upper()) for k in Ex)
        mid = max(abs(Xmid[M + m, M + mm] - float(Ex[(m, mm)].mid())) for (m, mm) in Ex)
        ok = all(Xa[k].overlaps(Ex[k]) for k in Ex)
        print("[313 polytest] M=%d R=%g z=%g: G_n = lam(%g + %.3e n^2): all entries overlap exact: %s;  "
              "max |X_arb - X_exact| <= %.3e (rigorous);  max float-mid diff %.3e;  max rad %.3e;  max|X| %.4g"
              % (M, R, zf, a, b, ok, err, mid, meta["max_rad"], meta["max_abs"]), flush=True)
    else:
        print(__doc__)
        sys.exit(2)
