"""gal_seed_spec.py -- spec_core psi-omega collocation orbit -> Galerkin seed x = [gf.pack(c, -1).ravel(), Omega].

Also the SHARED seed-output layer used by gal_seed_ff.py: target radial basis (layout / explicit mesh, lift on/off),
packed output, and `verify` (gal_core residual of the seed, by |k| and m-band).  See API.md "gal_seed_spec.py".

spec_core conventions (/root/cyl/prod/spec_core.py): x = [psi, om (NT,Nx,Np), D, Om, Re]; psi TOTAL stream function
(psi = psi_xi = 0 at xi = 0); xi = ln r on CGL nodes; phi uniform, theta = phi - a(xi) sin phi; tau = 2 pi l/NT; St = Om/pi.

BUILT FROM PSI ONLY.  The stored omega is never used to build the seed (only compared in --diag).
WALL (the "28x" discrepancy, API.md): spec_core.resid REPLACES the wall rows -- G[:,0,:] = psi (Poisson row dropped)
and F[:,0,:] = psi_xi.  Nothing ties the collocated psi's wall curvature to omega, and on an under-resolved orbit the
Chebyshev truncation (tau) error of psi lands in psi_xixi(0): -Lap psi(wall) is 28x the stored omega on orbit65_N24
(12x on N40), while at every interior node -Lap psi = omega to 1e-10 (G rows hold) -- NOT a units, base-flow or sign
mismatch (same sign, same E2 factor, psi TOTAL in both).  wall='interior' (default) sets the seed's wall curvature from
psi alone: -Lap psi at interior nodes 1..nw extrapolated to xi = 0 at fixed phi (degree nw-1), and psi_rr(1) is
constrained to it (at r = 1, psi = psi_r = 0 => -Lap psi = -psi_rr).  Agrees with the stored wall omega to 1.0e-3 (N40)
/ 7.6e-2 (N24, unconverged orbit).  wall='psi': plain projection (inherits the tau error if the basis resolves it).

Method: time FFT, Chebyshev in xi, Fourier in phi -> exact interpolant at (Gauss points r_q, uniform theta), warp
inverted by Newton; theta-FFT -> m; psi_base (gal_bc.psi_base_radial f(r) sin theta) removed exactly on m = +-1;
weighted least squares (QR, L2(r dr) at the basis Gauss points) per (k, m); P_S, make_real; pad/truncate to the
target (K, M); pack.

CLI  python3 gal_seed_spec.py ORBIT.npy N Np K_orbit TARGET [--wall interior|psi] [--verify [KV,MV]] --out x0.npz
  TARGET: --size E,p,M,K (layout core = gal_core.make_basis(E, p), honours GAL_LIFT)  |  --layout doc80|doc80_small
          [--M --K] [--lift|--no-lift]  |  --layout geom --E --p --M --K [--lift]  |  --elems FILE --M --K [--lift]
          legacy (run_gal.sh): --M --E --p [--K] == --size E,p,M,K (K default = orbit K)
  output: npz {x, meta(json)} = gal_newton checkpoint layout; gal_bc.py seed2x passes it through unchanged.
"""
import sys, os, argparse, time, json
import numpy as np
from scipy.linalg import qr, solve_triangular

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
SPEC_DIR = os.environ.get('SPEC_CORE_DIR', '/root/cyl/prod')
if SPEC_DIR not in sys.path:
    sys.path.append(SPEC_DIR)
import gal_basis
import gal_fourier as gf

LIFT_DELTA = 1.0 / 128.0
LAYOUTS = ('core', 'geom', 'doc80', 'doc80_small')


def log(*a):
    print('[seed]', *a, flush=True)


def rss_gb():
    try:
        import resource
        return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20
    except Exception:                                                    # noqa
        return float('nan')


# ================================================================== base flow
def _standin_base(r, d=0):
    r = np.asarray(r, float)
    return [r - 2 + 1 / r, 1 - 1 / r**2, 2 / r**3, -6 / r**4][d]


def get_base():
    """(f, src): psi_base = f(r) sin(theta); gal_bc.psi_base_radial if importable."""
    try:
        import gal_bc
        return gal_bc.psi_base_radial, 'gal_bc.psi_base_radial'
    except (ImportError, AttributeError):
        return _standin_base, 'STAND-IN r-2+1/r'


# ================================================================== target basis / packed output
def env_lift():
    return os.environ.get('GAL_LIFT', '0') != '0'


def target_basis(layout='core', E=None, p=None, lift=None, elems=None):
    """RadialBasis for the seed target.
    core        : exactly gal_core.make_basis(E, p) (uniform_geometric(E) [+ lift element [100-1/128,100], p=5]);
                  lift=None follows GAL_LIFT like gal_core; an explicit lift differing from GAL_LIFT is refused.
    geom        : same mesh, lift chosen freely.
    doc80       : RadialBasis.from_layout('doc80') (28 elems, p 18..64, dyadic nodes) + lift (29 elems, n = 1452);
                  lift=False keeps 28 elements.   doc80_small: same nodes, p x 1/8 (n = 145 with lift).
    elems       : explicit [(a, b), ...] with p (int or list) -- overrides layout (lift splits the last element)."""
    if elems is not None:
        el = [tuple(map(float, e)) for e in elems]
        return gal_basis.RadialBasis(el, p, lift_delta=LIFT_DELTA if lift else None)
    if layout in ('doc80', 'doc80_small'):
        return gal_basis.RadialBasis.from_layout(layout, delta=LIFT_DELTA if (lift is None or lift) else None)
    if E is None or p is None:
        raise SystemExit(f'layout {layout} needs E and p (--size E,p,M,K or --E/--p)')
    if layout == 'core':
        if lift is not None and bool(lift) != env_lift():
            raise SystemExit(f'layout core: lift={bool(lift)} but GAL_LIFT={int(env_lift())}; gal_core would build a '
                             'different basis. Set GAL_LIFT=%d (or use --layout geom).' % int(bool(lift)))
        lift = env_lift()
    elif layout != 'geom':
        raise SystemExit(f'unknown layout {layout!r}; choose from {LAYOUTS}')
    if lift:  # identical construction to gal_core.make_basis with GAL_LIFT=1
        el = gal_basis.uniform_geometric(E, 100.0 - LIFT_DELTA) + [(100.0 - LIFT_DELTA, 100.0)]
        return gal_basis.RadialBasis(el, [p] * E + [5])
    return gal_basis.RadialBasis(gal_basis.uniform_geometric(E), p)


def load_elems(path):
    """text rows 'a b p' (or json [[a,b,p],...]) -> (elems, p_list)."""
    if not os.path.isfile(path):
        raise SystemExit(f'--elems file {path} not found')
    rows = json.load(open(path)) if path.endswith('.json') else np.loadtxt(path, ndmin=2).tolist()
    if not rows or len(rows[0]) < 3:
        raise SystemExit(f'{path}: want rows "a b p"')
    return [(float(r[0]), float(r[1])) for r in rows], [int(r[2]) for r in rows]


def parse_size4(size):
    try:
        E, p, M, K = [int(s) for s in str(size).replace(' ', '').split(',')[:4]]
    except ValueError:
        raise SystemExit(f'size {size!r}: want E,p,M,K')
    return E, p, M, K


def basis_desc(B):
    return dict(n_radial=int(B.n), n_elems=len(B.elems), elems=[list(map(float, e)) for e in B.elems],
                p_list=[int(q) for q in np.atleast_1d(B.p)],
                lift=bool(len(B.elems) > 1 and abs(B.elems[-1][1] - B.elems[-1][0] - LIFT_DELTA) < 1e-12))


def sym_real(c, parity=-1, inplace=True):
    """make_real(P_S(c)) computed k-pair by k-pair (no full-size temporaries; production c is 1.4 GB):
    average over {c[k,m], s(-1)^k c[k,-m], conj c[-k,-m], s(-1)^k conj c[-k,m]}.  Returns (c, S defect, real defect):
    relative l2 norms |(I-S)c|/(2|c|), |c - conj flip c|/(2|c|) BEFORE the projection."""
    K, M = gf.dims(c)
    if not inplace:
        c = c.copy()
    n2 = ds = dr = 0.0
    for k in range(K + 1):
        a, b = c[K + k].copy(), c[K - k].copy()
        sg = parity * (-1.0) ** k
        w = 1.0 if k == 0 else 2.0                                       # rows k and -k
        n2 += np.sum(np.abs(a) ** 2) + (k > 0) * np.sum(np.abs(b) ** 2)
        ds += w * np.sum(np.abs(sg * a[::-1] - a) ** 2)
        dr += w * np.sum(np.abs(np.conj(b[::-1]) - a) ** 2)
        avg = 0.25 * (a + sg * a[::-1] + np.conj(b[::-1]) + sg * np.conj(b))
        c[K + k] = avg
        c[K - k] = np.conj(avg[::-1])
    n = max(np.sqrt(n2), 1e-300)
    return c, float(np.sqrt(ds) / (2 * n)), float(np.sqrt(dr) / (2 * n))


def energy_km(G, w):
    """sum_r w |G|^2 per k and per m without full-size temporaries."""
    Ek = np.array([np.sum(np.abs(G[i]) ** 2 @ w) for i in range(G.shape[0])])
    Em = np.zeros(G.shape[1])
    for i in range(G.shape[0]):
        Em += np.abs(G[i]) ** 2 @ w
    return Ek, Em


def to_packed(c, Omega, B, K, M, layout, size, **extra):
    """c (2K'+1, 2M'+1, n) -> (x, meta): x = [gf.pack(c_(K,M), -1).ravel(), Omega] -- exactly gal_core.pack_x after
    Fourier pad/truncate to (K, M), P_S, make_real.  meta = gal_newton checkpoint meta (+ basis description)."""
    if c.shape[2] != B.n:
        raise ValueError(f'radial dim {c.shape[2]} != basis.n {B.n}')
    if gf.dims(c) != (K, M):
        c = gf.resize(c, K, M)
        c = sym_real(c)[0]
    else:
        c = sym_real(c, inplace=False)[0]
    x = np.concatenate([gf.pack(c, -1).ravel(), [float(Omega)]])
    try:
        import gal_newton
        sz = gal_newton.parse_size(size)
    except Exception:                                                    # noqa
        E_, p_, M_, K_ = parse_size4(size)
        sz = dict(elems=E_, p=p_, M=M_, K=K_, nf=3)
    meta = dict(size=sz, it=0, layout=layout, K=int(K), M=int(M), fixS_dim=int(gf.fixS_dim(K, M, -1)),
                Re=float(os.environ.get('GAL_RE', '65')), Omega=float(Omega), St=float(Omega) / np.pi,
                gal_lift_env=int(env_lift()), **basis_desc(B))
    meta.update({k: (v.item() if hasattr(v, 'item') and np.ndim(v) == 0 else v) for k, v in extra.items()})
    assert x.size == meta['fixS_dim'] * B.n + 1 and x.ndim == 1 and np.isrealobj(x)
    return x, meta


def check_core_compat(meta):
    """Can gal_core/gal_newton (which build make_basis(E, p) for meta.size) consume this x?"""
    try:
        import gal_core
        B = gal_core.make_basis(meta['size']['elems'], meta['size']['p'])
        same = B.n == meta['n_radial'] and len(B.elems) == meta['n_elems'] and \
            np.allclose(np.array(B.elems), np.array(meta['elems']), atol=1e-13)
    except Exception as e:                                               # noqa
        return f'gal_core compatibility not checked ({e})'
    if not same:
        return (f'NOTE: layout {meta["layout"]} (n={meta["n_radial"]}, {meta["n_elems"]} elems) is NOT '
                f'gal_core.make_basis({meta["size"]["elems"]},{meta["size"]["p"]}) (n={B.n}, GAL_LIFT='
                f'{int(env_lift())}): gal_newton/gal_checks cannot consume this x until gal_core builds this layout '
                '(--verify uses gal_core.Core(basis) directly)')
    return 'gal_core layout compatible (n=%d, GAL_LIFT=%d)' % (B.n, int(env_lift()))


def save_packed(path, x, meta):
    tmp = path + '.tmp.npz'
    np.savez(tmp, x=x, meta=json.dumps(meta))
    os.replace(tmp, path)


def load_packed(path):
    z = np.load(path, allow_pickle=False)
    return z['x'], json.loads(str(z['meta']))


def basis_from_meta(meta):
    """Rebuild the seed's RadialBasis from meta (elems incl. any lift element, p_list)."""
    return gal_basis.RadialBasis([tuple(e) for e in meta['elems']], meta['p_list'])


# ================================================================== verification (gal_core residual)
def verify_cost(B, K, M):
    """(GB, Gflop) model of gal_core.Core.residual at (B, K, M): per radial chunk (npts = 2p+6 points) the test
    fields Ar, At (2M+1, chunk, n) complex + ~12 grid-size field arrays; 2 einsums (2K+1)(2M+1) nq n."""
    npts = 2 * B.deg + 6
    nq = npts * len(B.elems)
    gb = (3 * (2 * M + 1) * npts * B.n * 16 + 12 * (2 * K + 1) * (2 * M + 1) * npts * 16
          + 3 * (2 * K + 1) * (2 * M + 1) * B.n * 16) / 2**30
    gfl = 2 * 8 * (2 * K + 1) * (2 * M + 1) * nq * B.n / 1e9
    return gb, gfl


def verify(x, B, K, M, KV=None, MV=None, ref=True, mem_gb=None):
    """gal_core residual of the packed seed x on basis B, at (KV, MV) <= (K, M) (default full; the seed is Fourier-
    truncated first).  Returns len/finite checks, |R| total, by |k|, by m-band, interior vs trace rows, and the same
    for the base flow alone (c = 0, same Omega) as the scale: rel = |R| / |R(c=0)|."""
    import gal_core
    KV = K if KV is None else min(KV, K)
    MV = M if MV is None else min(MV, M)
    n_exp = gf.fixS_dim(K, M, -1) * B.n + 1
    out = dict(len=int(x.size), len_expected=int(n_exp), len_ok=bool(x.ndim == 1 and x.size == n_exp),
               finite=bool(np.all(np.isfinite(x))), KV=KV, MV=MV)
    if not out['len_ok']:
        return out
    gb, gfl = verify_cost(B, KV, MV)
    out['est_GB'], out['est_Gflop'] = gb, gfl
    if mem_gb is not None and gb > mem_gb:
        out['skipped'] = f'estimated {gb:.1f} GB > {mem_gb} GB'
        return out
    c = gf.resize(gf.unpack(x[:-1].reshape(-1, B.n), K, M, -1), KV, MV)
    Om = float(x[-1])
    t0 = time.time()
    C = gal_core.Core(B, KV, MV)
    R = C.residual(c, Om)
    out['seconds'] = time.time() - t0
    out['R_finite'] = bool(np.all(np.isfinite(R)))
    out.update(_bands(R, KV, MV, B))
    if ref:
        b0 = _bands(C.residual(np.zeros_like(c), Om), KV, MV, B)
        out['ref_total'], out['ref_k'], out['ref_m'] = b0['total'], b0['k'], b0['m']
        out['rel'] = out['total'] / max(b0['total'], 1e-300)
    out['seconds_total'] = time.time() - t0
    return out


def _bands(R, K, M, B):
    ti = sorted(set(np.atleast_1d(B.trace_idx).tolist()))
    ii = [j for j in range(B.n) if j not in ti]
    kn = [float(np.sqrt(np.sum(abs(R[K + k]) ** 2) + (k > 0) * np.sum(abs(R[K - k]) ** 2))) for k in range(K + 1)]
    am = abs(gf.mvec(M))
    mb, lo = {}, 0
    for e in sorted(set(min(M, e) for e in (1, 2, 5, 10, 20, 40, 80, 160, 320, M))):
        sel = (am >= lo) & (am <= e)
        if sel.any():
            mb['%d..%d' % (lo, e)] = float(np.linalg.norm(R[:, sel]))
        lo = e + 1
    own = np.array([B.elem_of(j) for j in range(B.n)])
    el = {}
    for name, sel in (('el0', own == 0), ('el1', own == 1), ('el2', own == 2), ('el3+', own >= 3)):
        js = [j for j in np.where(sel)[0] if j not in ti]
        if js:
            el[name] = float(np.linalg.norm(R[:, :, js]))
    return dict(total=float(np.linalg.norm(R)), k=kn, m=mb, el=el, interior=float(np.linalg.norm(R[:, :, ii])),
                trace=float(np.linalg.norm(R[:, :, ti])) if ti else 0.0)


def print_verify(v, pr=log):
    pr('verify: len(x)=%d expected %d -> %s; x finite=%s' % (v['len'], v['len_expected'],
                                                              'OK' if v['len_ok'] else 'WRONG', v['finite']))
    if not v['len_ok'] or 'skipped' in v:
        if 'skipped' in v:
            pr('verify: residual SKIPPED (%s); pass --verify KV,MV for a truncated check' % v['skipped'])
        return
    pr('verify: gal_core.Core residual at KV=%d MV=%d (%.1fs; model %.1f GB): |R|=%.4e  base-only |R(c=0)|=%.4e  '
       'rel=%.3e  (interior rows %.3e, r=100 trace rows %.3e); R finite=%s' % (
           v['KV'], v['MV'], v['seconds'], v['est_GB'], v['total'], v.get('ref_total', np.nan),
           v.get('rel', np.nan), v['interior'], v['trace'], v['R_finite']))
    pr('verify: |R|      by |k|: ' + '  '.join('%d:%.2e' % (k, a) for k, a in enumerate(v['k'])))
    if 'ref_k' in v:
        pr('verify: |R(c=0)| by |k|: ' + '  '.join('%d:%.2e' % (k, a) for k, a in enumerate(v['ref_k'])))
    pr('verify: |R|      by |m|: ' + '  '.join('%s:%.2e' % kv for kv in v['m'].items()))
    if 'ref_m' in v:
        pr('verify: |R(c=0)| by |m|: ' + '  '.join('%s:%.2e' % kv for kv in v['ref_m'].items()))
    pr('verify: |R| by radial element (wall first): ' + '  '.join('%s:%.2e' % kv for kv in v['el'].items()))


# ================================================================== spectral evaluation
def invert_warp(theta, a, it=60):
    """phi with phi - a sin phi = theta (a<1), elementwise."""
    phi = np.array(theta, float, copy=True)
    for _ in range(it):
        dphi = (phi - a * np.sin(phi) - theta) / (1 - a * np.cos(phi))
        phi -= dphi
        if np.max(np.abs(dphi)) < 1e-15:
            break
    return phi


def _cheb_c(f):
    import spec_core as sc
    return sc.cheb_coeffs(f.real, 0) + 1j * sc.cheb_coeffs(f.imag, 0)


class SpecField:
    """exact interpolant of a (NT, Nx, Np) collocation field; C (NT, N+1, Np) = Chebyshev(xi) x Fourier(phi)
    coefficients per time harmonic kt[q]."""

    def __init__(self, S, f):
        self.S = S
        H = np.fft.fft(np.fft.fft(f, axis=0) / S.NT, axis=2) / S.Np
        self.C = np.stack([_cheb_c(H[q]) for q in range(S.NT)])

    def phi_coeffs(self, xi):
        s = 1 - 2 * np.asarray(xi, float) / self.S.L
        T = np.cos(np.outer(np.arccos(np.clip(s, -1, 1)), np.arange(self.S.N + 1)))
        return np.einsum('ic,qcp->qip', T, self.C, optimize=True)            # (NT, n, Np)

    def theta_harmonics(self, xi, M, Nth, a, chunk=16):
        """(NT, 2M+1, n): theta-Fourier coefficients |m| <= M at xi (n,) of the field sampled at Nth uniform theta
        (warp a (n,) inverted); exp(i kp phi) by powers of exp(i phi)."""
        S = self.S
        g = self.phi_coeffs(xi)
        th = 2 * np.pi * np.arange(Nth) / Nth
        mm = np.arange(-M, M + 1) % Nth
        kmax = int(np.max(np.abs(S.kp)))
        out = np.empty((S.NT, 2 * M + 1, len(xi)), complex)
        for s in range(0, len(xi), chunk):
            aa = np.asarray(a[s:s + chunk], float)
            phi = invert_warp(np.broadcast_to(th, (len(aa), Nth)), aa[:, None])
            z = np.exp(1j * phi)
            P = np.empty((len(aa), Nth, 2 * kmax + 1), complex)
            P[:, :, kmax] = 1
            for j in range(1, kmax + 1):
                P[:, :, kmax + j] = P[:, :, kmax + j - 1] * z
            P[:, :, :kmax] = np.conj(P[:, :, :kmax:-1])
            Ek = P[:, :, S.kp + kmax]
            vals = np.einsum('qcp,ctp->qct', g[:, s:s + chunk], Ek, optimize=True)
            fh = np.fft.fft(vals, axis=2) / Nth
            out[:, :, s:s + chunk] = np.moveaxis(fh[:, :, mm], 2, 1)
        return out


def wall_curvature_interior(S, psi, nw=4):
    """-Lap psi at the wall from psi ONLY: -Lap psi at interior nodes 1..nw (where the G rows hold) extrapolated
    to xi = 0 at fixed phi by the degree nw-1 interpolant.  -> (NT, Np) on the wall grid."""
    lap = -(S.L2(psi) / S.E2)
    xs = S.xi[1:nw + 1]
    w = np.array([np.prod([(0 - xs[j]) / (xs[i] - xs[j]) for j in range(nw) if j != i]) for i in range(nw)])
    return np.einsum('i,tip->tp', w, lap[:, 1:nw + 1])


def wall_theta_harmonics(S, f0, M, Nth=None):
    """(NT, Np) wall-grid values on the TIME GRID (theta = phi - a0 sin phi) -> (NT, 2M+1) time-harmonic (row q =
    harmonic S.kt[q]) x theta-harmonic coefficients."""
    Nth = Nth or int(2 ** np.ceil(np.log2(max(8 * S.Np, 2 * (2 * M + 1)))))
    th = 2 * np.pi * np.arange(Nth) / Nth
    phi = invert_warp(th, S.a[0])
    h = np.fft.fft(np.fft.fft(f0, axis=0) / S.NT, axis=1) / S.Np
    vals = h @ np.exp(1j * np.outer(S.kp, phi))
    return (np.fft.fft(vals, axis=1) / Nth)[:, np.arange(-M, M + 1) % Nth]


def _blend_wall(S, psi, F, G, rq, M, Nth, jc, nw):
    """psi-only wall-layer repair (option): on r < r_c = S.r[jc] replace the TOTAL psi harmonics G by
    a2 s^2 + a3 s^3 + a4 s^4 (s = r-1), a2 = -omega_w/2 (interior extrapolation), (a3, a4) matching psi, psi_r at r_c."""
    import spec_core as sc
    rc = S.r[jc]; h = rc - 1
    xc = np.array([np.log(rc)]); ac = 1 - sc.delta(xc)
    v = F.theta_harmonics(xc, M, Nth, ac)[..., 0]
    d = SpecField(S, S.Dxt(psi)).theta_harmonics(xc, M, Nth, ac)[..., 0] / rc
    a2 = -wall_theta_harmonics(S, wall_curvature_interior(S, psi, nw), M) / 2
    A = np.array([[h**3, h**4], [3 * h**2, 4 * h**3]])
    a3, a4 = np.linalg.solve(A, np.stack([v - a2 * h**2, d - 2 * a2 * h]).reshape(2, -1)).reshape(2, *v.shape)
    sel = rq < rc
    s_ = rq[sel] - 1
    G[:, :, sel] = a2[..., None] * s_**2 + a3[..., None] * s_**3 + a4[..., None] * s_**4


# ================================================================== projection
class Projector:
    """weighted LSQ (discrete L2(r dr) at the basis Gauss points) onto span{phi_j} with prescribed dofs `jfix`
    (list): minimise |sqrt(w r)(V c - f)| over the free dofs with c[jfix] given."""

    def __init__(self, B, jfix=(), pfit=None):
        """pfit: fit only bubbles of degree < pfit (n <= pfit - 6) per element; higher bubbles are set to 0
        (hierarchical basis => the seed is the degree-pfit fit embedded in B).  Use for noisy (FreeFEM) data:
        at p = 64 the L2 fit turns 1e-5 interpolation noise into O(1) high-bubble coefficients (field error
        unchanged, H^3 residual huge)."""
        self.B = B
        self.rq, self.wq = B.quad()
        self.sw = np.sqrt(self.wq * self.rq)
        A = B.eval(self.rq, 0) * self.sw[:, None]
        self.jfix = [int(j) for j in jfix]
        self.zero = [] if not pfit else sorted(j for (e, nb), j in B.bubble_idx.items() if nb > pfit - 6)
        if int(getattr(B, 'n_enr', 0) or 0):          # v90 enrichment: seeds are poly fits embedded exactly
            sl = B.enr_slice                            # (enrichment coefficients 0, ENRICH_SPEC sec. 3 P8)
            self.zero = sorted(set(self.zero) | set(range(sl.start, sl.stop)))
        skip = set(self.jfix) | set(self.zero)
        self.free = np.array([j for j in range(B.n) if j not in skip])
        self.afix = A[:, self.jfix]
        self.Q, self.R = qr(A[:, self.free], mode='economic')
        d = np.abs(np.diag(self.R))
        self.cond_est = float(d.max() / d.min())

    def solve(self, F, fixval=None):
        """F (nq, ncol) values -> (c (n, ncol), residual^2 per col, |F|^2 per col); fixval (nfix, ncol)."""
        b = self.sw[:, None] * F
        nb = np.sum(np.abs(b) ** 2, axis=0)
        if self.jfix:
            b = b - self.afix @ fixval
        y = self.Q.conj().T @ b
        c = np.zeros((self.B.n, F.shape[1]), complex)
        c[self.free] = solve_triangular(self.R, y)
        if self.jfix:
            c[self.jfix] = fixval
        res = np.sum(np.abs(b - self.Q @ y) ** 2, axis=0)
        return c, res, nb


def lift_nodes(B):
    """Nodes whose vertex dofs are Hermite-FIXED: both ends of a thin lift element (width <= 1/64 and < 1% of its
    neighbour).  Measured: L2-fitting them on [100 - 1/128, 100] (only 6 quintic dofs, weight ~ delta) leaves
    psi_rrr ~ 1/delta^3 errors -> gal_core residual 1.2e13 (vs 5.8e6 without lift) on doc80_small."""
    if len(B.elems) < 2:
        return []
    h = B.h
    E = len(B.elems)
    return [E - 1, E] if (h[-1] <= 1.0 / 64 + 1e-15 and h[-1] < 0.01 * h[-2]) else []


def hermite_fix(B, nodes, derivs, base_f, M, kt):
    """Prescribed vertex-dof values (dof = hnode^q psi^(q)) of the PERTURBATION at `nodes`.
    derivs(r0) -> (psi, psi_r, psi_rr) of the TOTAL field at r0, each (NT, 2M+1) (rows = time harmonics kt).
    Returns (jlist, vals (NT, len(jlist), 2M+1))."""
    js, vals = [], []
    q0 = int(np.where(np.asarray(kt) == 0)[0][0])
    for i in nodes:
        r0 = B.nodes[i]
        D = derivs(r0)
        for q in range(3):
            if (i, q) not in B.vertex_idx:
                continue
            d = np.array(D[q], complex)
            if M >= 1:
                fq = float(base_f(np.array([r0]), q)[0])
                d[q0, M + 1] -= fq / 2j
                d[q0, M - 1] += fq / 2j
            js.append(B.vertex_idx[(i, q)])
            vals.append(B.hnode[i] ** q * d)
    return js, (np.stack(vals, axis=1) if js else None)


def project(S, x, B, M, wall='interior', nw=4, Ntheta=None, chunk=16, blend=0, hermite=True, pfit=None):
    """spec orbit x on Spec S -> dict(c (2K+1, 2M+1, n) at the ORBIT's K, Omega, D, Re, diagnostics, timings)."""
    t0 = time.time()
    if getattr(S, 'CONJ', False):
        raise SystemExit('spec_core CONJ is on: the seed must be in the physical frame')
    psi, om, D, Om, Re = S.unpack(x)
    if not np.all(np.isfinite(psi)):
        raise SystemExit('orbit psi has non-finite entries')
    import spec_core as sc
    fb, bsrc = get_base()
    K = S.K
    Nth = Ntheta or int(2 ** np.ceil(np.log2(max(8 * S.Np, 2 * (2 * M + 1)))))
    jw = None
    if wall == 'interior':
        jw = B.vertex_idx.get((0, 2))
        if jw is None:
            raise SystemExit('basis has no psi_rr(1) dof')
    elif wall != 'psi':
        raise SystemExit(f'wall={wall!r}: choose interior|psi (the stored omega is never used)')
    F = SpecField(S, psi)
    ln = lift_nodes(B) if hermite else []
    jl, vl = [], None
    if ln:
        F1, F2 = SpecField(S, S.Dxt(psi)), SpecField(S, S.Dxt(S.Dxt(psi)))

        def derivs(r0):
            xc = np.array([np.log(r0)]); ac = 1 - sc.delta(xc)
            v, d1, d2 = (f.theta_harmonics(xc, M, Nth, ac)[..., 0] for f in (F, F1, F2))
            return v, d1 / r0, (d2 - d1) / r0 ** 2
        jl, vl = hermite_fix(B, ln, derivs, fb, M, S.kt)
    P = Projector(B, ([jw] if jw is not None else []) + jl, pfit=pfit)
    t1 = time.time()
    xq = np.log(P.rq)
    G = F.theta_harmonics(xq, M, Nth, 1 - sc.delta(xq), chunk=chunk)       # (NT, 2M+1, nq)
    if blend:
        _blend_wall(S, psi, F, G, P.rq, M, Nth, blend, nw)
    t2 = time.time()
    q0 = int(np.where(S.kt == 0)[0][0])
    fr = fb(P.rq, 0)
    if M >= 1:
        G[q0, M + 1] -= fr / 2j                                               # sin = (e^{i th} - e^{-i th}) / 2i
        G[q0, M - 1] += fr / 2j
    c = np.zeros((2 * K + 1, 2 * M + 1, B.n), complex)
    num = den = 0.0
    wall_h = None
    if jw is not None:
        wall_h = wall_theta_harmonics(S, wall_curvature_interior(S, psi, nw), M)   # -Lap psi_total (NT, 2M+1)
        hs = B.hnode[0] ** 2                                                  # dof = hnode^2 psi_rr(1)
        b2 = float(fb(np.array([1.0]), 2)[0])
    for q, k in enumerate(S.kt):
        fix = []
        if jw is not None:
            prr = -wall_h[q].copy()
            if k == 0 and M >= 1:
                prr[M + 1] -= b2 / 2j
                prr[M - 1] += b2 / 2j
            fix.append((hs * prr)[None])
        if jl:
            fix.append(vl[q])
        cc, res, nb = P.solve(G[q].T, np.concatenate(fix) if fix else None)
        c[k + K] = cc.T
        num += res.sum(); den += nb.sum()
    t3 = time.time()
    c, sd, rd = sym_real(c)
    raw = (sd, rd)
    Em = energy_km(G, P.wq * P.rq)[1]
    del G
    return dict(c=c, basis=B, K=K, M=M, Omega=float(Om), D=float(D), Re=float(Re), St=float(Om) / np.pi,
                base=bsrc, base_f=fb, proj_err=float(np.sqrt(num / max(den, 1e-300))), sym_defect_raw=raw,
                Ntheta=Nth, wall=wall, nw=nw, wall_h=wall_h, cond=P.cond_est, hermite_nodes=ln,
                edge_m=float(np.sqrt((Em[0] + Em[-1]) / max(Em.sum(), 1e-300))),
                times=dict(setup=t1 - t0, evaluate=t2 - t1, project=t3 - t2, total=time.time() - t0))


# ================================================================== diagnostics
def gal_wall_vorticity(c, B, fb, Mw):
    """-Lap psi_total at r = 1 of a Galerkin field, theta harmonics |m| <= Mw -> (2K+1, 2Mw+1)."""
    K, M = gf.dims(c)
    c = gf.resize(c, K, max(M, Mw))
    M = max(M, Mw)
    d0, d1, d2 = (B.eval(np.array([1.0]), d)[0] for d in (0, 1, 2))
    mm = gf.mvec(M)
    lap = c @ d2 + c @ d1 - mm[None, :] ** 2 * (c @ d0)
    G = -lap[:, M - Mw:M + Mw + 1]
    lb = fb(np.array([1.0]), 2)[0] + fb(np.array([1.0]), 1)[0] - fb(np.array([1.0]), 0)[0]
    G[K, Mw + 1] += -lb / 2j
    G[K, Mw - 1] -= -lb / 2j
    return G


def wall_report(S, x, out, Mw=8):
    """rel. error vs the STORED wall omega (|m| <= Mw, all k) of: the collocated -Lap psi, the psi-only interior
    extrapolation, the Galerkin seed.  The stored omega is used ONLY here, as a reference."""
    psi, om = S.unpack(x)[:2]
    A = wall_theta_harmonics(S, om[:, 0], Mw)
    L = wall_theta_harmonics(S, -(S.L2(psi) / S.E2)[:, 0], Mw)
    I = wall_theta_harmonics(S, wall_curvature_interior(S, psi, out['nw']), Mw)
    G = gal_wall_vorticity(out['c'], out['basis'], out['base_f'], Mw)[[k + out['K'] for k in S.kt]]
    nA = np.linalg.norm(A)
    rel = lambda X: float(np.linalg.norm(X - A) / nA)
    return dict(stored=float(nA), colloc_ratio=float(np.linalg.norm(L) / nA), colloc=rel(L), interior=rel(I),
                seed=rel(G))


def roundtrip(S, x, out):
    """max |psi_gal - psi_spec| / max |psi_spec| on the spec collocation grid (total field, all time nodes)."""
    psi = S.unpack(x)[0]
    r, th = S.r, S.theta
    c, K, M, B = out['c'], out['K'], out['M'], out['basis']
    V = B.eval(r, 0)
    g = np.zeros(psi.shape)
    tau = 2 * np.pi * np.arange(S.NT) / S.NT
    E = np.exp(1j * gf.mvec(M)[None, None, :] * th[..., None])
    for k in range(-K, K + 1):
        v = np.einsum('mj,ij,ipm->ip', c[k + K], V, E, optimize=True)
        g += np.real(np.exp(1j * k * tau)[:, None, None] * v[None])
    g += out['base_f'](r, 0)[:, None] * np.sin(th)
    return float(np.max(np.abs(g - psi)) / np.max(np.abs(psi)))


# ================================================================== CLI (shared with gal_seed_ff)
def add_target_args(ap):
    t = ap.add_argument_group('target (Galerkin layout)')
    t.add_argument('--size', default=None, help='E,p,M,K (layout core unless --layout)')
    t.add_argument('--layout', default=None, choices=LAYOUTS)
    t.add_argument('--E', type=int, default=None); t.add_argument('--p', type=int, default=None)
    t.add_argument('--M', type=int, default=None); t.add_argument('--K', type=int, default=None)
    g = t.add_mutually_exclusive_group()
    g.add_argument('--lift', dest='lift', action='store_true', default=None, help='lift element [100-1/128,100]')
    g.add_argument('--no-lift', dest='lift', action='store_false')
    t.add_argument('--elems', default=None, help='mesh file, rows "a b p" (overrides layout)')
    t.add_argument('--pfit', type=int, default=None,
                   help='fit only bubbles of degree < PFIT per element (higher ones 0; 0 = all). Default: all (spec), 16 (ff)')
    t.add_argument('--verify', nargs='?', const='full', default=None,
                   help='gal_core residual of the output: full (default) or KV,MV (Fourier-truncated check)')
    t.add_argument('--verify-gb', type=float, default=float(os.environ.get('SEED_VERIFY_GB', '40')),
                   help='refuse a verify whose memory model exceeds this (GB)')


def resolve_target(a, K_fallback=None):
    """-> (B, K, M, layout, size_str) from the target args."""
    layout = a.layout or ('custom' if a.elems else 'core')
    E, p, M, K = a.E, a.p, a.M, a.K
    if a.size:
        E, p, M, K = parse_size4(a.size)
    if layout in ('doc80', 'doc80_small'):
        M = gal_basis.DOC80_M if M is None else M
        K = 25 if K is None else K
    K = K_fallback if K is None else K
    if M is None or K is None:
        raise SystemExit('target needs M and K (--size E,p,M,K or --M/--K)')
    if a.elems:
        el, pl = load_elems(a.elems)
        B = target_basis(elems=el, p=pl, lift=bool(a.lift))
        size = '%d,%d,%d,%d' % (len(el), max(pl), M, K)
    else:
        B = target_basis(layout, E, p, a.lift)
        size = ('%d,%d,%d,%d' % (28, B.deg, M, K)) if layout.startswith('doc80') else '%d,%d,%d,%d' % (E, p, M, K)
    return B, K, M, layout, size


def run_verify(a, x, B, K, M):
    if not a.verify:
        return None
    KV = MV = None
    if a.verify != 'full':
        try:
            KV, MV = [int(s) for s in a.verify.split(',')]
        except ValueError:
            raise SystemExit(f'--verify {a.verify!r}: want "full" or KV,MV')
    v = verify(x, B, K, M, KV, MV, mem_gb=a.verify_gb)
    print_verify(v)
    if not v['len_ok'] or not v['finite'] or not v.get('R_finite', True):
        raise SystemExit('[seed] VERIFY FAILED (length / non-finite)')
    return v


def _zone_refuse(argv=None):
    """ZONE_SPEC sec.6/7 (v93): seeds are built single-zone and prolonged by gal_newton.prolong_gal.
    GAL_ZONE set (not '', '0') or a Z token (not Z0) in argv -> exit 6."""
    import os as _os, re as _re, sys as _sys
    z = _os.environ.get("GAL_ZONE", "").strip()
    args = _sys.argv[1:] if argv is None else list(argv)
    tok = any(_re.fullmatch(r"Z(?!0$).+", t) for a in args for t in str(a).replace(" ", "").split(","))
    if z not in ("", "0") or tok:
        print("zone: seed builders are single-zone only; build at M_out without GAL_ZONE and prolong with gal_newton",
              file=_sys.stderr)
        _sys.exit(6)

def main(argv=None):
    _zone_refuse(argv)
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('orbit'); ap.add_argument('N', type=int); ap.add_argument('Np', type=int)
    ap.add_argument('Korb', type=int, help="the ORBIT's K (spec_core)")
    add_target_args(ap)
    ap.add_argument('--wall', default='interior', choices=('interior', 'psi'))
    ap.add_argument('--nw', type=int, default=4, help='interior nodes for the psi-only wall extrapolation')
    ap.add_argument('--blend', type=int, default=0,
                    help='optional psi-only wall-layer repair below CGL node j (0 = off); compare with --verify')
    ap.add_argument('--out', default='seed_x.npz')
    ap.add_argument('--diag', action='store_true', help='roundtrip + wall report vs stored omega (small sizes)')
    ap.add_argument('--no-diag', action='store_true', help=argparse.SUPPRESS)          # legacy, default now
    a = ap.parse_args(argv)
    t0 = time.time()
    import spec_core as sc
    if not os.path.isfile(a.orbit):
        raise SystemExit(f'orbit {a.orbit} not found')
    x = np.load(a.orbit)
    if np.iscomplexobj(x):
        if np.abs(x.imag).max() > 1e-12 * max(np.abs(x.real).max(), 1):
            raise SystemExit(f'{a.orbit} is complex-valued: not a spec_core orbit (old orbit.py/omann format?)')
        x = x.real
    nexp = 2 * (2 * a.Korb + 1) * (a.N + 1) * a.Np + 3
    if x.ndim != 1 or len(x) != nexp:
        raise SystemExit(f'orbit {a.orbit} has shape {x.shape}; Spec({a.N},{a.Np},{a.Korb}) needs len {nexp} '
                         '= 2(2K+1)(N+1)Np + 3 -- check N Np K')
    S = sc.Spec(a.N, a.Np, a.Korb)
    B, K, M, layout, size = resolve_target(a, K_fallback=a.Korb)
    log(f'orbit {a.orbit}: Spec({a.N},{a.Np},{a.Korb}); target layout={layout} size={size} n_radial={B.n} '
        f'({len(B.elems)} elems, p {min(np.atleast_1d(B.p))}..{B.deg}) K={K} M={M} GAL_LIFT={int(env_lift())}')
    out = project(S, x, B, M, wall=a.wall, nw=a.nw, blend=a.blend, pfit=a.pfit)
    Re_env = float(os.environ.get('GAL_RE', '65'))
    log(f"Omega={out['Omega']:.12f} St={out['St']:.10f} D={out['D']:.8f} Re(orbit)={out['Re']}  base={out['base']}")
    if abs(out['Re'] - Re_env) > 1e-9:
        log(f"WARNING: orbit Re={out['Re']:g} != GAL_RE={Re_env:g} (fine as an initial guess; Newton solves at GAL_RE)")
    log(f"wall={a.wall}(nw={a.nw})  proj_err(rel L2 r dr, perturbation)={out['proj_err']:.3e}  |m|=M energy share "
        f"{out['edge_m']:.2e}  QR diag ratio {out['cond']:.1e}  Fix(S) raw defect {out['sym_defect_raw'][0]:.1e}")
    tm = out['times']
    log('timing: setup %.1fs evaluate %.1fs project %.1fs; peak RSS %.2f GB' % (
        tm['setup'], tm['evaluate'], tm['project'], rss_gb()))
    if a.diag:
        w = wall_report(S, x, out)
        log('wall |m|<=8 vs STORED omega (diagnostic only): collocated -Lap psi is %.1fx (rel err %.2e); psi-only '
            'interior extrapolation %.2e; seed %.2e' % (w['colloc_ratio'], w['colloc'], w['interior'], w['seed']))
        log('roundtrip max|psi_gal - psi_spec|/max|psi| = %.3e' % roundtrip(S, x, out))
    xx, meta = to_packed(out['c'], out['Omega'], B, K, M, layout, size, source='spec:' + a.orbit,
                         D=out['D'], Re_seed=out['Re'], wall=a.wall, blend=a.blend, pfit=a.pfit, proj_err=out['proj_err'])
    del out
    log(check_core_compat(meta))
    save_packed(a.out, xx, meta)
    log(f"saved packed x ({xx.size} = {meta['fixS_dim']}*{meta['n_radial']}+1, {xx.nbytes / 2**20:.0f} MB) -> "
        f"{a.out}   [{time.time() - t0:.1f}s, peak RSS {rss_gb():.2f} GB]")
    run_verify(a, xx, B, K, M)


if __name__ == '__main__':
    main()
