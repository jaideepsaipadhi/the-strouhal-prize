"""gal_seed_ff.py -- Galerkin seed x = [gf.pack(c, -1).ravel(), Omega] from a FreeFEM snapshot series (API.md).

Input (auto-detected; `--probe` lists what is there and exits):
  * directory: FFDIR/nodal_<tag>_<n>.txt (one snapshot per file; columns = --cols, or a header line of names, or the
    default psi[,omega] for 1-2 columns), FFDIR/nodes.txt (count line + x y; not needed when the snapshots carry x,y
    columns), times from FFDIR/times_<tag>.txt else t = Tend - W + dts*n (ff2seed convention), optional
    FFDIR/cdcl_<tag>.csv (header + t,cd,cl).
  * .npz: x, y, t and psi (nt, nn) and/or u, v [, p] (nt, nn) [, tcl, cd, cl].
  Column names: x y psi omega u v p (aliases ux->u, uy->v, w/vort->omega, pres->p).  omega and p are never used to
  build the seed (psi only; velocity is converted to psi, below).
Pipeline
  1. Omega: lift zero crossings (cdcl csv; else a proxy: sum psi*sign(y), or the wake-box mean of v), FFT-peak
     fallback, then golden-section refinement minimising the time-harmonic fit residual.
  2. time-Fourier LSQ fit k = -K..K at the nodes (non-uniform t allowed); psi_base / u_base removed at the nodes (k=0).
  3. space -> theta harmonics at the radial Gauss points: rings (nodes on circles, any theta per ring; per-ring trig
     LSQ + cubic spline in log r) else Clough-Tocher on (x, y) + theta FFT (chunked).
     VELOCITY input: psi_m = r u_r,m / (i m) (m != 0), psi_0(r) = -int_1^r u_th,0 dr (psi = 0 at the wall).
  4. taper the perturbation to 0 on [taper*R_ff, R_ff] if R_ff < 100.
  5. L2(r dr) least squares per (k, m) onto the target RadialBasis (gal_seed_spec.Projector), bubbles of degree
     >= --pfit (default 16) set to 0: interpolation noise otherwise lands in the p ~ 64 bubbles; a thin lift element's
     6 vertex dofs are Hermite-fixed (psi, psi_r, psi_rr from a local quartic fit; 0 when tapered) -- an L2 fit there
     blows the residual up by 1e6 (gal_seed_spec.lift_nodes).  P_S, make_real.
  6. phase: tau0 such that a1 = int c_{1,1}(r) r dr is real > 0 (or max overlap with --ref x/c npz).
Output: npz {x, meta} (gal_newton checkpoint; gal_bc.py seed2x passes it through).  --verify: gal_core residual.
"""
import os, sys, re, glob, argparse, time, json
import numpy as np
from scipy.interpolate import CubicSpline, CloughTocher2DInterpolator

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_fourier as GF
import gal_seed_spec as GS
from gal_seed_spec import Projector, lift_nodes, hermite_fix, get_base, to_packed, save_packed, check_core_compat

ALIASES = {'ux': 'u', 'uy': 'v', 'w': 'omega', 'vort': 'omega', 'pres': 'p', 'pressure': 'p', 'phi': 'psi',
           'u1': 'u', 'u2': 'v'}
KNOWN = ('x', 'y', 'psi', 'omega', 'u', 'v', 'p')
# bubble-degree cap for the radial fit (measured, doc80 K=3 M=24, 1e5 scattered nodes: field error 3e-5 for any cap;
# gal_core |R| 3.9e9 (all p) -> 6.1e7 (24) -> 1.3e7 (16) -> 1.2e7 (10); exact projection 2.9e3)
PFIT_DEFAULT = 16


def log(*a):
    print('[seed_ff]', *a, flush=True)


# ------------------------------------------------------------------ base flow (psi_base = f(r) sin th)
def psi_base(r, th):
    f, _ = get_base()
    return f(r, 0) * np.sin(th)


def u_base(x, y):
    """cartesian (u, v) of psi_base, u = psi_y, v = -psi_x."""
    f, _ = get_base()
    r, th = np.hypot(x, y), np.arctan2(y, x)
    ur, ut = f(r, 0) * np.cos(th) / r, -f(r, 1) * np.sin(th)
    return ur * np.cos(th) - ut * np.sin(th), ur * np.sin(th) + ut * np.cos(th)


# ------------------------------------------------------------------ errors / reading
class FFInputError(SystemExit):
    pass


def _fail(msg):
    raise FFInputError('[gal_seed_ff] INPUT ERROR: ' + msg + '\n  (run with --probe to list what is there)')


def _idx(f):
    m = re.match(r'.*_(\d+)(\.\w+)?$', os.path.basename(f))
    if not m:
        raise ValueError(f)
    return int(m.group(1))


def _nodal_files(src, tag):
    fs = [f for f in glob.glob(os.path.join(src, 'nodal_%s_*' % glob.escape(tag)))
          if re.match(r'nodal_%s_\d+(\.\w+)?$' % re.escape(tag), os.path.basename(f))]
    return sorted(fs, key=_idx)


def _tags(src):
    tags = {}
    for f in sorted(os.listdir(src)):
        m = re.match(r'nodal_(.+)_(\d+)(\.\w+)?$', f)
        if m:
            tags.setdefault(m.group(1), []).append(int(m.group(2)))
    return tags


def norm_cols(names):
    out = []
    for n in names:
        n = n.strip().strip('#').strip().lower()
        n = ALIASES.get(n, n)
        out.append(n)
    return out


def sniff_file(path, cols=None):
    """-> (col_names, skiprows, ncols, delimiter).  A header line of names wins over the default; --cols overrides."""
    with open(path) as fh:
        first = fh.readline()
        second = fh.readline()
    toks = first.replace(',', ' ').split()
    skip = 0
    header = None
    delim = ',' if ',' in first else None
    try:
        [float(t) for t in toks]
    except ValueError:
        header, skip = norm_cols(toks), 1
        toks = second.replace(',', ' ').split()
        delim = ',' if ',' in second else None
    nc = len(toks)
    if cols:
        names = norm_cols(cols.split(','))
    elif header:
        names = header
    elif nc <= 2:
        names = ['psi', 'omega'][:nc]
    else:
        names = None
    if names is not None and len(names) != nc:
        _fail('%s has %d columns but column names are %s (fix --cols)' % (path, nc, names))
    return names, skip, nc, delim


def read_nodes(path):
    try:
        with open(path) as fh:
            first = fh.readline().split()
        xy = np.loadtxt(path, skiprows=1 if len(first) == 1 else 0, ndmin=2)
    except Exception as e:                                               # noqa
        _fail('cannot parse nodes file %s: %s' % (path, e))
    if xy.shape[1] < 2:
        _fail('nodes file %s: want columns x y' % path)
    return xy[:, 0], xy[:, 1]


def read_series(src, tag='D', Tend=300.0, W=30.0, dts=0.25, nodes=None, cols=None):
    """-> dict x, y, t (nt,), fields {name: (nt, nn)}, tcl, cd, cl (or None), meta."""
    out = dict(tcl=None, cd=None, cl=None, fields={})
    if not os.path.exists(src):
        _fail('source %s does not exist' % src)
    if src.endswith('.npz'):
        try:
            z = np.load(src, allow_pickle=False)
        except Exception as e:                                           # noqa
            _fail('cannot open %s: %s' % (src, e))
        keys = {ALIASES.get(k.lower(), k.lower()): k for k in z.files}
        miss = [k for k in ('x', 'y', 't') if k not in keys]
        if miss:
            _fail('%s lacks keys %s (has %s)' % (src, miss, z.files))
        out['x'], out['y'], out['t'] = (np.asarray(z[keys[k]], float).ravel() for k in ('x', 'y', 't'))
        for k in ('psi', 'u', 'v', 'omega', 'p'):
            if k in keys:
                out['fields'][k] = np.asarray(z[keys[k]], float)
        for k in ('tcl', 'cd', 'cl'):
            if k in keys:
                out[k] = np.asarray(z[keys[k]], float)
        return _check(out, src)
    if not os.path.isdir(src):
        _fail('%s is neither a directory nor a .npz' % src)
    fs = _nodal_files(src, tag)
    if not fs:
        _fail('no nodal_%s_<n> files in %s (tags present: %s)' % (tag, src, sorted(_tags(src)) or 'none'))
    names, skip, nc, delim = sniff_file(fs[0], cols)
    if names is None:
        _fail('%s has %d columns and no header; pass --cols (e.g. u,v,p or x,y,u,v,p or psi,omega,u,v)' % (fs[0], nc))
    bad = [n for n in names if n not in KNOWN and n not in ('-', '_', 'skip')]
    if bad:
        _fail('unknown column name(s) %s (known: %s; use - to skip a column)' % (bad, ', '.join(KNOWN)))
    tf = os.path.join(src, 'times_%s.txt' % tag)
    if os.path.exists(tf):
        t = np.loadtxt(tf, ndmin=1)
    else:
        t = np.array([Tend - W + dts * _idx(f) for f in fs])
    if len(t) != len(fs):
        _fail('%s has %d times but %d nodal files' % (tf, len(t), len(fs)))
    data = []
    for f in fs:
        try:
            a = np.loadtxt(f, skiprows=skip, ndmin=2, delimiter=delim)
        except Exception as e:                                           # noqa
            _fail('cannot parse %s: %s' % (f, e))
        data.append(a)
    shp = {a.shape for a in data}
    if len(shp) != 1:
        sizes = {}
        for f, a in zip(fs, data):
            sizes.setdefault(a.shape, []).append(os.path.basename(f))
        _fail('snapshots have differing shapes %s (mixed meshes / partial write?) e.g. %s' % (
            sorted(sizes)[:4], {k: v[:2] for k, v in list(sizes.items())[:3]}))
    A = np.stack(data)                                                   # (nt, nn, nc)
    for i, n in enumerate(names):
        if n in ('x', 'y'):
            v = A[:, :, i]
            if np.ptp(v, axis=0).max() > 1e-9 * max(1, np.abs(v).max()):
                _fail('column %s differs between snapshots (moving mesh?)' % n)
            out[n] = v[0]
        elif n in KNOWN:
            out['fields'][n] = A[:, :, i]
    if 'x' not in out:
        nf = nodes or os.path.join(src, 'nodes.txt')
        if not os.path.exists(nf):
            _fail('nodes file %s missing (write it with scripts/mknodes.py, pass --nodes, or give x,y columns)' % nf)
        out['x'], out['y'] = read_nodes(nf)
        if out['x'].size != A.shape[1]:
            _fail('nodes %s has %d nodes but snapshots have %d rows' % (nf, out['x'].size, A.shape[1]))
    out['t'] = np.asarray(t, float)
    cf = os.path.join(src, 'cdcl_%s.csv' % tag)
    if os.path.exists(cf):
        try:
            a = np.loadtxt(cf, delimiter=',', skiprows=1, ndmin=2)
        except Exception as e:                                           # noqa
            _fail('cannot parse %s (want header + t,cd,cl rows): %s' % (cf, e))
        if a.shape[1] < 3:
            _fail('%s has %d columns, want t,cd,cl' % (cf, a.shape[1]))
        out['tcl'], out['cd'], out['cl'] = a[:, 0], a[:, 1], a[:, 2]
    return _check(out, src)


def _check(out, src):
    x, y, t = out['x'], out['y'], out['t']
    nn = x.size
    if y.size != nn:
        _fail('x has %d entries, y %d' % (nn, y.size))
    F = out['fields']
    if 'psi' not in F and not ('u' in F and 'v' in F):
        _fail('%s has neither psi nor (u, v) (fields: %s)' % (src, sorted(F)))
    for k, a in F.items():
        if a.shape != (len(t), nn):
            _fail('%s: field %s has shape %s, want (nt=%d, nn=%d)' % (src, k, a.shape, len(t), nn))
    use = ['psi'] if 'psi' in F else ['u', 'v']
    for k in use:
        if not np.all(np.isfinite(F[k])):
            bad = np.where(~np.all(np.isfinite(F[k]), axis=1))[0]
            _fail('non-finite %s values in snapshot(s) %s' % (k, bad[:5].tolist()))
    if len(np.unique(t)) != len(t):
        _fail('duplicate snapshot times (times file / Tend,W,dts wrong?)')
    o = np.argsort(t)
    if np.any(o != np.arange(len(t))):
        out['t'] = t[o]
        out['fields'] = {k: a[o] for k, a in F.items()}
    r = np.hypot(x, y)
    if r.min() < 1 - 1e-6:
        _fail('nodes inside the cylinder (min r = %.6f): wrong units / origin? (unit cylinder at 0 expected)' % r.min())
    return out


def probe(src, tag=None, Tend=300.0, W=30.0, dts=0.25, nodes=None, cols=None, out=print):
    """List files / fields / times; no fitting.  Returns an info dict."""
    info = {}
    if not os.path.exists(src):
        out('MISSING: %s does not exist' % src)
        return info
    if src.endswith('.npz'):
        try:
            z = np.load(src, allow_pickle=False)
        except Exception as e:                                           # noqa
            out('cannot open %s: %s' % (src, e)); return info
        out('npz %s:' % src)
        for k in z.files:
            out('  %-6s shape=%s dtype=%s' % (k, z[k].shape, z[k].dtype))
        keys = {ALIASES.get(k.lower(), k.lower()) for k in z.files}
        have = [k for k in ('psi', 'u', 'v', 'omega', 'p') if k in keys]
        need = [k for k in ('x', 'y', 't') if k not in keys]
        out('  fields: %s -> seed from %s' % (have, 'psi' if 'psi' in keys else
                                              'velocity (u,v)' if {'u', 'v'} <= keys else 'NOTHING (need psi or u,v)'))
        out('  npz OK' if not need else '  npz MISSING keys: %s' % need)
        if 't' in z.files:
            t = np.sort(z['t']); out('  t = %.4f .. %.4f (%d, dt~%.4g)' % (t[0], t[-1], len(t),
                                                                          np.median(np.diff(t)) if len(t) > 1 else 0))
        return dict(keys=z.files)
    allf = sorted(os.listdir(src))
    out('dir %s: %d entries' % (src, len(allf)))
    tags = _tags(src)
    if not tags:
        out('NO nodal_<tag>_<n> files. Other files (first 30): %s' % allf[:30])
    for tg, ids in sorted(tags.items()):
        ids = sorted(ids)
        gaps = len(ids) != ids[-1] - ids[0] + 1
        out('tag %-8s nodal files: %d, index %d..%d%s' % (tg, len(ids), ids[0], ids[-1], '  (GAPS in index)' if gaps else ''))
        fs = _nodal_files(src, tg)
        try:
            names, skip, nc, delim = sniff_file(fs[0], cols)
            a0 = np.loadtxt(fs[0], skiprows=skip, ndmin=2, delimiter=delim)
            a1 = np.loadtxt(fs[-1], skiprows=skip, ndmin=2, delimiter=delim)
            out('   first %s: %d rows x %d cols, columns %s%s; last: %d x %d' % (
                os.path.basename(fs[0]), a0.shape[0], a0.shape[1], names or '?',
                ' (header)' if skip else ' (--cols)' if cols else ' (default)' if names else
                ' -> AMBIGUOUS: pass --cols, e.g. u,v,p', *a1.shape))
            if names:
                for i, n in enumerate(names):
                    if n in KNOWN:
                        out('   %-6s range (first snapshot) [%.4g, %.4g]' % (n, a0[:, i].min(), a0[:, i].max()))
                src_f = 'psi' if 'psi' in names else 'velocity (u,v)' if {'u', 'v'} <= set(names) else 'NOTHING'
                out('   seed would be built from: %s  (omega/p never used)' % src_f)
            info.setdefault('tags', {})[tg] = dict(n=len(ids), rows=a0.shape[0], cols=a0.shape[1], names=names)
        except SystemExit as e:
            out('   %s' % e)
        except Exception as e:                                           # noqa
            out('   cannot read %s: %s' % (fs[0], e))
        tf = os.path.join(src, 'times_%s.txt' % tg)
        if os.path.exists(tf):
            t = np.loadtxt(tf, ndmin=1); out('   times_%s.txt: %d times %.4f .. %.4f' % (tg, t.size, t.min(), t.max()))
            if t.size != len(ids):
                out('   MISMATCH: %d times vs %d nodal files' % (t.size, len(ids)))
        else:
            out('   no times_%s.txt -> t = Tend - W + dts*n = %.4f .. %.4f  (Tend=%g W=%g dts=%g: must match ff2seed!)'
                % (tg, Tend - W + dts * ids[0], Tend - W + dts * ids[-1], Tend, W, dts))
        cf = os.path.join(src, 'cdcl_%s.csv' % tg)
        if os.path.exists(cf):
            try:
                hdr = open(cf).readline().strip()
                a = np.loadtxt(cf, delimiter=',', skiprows=1, ndmin=2)
                out("   cdcl_%s.csv: header '%s', %d rows, t = %.4f .. %.4f, <cd> last 20%% = %.5f"
                    % (tg, hdr, len(a), a[0, 0], a[-1, 0], a[int(0.8 * len(a)):, 1].mean()))
            except Exception as e:                                       # noqa
                out('   cdcl_%s.csv unreadable: %s' % (tg, e))
        else:
            out('   no cdcl_%s.csv (Omega from a lift proxy; Cd = nan)' % tg)
    nf = nodes or os.path.join(src, 'nodes.txt')
    if os.path.exists(nf):
        try:
            x, y = read_nodes(nf); r = np.hypot(x, y)
            rings = detect_rings(x, y)
            out('nodes %s: %d nodes, r = %.4f .. %.4f; %s' % (nf, x.size, r.min(), r.max(),
                '%d rings (ring path)' % len(rings) if rings is not None else 'not on rings (Clough-Tocher path)'))
            for tg, d in info.get('tags', {}).items():
                if d['rows'] != x.size:
                    out('   MISMATCH: tag %s has %d rows per snapshot, nodes has %d' % (tg, d['rows'], x.size))
            info['nodes'] = x.size
        except SystemExit as e:
            out(str(e))
    elif not any('x' in (d.get('names') or []) for d in info.get('tags', {}).values()):
        out('NO nodes file %s (write it with scripts/mknodes.py, pass --nodes, or give x,y columns)' % nf)
    if tag and tags and tag not in tags:
        out('requested --tag %s NOT FOUND (have: %s)' % (tag, sorted(tags)))
    return info


# ------------------------------------------------------------------ period / time fit
def zero_cross_period(t, s):
    s = s - s.mean()
    i = np.where((s[:-1] < 0) & (s[1:] >= 0))[0]
    if len(i) < 3:
        return None
    z = t[i] - s[i] * (t[i + 1] - t[i]) / (s[i + 1] - s[i])
    return np.diff(z).mean()


def fft_period(t, s):
    tu = np.linspace(t[0], t[-1], len(t))
    s = np.interp(tu, t, s - s.mean()); n = 8 * len(s)
    F = np.abs(np.fft.rfft(s * np.hanning(len(s)), n)); f = np.fft.rfftfreq(n, tu[1] - tu[0])
    return 1.0 / f[1 + np.argmax(F[1:])]


def harm_fit(t, Y, Om, K):
    kk = np.arange(-K, K + 1)
    E = np.exp(1j * np.outer(t - t[0], kk * Om))
    C = np.linalg.lstsq(E, Y.astype(complex), rcond=None)[0]
    rel = np.linalg.norm(E @ C - Y) / max(np.linalg.norm(Y - Y.mean(0)), 1e-300)
    return C * np.exp(-1j * kk * Om * t[0])[:, None], rel                # referenced to t = 0


def estimate_omega(t, Y, K, lift, tl, pr=log):
    T = zero_cross_period(tl, lift)
    src = 'lift zero crossings'
    if T is None:
        T, src = fft_period(tl, lift), 'FFT peak'
    Om0 = 2 * np.pi / T
    sub = Y[:, :: max(1, Y.shape[1] // 600)]
    lo, hi = Om0 * 0.98, Om0 * 1.02
    g = (np.sqrt(5) - 1) / 2
    for _ in range(50):
        m1, m2 = hi - g * (hi - lo), lo + g * (hi - lo)
        if harm_fit(t, sub, m1, K)[1] < harm_fit(t, sub, m2, K)[1]:
            hi = m2
        else:
            lo = m1
    Om = 0.5 * (lo + hi)
    pr('Omega: %s T=%.6f -> Om0=%.6f; refined Om=%.10f (St=Om/pi=%.8f)' % (src, T, Om0, Om, Om / np.pi))
    return Om


# ------------------------------------------------------------------ spatial transfer -> theta harmonics
def detect_rings(x, y, tol=1e-7, min_pts=5):
    r = np.hypot(x, y); key = np.round(r / tol).astype(np.int64)
    u, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
    if len(u) > 5000 or cnt.min() < min_pts:
        return None
    return [np.where(inv == i)[0] for i in range(len(u))]


class RingTransfer:
    """nodes on circles: per-ring trig LSQ -> harmonics (nring, nk, 2M+1), cubic spline in log r."""

    def __init__(self, x, y, C, rings, M):
        th = np.arctan2(y, x); r = np.hypot(x, y)
        nk = C.shape[0]
        self.rr = np.array([r[ix].mean() for ix in rings])
        G = np.zeros((len(rings), nk, 2 * M + 1), complex)
        self.Mcap = M
        for i, ix in enumerate(rings):
            Mi = min(M, (len(ix) - 1) // 2)
            self.Mcap = min(self.Mcap, Mi)
            mi = np.arange(-Mi, Mi + 1)
            sol = np.linalg.lstsq(np.exp(1j * np.outer(th[ix], mi)), C[:, ix].T, rcond=None)[0]
            G[i, :, M - Mi:M + Mi + 1] = sol.T
        self.sp = CubicSpline(np.log(self.rr), G, axis=0, bc_type='not-a-knot')
        self.Rff = self.rr[-1]

    def __call__(self, rq):
        rq = np.asarray(rq, float)
        F = np.zeros((len(rq),) + self.sp.c.shape[2:], complex)
        ins = rq <= self.Rff + 1e-12
        F[ins] = self.sp(np.log(np.clip(rq[ins], self.rr[0], self.rr[-1])))
        return np.moveaxis(F, 0, 2)                                      # (nk, 2M+1, n)


class ScatteredTransfer:
    """unstructured nodes: Clough-Tocher on (x, y), sampled on (r, uniform theta), theta FFT; chunked in r."""

    def __init__(self, x, y, C, M, nth_min=64):
        self.ip = CloughTocher2DInterpolator(np.c_[x, y], C.T)
        self.M = M
        self.nth = GF.good_size(max(2 * M + 2, nth_min))
        self.Rff = float(np.hypot(x, y).max())
        self.nk = C.shape[0]
        self.Mcap = M

    def __call__(self, rq, chunk=None):
        rq = np.asarray(rq, float)
        th = 2 * np.pi * np.arange(self.nth) / self.nth
        mi = np.arange(-self.M, self.M + 1) % self.nth
        out = np.zeros((self.nk, 2 * self.M + 1, len(rq)), complex)
        chunk = chunk or max(1, int(2e6 // (self.nth * max(self.nk, 1))))
        for s in range(0, len(rq), chunk):
            R, T = np.meshgrid(rq[s:s + chunk], th, indexing='ij')
            V = np.nan_to_num(self.ip(R.ravel() * np.cos(T.ravel()), R.ravel() * np.sin(T.ravel())))
            V = V.reshape(R.shape + (self.nk,))
            Fm = np.fft.fft(V, axis=1) / self.nth
            out[:, :, s:s + chunk] = np.transpose(Fm[:, mi, :], (2, 1, 0))
        return out


def make_transfer(x, y, C, M):
    rings = detect_rings(x, y)
    if rings is not None:
        return RingTransfer(x, y, C, rings, M), 'rings(%d)' % len(rings)
    return ScatteredTransfer(x, y, C, M), 'Clough-Tocher'


def taper(r, a, b):
    s = np.clip((r - a) / (b - a), 0, 1)
    return np.where(s <= 0, 1.0, np.where(s >= 1, 0.0, 0.5 * (1 + np.cos(np.pi * s))))


class PsiField:
    """perturbation psi theta-harmonics (2K+1, 2M+1, n) at any r in [1, 100] (tapered; 0 beyond R_ff)."""

    def __init__(self, x, y, CH, M, mode, R, taper_frac, pr=log):
        self.mode, self.M = mode, M
        if mode == 'psi':
            self.T, self.path = make_transfer(x, y, CH['psi'], M)
        else:
            th = np.arctan2(y, x)
            ur = CH['u'] * np.cos(th) + CH['v'] * np.sin(th)
            ut = -CH['u'] * np.sin(th) + CH['v'] * np.cos(th)
            nk = ur.shape[0]
            self.T, self.path = make_transfer(x, y, np.concatenate([ur, ut]), M)
            self.nk = nk
            # m = 0: psi_0(r) = -int_1^r u_th,0 dr on a dense aux grid (spline antiderivative)
            ra = 1 + (self.T.Rff - 1) * (np.linspace(0, 1, 2001) ** 2)
            ra[-1] = self.T.Rff
            ut0 = self.T(ra)[nk:, M, :]                                  # (nk, na)
            self.psi0 = CubicSpline(ra, ut0.T, axis=0).antiderivative()
        self.Rff = self.T.Rff
        self.R = R
        self.tap = (taper_frac * self.Rff, self.Rff) if self.Rff < R - 1e-9 else None
        if self.T.Mcap < M:
            pr('WARNING: some ring has < 2M+1 points: its harmonics |m| > %d are zero' % self.T.Mcap)

    def __call__(self, r, chunk=128):
        r = np.asarray(r, float)
        if len(r) > chunk:                                               # bound temporaries (velocity: 2x channels)
            out = None
            for s in range(0, len(r), chunk):
                f = self(r[s:s + chunk], chunk)
                if out is None:
                    out = np.empty(f.shape[:2] + (len(r),), complex)
                out[:, :, s:s + chunk] = f
            return out
        if self.mode == 'psi':
            F = self.T(r)
        else:
            H = self.T(r)
            nk, M = self.nk, self.M
            m = GF.mvec(M).astype(float)
            with np.errstate(divide='ignore', invalid='ignore'):
                F = r[None, None, :] * H[:nk] / (1j * m[None, :, None])
            del H
            F[:, M] = -self.psi0(np.clip(r, 1.0, self.Rff)).T
            F[:, :, r > self.Rff + 1e-12] = 0
        if self.tap is not None:
            F *= np.where(r > self.Rff, 0.0, taper(r, *self.tap))[None, None, :]
        return F

    def derivs(self, r0, eta=0.25, npt=9):
        """(psi, psi_r, psi_rr) at r0 by a quartic LSQ over r0 + eta*(-4..4) (clipped to [1, 100])."""
        rr = np.clip(r0 + eta * np.arange(-(npt // 2), npt // 2 + 1), 1.0, self.R)
        rr = np.unique(rr)
        F = self(rr)                                                     # (nk, 2M+1, npt)
        s = rr - r0
        V = np.vander(s, 5, increasing=True)
        cf = np.linalg.lstsq(V, F.reshape(-1, len(rr)).T, rcond=None)[0].T.reshape(F.shape[:2] + (5,))
        return cf[..., 0], cf[..., 1], 2 * cf[..., 2]


# ------------------------------------------------------------------ phase
def anchor(c, B):
    K, M = GF.dims(c)
    rq, wq = B.quad()
    return (wq * rq) @ (B.eval(rq) @ c[K + 1, M + 1])


def shift_tau(c, tau0):
    K, _ = GF.dims(c)
    return c * np.exp(1j * np.arange(-K, K + 1) * tau0)[:, None, None]


def align_phase(c, B, ref=None):
    """-> (c(tau + tau0), tau0)."""
    K, _ = GF.dims(c)
    if ref is None:
        tau0 = float(-np.angle(anchor(c, B)))
        c *= np.exp(1j * np.arange(-K, K + 1) * tau0)[:, None, None]      # in place (production c is 1.4 GB)
        return c, tau0
    if ref.shape[2] != c.shape[2]:
        raise SystemExit('--ref radial dim %d != seed %d (same target layout needed)' % (ref.shape[2], c.shape[2]))
    Kr = min(K, GF.dims(ref)[0]); kk = np.arange(-Kr, Kr + 1)
    Mr = min(GF.dims(c)[1], GF.dims(ref)[1])
    cc = GF.resize(c, Kr, Mr); rr = GF.resize(ref, Kr, Mr)
    a = np.array([np.vdot(rr[i], cc[i]) for i in range(2 * Kr + 1)])
    f = lambda s: np.real(np.sum(a * np.exp(1j * kk * s)))
    g = np.linspace(0, 2 * np.pi, 721); tau0 = g[np.argmax([f(s) for s in g])]
    from scipy.optimize import minimize_scalar
    tau0 = float(minimize_scalar(lambda s: -f(s), bracket=(tau0 - 0.01, tau0, tau0 + 0.01)).x)
    c *= np.exp(1j * np.arange(-K, K + 1) * tau0)[:, None, None]
    return c, tau0


def load_ref(path, B):
    z = np.load(path, allow_pickle=False)
    if 'c' in z.files:
        return z['c']
    if 'x' in z.files and 'meta' in z.files:
        meta = json.loads(str(z['meta']))
        K, M = meta['size']['K'], meta['size']['M']
        return GF.unpack(z['x'][:-1].reshape(-1, B.n), K, M, -1)
    raise SystemExit('--ref %s: want key c or {x, meta}' % path)


# ------------------------------------------------------------------ main pipeline
def build_seed(data, K, M, B, R=100.0, taper_frac=0.8, ref=None, field='auto', pr=log, pfit=None):
    t0 = time.time()
    x, y, t = data['x'], data['y'], np.asarray(data['t'], float)
    Fd = data['fields']
    mode = ('psi' if 'psi' in Fd else 'vel') if field == 'auto' else field
    if mode == 'psi' and 'psi' not in Fd:
        _fail('--field psi but no psi in the data (fields %s)' % sorted(Fd))
    if mode == 'vel' and not ('u' in Fd and 'v' in Fd):
        _fail('--field vel but no u,v in the data (fields %s)' % sorted(Fd))
    Ys = {'psi': Fd['psi']} if mode == 'psi' else {'u': Fd['u'], 'v': Fd['v']}
    if len(t) < 2 * K + 2:
        _fail('%d snapshots < 2K+2 = %d: cannot fit K=%d time harmonics' % (len(t), 2 * K + 2, K))
    lift, tl = data.get('cl'), data.get('tcl')
    if lift is not None:
        m = tl > tl[-1] - 100
        lift, tl = lift[m], tl[m]
        lsrc = 'cdcl csv'
    elif mode == 'psi':
        lift, tl, lsrc = Ys['psi'] @ np.sign(y), t, 'proxy sum psi*sign(y)'
    else:
        box = (x > 1.5) & (x < 10) & (np.abs(y) < 2)
        box = box if box.any() else np.ones_like(x, bool)
        lift, tl, lsrc = Ys['v'][:, box].mean(axis=1), t, 'proxy wake-box mean v'
    pr('field=%s (%s); lift signal: %s' % (mode, 'psi' if mode == 'psi' else 'velocity -> psi', lsrc))
    Om = estimate_omega(t, Ys['psi' if mode == 'psi' else 'v'], K, lift, tl, pr)
    span = (t[-1] - t[0]) * Om / (2 * np.pi)
    dtmax = np.max(np.diff(t))
    pr('series: %d snapshots, %.2f periods, max dt %.4g (%.1f samples per period of harmonic K=%d)' % (
        len(t), span, dtmax, 2 * np.pi / (K * Om * dtmax), K))
    if span < 1:
        _fail('the series spans %.2f < 1 period (T=%.4f): cannot fit/phase-align' % (span, 2 * np.pi / Om))
    if 2 * np.pi / (K * Om * dtmax) < 2:
        pr('WARNING: dt too coarse for harmonic K=%d (aliasing); fit residual will show it' % K)
    CH, fr = {}, []
    for k_, Y in Ys.items():
        CH[k_], rel = harm_fit(t, Y, Om, K)
        fr.append(rel)
    fitrel = max(fr)
    pr('time-harmonic fit residual (nodes): %.2e  [aperiodicity/transients/aliasing; want < 1e-3]' % fitrel)
    r_n, th_n = np.hypot(x, y), np.arctan2(y, x)
    if mode == 'psi':
        CH['psi'][K] -= psi_base(r_n, th_n)
    else:
        ub, vb = u_base(x, y)
        CH['u'][K] -= ub; CH['v'][K] -= vb
    t1 = time.time()
    PF = PsiField(x, y, CH, M, mode, R, taper_frac, pr)
    fb, _ = get_base()
    ln = lift_nodes(B)
    jl, vl = [], None
    if ln:
        jl, vl = hermite_fix(B, ln, lambda r0: _add_base_derivs(PF.derivs(r0), r0, fb, K, M), fb, M,
                             GF.kvec(K))
    P = Projector(B, jl, pfit=pfit)
    G = PF(P.rq)                                                         # (2K+1, 2M+1, nq)
    t2 = time.time()
    pr('spatial path %s, R_ff=%.2f, taper %s; transfer %.1fs' % (
        PF.path, PF.Rff, 'on [%.2f, %.2f]' % PF.tap if PF.tap else 'off', t2 - t1))
    c = np.zeros((2 * K + 1, 2 * M + 1, B.n), complex)
    num = den = 0.0
    for i in range(2 * K + 1):
        cc, res, nb = P.solve(G[i].T, vl[i] if jl else None)
        c[i] = cc.T
        num += res.sum(); den += nb.sum()
    tot = float(np.sqrt(num / max(den, 1e-300)))
    Ek, Em = GS.energy_km(G, P.wq * P.rq)
    del G
    c, sdef, rdef = GS.sym_real(c)
    c, tau0 = align_phase(c, B, ref)
    D = np.nan
    if data.get('cd') is not None:
        tc, cd = data['tcl'], data['cd']
        nper = int(np.floor((tc[-1] - tc[0]) * Om / (2 * np.pi)))
        if nper >= 1:
            D = float(cd[tc >= tc[-1] - nper * 2 * np.pi / Om].mean())
    rep = dict(Omega=Om, St=Om / np.pi, Cd=D, fit_resid=fitrel, proj_resid=tot, S_defect_before=sdef,
               real_defect_before=rdef, tau0=tau0, edge_k=float(np.sqrt(Ek[[0, -1]].sum() / max(Ek.sum(), 1e-300))),
               edge_m=float(np.sqrt(Em[[0, -1]].sum() / max(Em.sum(), 1e-300))), R_ff=PF.Rff, path=PF.path,
               mode=mode, hermite_nodes=ln, seconds=time.time() - t0)
    pr('radial projection residual (rel L2 r dr): %.2e; Fix(S) defect before P_S %.2e; realness %.2e' % (tot, sdef, rdef))
    pr('energy share of |k|=K %.2e, of |m|=M %.2e (truncation indicators)' % (rep['edge_k'], rep['edge_m']))
    pr('seed: Omega=%.10f St=%.8f Cd=%.6f tau0=%.5f (%.1fs, peak RSS %.2f GB)' % (
        Om, Om / np.pi, D, tau0, rep['seconds'], GS.rss_gb()))
    return c, rep


def _add_base_derivs(d, r0, fb, K, M):
    """PsiField.derivs gives the PERTURBATION; hermite_fix expects TOTAL (it subtracts the base) -> add it back."""
    d = [np.array(a, complex) for a in d]
    if M >= 1:
        for q in range(3):
            fq = float(fb(np.array([r0]), q)[0])
            d[q][K, M + 1] += fq / 2j
            d[q][K, M - 1] -= fq / 2j
    return d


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
    ap.add_argument('src', help='FreeFEM dir (nodal_<tag>_*, nodes.txt, cdcl_<tag>.csv, times_<tag>.txt) or .npz')
    ap.add_argument('--probe', action='store_true', help='only list files/fields/times found, then exit')
    ap.add_argument('--tag', default='D'); ap.add_argument('--Tend', type=float, default=300.0)
    ap.add_argument('--W', type=float, default=30.0); ap.add_argument('--dts', type=float, default=0.25)
    ap.add_argument('--nodes', default=None)
    ap.add_argument('--cols', default=None, help='column names of the nodal files, e.g. u,v,p or x,y,u,v,p')
    ap.add_argument('--field', default='auto', choices=('auto', 'psi', 'vel'))
    ap.add_argument('--taper', type=float, default=0.8, help='taper start as a fraction of R_ff')
    GS.add_target_args(ap)
    ap.add_argument('--ref', default=None, help='reference seed npz ({x,meta} or c) for phase alignment')
    ap.add_argument('--out', default='gal_seed_ff_%s.npz')
    a = ap.parse_args(argv)
    if a.probe:
        probe(a.src, a.tag, a.Tend, a.W, a.dts, a.nodes, a.cols)
        return
    t0 = time.time()
    B, K, M, layout, size = GS.resolve_target(a, K_fallback=8)
    log('target layout=%s size=%s n_radial=%d (%d elems, p %d..%d) K=%d M=%d GAL_LIFT=%d' % (
        layout, size, B.n, len(B.elems), min(np.atleast_1d(B.p)), B.deg, K, M, int(GS.env_lift())))
    data = read_series(a.src, a.tag, a.Tend, a.W, a.dts, a.nodes, a.cols)
    log('%d snapshots, %d nodes, t = %.3f .. %.3f, fields %s' % (len(data['t']), data['x'].size, data['t'][0],
                                                                 data['t'][-1], sorted(data['fields'])))
    ref = load_ref(a.ref, B) if a.ref else None
    pfit = PFIT_DEFAULT if a.pfit is None else a.pfit
    c, rep = build_seed(data, K, M, B, taper_frac=a.taper, ref=ref, field=a.field, pfit=pfit)
    out = a.out % a.tag if '%s' in a.out else a.out
    x, meta = to_packed(c, rep['Omega'], B, K, M, layout, size, source='ff:' + a.src, tag=a.tag, field=rep['mode'],
                        Cd=float(rep['Cd']), tau0=float(rep['tau0']), fit_resid=float(rep['fit_resid']),
                        proj_resid=float(rep['proj_resid']), R_ff=float(rep['R_ff']), pfit=pfit)
    log(check_core_compat(meta))
    save_packed(out, x, meta)
    log('saved packed x (%d = %d*%d+1, %.0f MB) -> %s  [%.1fs, peak RSS %.2f GB]' % (
        x.size, meta['fixS_dim'], meta['n_radial'], x.nbytes / 2**20, out, time.time() - t0, GS.rss_gb()))
    GS.run_verify(a, x, B, K, M)


if __name__ == '__main__':
    main()
