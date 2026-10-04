"""defect_dd.py -- the gal_core Galerkin residual (all rows: interior Galerkin rows, gal_bc r = R closure rows,
phase border row) evaluated in double-double (dd) arithmetic, plus its arb reference and its run-time
|.|-evaluation T_R (docs 82 §3, 92; round v22 item B12 part 1).

What is evaluated (mirror of gal_core.Core.residual with use_bc_rows=True, and gal_core.residual's phase row):
    R[k,m,j] = sum_q W_q ( F_r(k,m,r_q) conj((Ay)_r)(m,r_q,j) + F_th conj((Ay)_th) ),   W_q = 2 pi w_q r_q
    F_r  = i k Omega u_r + nu i m Z / r - (Z * U_th)          Z = zeta + zeta_base (TOTAL vorticity,
    F_th = i k Omega u_th - nu Z' + (Z * U_r)                   zeta_base = -2 sin th / r^2),  U = u + U_base,
    '*' = alias-free (tau, theta) product truncated to (K, M);  psi_base = (r - 2 + 1/r) sin th (gal_bc).
    Rows j = trace_idx[0] (m != 0) and trace_idx[1] (all m) are REPLACED by gal_bc.boundary_rows (row A, row B,
    D eliminated through the drag functional), phase row = Im <ref_{k=1}, c_{k=1}>.
Inputs: c (dd), Omega (dd), ref (float64, exact).  Every other number is an arb-computed table rounded to dd
with a stored error bound (dd_tables.py): exact Gauss nodes/weights, exact C^2 basis, exact test fields incl.
the arb pressure harmonics, exact base flow, exact closure symbols.  gal_bc's Oseen wake source: v27 (147 §2) the certified
map uses the TRUE s_m, arb-enclosed (dd_tables.ssrc_arb, rounded to dd with its radius booked like any table);
gal_bc's float ssrc (scipy quad, unbounded error ~1e-13) is used only by the float-sync tests (ssrc="float").
Row B follows gal_bc.resolve_dtn(M) (v23; production M = 603 -> 'exact'): symbol mode uses the arb symbol
tables (dd_tables.closure_tables_arb); exact mode uses gal_bc's factored DtN X_k = L_k Ur^T at Omega_hi as
DECLARED exact float inputs (tables UrT, L; rel = abs = 0), row B = R (om_r - L_k (Ur^T om)).

One pipeline, three backends (so the arb reference and T_R are the same graph as the dd evaluation):
    DDB   dd complex arrays (CD)                     -> R_dd
    ARB   numpy object arrays of python-flint acb     -> R_arb (reference, exact tables)
    ABS   float64 nonneg arrays, every op |.|-monotone (a-b -> |a|+|b|, conj/i -> id), conv(|Z|,|U|)
          -> T_R (run-time absolute-value residual; float rounding covered by an explicit inflation)
Combined a-priori bound: dd_bounds.runtime_bound (92 §6).

Modes
    python3 defect_dd.py            # selftest (dd vs arb vs float gal_core, bound check), ~1 min
    python3 defect_dd.py --time     # + dd FFT timing

dd algorithms: TwoSum, Veltkamp TwoProd (no FMA), AccurateDWPlusDW (JMP Alg. 6, 3u^2) and DWTimesDW1
(JMP Alg. 10, 7u^2), u = 2^-53.  Preconditions asserted at run time: every nonzero dd product has
2^-900 <= |hi| <= 2^900 (no subnormal lo parts, no overflow).
"""
import os, sys, time, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gal_fourier as gf                      # noqa: E402
from gal_basis import RadialBasis, uniform_geometric   # noqa: E402
from gal_core import Core                     # noqa: E402

U = 2.0 ** -53
_FLOOR, _CEIL = 2.0 ** -900, 2.0 ** 900
CHECK_RANGE = True


class RangeError(FloatingPointError):
    pass


def _chk(*arrs):
    if not CHECK_RANGE:
        return
    for a in arrs:
        aa = np.abs(a)
        if np.any((aa > 0) & (aa < _FLOOR)) or np.any(aa > _CEIL):
            raise RangeError("dd product outside [2^-900, 2^900]: the JMP bounds' no-underflow/overflow "
                             "precondition fails (raise dd_tables.FLUSH or rescale)")


# ------------------------------------------------------------------ dd primitives
_SPL = 134217729.0  # 2^27 + 1


def two_sum(a, b):
    s = a + b
    bb = s - a
    return s, (a - (s - bb)) + (b - bb)


def fast_two_sum(a, b):
    s = a + b
    return s, b - (s - a)


def _split(a):
    c = _SPL * a
    h = c - (c - a)
    return h, a - h


def two_prod(a, b):
    p = a * b
    ah, al = _split(a)
    bh, bl = _split(b)
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


def dd_add(xh, xl, yh, yl):
    s, e = two_sum(xh, yh)
    t, f = two_sum(xl, yl)
    e = e + t
    s, e = fast_two_sum(s, e)
    e = e + f
    return fast_two_sum(s, e)


def dd_mul(xh, xl, yh, yl):
    p, e = two_prod(xh, yh)
    e = e + (xh * yl + xl * yh)
    return fast_two_sum(p, e)


class CD:
    """complex double-double array: (rh + rl) + i (ih + il)."""
    __slots__ = ("rh", "rl", "ih", "il")

    def __init__(s, rh, rl=None, ih=None, il=None):
        rh = np.asarray(rh, float)
        z = np.zeros_like(rh)
        s.rh, s.rl = rh, (z if rl is None else np.asarray(rl, float))
        s.ih = z.copy() if ih is None else np.asarray(ih, float)
        s.il = z.copy() if il is None else np.asarray(il, float)

    @staticmethod
    def of(z):
        z = np.asarray(z, complex)
        return CD(z.real.copy(), None, z.imag.copy(), None)

    @staticmethod
    def zeros(shape):
        z = np.zeros(shape)
        return CD(z, z.copy(), z.copy(), z.copy())

    @property
    def shape(s):
        return s.rh.shape

    def __getitem__(s, i):
        return CD(s.rh[i], s.rl[i], s.ih[i], s.il[i])

    def __setitem__(s, i, v):
        s.rh[i], s.rl[i], s.ih[i], s.il[i] = v.rh, v.rl, v.ih, v.il

    def __add__(s, o):
        a, b = dd_add(s.rh, s.rl, o.rh, o.rl)
        c, d = dd_add(s.ih, s.il, o.ih, o.il)
        return CD(a, b, c, d)

    def __neg__(s):
        return CD(-s.rh, -s.rl, -s.ih, -s.il)

    def __sub__(s, o):
        return s + (-o)

    def __mul__(s, o):
        a = dd_mul(s.rh, s.rl, o.rh, o.rl)
        b = dd_mul(s.ih, s.il, o.ih, o.il)
        c = dd_mul(s.rh, s.rl, o.ih, o.il)
        d = dd_mul(s.ih, s.il, o.rh, o.rl)
        _chk(a[0], b[0], c[0], d[0])
        re = dd_add(a[0], a[1], -b[0], -b[1])
        im = dd_add(c[0], c[1], d[0], d[1])
        return CD(re[0], re[1], im[0], im[1])

    def conj(s):
        return CD(s.rh, s.rl, -s.ih, -s.il)

    def times_i(s):
        return CD(-s.ih, -s.il, s.rh, s.rl)

    def copy(s):
        return CD(s.rh.copy(), s.rl.copy(), s.ih.copy(), s.il.copy())

    def tsum(s, axis):
        """balanced pairwise (tree) sum along axis: depth ceil(log2 n) dd_adds (zero padding exact)."""
        x = CD(*(np.moveaxis(a, axis, -1) for a in (s.rh, s.rl, s.ih, s.il)))
        while x.shape[-1] > 1:
            n = x.shape[-1]
            if n % 2:
                x = CD(*(np.concatenate([a, np.zeros(a.shape[:-1] + (1,))], -1) for a in (x.rh, x.rl, x.ih, x.il)))
                n += 1
            h = n // 2
            x = x[..., :h] + x[..., h:]
        return x[..., 0]

    def c128(s):
        return (s.rh + s.rl) + 1j * (s.ih + s.il)

    def bcast(s, shape):
        return CD(*(np.broadcast_to(a, shape) for a in (s.rh, s.rl, s.ih, s.il)))

    def swap(s, a, b):
        return CD(*(np.swapaxes(x, a, b) for x in (s.rh, s.rl, s.ih, s.il)))


def real_dd(h, l):
    return CD(h, l)


def dd_recip(r):
    """1/r in dd for float64 r (exact input)."""
    q = 1.0 / r
    p, e = two_prod(r, q)
    lo = ((1.0 - p) - e) / r
    return fast_two_sum(q, lo)


def dd_const(x_mp):
    import mpmath as mp
    h = float(x_mp)
    return h, float(x_mp - mp.mpf(h))


# ------------------------------------------------------------------ dd kernels
def conv_direct(a, b, K, M):
    """alias-free truncated product, dd, direct convolution over (k,m); a,b: (2K+1,2M+1,nq)."""
    out = CD.zeros(a.shape)
    for k1 in range(-K, K + 1):
        k_lo, k_hi = max(-K, -K + k1), min(K, K + k1)   # k = k1 + k2, |k2| <= K
        for m1 in range(-M, M + 1):
            m_lo, m_hi = max(-M, -M + m1), min(M, M + m1)
            av = a[k1 + K, m1 + M]
            bs = b[k_lo - k1 + K:k_hi - k1 + K + 1, m_lo - m1 + M:m_hi - m1 + M + 1]
            sl = (slice(k_lo + K, k_hi + K + 1), slice(m_lo + M, m_hi + M + 1))
            out[sl] = out[sl] + bs * av.bcast(bs.shape)
    return out


_TW = {}


def _twiddles(N):
    if N not in _TW:
        import mpmath as mp
        mp.mp.prec = 140
        rh, rl, ih, il = (np.empty(N // 2) for _ in range(4))
        for j in range(N // 2):
            c = mp.cospi(mp.mpf(2 * j) / N)
            s = -mp.sinpi(mp.mpf(2 * j) / N)
            rh[j], rl[j] = dd_const(c)
            ih[j], il[j] = dd_const(s)
        _TW[N] = CD(rh, rl, ih, il)
    return _TW[N]


def fft_dd(x, inverse=False):
    """radix-2 DIF FFT along the last axis (length power of 2), dd complex, unnormalised.
    Twiddles correctly rounded to dd from mpmath (140 bits)."""
    N = x.shape[-1]
    assert N & (N - 1) == 0
    lead = x.shape[:-1]
    y = x
    L = N
    while L > 1:
        h = L // 2
        tw = _twiddles(L)
        if inverse:
            tw = tw.conj()
        yy = CD(*(a.reshape(lead + (N // L, L)) for a in (y.rh, y.rl, y.ih, y.il)))
        a, b = yy[..., :h], yy[..., h:]
        top = a + b
        bot = (a - b) * tw.bcast(a.shape)
        y = CD(*(np.concatenate([p, q], axis=-1).reshape(lead + (N,))
                 for p, q in zip((top.rh, top.rl, top.ih, top.il), (bot.rh, bot.rl, bot.ih, bot.il))))
        L = h
    # bit reversal
    bits = N.bit_length() - 1
    idx = np.arange(N)
    rev = np.zeros(N, int)
    for b_ in range(bits):
        rev |= ((idx >> b_) & 1) << (bits - 1 - b_)
    return y[..., rev]


CONV_Q_CELLS = int(os.environ.get("DD_CONV_CELLS", str(1 << 20)))   # grid cells per q-chunk (v27 memory cap)


def conv_fft_dd(a, b, K, M):
    """alias-free truncated product via dd FFTs on a power-of-2 grid (τ then θ axes).  v27: chunked over the
    radial points q (each q is independent, so the chunked result is bitwise identical; memory ~ 40 dd grids
    of CONV_Q_CELLS cells ~ 1.3 GB at the default)."""
    Nt = 1 << int(np.ceil(np.log2(3 * K + 2)))
    Nm = 1 << int(np.ceil(np.log2(3 * M + 2)))
    nq = a.shape[2]
    qc = max(1, CONV_Q_CELLS // (Nt * Nm))
    if nq > qc:
        out = CD.zeros(a.shape)
        for q0 in range(0, nq, qc):
            sl = (slice(None), slice(None), slice(q0, min(nq, q0 + qc)))
            out[sl] = conv_fft_dd(a[sl], b[sl], K, M)
        return out

    def to_grid(c):
        g = CD.zeros((Nt, Nm, nq))
        for kk in range(-K, K + 1):
            for mm in range(-M, M + 1):
                g[kk % Nt, mm % Nm] = c[kk + K, mm + M]
        g = g.swap(0, 2)                          # (nq, Nm, Nt)
        g = fft_dd(g, inverse=True)               # along τ
        g = g.swap(1, 2)                          # (nq, Nt, Nm)
        return fft_dd(g, inverse=True)            # along θ

    fa, fb = to_grid(a), to_grid(b)
    p = fa * fb
    p = fft_dd(p)                                  # θ
    p = p.swap(1, 2)
    p = fft_dd(p)                                  # τ ; (nq, Nm, Nt)
    p = p.swap(0, 2)                               # (Nt, Nm, nq)
    out = CD.zeros(a.shape)
    s = 1.0 / (Nt * Nm)                            # power of 2: exact scaling
    for kk in range(-K, K + 1):
        for mm in range(-M, M + 1):
            v = p[kk % Nt, mm % Nm]
            out[kk + K, mm + M] = CD(v.rh * s, v.rl * s, v.ih * s, v.il * s)
    return out




# ------------------------------------------------------------------ float64 radix-2 FFT (for the ABS conv)
def fft_f64(x, inverse=False):
    """radix-2 DIF, complex128, twiddles = hi parts of the correctly rounded dd twiddles (|err| <= u(1+3u))."""
    N = x.shape[-1]
    assert N & (N - 1) == 0
    lead = x.shape[:-1]
    y = x
    L = N
    while L > 1:
        h = L // 2
        tw = _twiddles(L)
        w = tw.rh + 1j * tw.ih
        if inverse:
            w = np.conj(w)
        yy = y.reshape(lead + (N // L, L))
        a, b = yy[..., :h], yy[..., h:]
        y = np.concatenate([a + b, (a - b) * w], axis=-1).reshape(lead + (N,))
        L = h
    bits = N.bit_length() - 1
    idx = np.arange(N)
    rev = np.zeros(N, int)
    for b_ in range(bits):
        rev |= ((idx >> b_) & 1) << (bits - 1 - b_)
    return y[..., rev]


def conv_abs_fft(a, b, K, M):
    """upper bound of conv(a, b) (a, b >= 0, (2K+1, 2M+1, nq)), truncated to (K, M): float FFT product plus the
    Lemma F' bound at unit roundoff (dd_bounds.conv_bound_f64), per radial point."""
    import dd_bounds as DB
    Nt = 1 << int(np.ceil(np.log2(3 * K + 2)))
    Nm = 1 << int(np.ceil(np.log2(3 * M + 2)))
    nq = a.shape[2]

    def grid(c):
        g = np.zeros((c.shape[2], Nt, Nm), complex)
        kk = np.arange(-K, K + 1) % Nt
        mm = np.arange(-M, M + 1) % Nm
        g[:, kk[:, None], mm[None, :]] = np.moveaxis(c, 2, 0)
        return fft_f64(fft_f64(g, True).swapaxes(1, 2), True)          # (nq, Nm, Nt)

    kk = np.arange(-K, K + 1) % Nt
    mm = np.arange(-M, M + 1) % Nm
    c = np.empty(a.shape)
    qc = max(1, int(2 ** 24 // (Nt * Nm)))                           # <= 256 MB complex per grid
    for q0 in range(0, nq, qc):
        qs = slice(q0, min(nq, q0 + qc))
        p = grid(a[:, :, qs]) * grid(b[:, :, qs])
        p = fft_f64(fft_f64(p).swapaxes(1, 2)) / (Nt * Nm)            # (nq, Nt, Nm)
        c[:, :, qs] = np.moveaxis(p[:, kk[:, None], mm[None, :]].real, 0, 2)
    e = np.array([DB.conv_bound_f64(Nt * Nm, a[..., q].sum(), np.sqrt((a[..., q] ** 2).sum()),
                                    b[..., q].sum(), np.sqrt((b[..., q] ** 2).sum())) for q in range(nq)])
    return np.maximum(c, 0.0) + e[None, None, :], e


# ------------------------------------------------------------------ backends
def conv_direct_g(B, a, b, K, M):
    """alias-free truncated product by direct convolution (any backend)."""
    out = B.zeros(a.shape)
    for k1 in range(-K, K + 1):
        k_lo, k_hi = max(-K, -K + k1), min(K, K + k1)
        for m1 in range(-M, M + 1):
            m_lo, m_hi = max(-M, -M + m1), min(M, M + m1)
            av = a[k1 + K, m1 + M]
            bs = b[k_lo - k1 + K:k_hi - k1 + K + 1, m_lo - m1 + M:m_hi - m1 + M + 1]
            sl = (slice(k_lo + K, k_hi + K + 1), slice(m_lo + M, m_hi + M + 1))
            out[sl] = B.add(out[sl], B.mul(bs, av[None, None]))
    return out


# ------------------------------------------------------------------ Ozaki (error-free slice) contraction, v27 B12
# Rump ExtractVector per row (shared exponent along the contracted axis); slices run until the remainder is
# EXACTLY zero (checked), so X = sum_a S_a and Y = sum_b T_b exactly; every real GEMM S_a T_b^T is exact
# (integers < 2^rho times powers of two, 2 rho + ceil(log2 n) <= 53, unit-exponent sum >= -1074 checked);
# the exact products are accumulated in dd sequentially.  Error per real output entry (147 §3.2):
#     |err| <= gamma_{P'} sum_{a,b} |S_a| |T_b|^T,  P' = #accumulated terms (C_ADD u^2 per dd_add);
#     |s_t| <= 2|r_{t-1}| <= 2|x|  (round-to-nearest onto the grid, and |r_t| <= |r_{t-1}|),
#     so sum_a |S_a| <= 2 ns (|hi| + |lo|) elementwise (ns = max #slices of the hi or lo part)
#  => |err| <= gamma_{P'} 4 ns_x ns_y (|X| @ |Y|^T),  |.| = the ABS backend's |rh|+|rl|+|ih|+|il|.
# dd_bounds.runtime_bound converts this coefficient into extra chain depth.  Memory: O(ns (P + Q) n) per call.
OZ_NS_CAP = 48
OZ_GEMM_BYTES = int(os.environ.get("DD_OZ_GEMM_BYTES", str(1 << 26)))   # 64 MB GEMM output cap


def _oz_rho(n):
    return (53 - math.ceil(math.log2(max(n, 2)))) // 2


def _oz_slices(X, rho):
    """X (P, n) float -> (slices, min unit exponent); sum(slices) == X exactly (remainder checked == 0)."""
    Rm = np.array(X, float, copy=True)
    mu = np.max(np.abs(Rm), axis=1, keepdims=True)
    nz = mu > 0
    e = np.where(nz, np.floor(np.log2(np.where(nz, mu, 1.0))) + 1, 0.0)
    out, t, emin = [], 1, 1e9
    while np.any(Rm != 0):
        if t > OZ_NS_CAP:
            raise FloatingPointError("ozaki: remainder not zero after OZ_NS_CAP slices")
        unit = 2.0 ** (e - t * rho)
        sig = 1.5 * 2.0 ** 52 * unit
        s = (Rm + sig) - sig
        Rm = Rm - s
        out.append(s)
        emin = min(emin, float(np.min(np.where(nz, e - t * rho, 1e9))))
        t += 1
    return out, emin


def _oz_split_dd(h, l, rho):
    sh, e1 = _oz_slices(h, rho)
    sl, e2 = _oz_slices(l, rho)
    return sh + sl, max(len(sh), len(sl)), min(e1, e2)


class OzStats:
    """max slice counts / accumulated terms over all Ozaki calls of one evaluation (read by runtime_bound)."""

    def __init__(self):
        self.ns_x = self.ns_y = self.nterms = self.calls = 0

    def rec(self, nsx, nsy, nterms):
        self.ns_x, self.ns_y = max(self.ns_x, nsx), max(self.ns_y, nsy)
        self.nterms = max(self.nterms, nterms)
        self.calls += 1

    def coef_u2(self, c_add):
        """relative error coefficient, in units of u^2, of one Ozaki contraction w.r.t. its ABS value."""
        if not self.nterms:
            return 0.0
        g = self.nterms * c_add * 2.0 ** -106
        return g / (1 - g) * 4 * self.ns_x * self.ns_y / 2.0 ** -106


def _ozaki_core(X, Y, stats=None):
    """X: CD (P, n), Y: CD (Q, n)  ->  CD (P, Q) = X @ Y^T (error-free slices + dd accumulation)."""
    n = X.shape[1]
    rho = _oz_rho(n)
    # v28: exact power-of-two row rescaling (fixes 'slice-unit product below 2^-1074' on orbits whose coefficients
    # span >1000 binades, e.g. S2 M=160).  Row i of X and row j of Y are scaled by 2^-ex_i, 2^-ey_j (np.ldexp is
    # exact for normal numbers); the product entry is unscaled by 2^(ex_i+ey_j).  Unscaling is exact unless the
    # result is subnormal, in which case its absolute error is <= 2^-1074 per dd component (booked in
    # stats.unscale_abs; ~1e-323, far below any bound of interest).
    def _rowexp(h1, h2, l1, l2):   # v41: row max over hi AND lo (a recursive tiny piece may have zero hi parts)
        mx = np.max(np.stack([np.max(np.abs(a), axis=1) for a in (h1, h2, l1, l2)]), axis=0)
        e = np.zeros(mx.shape, int); nzr = mx > 0
        e[nzr] = np.frexp(mx[nzr])[1]
        return e
    ex = _rowexp(X.rh, X.ih, X.rl, X.il); ey = _rowexp(Y.rh, Y.ih, Y.rl, Y.il)
    sx = (-ex)[:, None]; sy = (-ey)[:, None]
    X = CD(np.ldexp(X.rh, sx), np.ldexp(X.rl, sx), np.ldexp(X.ih, sx), np.ldexp(X.il, sx))
    Y = CD(np.ldexp(Y.rh, sy), np.ldexp(Y.rl, sy), np.ldexp(Y.ih, sy), np.ldexp(Y.il, sy))
    # within-row dynamic range: after scaling every row max is in [1/2,1); entries below 2^-FL are flushed to 0
    # (so slice units stay >= 2^-(FL+~110) and products >= 2^-1074).  Dropped mass per entry <= 2^-FL, so the
    # absolute error of entry (i,j) is <= 4 n 2^-FL 2^(ex_i+ey_j)  (complex: 4 cross terms; |other operand| <= 1).
    FL = 420
    tiny = 2.0 ** -FL
    def _fl(a): return np.where(np.abs(a) < tiny, 0.0, a)
    assert all(np.all((a == 0) | (np.abs(a) >= tiny)) for a in (X.rh, X.rl, X.ih, X.il, Y.rh, Y.rl, Y.ih, Y.il)), \
        "ozaki core: tiny entries must be split off by ozaki_matmul"
    parts, emin = {}, {}
    for nm, a in (("xr", (X.rh, X.rl)), ("xi", (X.ih, X.il)), ("yr", (Y.rh, Y.rl)), ("yi", (Y.ih, Y.il))):
        sl, ns, mn = _oz_split_dd(a[0], a[1], rho)
        parts[nm] = (sl, ns)
        emin[nm] = mn
    P, Q = X.shape[0], Y.shape[0]
    acc = {c: [np.zeros((P, Q)), np.zeros((P, Q))] for c in ("re", "im")}
    nt = {"re": 0, "im": 0}
    for xa, ya, comp, sg in (("xr", "yr", "re", 1.0), ("xi", "yi", "re", -1.0),
                             ("xr", "yi", "im", 1.0), ("xi", "yr", "im", 1.0)):
        Sx, Sy = parts[xa][0], parts[ya][0]
        if not Sx or not Sy:
            continue
        if emin[xa] + emin[ya] < -1074:
            raise FloatingPointError("ozaki: slice-unit product below 2^-1074 (inexact GEMM); rescale input")
        z0 = np.zeros((P, Q))
        gb = max(1, OZ_GEMM_BYTES // (8 * P * Q))              # y-slices per GEMM (caps the Z temporary)
        for g0 in range(0, len(Sy), gb):
            grp = Sy[g0:g0 + gb]
            Yst = np.concatenate(grp, axis=0)              # (len(grp) Q, n)
            for s in Sx:
                Z = s @ Yst.T                              # exact
                for b in range(len(grp)):
                    acc[comp] = list(dd_add(acc[comp][0], acc[comp][1], sg * Z[:, b * Q:(b + 1) * Q], z0))
                    nt[comp] += 1
    if stats is not None:
        stats.rec(max(parts["xr"][1], parts["xi"][1]), max(parts["yr"][1], parts["yi"][1]), max(nt.values()))
    sc = ex[:, None] + ey[None, :]
    out = [np.ldexp(acc["re"][0], sc), np.ldexp(acc["re"][1], sc), np.ldexp(acc["im"][0], sc), np.ldexp(acc["im"][1], sc)]
    if stats is not None:
        sub = any(np.any((o != 0) & (np.abs(o) < 2.0 ** -1022)) for o in out)
        # subnormal results: unscaling rounds with absolute error <= 2^-1074 per dd component (booked by the
        # caller as 2^-1070 * nterms, see side/defect_run.py)
        stats.unscale_abs = max(getattr(stats, "unscale_abs", 0.0), 2.0 ** -1073 if sub else 0.0)
    return CD(*out)


def ozaki_matmul(X, Y, stats=None, _depth=0):
    """X: CD (P, n), Y: CD (Q, n) -> CD (P, Q) = X @ Y^T EXACTLY up to dd accumulation (v28).
    Entries are split by magnitude relative to their row max: X = X_big + X_tiny with X_tiny = entries below
    2^-420 * rowmax(X) (same for Y).  X@Y^T = X_big@Y_big^T + X_tiny@Y^T + X_big@Y_tiny^T; the tiny parts are
    handled recursively (their own row rescaling brings them to O(1)), so nothing is dropped.  Depth <= 12 (both operands may recurse) covers
    the full 2^-1074..2^1024 double range."""
    if _depth > 12:
        raise FloatingPointError("ozaki: dynamic-range recursion too deep")
    def split(A):
        # v41 fix: per-COMPONENT split (the core needs every nonzero hi AND lo component >= 2^-420*rowmax); row max over all
        # four components, so rows whose remaining hi parts are zero still shrink the threshold (v28: hi only -> stuck recursion).
        mx = np.max(np.stack([np.max(np.abs(a), axis=1) for a in (A.rh, A.rl, A.ih, A.il)]), axis=0)
        thr = (np.ldexp(1.0, np.frexp(np.where(mx > 0, mx, 1.0))[1] - 420))[:, None]
        big = lambda a: np.where(np.abs(a) >= thr, a, 0.0)
        sm = lambda a: np.where(np.abs(a) >= thr, 0.0, a)
        Ab = CD(big(A.rh), big(A.rl), big(A.ih), big(A.il))
        As = CD(sm(A.rh), sm(A.rl), sm(A.ih), sm(A.il))
        return Ab, As, any(np.any(a != 0) for a in (As.rh, As.rl, As.ih, As.il))
    Xb, Xs, hx = split(X); Yb, Ys, hy = split(Y)
    Z = _ozaki_core(Xb, Yb, stats)
    for flag, (A, B) in ((hx, (Xs, Y)), (hy, (Xb, Ys))):
        if flag:
            Z = Z + ozaki_matmul(A, B, stats, _depth + 1)
            if stats is not None:
                stats.nterms += 1          # one extra dd accumulation per recursive piece (counted in coef_u2)
    return Z


class DDB:
    kind = "dd"

    def __init__(self, conv="fft", contract="dd", stats=None, mchunk=None):
        self.convmode = conv
        self.mchunk = mchunk
        self.cmode = contract
        self.oz = stats if stats is not None else OzStats()

    def tab(self, t):
        return CD(*t["c"])

    def ex(self, a):
        return CD.of(np.asarray(a, complex))

    def dd(self, h, l):
        return CD(np.asarray(h, float), np.asarray(l, float))

    zeros = staticmethod(CD.zeros)

    def mul(self, x, y):
        return x * y

    def add(self, x, y):
        return x + y

    def sub(self, x, y):
        return x - y

    def neg(self, x):
        return -x

    def conj(self, x):
        return x.conj()

    def ti(self, x):
        return x.times_i()

    def im(self, x):
        return CD(x.ih, x.il)

    def tsum(self, x, axis):
        return x.tsum(axis)

    def copy(self, x):
        return x.copy()

    def conv(self, a, b, K, M):
        return conv_fft_dd(a, b, K, M) if self.convmode == "fft" else conv_direct_g(self, a, b, K, M)

    def contract(self, x, tab):
        """sum over the last axis of x against axis 1 of tab (q, n): (..., n) -> (..., q); tree sum
        (contract='ozaki': error-free slice GEMM for 2-D tables)."""
        if self.cmode == "ozaki" and len(tab.shape) == 2:
            lead = x.shape[:-1]
            X = CD(*(np.ascontiguousarray(np.broadcast_to(a, x.shape)).reshape(-1, x.shape[-1])
                     for a in (x.rh, x.rl, x.ih, x.il)))
            Z = ozaki_matmul(X, tab, self.oz)
            return CD(*(a.reshape(lead + (tab.shape[0],)) for a in (Z.rh, Z.rl, Z.ih, Z.il)))
        return self.tsum(self.mul(x[..., None, :], tab), -1)

    def pair(self, F, A):
        """sum_q F[k,m,q] conj(A[m,q,j]) -> (k, m, j); tree sum over q (contract='ozaki': per-m slice GEMM)."""
        if self.cmode == "ozaki":
            nk, nm, nj = F.shape[0], F.shape[1], A.shape[2]
            out = CD.zeros((nk, nm, nj))
            Ac = A.conj()
            for i in range(nm):
                Y = CD(*(np.ascontiguousarray(a[i].T) for a in (Ac.rh, Ac.rl, Ac.ih, Ac.il)))
                Xi = CD(*(np.ascontiguousarray(a[:, i]) for a in (F.rh, F.rl, F.ih, F.il)))
                out[:, i] = ozaki_matmul(Xi, Y, self.oz)
            return out
        return self.tsum(self.mul(F[..., None], self.conj(A)[None]), 2)


class ARB:
    kind = "arb"

    def __init__(self):
        import flint
        self.acb, self.arb = flint.acb, flint.arb
        self.I = flint.acb(0, 1)
        self._conj = np.vectorize(lambda z: self.acb(z).conjugate(), otypes=[object])
        self._im = np.vectorize(lambda z: self.acb(self.acb(z).imag), otypes=[object])
        self._ex = np.vectorize(lambda z: self.acb(self.arb(float(np.real(z))), self.arb(float(np.imag(z)))), otypes=[object])

    def tab(self, t):
        return np.asarray(t, dtype=object)

    def ex(self, a):
        return self._ex(np.asarray(a, complex))

    def dd(self, h, l):
        f = np.vectorize(lambda a, b: self.acb(self.arb(float(a)) + self.arb(float(b))), otypes=[object])
        return f(np.asarray(h, float), np.asarray(l, float))

    def zeros(self, shape):
        return np.full(shape, self.acb(0), dtype=object)

    def mul(self, x, y):
        return x * y

    def add(self, x, y):
        return x + y

    def sub(self, x, y):
        return x - y

    def neg(self, x):
        return -x

    def conj(self, x):
        return self._conj(x)

    def ti(self, x):
        return x * self.I

    def im(self, x):
        return self._im(x)

    def tsum(self, x, axis):
        return np.sum(x, axis=axis)

    def copy(self, x):
        return np.array(x, dtype=object, copy=True)

    def conv(self, a, b, K, M):
        return conv_direct_g(self, a, b, K, M)

    def contract(self, x, tab):
        """sum over the last axis of x against axis 1 of tab (q, n): (..., n) -> (..., q); tree sum."""
        return self.tsum(self.mul(x[..., None, :], tab), -1)

    def pair(self, F, A):
        """sum_q F[k,m,q] conj(A[m,q,j]) -> (k, m, j); tree sum over q."""
        return self.tsum(self.mul(F[..., None], self.conj(A)[None]), 2)


class ABS:
    """|.|-evaluation: float64 nonneg arrays.  Every op is monotone; float rounding is covered by the
    inflation (1 + 2 L_f u) applied by the caller (dd_bounds.runtime_bound)."""
    kind = "abs"

    def __init__(self, conv="fft", eps=None, replace=None, mchunk=None):
        self.convmode = conv
        self.mchunk = mchunk
        self.eps = eps or {}            # name -> absolute flush error added to |table|
        self.replace = replace          # (name, value): table replaced by the constant value (flush term)
        self.conv_err = []              # per conv call: per-q float-FFT error bound e_q (added into the output)
        self.conv_in = []               # per conv call: per-q (l1, l2) norms of both inputs (for the dd FFT bound)

    def tabn(self, name, t):
        a = sum(np.abs(x) for x in t["c"]) + self.eps.get(name, 0.0)
        if self.replace is not None:
            if name == self.replace[0]:
                return np.full_like(a, self.replace[1])
        return a

    def tab(self, t):
        return sum(np.abs(x) for x in t["c"])

    def ex(self, a):
        return np.abs(np.asarray(a, complex))

    def dd(self, h, l):
        return np.abs(np.asarray(h, float)) + np.abs(np.asarray(l, float))

    def zeros(self, shape):
        return np.zeros(shape)

    def mul(self, x, y):
        with np.errstate(under="raise", over="raise"):   # fl(xy) >= (1-u) xy needs no underflow
            return x * y

    def add(self, x, y):
        with np.errstate(over="raise"):
            return x + y

    sub = add

    def neg(self, x):
        return x

    conj = ti = im = neg

    def tsum(self, x, axis):
        return np.sum(x, axis=axis)

    def copy(self, x):
        return x.copy()

    def contract(self, x, tab):              # nonneg BLAS/einsum sums: every fl op >= (1-u) exact
        with np.errstate(under="raise", over="raise"):
            return x @ tab.T

    def pair(self, F, A):
        with np.errstate(under="raise", over="raise"):
            return np.einsum("kmq,mqj->kmj", F, A, optimize=True)

    def conv(self, a, b, K, M):
        nrm = lambda x: (x.sum(axis=(0, 1)), np.sqrt((x ** 2).sum(axis=(0, 1))))
        self.conv_in.append(nrm(a) + nrm(b))
        if self.convmode == "fft":
            c, e = conv_abs_fft(a, b, K, M)
            self.conv_err.append(e)
            return c
        return conv_direct_g(self, a, b, K, M)


TABLES = ("Pr", "P1", "S0", "S1", "T0", "T1", "SR0", "SR1", "ri", "W", "base", "pa", "pb", "Q1", "Q2",
          "PR", "P3one", "FR")
CONSTS = ("nu", "nupi", "invR", "invR2", "invR3", "R")
CLOSURE = ("E", "Einv", "q2", "tsin", "rs", "Rm")          # dtn = 'symbol'
CLOSURE_EXACT = ("UrT", "L")                                  # dtn = 'exact' (gal_bc factored Jacobi-Anger DtN)


def exact_closure_float(M, K, Om_h, R=100.0, Re=65.0):
    """gal_bc's exact row-B DtN in factored form, X_k = L_k Ur^T, at Omega = Om_h (float): UrT (r, N) real,
    L (2K+1, N, r) complex.  DECLARED exact float inputs (like ssrc): the dd/arb closure row is
    R (om_r - L_k (Ur^T om)) evaluated exactly on these numbers; Omega_lo does not enter X (|dX| Om_l ~ 1e-17)."""
    import gal_bc
    cl = gal_bc.closure_for(M, R, Re, dtn="exact")
    UrT = np.ascontiguousarray(cl.exact_basis().Ur.T)
    L = np.stack([cl.exact_factor(k, float(Om_h)) for k in range(-K, K + 1)])
    return {"UrT": UrT, "L": L}


def _exact_dd_tables(F):
    z = lambda a: np.zeros(a.shape)
    return {n: {"c": (np.real(a).copy(), z(a), np.imag(a).copy() if np.iscomplexobj(a) else z(a), z(a)),
                "rel": 0.0, "abs": 0.0} for n, a in F.items()}


def _exact_arb_tables(F):
    import flint
    f = np.vectorize(lambda z: flint.acb(float(np.real(z)), float(np.imag(z))), otypes=[object])
    return {n: f(np.asarray(a, complex)) for n, a in F.items()}


def backend_tables(B, D=None, T=None, CT=None, CTa=None):
    """tables in backend form.  D: dd tables (dd_tables.load_or_build); T: arb tables; CT: closure dd tables
    (dict name -> {'c': ...}); CTa: closure arb tables."""
    out = {}
    if B.kind == "arb":
        for k in TABLES:
            out[k] = np.asarray(T[k], dtype=object)
        for k in CONSTS:
            out[k] = T["const"][k]
        if CTa is not None:
            for k in CTa:                                 # CLOSURE (symbol) or CLOSURE_EXACT
                out[k] = CTa[k]
        return out
    tb = (lambda n, t: B.tabn(n, t)) if B.kind == "abs" else (lambda n, t: B.tab(t))
    for k in TABLES:
        out[k] = tb(k, D[k])
    for k in CONSTS:
        c = D["c_" + k]["c"]
        out[k] = (abs(c[0]) + abs(c[1]) + abs(c[2]) + abs(c[3])) if B.kind == "abs" else CD(*(np.asarray(x) for x in c))
    if CT is not None:
        for k in CT:
            out[k] = tb(k, CT[k])
    return out


# ------------------------------------------------------------------ the pipeline (one graph, three backends)
def galerkin_rows(B, T, c, Om, K, M):
    """interior Galerkin rows (2K+1, 2M+1, n) = gal_core.Core.residual before the trace-row replacement."""
    mv = np.arange(-M, M + 1).astype(float)
    m = B.ex(mv[None, :, None])
    m2 = B.ex((mv ** 2)[None, :, None])

    def contract(name):                       # sum_j c[k,m,j] tab[q,j]  -> (2K+1, 2M+1, nq)
        return B.contract(c, T[name])
    Xpr, Xp1, XS0, XS1, XT0, XT1 = (contract(t) for t in ("Pr", "P1", "S0", "S1", "T0", "T1"))
    ur = B.ti(B.mul(m, Xpr))
    ut = B.neg(Xp1)
    z = B.add(XS0, B.mul(m2, XS1))
    z1 = B.add(XT0, B.mul(m2, XT1))
    # TOTAL fields: base flow (k = 0, m = +-1), zeta_base = -2 sin th / r^2
    bs = T["base"]
    Ur, Ut, Z, Z1 = B.copy(ur), B.copy(ut), B.copy(z), B.copy(z1)
    for F, d in ((Ur, 0), (Ut, 1), (Z, 2), (Z1, 3)):
        for s_i, mm in enumerate((1, -1)):
            F[K, M + mm] = B.add(F[K, M + mm], bs[d, s_i])
    Nr = B.neg(B.conv(Z, Ut, K, M))
    Nt = B.conv(Z, Ur, K, M)
    kk = B.ti(B.mul(B.ex(np.arange(-K, K + 1).astype(float)[:, None, None]), Om))     # i (k Omega), dd_mul
    ri = T["ri"][None, None, :]
    nu = T["nu"]
    Fr = B.add(B.add(B.mul(kk, ur), B.ti(B.mul(B.mul(B.mul(nu, m), Z), ri))), Nr)
    Ft = B.add(B.sub(B.mul(kk, ut), B.mul(nu, Z1)), Nt)
    W = T["W"][None, None, :]
    FrW, FtW = B.mul(Fr, W), B.mul(Ft, W)
    return pairing_chunked(B, T, M, FrW, FtW)


def pairing_chunked(B, T, M, FrW, FtW):
    """R = sum_q FrW conj(Ar) + FtW conj(At), test fields built per block of m (memory: B.mchunk modes)."""
    mc = getattr(B, "mchunk", None) or (2 * M + 1)
    out = None
    for s0 in range(0, 2 * M + 1, mc):
        sl = slice(s0, min(2 * M + 1, s0 + mc))
        Ar, At = test_fields_g(B, T, M, sl)
        Rb = pairing_g(B, FrW[:, sl], FtW[:, sl], Ar, At)
        if out is None and mc >= 2 * M + 1:
            return Rb
        if out is None:
            out = B.zeros(FrW.shape[:2] + Rb.shape[2:])
        out[:, sl] = Rb
    return out


def test_fields_g(B, T, M, sl=slice(None)):
    """(Ay)_r, (Ay)_th : (2M+1, nq, n) [modes sl]  (Stokes part + arb pressure harmonic)."""
    mv = np.arange(-M, M + 1).astype(float)[sl]
    mt = B.ex(mv[:, None, None])
    m2t = B.ex((mv ** 2)[:, None, None])
    mut = B.ex(np.abs(mv)[:, None, None])
    ai = np.abs(mv).astype(int)
    Q1, Q2 = T["Q1"][ai][:, :, None], T["Q2"][ai][:, :, None]
    pa, pb = T["pa"][sl][:, None, :], T["pb"][sl][:, None, :]
    aq1, bq2 = B.mul(pa, Q1), B.mul(pb, Q2)
    Ar = B.add(B.ti(B.mul(mt, B.add(T["SR0"][None], B.mul(m2t, T["SR1"][None])))), B.mul(mut, B.sub(aq1, bq2)))
    At = B.add(B.neg(B.add(T["T0"][None], B.mul(m2t, T["T1"][None]))), B.ti(B.mul(mt, B.add(aq1, bq2))))
    return Ar, At


def pairing_g(B, FrW, FtW, Ar, At):
    """sum_q FrW conj(Ar) + FtW conj(At)  -> (2K+1, 2M+1, n); tree sums over q."""
    return B.add(B.pair(FrW, Ar), B.pair(FtW, At))


def closure_rows(B, T, c, K, M, ssrc):
    """gal_bc.boundary_rows: (rowA, rowB) each (2K+1, 2M+1) from the TOTAL trace at R; D by the drag row.
    Row B follows the tables: symbol ring form (CLOSURE) or, if T has "L", the exact DtN R (om_r - L_k Ur^T om).
    m = 0 column of row B: per gal_bc.m0_edge() (v62: 0F -> R psi_0'(R), DTN -> the table row), see _m0_swirl."""
    import gal_bc as _gb
    if _gb.knz_dtn_mode() == "arb":          # v69 (326): k != 0 arb tables are not carried by the dd tables yet
        raise NotImplementedError("defect_dd: GAL_DTN_KNZ=arb is not plumbed into the dd/arb closure tables (doc 326 S-list); "
                                  "refusing rather than certifying a different row than the solver used")
    k0arb = _gb.k0_dtn_mode() == "arb"       # v68 (317): exact k = 0 row R (om_r - X0 om) from table "X0"
    if k0arb and "X0" not in T:
        raise RuntimeError("defect_dd: GAL_DTN_K0=arb but the closure tables carry no 'X0' (k = 0 arb DtN table); "
                           "refusing to evaluate a row B different from the solver's")
    N = 2 * M + 1
    mv = np.arange(-M, M + 1).astype(float)
    TR = [B.contract(c, T["PR"][d][None, :])[..., 0] for d in range(4)]
    half = np.array([-0.5j, 0.5j])                          # +-1/(2i) at m = +1, -1
    for d in range(4):
        for s_i, mm in enumerate((1, -1)):
            TR[d][K, M + mm] = B.add(TR[d][K, M + mm], B.mul(T["FR"][d], B.ex(half[s_i])))
    T0, T1, T2, T3 = TR
    # drag D = Re F_x[k=0] = nu pi Im(p3_{+1} - p3_{-1}),  p3 = psi_rrr(1) total (base f'''(1) = -6)
    p3 = B.contract(c[K], T["P3one"][None, :])[..., 0]
    p3p = B.add(p3[M + 1], B.ex(3j))                        # -6/(2i) = 3i
    p3m = B.add(p3[M - 1], B.ex(-3j))
    D = B.mul(T["nupi"], B.im(B.sub(p3p, p3m)))
    Rx = T["R"]
    am = B.ex(np.abs(mv)[None, :])
    rowA = B.add(B.mul(Rx, T1), B.mul(am, T0))
    unit = np.zeros(N, complex)
    unit[M + 1], unit[M - 1] = -1j, 1j                           # 2 sinhat; v37: scaled by the TABLE R (was hard-coded 100)
    srcB = B.mul(Rx, B.ex(unit))
    # v27 B12: the Oseen wake source is the ARB-ENCLOSED s_m (dd_tables.ssrc_dd / ssrc_arb) whenever the closure
    # tables carry "ssrc" (default); the float gal_bc ssrc (scipy quad, no error bound) only for float-sync tests.
    sB = T["ssrc"] if "ssrc" in T else B.ex(ssrc)
    rowA[K] = B.sub(rowA[K], B.add(srcB, B.mul(B.mul(Rx, sB), D)))
    m2 = B.ex((mv ** 2)[None, :])
    om = B.neg(B.sub(B.add(T2, B.mul(T["invR"], T1)), B.mul(m2, B.mul(T["invR2"], T0))))
    omr = B.neg(B.add(B.sub(B.sub(B.add(T3, B.mul(T["invR"], T2)), B.mul(T["invR2"], T1)),
                            B.mul(m2, B.mul(T["invR2"], T1))), B.mul(B.ex(2 * mv[None, :] ** 2), B.mul(T["invR3"], T0))))
    if "L" in T:                                            # dtn = 'exact': R (om_r - L (Ur^T om))
        y = B.contract(om, T["UrT"])                        # (2K+1, r)
        if B.kind == "abs":
            with np.errstate(under="raise", over="raise"):
                Xom = np.einsum("kr,knr->kn", y, T["L"], optimize=True)
        else:
            Xom = B.contract(y, T["L"])                     # per-k factor, broadcast over k
        return rowA, _m0_swirl(B, _k0_row(B, T, B.mul(Rx, B.sub(omr, Xom)), om, omr, Rx, K, k0arb), Rx, T1, M)
    E, Einv = T["E"], T["Einv"]

    def ring(a):                                            # (2K+1, N_m) -> (2K+1, N_b)
        return B.contract(a, E)
    mm = B.ex(mv[None, :])
    g = B.sub(B.sub(B.sub(B.mul(Rx, ring(omr)), B.mul(T["q2"], ring(om))),
                    B.mul(T["tsin"], ring(B.ti(B.mul(mm, om))))), ring(B.mul(T["Rm"], om)))
    rowB = B.contract(B.mul(T["rs"], g), Einv)
    return rowA, _m0_swirl(B, _k0_row(B, T, rowB, om, omr, Rx, K, k0arb), Rx, T1, M)


def _k0_row(B, T, rowB, om, omr, Rx, K, k0arb):
    """v68 (doc 317), synced with gal_bc.Closure.rows_from_omega: under GAL_DTN_K0=arb the k = 0 row B is
    R (om_r - X0 om), X0 = the arb k = 0 DtN table (mid in the dd/abs tables, its entrywise radius carried as the
    flush error eps_X0 = max Xrad -> dd_bounds.runtime_bound T_flush; the ARB backend holds the full balls).
    X0 enters every monomial at most once (row B is linear in the trace), so the flush bound is valid.
    Applied BEFORE _m0_swirl, the same order as gal_bc.rows (0F overrides the m = 0 column afterwards)."""
    if not k0arb:
        return rowB
    rowB[K] = B.mul(Rx, B.sub(omr[K], B.contract(om[K], T["X0"])))
    return rowB


def k0arb_table(M, R, Re):
    """(X0 mid (N, N) float, X0 radius (N, N)) for GAL_DTN_K0=arb: the SAME table gal_bc's Closure loads."""
    import gal_bc
    cl = gal_bc.closure_for(M, R, Re)
    X, Xr = cl.k0_table_rad()
    return np.asarray(X, float), np.asarray(Xr, float)


def _m0_swirl(B, rowB, Rx, T1, M):
    """v62 (docs 240/241), synced with gal_bc.m0_edge(): GAL_BC_M0=0F (default v62-v66; v67 default is DTN, doc 309) replaces the m = 0 column of
    row B by R psi_0'(R) (Dirichlet swirl edge V(R) = 0); GAL_BC_M0=DTN keeps the Oseen row B (pre-v62)."""
    import gal_bc
    if gal_bc.m0_edge() == "0F":
        rowB[:, M] = B.mul(Rx, T1[:, M])
    return rowB


def phase_row_g(B, c, ref, K):
    """Im <ref_{k=1}, c_{k=1}> = Im sum conj(ref) c."""
    s = B.tsum(B.tsum(B.mul(B.conj(B.ex(ref[K + 1])), c[K + 1]), 1), 0)
    return B.im(s)


def full_residual(B, T, c, Om, K, M, trace_idx, ssrc, ref=None, bc_rows=True):
    R = galerkin_rows(B, T, c, Om, K, M)
    if bc_rows:
        rowA, rowB = closure_rows(B, T, c, K, M, ssrc)
        nz = np.arange(2 * M + 1) != M
        R[:, nz, trace_idx[0]] = rowA[:, nz]
        R[:, :, trace_idx[1]] = rowB
    ph = phase_row_g(B, c, ref, K) if ref is not None else None
    return R, ph


# ------------------------------------------------------------------ user-facing
def apply_meta_anchor(meta):
    """Freeze gal_bc's exact-DtN Omega anchor from a checkpoint meta (dict or JSON str) when it carries
    'dtn_anchor' (REVIEW2 M4: the certificate must evaluate row B with the SAME anchor as the solve).
    Returns the anchor now in force (None = grid anchoring)."""
    import json
    import gal_bc
    if isinstance(meta, (str, bytes, np.ndarray)):
        meta = json.loads(str(meta))
    Oa = (meta or {}).get("dtn_anchor")
    if Oa is not None:
        gal_bc.set_dtn_anchor(float(Oa))
    return gal_bc.get_dtn_anchor()


def load_xbar(path, size=None):
    """Load a gal_newton/gal_dns checkpoint for certificate evaluation: freezes the DtN anchor from meta,
    checks meta against size, returns (c, Omega, meta).  size defaults to meta['size_spec']."""
    import json
    import gal_core
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z["meta"])) if "meta" in z.files else {}
        x = np.array(z["x"]) if "x" in z.files else None
        cc = None if x is not None else (np.array(z["c"]), float(z["Omega"]))
    apply_meta_anchor(meta)
    size = size or meta.get("size_spec") or meta.get("size")
    if x is None:
        return cc[0], cc[1], meta
    if hasattr(gal_core, "check_meta"):
        gal_core.check_meta(meta, size)
    c, Om = gal_core.unpack_x(x, size)
    return c, Om, meta


# ---------------- ZONE_SPEC v93 §8 (P10): two-zone certification helpers ----------------
def zone_of(core):
    """ZoneLayout of a Core, or None (single zone; then no zone code path is taken)."""
    return getattr(core, "zone", None)


def assert_inactive_zero(c, zone):
    """§8: every inactive coefficient c[k, m, j] (act[m, j] False) must be EXACTLY 0 (no tolerance).
    c: complex/real ndarray or CD (all four dd components checked)."""
    if zone is None:
        return 0
    inact = ~np.asarray(zone.act)
    parts = (c.rh, c.rl, c.ih, c.il) if isinstance(c, CD) else (np.asarray(c),)
    bad = 0
    for a in parts:
        bad += int(np.count_nonzero(a[:, inact]))
    if bad:
        raise ValueError("zone: %d inactive coefficients are nonzero (cert requires exact zeros)" % bad)
    return 0


def zone_mask_rows(R, zone):
    """restrict a residual (CD, ndarray, or ABS float array) to the zone's active set (inactive rows -> exact 0).
    §3: with alias-free products the zone residual IS the single-zone M_out residual restricted to act, so the
    certified dd/|.| evaluation at M_out followed by this mask is the zone residual (the |.| bound only shrinks)."""
    if zone is None or R is None:
        return R
    A = np.asarray(zone.act)[None, :, :]
    if isinstance(R, CD):
        return CD(np.where(A, R.rh, 0.0), np.where(A, R.rl, 0.0), np.where(A, R.ih, 0.0), np.where(A, R.il, 0.0))
    return np.where(A, R, 0)


def zone_pack(R, zone):
    """gal_core.residual layout of the field part: gf.pack rows, active j only (zone) / all j (single)."""
    return zone.pack(R) if zone is not None else gf.pack(R, -1).ravel()


def interface_consistency(c_single, zone, basis=None, cinv=None):
    """§2 hook (P10): consistency error of the homogeneous interface condition psi_m = psi_m' = psi_m'' = 0 at r_d,
    psi_m = 0 on [1, r_d] for M_in < |m| <= M_out.
    c_single: a single-zone M_out coefficient array (e.g. the prolonged seed or the single-zone reference orbit).
    Returns dict:  cut = the coefficients removed by the clamp (exactly the inactive entries), 'abs'/'rel' l2 norms,
    'tail_rel' = ||P_{>M_in} c|| / ||c|| on the inner zone dofs, and 'h3_bound' = (cinv/h1)^3 * abs, the a-priori
    H^3 cost of cutting to zero across the first outer element h1 (cinv default p_e^2 of that element, the
    polynomial inverse constant).  The rigorous out-of-space term in the certificate is NOT this estimate: it is the
    residual of xbar tested against inner functions in modes M_in<|m|<=M_out, which def350 reports as 'zgap'
    (and which is part of the M_in band edge); this hook is the measured 'zclamp' input."""
    if zone is None:
        return dict(abs=0.0, rel=0.0, tail_rel=0.0, h3_bound=0.0)
    c = np.asarray(c_single)
    inact = ~np.asarray(zone.act)
    cut = np.where(inact[None], c, 0)
    a = float(np.linalg.norm(cut)); tot = float(np.linalg.norm(c))
    inner = ~np.asarray(zone._outer)
    ms = np.abs(np.arange(-zone.M_out, zone.M_out + 1))
    hi = ms > zone.M_in
    tin = float(np.linalg.norm(c[:, :, inner])) or 1.0
    tail = float(np.linalg.norm(c[:, hi][:, :, inner])) / tin
    b = basis or zone.basis
    e1 = zone.i_d                                             # first outer element [nodes[i_d], nodes[i_d+1]]
    h1 = float(b.nodes[e1 + 1] - b.nodes[e1])
    pe = int(np.atleast_1d(b.p)[min(e1, len(np.atleast_1d(b.p)) - 1)])
    cinv = float(pe * pe) if cinv is None else float(cinv)
    return dict(abs=a, rel=a / tot if tot else 0.0, tail_rel=tail, h1=h1, cinv=cinv,
                h3_bound=a * (cinv / h1) ** 3)


def ssrc_of(core):
    import gal_bc
    b = core.basis
    return gal_bc.closure_for(core.M, b.nodes[-1], 2.0 / core.nu).ssrc


class DDDefect:
    """dd residual of gal_core (all rows) with exact-rule arb->dd tables.
         D = DDDefect(core);  R, ph = D.residual(c_dd, (Om_h, Om_l), ref)
       c_dd: CD (2K+1, 2M+1, n) Hermitian; ref: float64 phase reference (gal_core.PHASE_REF) or None."""

    def __init__(self, core, conv="fft", tables=None, prec=200, Re=65.0, dtn=None, ssrc="arb", contract="dd"):
        import dd_tables as DT
        import gal_bc
        assert ssrc in ("arb", "float") and contract in ("dd", "ozaki")
        self.ssrc_mode, self.contract = ssrc, contract
        self.oz = OzStats()                                  # filled by residual() in ozaki mode
        self.core, self.K, self.M = core, core.K, core.M
        self.dtn = gal_bc.resolve_dtn(core.M, dtn)          # same resolution as gal_core / gal_jac (dtn=None)
        self.prec, self.Re = prec, Re
        self.D = tables if tables is not None else DT.load_or_build(core, prec=prec, Re=Re)
        self.conv = conv
        self.ssrc = ssrc_of(core)
        self._ct = {}

    def closure_dd(self, Om):
        import dd_tables as DT
        import gal_bc
        key = (float(Om[0]), float(Om[1]), gal_bc.get_dtn_anchor())   # anchor is part of the closure map
        if key not in self._ct and self.dtn == "exact":
            self._ct[key] = _exact_dd_tables(exact_closure_float(self.M, self.K, Om[0], self.core.basis.nodes[-1],
                                                                 self.Re))
        if key not in self._ct:
            CTa = DT.closure_tables_arb(self.M, self.K, Om[0], Om[1], self.core.basis.nodes[-1], self.Re, self.prec)
            CT = {}
            for k in CLOSURE:
                comps, rel, ab = DT.to_dd_table(CTa[k])
                CT[k] = {"c": comps, "rel": rel, "abs": ab}
            self._ct[key] = CT
        if gal_bc.k0_dtn_mode() == "arb" and "X0" not in self._ct[key]:      # v68 (317)
            X, Xr = k0arb_table(self.M, self.core.basis.nodes[-1], self.Re)
            z = np.zeros(X.shape)
            self._ct[key]["X0"] = {"c": (X.copy(), z, z.copy(), z.copy()), "rel": 0.0, "abs": float(np.max(Xr))}
        if self.ssrc_mode == "arb" and "ssrc" not in self._ct[key]:
            S = DT.ssrc_dd(self.M, self.core.basis.nodes[-1], self.Re, self.prec)
            self._ct[key]["ssrc"] = {"c": S["c"], "rel": S["rel"], "abs": S["abs"]}
        return self._ct[key]

    def residual(self, c, Om, ref=None, bc_rows=True, mchunk=None):
        B = DDB(self.conv, self.contract, self.oz, mchunk)
        T = backend_tables(B, self.D, CT=self.closure_dd(Om) if bc_rows else None)
        z = zone_of(self.core)
        assert_inactive_zero(c, z)
        R, ph = full_residual(B, T, c, B.dd(Om[0], Om[1]), self.K, self.M, self.core.basis.trace_idx,
                              self.ssrc, ref, bc_rows)
        return zone_mask_rows(R, z), ph

    def abs_residual(self, c, Om, ref=None, bc_rows=True, conv=None, eps=None, replace=None, mchunk=None):
        """|.|-evaluation (float, NOT yet inflated for float rounding); returns (T, T_ph, the ABS backend)."""
        B = ABS(conv or self.conv, eps, replace, mchunk)
        T = backend_tables(B, self.D, CT=self.closure_dd(Om) if bc_rows else None)
        cabs = np.abs(c.rh) + np.abs(c.rl) + np.abs(c.ih) + np.abs(c.il)
        R, ph = full_residual(B, T, cabs, B.dd(Om[0], Om[1]), self.K, self.M, self.core.basis.trace_idx,
                              self.ssrc, ref, bc_rows)
        return zone_mask_rows(R, zone_of(self.core)), ph, B

    def residual_vec(self, c, Om, ref=None):
        """gal_core.residual layout: [pack(R, -1), phase] as (hi, lo) float vectors (pack is a pure selection)."""
        R, ph = self.residual(c, Om, ref)
        z = zone_of(self.core)
        hi = zone_pack(R.rh + 1j * R.ih, z)
        lo = zone_pack(R.rl + 1j * R.il, z)
        p = (ph.rh, ph.rl) if ph is not None else (0.0, 0.0)
        return np.concatenate([hi, [float(p[0])]]), np.concatenate([lo, [float(p[1])]])


def arb_reference(core, ch, cl, Om, ref=None, rule="gauss", prec=200, Re=65.0, bc_rows=True, T=None, dtn=None,
                  ssrc="arb"):
    """R (object array of acb) and phase from EXACT arb tables (rule 'gauss' = the certified discrete problem;
    'float' = gal_core's float64 nodes/weights taken as exact, for the sync check).  c = ch + cl exactly."""
    import dd_tables as DT
    import flint
    B = ARB()
    T = T if T is not None else DT.arb_tables(core, rule, prec, Re)
    import gal_bc
    CTa = None
    if bc_rows and gal_bc.resolve_dtn(core.M, dtn) == "exact":
        CTa = _exact_arb_tables(exact_closure_float(core.M, core.K, Om[0], core.basis.nodes[-1], Re))
    elif bc_rows:
        CTa = DT.closure_tables_arb(core.M, core.K, Om[0], Om[1], core.basis.nodes[-1], Re, prec)
    if bc_rows and gal_bc.k0_dtn_mode() == "arb":                       # v68 (317): full arb balls of X0
        X, Xr = k0arb_table(core.M, core.basis.nodes[-1], Re)
        fb = np.vectorize(lambda m, r: flint.acb(flint.arb(float(m), float(r))), otypes=[object])
        CTa = dict(CTa)
        CTa["X0"] = fb(X, Xr)
    if bc_rows and ssrc == "arb":
        CTa = dict(CTa)
        CTa["ssrc"] = DT.ssrc_arb(core.M, core.basis.nodes[-1], Re, prec)
    Tb = backend_tables(B, T=T, CTa=CTa)
    flint.ctx.prec = prec
    c = B.add(B.ex(ch), B.ex(cl))
    R, ph = full_residual(B, Tb, c, B.dd(Om[0], Om[1]), core.K, core.M, core.basis.trace_idx, ssrc_of(core),
                          ref, bc_rows)
    return zone_mask_rows(R, zone_of(core)), ph


def compare(R_arb, R_dd=None, R_f=None, rows=None):
    """max |x - arb| over entries (arb upper, from the exact float parts), max arb radius, max |R|.
    rows: optional boolean mask (same shape) restricting the comparison."""
    import flint
    arb = flint.arb
    e_dd = e_f = rad = mx = 0.0
    E_dd = np.zeros(R_arb.shape)
    for idx, v in np.ndenumerate(R_arb):
        if rows is not None and not rows[idx]:
            continue
        v = flint.acb(v)
        rad = max(rad, float(v.real.rad()) + float(v.imag.rad()))
        mx = max(mx, float(abs(v).mid()))
        if R_dd is not None:
            re = arb(float(R_dd.rh[idx])) + arb(float(R_dd.rl[idx])) - v.real
            im = arb(float(R_dd.ih[idx])) + arb(float(R_dd.il[idx])) - v.imag
            E_dd[idx] = float(abs(flint.acb(re, im)).upper())     # v68: re*re of a 0-straddling ball -> nan
            e_dd = max(e_dd, E_dd[idx])
        if R_f is not None:
            z = R_f[idx]
            re = arb(float(z.real)) - v.real
            im = arb(float(z.imag)) - v.imag
            e_f = max(e_f, float(abs(flint.acb(re, im)).upper()))
    return e_dd, e_f, rad, mx, E_dd


# ------------------------------------------------------------------ selftest
def make_state(core, seed=1, lo_scale=2.0 ** -60):
    """Smooth-ish random Hermitian coefficients; hi in float64, lo ~ 2^-60 relative."""
    rng = np.random.default_rng(seed)
    K, M, n = core.K, core.M, core.n
    dec = np.exp(-0.7 * np.abs(gf.kvec(K)))[:, None, None] * np.exp(-0.5 * np.abs(gf.mvec(M)))[None, :, None] \
        * np.exp(-0.3 * np.arange(n))[None, None, :]
    c = (rng.standard_normal((2 * K + 1, 2 * M + 1, n)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, n))) * dec * 0.1
    c = gf.make_real(c)
    lo = gf.make_real((rng.standard_normal(c.shape) + 1j * rng.standard_normal(c.shape)) * np.abs(c) * lo_scale)
    return c, lo



# ================================================================== continuum residual norm ||F(x-bar)|| (v28, 167)
# F = Omega d_tau u + Z_tot z^ x U_tot + nu curl(Z_tot z^)   (gal_core velocity form, gradients dropped; P F is
# what the proof needs and ||P F|| <= ||F||), on the WHOLE core domain r in [1, R], ALL Fourier modes (|k| <= 2K,
# |m| <= 2M: nothing truncated).  Structure (167 §1): on each radial element, r^4 F_{k,m}(r) is a polynomial of
# degree d <= 2p_e + 1 (base flow f = r - 2 + 1/r included), so |F|^2 r = |P|^2 r^-7.  With the n-point Gauss rule
# (n >= 2d) and I_n the interpolant of r^-7 at its nodes:  Q_n(|P|^2 r^-7) = int |P|^2 I_n(r^-7)  EXACTLY, hence
#     | int_e |F|^2 r dr  -  Q_n(|F|^2 r) |  <=  eps_e * Q_n(|F|^2 r^8),   eps_e = dd_bounds.weight_interp_err.
# In (tau, theta) the product Z U is evaluated POINTWISE on an Nt x Nm grid with Nt > 4K, Nm > 4M (so the
# band-(2K, 2M) product is recovered exactly by the forward DFT).  Rounding: coefficient-space quantities carry
# elementwise mid-rad balls; grid quantities carry, per radial node, a bound on the torus-L2 error
# ||.||_T = (mean over grid |.|^2)^1/2 (= coefficient l2 by Parseval).  Everything is float64 (no dd needed:
# the certified ||F|| is ~1e-5.. and the rounding bound ~1e-12 relative) -- see 167 §2 for the error calculus.
_INF = 1.0 + 16 * U
_ETA = 2.0 ** -1000


def _mr_add(am, ar, bm, br):
    m = am + bm
    return m, (ar + br + 2 * U * np.abs(m)) * _INF + _ETA


def _mr_mul(am, ar, bm, br):
    """ball product (complex or real mids, nonneg radii)."""
    m = am * bm
    return m, ((np.abs(am) + ar) * br + ar * np.abs(bm) + 4 * U * np.abs(m)) * _INF + _ETA


def _arb_split(v):
    """arb/acb -> (float mid, rad upper) with |v - mid| <= rad."""
    from flint import acb as _acb
    if isinstance(v, _acb):
        mr, mi = float(v.real.mid()), float(v.imag.mid())
        d = abs(v - _acb(mr, mi))
        return complex(mr, mi), float(d.upper())
    m = float(v.mid())
    return m, float(abs(v - m).upper())


def contf_tables(basis, nmult=4, nadd=2, prec=200, elems=None, verbose=False):
    """arb tables at the EXACT Gauss nodes, n_e = nmult p_e + nadd per element (>= 2(2p_e + 1)):
    dict P (4, nq, n) mid, Prad, ri/ri2/ri3 (mid, rad), base (4, nq) complex coefficients at m = +1 (m = -1 is
    fixed by realness: see _contf_base) mid/rad, and per node Wr = W_i r_i, Wr8 = eps_e W_i r_i^8 (arb upper),
    Wlo = W_i (r_i - eps_e r_i^8) (arb lower), element id."""
    import flint
    import dd_tables as DT
    import dd_bounds as DB
    from flint import arb
    flint.ctx.prec = prec
    pieces = DT._vertex_pieces(basis)
    n = basis.n
    Es = range(len(basis.elems)) if elems is None else elems
    P, Pr, cols = [], [], {}
    ri = [[], [], []]
    base = []
    Wr, Wr8, Wlo, eid, rr = [], [], [], [], []
    eps_list = []
    for e in Es:
        a, b = basis.elems[e]
        pe = int(basis.deg if np.isscalar(basis.p) else basis.p[e]) if hasattr(basis, "p") else int(basis.deg)
        ne = nmult * pe + nadd
        assert ne >= 2 * (2 * pe + 1)
        xs, ws = DT.gauss_rule_arb(ne)
        vals = DT.basis_eval_arb(basis, pieces, e, xs, dmax=3)
        a_, b_ = arb(float(a)), arb(float(b))
        hh = (b_ - a_) / 2
        eps = DB.weight_interp_err(a, b, ne)
        eps_list.append(eps)
        for i, (x, w) in enumerate(zip(xs, ws)):
            r = a_ + hh * (x + 1)
            Wi = hh * w
            Pm = np.zeros((4, n)); Pd = np.zeros((4, n))
            for j, v in vals.items():
                for d in range(4):
                    Pm[d, j], Pd[d, j] = _arb_split(v[i][d])
            P.append(Pm); Pr.append(Pd)
            iv = 1 / r
            for t in range(3):
                ri[t].append(_arb_split(iv ** (t + 1)))
            f, f1 = r - 2 + iv, 1 - iv ** 2
            # m = +1 coefficients (sin th -> -i/2 at m=+1, cos th -> 1/2): u_r = f cos/r, u_th = -f' sin,
            # Z = -2 sin/r^2, Z' = 4 sin/r^3
            from flint import acb
            bm = [acb(f * iv / 2), acb(0, f1 / 2), acb(0, iv ** 2), acb(0, -2 * iv ** 3)]
            base.append([_arb_split(v) for v in bm])
            Wr.append(float((Wi * r).upper()))
            Wr8.append(float((arb(eps) * Wi * r ** 8).upper()))
            lo = Wi * r - arb(eps) * Wi * r ** 8
            Wlo.append(max(0.0, float(lo.lower())))
            eid.append(e); rr.append(float(r.mid()))
        if verbose:
            print(f"[contF tables] elem {e} [{a:.4g},{b:.4g}] p={pe} n_g={ne} eps={eps:.1e}", flush=True)
    T = dict(P=np.stack(P, 1), Prad=np.stack(Pr, 1), eid=np.array(eid), r=np.array(rr),
             Wr=np.array(Wr), Wr8=np.array(Wr8), Wlo=np.array(Wlo), eps=np.array(eps_list))
    for t in range(3):
        T[f"ri{t+1}"] = np.array([v[0] for v in ri[t]]), np.array([v[1] for v in ri[t]])
    T["base"] = (np.array([[v[0] for v in row] for row in base]).T, np.array([[v[1] for v in row] for row in base]).T)
    return T


def contf_tables_float(basis, r, w=None):
    """float stand-in tables at given float nodes (radii 0): ONLY for the gal_core sync test."""
    P = np.stack([basis.eval(r, d) for d in range(4)])
    ri = 1 / r
    f, f1 = r - 2 + ri, 1 - ri ** 2
    base = np.array([f * ri / 2, 1j * f1 / 2, 1j * ri ** 2, -2j * ri ** 3])
    z = np.zeros(len(r))
    w = np.zeros(len(r)) if w is None else w
    return dict(P=P, Prad=np.zeros_like(P), eid=np.zeros(len(r), int), r=r, Wr=w * r, Wr8=z, Wlo=w * r,
                ri1=(ri, z), ri2=(ri ** 2, z), ri3=(ri ** 3, z), base=(base, np.zeros(base.shape)), eps=np.zeros(1))


def _contf_base(Ku, M, nq, bm, br):
    """base-flow coefficient arrays (4 fields) at k = 0, m = +-1 (m = -1 = conj of m = +1: real fields)."""
    out = []
    for f in range(4):
        am = np.zeros((2 * Ku + 1, 2 * M + 1, nq), complex); ar = np.zeros(am.shape)
        am[Ku, M + 1], ar[Ku, M + 1] = bm[f], br[f]
        am[Ku, M - 1], ar[Ku, M - 1] = np.conj(bm[f]), br[f]
        out.append((am, ar))
    return out


def _to_grid_T(cm, cr, Nt, Nm, E2):
    """coeff (2K+1, 2M+1, nq) mid/elementwise rad -> grid (nq, Nt, Nm) mid, per-node torus-L2 error, per-node
    sup bound of the TRUE field (sum of |coefficients| + rad)."""
    K, M = (cm.shape[0] - 1) // 2, (cm.shape[1] - 1) // 2
    nq = cm.shape[2]
    g = np.zeros((nq, Nt, Nm), complex)
    kk = np.arange(-K, K + 1) % Nt
    mm = np.arange(-M, M + 1) % Nm
    g[:, kk[:, None], mm[None, :]] = np.moveaxis(cm, 2, 0)
    G = fft_f64(fft_f64(g, True).swapaxes(1, 2), True).swapaxes(1, 2)       # (nq, Nt, Nm)
    n2 = np.sqrt((np.abs(cm) ** 2).sum(axis=(0, 1))) * (1 + 1e-9)
    e = (np.sqrt((cr ** 2).sum(axis=(0, 1))) * (1 + 1e-9) + E2 * n2) * _INF
    S = (np.abs(cm).sum(axis=(0, 1)) + cr.sum(axis=(0, 1))) * (1 + 1e-9)
    return G, e, S


def _tnorm(G):
    return np.sqrt((np.abs(G) ** 2).mean(axis=(1, 2))) * (1 + 1e-9)


def contf_chunk(c, Om, nu_mr, T, sl, K, M, Nt, Nm, E2, want_coeffs=False):
    """F at the nodes T[...][sl]: returns dict with per-node (weighted / unweighted) ||F^||_T and error bounds,
    per-node band splits, and optionally the full-band coefficients (4K+1, 4M+1, nq) of F_r, F_th."""
    n = c.shape[2]
    Pm, Pr = T["P"][:, sl], T["Prad"][:, sl]
    nq = Pm.shape[1]
    Mb = max(M, 1)
    if Mb > M:
        c = gf.resize(c, K, Mb)
    C = c.reshape(-1, n)
    Cabs = np.abs(C.real) + np.abs(C.imag)
    gn = n * U / (1 - n * U)
    ps = []
    for d in range(4):
        pm = (C @ Pm[d].T).reshape(2 * K + 1, 2 * Mb + 1, nq)
        pr = ((gn * (Cabs @ np.abs(Pm[d]).T) + Cabs @ Pr[d].T) * _INF + _ETA).reshape(pm.shape)
        ps.append((pm, pr))
    m = gf.mvec(Mb)[None, :, None].astype(float)
    m2 = m * m
    ri = [(T[f"ri{t}"][0][sl][None, None, :], T[f"ri{t}"][1][sl][None, None, :]) for t in (1, 2, 3)]
    (p0, r0), (p1, r1), (p2, r2), (p3, r3) = ps
    z0 = np.zeros(1)
    # u_r = i m p0 ri ; u_th = -p1
    a = _mr_mul(p0, r0, m, z0)
    ur = _mr_mul(1j * a[0], a[1], *ri[0])
    ut = (-p1, r1)
    # Z = -p2 - p1 ri + m^2 p0 ri^2
    t1 = _mr_mul(p1, r1, *ri[0])
    t2 = _mr_mul(*_mr_mul(p0, r0, m2, z0), *ri[1])
    Z = _mr_add(*_mr_add(-p2, r2, -t1[0], t1[1]), *t2)
    # Z' = -p3 - p2 ri + p1 ri^2 + m^2 p1 ri^2 - 2 m^2 p0 ri^3
    s1 = _mr_mul(p2, r2, *ri[0])
    s2 = _mr_mul(*_mr_add(p1, r1, *_mr_mul(p1, r1, m2, z0)), *ri[1])
    s3 = _mr_mul(*_mr_mul(p0, r0, 2 * m2, z0), *ri[2])
    Z1 = _mr_add(*_mr_add(*_mr_add(-p3, r3, -s1[0], s1[1]), *s2), -s3[0], s3[1])
    bm, br = T["base"][0][:, sl], T["base"][1][:, sl]
    B = _contf_base(K, Mb, nq, bm, br)
    ur, ut, Z, Z1 = (_mr_add(*f, *b) for f, b in zip((ur, ut, Z, Z1), B))
    # linear parts (band K, Mb): Lr = i k Om u_r + nu i m Z ri ; Lt = i k Om u_th - nu Z'
    kO = _mr_mul(gf.kvec(K)[:, None, None].astype(float), z0, np.array(Om), z0)
    Lr = _mr_add(*_mr_mul(1j * ur[0], ur[1], *kO),
                 *_mr_mul(*_mr_mul(1j * Z[0], Z[1], m, z0), *_mr_mul(nu_mr[0], nu_mr[1], *ri[0])))
    Lt = _mr_add(*_mr_mul(1j * ut[0], ut[1], *kO), *_mr_mul(-Z1[0], Z1[1], nu_mr[0], nu_mr[1]))
    # nonlinear: N_r = -Z U_th, N_th = Z U_r (pointwise on the grid)
    Zg, eZ, SZ = _to_grid_T(*Z, Nt, Nm, E2)
    out = {}
    Nb = []
    for sign, U_ in ((-1.0, ut), (1.0, ur)):
        Ug, eU, SU = _to_grid_T(*U_, Nt, Nm, E2)
        Pg = sign * Zg * Ug
        eP = (eZ * SU + np.abs(Zg).max(axis=(1, 2)) * eU + 4 * U * _tnorm(Pg)) * _INF
        del Ug
        Fc = fft_f64(fft_f64(Pg).swapaxes(1, 2)).swapaxes(1, 2) / (Nt * Nm)     # (nq, Nt, Nm)
        eN = (eP + E2 * _tnorm(Pg)) * _INF
        del Pg
        kk = np.arange(-2 * K, 2 * K + 1) % Nt
        mm = np.arange(-2 * Mb, 2 * Mb + 1) % Nm
        Nc = np.moveaxis(Fc[:, kk[:, None], mm[None, :]], 0, 2)                 # (4K+1, 4Mb+1, nq)
        Nb.append((Nc, eN))
    res = []
    wk = (1.0 + np.abs(np.arange(-2 * K, 2 * K + 1)))[:, None, None]
    for (Nc, eN), (Lm, Lrad) in zip(Nb, (Lr, Lt)):
        Fm = Nc.copy()
        Fm[K:3 * K + 1, Mb:3 * Mb + 1] += Lm
        radL = np.zeros(Fm.shape)
        radL[K:3 * K + 1, Mb:3 * Mb + 1] = Lrad + 2 * U * np.abs(Fm[K:3 * K + 1, Mb:3 * Mb + 1])
        res.append((Fm, eN, radL))
    wmax = 1.0 + 2 * K
    # per node: ||F^||, error bound (unweighted, k-weighted), band split
    n_u = np.sqrt(sum((np.abs(Fm) ** 2).sum(axis=(0, 1)) for Fm, _, _ in res)) * (1 + 1e-9)
    n_w = np.sqrt(sum(((wk * np.abs(Fm)) ** 2).sum(axis=(0, 1)) for Fm, _, _ in res)) * (1 + 1e-9)
    e_u = sum(eN + np.sqrt((rl ** 2).sum(axis=(0, 1))) for _, eN, rl in res) * _INF * (1 + 1e-9)
    e_w = sum(wmax * eN + np.sqrt(((wk * rl) ** 2).sum(axis=(0, 1))) for _, eN, rl in res) * _INF * (1 + 1e-9)
    inb = np.zeros(res[0][0].shape, bool)
    inb[K:3 * K + 1, Mb:3 * Mb + 1] = True
    kin = np.zeros(inb.shape, bool); kin[K:3 * K + 1] = True
    band = {"in(K,M)": inb, "|k|<=K,|m|>M": kin & ~inb, "|k|>K": ~kin}
    split = {nm: np.sqrt(sum((np.abs(Fm[msk]) ** 2).sum(axis=0) for Fm, _, _ in res)) for nm, msk in band.items()}
    kspec = sum((np.abs(Fm) ** 2).sum(axis=1) for Fm, _, _ in res)            # (4K+1, nq)
    mspec = sum((np.abs(Fm) ** 2).sum(axis=0) for Fm, _, _ in res)            # (4Mb+1, nq)
    out = dict(n_u=n_u, n_w=n_w, e_u=e_u, e_w=e_w, split=split, kspec=kspec, mspec=mspec)
    if want_coeffs:
        out["Fr"], out["Ft"] = res[0][0], res[1][0]
    return out


def contf_norm(c, Om, basis, K, M, nu=None, T=None, node_chunk=None, verbose=True, Re=65.0, **tk):
    """certified continuum ||F(x-bar)|| on [1, R] (all modes).  Returns dict with upper/lower bounds of
    ||F|| (unweighted: (2pi sum_km int |F_km|^2 r dr)^1/2 over both components) and of the l2((1+|k|)) norm,
    the float estimate, error budgets, and spectra."""
    import flint
    from flint import arb
    import dd_bounds as DB
    t0 = time.time()
    if T is None:
        T = contf_tables(basis, verbose=verbose, **tk)
    if verbose:
        print(f"[contF] tables: nq={len(T['r'])} ({time.time()-t0:.1f}s)", flush=True)
    if nu is None:
        flint.ctx.prec = 200
        nv = arb(2) / arb(Re)
        nu_mr = _arb_split(nv)
    else:
        nu_mr = (float(nu), 0.0)
    nu_mr = (np.array(nu_mr[0]), np.array(nu_mr[1]))
    Mb = max(M, 1)
    Nt = 1 << int(np.ceil(np.log2(4 * K + 1)))
    Nm = 1 << int(np.ceil(np.log2(4 * Mb + 1)))
    Nt = max(Nt, 2)
    E2 = DB.fft2_E_f64(Nt * Nm)
    nq = len(T["r"])
    qc = node_chunk or max(1, int(os.environ.get("CONTF_CELLS", str(1 << 21))) // (Nt * Nm))
    acc = {k: np.zeros(nq) for k in ("n_u", "n_w", "e_u", "e_w")}
    split = {}
    kspec = np.zeros((4 * K + 1, nq)); mspec = np.zeros((4 * Mb + 1, nq))
    for q0 in range(0, nq, qc):
        sl = slice(q0, min(nq, q0 + qc))
        o = contf_chunk(c, Om, nu_mr, T, sl, K, M, Nt, Nm, E2)
        for k in acc:
            acc[k][sl] = o[k]
        for k, v in o["split"].items():
            split.setdefault(k, np.zeros(nq))[sl] = v
        kspec[:, sl] = o["kspec"]; mspec[:, sl] = o["mspec"]
        if verbose and (q0 // qc) % 10 == 0:
            print(f"[contF] nodes {sl.stop}/{nq}  ({time.time()-t0:.1f}s)", flush=True)
    flint.ctx.prec = 200
    TWO_PI_A = 2 * arb.pi()

    def tot(vals, wts):
        s = arb(0)
        for v, w in zip(vals, wts):
            s += arb(float(v)) ** 2 * arb(float(w))
        return s

    out = {"grid": [Nt, Nm], "E2": E2, "nq": nq, "eps_max": float(T["eps"].max())}
    for tag, nm, er in (("unweighted", "n_u", "e_u"), ("weighted(1+|k|)", "n_w", "e_w")):
        hi = acc[nm] + acc[er]
        lo = np.maximum(acc[nm] - acc[er], 0.0)
        up2 = TWO_PI_A * (tot(hi, T["Wr"]) + tot(hi, T["Wr8"]))
        lo2 = TWO_PI_A * tot(lo, T["Wlo"])
        est2 = TWO_PI_A * tot(acc[nm], T["Wr"])
        err2 = TWO_PI_A * tot(acc[er], T["Wr"])
        quad2 = TWO_PI_A * tot(hi, T["Wr8"])
        out[tag] = dict(upper=float(up2.sqrt().upper()), lower=float(lo2.sqrt().lower()) if lo2 > 0 else 0.0,
                        float_estimate=float(est2.sqrt().mid()), rounding_l2=float(err2.sqrt().upper()),
                        quad_interp_l2=float(quad2.sqrt().upper()), max_node_rel_err=float(np.max(acc[er] / np.maximum(acc[nm], 1e-300))))
    out["band_split"] = {k: float((TWO_PI_A * tot(v, T["Wr"])).sqrt().mid()) for k, v in split.items()}
    Wr = T["Wr"]
    out["k_spectrum"] = {int(k): float(np.sqrt(2 * np.pi * (kspec[k + 2 * K] * Wr).sum())) for k in range(-2 * K, 2 * K + 1)}
    out["m_spectrum"] = {int(m): float(np.sqrt(2 * np.pi * (mspec[m + 2 * Mb] * Wr).sum())) for m in range(-2 * Mb, 2 * Mb + 1)}
    el = {}
    for e in np.unique(T["eid"]):
        s = T["eid"] == e
        el[int(e)] = float(np.sqrt(2 * np.pi * (acc["n_u"][s] ** 2 * Wr[s]).sum()))
    out["elem_split"] = el
    out["time_s"] = time.time() - t0
    return out


def contf_main(argv):
    """python3 defect_dd.py --contF X.npz [--size E,p,M,K] [--out J.json]"""
    import json
    import argparse
    import gal_core
    ap = argparse.ArgumentParser()
    ap.add_argument("--contF", required=True)
    ap.add_argument("--size", default=None)
    ap.add_argument("--out", default=None)
    ap.add_argument("--Re", type=float, default=65.0)
    ap.add_argument("--galerkin", action="store_true", help="also report the float gal_core row residual")
    a = ap.parse_args(argv)
    c, Om, meta = load_xbar(a.contF, a.size or meta_size(a.contF))
    size = a.size or meta_size(a.contF)
    basis = gal_core.make_basis(size)
    sz = gal_core.parse_size(size)
    K, M = sz["K"], sz["M"]
    print(f"[contF] {a.contF}: size {size} n={basis.n} K={K} M={M} Om={Om!r}", flush=True)
    o = contf_norm(c, Om, basis, K, M, Re=a.Re)
    if a.galerkin:
        x = np.load(a.contF)["x"]
        R = gal_core.residual(x, size)
        o["galerkin_float"] = {"max": float(np.max(np.abs(R))), "l2": float(np.linalg.norm(R))}
    o.update(src=a.contF, size=size, Omega=Om, K=K, M=M)
    for t in ("unweighted", "weighted(1+|k|)"):
        v = o[t]
        print(f"[contF] ||F|| {t}: CERTIFIED in [{v['lower']:.6e}, {v['upper']:.6e}]  float {v['float_estimate']:.6e}  "
              f"rounding {v['rounding_l2']:.1e}  quad-interp {v['quad_interp_l2']:.1e}")
    print("[contF] band split: " + ", ".join(f"{k} {v:.3e}" for k, v in o["band_split"].items()))
    if "galerkin_float" in o:
        print(f"[contF] float Galerkin rows: max {o['galerkin_float']['max']:.3e}, l2 {o['galerkin_float']['l2']:.3e}")
    print(f"[contF] time {o['time_s']:.1f}s", flush=True)
    if a.out:
        with open(a.out, "w") as f:
            json.dump(o, f, indent=1)
    return o


def meta_size(path):
    import json
    import gal_core
    with np.load(path, allow_pickle=False) as z:
        meta = json.loads(str(z["meta"]))
    s = meta.get("size_spec") or meta.get("size")
    return gal_core.size_str(s)


def selftest(timing=False):
    import dd_bounds as DB
    t0 = time.time()
    K, M, E, p = 2, 4, 2, 6
    core = Core(RadialBasis(uniform_geometric(E, R=100.0), p), K, M)
    Om = (0.42, 0.42 * 2.0 ** -55)
    ch, cl = make_state(core)
    ref = 1j * gf.d_tau(ch) / np.vdot(gf.d_tau(ch), gf.d_tau(ch)).real
    print(f"[setup] K={K} M={M} elems={E} p={p} n={core.n} nq={len(core.rq)}")
    D = DDDefect(core, conv="fft")
    c_dd = CD(ch.real, cl.real, ch.imag, cl.imag)
    t = time.time()
    R_dd, ph_dd = D.residual(c_dd, Om, ref)
    print(f"[dd] residual {time.time()-t:.2f}s")
    R_arb, ph_arb = arb_reference(core, ch, cl, Om, ref)
    e_dd, _, rad, mx, _ = compare(R_arb, R_dd)
    print(f"[cmp] max|R_dd - arb| = {e_dd:.2e} (rel {e_dd/mx:.1e}); max|R| {mx:.2e}; arb radius {rad:.1e}")
    bnd = DB.runtime_bound(D, c_dd, Om, ref)
    print(f"[bound] max a-priori {bnd['R'].max():.2e}; worst measured/bound {np.max(compare(R_arb, R_dd)[4]/bnd['R']):.2e}")
    assert e_dd / mx < 1e-28 and np.all(compare(R_arb, R_dd)[4] <= bnd["R"])
    print(f"PASS ({time.time()-t0:.1f}s)")


# ------------------------------------------------------------------ v90 enrichment (ENRICH_SPEC §3 P10)
# W_{k,e,n}(r) = exp(i kappa_k (r - a_e)) B_n(xi(r)).  dd evaluation of the complex exponential:
#   exp(i kappa t) = exp(-Im(kappa) t) (cos(Re(kappa) t) + i sin(Re(kappa) t)),  t = r - a in dd.
# Range reduction with 3-part constants (pi/2, ln 2) from mpmath; Taylor kernels in dd.
_PIO2 = None
_LN2 = None


def _consts():
    global _PIO2, _LN2
    if _PIO2 is None:
        import mpmath as mp
        mp.mp.prec = 300
        def three(x):
            a = float(x); b = float(x - a); c = float(x - a - b)
            return a, b, c
        _PIO2 = three(mp.pi / 2); _LN2 = three(mp.log(2))
    return _PIO2, _LN2


def _dd_mul_f(xh, xl, f):
    return dd_mul(xh, xl, f, np.zeros_like(xh))


def _dd_reduce(xh, xl, C):
    """x - n*C (C 3-part, n integer), dd result and n."""
    n = np.rint((xh + xl) / C[0])
    rh, rl = xh, xl
    for c in C:                       # n*c exact as TwoProd, |n| < 2^26 asserted
        p, e = two_prod(n, np.full_like(xh, c))
        rh, rl = dd_add(rh, rl, -p, -e)
    return rh, rl, n


def dd_sincos(xh, xl):
    """sin, cos of dd x (|x| < 2^26), dd outputs (rel ~1e-31 in the reduced range)."""
    xh = np.asarray(xh, float); xl = np.asarray(xl, float)
    assert np.all(np.abs(xh) < 2.0 ** 26)
    P2, _ = _consts()
    yh, yl, n = _dd_reduce(xh, xl, P2)
    zh, zl = dd_mul(yh, yl, yh, yl)                         # y^2
    # sin y = y sum (-1)^j y^{2j}/(2j+1)!, cos y = sum (-1)^j y^{2j}/(2j)!   |y| <= pi/4: 14 terms -> < 1e-33
    from math import factorial
    import mpmath as mp
    sh = np.zeros_like(yh); sl = np.zeros_like(yh); ch = np.zeros_like(yh); cl = np.zeros_like(yh)
    for j in range(14, -1, -1):
        cs = dd_const(mp.mpf((-1) ** j) / factorial(2 * j + 1)); cc = dd_const(mp.mpf((-1) ** j) / factorial(2 * j))
        sh, sl = dd_mul(sh, sl, zh, zl); sh, sl = dd_add(sh, sl, np.full_like(yh, cs[0]), np.full_like(yh, cs[1]))
        ch, cl = dd_mul(ch, cl, zh, zl); ch, cl = dd_add(ch, cl, np.full_like(yh, cc[0]), np.full_like(yh, cc[1]))
    sh, sl = dd_mul(sh, sl, yh, yl)
    q = np.mod(n, 4).astype(int)
    S = [(sh, sl), (ch, cl), (-sh, -sl), (-ch, -cl)]
    Cc = [(ch, cl), (-sh, -sl), (-ch, -cl), (sh, sl)]
    s_h = np.choose(q, [s[0] for s in S]); s_l = np.choose(q, [s[1] for s in S])
    c_h = np.choose(q, [s[0] for s in Cc]); c_l = np.choose(q, [s[1] for s in Cc])
    return (s_h, s_l), (c_h, c_l)


def dd_exp(xh, xl):
    """exp of dd x, |x| <= 700."""
    xh = np.asarray(xh, float); xl = np.asarray(xl, float)
    assert np.all(np.abs(xh) <= 700)
    _, L2 = _consts()
    yh, yl, n = _dd_reduce(xh, xl, L2)
    yh, yl = yh / 256.0, yl / 256.0                           # |y| <= 0.35/256, exact scaling
    from math import factorial
    import mpmath as mp
    eh = np.zeros_like(yh); el = np.zeros_like(yh)
    for j in range(12, -1, -1):                               # 13 terms: (1.4e-3)^13/13! << 1e-33
        c = dd_const(mp.mpf(1) / factorial(j))
        eh, el = dd_mul(eh, el, yh, yl); eh, el = dd_add(eh, el, np.full_like(yh, c[0]), np.full_like(yh, c[1]))
    for _ in range(8):
        eh, el = dd_mul(eh, el, eh, el)
    return np.ldexp(eh, n.astype(int)), np.ldexp(el, n.astype(int))


def dd_cexp_ikt(kappa, th, tl=None):
    """exp(i kappa t) as CD, kappa complex float64 (exact input), t = th + tl dd (real)."""
    th = np.asarray(th, float); tl = np.zeros_like(th) if tl is None else np.asarray(tl, float)
    kr, ki = float(np.real(kappa)), float(np.imag(kappa))
    ph = dd_mul(th, tl, np.full_like(th, kr), np.zeros_like(th))
    (sh, sl), (ch, cl) = dd_sincos(*ph)
    if ki != 0.0:
        gh, gl = dd_mul(th, tl, np.full_like(th, -ki), np.zeros_like(th))
        eh, el = dd_exp(gh, gl)
        ch, cl = dd_mul(ch, cl, eh, el); sh, sl = dd_mul(sh, sl, eh, el)
    return CD(ch, cl, sh, sl)


def dd_enrich_W(r, a, b, n, kappa, d=0, r0=None):
    """d-th r-derivative of W = exp(i kappa (r-r0)) L(xi), dd (CD).  L = bubble n (int / ('B', n)) or a v91 Hermite
    piece ('H', xi-coeffs); r0 default a (v90 per-element phase), v91 global anchor r0 = r_e.  L^{(j)}(xi) from the
    float tables (declared table input, booked by dd_tables) -- the dd part is the exponential and the Leibniz sum."""
    from math import comb
    from gal_basis import _bubble
    from numpy.polynomial import polynomial as NP
    r = np.atleast_1d(np.asarray(r, float))
    r0 = a if r0 is None else r0
    th, tl = two_sum(r, np.full_like(r, -r0))                # t = r - r0 exactly as dd
    E = dd_cexp_ikt(kappa, th, tl)
    xi = (2 * r - a - b) / (b - a)
    if isinstance(n, (int, np.integer)) or n[0] == 'B':
        nb = int(n if isinstance(n, (int, np.integer)) else n[1])
        L = lambda j: _bubble(nb, xi, j)
    else:
        cf = n[1]                                             # 'H' / 'R': Hermite piece
        L = lambda j: NP.polyval(xi, NP.polyder(cf, j) if j else cf)
    ramp = not isinstance(n, (int, np.integer)) and n[0] == 'R'
    if ramp:                                                  # v91 ramp: G = g - T2_ri[g] (T2 float coefficients)
        from math import factorial
        ri = float(n[2])
        Gi = dd_cexp_ikt(kappa, *two_sum(np.full_like(r, ri), np.full_like(r, -r0)))
        t = r - ri
    ik = 1j * complex(kappa)
    acc = CD(*(np.zeros_like(r) for _ in range(4)))
    for k in range(d + 1):
        fac = comb(d, k) * (2.0 / (b - a)) ** (d - k)
        v = L(d - k) * fac
        f = CD(np.real(v), np.zeros_like(r), np.imag(v), np.zeros_like(r))
        z = ik ** k
        Gk = CD(np.full_like(r, z.real), np.zeros_like(r), np.full_like(r, z.imag), np.zeros_like(r)) * E
        if ramp and k <= 2:
            tp = sum(ik ** s_ * t ** (s_ - k) / factorial(s_ - k) for s_ in range(k, 3)) * np.ones_like(r)
            Gk = Gk - CD(np.real(tp), np.zeros_like(r), np.imag(tp), np.zeros_like(r)) * Gi
        acc = acc + f * Gk
    return acc


def enrich_qerr(basis, e):
    """rigorous quadrature remainder for enriched element e: P2's gal_oscquad.qerr_bound (ENRICH_SPEC §3), from the
    basis' own rule record (basis.qrec, v91) -- built on demand -- never from the module-global last-built record."""
    try:
        import gal_oscquad as oq
    except ImportError:
        raise RuntimeError("gal_oscquad (P2) not available: enrichment quadrature remainder has no certified bound")
    rec = getattr(basis, "qrec", None)
    if rec is None or e not in rec:
        if hasattr(basis, "quad"):
            basis.quad()
            rec = getattr(basis, "qrec", {})
        if rec is None or e not in rec:          # bare layout object: build the rule for this element directly
            a, b = basis.elems[e]
            kmax = max(abs(complex(v)) for v in basis.enrich[1].values())
            oq.nodes(("qerr", id(basis), e), a, b, basis.p[e], kmax)
            rec = {e: oq._REC[("qerr", id(basis), e)]}
    n, D, w = rec[e]
    return float(oq.qerr_bound(n=n, D=D, w=w))



if __name__ == "__main__":
    if "--contF" in sys.argv:
        contf_main(sys.argv[1:])
        sys.exit(0)
    selftest("--time" in sys.argv)
