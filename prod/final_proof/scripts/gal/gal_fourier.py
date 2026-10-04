"""gal_fourier.py -- Fourier (tau, theta) layer of the Galerkin solver.

Convention (shared contract):
    psi(tau, theta, r) = sum_{k=-K..K} sum_{m=-M..M} c[k+K, m+M, ...] e^{ik tau} e^{im theta}
Arrays are shaped (2K+1, 2M+1, *rest); `rest` is any trailing radial dimension
(radial coefficients j or radial quadrature points).  Real fields satisfy
c[-k,-m] = conj(c[k,m]).

Symmetry S (26_FIXS.md sec.1): (S f)(tau, theta) = s * f(tau + pi, -theta), with
parity s = -1 for psi, omega (odd under y -> -y) and s = +1 for even quantities
(e.g. d_theta psi).  On coefficients:  (S c)[k, m] = s (-1)^k c[k, -m].
Products: S_{s1} f * S_{s2} g = S_{s1 s2}(f g).
"""
import numpy as np
import os
import scipy.fft as sfft

WORKERS = -1  # all cores for scipy.fft


# ---------------------------------------------------------------- basics
def dims(c):
    """(K, M) from an array of shape (2K+1, 2M+1, ...)."""
    return (c.shape[0] - 1) // 2, (c.shape[1] - 1) // 2


def kvec(K):
    return np.arange(-K, K + 1)


def mvec(M):
    return np.arange(-M, M + 1)


def _bc(v, axis, ndim):
    sh = [1] * ndim
    sh[axis] = -1
    return v.reshape(sh)


def d_tau(c, Omega=1.0):
    """Coefficients of Omega * d/dtau (multiplier i k Omega)."""
    K, _ = dims(c)
    return c * _bc(1j * Omega * kvec(K), 0, c.ndim)


def d_theta(c):
    """Coefficients of d/dtheta (multiplier i m)."""
    _, M = dims(c)
    return c * _bc(1j * mvec(M), 1, c.ndim)


def resize(c, K2, M2):
    """Zero-pad or truncate to (2K2+1, 2M2+1, ...)."""
    K, M = dims(c)
    out = np.zeros((2 * K2 + 1, 2 * M2 + 1) + c.shape[2:], dtype=c.dtype)
    kk, mm = min(K, K2), min(M, M2)
    out[K2 - kk:K2 + kk + 1, M2 - mm:M2 + mm + 1] = c[K - kk:K + kk + 1, M - mm:M + mm + 1]
    return out


def realness_defect(c):
    """max |c[-k,-m] - conj c[k,m]|."""
    return np.max(np.abs(c[::-1, ::-1] - np.conj(c))) if c.size else 0.0


def make_real(c):
    """Hermitian projection (c + conj(c[-k,-m]))/2."""
    return 0.5 * (c + np.conj(c[::-1, ::-1]))


# ---------------------------------------------------------------- grids
def good_size(n):
    return sfft.next_fast_len(int(n))


def dealias_sizes(K1, M1, K2, M2, Kout, Mout):
    """Grid sizes making the product of bands (K1,M1)x(K2,M2), truncated to
    (Kout,Mout), exact: N >= K1 + K2 + Kout + 1 (3/2-rule when all equal)."""
    nt = max(K1 + K2 + Kout + 1, 2 * max(K1, K2, Kout) + 1)
    nth = max(M1 + M2 + Mout + 1, 2 * max(M1, M2, Mout) + 1)
    return good_size(nt), good_size(nth)


def to_grid(c, Nt=None, Nth=None, real=True):
    """Physical values on the uniform grid tau_a = 2 pi a/Nt, theta_b = 2 pi b/Nth.
    Returns shape (Nt, Nth, *rest).  real=True assumes Hermitian c and returns
    a real array (via irfft); real=False returns the complex field.
    Requires Nt >= 2K+1, Nth >= 2M+1 (pass larger sizes for padding)."""
    K, M = dims(c)
    Nt = 2 * K + 1 if Nt is None else Nt
    Nth = 2 * M + 1 if Nth is None else Nth
    assert Nt >= 2 * K + 1 and Nth >= 2 * M + 1, "grid too coarse"
    rest = c.shape[2:]
    sc = Nt * Nth
    ki = np.arange(-K, K + 1) % Nt
    if real:
        X = np.zeros((Nt, Nth // 2 + 1) + rest, dtype=complex)
        X[ki, :M + 1] = c[:, M:] * sc
        return sfft.irfftn(X, s=(Nt, Nth), axes=(0, 1), workers=WORKERS)
    X = np.zeros((Nt, Nth) + rest, dtype=complex)
    mi = np.arange(-M, M + 1) % Nth
    X[np.ix_(ki, mi)] = c * sc
    return sfft.ifftn(X, axes=(0, 1), workers=WORKERS)


def from_grid(f, K, M):
    """Coefficients c[k,m] (|k|<=K, |m|<=M) of the trigonometric interpolant of
    grid values f (shape (Nt, Nth, *rest)); exact if f is band-limited within
    the grid's resolved band.  Real f -> Hermitian c."""
    Nt, Nth = f.shape[:2]
    assert Nt >= 2 * K + 1 and Nth >= 2 * M + 1
    sc = 1.0 / (Nt * Nth)
    ki = np.arange(-K, K + 1) % Nt
    if np.isrealobj(f):
        X = sfft.rfftn(f, axes=(0, 1), workers=WORKERS)
        pos = X[ki, :M + 1] * sc                          # m >= 0
        out = np.empty((2 * K + 1, 2 * M + 1) + f.shape[2:], dtype=complex)
        out[:, M:] = pos
        out[:, :M] = np.conj(pos[::-1, M:0:-1])           # c[k,-m] = conj c[-k,m]
        return out
    X = sfft.fftn(f, axes=(0, 1), workers=WORKERS)
    mi = np.arange(-M, M + 1) % Nth
    return X[np.ix_(ki, mi)] * sc


# ---------------------------------------------------------------- products
def product(a, b, Kout=None, Mout=None, real=True, chunk=None):
    """Exact (alias-free) coefficients of the pointwise product a*b in (tau,theta),
    truncated to |k|<=Kout, |m|<=Mout (default: band of a).  Trailing dims of a
    and b must agree (pointwise in r).  real=True requires Hermitian inputs
    (uses real FFTs, ~2x faster, half memory).  chunk = number of trailing
    (flattened) columns processed per FFT batch, to bound memory."""
    K1, M1 = dims(a)
    K2, M2 = dims(b)
    Kout = K1 if Kout is None else Kout
    Mout = M1 if Mout is None else Mout
    assert a.shape[2:] == b.shape[2:]
    Nt, Nth = dealias_sizes(K1, M1, K2, M2, Kout, Mout)
    rest = a.shape[2:]
    R = int(np.prod(rest)) if rest else 1
    A = a.reshape(a.shape[:2] + (R,))
    B = b.reshape(b.shape[:2] + (R,))
    out = np.empty((2 * Kout + 1, 2 * Mout + 1, R), dtype=complex)
    ch = R if chunk is None else max(1, int(chunk))
    for s in range(0, R, ch):
        e = min(R, s + ch)
        fa = to_grid(A[..., s:e], Nt, Nth, real)
        fb = to_grid(B[..., s:e], Nt, Nth, real)
        fa *= fb
        del fb
        out[..., s:e] = from_grid(fa, Kout, Mout)
    return out.reshape((2 * Kout + 1, 2 * Mout + 1) + rest)


def product_sum(terms, Kout, Mout, real=True):
    """v119: sum_i s_i * product(a_i, b_i) with ONE grid pass: each distinct input array is transformed once,
    products are summed on the grid, one inverse transform.  terms = [(s, a, b), ...], all inputs the same band.
    Equal to the sum of separate product() calls up to rounding."""
    K1, M1 = dims(terms[0][1])
    Nt, Nth = dealias_sizes(K1, M1, K1, M1, Kout, Mout)
    G = {}; lo = real and os.environ.get('JV_F32') == '1'   # v120: optional single-precision transforms (early Newton steps)
    def g(x):
        if id(x) not in G:
            if lo:
                K, M = dims(x); rest = x.shape[2:]; X = np.zeros((Nt, Nth // 2 + 1) + rest, np.complex64)
                X[np.arange(-K, K + 1) % Nt, :M + 1] = x[:, M:] * (Nt * Nth)
                G[id(x)] = sfft.irfftn(X, s=(Nt, Nth), axes=(0, 1), workers=WORKERS)
            else:
                G[id(x)] = to_grid(x, Nt, Nth, real)
        return G[id(x)]
    acc = None
    for s_, a, b in terms:
        t = g(a) * g(b)
        if s_ != 1: t *= s_
        acc = t if acc is None else acc.__iadd__(t)
    G.clear()
    return from_grid(acc, Kout, Mout).astype(complex, copy=False)


def product_direct(a, b, Kout=None, Mout=None):
    """Reference O(N^2) convolution (tests only, small sizes)."""
    K1, M1 = dims(a)
    K2, M2 = dims(b)
    Kout = K1 if Kout is None else Kout
    Mout = M1 if Mout is None else Mout
    out = np.zeros((2 * Kout + 1, 2 * Mout + 1) + a.shape[2:], dtype=complex)
    for k1 in range(-K1, K1 + 1):
        for m1 in range(-M1, M1 + 1):
            av = a[k1 + K1, m1 + M1]
            for k2 in range(-K2, K2 + 1):
                k = k1 + k2
                if abs(k) > Kout:
                    continue
                for m2 in range(-M2, M2 + 1):
                    m = m1 + m2
                    if abs(m) <= Mout:
                        out[k + Kout, m + Mout] += av * b[k2 + K2, m2 + M2]
    return out


# ---------------------------------------------------------------- symmetry S
def S_apply(c, parity=-1):
    """(S c)[k,m] = parity * (-1)^k * c[k,-m]; i.e. S f = parity * f(tau+pi, -theta).
    parity=-1 for psi/omega (default)."""
    K, _ = dims(c)
    sgn = parity * (-1.0) ** kvec(K)
    return _bc(sgn, 0, c.ndim) * c[:, ::-1]


def P_S(c, parity=-1):
    """Projector (I + S)/2 onto Fix(S)."""
    return 0.5 * (c + S_apply(c, parity))


def S_defect(c, parity=-1):
    """max |S c - c|."""
    return np.max(np.abs(S_apply(c, parity) - c))


def fixS_layout(K, M, parity=-1):
    """Independent real parameters per trailing index of a real field in Fix(S).
    Orbit representatives k>=0, m>=0 under c[-k,-m]=conj c and c[k,-m]=s(-1)^k c[k,m]:
      k=0,m=0 : real, and c = s c        -> 1 real if s=+1, else 0
      k=0,m>0 : c[0,-m]=conj c=s c       -> Im only (s=-1) / Re only (s=+1): 1 real
      k>0,m=0 : c = s(-1)^k c            -> complex if s(-1)^k=1, else 0: 2 or 0
      k>0,m>0 : free complex             -> 2 real
    Returns dict with the index lists; 'n' = total reals per trailing index."""
    lay = {}
    lay['k0m0'] = parity == 1
    lay['k0'] = np.arange(1, M + 1)
    lay['m0'] = np.array([k for k in range(1, K + 1) if parity * (-1) ** k == 1], dtype=int)
    n = int(lay['k0m0']) + M + 2 * len(lay['m0']) + 2 * K * M
    lay['n'] = n
    lay['K'], lay['M'], lay['parity'] = K, M, parity
    return lay


def fixS_dim(K, M, parity=-1):
    return fixS_layout(K, M, parity)['n']


def fixS_mrows(K, M, parity=-1):
    """|m| of each packed row of pack(c, parity), in pack order (ZONE P4).  len == fixS_dim(K, M, parity)."""
    lay = fixS_layout(K, M, parity)
    parts = []
    if lay['k0m0']:
        parts.append(np.zeros(1, int))
    parts.append(np.arange(1, M + 1))
    nm = len(lay['m0'])
    parts += [np.zeros(nm, int)] * 2
    q = np.tile(np.arange(1, M + 1), K)
    parts += [q, q]
    return np.concatenate(parts).astype(int)


def pack(c, parity=-1):
    """Real vector(s) of minimal size parametrising a real c in Fix(S).
    Output shape (n, *rest).  Assumes c real & S-invariant (apply P_S / make_real
    first otherwise); pack(unpack(x)) = x exactly, unpack(pack(c)) = c for such c."""
    K, M = dims(c)
    lay = fixS_layout(K, M, parity)
    parts = []
    if lay['k0m0']:
        parts.append(c[K, M:M + 1].real)
    z = c[K, M + 1:]                                     # k=0, m=1..M
    parts.append(z.imag if parity == -1 else z.real)
    w = c[K + lay['m0'], M]                              # k>0, m=0 allowed
    parts += [w.real, w.imag]
    q = c[K + 1:, M + 1:].reshape((K * M,) + c.shape[2:])  # k>0, m>0
    parts += [q.real, q.imag]
    return np.concatenate(parts, axis=0)


def unpack(x, K, M, parity=-1):
    """Inverse of pack: full Hermitian, S-invariant coefficient array."""
    lay = fixS_layout(K, M, parity)
    assert x.shape[0] == lay['n']
    rest = x.shape[1:]
    c = np.zeros((2 * K + 1, 2 * M + 1) + rest, dtype=complex)
    p = 0
    if lay['k0m0']:
        c[K, M] = x[0]
        p = 1
    v = x[p:p + M]; p += M
    c[K, M + 1:] = 1j * v if parity == -1 else v
    nm = len(lay['m0'])
    c[K + lay['m0'], M] = x[p:p + nm] + 1j * x[p + nm:p + 2 * nm]; p += 2 * nm
    KM = K * M
    q = (x[p:p + KM] + 1j * x[p + KM:p + 2 * KM]).reshape((K, M) + rest)
    c[K + 1:, M + 1:] = q
    # fill by symmetry: c[k,-m] = s(-1)^k c[k,m] for k>0 ; then Hermitian for k<0
    sg = _bc(parity * (-1.0) ** np.arange(1, K + 1), 0, q.ndim)
    c[K + 1:, M - 1::-1] = sg * q
    c[K + lay['m0'], M] = c[K + lay['m0'], M]            # already set
    c[:K] = np.conj(c[:K:-1, ::-1])                      # k<0 from k>0
    c[K, :M] = np.conj(c[K, :M:-1])                      # k=0, m<0
    return c


# ---------------------------------------------------------------- NS nonlinearity
def jacobian_polar(psi, omega, Dr, rinv, Kout=None, Mout=None, chunk=None):
    """Coefficients of J = (1/r)(psi_r omega_theta - psi_theta omega_r), with psi,
    omega given at radial quadrature points (trailing axis = r nodes), Dr a
    (nr x nr) radial differentiation matrix on those nodes, rinv = 1/r (nr,).
    If psi, omega in Fix(S) (parity -1) the result is in Fix(S) (parity -1)."""
    psir = psi @ Dr.T
    omr = omega @ Dr.T
    t = product(psir, d_theta(omega), Kout, Mout, chunk=chunk)
    t -= product(d_theta(psi), omr, Kout, Mout, chunk=chunk)
    return t * rinv
