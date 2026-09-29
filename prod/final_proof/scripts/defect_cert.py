"""defect_cert.py -- certified defect Y = ||A F(xbar)||_X, ENERGY route (65_DEFECT.md; v2 = 76_DEFECT_V2.md).

v2 (2026-09-28): rigor bugs B1-B3 (referee of 65) and latent B4 fixed, with regression tests in selftest;
exact field algebra CF + cleared spec_core rows (TODO-3 for the sandbox global core), certified e^{2 xi} model
(TODO-2 analogue), exact linearisation L_xbar, certified sup / l1 / Gram-L2 norms, INDICATIVE physical Q-split;
`sandbox` command (76 section 4).

Implemented and self-tested (python3 defect_cert.py selftest, < 30 s):
  * exact fixed-point quantisation of xbar coefficients (integers x 2^-Q)            -- Stage 0
  * EXACT 3-D products Chebyshev(r) x Fourier(theta) x Fourier(tau) via Kronecker
    substitution into flint.fmpz_poly (no rounding, full product degree, no aliasing) -- Stage 1
  * exact Chebyshev d/dxi, multiplication by xi, exact Fourier i*m / i*k multipliers
  * rigorous sup bound of a small tensor polynomial by sampling + Ehlich-Zeller factor -- Stage 3
  * exact L^2(r dr dtheta) Gram for one element (fmpq)                                  -- Stage 3
TODO (marked TODO-n below; each is specified in 65_DEFECT.md section in brackets):
  TODO-1 [2.2] load SpecSE orbit (dd pairs), exact C^1/wall/Fix(S) projection in fmpq
  TODO-2 [2.4] certified Chebyshev x Fourier models of the demodulation coefficients g'(r cos th), g''
  TODO-3 [2.3] assemble the cleared rows  Re*a_e^2*r^2*(vorticity row), a_e^2*r^2*(Poisson row), velocity form f
  TODO-4 [2.6] pressure qbar (float Poisson + dd refinement) for the Leray bound ||P f|| <= ||f - grad q||
  TODO-5 [3]   split F = F_S (w-frame low) + F_T (w-frame high); Y_S slots; ||F_T||_{l2 L2}
  TODO-6 [4]   certified core solve y = (QLJ)^{-1} Q F_S (certinv bound), ||J y||_X ; assemble Y
Usage:
  python3 defect_cert.py selftest
  python3 defect_cert.py run ORBIT_dd.npz --Q 110 --out defect.json        (pod; TODO-1,4,5(SE),6 still open)
  cd <dir with rdeal-patched spec_core.py + omann.py> && python3 defect_cert.py sandbox ORBIT.npy 24 25 2 out.json   (~1 min)
"""
import sys, time, json, math
import numpy as np
try:
    import flint
except ImportError:
    flint = None

# ----------------------------------------------------------------------------------------------- Stage 0
def quantise(x_hi, x_lo=None, Q=110):
    """float (or double-double hi+lo) array -> python-int array with value = int * 2^-Q.  The certified xbar
    IS the quantised object (65 section 2.1), so this rounding is not an error term."""
    x_hi = np.asarray(x_hi, float)
    out = np.empty(x_hi.shape, dtype=object)
    lo = np.zeros_like(x_hi) if x_lo is None else np.asarray(x_lo, float)
    for idx in np.ndindex(x_hi.shape):
        # exact: float -> Fraction is exact; round the dd sum once at 2^-Q
        from fractions import Fraction
        v = (Fraction(float(x_hi[idx])) + Fraction(float(lo[idx]))) * (1 << Q)
        out[idx] = int(round(v))
    return out

# --------------------------------------------------------------- Laurent form: all three directions become plain convolutions
# radial Chebyshev a_0..a_p  ->  two-sided cosine-exponential coefficients (T_n = (z^n + z^-n)/2),
# stored x2 so they stay integers:  L_0 = 2 a_0, L_{+-n} = a_n.   Product in z = plain convolution.
def cheb_to_laurent2(A):
    """A[n, m, k] (n = 0..p, object ints) -> L[j, m, k], j = -p..p (index j+p), equal to 2 x Laurent coeffs."""
    p = A.shape[0] - 1
    L = np.zeros((2*p + 1,) + A.shape[1:], dtype=object)
    L[p] = 2*A[0]
    for n in range(1, p + 1):
        L[p + n] = A[n]; L[p - n] = A[n]
    return L

def laurent2x2_to_cheb(C, P):
    """C = conv of two x2-Laurent arrays (index j+P, j = -P..P) = 4 x Laurent(product).
    Chebyshev coefficient c_n = 2 Laur_n (n>0), Laur_0 (n=0)  ->  returned x4:  c4_0 = C_0, c4_n = 2 C_n."""
    out = np.zeros((P + 1,) + C.shape[1:], dtype=object)
    out[0] = C[P]
    for n in range(1, P + 1):
        out[n] = 2*C[P + n]          # = C[P+n] + C[P-n] (symmetric)
    return out

# ----------------------------------------------------------------------------------------------- Stage 1: exact product
def _pack(A, dims):
    """Kronecker substitution: A[j, m, k] (offset-free indices) -> fmpz_poly with exponent j + D0*(m + D1*k).
    v2: vectorised (zero-pad into the (D0, D1, a2) box, Fortran-order ravel == the exponent order)."""
    D0, D1 = dims
    Z = np.zeros((D0, D1, A.shape[2]), dtype=object); Z[:] = 0
    Z[:A.shape[0], :A.shape[1], :] = A
    return flint.fmpz_poly([int(v) for v in Z.ravel(order='F')])

def _unpack(P, shape, dims):
    D0, D1 = dims
    assert (D0, D1) == shape[:2]
    c = [int(v) for v in P.coeffs()]; n = shape[0]*shape[1]*shape[2]
    c = c + [0]*(n - len(c))
    return np.array(c[:n], dtype=object).reshape(shape, order='F')

def conv3_exact(A, B):
    """exact full 3-D (linear, non-cyclic) convolution of two integer arrays. Shapes (a0,a1,a2),(b0,b1,b2)
    -> (a0+b0-1, a1+b1-1, a2+b2-1). Padding D0 = a0+b0-1, D1 = a1+b1-1 guarantees no wrap-around."""
    sh = tuple(A.shape[i] + B.shape[i] - 1 for i in range(3))
    dims = (sh[0], sh[1])
    return _unpack(_pack(A, dims)*_pack(B, dims), sh, dims)

def cmul_exact(Ar, Ai, Br, Bi):
    """complex exact convolution with 3 real products (Gauss): (Ar+iAi)(Br+iBi)."""
    t1 = conv3_exact(Ar, Br); t2 = conv3_exact(Ai, Bi)
    t3 = conv3_exact(Ar + Ai, Br + Bi)
    return t1 - t2, t3 - t1 - t2

def product_cheb_fourier(Ar, Ai, Br, Bi):
    """A, B: Chebyshev(n=0..pa / 0..pb) x Fourier(m) x Fourier(k), complex, integer-scaled.
    Returns the EXACT product, Chebyshev degree pa+pb, Fourier ranges added, x4 (two x2 Laurent maps).
    v2 FIX (latent bug B4, 76 section 1): v1 used P = 2*pa, i.e. silently assumed pa == pb (true in the v1 selftest only);
    for pa != pb the Laurent centre is pa+pb."""
    pa = Ar.shape[0] - 1; pb = Br.shape[0] - 1
    Cr, Ci = cmul_exact(cheb_to_laurent2(Ar), cheb_to_laurent2(Ai), cheb_to_laurent2(Br), cheb_to_laurent2(Bi))
    return laurent2x2_to_cheb(Cr, pa + pb), laurent2x2_to_cheb(Ci, pa + pb)

# ----------------------------------------------------------------------------------------------- exact linear operators
def cheb_dxi_x2(A):
    """2 x d/dxi of a Chebyshev series along axis 0, exact in integers (recurrence d_{n-1} = d_{n+1} + 2 n a_n,
    d_0 halved -> keep everything x2)."""
    p = A.shape[0] - 1
    D = np.zeros_like(A)
    for n in range(p, 0, -1):
        D[n - 1] = (D[n + 1] if n + 1 <= p else 0) + 2*n*A[n]
    D2 = 2*D; D2[0] = D[0]       # true d_0 = D[0]/2 ; returned x2
    return D2

def cheb_mulxi_x2(A):
    """2 x (xi * f): xi T_n = (T_{n+1} + T_{|n-1|})/2, exact, degree +1."""
    p = A.shape[0] - 1
    B = np.zeros((p + 2,) + A.shape[1:], dtype=object)
    for n in range(p + 1):
        B[n + 1] += A[n]
        if n == 0: B[1] += A[0]
        else: B[n - 1] += A[n]
    return B

def fourier_mul(A, axis, M):
    """multiply the index-m slice by i*m (returns (re, im) multipliers as int arrays): d/dtheta or d/dtau."""
    idx = np.arange(-M, M + 1)
    sh = [1, 1, 1]; sh[axis] = len(idx)
    return idx.reshape(sh).astype(object)*A   # caller combines with i: d(A_r + i A_i) = -m A_i + i m A_r

# ----------------------------------------------------------------------------------------------- Stage 3: norms
U_DBL = 2.0**-53

def gamma(n):
    """Higham's gamma_n = n u/(1 - n u): |fl(sum of n terms, ANY order) - sum| <= gamma_{n-1} sum|x_i|."""
    assert n*U_DBL < 0.01
    return n*U_DBL/(1 - n*U_DBL)

def ehlich_zeller(deg, nodes):
    """sup_[-1,1] |P| <= sec(pi*deg/(2*n)) * max_j |P(cos(j pi/n))|, j = 0..n, i.e. `nodes` = n+1 Chebyshev-EXTREMA
    (Lobatto) points, deg < n (Ehlich-Zeller 1964).
    v2 FIX (bug B1, referee 2026-09-28 of 65): v1 used n = nodes, but `nodes` Lobatto points are cos(j pi/(nodes-1)),
    i.e. n = nodes-1 (a 2(nodes-1)-point circle grid). v1's factor sec(pi d/(2 nodes)) is SMALLER than the theorem's,
    so v1's bound was not a theorem. Complex P: apply to Re(e^{-i phi} P) for every phi (real poly of the same degree)."""
    n = nodes - 1
    assert n > deg, "Ehlich-Zeller needs deg < nodes-1"
    return 1.0/math.cos(math.pi*deg/(2.0*n))

def trig_factor(M, nt):
    """sup |t| <= max_grid |t| / cos(pi M/nt) for a trig poly of degree M on nt > 2M equispaced points
    (van der Corput-Schaake t(x) >= ||t|| cos(M(x - x*)); complex t: apply to Re(e^{-i phi} t))."""
    assert nt > 2*M
    return 1.0/math.cos(math.pi*M/nt)

_COSPI = {}
def _cospi_table(n2):
    """cos(pi*q/(n2/2)) for q = 0..n2-1, i.e. cos(2 pi q/n2), each value enclosed in arb (exact rational argument via
    arb.cos_pi) and rounded to the nearest double: |table - exact| <= u*|exact| + arb radius (< 1e-40) <= BASIS_ERR.
    No libm call enters the certificate (v2, bug B3 part (b))."""
    if n2 not in _COSPI:
        c = np.empty(n2); s_ = np.empty(n2); old = flint.ctx.prec; flint.ctx.prec = 200
        for q in range(n2):
            x = flint.arb(flint.fmpq(2*q, n2))
            vc, vs = x.cos_pi(), x.sin_pi()
            assert vc.rad() < 1e-40 and vs.rad() < 1e-40
            c[q] = float(vc.mid()); s_[q] = float(vs.mid())
        flint.ctx.prec = old
        _COSPI[n2] = (c, s_)
    return _COSPI[n2]

def _basis_cheb_lobatto(p, nr):
    """T_n(x_j) = cos(pi n j/(nr-1)), x_j = cos(pi j/(nr-1)): exact integer argument reduction mod 2(nr-1)."""
    n2 = 2*(nr - 1); c, _ = _cospi_table(n2)
    return c[np.mod(np.outer(np.arange(nr), np.arange(p)), n2)]

def _basis_fourier(M, nt):
    c, s_ = _cospi_table(nt)
    q = np.mod(np.outer(np.arange(nt), np.arange(-M, M + 1)), nt)
    return c[q] + 1j*s_[q]

BASIS_ERR = 2*U_DBL      # per real basis value (correctly rounded from an arb enclosure); complex: <= 2*sqrt(2) u < 3u

def sup_bound_tensor(C, scale_pow2, oversample=2, Ci=None):
    """RIGOROUS sup bound of |sum_{n,m,k} (C + i Ci)[n,m,k] T_n(xi) e^{i m th} e^{i k tau}| * 2^-scale_pow2 over
    [-1,1] x T x T.  C, Ci: python-int (object) arrays.  Float evaluation on a Lobatto x uniform x uniform grid, then
    EZ / trig factors per direction; the float error is bounded a priori RELATIVE TO ||C||_l1 (the small residual).
    v2 FIXES (76_DEFECT_V2.md section 1):
      B1  EZ node count: n = nr-1 (see ehlich_zeller).
      B2  |V| instead of |Re V|: v1 bounded only the real part, which equals |P| only for Hermitian C
          (a real function); a non-Hermitian C (or a complex residual piece) was under-bounded, e.g. C = i*const -> 0.
      B3  float error: v1 used u(log2 n + 3)||C||_1, which presumes pairwise summation (einsum does not guarantee it)
          and ignored the basis-evaluation errors (T_n via cos(n arccos x): abs error ~ n u).  v2: exact argument
          reduction for the basis (abs err <= BASIS_ERR), and gamma_{N+16} for any summation order, N = #terms."""
    if Ci is None:
        Ci = np.zeros(C.shape, dtype=object); Ci[:] = 0
    def tofloat(v):
        v = int(v)
        if v == 0: return 0.0
        assert v.bit_length() - scale_pow2 < 1000 and v.bit_length() - scale_pow2 > -1000, "exponent range"
        return math.ldexp(float(v), -scale_pow2)          # rel. error <= u (normal range asserted)
    Cf = np.vectorize(tofloat, otypes=[float])(C) + 1j*np.vectorize(tofloat, otypes=[float])(Ci)
    p, M2, K2 = C.shape; M = (M2 - 1)//2; K = (K2 - 1)//2
    nr = oversample*(p + 1) + 1; nt = oversample*(2*M + 1) + 1; nk = oversample*(2*K + 1) + 1
    Tn = _basis_cheb_lobatto(p, nr); Em = _basis_fourier(M, nt); Ek = _basis_fourier(K, nk)
    V = np.einsum('rn,tm,sk,nmk->rts', Tn, Em, Ek, Cf, optimize=True)
    grid_max = np.abs(V).max()*(1 + 4*U_DBL)
    l1 = float(np.abs(Cf).sum())*(1 + 4*U_DBL)*(1 + U_DBL)      # |C'| <= |Cf|(1+u); sum rounding
    N = p*M2*K2
    ferr = (2*gamma(N + 16) + 3*1.5*BASIS_ERR*1.01)*l1*1.01           # sum (any order, complex = 2 real sums) + 3 basis factors
    fac = ehlich_zeller(p - 1, nr)*trig_factor(M, nt)*trig_factor(K, nk)
    return fac*(grid_max + ferr)*(1 + 1e-12)

def l1_bound(C, scale_pow2, Ci=None):
    """trivial rigorous sup bound: sum |coeff| (|T_n| <= 1, |e^{i.}| = 1), exact in integers, rounded up."""
    s = sum(abs(int(v)) for v in C.ravel())
    if Ci is not None: s += sum(abs(int(v)) for v in Ci.ravel())
    return math.ldexp(float(s), -scale_pow2)*(1 + 2*U_DBL)

def gram_r_element(p, a, c):
    """exact Gram G[m,n] = int_{-1}^{1} T_m T_n (a xi + c) a dxi  (the r dr measure on r = a xi + c), fmpq."""
    from fractions import Fraction as Fr
    def I(n):   # int_{-1}^1 T_n
        return Fr(0) if n % 2 else Fr(2, 1 - n*n)
    def J(n):   # int_{-1}^1 xi T_n = (I(n+1) + I(|n-1|))/2
        return (I(n + 1) + I(abs(n - 1)))/2
    G = [[None]*(p + 1) for _ in range(p + 1)]
    a, c = Fr(a), Fr(c)
    for m in range(p + 1):
        for n in range(p + 1):
            s = (m + n, abs(m - n))            # T_m T_n = (T_{m+n} + T_{|m-n|})/2
            G[m][n] = a*(a*(J(s[0]) + J(s[1]))/2 + c*(I(s[0]) + I(s[1]))/2)
    return G

# ----------------------------------------------------------------------------------------------- v2: exact field algebra (TODO-3 kernel)
class CF:
    """exact complex Chebyshev(s) x Fourier(phi) x Fourier(tau) series: value = (re + i im) * 2^-e, re/im python ints,
    arrays [n, m+M, k+K].  Real functions have Hermitian (m,k)->(-m,-k) symmetry (not required by the algebra)."""
    def __init__(self, re, im, e):
        self.re, self.im, self.e = re, im, int(e)
    @property
    def shape(self): return self.re.shape
    @staticmethod
    def zeros(shape, e=0):
        z = np.zeros(shape, dtype=object); z[:] = 0
        return CF(z, z.copy(), e)
    @staticmethod
    def const(vals_re, vals_im, e):
        return CF(np.array(vals_re, dtype=object), np.array(vals_im, dtype=object), e)
    def _embed(self, shape, e):
        """zero-pad to shape (Chebyshev: extend degree; Fourier: centred) and rescale to exponent e >= self.e."""
        assert e >= self.e and all(shape[i] >= self.shape[i] for i in range(3))
        f = 1 << (e - self.e)
        out = CF.zeros(shape, e)
        dm = (shape[1] - self.shape[1])//2; dk = (shape[2] - self.shape[2])//2
        sl = (slice(0, self.shape[0]), slice(dm, dm + self.shape[1]), slice(dk, dk + self.shape[2]))
        out.re[sl] = self.re*f; out.im[sl] = self.im*f
        return out
    def __add__(a, b):
        sh = tuple(max(a.shape[i], b.shape[i]) for i in range(3)); e = max(a.e, b.e)
        A, B = a._embed(sh, e), b._embed(sh, e)
        return CF(A.re + B.re, A.im + B.im, e)
    def __neg__(a): return CF(-a.re, -a.im, a.e)
    def __sub__(a, b): return a + (-b)
    def __mul__(a, b):
        if isinstance(b, CF):
            Cr, Ci = product_cheb_fourier(a.re, a.im, b.re, b.im)
            return CF(Cr, Ci, a.e + b.e + 2)
        num, ex = b                                   # dyadic scalar num * 2^-ex (python int, int)
        return CF(a.re*num, a.im*num, a.e + ex)
    def P(a):   # d/dphi : multiply (m) by i m
        M = (a.shape[1] - 1)//2; m = np.arange(-M, M + 1).astype(object).reshape(1, -1, 1)
        return CF(-m*a.im, m*a.re, a.e)
    def T(a):   # d/dtau
        K = (a.shape[2] - 1)//2; k = np.arange(-K, K + 1).astype(object).reshape(1, 1, -1)
        return CF(-k*a.im, k*a.re, a.e)
    def ds(a):  # d/ds (Chebyshev), exact: x2 array, exponent + 1
        if a.shape[0] == 1: return CF.zeros(a.shape, a.e)
        return CF(cheb_dxi_x2(a.re), cheb_dxi_x2(a.im), a.e + 1)
    def band(a, N, M, K):
        """(core, tail): core = n <= N, |m| <= M, |k| <= K; tail = the rest (exact split, same exponent/shape)."""
        Mc = (a.shape[1] - 1)//2; Kc = (a.shape[2] - 1)//2
        mask = np.zeros(a.shape, bool)
        mask[:N + 1, max(Mc - M, 0):Mc + M + 1, max(Kc - K, 0):Kc + K + 1] = True
        cr, ci = a.re.copy(), a.im.copy(); tr, ti = a.re.copy(), a.im.copy()
        cr[~mask] = 0; ci[~mask] = 0; tr[mask] = 0; ti[mask] = 0
        return CF(cr, ci, a.e), CF(tr, ti, a.e)
    def l1(a): return l1_bound(a.re, a.e, a.im)
    def sup(a, oversample=2): return sup_bound_tensor(a.re, a.e, oversample, Ci=a.im)
    def to_complex(a):
        f = np.vectorize(lambda v: math.ldexp(float(int(v)), -a.e) if v else 0.0, otypes=[float])
        return f(a.re) + 1j*f(a.im)
    def maxabs_coef(a):
        return max(max(abs(int(v)) for v in a.re.ravel()), max(abs(int(v)) for v in a.im.ravel()))/2.0**a.e
    def eval_grid(a, x, phi, tau):
        C = a.to_complex(); p, M2, K2 = C.shape
        T = np.cos(np.outer(np.arccos(np.clip(x, -1, 1)), np.arange(p)))
        Em = np.exp(1j*np.outer(phi, np.arange(-(M2//2), M2//2 + 1))); Ek = np.exp(1j*np.outer(tau, np.arange(-(K2//2), K2//2 + 1)))
        return np.einsum('ln,jm,ik,nmk->ilj', T, Em, Ek, C, optimize=True)   # (tau, x, phi)

def l2sq_ds_dphi(a):
    """(1/2pi) int_tau int_phi int_{-1}^{1} |a|^2 ds dphi  (Parseval in phi, tau; exact Gram in s), float + a priori
    error gamma * 2 * l1^2 (so the returned value is an UPPER bound)."""
    C = a.to_complex(); p = C.shape[0]
    idx = np.arange(p)
    def I(n): return np.where(n % 2 == 1, 0.0, 2.0/(1.0 - np.where(n % 2 == 1, 0, n).astype(float)**2))
    S, D = idx[:, None] + idx[None, :], np.abs(idx[:, None] - idx[None, :])
    G = (I(S) + I(D))/2
    v = 2*np.pi*float(np.real(np.einsum('imk,ij,jmk->', C.conj(), G, C, optimize=True)))
    l1 = float(np.abs(C).sum())
    return v + gamma(p*p*C.shape[1]*C.shape[2] + 8)*4*np.pi*l1*l1*2

# ---------------- sandbox (spec_core global xi = ln r Chebyshev x wake-sine-map phi x tau) cleared rows, 76 section 4
def _metric(Qm=50):
    """a(s) = 1 - delta, delta = sum DCHEB_j T_j(s'), s' = 2 xi/L - 1 = -s  (s = spec_core's Chebyshev x; xi = L(1-s)/2).
    DCHEB are the dyadic integers x 2^-50 of spec_core (THE definition), so a is exact."""
    D = [158409531652444, -103373104286598, 17507770329194, -1989931929270, 170994615105]
    re = [(1 << 50) - D[0]] + [-((-1)**j)*D[j] for j in range(1, 5)]
    z = [0]*5
    a = CF.const(np.array(re, dtype=object).reshape(5, 1, 1), np.array(z, dtype=object).reshape(5, 1, 1), 50)
    cos = CF.const(np.array([1, 0, 1], dtype=object).reshape(1, 3, 1), np.array([0, 0, 0], dtype=object).reshape(1, 3, 1), 1)
    sin = CF.const(np.array([0, 0, 0], dtype=object).reshape(1, 3, 1), np.array([1, 0, -1], dtype=object).reshape(1, 3, 1), 1)
    one = CF.const(np.array([1], dtype=object).reshape(1, 1, 1), np.array([0], dtype=object).reshape(1, 1, 1), 0)
    Th = one - a*cos
    return dict(a=a, cos=cos, sin=sin, Th=Th, a_s=a.ds(), Th3=Th*Th*Th, Th2=Th*Th)

def exp_model(dE=36, QE=90):
    """certified model  e^{2 xi} = e^{L(1-s)} = sum_{n<=dE} c_n T_n(s) + rem,  |rem| <= eta on [-1,1], L = ln 100 EXACT.
    c_n = e^L eps_n (-1)^n I_n(L) (generating function of I_n), enclosed in arb, rounded to 2^-QE.
    Tail: I_n(x) <= (x/2)^n/n! * I_0(x)  (termwise from the series), summed geometrically."""
    old = flint.ctx.prec; flint.ctx.prec = 256
    L = flint.arb(100).log(); eL = L.exp(); I0 = L.bessel_i(0) if hasattr(L, 'bessel_i') else flint.arb.bessel_i(L, 0)
    re = []; eta = flint.arb(0)
    for n in range(dE + 1):
        In = flint.arb.bessel_i(L, n) if not hasattr(L, 'bessel_i') else L.bessel_i(n)
        c = eL*In*(1 if n == 0 else 2)*((-1)**n)
        q = int((c*(flint.arb(2)**QE)).mid().floor().unique_fmpz())
        re.append(q)
        eta += abs(c - flint.arb(q)/flint.arb(2)**QE)          # rounding + arb radius, as an arb ball
    half = L/2; t = half**(dE + 1)/flint.arb.fac_ui(dE + 1) if hasattr(flint.arb, 'fac_ui') else half**(dE + 1)/flint.arb(math.factorial(dE + 1))
    ratio = half/(dE + 2)
    tail = 2*eL*I0*t/(1 - ratio)
    eta_up = float((eta + tail).upper())*(1 + 1e-12)
    flint.ctx.prec = old
    Z = np.array([0]*(dE + 1), dtype=object).reshape(-1, 1, 1)
    return CF(np.array(re, dtype=object).reshape(-1, 1, 1), Z, QE), eta_up

def lam_model(QL=200):
    """lambda = 2/L = d s/d(-xi), L = ln 100: dyadic lam_q = n 2^-QL with |lambda - lam_q| <= dlam (arb)."""
    old = flint.ctx.prec; flint.ctx.prec = 400
    lam = 2/flint.arb(100).log()
    n = int((lam*flint.arb(2)**QL).mid().floor().unique_fmpz())
    d = float((abs(lam - flint.arb(n)/flint.arb(2)**QL)).upper())*(1 + 1e-9)
    lamup = float(lam.upper())
    flint.ctx.prec = old
    return n, d, lamup

def field_coeffs(vals, Q=60):
    """grid values (NT, Nx, Np) of a REAL field on spec_core nodes -> Hermitian exact CF (quantised at 2^-Q).
    The quantised object IS xbar (65 sec 2.1)."""
    NT, Nx, Np = vals.shape; N = Nx - 1; M = (Np - 1)//2; K = (NT - 1)//2
    import scipy.fft as sf
    a = sf.dct(vals, type=1, axis=1)/N; a[:, 0] /= 2; a[:, N] /= 2      # Chebyshev coefficients in x (= s)
    H = np.fft.fft(np.fft.fft(a, axis=0), axis=2)/(NT*Np)                  # [k, n, m]
    C = np.zeros((Nx, 2*M + 1, 2*K + 1), complex)
    for k in range(-K, K + 1):
        for m in range(-M, M + 1):
            C[:, m + M, k + K] = H[k % NT, :, m % Np]
    from fractions import Fraction
    re = np.zeros(C.shape, dtype=object); im = np.zeros(C.shape, dtype=object); re[:] = 0; im[:] = 0
    q = lambda v: int(round(Fraction(float(v))*(1 << Q)))
    for n in range(Nx):
        for m in range(-M, M + 1):
            for k in range(-K, K + 1):
                if (k > 0) or (k == 0 and m > 0):
                    r_, i_ = q(C[n, m + M, k + K].real), q(C[n, m + M, k + K].imag)
                    re[n, m + M, k + K] = r_; im[n, m + M, k + K] = i_
                    re[n, -m + M, -k + K] = r_; im[n, -m + M, -k + K] = -i_
                elif k == 0 and m == 0:
                    re[n, M, K] = q(C[n, M, K].real)
    return CF(re, im, Q)

def dyadic(v):
    """exact (num, exp) of a double: v = num * 2^-exp."""
    from fractions import Fraction
    f = Fraction(float(v)); d = f.denominator; e = d.bit_length() - 1
    assert d == 1 << e
    return f.numerator, e

class Rows:
    """cleared spec_core rows on the whole domain:
       G_c = Th^3 G = lam^2 X(psi) + Y(psi) + Th^3 E om                               (E = e^{2 xi} model)
       F_c = Re Th^3 E F = 2 lam^2 X(om) + 2 Y(om) + Re lam Th (P psi N(om) - N(psi) P om) - Re Om Th^3 E d_tau om
    with N(f) = Th f_s + a_s sin P f,  X(f) = Th^2 N_s + Th N a_s cos + a_s sin (Th P N - N a sin),  Y(f) = Th P^2 f - a sin P f,
    lam = 2/L (d/dxi = -lam d/ds).  Derivation: 76 section 4.1.  Returned as lam-polynomials {power: CF}."""
    def __init__(self, dE=36):
        self.g = _metric(); self.E, self.eta = exp_model(dE)
        g = self.g; self.ThE3 = g['Th3']*self.E; self.asin = g['a']*g['sin']; self.assin = g['a_s']*g['sin']
        self.ascos = g['a_s']*g['cos']
    def N(self, f):
        g = self.g; return g['Th']*f.ds() + self.assin*f.P()
    def X(self, f):
        g = self.g; Nf = self.N(f)
        return g['Th2']*Nf.ds() + g['Th']*Nf*self.ascos + self.assin*(g['Th']*Nf.P() - Nf*self.asin)
    def Y(self, f):
        g = self.g; return g['Th']*f.P().P() - self.asin*f.P()
    def adv(self, psi, om):   # Th (P psi N(om) - N(psi) P om)   (bilinear)
        return self.g['Th']*(psi.P()*self.N(om) - self.N(psi)*om.P())
    def G(self, psi, om):
        return {2: self.X(psi), 0: self.Y(psi) + self.ThE3*om}
    def F(self, psi, om, Re, Om):
        Rn, Re_e = dyadic(Re); On, Oe = dyadic(Om)
        return {2: self.X(om)*(2, 0), 0: self.Y(om)*(2, 0) - (self.ThE3*om.T())*(Rn*On, Re_e + Oe),
                1: self.adv(psi, om)*(Rn, Re_e)}
    def F_lin(self, psi, om, dpsi, dom, Re, Om):
        """exact linearisation L_xbar (dpsi, dom) of F_c (quadratic only through adv)."""
        Rn, Re_e = dyadic(Re); On, Oe = dyadic(Om)
        return {2: self.X(dom)*(2, 0), 0: self.Y(dom)*(2, 0) - (self.ThE3*dom.T())*(Rn*On, Re_e + Oe),
                1: (self.adv(dpsi, om) + self.adv(psi, dom))*(Rn, Re_e)}
    def remainders(self, psi, om, Re, Om):
        """sup-norm remainder bounds from the E model (eta): G: eta sup|Th^3 om|; F: Re |Om| eta sup|Th^3 om_tau|."""
        g = self.g
        return dict(G=self.eta*(g['Th3']*om).l1(), F=abs(Re*Om)*self.eta*(g['Th3']*om.T()).l1())

def lam_combine(parts, lam):
    """sum_p lam^p A_p with lam = (n, QL, dlam, lamup): exact CF at lam_q plus an error bound from |lam - lam_q|."""
    n, QL, dlam, lamup = lam
    out = None; err = 0.0
    for pw, A in parts.items():
        term = A*(n**pw, QL*pw) if pw else A
        out = term if out is None else out + term
        if pw: err += ((lamup + dlam)**pw - (lamup - dlam)**pw if pw > 1 else dlam)*A.l1()   # |lam^p - lam_q^p| sup|A|
    return out, err*(1 + 1e-9)

def l2_phys_quad(A, weight_pow=5, Re=1.0, nq=None):
    """INDICATIVE (quadrature, not a bound): physical L^2(r dr dtheta), time-averaged, of A/(Re Th^3 E2):
       int |A|^2/(Re^2 Th^weight_pow E2) dxi dphi, dxi = (L/2) ds  [r dr dtheta = E2 Th dxi dphi].
    Gauss-Legendre in s (nq >= deg+1 makes the polynomial part exact), uniform phi/tau (exact for the trig part);
    the non-polynomial weight 1/(Th^5 E2) is the only quadrature error."""
    p, M2, K2 = A.shape; nq = nq or (p + 40)
    xs, ws = np.polynomial.legendre.leggauss(nq)
    nph = 4*M2 + 257; ph = 2*np.pi*np.arange(nph)/nph; nt = K2 + 2; ta = 2*np.pi*np.arange(nt)/nt
    V = A.eval_grid(xs, ph, ta)                                  # (tau, s, phi)
    g = _metric(); a = np.polynomial.chebyshev.chebval(xs, g['a'].to_complex()[:, 0, 0].real)
    Th = 1 - a[:, None]*np.cos(ph)[None, :]; E2 = np.exp(math.log(100)*(1 - xs))[:, None]
    w = ws[:, None]/(Re**2*Th**weight_pow*E2)*(math.log(100)/2)*(2*np.pi/nph)
    return math.sqrt(float((np.abs(V)**2*w[None]).sum()/nt))

_QB = {}
def phys_split_IND(A, N, M, K, Re=1.0, nq=None):
    """INDICATIVE (quadrature): the PHYSICAL split of f = A/(Re Th^3 E2):  Q = L^2(r dr dtheta)-orthogonal projector onto
    the core span J = {T_n(s) e^{i m phi} e^{i k tau}: n <= N, |m| <= M, |k| <= K}; returns ||f||, ||Qf||, ||(I-Q)f||
    (time-averaged L^2(r dr dtheta)).  The cleared-band split A = A_core + A_tail is NOT this split (76 section 4.3)."""
    C = A.to_complex(); p, M2, K2 = C.shape; Ma = (M2 - 1)//2; Ka = (K2 - 1)//2
    nq = nq or (N + 1 + 60); xs, ws = np.polynomial.legendre.leggauss(nq)
    nph = 4*M + 101; ph = 2*np.pi*np.arange(nph)/nph
    g = _metric(); a = np.polynomial.chebyshev.chebval(xs, g['a'].to_complex()[:, 0, 0].real)
    Th = 1 - a[:, None]*np.cos(ph)[None, :]; E2 = np.exp(math.log(100)*(1 - xs))[:, None]
    meas = (ws[:, None]*E2*Th*(math.log(100)/2)*(2*np.pi/nph)).ravel()      # r dr dtheta = E2 Th dxi dphi
    Tn = np.cos(np.outer(np.arccos(xs), np.arange(p))); Em = np.exp(1j*np.outer(ph, np.arange(-Ma, Ma + 1)))
    B = np.einsum('sn,pm->spnm', np.cos(np.outer(np.arccos(xs), np.arange(N + 1))),
                  np.exp(1j*np.outer(ph, np.arange(-M, M + 1)))).reshape(nq*nph, -1)
    sw = np.sqrt(meas); key = (N, M, nq, nph)
    if key not in _QB:
        import scipy.linalg as sla
        Bw = B*sw[:, None]; _QB[key] = (Bw, sla.cho_factor(Bw.conj().T @ Bw))
    Bw, cf = _QB[key]
    tot = qf = 0.0
    for k in range(-Ka, Ka + 1):
        f = (Tn @ C[:, :, k + Ka] @ Em.T)/(Re*Th**3*E2)
        fw = f.ravel()*sw; nf2 = float(np.vdot(fw, fw).real); tot += nf2
        if abs(k) <= K:
            import scipy.linalg as sla
            b = Bw.conj().T @ fw; qf += float(np.vdot(b, sla.cho_solve(cf, b)).real)
    return dict(full=math.sqrt(tot), core=math.sqrt(qf), tail=math.sqrt(max(tot - qf, 0.0)))

def validate_pointwise(R, psi, om, Re, Om, n=(7, 9, 3), seed=0):
    """independent check of the cleared rows: the continuum operators of spec_core's docstring, composed POINTWISE
    from exact derivatives of the CF fields at random points (no aliasing), vs G_c/Th^3 and F_c/(Re Th^3 E2)."""
    rng = np.random.default_rng(seed)
    xs = rng.uniform(-1, 1, n[0]); ph = rng.uniform(0, 2*np.pi, n[1]); ta = rng.uniform(0, 2*np.pi, n[2])
    ev = lambda A: np.real(A.eval_grid(xs, ph, ta)); lam = 2/math.log(100); g = R.g
    a = ev(g['a']); as_ = ev(g['a_s']); ass = ev(g['a_s'].ds()); cs = np.cos(ph)[None, None, :]; sn = np.sin(ph)[None, None, :]
    Th = 1 - a*cs; ap = -lam*as_; aps = -lam*ass; Ths = -as_*cs; Thp = a*sn
    c = ap*sn/Th; c_s = (aps*sn*Th - ap*sn*Ths)/Th**2; c_xi = -lam*c_s; c_p = (ap*cs*Th - ap*sn*Thp)/Th**2
    def L2(f):
        fs, fss, fp, fpp, fsp = ev(f.ds()), ev(f.ds().ds()), ev(f.P()), ev(f.P().P()), ev(f.ds().P())
        gxi = lam**2*fss + c_xi*fp - lam*c*fsp; gp = -lam*fsp + c_p*fp + c*fpp
        return gxi + c*gp + fpp/Th**2 - a*sn*fp/Th**3, (-lam*fs + c*fp), fp/Th
    E2 = np.exp(math.log(100)*(1 - xs))[None, :, None]
    Lp, psx, pst = L2(psi); Lo, omx, omt = L2(om)
    G = Lp + E2*ev(om); F = (2/Re)*Lo/E2 - (pst*omx - psx*omt)/E2 - Om*ev(om.T())
    lam_ = lam_model(); lamt = (lam_[0], 200, lam_[1], lam_[2])
    Gc, _ = lam_combine(R.G(psi, om), lamt); Fc, _ = lam_combine(R.F(psi, om, Re, Om), lamt)
    return dict(G=float(np.abs(ev(Gc)/Th**3 - G).max()/np.abs(G).max()),
                F=float(np.abs(ev(Fc)/(Re*Th**3*E2) - F).max()/np.abs(F).max()))

def sandbox(path, N=24, Np=25, K=2, Q=60, out=None, noise=True):
    """76 section 4: assemble the exact cleared residual of a spec_core orbit, split core/tail, certified norms,
    validate against spec_core at the collocation nodes, and measure the double-precision noise amplification."""
    import os
    t0 = time.time(); res = {}
    sys.path.insert(0, os.getcwd())
    import spec_core
    S = spec_core.Spec(N, Np, K); S.set_conj(on=False)
    x = np.load(path); psi_v, om_v, D, Om, Re = S.unpack(x)
    res['scalars'] = dict(D=float(D), Om=float(Om), Re=float(Re))
    psi = field_coeffs(psi_v, Q); om = field_coeffs(om_v, Q)
    R = Rows(); nl, QL = lam_model()[0], 200; _, dlam, lamup = lam_model()
    lam = (nl, QL, dlam, lamup)
    Gc, eG = lam_combine(R.G(psi, om), lam); Fc, eF = lam_combine(R.F(psi, om, Re, Om), lam)
    rem = R.remainders(psi, om, Re, Om)
    res['E_model_eta'] = R.eta; res['lam_err'] = dict(G=eG, F=eF); res['E_rem'] = rem
    res['shapes'] = dict(G=Gc.shape, F=Fc.shape); res['t_assemble'] = time.time() - t0
    # ---- validation: (i) independent pointwise continuum check (must be ~1e-12); (ii) DIAGNOSTIC: spec_core's
    #      collocation rows at the nodes vs the continuum rows of the same interpolant (aliasing of 1/Th, c products)
    res['validate_pointwise'] = validate_pointwise(R, psi, om, Re, Om)
    xs = np.cos(np.pi*np.arange(S.Nx)/N); ph = S.phi; ta = 2*np.pi*np.arange(S.NT)/S.NT
    Th3v = np.real(R.g['Th3'].eval_grid(xs, ph, ta))
    Gv = np.real(Gc.eval_grid(xs, ph, ta))/Th3v; Fv = np.real(Fc.eval_grid(xs, ph, ta))/(Re*Th3v*S.E2)
    Gs, _ = S.resid(x, 'fixRe', 0.0, None, Re, parts=True)
    psx = S.Dxt(psi_v); pst = S.Dth(psi_v); omx = S.Dxt(om_v); omt = S.Dth(om_v)
    Fs = (2.0/Re)*S.L2(om_v)/S.E2 - (pst*omx - psx*omt)/S.E2 - Om*S.dtau(om_v)
    res['diag_collocation_vs_continuum'] = dict(G=float(np.abs(Gv - Gs).max()/np.abs(Gv).max()),
                           F=float(np.abs(Fv - Fs).max()/np.abs(Fv).max()))
    # ---- split and norms
    def norms(A, tag, extra):
        c, t = A.band(N, (Np - 1)//2, K)
        d = {}
        for nm, B in (('full', A), ('core', c), ('tail', t)):
            d[nm] = dict(sup=B.sup() + extra, l1=B.l1() + extra, l2_ds=math.sqrt(l2sq_ds_dphi(B)),
                         l2_phys_IND=l2_phys_quad(B, Re=(Re if tag == 'F' else 1.0)))
        return d
    res['G'] = norms(Gc, 'G', eG + rem['G']); res['F'] = norms(Fc, 'F', eF + rem['F'])
    res['F_phys_split_IND'] = phys_split_IND(Fc, N, (Np - 1)//2, K, Re=Re)
    res['G_phys_split_IND'] = phys_split_IND(Gc, N, (Np - 1)//2, K)
    # time tail: exactly zero above 2K (degree count) -- check
    Kc = (Fc.shape[2] - 1)//2
    res['F_time_degree'] = Kc
    # wall traces: psi(s=1) and psi_xi = -lam psi_s(1): T_n(1) = 1, T_n'(1) = n^2  (exact)
    n = np.arange(psi.shape[0]).astype(object).reshape(-1, 1, 1)
    tr = lambda A, w: CF((A.re*w).sum(axis=0, keepdims=True), (A.im*w).sum(axis=0, keepdims=True), A.e)
    res['wall'] = dict(psi=tr(psi, 1 + 0*n).l1(), psi_s=tr(psi, n*n).l1()*lamup)
    res['t_norms'] = time.time() - t0
    if noise:
        rng = np.random.default_rng(7); u = 2.0**-53
        out_n = {}
        for model in ('white', 'relative'):
            def pert(A):
                mx = A.maxabs_coef()
                def one(v):
                    if model == 'white': return int(rng.choice([-1, 1])*round(u*mx*2.0**A.e))
                    return int(rng.choice([-1, 1])*round(u*abs(int(v))))
                f = np.vectorize(one, otypes=[object])
                return CF(f(A.re), f(A.im), A.e)
            dpsi, dom = pert(psi), pert(om)
            Lg, _ = lam_combine({2: R.X(dpsi), 0: R.Y(dpsi) + R.ThE3*dom}, lam)
            Lf, _ = lam_combine(R.F_lin(psi, om, dpsi, dom, Re, Om), lam)
            dn = max(dpsi.maxabs_coef(), dom.maxabs_coef())
            gc, gt = Lg.band(N, (Np - 1)//2, K); fc, ft = Lf.band(N, (Np - 1)//2, K)
            lam_ = 2/math.log(100)
            out_n[model] = dict(delta_maxcoef=dn,
                                dom_sup=dom.sup(), grad_s_dom_sup=lam_*dom.ds().sup(), dphi_dom_sup=dom.P().sup(),
                                LG_core_l2=math.sqrt(l2sq_ds_dphi(gc)), LG_tail_l2=math.sqrt(l2sq_ds_dphi(gt)),
                                LF_core_l2=math.sqrt(l2sq_ds_dphi(fc)), LF_tail_l2=math.sqrt(l2sq_ds_dphi(ft)),
                                LF_tail_sup=ft.sup(),
                                LF_tail_phys_IND=l2_phys_quad(ft, Re=Re), LF_core_phys_IND=l2_phys_quad(fc, Re=Re),
                                LG_tail_phys_IND=l2_phys_quad(gt),
                                LF_phys_split_IND=phys_split_IND(Lf, N, (Np - 1)//2, K, Re=Re),
                                LG_phys_split_IND=phys_split_IND(Lg, N, (Np - 1)//2, K))
        res['noise'] = out_n
    res['t_total'] = time.time() - t0
    if out:
        json.dump(res, open(out, 'w'), indent=1, default=float)
    return res

# ----------------------------------------------------------------------------------------------- self-test
def _rand_int(shape, bits, rng):
    return np.vectorize(lambda _: int(rng.integers(-(1 << bits), 1 << bits)), otypes=[object])(np.zeros(shape))

def selftest():
    assert flint is not None, "python-flint required"
    rng = np.random.default_rng(1); t0 = time.time()
    p, M, K, Q = 5, 3, 2, 40
    sh = (p + 1, 2*M + 1, 2*K + 1)
    Ar, Ai, Br, Bi = (_rand_int(sh, Q, rng) for _ in range(4))
    Cr, Ci = product_cheb_fourier(Ar, Ai, Br, Bi)
    # float reference: evaluate both factors and the product on a grid, compare
    def ev(Rr, Ri, xi, th, tau, s):
        n = np.arange(Rr.shape[0]); m = np.arange(-(Rr.shape[1]//2), Rr.shape[1]//2 + 1); k = np.arange(-(Rr.shape[2]//2), Rr.shape[2]//2 + 1)
        T = np.cos(n*np.arccos(xi)); E = np.exp(1j*m*th); F = np.exp(1j*k*tau)
        R = Rr.astype(float) + 1j*Ri.astype(float)
        return np.einsum('n,m,k,nmk->', T, E, F, R)*2.0**(-s)
    err = 0.0
    for _ in range(20):
        xi, th, tau = rng.uniform(-1, 1), rng.uniform(0, 2*np.pi), rng.uniform(0, 2*np.pi)
        lhs = ev(Cr, Ci, xi, th, tau, 2*Q)/4.0
        rhs = ev(Ar, Ai, xi, th, tau, Q)*ev(Br, Bi, xi, th, tau, Q)
        err = max(err, abs(lhs - rhs)/max(abs(rhs), 1))
    print("exact product vs float evaluation: rel err %.2e (float-limited)  shape out %s" % (err, Cr.shape))
    assert err < 1e-10
    # derivative and xi-multiplication vs numpy.chebyshev
    a = np.array([int(v) for v in rng.integers(-1000, 1000, 9)], dtype=object).reshape(9, 1, 1)
    d = cheb_dxi_x2(a)[:, 0, 0].astype(float)/2
    assert np.allclose(d[:-1], np.polynomial.chebyshev.chebder(a[:, 0, 0].astype(float)))
    x = cheb_mulxi_x2(a)[:, 0, 0].astype(float)/2
    assert np.allclose(x, np.polynomial.chebyshev.chebmulx(a[:, 0, 0].astype(float)))
    # sup bound >= true sup
    C = _rand_int((4, 5, 3), 20, rng); b = sup_bound_tensor(C, 20)
    xs = np.cos(np.linspace(0, np.pi, 400)); ths = np.linspace(0, 2*np.pi, 101); tas = np.linspace(0, 2*np.pi, 41)
    n = np.arange(4); m = np.arange(-2, 3); k = np.arange(-1, 2)
    V = np.einsum('rn,tm,sk,nmk->rts', np.cos(np.outer(np.arccos(xs), n)), np.exp(1j*np.outer(ths, m)),
                  np.exp(1j*np.outer(tas, k)), C.astype(float)*2.0**-20)
    assert np.abs(V.real).max() <= b, (np.abs(V.real).max(), b)
    print("sup bound %.4f >= dense max %.4f" % (b, np.abs(V.real).max()))
    # ---- v2 regression tests for the referee's three rigor bugs (76 section 1) + latent B4
    # B1: EZ constant for nr Lobatto points is sec(pi d/(2(nr-1))); v1's sec(pi d/(2 nr)) is strictly smaller
    for d_, nr_ in ((3, 5), (10, 23), (48, 99)):
        assert abs(ehlich_zeller(d_, nr_) - 1/math.cos(math.pi*d_/(2*(nr_ - 1)))) < 1e-15
        assert ehlich_zeller(d_, nr_) > 1/math.cos(math.pi*d_/(2*nr_))
    try:
        ehlich_zeller(4, 5); raise RuntimeError("B1: deg = nodes-1 must be rejected")
    except AssertionError:
        pass
    # B2: non-Hermitian coefficients: P = i (constant) has sup 1, but |Re P| = 0 (v1 returned ~0)
    Z = np.zeros((2, 3, 3), dtype=object); Z[:] = 0; I_ = Z.copy(); I_[0, 1, 1] = 1 << 20
    b2 = sup_bound_tensor(Z, 20, Ci=I_); assert b2 >= 1.0, b2
    Z2 = Z.copy(); Z2[1, 2, 1] = 3 << 20            # 3 T_1(x) e^{i th}: complex, sup 3
    assert sup_bound_tensor(Z2, 20) >= 3.0
    # B3: basis tables within BASIS_ERR of exact (arb) at large n, where v1's cos(n arccos x) drifts by ~n u
    Tb = _basis_cheb_lobatto(400, 803)
    flint.ctx.prec = 200
    for (j, n_) in ((1, 399), (400, 397), (801, 250)):
        ex = flint.arb(flint.fmpq(n_*j, 802)).cos_pi()
        assert abs(float(ex.mid()) - Tb[j, n_]) <= BASIS_ERR
    flint.ctx.prec = 53
    Cb = _rand_int((30, 41, 9), 30, rng); N_ = 30*41*9
    l1v = float(sum(abs(int(v)) for v in Cb.ravel()))*2.0**-30
    assert gamma(N_) > U_DBL*(math.log2(N_) + 3), "v1 term is below gamma_N for this size"
    b3 = sup_bound_tensor(Cb, 30)
    assert b3 <= 1.01*ehlich_zeller(29, 61)*trig_factor(20, 83)*trig_factor(4, 19)*l1v   # sanity: never above the l1 bound x fac
    # B4 (latent): product of unequal Chebyshev degrees
    A1r, A1i = _rand_int((3, 3, 1), 20, rng), _rand_int((3, 3, 1), 20, rng)
    B1r, B1i = _rand_int((7, 1, 3), 20, rng), _rand_int((7, 1, 3), 20, rng)
    Pr, Pi = product_cheb_fourier(A1r, A1i, B1r, B1i)
    assert Pr.shape == (9, 3, 3)
    for _ in range(5):
        xi, th, tau = rng.uniform(-1, 1), rng.uniform(0, 2*np.pi), rng.uniform(0, 2*np.pi)
        lhs = ev(Pr, Pi, xi, th, tau, 40)/4.0; rhs = ev(A1r, A1i, xi, th, tau, 20)*ev(B1r, B1i, xi, th, tau, 20)
        assert abs(lhs - rhs) <= 1e-10*max(1, abs(rhs)), (lhs, rhs)
    print("v2 bug tests B1 (EZ nodes), B2 (|V|), B3 (gamma_N + arb basis), B4 (unequal degrees): OK")
    # ---- v2 field algebra: exp model and cleared rows vs an independent pointwise evaluation (small random fields)
    E, eta = exp_model()
    cE = E.to_complex()[:, 0, 0].real
    for sv in (-1.0, -0.3, 0.5, 1.0):
        assert abs(np.polynomial.chebyshev.chebval(sv, cE) - math.exp(math.log(100)*(1 - sv))) < 1e-10*100**(1 - sv) + eta
    R = Rows()
    def rnd_field(n, M, K, decay):
        re = np.zeros((n + 1, 2*M + 1, 2*K + 1), dtype=object); im = re.copy(); re[:] = 0; im[:] = 0
        for a_ in range(n + 1):
            for m_ in range(-M, M + 1):
                for k_ in range(-K, K + 1):
                    if (k_ > 0) or (k_ == 0 and m_ >= 0):
                        sc = int(2**30*decay**(a_ + abs(m_) + abs(k_)))
                        r_, i_ = int(rng.integers(-sc, sc + 1)), (int(rng.integers(-sc, sc + 1)) if (k_ or m_) else 0)
                        re[a_, m_ + M, k_ + K] = r_; im[a_, m_ + M, k_ + K] = i_
                        re[a_, -m_ + M, -k_ + K] = r_; im[a_, -m_ + M, -k_ + K] = -i_
        return CF(re, im, 30)
    ps_, om_ = rnd_field(6, 3, 1, 0.5), rnd_field(6, 3, 1, 0.5)
    vp = validate_pointwise(R, ps_, om_, 65.0, 0.4375)
    print("cleared rows vs pointwise continuum operators: rel %.1e (G), %.1e (F)" % (vp['G'], vp['F']))
    assert vp['G'] < 1e-9 and vp['F'] < 1e-9
    # linearisation: F(x+d) - F(x) - B(d,d) == F_lin(x; d)  exactly (integers)
    d1, d2 = rnd_field(4, 2, 1, 0.5), rnd_field(4, 2, 1, 0.5)
    lamt = (lam_model()[0], 200, 0.0, 0.0)
    f_ = lambda p_, o_: lam_combine(R.F(p_, o_, 65.0, 0.4375), lamt)[0]
    bil = lam_combine({1: R.adv(d1, d2)*(65, 0)}, lamt)[0]
    diff = f_(ps_ + d1, om_ + d2) - f_(ps_, om_) - bil - lam_combine(R.F_lin(ps_, om_, d1, d2, 65.0, 0.4375), lamt)[0]
    assert all(int(v) == 0 for v in diff.re.ravel()) and all(int(v) == 0 for v in diff.im.ravel())
    print("exact linearisation identity F(x+d)-F(x)-B(d,d) = L_x d: 0 exactly")
    G = gram_r_element(4, 0.25, 1.25)
    print("Gram[0][0] = %s (expect a*c*2 = 0.625)" % G[0][0])
    assert G[0][0] == 0.625
    print("selftest OK (%.1f s)" % (time.time() - t0))

def run(path, Q=110, out='defect.json'):
    raise NotImplementedError("TODO-1..6: see 65_DEFECT.md sections 2-4 (pod run)")

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'selftest': selftest()
    elif len(sys.argv) > 2 and sys.argv[1] == 'run': run(sys.argv[2])
    elif len(sys.argv) > 2 and sys.argv[1] == 'sandbox':
        a = sys.argv[2:]
        N, Np, K = (int(a[1]), int(a[2]), int(a[3])) if len(a) >= 4 else (24, 25, 2)
        r = sandbox(a[0], N, Np, K, out=(a[4] if len(a) >= 5 else 'sandbox_defect.json'))
        print(json.dumps(r, indent=1, default=float))
    else: print(__doc__)
