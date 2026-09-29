"""spec_residual.py -- C1a: EXACT coefficient-space continuum residual of the time-periodic vorticity-streamfunction
system on the wake-mapped spectral representation, with a RIGOROUS upper bound on the weighted sup norm.

Representation (same layout as spec2_residual.py):
  f(xi,phi,tau) = sum_{k=-K..K} sum_{j<J} sum_{m=-M..M} C[k+K, j, m+M] e^{i k tau} T_j(s) e^{i m phi},
  s = 2 xi/L - 1 in [-1,1], xi = ln r, L := fl(ln Rn) (definition: the outer radius is e^L), tau = Om t.
  Map theta = phi - a(xi) sin phi, a = 1 - delta, delta := DYADIC Chebyshev polynomial in s (degree 4) that
  is spec_core.DCHEB (deg 4, fit of 0.25 e^{-0.3 xi}). delta is a DEFINITION (exact polynomial), so the metric is exactly polynomial.
Equations (spec_core / spec2 conventions; psi = TOTAL streamfunction, nu = 2/Re, Th = 1 - a cos phi):
  G    = r^2 (Lap psi + om)        = Dxi^2 psi + Dth^2 psi + e^{2xi} om
  Fom  = nu Lap om - J(psi,om)/r^2 - Om d_tau om
Evaluation device (never a change of the NK map): with lam = 2/L, J_s = psi_phi om_s - psi_s om_phi,
  Th^3 (Dxi^2 + Dth^2) f = lam^2 P2 f + P0 f,
     P2 f = Th^3 f_ss + 2 Th^2 a_s S f_sp + Th a_s^2 S^2 f_pp + (Th^2 a_ss S + 2 Th a_s^2 S C - a a_s^2 S^3) f_p
     P0 f = Th f_pp - a S f_p                         (S = sin phi, C = cos phi)
  HF := Re L^2 Th^3 e^{2xi} Fom = 8 P2 om + 2 L^2 P0 om - 2 Re L Th^2 J_s - Re L^2 Om E Th^3 om_tau
  HG := L^2 Th^3 G              = 4 P2 psi + L^2 P0 psi + L^2 E Th^3 om
  E = dyadic truncated Chebyshev series of e^{2xi} = e^L e^{Ls}; ||e^{2xi} - E||_Wiener <= rE (Bessel-I bound).
  With x-bar coefficients, Re, Om, L all dyadic (floats ARE dyadic), HF and HG are computed EXACTLY (python-flint
  integer polynomial products via Kronecker substitution; Chebyshev products via the Laurent form). No rounding,
  no aliasing, no truncation: the only non-exact item is the E remainder rE (~1e-30).
Rigorous bound: Fom = e^{-2xi} Th^{-3} HF/(Re L^2),  Lap psi + om = e^{-2xi} Th^{-3} HG / L^2.
  For each harmonic k and each cell of a partition of s = cos(vartheta) (uniform in vartheta):
   * phi-coefficients of HF_k on the cell: centre value + (dvartheta/2) sum_j j|c_jm| + rounding radius (discs);
   * Th^{-1} = (1-a^2)^{-1/2}(1 + 2 sum rho^m cos m phi), rho = (1-sqrt(1-a^2))/a: positive coefficients, monotone
     in a -> interval coefficients over the cell's a-range; closed-form tail 3(1-a)^{-2} * tail(Th^{-1});
   * weight W^p = (1+r)^{p/2} (1+r-r cos theta)^{p/2}, cos theta by Jacobi-Anger, J_n(a) at the cell midpoint
     +- |a-range|/2 (|J_n'| <= 1), remainder sum_{n>NJ} |J_n(a)| <= 2 sum (a/2)^n/n!;
   * midpoint-radius (disc) convolutions with explicit gamma_n rounding radii; sup_phi <= Wiener sum.
  => sup_{cell,phi} W^p |F_k| <= bound_k[cell]; the result is max over cells, per k.
Also returned: wall rows psi(-1), psi_xi(-1) EXACT (Wiener sup in phi); outer DtN rows, drag and amplitude rows are
  evaluated in FLOATS through spec_core.Spec.resid on its collocation grid (NOT rigorous -- see C_C1a.md).
"""
import math
import numpy as np
import mpmath as mp
import flint

U = 2.0**-53
BITS = 96          # dyadic resolution for constants that are not already floats (E coefficients)


# ----------------------------------------------------------------------------------------------------------- dyadic
class DA:
    """Exact dyadic complex array (re + i im) * 2^e, re/im object arrays of python ints, shape (2K+1, J, 2M+1)."""
    __slots__ = ('re', 'im', 'e')

    def __init__(self, re, im, e):
        self.re, self.im, self.e = re, im, int(e)

    @property
    def shape(self): return self.re.shape

    @staticmethod
    def from_float(C):
        """EXACT conversion of a float/complex array (every float is dyadic)."""
        C = np.asarray(C, complex)
        if C.ndim == 0: C = C.reshape(1, 1, 1)
        emin = 0
        for v in (C.real.ravel(), C.imag.ravel()):
            nz = v[v != 0]
            if nz.size:
                emin = min(emin, int(np.min(np.frexp(nz)[1])) - 53)
        sc = 2.0**(-emin)
        def conv(x):
            y = np.empty(x.shape, object)
            yf = x.ravel()
            y.ravel()[:] = [int(t) for t in (np.ldexp(yf, -emin))]   # exact: ldexp by power of 2, integral
            return y
        re, im = conv(C.real), conv(C.imag)
        return DA(re, im, emin)

    @staticmethod
    def from_mpf_real(vals, bits=BITS):
        """Round real mpf vector (Chebyshev coefficients, shape (J,)) to dyadic 2^-bits; returns DA and max error."""
        re = np.empty((1, len(vals), 1), object); im = np.empty_like(re)
        err = mp.mpf(0)
        for j, v in enumerate(vals):
            n = int(mp.nint(v*mp.mpf(2)**bits)); re[0, j, 0] = n; im[0, j, 0] = 0
            err += abs(v - mp.mpf(n)/mp.mpf(2)**bits)
        return DA(re, im, -bits), err

    def to_complex(self):
        f = lambda A: np.array([_ldexp_int(x, self.e) for x in A.ravel()], float).reshape(A.shape)
        return f(self.re) + 1j*f(self.im)

    def wiener_upper_k(self):
        """per-k upper bound of sum_{j,m} |c| (float, rounded up)."""
        out = []
        for q in range(self.shape[0]):
            s = sum(abs(int(x)) for x in self.re[q].ravel()) + sum(abs(int(x)) for x in self.im[q].ravel())
            out.append(_ldexp_int(s, self.e)*(1 + 4*U))   # |re|+|im| >= |c|
        return np.array(out)


def _ldexp_int(n, e):
    """float(n * 2^e), correctly rounded up to 1 ulp (python int->float is correctly rounded)."""
    n = int(n)
    if n == 0: return 0.0
    b = n.bit_length()
    if b > 1000:
        sh = b - 900; return math.ldexp(float(n >> sh), e + sh)
    return math.ldexp(float(n), e)


def _pad_to(A, K, J, M):
    k0, j0, m0 = A.shape; Ka, Ma = (k0-1)//2, (m0-1)//2
    out = np.zeros((2*K+1, J, 2*M+1), object)
    out[:] = 0
    out[K-Ka:K+Ka+1, :j0, M-Ma:M+Ma+1] = A
    return out


def add(a, b, sa=1, sb=1):
    """sa*a + sb*b (sa, sb python ints)."""
    e = min(a.e, b.e)
    K = max(a.shape[0], b.shape[0])//2; J = max(a.shape[1], b.shape[1]); M = max(a.shape[2], b.shape[2])//2
    fa, fb = 1 << (a.e - e), 1 << (b.e - e)
    re = _pad_to(a.re, K, J, M)*(sa*fa) + _pad_to(b.re, K, J, M)*(sb*fb)
    im = _pad_to(a.im, K, J, M)*(sa*fa) + _pad_to(b.im, K, J, M)*(sb*fb)
    return DA(re, im, e)


def lincomb(terms):
    out = terms[0][1] if terms[0][0] == 1 else add(terms[0][1], terms[0][1], terms[0][0], 0)
    for c, t in terms[1:]:
        out = add(out, t, 1, c)
    return out


def _laurent(A):
    """Chebyshev -> 2x Laurent along axis 1: [c_{J-1}..c_1, 2c_0, c_1..c_{J-1}] (value = that * 2^(e-1))."""
    J = A.shape[1]
    L = np.zeros((A.shape[0], 2*J-1, A.shape[2]), object)
    L[:] = 0
    L[:, J-1, :] = 2*A[:, 0, :]
    for j in range(1, J):
        L[:, J-1+j, :] = A[:, j, :]; L[:, J-1-j, :] = A[:, j, :]
    return L


def _kron_mul(A, B):
    """exact 3-d convolution of int object arrays via fmpz_poly (Kronecker substitution)."""
    Sk, Sn, Sm = (A.shape[0]+B.shape[0]-1, A.shape[1]+B.shape[1]-1, A.shape[2]+B.shape[2]-1)

    def pack(X):
        i, j, l = np.indices(X.shape)
        idx = (i*Sn + j)*Sm + l
        flat = [0]*(int(idx.max())+1)
        for p, v in zip(idx.ravel().tolist(), X.ravel().tolist()):
            flat[p] = int(v)
        return flint.fmpz_poly(flat)
    return pack, (Sk, Sn, Sm)


def _unpack(P, shape):
    n = shape[0]*shape[1]*shape[2]
    c = [int(x) for x in P.coeffs()]
    c += [0]*(n - len(c))
    out = np.empty(n, object); out[:] = c
    return out.reshape(shape)


def mul(a, b):
    """exact product of two DA (Chebyshev in axis 1 via Laurent; Fourier axes plain convolution)."""
    La_r, La_i, Lb_r, Lb_i = _laurent(a.re), _laurent(a.im), _laurent(b.re), _laurent(b.im)
    pack, shp = _kron_mul(La_r, Lb_r)
    ar, ai, br, bi = pack(La_r), pack(La_i), pack(Lb_r), pack(Lb_i)
    P1 = ar*br; P2 = ai*bi; P3 = (ar+ai)*(br+bi)
    Re_ = _unpack(P1 - P2, shp); Im_ = _unpack(P3 - P1 - P2, shp)
    Jc = (shp[1]+1)//2
    def back(X):
        Y = np.zeros((shp[0], Jc, shp[2]), object); Y[:] = 0
        Y[:, 0, :] = X[:, Jc-1, :]
        for j in range(1, Jc):
            Y[:, j, :] = X[:, Jc-1+j, :] + X[:, Jc-1-j, :]
        return Y
    return DA(back(Re_), back(Im_), a.e + b.e - 2)


def dphi(a):
    M = (a.shape[2]-1)//2; m = np.arange(-M, M+1)[None, None, :].astype(object)
    return DA(-m*a.im, m*a.re, a.e)


def dtau(a):
    K = (a.shape[0]-1)//2; k = np.arange(-K, K+1)[:, None, None].astype(object)
    return DA(-k*a.im, k*a.re, a.e)


def ds(a):
    """exact Chebyshev derivative d/ds (stored as 2c' with exponent e-1)."""
    def d(X):
        J = X.shape[1]; g = np.zeros_like(X); g[:] = 0
        for j in range(J-1, 0, -1):
            g[:, j-1, :] = (g[:, j+1, :] if j+1 < J else 0) + 2*j*X[:, j, :]
        out = 2*g; out[:, 0, :] = g[:, 0, :]
        return out[:, :max(J-1, 1), :] if J > 1 else out*0
    return DA(d(a.re), d(a.im), a.e - 1)


def scalar(v):
    return DA.from_float(np.array([[[complex(v)]]]))


# ----------------------------------------------------------------------------------------------------------- setup
def delta_poly(L, ND=4):
    """dyadic Chebyshev coefficients (in s) of THE delta polynomial = spec_core.DCHEB (round 2: deg-4 fit of
    0.25 e^{-0.3 xi}, C3). One definition for spec_core / spec_ops / spec_newton / spec_tail / this file."""
    import spec_core
    assert abs(L - spec_core.LDEF) < 1e-14, "DCHEB is defined for Rn = 100 only"
    return spec_core.DCHEB.copy()


class Metric:
    def __init__(self, Rn=100.0, ND=4, NE=None):
        self.L = float(np.log(Rn)); L = self.L
        self.dcoef = delta_poly(L, ND)
        acoef = -self.dcoef.copy(); acoef[0] += 1.0
        self.acoef = acoef
        a = DA.from_float(acoef.reshape(1, -1, 1))
        C = DA.from_float(np.array([[[0.5, 0.0, 0.5]]]))
        S = DA.from_float(np.array([[[0.5j, 0.0, -0.5j]]]))
        one = scalar(1.0)
        Th = add(one, mul(a, C), 1, -1)
        Th2 = mul(Th, Th); Th3 = mul(Th2, Th)
        as_ = ds(a); ass = ds(as_); as2 = mul(as_, as_)
        S2 = mul(S, S); S3 = mul(S2, S)
        self.a, self.C, self.S, self.Th, self.Th2, self.Th3 = a, C, S, Th, Th2, Th3
        self.m_ss = Th3
        self.m_sp = add(mul(mul(Th2, as_), S), mul(mul(Th2, as_), S), 1, 1)
        self.m_pp2 = mul(mul(Th, as2), S2)
        self.m_p2 = lincomb([(1, mul(mul(Th2, ass), S)), (2, mul(mul(mul(Th, as2), S), C)),
                             (-1, mul(mul(a, as2), S3))])
        self.m_pp0 = Th
        self.m_p0 = mul(a, S)
        self.Lsc = scalar(L); self.L2 = mul(self.Lsc, self.Lsc)
        # E = e^{2 xi} = e^L e^{L s} = e^L (I0(L) + 2 sum I_n(L) T_n(s))
        mp.mp.prec = 200
        Lm = mp.mpf(L); eL = mp.e**Lm
        NE = NE or 60
        vals = [eL*mp.besseli(0, Lm)] + [2*eL*mp.besseli(n, Lm) for n in range(1, NE+1)]
        self.E, err = DA.from_mpf_real(vals)
        tail = mp.mpf(0)
        for n in range(NE+1, NE+200):
            tail += 2*eL*(Lm/2)**n/mp.factorial(n)*mp.e**(Lm**2/4)
        tail += mp.mpf(10)**-200
        self.rE = float(err + tail)*(1+1e-10) + 1e-300
        # float copies for evaluation
        self.acoef_f = acoef

    def a_eval(self, s):
        from numpy.polynomial import chebyshev as Ch
        return Ch.chebval(s, self.acoef)

    def afun_xi(self, xi):
        """a, a', a'' as functions of xi (for the independent spec2 evaluator)."""
        from numpy.polynomial import chebyshev as Ch
        s = 2*np.asarray(xi)/self.L - 1; lam = 2/self.L
        c1 = Ch.chebder(self.acoef); c2 = Ch.chebder(self.acoef, 2)
        return Ch.chebval(s, self.acoef), lam*Ch.chebval(s, c1), lam**2*Ch.chebval(s, c2)


def conj_ops(PhiC):
    """PHASE CONJUGATION (PHASE_CONJ.md): conjugated partials D_s = d_s - Phi_s d_tau, D_p = d_phi - Phi_phi d_tau.
    PhiC = spec_core.phi_coeffs() (float = dyadic DEFINITION, shape (J, 2M+1)). D_s, D_p commute and obey Leibniz,
    so every chain-rule identity used below (P2, P0, J_s) holds verbatim with d_s -> D_s, d_phi -> D_p. EXACT."""
    if PhiC is None:
        return ds, dphi
    Ph = DA.from_float(np.asarray(PhiC, complex).reshape(1, *PhiC.shape))
    Phs, Php = ds(Ph), dphi(Ph)
    return (lambda f: add(ds(f), mul(Phs, dtau(f)), 1, -1)), (lambda f: add(dphi(f), mul(Php, dtau(f)), 1, -1))


def exact_residual(G: Metric, Cpsi, Com, Om, Re, PhiC=None):
    """Exact dyadic arrays HF, HG (see module doc) + per-k E-remainder Wiener radii for HF and HG.
    PhiC given: the CONJUGATED (retarded-time) system, exactly."""
    psi = DA.from_float(Cpsi); om = DA.from_float(Com)
    Om_ = scalar(Om); Re_ = scalar(Re)
    Ds, Dp = conj_ops(PhiC)

    def P2(f):
        fs = Ds(f); fp = Dp(f)
        return lincomb([(1, mul(G.m_ss, Ds(fs))), (1, mul(G.m_sp, Dp(fs))),
                        (1, mul(G.m_pp2, Dp(fp))), (1, mul(G.m_p2, fp))])

    def P0(f):
        fp = Dp(f)
        return add(mul(G.m_pp0, Dp(fp)), mul(G.m_p0, fp), 1, -1)
    Js = add(mul(Dp(psi), Ds(om)), mul(Ds(psi), Dp(om)), 1, -1)
    Th3omt = mul(G.Th3, dtau(om)); Th3om = mul(G.Th3, om)
    ReL = mul(Re_, G.Lsc); ReL2 = mul(ReL, G.Lsc)
    HF = lincomb([(8, P2(om)), (2, mul(G.L2, P0(om))), (-2, mul(mul(ReL, G.Th2), Js)),
                  (-1, mul(mul(mul(ReL2, Om_), G.E), Th3omt))])
    HG = lincomb([(4, P2(psi)), (1, mul(G.L2, P0(psi))), (1, mul(mul(G.L2, G.E), Th3om))])
    L2f = G.L*G.L*(1+4*U)
    rF = abs(Re)*L2f*abs(Om)*G.rE*Th3omt.wiener_upper_k()*(1+8*U)
    rG = L2f*G.rE*Th3om.wiener_upper_k()*(1+8*U)
    rF = np.pad(rF, ((HF.shape[0]-len(rF))//2,)); rG = np.pad(rG, ((HG.shape[0]-len(rG))//2,))
    return HF, HG, rF, rG, psi, om


# ----------------------------------------------------------------------------------------------------------- bounds
def _thinv_coeffs(a, Mg):
    """float upper/lower-safe Fourier coefficients g_m, |m|<=Mg, of 1/(1-a cos phi) at a (mpmath)."""
    a = mp.mpf(a); sq = mp.sqrt(1-a*a); rho = (1-sq)/a; c = 1/sq
    g = [float(c*rho**abs(m)) for m in range(-Mg, Mg+1)]
    tail = 2*c*rho**(Mg+1)/(1-rho)
    return np.array(g), float(tail), float(rho)


def _conv_disc(c1, r1, c2, r2):
    """disc (midpoint-radius, complex) convolution with rigorous rounding radius (added at centre index)."""
    c = np.convolve(c1, c2)
    a1, a2 = np.abs(c1), np.abs(c2)
    n = min(len(c1), len(c2))
    rad = np.convolve(a1, r2) + np.convolve(r1, a2) + np.convolve(r1, r2)
    rnd = (n+4)*U*4*a1.sum()*a2.sum()
    rad = rad*(1+(n+8)*4*U)
    rad[len(rad)//2] += rnd
    return c, rad


def _jn(n, a):
    return float(mp.besselj(n, a))


def weighted_sup_bound(G: Metric, H, rad_k, scale, p=4, ncell=256, Mg_max=400, NJ=30, verbose=False):
    """Rigorous sup over (s,phi) of W^p e^{-2xi} Th^{-3} |H_k| / scale, per k.  W^2=(1+r)(1+r-r cos theta).
    H: DA (exact) or complex float array; rad_k: per-k uniform Wiener radius of H (in H units)."""
    Hc = H.to_complex() if isinstance(H, DA) else np.asarray(H)
    nk, J, nm = Hc.shape; M = (nm-1)//2
    Habs = np.abs(Hc)
    rel = 4*U*Habs                                       # int->float conversion (+margin), per coefficient
    j = np.arange(J)
    vt = np.linspace(np.pi, 0, ncell+1)                   # s = cos(vt) from -1 (wall) to 1 (outer)
    L = G.L; aJ = np.abs(G.acoef); ja = np.arange(len(aJ))
    out = np.zeros((nk, ncell))
    for ci in range(ncell):
        t0, t1 = vt[ci], vt[ci+1]; tc = 0.5*(t0+t1); hv = 0.5*abs(t0-t1)
        s_lo, s_hi = math.cos(t0)-1e-15, math.cos(t1)+1e-15
        s_lo = max(s_lo, -1.0); s_hi = min(s_hi, 1.0)
        xi_lo, xi_hi = L*(s_lo+1)/2, L*(s_hi+1)/2
        r_lo, r_hi = math.exp(xi_lo)*(1-1e-15), math.exp(xi_hi)*(1+1e-15)
        # a over the cell
        ac = float(np.sum(G.acoef*np.cos(ja*tc)))
        arad = hv*float(np.sum(ja*aJ)) + 1e-15*(1+np.sum(aJ))
        a_lo, a_hi = ac - arad, ac + arad
        assert 0 < a_lo and a_hi < 1
        # Th^{-1} coefficients (positive, increasing in a)
        _, _, rho = _thinv_coeffs(a_hi, 1)
        Mg = int(min(Mg_max, max(20, math.ceil(math.log(1e-18*(1-rho))/math.log(rho)))))
        glo, _, _ = _thinv_coeffs(a_lo, Mg); ghi, thit, _ = _thinv_coeffs(a_hi, Mg)
        glo *= (1-1e-14); ghi *= (1+1e-14)
        T3lo = np.convolve(np.convolve(glo, glo), glo)*(1-1e-13)
        T3hi = np.convolve(np.convolve(ghi, ghi), ghi)*(1+1e-13)
        Tc, Tr = 0.5*(T3lo+T3hi), 0.5*(T3hi-T3lo)
        tau3 = 3*(1/(1-a_hi))**2*thit*(1+1e-12)            # ||Th^{-3} - T^3||_W
        # cos theta coefficients (Jacobi-Anger) at a mid +- arad; frequency m in [-(NJ+1), NJ+1]
        am = mp.mpf(ac); Jv = {n: _jn(n, am) for n in range(-NJ-2, NJ+3)}
        nc = NJ+1; cth = np.zeros(2*nc+1); cr = np.zeros(2*nc+1)
        for m in range(-nc, nc+1):
            v = 0.0
            if abs(1-m) <= NJ: v += 0.5*Jv[1-m]
            if abs(1+m) <= NJ: v += 0.5*Jv[1+m]
            cth[m+nc] = v; cr[m+nc] = arad + 1e-16
        jrem = 2*float(sum((mp.mpf(a_hi)/2)**n/mp.factorial(n) for n in range(NJ+1, NJ+40)))
        cr[nc] += jrem
        # W2' = 1 + r(1 - c0) , -r c_m   with r in [r_lo, r_hi]
        rm, rr = 0.5*(r_lo+r_hi), 0.5*(r_hi-r_lo)
        w2c = -rm*cth; w2r = rm*cr + rr*(np.abs(cth)+cr)
        w2c[nc] += 1 + rm; w2r[nc] += rr
        w2r += 4*U*np.abs(w2c)
        Vc, Vr = w2c.astype(complex), w2r
        for _ in range(p//2 - 1):
            Vc, Vr = _conv_disc(Vc, Vr, w2c.astype(complex), w2r)
        # scalar prefactor over the cell: (1+r)^{p/2} e^{-2xi} / scale
        pref = (1+r_hi)**(p/2)*math.exp(-2*xi_lo)*(1+1e-13)/scale   # safe (overestimates at most e^{2 dxi})
        Tj = np.cos(j*tc)
        Tjerr = (4*j+4)*U
        # values of H_k,m at centre + radius
        cen = np.einsum('kjm,j->km', Hc, Tj)
        radm = np.einsum('kjm,j->km', Habs, hv*j + Tjerr) + np.einsum('kjm->km', rel)
        Vn = np.abs(Vc).sum() + Vr.sum()
        Tn = np.abs(Tc).sum() + Tr.sum()
        for q in range(nk):
            qc, qr = cen[q], radm[q].copy()
            qr[M] += rad_k[q]
            X, Xr = _conv_disc(qc, qr, Tc.astype(complex), Tr)
            Y, Yr = _conv_disc(X, Xr, Vc, Vr)
            Qn = np.abs(qc).sum() + qr.sum()
            tot = np.abs(Y).sum() + Yr.sum() + Vn*tau3*Qn
            out[q, ci] = pref*tot*(1+1e-12)
    return out.max(1), out


def _cells_bound(G, C, rad, scale, p, cap, v0, v1, p0, p1, chunk=20000):
    if len(v0) > chunk:
        parts = [_cells_bound(G, C, rad, scale, p, cap, v0[i:i+chunk], v1[i:i+chunk], p0[i:i+chunk], p1[i:i+chunk])
                 for i in range(0, len(v0), chunk)]
        return np.concatenate([x[0] for x in parts]), np.concatenate([x[1] for x in parts])
    """rigorous bound of sup W^p e^{-2xi} Th^{-3}|Q|/scale on each cell [v0,v1]x[p0,p1] (vectors; s = cos v,
    v0 > v1; each phi-cell inside [0,pi] or [pi,2pi]). Q = sum_jm C_jm T_j(s) e^{imphi} (one harmonic)."""
    J, nm = C.shape; M = (nm-1)//2; j = np.arange(J); m = np.arange(-M, M+1)
    L = G.L; ja = np.arange(len(G.acoef)); aJ = np.abs(G.acoef)
    vc = 0.5*(v0+v1); hv = 0.5*np.abs(v0-v1)*(1+1e-15); pc = 0.5*(p0+p1); hp = 0.5*(p1-p0)*(1+1e-15)
    s_lo = np.maximum(np.cos(v0) - 1e-15, -1.0); s_hi = np.minimum(np.cos(v1) + 1e-15, 1.0)
    xi_lo, xi_hi = L*(s_lo+1)/2*(1-1e-15), L*(s_hi+1)/2*(1+1e-15)
    r_hi = np.exp(xi_hi)*(1+1e-15)
    ac = np.cos(np.outer(vc, ja)) @ G.acoef
    arad = hv*np.sum(ja*aJ) + 1e-15*(1+aJ.sum())
    A = np.stack([ac-arad, ac+arad], 1)[:, :, None]; P = np.stack([p0, p1], 1)[:, None, :]
    assert np.all(A > 0) and np.all(A < 1)
    Thmin = (1 - A*np.cos(P)).min(axis=(1, 2)) - 1e-14
    assert np.all(Thmin > 0)
    thc = P - A*np.sin(P)
    tlo = thc.min(axis=(1, 2)) - 1e-14; thi = thc.max(axis=(1, 2)) + 1e-14
    cmin = np.minimum(np.cos(tlo), np.cos(thi)); cmin = np.where((tlo <= np.pi) & (thi >= np.pi), -1.0, cmin)
    x = r_hi*np.minimum(1 - cmin + 1e-15, 2.0)
    if cap is not None: x = np.minimum(x, cap)          # capped weight What^2 = (1+r)(1+min(r-x1, h)) (ASM_YNORM)
    w = ((1+r_hi)*(1 + x))**(p/2)*np.exp(-2*xi_lo)/Thmin**3*(1+1e-12)/scale
    Ca = np.abs(C)
    W0 = Ca.sum(); Bvv = (Ca*(j**2)[:, None]).sum(); Bpp = (Ca*(m**2)[None, :]).sum()
    Bvp = (Ca*np.outer(j, np.abs(m))).sum(); Bv = (Ca*j[:, None]).sum(); Bp = (Ca*np.abs(m)[None, :]).sum()
    E = np.exp(1j*np.outer(pc, m))
    Tv = np.cos(np.outer(vc, j)); Tdv = -np.sin(np.outer(vc, j))*j
    Q0 = np.sum((Tv @ C)*E, 1); Qv = np.sum((Tdv @ C)*E, 1); Qp = np.sum((Tv @ C)*E*(1j*m), 1)
    n = J*nm + 4*(J+M) + 20
    ferr, ferv, ferp = n*4*U*W0, n*4*U*Bv, n*4*U*Bp
    rem = 0.5*(Bvv*hv**2 + 2*Bvp*hv*hp + Bpp*hp**2)
    bnd = (np.abs(Q0) + ferr + (np.abs(Qv)+ferv)*hv + (np.abs(Qp)+ferp)*hp + rem + 4*U*W0 + rad)*(1+1e-12)
    sc = np.cos(vc); rc = np.exp(L*(sc+1)/2); thc_ = pc - ac*np.sin(pc)
    xc = rc*(1-np.cos(thc_))
    if cap is not None: xc = np.minimum(xc, cap)
    wc = ((1+rc)*(1+xc))**(p/2)*np.exp(-L*(sc+1))/(1-ac*np.cos(pc))**3/scale
    return w*bnd, wc*np.abs(Q0)*(1-1e-10)


def cell_sup_bound(G: Metric, H, rad_k, scale, p=4, ns=256, nph=512, cap=None, bphi=0.95, levels=12, frac=0.5):
    """RIGOROUS sup over (s,phi) of W^p e^{-2xi} Th^{-3}|H_k|/scale per k.  Cell bound (per cell):
    |Q| <= |Q(c)| + |Q_v(c)| h_v + |Q_phi(c)| h_phi + (1/2)(B_vv h_v^2 + 2 B_vp h_v h_phi + B_pp h_phi^2) + float radii,
    s = cos(v), B_* = Wiener sums sum j^2|c|, sum j|m||c|, sum m^2|c| (rigorous 2nd-derivative bounds); weight bounded
    on each cell by monotonicity in (a, phi) on half-circles and in r.  Start grid: ns x nph cells (phi clustered at the
    wake by phi = u - bphi sin u); then `levels` rounds of 2x2 bisection of every cell whose bound exceeds
    frac * current max (branch-and-bound; the max over ALL live cells is returned, so the result stays rigorous).
    Also returns a LOWER bound (max of sampled centre values) for the tightness report."""
    Hc = H.to_complex() if isinstance(H, DA) else np.asarray(H)
    nk = Hc.shape[0]
    assert nph % 2 == 0
    vt = np.linspace(np.pi, 0, ns+1)
    ue = 2*np.pi*np.arange(nph+1)/nph
    pe = ue - bphi*np.sin(ue); pe[0], pe[nph//2], pe[-1] = 0.0, np.pi, 2*np.pi
    V0, P0 = np.meshgrid(vt[:-1], pe[:-1], indexing='ij'); V1, P1 = np.meshgrid(vt[1:], pe[1:], indexing='ij')
    base = [a.ravel() for a in (V0, V1, P0, P1)]
    out = np.zeros(nk); lower = np.zeros(nk)
    for q in range(nk):
        v0, v1, p0, p1 = base
        b, lo = _cells_bound(G, Hc[q], rad_k[q], scale, p, cap, v0, v1, p0, p1)
        low = lo.max()
        for _ in range(levels):
            thr = frac*b.max()
            sel = b > thr
            if sel.sum() > 50000: break
            keep = ~sel
            vm = 0.5*(v0[sel]+v1[sel]); pm = 0.5*(p0[sel]+p1[sel])
            nv0 = np.concatenate([v0[sel], vm, v0[sel], vm]); nv1 = np.concatenate([vm, v1[sel], vm, v1[sel]])
            np0 = np.concatenate([p0[sel], p0[sel], pm, pm]); np1 = np.concatenate([pm, pm, p1[sel], p1[sel]])
            nb, nlo = _cells_bound(G, Hc[q], rad_k[q], scale, p, cap, nv0, nv1, np0, np1)
            low = max(low, nlo.max())
            v0, v1, p0, p1 = (np.concatenate([x[keep], y]) for x, y in ((v0, nv0), (v1, nv1), (p0, np0), (p1, np1)))
            b = np.concatenate([b[keep], nb])
        out[q] = b.max(); lower[q] = low
    return out, lower


def wall_rows(psi: DA, L, PhiC=None):
    """EXACT wall rows: psi(s=-1) and psi_xi(s=-1) = (2/L) D_s psi(-1) (conjugated if PhiC). Per-k Wiener bounds."""
    def at_m1(A):
        J = A.shape[1]; sg = np.array([(-1)**j for j in range(J)], object)
        return (A*sg[None, :, None]).sum(1)
    ps = conj_ops(PhiC)[0](psi)
    out = []
    for X, fac in ((psi, 1.0), (ps, 2/L)):
        re, im = at_m1(X.re), at_m1(X.im)
        b = [(_ldexp_int(sum(abs(int(v)) for v in re[q]) + sum(abs(int(v)) for v in im[q]), X.e))*fac*(1+8*U)
             for q in range(re.shape[0])]
        out.append(np.array(b))
    return out


# ----------------------------------------------------------------------------------------------------------- float evaluation
def eval_field(C, L, s, phi, tau, ds_=0, dp=0):
    from numpy.polynomial import chebyshev as Ch
    nk, J, nm = C.shape; K = (nk-1)//2; M = (nm-1)//2
    I = np.eye(J)
    X = np.stack([Ch.chebval(s, Ch.chebder(I[j], ds_) if ds_ else I[j]) for j in range(J)], 1)
    m = np.arange(-M, M+1); k = np.arange(-K, K+1)
    E = np.exp(1j*np.outer(phi, m))*(1j*m)**dp; T = np.exp(1j*np.outer(tau, k))
    return np.einsum('kjm,aj,bm,ck->abc', C, X, E, T, optimize=True)


def sampled_sup(G: Metric, H, scale, p=4, ns=400, nph=720, k_list=None):
    """NON-rigorous dense-sample sup_{s,phi} W^p e^{-2xi} |H_k|/(Th^3 scale) per k (comparison only)."""
    Hc = H.to_complex() if isinstance(H, DA) else H
    nk = Hc.shape[0]; K = (nk-1)//2
    s = np.cos(np.linspace(np.pi, 0, ns)); ph = np.linspace(0, 2*np.pi, nph, endpoint=False)
    from numpy.polynomial import chebyshev as Ch
    a = Ch.chebval(s, G.acoef)[:, None]; xi = G.L*(s+1)/2; r = np.exp(xi)[:, None]
    th = ph[None, :] - a*np.sin(ph)[None, :]
    Wp = ((1+r)*(1+r-r*np.cos(th)))**(p/2)
    fac = Wp*np.exp(-2*xi)[:, None]/(1-a*np.cos(ph)[None, :])**3/scale
    out = []
    for q in range(nk):
        Ck = Hc[q:q+1]
        v = eval_field(Ck, G.L, s, ph, np.zeros(1))[:, :, 0]
        out.append(np.max(np.abs(v)*fac))
    return np.array(out)


# ----------------------------------------------------------------------------------------------------------- top level
def residual_bound(Cpsi, Com, Om, Re, Rn=100.0, p=4, pG=4, ncell=256, G=None, outer=True, D=0.0,
                   phiref=None, eps=0.0, mode='eps', verbose=True, method='cell', nph=512, cap=None, levels=12,
                   PhiC=None):
    import time
    t0 = time.time()
    G = G or Metric(Rn)
    HF, HG, rF, rG, psi, om = exact_residual(G, Cpsi, Com, Om, Re, PhiC)
    t1 = time.time()
    if method == 'wiener':
        bF, cellF = weighted_sup_bound(G, HF, rF, Re*G.L*G.L*(1-4*U), p=p, ncell=ncell)
        bG, cellG = weighted_sup_bound(G, HG, rG, G.L*G.L*(1-4*U), p=pG, ncell=ncell)
    else:
        bF, cellF = cell_sup_bound(G, HF, rF, Re*G.L*G.L*(1-4*U), p=p, ns=ncell, nph=nph, cap=cap, levels=levels)
        bG, cellG = cell_sup_bound(G, HG, rG, G.L*G.L*(1-4*U), p=pG, ns=ncell, nph=nph, cap=cap, levels=levels)
    wall_psi, wall_psixi = wall_rows(psi, G.L, PhiC)
    res = dict(Y_om_k=bF, Y_psi_k=bG, Y_om=bF.max(), Y_psi=bG.max(), wall_psi_k=wall_psi, wall_psixi_k=wall_psixi,
               rE=G.rE, t_exact=t1-t0, t_bound=time.time()-t1, cellF=cellF, HF=HF, HG=HG)
    if outer:
        res.update(outer_rows_float(G, Cpsi, Com, D, Om, Re, Rn, phiref, eps, mode, conj=PhiC is not None))
    return res


def outer_rows_float(G, Cpsi, Com, D, Om, Re, Rn, phiref=None, eps=0.0, mode='eps', conj=False):
    """NON-rigorous: outer DtN rows + drag/amplitude rows via spec_core.Spec.resid with THIS delta polynomial."""
    import spec_core
    from numpy.polynomial import chebyshev as Ch
    nk, J, nm = Cpsi.shape; K = (nk-1)//2; M = (nm-1)//2
    assert np.array_equal(G.dcoef, spec_core.DCHEB)      # one delta definition (round 2)
    S = spec_core.Spec(max(J-1, 4), 2*M+1, K, Rn=Rn)
    if conj: S.set_conj()
    s = 2*S.xi/S.L - 1
    tau = 2*np.pi*np.arange(S.NT)/S.NT
    ps = np.real(eval_field(Cpsi, G.L, s, S.phi, tau)).transpose(2, 0, 1)
    om = np.real(eval_field(Com, G.L, s, S.phi, tau)).transpose(2, 0, 1)
    if phiref is None: phiref = np.zeros(S.Nx*S.Np, complex)
    x = S.pack(ps, om, D, Om, Re)
    r = S.resid(x, mode=mode, eps=eps, phiref=phiref)
    nf = S.nf; Gr = r[:nf].reshape(S.NT, S.Nx, S.Np); Fr = r[nf:2*nf].reshape(S.NT, S.Nx, S.Np)
    return dict(outer_psi_row=np.abs(Gr[:, -1, :]).max(), outer_om_row=np.abs(Fr[:, -1, :]).max(),
                scalar_rows=r[2*nf:], outer_rigorous=False)


def fixS_defect(C):
    """Fix(S), S:(x1,x2,t)->(x1,-x2,t+T/2), psi and om PSEUDOSCALAR-odd: f -> -f(x1,-x2,t+T/2).
    x2 -> -x2 is phi -> -phi (map odd). Invariance: C[k,j,-m] (-1)^k = -C[k,j,m]."""
    K = (C.shape[0]-1)//2; sg = (-1.0)**np.arange(-K, K+1)
    return np.abs(C[:, :, ::-1]*sg[:, None, None] + C).max()


def from_spec_grid(N, Np, K, x, Rn=100.0):
    """Coefficients (psi, om) from a spec_core.Spec(N,Np,K) grid vector x (CGL in xi with s = -cos(pi i/N),
    uniform phi and tau). Interpolation is exact for the grid function; the result DEFINES x-bar."""
    NT = 2*K+1; nf = NT*(N+1)*Np
    out = []
    for f in (x[:nf], x[nf:2*nf]):
        V = f.reshape(NT, N+1, Np)
        Vh = np.fft.fft(np.fft.fft(V, axis=0)/NT, axis=2)/Np          # (k, i, m) in fft order
        # Chebyshev in s: node i has s_i = -cos(pi i/N) -> T_j(s_i) = (-1)^j cos(pi i j/N); DCT-I
        i = np.arange(N+1); jj = np.arange(N+1)
        w = np.ones(N+1); w[0] = w[-1] = 0.5
        Cm = (2.0/N)*((-1.0)**jj)[:, None]*np.cos(np.pi*np.outer(jj, i)/N)*w[None, :]
        Cm[0] *= 0.5; Cm[-1] *= 0.5
        Cc = np.einsum('ji,kim->kjm', Cm, Vh)
        M = (Np-1)//2
        C = np.zeros((NT, N+1, 2*M+1), complex)
        for kq in range(-K, K+1):
            for m in range(-M, M+1):
                C[kq+K, :, m+M] = Cc[kq % NT, :, m % Np]
        out.append(C)
    D, Om, Re = x[2*nf], x[2*nf+1], x[2*nf+2]
    return out[0], out[1], D, Om, Re


if __name__ == "__main__":
    import sys, time, json
    # usage: python3 spec_residual.py ORBIT.npy N Np K [ncell nph p]
    f, N, Np, K = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    ncell = int(sys.argv[5]) if len(sys.argv) > 5 else 512
    nph = int(sys.argv[6]) if len(sys.argv) > 6 else 2048
    p = int(sys.argv[7]) if len(sys.argv) > 7 else 4
    x = np.load(f)
    Cp, Co, D, Om, Re = from_spec_grid(N, Np, K, x)
    print("Fix(S) defect psi %.2e om %.2e" % (fixS_defect(Cp), fixS_defect(Co)), flush=True)
    t = time.time()
    r = residual_bound(Cp, Co, Om, Re, p=p, pG=p, ncell=ncell, nph=nph, D=D, mode='Re')
    print("RIGOROUS sup W^%d|F_om,k| per k:" % p, r['Y_om_k'])
    print("RIGOROUS sup W^%d|Lap psi+om|_k per k:" % p, r['Y_psi_k'])
    print("RIGOROUS wall rows psi:", r['wall_psi_k'], "psi_xi:", r['wall_psixi_k'])
    print("FLOAT outer rows psi %.3e om %.3e scalar rows" % (r['outer_psi_row'], r['outer_om_row']), r['scalar_rows'])
    print("MAX interior Y_om = %.4e  (target < 5e-6)  time %.0fs" % (r['Y_om'], time.time()-t))
