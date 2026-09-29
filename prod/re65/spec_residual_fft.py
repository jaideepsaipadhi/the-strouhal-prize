"""spec_residual_fft.py -- C1a-FFT: rigorous residual bound for the (conjugated) orbit, with all products done by
FLOAT FFT convolution carrying a proved a-priori rounding bound. Same continuum residual as spec_residual.py (C1a).

Representation: WA = (c, w): c complex float coefficient array (2K+1, J, 2M+1) (Chebyshev in s x Fourier in phi x
Fourier in tau); w[k] >= sum_{j,m} |true - c|[k,j,m] (per-harmonic Wiener/l1 radius). A coefficient error of l1 size
w[k] changes sup_{s,phi} |f_k| by at most w[k], so w feeds spec_residual.cell_sup_bound's rad_k directly.

Rules that keep the l1 bookkeeping valid:
  * d_s is applied ONLY to exact inputs (fields, Phi): the conjugated second derivatives are EXPANDED
      DsDs f = f_ss - 2 Phi_s f_st - Phi_ss f_t + Phi_s^2 f_tt,  DpDs f = f_sp - Phi_s f_pt - Phi_p f_st - Phi_sp f_t
      + Phi_s Phi_p f_tt,  DpDp f = f_pp - 2 Phi_p f_pt - Phi_pp f_t + Phi_p^2 f_tt
    (D_s = d_s - Phi_s d_t, D_p = d_phi - Phi_p d_t, Phi tau-independent: exact identities);
  * d_phi, d_tau multiply coefficients by integers: w scales by max|m| or |k| (per k);
  * products: centres by FFT; radius = convolution-in-k of (W_a w_b + w_a W_b + w_a w_b) [l1 submultiplicative for
    Chebyshev x Fourier] + E_fft (proved below) + back-transform rounding.

FFT error bound (Higham, Accuracy and Stability, Thm 24.2, radix-2 Cooley-Tukey with twiddles of abs error <= mu):
  ||fl(F x) - F x||_2 <= alpha_1 ||F x||_2, alpha_1 = t eta/(1 - t eta), eta = mu + gamma_4 (sqrt2 + mu), t = log2 n.
  Separable 3-d FFT (passes along axes, sizes n_i): alpha = prod(1 + alpha_i) - 1. Own radix-2 DIT implementation
  (fft_ax) with twiddles correctly rounded from mpmath (mu <= 2^-53 * sqrt2 componentwise-modulus).
  Linear convolution c = a*b (zero-padded, n = prod n_i >= full size), computed c^ = fl(F*(fl(fl(Fa) o fl(Fb))))/n:
  with N1 = ||a||_1 ||b||_1 (>= ||a||_2||b||_1, ||a||_1||b||_2, ||a||_2||b||_2), ||Fx||_inf <= ||x||_1, ||Fx||_2 = sqrt(n)||x||_2:
    ||A o B - Fa o Fb||_2 <= (2 alpha sqrt(n) + alpha^2 n) N1,  Q := (sqrt(n) + 2 alpha sqrt(n) + alpha^2 n) N1 >= ||A o B||_2,
    ||E_p||_2 <= sqrt2 gamma_2 Q,  ||P||_2 <= (1 + sqrt2 gamma_2) Q,
    ||c^ - c||_2 <= (1/n)[ sqrt(n) ((2 alpha sqrt(n) + alpha^2 n) N1 + sqrt2 gamma_2 Q) + alpha sqrt(n) (1 + sqrt2 gamma_2) Q ],
    ||c^ - c||_1 <= sqrt(n_out) ||c^ - c||_2   (n_out = number of output coefficients kept).
  Division by n: exact (power of 2).
"""
import math
import numpy as np
import mpmath as mp
import spec_residual as C1

U = 2.0**-53
def gam(k): return k*U/(1 - k*U)


# --------------------------------------------------------------------------------------------- own radix-2 FFT
_TW = {}
def _twiddles(n):
    """e^{-2 pi i j/n}, j < n/2, correctly rounded per component (mpmath 80 digits)."""
    if n not in _TW:
        mp.mp.dps = 40
        w = np.array([complex(mp.cos(-2*mp.pi*j/n), mp.sin(-2*mp.pi*j/n)) for j in range(max(n//2, 1))])
        _TW[n] = w
    return _TW[n]
MU = math.sqrt(2)*U          # |w^ - w| <= sqrt(2) * (1/2 ulp of numbers <= 1) <= sqrt2 * 2^-53


def fft_ax(x, axis, inverse=False):
    """radix-2 decimation-in-time FFT along `axis` (length power of 2), unnormalised; inverse uses conj twiddles."""
    x = np.moveaxis(x, axis, -1); n = x.shape[-1]
    assert n & (n-1) == 0
    t = n.bit_length() - 1
    idx = np.arange(n); rev = np.zeros(n, int)
    for b in range(t):
        rev |= ((idx >> b) & 1) << (t-1-b)
    y = x[..., rev].astype(complex)
    W = _twiddles(n)
    if inverse: W = np.conj(W)
    size = 2
    while size <= n:
        half = size//2
        w = W[::n//size][:half]
        y = y.reshape(y.shape[:-1] + (n//size, size))
        a = y[..., :half]; b = w*y[..., half:]
        y = np.concatenate([a + b, a - b], axis=-1).reshape(y.shape[:-2] + (n,))
        size *= 2
    return np.moveaxis(y, -1, axis)


def _alpha(ns):
    eta = MU + gam(4)*(math.sqrt(2) + MU)
    a = 1.0
    for n in ns:
        t = max(n.bit_length() - 1, 0)
        a *= 1 + t*eta/(1 - t*eta)
    return a - 1


def conv3(A, B):
    """linear 3-d convolution by float FFT; returns (centre, l1 error bound)."""
    full = [A.shape[i] + B.shape[i] - 1 for i in range(3)]
    ns = [1 << max(0, (f-1).bit_length()) for f in full]
    Ap = np.zeros(ns, complex); Bp = np.zeros(ns, complex)
    Ap[:A.shape[0], :A.shape[1], :A.shape[2]] = A; Bp[:B.shape[0], :B.shape[1], :B.shape[2]] = B
    for ax in range(3):
        Ap = fft_ax(Ap, ax); Bp = fft_ax(Bp, ax)
    P = Ap*Bp
    for ax in range(3):
        P = fft_ax(P, ax, inverse=True)
    n = ns[0]*ns[1]*ns[2]
    c = (P/n)[:full[0], :full[1], :full[2]]
    al = _alpha(ns); sn = math.sqrt(n); g2 = math.sqrt(2)*gam(2)
    N1 = np.abs(A).sum()*np.abs(B).sum()*(1 + 1e-12)
    Q = (sn + 2*al*sn + al*al*n)*N1
    e2 = (sn*((2*al*sn + al*al*n)*N1 + g2*Q) + al*sn*(1 + g2)*Q)/n
    e1 = math.sqrt(full[0]*full[1]*full[2])*e2*(1 + 1e-10)
    return c, e1


# --------------------------------------------------------------------------------------------- l1-ball arrays
class WA:
    __slots__ = ('c', 'w', 'exact')

    def __init__(self, c, w, exact=False):
        self.c = np.asarray(c, complex); self.w = np.asarray(w, float); self.exact = exact

    @property
    def shape(self): return self.c.shape
    @staticmethod
    def from_float(X):
        X = np.asarray(X, complex)
        if X.ndim == 0: X = X.reshape(1, 1, 1)
        return WA(X, np.zeros(X.shape[0]), exact=True)
    @staticmethod
    def from_DA(D):
        c = D.to_complex()
        return WA(c, (2*U*(np.abs(c.real) + np.abs(c.imag))).reshape(c.shape[0], -1).sum(1) + 1e-300)
    def W(self):
        return np.abs(self.c).reshape(self.shape[0], -1).sum(1)


def _padc(A, K, J, M):
    k0, j0, m0 = A.shape; Ka, Ma = (k0-1)//2, (m0-1)//2
    out = np.zeros((2*K+1, J, 2*M+1), complex); out[K-Ka:K+Ka+1, :j0, M-Ma:M+Ma+1] = A
    return out


def _padw(w, K):
    Ka = (len(w)-1)//2; out = np.zeros(2*K+1); out[K-Ka:K+Ka+1] = w
    return out


def add(a, b, sa=1, sb=1):
    K = max(a.shape[0], b.shape[0])//2; J = max(a.shape[1], b.shape[1]); M = max(a.shape[2], b.shape[2])//2
    ac, bc = _padc(a.c, K, J, M), _padc(b.c, K, J, M)
    c = sa*ac + sb*bc
    rnd = 2*U*(abs(sa)*np.abs(ac) + abs(sb)*np.abs(bc)).reshape(2*K+1, -1).sum(1)
    return WA(c, (abs(sa)*_padw(a.w, K) + abs(sb)*_padw(b.w, K) + rnd)*(1 + 4*U))


def lincomb(terms):
    out = terms[0][1] if terms[0][0] == 1 else add(terms[0][1], terms[0][1], terms[0][0], 0)
    for cf, t in terms[1:]:
        out = add(out, t, 1, cf)
    return out


def dphi(a):
    M = (a.shape[2]-1)//2; m = np.arange(-M, M+1)[None, None, :]
    c = 1j*m*a.c
    return WA(c, (M*a.w + 2*U*np.abs(c).reshape(a.shape[0], -1).sum(1))*(1 + 4*U))


def dtau(a):
    K = (a.shape[0]-1)//2; k = np.arange(-K, K+1)
    c = 1j*k[:, None, None]*a.c
    return WA(c, (np.abs(k)*a.w + 2*U*np.abs(c).reshape(a.shape[0], -1).sum(1))*(1 + 4*U))


def _dmat(J):
    D = np.zeros((max(J-1, 1), J))
    for j in range(1, J):
        for i in range(j-1, -1, -2):
            D[i, j] = j if i == 0 else 2*j
    return D


def ds(a, order=1):
    """Chebyshev d_s (order 1 or 2) of an EXACT input only (integer matrix; explicit rounding l1 bound)."""
    assert a.exact, "d_s may only be applied to exact inputs (errors are not differentiable in l1)"
    J = a.shape[1]
    if J <= order:
        return WA(np.zeros_like(a.c[:, :1]), np.zeros(a.shape[0]))
    D = _dmat(J)
    if order == 2: D = _dmat(J-1) @ D          # integer matrix product: exact (entries << 2^53)
    Da = np.abs(D)
    c = np.einsum('ij,kjm->kim', D, a.c)
    g = gam(J)
    w = 2*g*np.einsum('ij,kjm->kim', Da, np.abs(a.c.real) + np.abs(a.c.imag)).reshape(a.shape[0], -1).sum(1)
    return WA(c, w*(1 + 4*U))


def _laurent(A):
    J = A.shape[1]
    L = np.zeros((A.shape[0], 2*J-1, A.shape[2]), complex)
    L[:, J-1, :] = 2*A[:, 0, :]
    for j in range(1, J):
        L[:, J-1+j, :] = A[:, j, :]; L[:, J-1-j, :] = A[:, j, :]
    return L


def _kconv(u, v):
    """per-k convolution of nonnegative vectors (k indices centred), rounded up."""
    return np.convolve(u, v)*(1 + 2*len(u)*U)


def _direct(S_, B_):
    """linear 3-d convolution, S_ SMALL (loop over its entries), B_ big, with COMPENSATED accumulation
    (Ogita-Rump-Oishi Sum2: cascaded error-free TwoSum on real and imaginary parts separately).
    Per output entry, with terms p_i = fl(s_i b_i) (complex mult: |p_i - s_i b_i| <= sqrt2 gamma_2 |s_i||b_i|):
      |fl(hi + lo) - sum p_i| <= u |sum p_i| + gamma_{P-1}^2 sum |p_i|        (ORO 2005, Prop. 4.5, per part)
    => |out - sum s_i b_i| <= u|out|(1+) + (gamma_P^2 (1+sqrt2 gamma_2) + sqrt2 gamma_2) (|S_| * |B_|)  (x2: re + im).
    Returns (centre, per-k l1 bound)."""
    shp = [S_.shape[i] + B_.shape[i] - 1 for i in range(3)]
    hr = np.zeros(shp); hi_ = np.zeros(shp); lr = np.zeros(shp); li = np.zeros(shp)
    nz = np.argwhere(S_ != 0)
    Br, Bi = B_.real, B_.imag

    def two_sum(a, b):
        s_ = a + b; bb = s_ - a
        return s_, (a - (s_ - bb)) + (b - bb)
    for (i, j, l) in nz:
        sr, si = S_[i, j, l].real, S_[i, j, l].imag
        sl = (slice(i, i+B_.shape[0]), slice(j, j+B_.shape[1]), slice(l, l+B_.shape[2]))
        pr = sr*Br - si*Bi; pi = sr*Bi + si*Br
        hr[sl], e = two_sum(hr[sl], pr); lr[sl] += e
        hi_[sl], e = two_sum(hi_[sl], pi); li[sl] += e
    out = (hr + lr) + 1j*(hi_ + li)
    P = max(len(nz), 1)
    g2 = math.sqrt(2)*gam(2)
    coef = 2*(gam(P)**2*(1 + g2) + g2)
    Sk = np.abs(S_).reshape(S_.shape[0], -1).sum(1); Bk = np.abs(B_).reshape(B_.shape[0], -1).sum(1)
    ek = coef*np.convolve(Sk, Bk) + 2*U*np.abs(out).reshape(shp[0], -1).sum(1)
    return out, ek*(1 + 1e-12)


def _arb_center(A, B):
    """rigorous product of exact (float) Laurent arrays via Arb (only for big x big); returns centre, per-k l1 rad."""
    import flint
    import spec_residual_ball as SB
    old = flint.ctx.prec; flint.ctx.prec = 106
    try:
        Z = np.zeros(A.shape); Zb = np.zeros(B.shape)
        P1 = SB._kron_real(A.real, Z, B.real, Zb); P2 = SB._kron_real(A.imag, Z, B.imag, Zb)
        P3 = SB._kron_real(A.real + A.imag, 2*U*np.abs(A.real + A.imag), B.real + B.imag, 2*U*np.abs(B.real + B.imag))
    finally:
        flint.ctx.prec = old
    re = P1[0] - P2[0]; im = P3[0] - P1[0] - P2[0]
    rad = P1[1] + P2[1] + P3[1] + P1[1] + P2[1] + 3*U*(np.abs(P1[0]) + np.abs(P2[0]) + np.abs(P3[0]))
    return re + 1j*im, rad.reshape(rad.shape[0], -1).sum(1)*(1 + 1e-12)


SMALL = 6000
def mul(a, b):
    if a.shape == (1, 1, 1) or b.shape == (1, 1, 1):          # scalar product: elementwise
        s, f = (a, b) if a.shape == (1, 1, 1) else (b, a)
        sv = s.c[0, 0, 0]; c = sv*f.c
        w = abs(sv)*f.w + s.w[0]*f.W() + s.w[0]*f.w + 2*U*np.abs(c).reshape(f.shape[0], -1).sum(1)
        return WA(c, w*(1 + 4*U))
    La, Lb = _laurent(a.c), _laurent(b.c)
    na, nb = np.count_nonzero(La), np.count_nonzero(Lb)
    if min(na, nb) <= SMALL:
        X, ek = _direct(La, Lb) if na <= nb else _direct(Lb, La)
    else:
        X, ek = _arb_center(La, Lb)
    Jc = (X.shape[1] + 1)//2
    Y = np.zeros((X.shape[0], Jc, X.shape[2]), complex)
    Y[:, 0, :] = X[:, Jc-1, :]
    for j in range(1, Jc):
        Y[:, j, :] = X[:, Jc-1+j, :] + X[:, Jc-1-j, :]
    c = Y/4
    rad = _kconv(a.W(), b.w) + _kconv(a.w, b.W()) + _kconv(a.w, b.w)       # propagated input radii (l1 per k)
    # centre-product rounding ek (l1 per k on the Laurent product; back() does not increase l1; /4 exact)
    rad = rad + ek/4 + 2*U*np.abs(c).reshape(c.shape[0], -1).sum(1)
    return WA(c, rad*(1 + 4*U))


# --------------------------------------------------------------------------------------------- residual
class FMetric:
    def __init__(self, G):
        self.G = G; self.L = G.L; self.rE = G.rE
        for nm in ('m_ss', 'm_sp', 'm_pp2', 'm_p2', 'm_pp0', 'm_p0', 'Th2', 'Th3', 'E', 'Lsc', 'L2'):
            setattr(self, nm, WA.from_DA(getattr(G, nm)))


def _derivs(f, Ph):
    """conjugated first and second partials of an exact field f (see module doc)."""
    fs, fp, ft = ds(f), dphi(f), dtau(f)
    fss = ds(f, 2); fsp = dphi(fs); fpp = dphi(fp); fst = dtau(fs); fpt = dtau(fp); ftt = dtau(ft)
    if Ph is None:
        return dict(Ds=fs, Dp=fp, DsDs=fss, DpDs=fsp, DpDp=fpp)
    Phs, Php, Phss, Phsp, Phpp, Phs2, Php2, Phsp_ = Ph
    Ds = add(fs, mul(Phs, ft), 1, -1); Dp = add(fp, mul(Php, ft), 1, -1)
    DsDs = lincomb([(1, fss), (-2, mul(Phs, fst)), (-1, mul(Phss, ft)), (1, mul(Phs2, ftt))])
    DpDs = lincomb([(1, fsp), (-1, mul(Phs, fpt)), (-1, mul(Php, fst)), (-1, mul(Phsp, ft)), (1, mul(Phsp_, ftt))])
    DpDp = lincomb([(1, fpp), (-2, mul(Php, fpt)), (-1, mul(Phpp, ft)), (1, mul(Php2, ftt))])
    return dict(Ds=Ds, Dp=Dp, DsDs=DsDs, DpDs=DpDs, DpDp=DpDp)


def _phi_parts(PhiC):
    if PhiC is None: return None
    Ph = WA.from_float(np.asarray(PhiC, complex).reshape(1, *PhiC.shape))
    Phs = ds(Ph); Php = dphi(Ph); Phss = ds(Ph, 2)
    Phsp = dphi(Phs); Phpp = dphi(Php)
    return (Phs, Php, Phss, Phsp, Phpp, mul(Phs, Phs), mul(Php, Php), mul(Phs, Php))


def fft_residual(FG, Cpsi, Com, Om, Re, PhiC=None):
    psi = WA.from_float(Cpsi); om = WA.from_float(Com)
    Om_ = WA.from_float(np.array([[[Om]]])); Re_ = WA.from_float(np.array([[[Re]]]))
    Ph = _phi_parts(PhiC)
    dP, dO = _derivs(psi, Ph), _derivs(om, Ph)

    def P2(d):
        return lincomb([(1, mul(FG.m_ss, d['DsDs'])), (1, mul(FG.m_sp, d['DpDs'])),
                        (1, mul(FG.m_pp2, d['DpDp'])), (1, mul(FG.m_p2, d['Dp']))])

    def P0(d):
        return add(mul(FG.m_pp0, d['DpDp']), mul(FG.m_p0, d['Dp']), 1, -1)
    Js = add(mul(dP['Dp'], dO['Ds']), mul(dP['Ds'], dO['Dp']), 1, -1)
    Th3omt = mul(FG.Th3, dtau(om)); Th3om = mul(FG.Th3, om)
    ReL = mul(Re_, FG.Lsc); ReL2 = mul(ReL, FG.Lsc)
    HF = lincomb([(8, P2(dO)), (2, mul(FG.L2, P0(dO))), (-2, mul(mul(ReL, FG.Th2), Js)),
                  (-1, mul(mul(mul(ReL2, Om_), FG.E), Th3omt))])
    HG = lincomb([(4, P2(dP)), (1, mul(FG.L2, P0(dP))), (1, mul(mul(FG.L2, FG.E), Th3om))])
    L2f = FG.L*FG.L*(1+4*U)
    rF = abs(Re)*L2f*abs(Om)*FG.rE*(Th3omt.W() + Th3omt.w)*(1+8*U)
    rG = L2f*FG.rE*(Th3om.W() + Th3om.w)*(1+8*U)
    rF = np.pad(rF, ((HF.shape[0]-len(rF))//2,)); rG = np.pad(rG, ((HG.shape[0]-len(rG))//2,))
    return HF, HG, rF, rG, psi, dP


def residual_bound_fft(Cpsi, Com, Om, Re, Rn=100.0, p=4, pG=4, ncell=256, G=None, nph=512, cap=None, levels=12,
                       PhiC=None, D=0.0, phiref=None, eps=0.0, mode='Re', outer=True):
    import time
    t0 = time.time()
    G = G or C1.Metric(Rn); FG = FMetric(G)
    HF, HG, rF, rG, psi, dP = fft_residual(FG, Cpsi, Com, Om, Re, PhiC)
    t1 = time.time()
    radF = (rF + HF.w)*(1+1e-12); radG = (rG + HG.w)*(1+1e-12)
    bF, lowF = C1.cell_sup_bound(G, HF.c, radF, Re*G.L*G.L*(1-4*U), p=p, ns=ncell, nph=nph, cap=cap, levels=levels)
    bG, lowG = C1.cell_sup_bound(G, HG.c, radG, G.L*G.L*(1-4*U), p=pG, ns=ncell, nph=nph, cap=cap, levels=levels)
    # wall rows: psi(s=-1) and psi_xi = (2/L) D_s psi (-1)
    wr = []
    for X, fac in ((psi, 1.0), (dP['Ds'], 2/G.L)):
        J = X.shape[1]; sg = (-1.0)**np.arange(J)
        v = np.einsum('j,kjm->km', sg, X.c)
        wr.append(((np.abs(v).sum(1) + X.w + gam(J)*np.abs(X.c).reshape(X.shape[0], -1).sum(1))*fac*(1+8*U)))
    res = dict(Y_om_k=bF, Y_psi_k=bG, Y_om=bF.max(), Y_psi=bG.max(), lower_om_k=lowF, lower_psi_k=lowG,
               wall_psi_k=wr[0], wall_psixi_k=wr[1], radF=radF, radG=radG, t_residual=t1-t0,
               t_bound=time.time()-t1)
    if outer:
        res.update(C1.outer_rows_float(G, Cpsi, Com, D, Om, Re, Rn, phiref, eps, mode, conj=PhiC is not None))
    return res


def test_against_exact(Cpsi, Com, Om, Re, PhiC=None):
    """containment: sum_{j,m} |exact - centre| per k must be <= w[k] (for HF and HG)."""
    import time
    G = C1.Metric(); FG = FMetric(G)
    t = time.time(); HFf, HGf = fft_residual(FG, Cpsi, Com, Om, Re, PhiC)[:2]; tf = time.time() - t
    t = time.time(); HF, HG = C1.exact_residual(G, Cpsi, Com, Om, Re, PhiC)[:2]; te = time.time() - t
    out = {}
    for nm, B, E in (('F', HFf, HF), ('G', HGf, HG)):
        Ec = E.to_complex()
        K = max(B.shape[0], Ec.shape[0])//2; J = max(B.shape[1], Ec.shape[1]); M = max(B.shape[2], Ec.shape[2])//2
        d = np.abs(_padc(B.c, K, J, M) - _padc(Ec, K, J, M)).reshape(2*K+1, -1).sum(1)
        slack = 4*U*np.abs(_padc(Ec, K, J, M)).reshape(2*K+1, -1).sum(1)
        w = _padw(B.w, K)
        out[nm] = dict(viol=float(((d - slack)/np.maximum(w, 1e-300)).max()), w_max=float(w.max()),
                       true_err_max=float(d.max()), W_max=float(np.abs(Ec).reshape(2*K+1, -1).sum(1).max()))
    out['t_fft'], out['t_exact'] = tf, te
    return out
