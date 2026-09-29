"""spec_residual_ball.py -- C1a-FAST: the same continuum residual as spec_residual.py (C1a), computed in rigorous
BALL arithmetic (midpoint-radius, entrywise) instead of exact dyadic integers.

Every coefficient array is a pair (c, r): c complex float centres, r >= 0 float radii with |true - c| <= r entrywise.
 * linear ops (add, integer multipliers d_phi, d_tau, Chebyshev d_s) are done in floats with explicit rounding radii;
 * PRODUCTS go through python-flint arb_poly (Arb: rigorous ball polynomial multiplication in C) on the same
   Kronecker/Laurent layout as spec_residual.mul; centres/radii are read back with outward rounding.
The formulas (P2, P0, J_s, HF, HG, conj_ops) are spec_residual's, verbatim, on BA objects. The final bound calls
spec_residual.cell_sup_bound with the float centres and per-k radii = (E remainder) + sum of ball radii (a polynomial
coefficient error of size r contributes at most r to the sup, since |T_j| <= 1 and |e^{i m phi}| = 1).
Cross-check: spec_residual.exact_residual (exact) must lie inside the balls (test_against_exact).
"""
import numpy as np
import flint
import spec_residual as C1

U = 2.0**-53
PREC = 106


class BA:
    __slots__ = ('c', 'r')

    def __init__(self, c, r):
        self.c = np.asarray(c, complex); self.r = np.asarray(r, float)

    @property
    def shape(self): return self.c.shape

    @staticmethod
    def from_float(X):
        X = np.asarray(X, complex)
        if X.ndim == 0: X = X.reshape(1, 1, 1)
        return BA(X, np.zeros(X.shape))

    @staticmethod
    def from_DA(D):
        c = D.to_complex()                 # each part rounded to 1 ulp
        return BA(c, 2*U*(np.abs(c.real) + np.abs(c.imag)) + 1e-300)

    def wiener_upper_k(self):
        return (np.abs(self.c) + self.r).reshape(self.shape[0], -1).sum(1)*(1 + 1e-12)


def _pad(A, K, J, M, fill=0.0):
    k0, j0, m0 = A.shape; Ka, Ma = (k0-1)//2, (m0-1)//2
    out = np.full((2*K+1, J, 2*M+1), fill, dtype=A.dtype)
    out[K-Ka:K+Ka+1, :j0, M-Ma:M+Ma+1] = A
    return out


def add(a, b, sa=1, sb=1):
    K = max(a.shape[0], b.shape[0])//2; J = max(a.shape[1], b.shape[1]); M = max(a.shape[2], b.shape[2])//2
    ac, bc = _pad(a.c, K, J, M), _pad(b.c, K, J, M); ar, br = _pad(a.r, K, J, M), _pad(b.r, K, J, M)
    c = sa*ac + sb*bc
    r = abs(sa)*ar + abs(sb)*br + 2*U*(abs(sa)*np.abs(ac) + abs(sb)*np.abs(bc))
    return BA(c, r*(1 + 4*U))


def lincomb(terms):
    out = terms[0][1] if terms[0][0] == 1 else add(terms[0][1], terms[0][1], terms[0][0], 0)
    for cf, t in terms[1:]:
        out = add(out, t, 1, cf)
    return out


def dphi(a):
    M = (a.shape[2]-1)//2; m = np.arange(-M, M+1)[None, None, :]
    c = 1j*m*a.c
    return BA(c, (np.abs(m)*a.r + 2*U*np.abs(c))*(1 + 4*U))


def dtau(a):
    K = (a.shape[0]-1)//2; k = np.arange(-K, K+1)[:, None, None]
    c = 1j*k*a.c
    return BA(c, (np.abs(k)*a.r + 2*U*np.abs(c))*(1 + 4*U))


def _dmat(J):
    """integer matrix D with (d/ds sum c_j T_j) = sum (D c)_i T_i, i < J-1."""
    D = np.zeros((max(J-1, 1), J))
    for j in range(1, J):
        for i in range(j-1, -1, -2):
            D[i, j] = j if i == 0 else 2*j
    return D


def ds(a):
    J = a.shape[1]
    if J == 1:
        return BA(np.zeros_like(a.c), np.zeros_like(a.r))
    D = _dmat(J); Da = np.abs(D)
    c = np.einsum('ij,kjm->kim', D, a.c)
    g = J*U/(1 - J*U)
    r = np.einsum('ij,kjm->kim', Da, a.r) + 2*g*np.einsum('ij,kjm->kim', Da, np.abs(a.c.real) + np.abs(a.c.imag))
    return BA(c, r*(1 + 4*U))


def scalar(v):
    return BA.from_float(np.array([[[complex(v)]]]))


def _laurent(A):
    J = A.shape[1]
    L = np.zeros((A.shape[0], 2*J-1, A.shape[2]), A.dtype)
    L[:, J-1, :] = 2*A[:, 0, :]
    for j in range(1, J):
        L[:, J-1+j, :] = A[:, j, :]; L[:, J-1-j, :] = A[:, j, :]
    return L


def _arb_list(mid, rad):
    return [flint.arb(float(m), float(r)) if r > 0 else flint.arb(float(m)) for m, r in zip(mid, rad)]


def _kron_real(Am, Ar, Bm, Br):
    """rigorous product of two real 3-d arrays (Fourier axes 0,2 plain, axis 1 Laurent) via one arb_poly product.
    Returns (mid, rad) arrays of the full convolution."""
    Sk, Sn, Sm = (Am.shape[0]+Bm.shape[0]-1, Am.shape[1]+Bm.shape[1]-1, Am.shape[2]+Bm.shape[2]-1)

    def pack(X, R):
        i, j, l = np.indices(X.shape)
        idx = ((i*Sn + j)*Sm + l).ravel()
        n = int(idx.max()) + 1
        mid = np.zeros(n); rad = np.zeros(n); mid[idx] = X.ravel(); rad[idx] = R.ravel()
        return flint.arb_poly(_arb_list(mid, rad))
    P = pack(Am, Ar)*pack(Bm, Br)
    co = P.coeffs(); n = Sk*Sn*Sm
    mid = np.zeros(n); rad = np.zeros(n)
    for q, x in enumerate(co[:n]):
        mq = float(x.mid()); mid[q] = mq
        rad[q] = float(x.rad())*(1 + 4*U) + U*abs(mq)          # float(mid) rounding + float(rad) rounding (up)
    return mid.reshape(Sk, Sn, Sm), rad.reshape(Sk, Sn, Sm)


def mul(a, b):
    """rigorous ball product (Chebyshev axis via Laurent; value = back(L_a L_b)/4)."""
    old = flint.ctx.prec; flint.ctx.prec = PREC
    try:
        La_r, La_i = _laurent(a.c.real), _laurent(a.c.imag); Lar = _laurent(a.r)
        Lb_r, Lb_i = _laurent(b.c.real), _laurent(b.c.imag); Lbr = _laurent(b.r)
        P1 = _kron_real(La_r, Lar, Lb_r, Lbr)
        P2 = _kron_real(La_i, Lar, Lb_i, Lbr)
        P3 = _kron_real(La_r + La_i, 2*Lar*(1 + 2*U) + 2*U*np.abs(La_r + La_i), Lb_r + Lb_i,
                        2*Lbr*(1 + 2*U) + 2*U*np.abs(Lb_r + Lb_i))
    finally:
        flint.ctx.prec = old
    re_m = P1[0] - P2[0]; im_m = P3[0] - P1[0] - P2[0]
    re_r = P1[1] + P2[1] + 2*U*(np.abs(P1[0]) + np.abs(P2[0]))
    im_r = P3[1] + P1[1] + P2[1] + 3*U*(np.abs(P3[0]) + np.abs(P1[0]) + np.abs(P2[0]))
    Jc = (re_m.shape[1] + 1)//2

    def back(X):
        Y = np.zeros((X.shape[0], Jc, X.shape[2]))
        Y[:, 0, :] = X[:, Jc-1, :]
        for j in range(1, Jc):
            Y[:, j, :] = X[:, Jc-1+j, :] + X[:, Jc-1-j, :]
        return Y
    cr, ci = back(re_m)/4, back(im_m)/4
    rr = (back(re_r)/4 + U*np.abs(cr)) + (back(im_r)/4 + U*np.abs(ci))      # |complex error| <= |re err| + |im err|
    return BA(cr + 1j*ci, rr*(1 + 4*U))


class BallMetric:
    """float-ball copies of spec_residual.Metric's exact dyadic metric polynomials."""
    def __init__(self, G):
        self.G = G; self.L = G.L; self.rE = G.rE
        for nm in ('m_ss', 'm_sp', 'm_pp2', 'm_p2', 'm_pp0', 'm_p0', 'Th2', 'Th3', 'E', 'Lsc', 'L2'):
            setattr(self, nm, BA.from_DA(getattr(G, nm)))


def conj_ops(PhiC):
    if PhiC is None:
        return ds, dphi
    Ph = BA.from_float(np.asarray(PhiC, complex).reshape(1, *PhiC.shape))
    Phs, Php = ds(Ph), dphi(Ph)
    return (lambda f: add(ds(f), mul(Phs, dtau(f)), 1, -1)), (lambda f: add(dphi(f), mul(Php, dtau(f)), 1, -1))


def ball_residual(BG, Cpsi, Com, Om, Re, PhiC=None):
    """HF, HG as balls (spec_residual.exact_residual's formulas verbatim) + per-k E-remainder radii rF, rG."""
    psi = BA.from_float(Cpsi); om = BA.from_float(Com)
    Om_ = scalar(Om); Re_ = scalar(Re)
    Ds, Dp = conj_ops(PhiC)

    def P2(f):
        fs = Ds(f); fp = Dp(f)
        return lincomb([(1, mul(BG.m_ss, Ds(fs))), (1, mul(BG.m_sp, Dp(fs))),
                        (1, mul(BG.m_pp2, Dp(fp))), (1, mul(BG.m_p2, fp))])

    def P0(f):
        fp = Dp(f)
        return add(mul(BG.m_pp0, Dp(fp)), mul(BG.m_p0, fp), 1, -1)
    Js = add(mul(Dp(psi), Ds(om)), mul(Ds(psi), Dp(om)), 1, -1)
    Th3omt = mul(BG.Th3, dtau(om)); Th3om = mul(BG.Th3, om)
    ReL = mul(Re_, BG.Lsc); ReL2 = mul(ReL, BG.Lsc)
    HF = lincomb([(8, P2(om)), (2, mul(BG.L2, P0(om))), (-2, mul(mul(ReL, BG.Th2), Js)),
                  (-1, mul(mul(mul(ReL2, Om_), BG.E), Th3omt))])
    HG = lincomb([(4, P2(psi)), (1, mul(BG.L2, P0(psi))), (1, mul(mul(BG.L2, BG.E), Th3om))])
    L2f = BG.L*BG.L*(1+4*U)
    rF = abs(Re)*L2f*abs(Om)*BG.rE*Th3omt.wiener_upper_k()*(1+8*U)
    rG = L2f*BG.rE*Th3om.wiener_upper_k()*(1+8*U)
    rF = np.pad(rF, ((HF.shape[0]-len(rF))//2,)); rG = np.pad(rG, ((HG.shape[0]-len(rG))//2,))
    return HF, HG, rF, rG, psi


def wall_rows_ball(psi, L, PhiC=None):
    """psi(s=-1), psi_xi(s=-1) = (2/L) D_s psi(-1): per-k sup_phi upper bounds (sum over m of |value| + radius)."""
    ps = conj_ops(PhiC)[0](psi)
    out = []
    for X, fac in ((psi, 1.0), (ps, 2/L)):
        J = X.shape[1]; sg = (-1.0)**np.arange(J)
        v = np.einsum('j,kjm->km', sg, X.c); rv = X.r.sum(1)
        g = J*U/(1-J*U)
        b = (np.abs(v) + rv + g*np.abs(X.c).sum(1)).sum(1)*fac*(1+8*U)
        out.append(b)
    return out


def residual_bound_ball(Cpsi, Com, Om, Re, Rn=100.0, p=4, pG=4, ncell=256, G=None, nph=512, cap=None, levels=12,
                        PhiC=None, D=0.0, phiref=None, eps=0.0, mode='Re', outer=True):
    import time
    t0 = time.time()
    G = G or C1.Metric(Rn); BG = BallMetric(G)
    HF, HG, rF, rG, psi = ball_residual(BG, Cpsi, Com, Om, Re, PhiC)
    t1 = time.time()
    radF = rF + HF.r.reshape(HF.shape[0], -1).sum(1)*(1+1e-12)
    radG = rG + HG.r.reshape(HG.shape[0], -1).sum(1)*(1+1e-12)
    bF, cellF = C1.cell_sup_bound(G, HF.c, radF, Re*G.L*G.L*(1-4*U), p=p, ns=ncell, nph=nph, cap=cap, levels=levels)
    bG, cellG = C1.cell_sup_bound(G, HG.c, radG, G.L*G.L*(1-4*U), p=pG, ns=ncell, nph=nph, cap=cap, levels=levels)
    wp, wpx = wall_rows_ball(psi, G.L, PhiC)
    res = dict(Y_om_k=bF, Y_psi_k=bG, Y_om=bF.max(), Y_psi=bG.max(), lower_om_k=cellF, wall_psi_k=wp,
               wall_psixi_k=wpx, ball_rad_F=radF, t_ball=t1-t0, t_bound=time.time()-t1)
    if outer:
        res.update(C1.outer_rows_float(G, Cpsi, Com, D, Om, Re, Rn, phiref, eps, mode, conj=PhiC is not None))
    return res


def test_against_exact(Cpsi, Com, Om, Re, PhiC=None):
    """containment check: the EXACT dyadic HF/HG (spec_residual) must lie in the balls; returns (max violation
    ratio |exact - c|/r (must be <= 1), max radius, timings)."""
    import time
    G = C1.Metric(); BG = BallMetric(G)
    t = time.time(); HFb, HGb, _, _, _ = ball_residual(BG, Cpsi, Com, Om, Re, PhiC); tb = time.time() - t
    t = time.time(); HF, HG, _, _, _, _ = C1.exact_residual(G, Cpsi, Com, Om, Re, PhiC); te = time.time() - t
    out = {}
    for nm, B, E in (('F', HFb, HF), ('G', HGb, HG)):
        Ec = E.to_complex()          # 1-ulp rounding: allow 4U|Ec| slack
        K = max(B.shape[0], Ec.shape[0])//2; J = max(B.shape[1], Ec.shape[1]); M = max(B.shape[2], Ec.shape[2])//2
        bc, br, ec = _pad(B.c, K, J, M), _pad(B.r, K, J, M), _pad(Ec, K, J, M)
        err = np.abs(bc - ec) - 4*U*np.abs(ec)
        out[nm] = dict(viol=float((err/np.maximum(br, 1e-300)).max()), rad_max=float(br.max()),
                       scale=float(np.abs(ec).max()))
    out['t_ball'], out['t_exact'] = tb, te
    return out
