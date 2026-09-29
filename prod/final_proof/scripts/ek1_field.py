# 132: real Re=65 orbit (dnsval/pol_k16, Galerkin 16,10,48,16, r<=100) -> Cartesian harmonic fields w_j(x,y)
# (j=0: total mean velocity ubar incl. e1), plus a matched far-field continuation for r > R_m.  float, IND.
#  j=0, r>R_m : Oseen-type wake with FITTED virtual origin x0 and amplitude A' (fit to the real profile at x=Xf),
#               ubar1 = 1 - d + F x/(2 pi r^2), ubar2 = -(y/(2(x-x0))) d + F y/(2 pi r^2),  d = A'/sqrt(x-x0) exp(-y^2/(4 nu (x-x0)))
#  j>=1, r>R_mj: w_j(x,y) = w_j^real(Xs, y) * exp(-(q_j - a)(x - Xs)),  q_j = sqrt(a^2 + i j Om/nu)  (Oseen-e1 decay; profile frozen)
#  Blend: smooth radial partition over [R_m-6, R_m] (j=0) / [Xs-6, Xs] in x (j>=1).
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, 'gal'))
import gal_core as gc, gal_fourier as gf
nu = 2/65; a_ = 1/(2*nu)
_d = np.load('/root/cyl/dnsval/pol_k16.npz'); SIZE = '16,10,48,16'
gc.set_re(65.0); C = gc._core_for(SIZE); CC, Om = gc.unpack_x(_d['x'], SIZE); Om = float(Om)
K, M = C.K, C.M; MV = gf.mvec(M)

def real_polar(j, r, th):
    """harmonic j (0..K) of total velocity (u_r,u_th) at points (r,th) (1-D arrays), r<=100."""
    b = C.basis; ps = []
    for dd in range(2):
        E = b.eval(r, dd)                         # (npts, n)
        ps.append(np.einsum('mn,pn->mp', CC[K+j], E))  # (2M+1, npts)
    ur = 1j*MV[:, None]*ps[0]/r[None, :]; ut = -ps[1]
    ph = np.exp(1j*np.outer(MV, th))
    Ur = (ur*ph).sum(0); Ut = (ut*ph).sum(0)
    if j == 0:   # base psi = (r-2+1/r) sin th
        f = r-2+1/r; fp = 1-r**-2
        Ur = Ur + f*np.cos(th)/r; Ut = Ut - fp*np.sin(th)
    return Ur, Ut

def real_cart_direct(j, x, y):
    x = np.asarray(x, float).ravel(); y = np.asarray(y, float).ravel()
    r = np.hypot(x, y); th = np.arctan2(y, x); out1 = np.zeros(len(x), complex); out2 = np.zeros(len(x), complex)
    for s in range(0, len(x), 4000):
        sl = slice(s, s+4000); Ur, Ut = real_polar(j, r[sl], th[sl])
        c_, s_ = np.cos(th[sl]), np.sin(th[sl])
        out1[sl] = Ur*c_-Ut*s_; out2[sl] = Ur*s_+Ut*c_
    return out1, out2

# ---------------------------------------------------------------- tabulated (r,theta) splines (fast path)
from scipy.interpolate import RectBivariateSpline
TR = np.arange(15.0, 100.0001, 0.25); TT = np.linspace(-1.25, 1.25, 626); _SPL = {}
def _table(j):
    if j in _SPL: return _SPL[j]
    fn = os.path.join(HERE, 'ek1_table_j%d.npz' % j)
    if os.path.exists(fn):
        z = np.load(fn); A1, A2 = z['A1'], z['A2']
    else:
        b = C.basis; P0 = CC[K+j] @ b.eval(TR, 0).T; P1 = CC[K+j] @ b.eval(TR, 1).T     # (2M+1, nr)
        ph = np.exp(1j*np.outer(MV, TT))                                                # (2M+1, nt)
        Ur = np.einsum('mr,mt->rt', 1j*MV[:, None]*P0/TR[None, :], ph); Ut = np.einsum('mr,mt->rt', -P1, ph)
        if j == 0:
            f = TR-2+1/TR; fp = 1-TR**-2
            Ur = Ur + (f/TR)[:, None]*np.cos(TT)[None, :]; Ut = Ut - fp[:, None]*np.sin(TT)[None, :]
        c_, s_ = np.cos(TT)[None, :], np.sin(TT)[None, :]
        A1 = Ur*c_-Ut*s_; A2 = Ur*s_+Ut*c_; np.savez(fn, A1=A1, A2=A2)
    sp_ = [RectBivariateSpline(TR, TT, Z, kx=3, ky=3) for Z in (A1.real, A1.imag, A2.real, A2.imag)]
    _SPL[j] = sp_; return sp_
def real_cart(j, x, y):
    x = np.asarray(x, float).ravel(); y = np.asarray(y, float).ravel()
    r = np.hypot(x, y); th = np.arctan2(y, x); s = _table(j)
    assert r.min() >= TR[0]-1e-9 and np.abs(th).max() <= TT[-1], 'outside table'
    ev = [f(r, th, grid=False) for f in s]
    return ev[0]+1j*ev[1], ev[2]+1j*ev[3]

# ---------------------------------------------------------------- far-field fit (j=0)
FIT = {}
def fit_far(Xf=90.0, F=1.390854):
    y = np.linspace(-12, 12, 481); u1, u2 = real_cart(0, np.full_like(y, Xf), y)
    dd = (1 - u1.real) + F*Xf/(2*np.pi*(Xf**2+y**2))       # deficit minus potential part
    mom = np.trapezoid(dd, y); peak = dd.max()
    # d = A'/sqrt(s) exp(-y^2/(4 nu s)): peak = A'/sqrt(s), mom = A' sqrt(4 pi nu)
    Ap = mom/np.sqrt(4*np.pi*nu); s = (Ap/peak)**2; x0 = Xf - s
    FIT.update(Xf=Xf, F=F, Ap=Ap, x0=x0, mom=mom, peak=peak, Fmom_equiv=mom)
    model = Ap/np.sqrt(s)*np.exp(-y**2/(4*nu*s)); FIT['prof_err'] = float(np.abs(model-dd).max()/peak)
    return FIT
fit_far()

def far0(x, y):
    Ap, x0, F = FIT['Ap'], FIT['x0'], FIT['F']; s = np.maximum(x-x0, 1.0); r2 = x*x+y*y
    d = Ap/np.sqrt(s)*np.exp(-y*y/(4*nu*s))
    return 1-d+F*x/(2*np.pi*r2), -(y/(2*s))*d+F*y/(2*np.pi*r2)

def _chi(t):  # smooth 1 -> 0 on t in [0,1]
    t = np.clip(t, 0, 1); return 1 - t*t*(3-2*t)

def field(j, x, y, Rm=97.0, Xs=88.0, bw=6.0):
    """w_j(x,y) complex (u1,u2); j=0 -> total mean velocity. Real inside, model outside, smooth blend."""
    x = np.asarray(x, float); y = np.asarray(y, float); sh = x.shape; x = x.ravel(); y = y.ravel(); r = np.hypot(x, y)
    u1 = np.zeros(len(x), complex); u2 = np.zeros(len(x), complex)
    if j == 0:
        w = _chi((r-(Rm-bw))/bw); m_in = w > 0
        if m_in.any():
            a1, a2 = real_cart(0, x[m_in], y[m_in]); u1[m_in] += w[m_in]*a1; u2[m_in] += w[m_in]*a2
        f1, f2 = far0(x, y); u1 += (1-w)*f1; u2 += (1-w)*f2
    else:
        q = np.sqrt(a_**2+1j*j*Om/nu); kap = q - a_
        w = _chi((x-(Xs-bw))/bw); w = np.where(r > 99.5, 0.0, w)
        m_in = w > 0
        if m_in.any():
            a1, a2 = real_cart(j, x[m_in], y[m_in]); u1[m_in] += w[m_in]*a1; u2[m_in] += w[m_in]*a2
        m_out = w < 1
        if not m_out.any(): return u1.reshape(sh), u2.reshape(sh)
        yo = np.clip(y[m_out], -40, 40)
        b1, b2 = real_cart(j, np.full(m_out.sum(), Xs), yo)
        dec = np.exp(-kap*np.maximum(x[m_out]-Xs, 0.0)); u1[m_out] += (1-w[m_out])*b1*dec; u2[m_out] += (1-w[m_out])*b2*dec
    return u1.reshape(sh), u2.reshape(sh)

def field_grad(j, x, y, e=2e-3):
    """(u1,u2) and grad [i][l] = d_l u_i by centred FD (e) on the evaluator."""
    u = field(j, x, y); a = field(j, x+e, y); b = field(j, x-e, y); c = field(j, x, y+e); d = field(j, x, y-e)
    return u, [[(a[i]-b[i])/(2*e), (c[i]-d[i])/(2*e)] for i in range(2)]

if __name__ == '__main__':
    print('Omega', Om, 'fit', FIT)
    xs = np.array([30., 50, 70, 90, 96, 100, 120, 200, 400])
    for X in xs:
        u, g = field_grad(0, np.array([X]), np.array([0.0]))
        f1, f2 = far0(np.array([X]), np.array([0.0]))
        print('x=%5.0f  ubar1(y=0)=%.4f  model=%.4f  d2ubar1(y=1)=%s' % (X, u[0][0].real, f1[0],
              np.round(field_grad(0, np.array([X]), np.array([1.0]))[1][0][1].real, 4)))
    for j in (1, 2, 3, 4):
        s = [float(np.abs(np.array(field(j, np.full(81, X), np.linspace(-8, 8, 81)))).max()) for X in (30, 50, 80, 100, 150, 300)]
        print('j', j, 'sup_y |w_j| at x=30,50,80,100,150,300:', np.round(s, 4).tolist())
    # divergence check of the blended mean field
    xx, yy = np.meshgrid(np.linspace(40, 140, 51), np.linspace(-6, 6, 25), indexing='ij')
    u, g = field_grad(0, xx, yy); div = np.abs((g[0][0]+g[1][1]).real)
    print('max |div ubar| on [40,140]x[-6,6]:', float(div.max()), ' max|grad ubar|:', float(max(np.abs(g[i][l]).max() for i in range(2) for l in range(2))))
