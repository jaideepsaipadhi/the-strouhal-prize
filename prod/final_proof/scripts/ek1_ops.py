# 132: 113's ref-B (u-bar_1 transport, WITH pressure, MAC, banded LU) ported to 12/83's weighted sup norm
#   N(v) = sup W|v|, W^2 = (1+r)(1+r-x1)   (discrete: max over MAC dofs, componentwise)
# on the REAL Re=65 mean flow / harmonics (ek1_field).  float, IND.
#   L_ref,k u = i k Om u + ubar1 d1 u - nu Lap u + grad p, div u = 0, u = 0 on the box
#   B0 u  = ubar2 d2 u + (u.grad) ubar             (diagonal perturbation, 113 ref 'B')
#   Bj u  = (w_j.grad) u + (u.grad) w_j            (harmonic coupling k-j -> k, w_j complex)
#   ||S B||_W = max_t sum_s |(S B)_ts| W_t / W_s   (rows by batched transposed banded solves)
import sys, os, numpy as np, scipy.sparse as sp
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import wknp_ops as wo
import ek1_field as ef
from scipy.linalg import lapack
nu = ef.nu; Om = ef.Om; wo.Om = Om

def shift_grid(g, yc0):
    """shift the (uniform or stretched) y-grid by yc0 and rebuild point arrays (operators depend on spacings only)."""
    if yc0 == 0: return g
    g.yF = g.yF+yc0; g.yc = g.yc+yc0; g.yf = g.yf+yc0
    g.X1, g.Y1 = np.meshgrid(g.xf, g.yc, indexing='ij'); g.X2, g.Y2 = np.meshgrid(g.xc, g.yf, indexing='ij')
    return g

_FC = {}
def fields_on(g, j):
    key = (id(g), j)
    if key not in _FC:
        a = ef.field_grad(j, g.X1, g.Y1); b = ef.field_grad(j, g.X2, g.Y2); _FC[key] = (a, b)
    return _FC[key]

def build_real(g, k, ref='B'):
    lam = 1j*k*Om; n1, n2 = g.n1, g.n2; dg = lambda v: sp.diags(np.ravel(v))
    (ua, da), (ub, db) = fields_on(g, 0)
    U1a, U2a = ua[0].real, ua[1].real; U1b, U2b = ub[0].real, ub[1].real
    da = [[da[i][l].real for l in range(2)] for i in range(2)]; db = [[db[i][l].real for l in range(2)] for i in range(2)]
    T1 = dg(U1a)@g.D1_1; T2 = dg(U1b)@g.D1_2
    L1 = lam*sp.identity(n1)+T1-nu*g.Lap1; L2 = lam*sp.identity(n2)+T2-nu*g.Lap2
    Sad = sp.bmat([[L1, None, g.Grad[:n1]], [None, L2, g.Grad[n1:]], [g.Div[:, :n1], g.Div[:, n1:], -1e-10*sp.identity(g.np_)]], format='csc')
    B11 = dg(da[0][0])+dg(U2a)@g.D2_1; B12 = dg(da[0][1])@g.I21; B21 = dg(db[1][0])@g.I12; B22 = dg(db[1][1])+dg(U2b)@g.D2_2
    return Sad, sp.bmat([[B11, B12], [B21, B22]], format='csr')

def build_Bj(g, j, conj=False):
    dg = lambda v: sp.diags(np.ravel(v)); (ua, da), (ub, db) = fields_on(g, j)
    f = (lambda z: np.conj(z)) if conj else (lambda z: z)
    W1a, W2a = f(ua[0]), f(ua[1]); W1b, W2b = f(ub[0]), f(ub[1])
    B11 = dg(W1a)@g.D1_1+dg(W2a)@g.D2_1+dg(f(da[0][0])); B12 = dg(f(da[0][1]))@g.I21
    B21 = dg(f(db[1][0]))@g.I12; B22 = dg(W1b)@g.D1_2+dg(W2b)@g.D2_2+dg(f(db[1][1]))
    return sp.bmat([[B11, B12], [B21, B22]], format='csr')

wo.build = build_real      # Kop(g,k,'B') now uses the real mean flow

def Wdof(g):
    x = np.r_[g.X1.ravel(), g.X2.ravel()]; y = np.r_[g.Y1.ravel(), g.Y2.ravel()]; r = np.hypot(x, y)
    return np.sqrt((1+r)*(1+r-x)), x, y

import scipy.sparse.linalg as sla
class KopS(wo.Kop):
    """113's Kop with SuperLU (COLAMD) in place of the banded LU (same saddle matrix, faster at these sizes)."""
    def band(s, Sad):
        s.lu = sla.splu(Sad.tocsc(), permc_spec='COLAMD'); s.N = Sad.shape[0]
    def _solve(s, rhs, trans):
        return s.lu.solve(np.ascontiguousarray(rhs, dtype=complex), {0: 'N', 1: 'T', 2: 'H'}[trans])

def rows_S(Ko, tgt, batch=120):
    """yield (idx, R) with R[i,:] = row tgt[i] of S (velocity block of Sad^{-1}), via transposed solves."""
    N, n = Ko.N, Ko.n
    for s in range(0, len(tgt), batch):
        t = tgt[s:s+batch]; E = np.zeros((N, len(t)), complex); E[t, np.arange(len(t))] = 1.0
        x = Ko._solve(E, 1)
        yield t, x[:n].T

def sup_rows(Ko, Bs, tgt, W):
    """for each B in Bs: weighted and plain row sums of S B at targets. returns dict name->(Wrow, Prow)."""
    res = {nm: (np.zeros(len(tgt)), np.zeros(len(tgt))) for nm in Bs}
    iW = 1/W; pos = {t: i for i, t in enumerate(tgt)}
    BT = {nm: B.T.tocsr() for nm, B in Bs.items()}
    for t, R in rows_S(Ko, tgt):
        ii = np.array([pos[q] for q in t])
        for nm, BTm in BT.items():
            KR = np.abs((BTm@R.T))           # (n, nt): column i = row t_i of S B
            res[nm][0][ii] = W[t]*(iW@KR); res[nm][1][ii] = KR.sum(0)
    return res
