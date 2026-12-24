"""412 S2b: multidomain-in-s, sparse version of w_s2 (mean + street k<=KW in W on [x0, inf)).
Domains in x: XE edges (finite, Chebyshev in s each, ND nodes) + last [XE[-1], inf) (algebraic map, NDL nodes).
C^1 patching at interfaces (duplicated nodes). Street lives on x <= XK (= an edge), zero beyond.
Per-harmonic phase: Phi_k = k*Phi_1 (PHASE=slaved) or iterated from the computed phase (PHASE=iter)."""
import os, sys, numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl
from scipy.integrate import quad
here = os.path.dirname(os.path.abspath(__file__))
if os.environ.get('INFLOW') and os.environ.get('OMEGA'):     # 477: lean path - no gal core in the W process
    nu = 0.04; Om = float(os.environ['OMEGA']); sample_chunked = None
    def cheb(N):
        x = np.cos(np.pi * np.arange(N + 1) / N); cc = np.r_[2, np.ones(N - 1), 2] * (-1) ** np.arange(N + 1)
        X = np.tile(x, (N + 1, 1)).T; dX = X - X.T
        D = np.outer(cc, 1 / cc) / (dX + np.eye(N + 1)); D -= np.diag(D.sum(1)); return D, x
else:
    g = {'__file__': os.path.join(here, 'w_s1.py')}
    exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
    cheb, sample_chunked, nu, Om = g['cheb'], g['sample_chunked'], g['nu'], g['Om']
if os.environ.get('OMEGA'): Om = float(os.environ['OMEGA'])
X0 = float(os.environ.get('X0', 100))
XE = [float(v) for v in os.environ.get('XE', '100,150,250,450,900,2000').split(',')]
ND, NDL, NE = int(os.environ.get('ND', 16)), int(os.environ.get('NDL', 16)), int(os.environ.get('NE', 32))
EM, LL = float(os.environ.get('EM', 8)), float(os.environ.get('LMAP', 1.0))
KW = int(os.environ.get('KW', 3)); XK = float(os.environ.get('XK', XE[-1])); OUTER = int(os.environ.get('OUTER', 12))
UC0 = float(os.environ.get('UC0', 0.0245)); PHASE = os.environ.get('PHASE', 'slaved')
De, te = cheb(NE); ne = NE + 1
BM = float(os.environ.get('EMAP', 0))                   # 476: sinh-stretched eta (centre resolution kept, lateral edge pushed out)
if BM > 0:
    eta = EM * np.sinh(BM * te) / np.sinh(BM); De = np.diag(1 / (EM * BM * np.cosh(BM * te) / np.sinh(BM))) @ De
else: eta = te * EM; De = De / EM
eta2t = (lambda e: np.arcsinh(e * np.sinh(BM) / EM) / BM) if BM > 0 else (lambda e: e / EM)

# ---------------- s grid ----------------
sv, Dblocks, dom_of = [], [], []
for d in range(len(XE)):
    _ndl = [int(v) for v in os.environ['NDLIST'].split(',')] if os.environ.get('NDLIST') else None   # 521: per-domain node counts
    D, tt = cheb((_ndl[d] if _ndl and d < len(_ndl) else ND) if d < len(XE) - 1 else NDL); tt = -tt; D = -D
    if d < len(XE) - 1:
        sa, sb = np.log(XE[d] / X0), np.log(XE[d + 1] / X0)
        s = sa + (tt + 1) * (sb - sa) / 2; Ds = D * 2 / (sb - sa); tinf = np.zeros_like(tt)
    else:
        sa = np.log(XE[d] / X0)
        with np.errstate(divide='ignore'): s = sa + LL * (1 + tt) / (1 - tt)
        Ds = ((1 - tt) ** 2 / (2 * LL))[:, None] * D; tinf = (tt == 1).astype(float)
        DTlast = D
    sv.append(s); Dblocks.append(Ds); dom_of += [d] * len(s)
s1 = np.concatenate(sv); ns = len(s1); dom_of = np.array(dom_of)
Ds1 = sp.block_diag(Dblocks).tocsr()
n = ns * ne
I_e = sp.identity(ne); Id = sp.identity(n, format='csr')
DS = sp.kron(Ds1, I_e).tocsr(); DE = sp.kron(sp.identity(ns), sp.csr_matrix(De)).tocsr()
SS, EE = np.meshgrid(s1, eta, indexing='ij'); sf, ef = SS.ravel(), EE.ravel()
fin = np.isfinite(sf)
xf = np.where(fin, X0 * np.exp(np.minimum(np.where(fin, sf, 0), 700)), np.inf)
ix = np.where(fin, 1 / np.where(fin, xf, 1), 0.0)
eps = np.where(fin, 1 / np.sqrt(nu * np.where(fin, xf, 1)), 0.0)
dg = lambda v: sp.diags(v, format='csr')
A = (DS - dg(ef / 2) @ DE).tocsr(); B = DE; B2 = (B @ B).tocsr(); AmI = (A - Id).tocsr()
Dx = (dg(ix) @ A).tocsr(); Dy = (dg(eps) @ B).tocsr()
# t-derivative at infinity (last domain)
DTfull = sp.block_diag([sp.csr_matrix((len(sv[d]), len(sv[d]))) for d in range(len(XE) - 1)] + [sp.csr_matrix(DTlast)])
DT = sp.kron(DTfull, I_e).tocsr()
# node classes
sidx = np.repeat(np.arange(ns), ne)
first = np.cumsum([0] + [len(v) for v in sv])[:-1]; last = first + np.array([len(v) for v in sv]) - 1
inflow = sidx == 0
latE = (np.abs(ef) == EM); lat = latE & ~inflow
inf_ = (~fin) & ~latE
latm = np.where(lat & (ef < 0))[0]; latp = latm - NE
ifL = np.isin(sidx, last[:-1]) & ~latE; ifR = np.isin(sidx, first[1:]) & ~latE
iL = np.where(ifL)[0]; iR = np.where(ifR)[0]
assert len(iL) == len(iR)
street = fin & (xf <= XK + 1e-9)
xkend_all = fin & (np.abs(np.where(fin, xf, 0) - XK) < 1e-6)
xkend = street & (np.abs(xf - XK) < 1e-6) & np.isin(sidx, last)   # x = XK nodes in the domain ending at XK
yv = np.where(fin, ef * np.sqrt(nu * np.where(fin, xf, 1)), 0.0)

def rowreplace(J, rows, newrows):
    """J sparse (lil-free): zero `rows`, add newrows (sparse with same shape)."""
    mask = np.ones(J.shape[0]); mask[rows] = 0
    return (dg(mask) @ J + newrows).tocsr()
def sel(rows, M, N=None):   # rows of M (others zero)
    m = np.zeros(M.shape[0]); m[rows] = 1
    return dg(m) @ M

# phase
xx = np.where(street, xf, X0)
kap1 = -Om / (1 - UC0 * np.sqrt(130.0 / xx))
Phi1 = np.array([quad(lambda z: -Om / (1 - UC0 * np.sqrt(130.0 / z)), X0, x)[0] if s_ else 0.0 for x, s_ in zip(xx, street)])
kap = {k: k * kap1 for k in range(1, KW + 1)}; Phi = {k: k * Phi1 for k in range(1, KW + 1)}

# inflow data
if os.environ.get('GRID_ONLY'):
    np.savez(os.environ['GRID_ONLY'], xf=xf, ef=ef, yv=yv, inflow=inflow, lat=lat, street=street, Phi1=Phi1, ns=ns, ne=ne); sys.exit(0)
if os.environ.get('INFLOW'):
    _f = np.load(os.environ['INFLOW']); phi_in = _f['phi_in']; W_in = _f['W_in']
    om_in = {k: _f['om%d' % k] for k in range(1, KW + 1)}; ps_in = {k: _f['ps%d' % k] for k in range(1, KW + 1)}
else:
    Fi = sample_chunked(xf[inflow], yv[inflow])
    phi_in = np.real(Fi[0][0]) - yv[inflow]; W_in = X0 * np.real(Fi[0][1])
    om_in = {k: Fi[k][1] for k in range(1, KW + 1)}; ps_in = {k: Fi[k][0] for k in range(1, KW + 1)}
LAT = np.load(os.environ['LAT']) if os.environ.get('LAT') else None   # lateral psi data (Dirichlet) at lat nodes

NX = nu * ix; x2 = np.where(fin, np.where(fin, xf, 0) ** 2, 0.0)
nI = np.where(inflow)[0]; nL = np.where(lat)[0]; nF = np.where(inf_)[0]
def bc_rows_scalar(f, fval_in, which):
    pass

# 505: nudging/overlap zone [X0, XN]: sigma(x) * (field - gal) added to the W equations, sigma smooth -> 0 at XN
NUD = np.load(os.environ['NUDGE']) if os.environ.get('NUDGE') else None
XNz, SIGN = float(os.environ.get('XN', 0)), float(os.environ.get('SIGN', 10))
if NUD is not None and XNz > X0:
    _t = np.clip((np.where(fin, xf, XNz) - X0) / (XNz - X0), 0, 1)
    sig = SIGN * (1 - _t) ** 3 * (1 + 3 * _t + 6 * _t ** 2)        # C^2 ramp: SIGN at X0, 0 (with 2 derivatives) at XN
else:
    sig = np.zeros(n)
def solve_mean(Src, phi, Wv):
    rhs = np.where(Src != 0, x2 * Src, 0.0)
    for it in range(30):
        Bp, Ap, BW, AW = B @ phi, A @ phi, B @ Wv, AmI @ Wv
        R1 = B2 @ phi + NX * (AmI @ Ap) + nu * Wv
        R2 = (1 + eps * Bp) * AW - eps * Ap * BW - B2 @ Wv - NX * ((A - 2 * Id) @ AW) - rhs
        if NUD is not None: R2 = R2 + sig * (Wv - NUD['W_g'])
        J11 = B2 + dg(NX) @ AmI @ A; J12 = nu * Id
        J21 = dg(eps * AW) @ B - dg(eps * BW) @ A
        J22 = dg(1 + eps * Bp) @ AmI - dg(eps * Ap) @ B - B2 - dg(NX) @ (A - 2 * Id) @ AmI + dg(sig)
        Z = sp.csr_matrix((n, n))
        # BC / interface rows: phi block
        P = sp.lil_matrix((n, n)); P[nI, nI] = 1
        R1[nI] = phi[nI] - phi_in
        Pl = sel(nL, B); R1[nL] = (B @ phi)[nL]
        Q = sp.lil_matrix((n, n)); Q[latm, latm] = 1; Q[latm, latp] = 1
        R1[latm] = phi[latm] + phi[latp]
        Pf = sel(nF, DT); R1[nF] = (DT @ phi)[nF]
        C = sp.lil_matrix((n, n)); C[iL, iL] = 1; C[iL, iR] = -1; R1[iL] = phi[iL] - phi[iR]
        Cd = sel(iL, DS) - (sp.csr_matrix((np.ones(len(iR)), (iR, iR)), shape=(n, n)) @ DS)
        Cd = sp.csr_matrix((np.ones(len(iR)), (iR, iL)), shape=(n, n)) @ DS - sel(iR, DS)
        R1[iR] = (DS @ phi)[iL] - (DS @ phi)[iR]
        Pl2 = sel(np.setdiff1d(nL, latm), B)
        LATNEU = LAT is not None and 'phiy' in LAT.files
        if LAT is not None and not LATNEU:
            Q = sp.csr_matrix((n, n)); Pl2 = sp.csr_matrix((np.ones(len(nL)), (nL, nL)), shape=(n, n))
        rows1 = np.r_[nI, nL, nF, iL, iR]
        J11 = rowreplace(J11, rows1, P.tocsr() + Pl2 + Q.tocsr() + Pf + C.tocsr() + Cd)
        J12 = rowreplace(J12, rows1, Z)
        R1[np.setdiff1d(nL, latm)] = (B @ phi)[np.setdiff1d(nL, latm)]
        if LAT is not None and not LATNEU: R1[nL] = phi[nL] - LAT['phi'][nL]
        if LATNEU:
            nn_ = np.setdiff1d(nL, latm); R1[nn_] = (B @ phi)[nn_] - LAT['phiy'][nn_]   # B phi = sqrt(nu x) (u - 1) from the BS exterior
        # W block
        P2 = sp.lil_matrix((n, n)); P2[nI, nI] = 1; P2[nL, nL] = 1
        R2[nI] = Wv[nI] - W_in; R2[nL] = Wv[nL]
        R2[nF] = (DT @ Wv)[nF]; R2[iL] = Wv[iL] - Wv[iR]; R2[iR] = (DS @ Wv)[iL] - (DS @ Wv)[iR]
        J22 = rowreplace(J22, rows1, P2.tocsr() + Pf + C.tocsr() + Cd)
        J21 = rowreplace(J21, rows1, Z)
        J = sp.bmat([[J11, J12], [J21, J22]]).tocsr(); R = np.r_[R1, R2]
        sc = 1 / np.maximum(abs(J).max(axis=1).toarray().ravel(), 1e-300)
        d = spl.spsolve((dg(sc) @ J).tocsc(), -R * sc)
        phi = phi + d[:n]; Wv = Wv + d[n:]
        if abs(d).max() < 1e-11: break
    return phi, Wv, it

# ---------------- street ----------------
inS = street & ~inflow & ~lat & ~xkend_all
offS = ~street | xkend_all
nO = np.where(offS)[0]
pm = street[iL] & ~xkend[iL]; iLs = iL[pm]; iRs = iR[pm]
def street_system(k, u0, v0, w0x, w0y):
    Dxk = (Dx + 1j * dg(np.where(street, kap[k], 0.0))).tocsr()
    Lk = (Dxk @ Dxk + Dy @ Dy).tocsr()
    # unknowns [psi, a]
    Jpp = Lk.copy(); Jpa = Id.astype(complex)
    Jap = dg(w0x) @ Dy - dg(w0y) @ Dxk
    Jaa = 1j * k * Om * Id + dg(u0) @ Dxk + dg(v0) @ Dy - nu * Lk + dg(sig.astype(complex))
    rows = np.r_[nI, nL, nO, iLs, iRs]; rows = np.unique(rows)
    # psi rows
    Pp = sp.lil_matrix((n, n), dtype=complex); Pp[nI, nI] = 1; Pp[nO, nO] = 1
    nLs = nL[street[nL] & ~xkend[nL]]
    Rob = sp.lil_matrix((n, n), dtype=complex)
    for i in nLs:
        Rob[i, i] = np.sign(ef[i]) * abs(kap[k][i])
    Rob = Rob.tocsr() + sel(nLs, Dy)
    if LAT is not None: Rob = sp.csr_matrix((np.ones(len(nLs)), (nLs, nLs)), shape=(n, n)).astype(complex)
    nLo = np.setdiff1d(nL, nLs); Pp[nLo, nLo] = 1
    C = sp.lil_matrix((n, n), dtype=complex); C[iLs, iLs] = 1; C[iLs, iRs] = -1
    Cd = sp.csr_matrix((np.ones(len(iRs)), (iRs, iLs)), shape=(n, n)) @ DS - sel(iRs, DS)
    Jpp = rowreplace(Jpp, rows, Pp.tocsr() + Rob + C.tocsr() + Cd); Jpa = rowreplace(Jpa, rows, sp.csr_matrix((n, n)))
    Pa = sp.lil_matrix((n, n), dtype=complex); Pa[nI, nI] = 1; Pa[nL, nL] = 1; Pa[nO, nO] = 1
    Jaa = rowreplace(Jaa, rows, Pa.tocsr() + C.tocsr() + Cd); Jap = rowreplace(Jap, rows, sp.csr_matrix((n, n)))
    J = sp.bmat([[Jpp, Jpa], [Jap, Jaa]]).tocsc()
    sc = 1 / np.maximum(abs(J).max(axis=1).toarray().ravel(), 1e-300)
    if os.environ.get('DBG'):
        Jd = J.tocsr(); bad = ~np.isfinite(Jd.data); print('street k', k, 'nonfinite entries', bad.sum(), 'zero rows', int((abs(Jd).sum(1).A.ravel() == 0).sum()), 'u0 nan', int(np.isnan(u0).sum()), 'w0x nan', int(np.isnan(w0x).sum()), flush=True)
    Js = (dg(sc) @ J).tocsc()
    if os.environ.get('LU32', '0') == '1':              # 477: single-precision LU + iterative refinement in double (halves memory)
        lu0 = spl.splu(Js.astype(np.complex64), permc_spec=os.environ.get('LUPERM', 'COLAMD'))
        class _Ref:
            def __init__(s_, lu_, A_): s_.lu, s_.A = lu_, A_; s_.nnz = lu_.nnz   # 505: don't keep .L/.U copies (they double the factor memory)
            def solve(s_, b):
                z = s_.lu.solve(b.astype(np.complex64)).astype(complex)
                for _ in range(4):
                    r_ = b - s_.A @ z
                    if np.abs(r_).max() <= 1e-14 * max(np.abs(b).max(), 1e-300): break
                    z += s_.lu.solve(r_.astype(np.complex64)).astype(complex)
                return z
        lu = _Ref(lu0, Js)
    else: lu = spl.splu(Js, permc_spec=os.environ.get('LUPERM', 'COLAMD'))
    _nz = lu.nnz; print('LU k=%d: dim %d nnz(L+U) %.3e (%.2f GB)' % (k, J.shape[0], _nz, _nz * (8 if os.environ.get('LU32', '0') == '1' else 16) / 1e9), flush=True)
    return lu, sc, Dxk, rows
# 505 HSPLIT: psi_k = e^{-ikPhi} H_k + psi_k^loc.  H_k is harmonic and stored RAW (not demodulated): it carries the inflow and
# lateral (Biot-Savart) data, i.e. the irrotational far field that is not phase-locked to the wake.
# psi_k^loc solves Lap_k psi^loc = -a_k with homogeneous data.
HSPLIT = os.environ.get('HSPLIT', '0') == '1' and KW >= 1
Hk, Hxd, Hyd = {}, {}, {}
if HSPLIT:
    _L0 = (Dx @ Dx + Dy @ Dy).tocsr()
    _rowsH = np.unique(np.r_[nI, nL, nO, iLs, iRs])
    _P = sp.csr_matrix((np.ones(len(np.r_[nI, nL, nO])), (np.r_[nI, nL, nO], np.r_[nI, nL, nO])), shape=(n, n))
    _C = sp.lil_matrix((n, n)); _C[iLs, iLs] = 1; _C[iLs, iRs] = -1
    _Cd = sp.csr_matrix((np.ones(len(iRs)), (iRs, iLs)), shape=(n, n)) @ DS - sel(iRs, DS)
    _A = rowreplace(_L0, _rowsH, _P + _C.tocsr() + _Cd).tocsc()
    _sc = 1 / np.maximum(abs(_A).max(axis=1).toarray().ravel(), 1e-300); _luH = spl.splu((dg(_sc) @ _A).tocsc())
    _nLs = nL[street[nL] & ~xkend[nL]]
    for k in range(1, KW + 1):
        b = np.zeros(n, complex); b[nI] = ps_in[k]
        if LAT is not None: b[_nLs] = LAT['ps%d' % k][_nLs]
        Hk[k] = np.where(street, _luH.solve(b.real * _sc) + 1j * _luH.solve(b.imag * _sc), 0.0)
        ph = np.exp(-1j * Phi[k]); Hxd[k] = np.where(street, ph * (Dx @ Hk[k]), 0.0); Hyd[k] = np.where(street, ph * (Dy @ Hk[k]), 0.0)
        print('HSPLIT k=%d: |H| %.3e, |e^{-ikPhi} grad H| %.3e' % (k, abs(Hk[k]).max(), max(abs(Hxd[k]).max(), abs(Hyd[k]).max())), flush=True)
    del _luH, _A, _L0
def street_rhs(k, T):
    r = np.zeros(2 * n, complex)
    r[nI] = ps_in[k]; r[n:][nI] = om_in[k]
    if LAT is not None:
        nLs_ = nL[street[nL] & ~xkend[nL]]
        r[nLs_] = LAT['ps%d' % k][nLs_] * np.exp(-1j * Phi[k][nLs_])
    if HSPLIT:
        r[:n] = 0.0                                     # psi^loc: homogeneous inflow / lateral data
        r[n:] -= np.where(inS & ~np.isin(np.arange(n), np.r_[iLs, iRs]), w0x * Hyd[k] - w0y * Hxd[k], 0.0)
    ra = np.where(inS & ~np.isin(np.arange(n), np.r_[iLs, iRs]), -T, 0.0); r[n:] += ra
    if NUD is not None:
        r[n:] += np.where(inS & ~np.isin(np.arange(n), np.r_[iLs, iRs]), sig * NUD['om%d' % k] * np.exp(-1j * Phi[k]), 0.0)
    return r
def street_fields(a, ps, Dxk):
    f = {}
    for k in range(1, KW + 1):
        f[k] = (a[k], Dy @ ps[k] + (Hyd[k] if HSPLIT else 0), -(Dxk[k] @ ps[k]) - (Hxd[k] if HSPLIT else 0), Dxk[k] @ a[k], Dy @ a[k])
        f[-k] = tuple(np.conj(v) for v in f[k])
    return f
def triads(f):
    T = {}
    for k in range(1, KW + 1):
        s_ = np.zeros(n, complex)
        for j in range(-KW, KW + 1):
            l = k - j
            if j == 0 or l == 0 or abs(l) > KW: continue
            pj = Phi[abs(j)] * np.sign(j); pl = Phi[abs(l)] * np.sign(l)
            s_ += (f[j][1] * f[l][3] + f[j][2] * f[l][4]) * np.exp(1j * (pj + pl - Phi[k]))
        T[k] = np.where(street, s_, 0.0)
    return T
def reynolds(f):
    return -2 * np.real(sum(np.conj(f[k][1]) * f[k][3] + np.conj(f[k][2]) * f[k][4] for k in range(1, KW + 1)))

phi = np.zeros(n); Wv = np.zeros(n)
for i in range(ns): phi[i * ne:(i + 1) * ne] = phi_in; Wv[i * ne:(i + 1) * ne] = W_in
Src = np.zeros(n); a = {k: np.zeros(n, complex) for k in range(1, KW + 1)}; ps = {k: np.zeros(n, complex) for k in a}
def _bary(xn, xe):
    m_ = len(xn) - 1; w = (-1.0) ** np.arange(m_ + 1); w[0] *= .5; w[-1] *= .5
    D_ = xe[:, None] - xn[None, :]; hit = np.isclose(D_, 0, atol=1e-13); M_ = w / np.where(hit, 1, D_); M_ = M_ / M_.sum(1, keepdims=True)
    for i_, j_ in zip(*np.nonzero(hit)): M_[i_] = 0; M_[i_, j_] = 1
    return M_
def _ph(key):
    # demodulated street fields carry e^{-ik Phi}; Phi starts at X0, so moving the origin shifts the phase by a constant
    if key[0] not in 'ap' or not key[-1].isdigit() or key.startswith('phi') or XE[0] == float(_Wm['XE'][0]): return 1.0
    C_ = quad(lambda z: -Om / (1 - UC0 * np.sqrt(130.0 / z)), XE[0], float(_Wm['XE'][0]))[0]
    return np.exp(-1j * int(key[-1]) * C_)
def _interp_from(R, key):
    # spectral interpolation of a dump field onto this grid; old domains may be split (each new domain lies inside one old domain)
    neO = len(R['eta']); Me_ = _bary(R['te'], te); A_ = R[key].reshape(-1, neO); out_ = np.zeros((ns, ne), dtype=R[key].dtype)
    XEo = [float(v) for v in R['XE']]
    for d_ in range(len(first)):
        lo_, hi_ = (XE[d_], XE[d_ + 1]) if d_ < len(XE) - 1 else (XE[-1], np.inf)
        if lo_ < XEo[0] - 1e-9:                         # domain upstream of the old origin: copy the old inflow column
            fo = int(R['first'][0]); out_[first[d_]:last[d_] + 1] = (A_[fo] @ Me_.T)[None, :] * _ph(key); continue
        do = (len(XEo) - 1) if not np.isfinite(hi_) else max(i for i in range(len(XEo) - 1) if XEo[i] <= lo_ + 1e-9)
        fo, lo = int(R['first'][do]), int(R['last'][do])
        sn = s1[first[d_]:last[d_] + 1] + np.log(XE[0] / XEo[0]); so = R['s1'][fo:lo + 1]
        if not np.isfinite(hi_): sn, so = [-np.cos(np.pi * np.arange(len(v)) / (len(v) - 1)) for v in (sn, so)]   # 901: last domain has a node at x = inf; interpolate in the Chebyshev variable (same map LL)
        Ms_ = np.eye(len(sn)) if (len(sn) == len(so) and np.allclose(sn, so, equal_nan=True)) else _bary(so, sn)
        out_[first[d_]:last[d_] + 1] = (Ms_ @ A_[fo:lo + 1] @ Me_.T) * _ph(key)
    return out_.ravel()
if os.environ.get('WARM'):                              # 505: warm start from a previous dump (same grid, or interpolated if the grid differs)
    _Wm = np.load(os.environ['WARM'], allow_pickle=True)
    _same = _Wm['phi'].shape == (n,) and list(map(float, _Wm['XE'])) == list(map(float, XE))
    _g = (lambda kk: _Wm[kk].copy()) if _same else (lambda kk: _interp_from(_Wm, kk))
    phi, Wv = _g('phi'), _g('Wv')
    for k in range(1, KW + 1):
        if 'a%d' % k in _Wm.files: a[k] = np.where(street, _g('a%d' % k), 0).astype(complex); ps[k] = np.where(street, _g('ps%d' % k), 0).astype(complex)
        if HSPLIT and 'H%d' % k not in _Wm.files: ps[k] = np.where(street, ps[k] - np.exp(-1j * Phi[k]) * Hk[k], 0.0)   # old full psi -> psi^loc
    _Dk = {k: (Dx + 1j * dg(np.where(street, kap[k], 0.0))).tocsr() for k in range(1, KW + 1)}
    Src = np.where(street, reynolds(street_fields(a, ps, _Dk)), 0.0); del _Dk
print('n = %d nodes (ns %d, ne %d)' % (n, ns, ne), flush=True)
if os.environ.get('RESID'):                             # 505: off-node strong residual of a converged dump, spectrally interpolated to THIS grid
    _R = np.load(os.environ['RESID'], allow_pickle=True)
    def _bary(xn, xe):
        m_ = len(xn) - 1; w = (-1.0) ** np.arange(m_ + 1); w[0] *= .5; w[-1] *= .5
        D_ = xe[:, None] - xn[None, :]; hit = np.isclose(D_, 0, atol=1e-13); M_ = w / np.where(hit, 1, D_); M_ = M_ / M_.sum(1, keepdims=True)
        for i_, j_ in zip(*np.nonzero(hit)): M_[i_] = 0; M_[i_, j_] = 1
        return M_
    neO = len(_R['eta']); Me_ = _bary(_R['te'], te)
    _interp = lambda key: _interp_from(_R, key)
    phi, Wv = _interp('phi'), _interp('Wv')
    for k in range(1, KW + 1):
        a[k] = np.where(street, _interp('a%d' % k), 0); ps[k] = np.where(street, _interp('ps%d' % k), 0)
        if HSPLIT and 'H%d' % k in _R.files:
            Hk[k] = np.where(street, _interp('H%d' % k), 0); ph_ = np.exp(-1j * Phi[k])
            Hxd[k] = np.where(street, ph_ * (Dx @ Hk[k]), 0.0); Hyd[k] = np.where(street, ph_ * (Dy @ Hk[k]), 0.0)
    Dk_ = {k: (Dx + 1j * dg(np.where(street, kap[k], 0.0))).tocsr() for k in range(1, KW + 1)}
    fS = street_fields(a, ps, Dk_); Src = np.where(street, reynolds(fS), 0.0); T_ = triads(fS)
    om0 = ix * Wv; u0 = 1 + eps * (B @ phi); v0 = -(Dx @ phi); w0x, w0y = Dx @ om0, Dy @ om0
    Bp, Ap, BW, AW = B @ phi, A @ phi, B @ Wv, AmI @ Wv
    R1 = B2 @ phi + NX * (AmI @ Ap) + nu * Wv
    R2 = (1 + eps * Bp) * AW - eps * Ap * BW - B2 @ Wv - NX * ((A - 2 * Id) @ AW) - x2 * Src + sig * (Wv - NUD['W_g'] if NUD is not None else 0)
    bc = np.zeros(n, bool); bc[np.r_[nI, nL, nF, iL, iR]] = True
    intr = fin & ~bc; bands = list(zip(XE[:-1], XE[1:]))
    res = {'R1': np.where(intr, R1, 0), 'R2/x2': np.where(intr, R2 / np.maximum(x2, 1), 0)}
    intS = inS & ~np.isin(np.arange(n), np.r_[iLs, iRs])
    for k in range(1, KW + 1):
        Lk_ = (Dk_[k] @ Dk_[k] + Dy @ Dy)
        ra_ = (1j * k * Om * a[k] + u0 * (Dk_[k] @ a[k]) + v0 * (Dy @ a[k]) - nu * (Lk_ @ a[k]) + sig * a[k]
               + w0x * (Dy @ ps[k]) - w0y * (Dk_[k] @ ps[k]) + T_[k])
        if HSPLIT and Hk: ra_ = ra_ + w0x * Hyd[k] - w0y * Hxd[k]
        if NUD is not None: ra_ = ra_ - sig * NUD['om%d' % k] * np.exp(-1j * Phi[k])
        res['a%d' % k] = np.where(intS, ra_, 0); res['ps%d' % k] = np.where(intS, Lk_ @ ps[k] + a[k], 0)
        if os.environ.get('RESTERMS') and k == int(os.environ['RESTERMS']):
            _tt = np.clip((np.where(fin, xf, XNz) - X0) / (XNz - X0), 0, 1); _w = 1 - (1 - _tt) ** 3 * (1 + 3 * _tt + 6 * _tt ** 2)
            _m = np.where(intS & (np.where(fin, xf, 0) < XNz), abs(ra_) * _w, 0); i0 = int(np.argmax(_m))
            terms = dict(iwk=1j * k * Om * a[k], adv=u0 * (Dk_[k] @ a[k]) + v0 * (Dy @ a[k]), visc=-nu * (Lk_ @ a[k]), nud=sig * a[k] - (sig * NUD['om%d' % k] * np.exp(-1j * Phi[k]) if NUD is not None else 0),
                         psi=w0x * (Dy @ ps[k]) - w0y * (Dk_[k] @ ps[k]), H=(w0x * Hyd[k] - w0y * Hxd[k]) if HSPLIT else 0 * a[k], tri=T_[k])
            print('RESTERMS k=%d at x=%.2f eta=%.2f |res| %.2e: ' % (k, xf[i0], ef[i0], abs(ra_[i0])) + ' '.join('%s %.2e' % (kk, abs(v[i0])) for kk, v in terms.items()), flush=True)
    _t = np.clip((np.where(fin, xf, XNz) - X0) / max(XNz - X0, 1e-9), 0, 1); wgt = 1 - (1 - _t) ** 3 * (1 + 3 * _t + 6 * _t ** 2)   # (1 - chi)
    for kk in list(res): xm_ = xf[np.argmax(abs(res[kk]) * fin)]; print('RESMAX %s at x=%.1f eta=%.2f' % (kk, xm_, ef[np.argmax(abs(res[kk]) * fin)]))
    if os.environ.get('DUMPRES'): np.savez(os.environ['DUMPRES'], xf=xf, yv=yv, ef=ef, Phi1=Phi1, ns=ns, ne=ne, **res)
    for kk in list(res): res[kk] = res[kk] * wgt
    bands = [(40, 45), (45, 50), (50, 55), (55, 60)] + bands[1:]
    for (x0_, x1_) in bands:
        m_ = fin & (np.where(fin, xf, -1) >= x0_) & (np.where(fin, xf, -1) <= x1_)
        if os.environ.get('RESL2'):
            XX = np.where(fin, xf, np.nan).reshape(ns, ne); YY = yv.reshape(ns, ne)
            dxA = np.abs(np.gradient(XX, axis=0)); dyA = np.abs(np.gradient(YY, axis=1)); wA = np.nan_to_num(dxA * dyA).ravel()
            edge = np.abs(ef) > 0.9 * EM
            print('RESL2 x in [%g, %g]: ' % (x0_, x1_) + ' '.join('%s %.1e' % (kk, np.sqrt((abs(v[m_]) ** 2 * wA[m_]).sum())) for kk, v in res.items())
                  + ' | edge(|eta|>0.9EM) ps1 %.1e  interior ps1 %.1e' % (np.sqrt((abs(res['ps1'][m_ & edge]) ** 2 * wA[m_ & edge]).sum()), np.sqrt((abs(res['ps1'][m_ & ~edge]) ** 2 * wA[m_ & ~edge]).sum())), flush=True)
        print('RES x in [%g, %g]: ' % (x0_, x1_) + ' '.join('%s %.1e' % (kk, abs(v[m_]).max()) for kk, v in res.items()), flush=True)
    sys.exit(0)
import gc as _gc
sysk = None
for outer in range(OUTER):
    sysk = None; lu = Lop = Jv = Gmap = z = None; _gc.collect()   # 477/505: drop last outer's LUs before refactoring (peak memory)
    phi, Wv, itm = solve_mean(Src, phi, Wv)
    om0 = ix * Wv; u0 = 1 + eps * (B @ phi); v0 = -(Dx @ phi); w0x, w0y = Dx @ om0, Dy @ om0
    sysk = {}
    import ctypes as _ct
    try: _trim = _ct.CDLL('libc.so.6').malloc_trim
    except Exception: _trim = lambda *a_: None
    for k in range(1, KW + 1): sysk[k] = street_system(k, u0, v0, w0x, w0y); _gc.collect(); _trim(0)   # 505: give freed factorization workspace back
    Dxk = {k: sysk[k][2] for k in sysk}
    for pic in range(int(os.environ.get('NPIC', 80))):
        f = street_fields(a, ps, Dxk); T = triads(f); dmax = 0
        for k in range(1, KW + 1):
            lu, sc, _, _ = sysk[k]
            z = lu.solve(street_rhs(k, T[k]) * sc)
            dmax = max(dmax, abs(z[n:] - a[k]).max()); bR = float(os.environ.get('RELAX', 1)); ps[k], a[k] = (1 - bR) * ps[k] + bR * z[:n], (1 - bR) * a[k] + bR * z[n:]
        if os.environ.get('PICLOG'): print('  pic %d dmax %.3e' % (pic, dmax), flush=True)
        if dmax < 1e-12 or not np.isfinite(dmax): break
    if os.environ.get('STREET_NK'):                       # 505: Newton-Krylov on a - G(a); Picard G has eigenvalues outside the unit disc for X0=40
        def Gmap(v):
            aa = {k: v[(k - 1) * 2 * n:(k - 1) * 2 * n + n] for k in range(1, KW + 1)}; pp = {k: v[(k - 1) * 2 * n + n:k * 2 * n] for k in range(1, KW + 1)}
            T_ = triads(street_fields(aa, pp, Dxk)); out = np.empty_like(v)
            for k in range(1, KW + 1):
                lu, sc, _, _ = sysk[k]; z = lu.solve(street_rhs(k, T_[k]) * sc)
                out[(k - 1) * 2 * n:(k - 1) * 2 * n + n] = z[n:]; out[(k - 1) * 2 * n + n:k * 2 * n] = z[:n]
            return out
        pack = lambda: np.concatenate([np.r_[a[k], ps[k]] for k in range(1, KW + 1)])
        R2c = lambda c: np.r_[c.real, c.imag]; C2r = lambda r_: r_[:len(r_) // 2] + 1j * r_[len(r_) // 2:]
        v = pack()
        for nit in range(12):
            Fv = v - Gmap(v); nFv = abs(Fv).max(); print('  NK %d |F| %.3e' % (nit, nFv), flush=True)
            if nFv < 1e-11: break
            h = 1e-7 * max(1.0, abs(v).max())
            def Jv(d_, v=v, Gv=v - Fv):
                dc = C2r(d_); nd = abs(dc).max()
                if nd == 0: return np.zeros_like(d_)
                return R2c(dc - (Gmap(v + h * dc / nd) - Gv) * nd / h)
            N2 = 2 * len(v); Lop = spl.LinearOperator((N2, N2), matvec=Jv, dtype=float)
            dv, info = spl.gmres(Lop, -R2c(Fv), rtol=1e-3, restart=40, maxiter=3)
            v = v + C2r(dv)
        for k in range(1, KW + 1): a[k] = v[(k - 1) * 2 * n:(k - 1) * 2 * n + n]; ps[k] = v[(k - 1) * 2 * n + n:k * 2 * n]
    f = street_fields(a, ps, Dxk); Snew = np.where(street, reynolds(f), 0.0)
    dS = abs(Snew - Src).max(); bS = float(os.environ.get('RELAXS', 1))
    mA = int(os.environ.get('ANDERSON', 0))             # 505: Anderson mixing on the Reynolds source (outer map has |mu| >~ 1 at KW=6, X0=40)
    if mA > 0:
        _H = globals().setdefault('_AND_H', []); _H.append((Src.copy(), Snew - Src)); del _H[:-(mA + 1)]
        if len(_H) > 1:
            Fk = _H[-1][1]; dF = np.array([_H[i + 1][1] - _H[i][1] for i in range(len(_H) - 1)]).T; dX = np.array([_H[i + 1][0] - _H[i][0] for i in range(len(_H) - 1)]).T
            gam = np.linalg.lstsq(dF, Fk, rcond=1e-10)[0]
            Src = Src + bS * Fk - (dX + bS * dF) @ gam
        else: Src = Src + bS * (Snew - Src)
    else: Src = (1 - bS) * Src + bS * Snew
    print('outer %d: mean its %d, street its %d, |dSrc| %.3e' % (outer, itm, pic, dS), flush=True)
    if dS < 1e-11: break

# probes: interpolate within the domain containing xt
def at(field, xt, et):
    st = np.log(xt / X0); d = np.searchsorted(XE, xt) - 1; d = min(max(d, 0), len(XE) - 1)
    idx = np.arange(first[d], last[d] + 1); sd = s1[idx]
    if d < len(XE) - 1:
        tt = 2 * (st - sd[0]) / (sd[-1] - sd[0]) - 1
    else:
        u = st - np.log(XE[d] / X0); tt = (u - LL) / (u + LL)
    Nn = len(idx) - 1; tn = -np.cos(np.pi * np.arange(Nn + 1) / Nn)
    F = field.reshape(ns, ne)[idx]
    w = np.r_[0.5, np.ones(Nn - 1), 0.5] * (-1) ** np.arange(Nn + 1); dd = tt - tn
    col = F[np.argmin(abs(dd))] if np.any(abs(dd) < 1e-14) else (w / dd) @ F / np.sum(w / dd)
    w2 = np.r_[0.5, np.ones(NE - 1), 0.5] * (-1) ** np.arange(NE + 1); d2 = eta2t(et) - te
    return col[np.argmin(abs(d2))] if np.any(abs(d2) < 1e-14) else np.sum(w2 * col / d2) / np.sum(w2 / d2)
for xt in ([130, 200, 500, 1000, 1500] if KW >= 2 else []):
    eph = np.exp(1j * quad(lambda z: -Om / (1 - UC0 * np.sqrt(130.0 / z)), X0, xt)[0])
    e1 = 1.0 / np.sqrt(nu * xt)
    w1 = at(a[1], xt, e1) * eph; w2 = at(a[2], xt, e1) * eph ** 2
    print('PROBE x=%5d y=1: om1=%+.7e%+.7ej |om1|=%.7e |om2|=%.4e x*om0(eta=1)=%.7e' % (xt, w1.real, w1.imag, abs(w1), abs(w2), at(Wv, xt, 1.0)))
P = phi.reshape(ns, ne); print('deficit at inf %.7f  (inflow %.7f)' % (P[-1, -1] - P[-1, 0], P[0, -1] - P[0, 0]))
if os.environ.get('DUMP'):
    np.savez(os.environ['DUMP'], xf=xf, ef=ef, s1=s1, eta=eta, te=te, EMAP=BM, first=first, last=last, XE=np.array(XE), LL=LL, ND=ND, NDL=NDL, NE=NE, EM=EM,
             Wv=Wv, phi=phi, Phi1=Phi1, KW=KW, **{'a%d' % k: a[k] for k in a}, **{'ps%d' % k: ps[k] for k in ps}, **{'H%d' % k: Hk[k] for k in Hk})
