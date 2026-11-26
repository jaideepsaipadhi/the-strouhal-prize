"""442: wake lift for gal.  usage: liftbuild.py W.npz X0W SIZE OUT.npz [ML]

The lift is defined by its vorticity  zeta_L = chi(x) sigma(eta) zeta_W  (W's resolved wake vorticity, all harmonics
k <= KW of the W file), restricted to r <= R = 100, and psi_L is its EXACT polar Biot-Savart potential on [r_lo, R]:
    psi_m(r) = (1 / 2|m|) int_{r_lo}^{R} (r_< / r_>)^{|m|} zeta_m(s) s ds          (m != 0)
    psi_0'(r) = -(1/r) int_{r_lo}^{r} zeta_0(s) s ds,  psi_0(r) = int_{r_lo}^{r} psi_0'   (m = 0)
so Delta psi_L = -zeta_L holds exactly mode by mode.  Output: for every gal quadrature radius rq and harmonic k,
the angular coefficients (|m| <= ML) of psi_L and its r-derivatives d = 0..3 (d = 2, 3 from the ODE), plus the same at
r = R (trace) -- arrays P (4, 2K+1, 2ML+1, nq), PT (4, 2K+1, 2ML+1).
chi: 0 for x < X0W + 1, smooth C^inf step to 1 at X0W + 6;  sigma: 1 for |eta| <= 5, smooth step to 0 at |eta| = 7.5.
Harmonic convention: field(t, theta) = sum_k sum_m c[k, m] e^{i(k Omega t + m theta)} with c[-k, -m] = conj(c[k, m])."""
import os, sys, numpy as np
wf, X0W, size, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
ML = int(sys.argv[5]) if len(sys.argv) > 5 else 384
os.environ['GAL_R'] = os.environ.get('LIFT_R', '100')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/../gal')
import gal_core as gc
C = gc._core_for(size); K = C.K; rq = np.asarray(C.rq, float); R = float(os.environ.get('LIFT_R', '100')); nu = 0.04
Wd = np.load(wf); s1, first, last, XE = Wd['s1'], Wd['first'], Wd['last'], Wd['XE']; NEw = int(Wd['NE']); eta = Wd['eta']
ns, ne = len(s1), NEw + 1
KW = max(int(k[2:]) for k in Wd.files if k.startswith('ps') and k[2:].isdigit())
Phi = Wd['Phi1'].reshape(ns, ne)[:, 0]

def step(t):   # C^inf 0 -> 1 on [0, 1]
    t = np.clip(t, 0, 1); a = np.where(t > 0, np.exp(-1 / np.maximum(t, 1e-300)), 0); b = np.where(t < 1, np.exp(-1 / np.maximum(1 - t, 1e-300)), 0)
    return a / (a + b)

def bary_w(xn, x):   # Chebyshev(-Lobatto) barycentric weights: rows = points
    N = len(xn) - 1; w = np.r_[0.5, np.ones(N - 1), 0.5] * (-1) ** np.arange(N + 1)
    d = x[:, None] - xn[None, :]; hit = np.abs(d) < 1e-14; d[hit] = 1e-14
    W = w / d; W /= W.sum(1, keepdims=True); return W

_PT = [tuple(map(float, p.split(':'))) for p in os.environ.get('LIFT_PHASE', '').split(',') if p]
def _phc(x):   # 442b: phase correction of W's street (radians per harmonic order), piecewise linear in x
    if not _PT: return 0.0
    xs, ps = zip(*_PT); return np.interp(x, xs, ps)
FIELDS = {0: Wd['Wv'].reshape(ns, ne)}
for k in range(1, KW + 1): FIELDS[k] = Wd['a%d' % k].reshape(ns, ne)
def zeta_W(x, y):
    """dict k -> complex vorticity coefficient (time harmonic k) at points (x, y) inside the strip; 0 outside."""
    outd = {k: np.zeros(len(x), complex) for k in FIELDS}
    et = y / np.sqrt(nu * x); ok = (x >= X0W) & (np.abs(et) <= eta.max())
    st = np.log(np.where(ok, x, X0W) / X0W); dom = np.clip(np.searchsorted(XE, x) - 1, 0, len(XE) - 1)
    for d in np.unique(dom[ok]):
        sel = np.nonzero(ok & (dom == d))[0]; idx = np.arange(first[d], last[d] + 1); sd = s1[idx]
        if not np.all(np.isfinite(sd)): continue
        tt = 2 * (st[sel] - sd[0]) / (sd[-1] - sd[0]) - 1; tn = 2 * (sd - sd[0]) / (sd[-1] - sd[0]) - 1
        Ws = bary_w(tn, tt); We = bary_w(eta, et[sel]); ph = Ws @ Phi[idx]
        for k, F in FIELDS.items():
            v = np.einsum('pe,pe->p', Ws @ F[idx], We)
            outd[k][sel] = v / x[sel] if k == 0 else v * np.exp(1j * k * (ph + _phc(x[sel])))
    return outd

def zeta_L_modes(r, NT):
    """angular coefficients (|m| <= ML) of zeta_L on the circle r, all k: (2K+1, 2ML+1) complex."""
    th = 2 * np.pi * np.arange(NT) / NT; x, y = r * np.cos(th), r * np.sin(th)
    et = y / np.sqrt(nu * np.maximum(x, 1e-9)); live = (x >= X0W) & (np.abs(et) < float(os.environ.get('LIFT_SB', 7.5)))
    out_ = np.zeros((2 * K + 1, 2 * ML + 1), complex)
    if not live.any(): return out_
    _cw = float(os.environ.get('LIFT_CW', 5)); _sa = float(os.environ.get('LIFT_SA', 5)); _sb = float(os.environ.get('LIFT_SB', 7.5))
    cut = step((x[live] - X0W - 1) / _cw) * (1 - step((np.abs(et[live]) - _sa) / (_sb - _sa)))
    z = zeta_W(x[live], y[live]); mm = np.arange(-ML, ML + 1)
    E = np.exp(-1j * np.outer(mm, th[live])) / NT
    for k, v in z.items():
        if k > K: continue
        cm = E @ (cut * v)
        if k == 0: out_[K] = cm.real if False else cm
        else:
            out_[K + k] = cm
            out_[K - k] = np.conj(cm[::-1])   # c[-k, -m] = conj(c[k, m]) (W's k-field is the e^{+ik Omega t} coefficient)
    if 0 in z: out_[K] = 0.5 * (out_[K] + np.conj(out_[K][::-1]))   # k = 0 real field
    return out_

NT = 4 * ML + 4
r_lo = X0W + 1.0
# radial grid for the Green's integrals (Gauss-Legendre panels, panel width 0.5)
edges = np.arange(r_lo, R + 1e-9, 0.5); edges[-1] = R
gx, gw = np.polynomial.legendre.leggauss(8)
sg = np.concatenate([(a + b) / 2 + (b - a) / 2 * gx for a, b in zip(edges[:-1], edges[1:])])
wgt = np.concatenate([(b - a) / 2 * gw for a, b in zip(edges[:-1], edges[1:])])
print('lift: KW %d  ML %d  NT %d  radial nodes %d  quad radii %d' % (KW, ML, NT, len(sg), len(rq)), flush=True)
Z = np.array([zeta_L_modes(s, NT) for s in sg])            # (ns, 2K+1, 2ML+1)
print('zeta_L sampled; max |zeta_L| coeff %.3e' % abs(Z).max(), flush=True)
KF = K; KSL = slice(K - KW, K + KW + 1); Z = np.ascontiguousarray(Z[:, KSL])   # only harmonics W carries
mm = np.abs(np.arange(-ML, ML + 1)).astype(float)
# ---- panel interpolant of zeta_m(s) (degree 7 per panel) -> fine grid with exact exponential-kernel product integration
npan = len(edges) - 1
def interp_Z(sv, der=0):
    """zeta (der=0) or zeta' (der=1) at radii sv from the panel Legendre interpolants: (len(sv), 2K+1, 2ML+1)."""
    sv = np.atleast_1d(sv); p = np.clip(np.searchsorted(edges, sv, side='right') - 1, 0, npan - 1)
    out = np.zeros((len(sv),) + Z.shape[1:], complex)
    V = np.polynomial.legendre.legvander(gx, 7); Vi = np.linalg.inv(V)
    for q in np.unique(p):
        sel = np.nonzero(p == q)[0]; a_, b_ = edges[q], edges[q + 1]; t = 2 * (sv[sel] - a_) / (b_ - a_) - 1
        coef = np.einsum('ij,jkm->ikm', Vi, Z[q * 8:(q + 1) * 8])        # Legendre coefficients per (k, m)
        if der == 0: T = np.polynomial.legendre.legvander(t, 7)
        else:
            T = np.stack([np.polynomial.legendre.legval(t, np.polynomial.legendre.legder(np.eye(8)[j])) for j in range(8)], 1) * 2 / (b_ - a_)
        out[sel] = np.einsum('pi,ikm->pkm', T, coef)
    return out
DS_ = float(os.environ.get('LIFT_DS', 0.02))
sf = np.unique(np.concatenate([np.arange(r_lo, R, DS_), [R], rq[(rq > r_lo) & (rq < R)]]))
gF = interp_Z(sf) * sf[:, None, None]                        # g(s) = s zeta_m(s)
print('fine grid %d' % len(sf), flush=True)
nf_ = len(sf); Jin = np.zeros((nf_,) + gF.shape[1:], complex); Kout = np.zeros_like(Jin)
mmk = mm[None, :]
def step_w(s0, s1, a):
    """weights (w0, w1) with int_{s0}^{s1} (s/s1)^a g(s) ds ~= w0 g(s0) + w1 g(s1) for g linear (a >= 0 array)."""
    h = s1 - s0; L = np.log(s1 / s0); q = np.exp(-a * L)            # (s0/s1)^a
    # substitute s = s1 e^{-u}: int_0^L e^{-(a+1)u} s1 g(s1 e^{-u}) du, g linear in s
    E1 = (1 - np.exp(-(a + 1) * L)) / (a + 1); E2 = (1 - np.exp(-(a + 2) * L)) / (a + 2)
    I0 = s1 * E1; I1 = s1 * s1 * E2                                   # int (s/s1)^a ds, int (s/s1)^a s ds
    w1 = (I1 - s0 * I0) / h; w0 = I0 - w1
    return w0, w1, q
for i in range(1, nf_):
    w0, w1, q = step_w(sf[i - 1], sf[i], mmk)
    Jin[i] = q * Jin[i - 1] + w0 * gF[i - 1] + w1 * gF[i]
def step_w_out(s0, s1, a):
    """int_{s0}^{s1} (s0/s)^a g(s) ds weights; returns (w0, w1, q = (s0/s1)^a)."""
    h = s1 - s0; L = np.log(s1 / s0)
    E1 = (1 - np.exp(-(a - 1) * L)) / np.where(a == 1, 1, a - 1); E1 = np.where(a == 1, L, E1)
    E0 = (1 - np.exp(-(a - 2) * L)) / np.where(a == 2, 1, a - 2); E0 = np.where(a == 2, L, E0)
    I0 = s0 * E1; I1 = s0 * s0 * E0                                   # int (s0/s)^a ds, int (s0/s)^a s ds
    w1 = (I1 - s0 * I0) / h; w0 = I0 - w1
    return w0, w1, np.exp(-a * L)
for i in range(nf_ - 2, -1, -1):
    w0, w1, q = step_w_out(sf[i], sf[i + 1], mmk)
    Kout[i] = q * Kout[i + 1] + w0 * gF[i] + w1 * gF[i + 1]
mp_ = np.where(mm > 0, mm, 1.0)
PSI = np.where(mm > 0, (Jin + Kout) / (2 * mp_), 0); DPSI = np.where(mm > 0, 0.5 * (-Jin + Kout) / sf[:, None, None], 0)
DPSI[:, :, ML] = -Jin[:, :, ML] / sf[:, None]                 # m = 0
for i in range(1, nf_):                                        # psi_0 = int psi_0' (trapezoid on the fine grid)
    PSI[i, :, ML] = PSI[i - 1, :, ML] + 0.5 * (sf[i] - sf[i - 1]) * (DPSI[i, :, ML] + DPSI[i - 1, :, ML])
def at_r(r):
    """psi, psi' at r: exact grid point if r in the fine grid, else the interior harmonic continuation (r <= r_lo)."""
    if r >= r_lo:
        i = np.searchsorted(sf, r); i = min(i, nf_ - 1); assert abs(sf[i] - r) < 1e-9, r
        return PSI[i].copy(), DPSI[i].copy()
    # r < r_lo: zeta = 0 inside; psi_m = (r/r_lo)^|m| Kout(r_lo) / (2|m|), m = 0 component constant 0
    q = (r / r_lo) ** mm[None, :]
    return np.where(mm > 0, q * Kout[0] / (2 * mp_), 0), np.where(mm > 0, 0.5 * q * Kout[0] / r, 0)
def psi_at(r): return at_r(r)
def psi0_m0(r): return at_r(r)[0][:, ML]
RHO_A = float(os.environ.get('RHO_A', 2.0))      # psi_L = rho(r) psi_BS, rho: 0 at r <= RHO_A -> 1 at r >= r_lo
def rho_d(r):
    """rho and its first three r-derivatives (C^inf step; derivatives by complex-step-free central differences)."""
    f = lambda t: step((t - RHO_A) / (r_lo - RHO_A)); h = 1e-3
    v = [f(r + j * h) for j in (-2, -1, 0, 1, 2)]
    return np.array([v[2], (v[3] - v[1]) / (2 * h), (v[3] - 2 * v[2] + v[1]) / h ** 2, (v[4] - 2 * v[3] + 2 * v[1] - v[0]) / (2 * h ** 3)])
def derivs_bs(r):
    psi, dpsi = psi_at(r); psi[:, ML] = psi0_m0(r) if r > r_lo else 0
    h = 1e-3 * max(r, 1.0)
    if r > r_lo:
        z = interp_Z(r)[0]; zp = interp_Z(r, 1)[0]
    else:
        z = zp = 0.0
    m2 = (np.arange(-ML, ML + 1) ** 2)[None, :]
    d2 = -z - dpsi / r + m2 * psi / r ** 2
    d3 = -zp - d2 / r + dpsi / r ** 2 + m2 * dpsi / r ** 2 - 2 * m2 * psi / r ** 3
    return np.stack([psi, dpsi, d2, d3])
def derivs(r):
    full = np.zeros((4, 2 * KF + 1, 2 * ML + 1), complex)
    if r <= RHO_A: return full
    full[:, KSL] = derivs_s(r); return full
def derivs_s(r):
    q = derivs_bs(r); g = rho_d(r)
    if g[0] == 1 and r > r_lo + 1e-9: return q
    return np.stack([g[0] * q[0], g[1] * q[0] + g[0] * q[1], g[2] * q[0] + 2 * g[1] * q[1] + g[0] * q[2],
                     g[3] * q[0] + 3 * g[2] * q[1] + 3 * g[1] * q[2] + g[0] * q[3]])

P = np.zeros((4, 2 * K + 1, 2 * ML + 1, len(rq)), complex)
for i, r in enumerate(rq):
    P[..., i] = derivs(r)
PT = derivs(R)
ML2 = int(os.environ.get('LIFT_ML_OUT', ML)); KS2 = slice(K - KW, K + KW + 1); ms2 = slice(ML - ML2, ML + ML2 + 1)
np.savez(out, P=P[:, KS2, ms2], PT=PT[:, KS2, ms2], rq=rq, ML=ML2, K=KW, X0W=X0W, KW=KW, R=R)
# fine radial table for evaluation at arbitrary radii (liftlib.py): every 5th fine-grid node from r_lo, 0.1 inside
rf = np.unique(np.concatenate([np.arange(RHO_A, r_lo, 0.1), sf[::5], [R]]))
FT = np.array([derivs_s(r) if r > RHO_A else np.zeros((4, 2 * KW + 1, 2 * ML + 1), complex) for r in rf])[:, :, :, ms2]
np.savez(out.replace('.npz', '_fine.npz'), F=FT.astype(np.complex64), rf=rf, ML=ML2, KW=KW)
print('wrote', out, ' max|psi_L| %.3e  max|psi_L at R| %.3e' % (abs(P[0]).max(), abs(PT[0]).max()))
