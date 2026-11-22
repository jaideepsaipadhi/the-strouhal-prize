"""489 (integrator stage 1): spectral time-domain linearised vorticity solver about the orbit.
    d_t w + U(t).grad w + u(w).grad Om(t) = nu Lap w,   Lap psi = -w,   psi = psi_r = 0 at r = 1,
on 1 <= r <= RO (Chebyshev in r, Fourier in theta), sponge on [RS, RO] as in floq.py (for cross-validation).
CN diffusion + AB2 (explicit) advection/coupling; wall vorticity by the influence-matrix method per Fourier mode.
Orbit coefficients from the harmonics |k| <= KO (time-domain L(t) = sum_k L_k e^{ik Om t}).
usage: integ1.py ORBIT SIZE LIFT_FINE   env NR NT RO DT NEV"""
import os, sys, time, numpy as np
from scipy.linalg import lu_factor, lu_solve
from scipy.sparse.linalg import LinearOperator, eigs
orb, size, lf = sys.argv[1:4]
NR, NT = int(os.environ.get('NR', 64)), int(os.environ.get('NT', 160)); RO = float(os.environ.get('RO', 40)); RS = 0.75 * RO
nu = 0.04; KO = int(os.environ.get('KO', 4))
os.environ.update(GAL_R='100', ORB=orb, SIZE=size, GAL_WAKELIFT_FINE=lf)
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s1.py')}; exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
Om = float(np.load(orb)['x'][-1]); T = 2 * np.pi / Om
DT = float(os.environ.get('DT', 0.01)); NS = int(np.ceil(T / DT)); dt = T / NS
# Chebyshev in xi, algebraic map clustering at the wall: r = 1 + (RO-1) * (1+xi)^2/4  (dense near r=1)
def cheb(N):
    x = np.cos(np.pi * np.arange(N + 1) / N); c = np.r_[2, np.ones(N - 1), 2] * (-1) ** np.arange(N + 1)
    X = np.tile(x, (N + 1, 1)).T; dX = X - X.T; D = np.outer(c, 1 / c) / (dX + np.eye(N + 1)); D -= np.diag(D.sum(1)); return D, x
Dx, xi = cheb(NR)                                       # xi from +1 (r=RO) to -1 (r=1)
MAP = os.environ.get('MAP', 'quad')
if MAP == 'quad':
    r = 1 + (RO - 1) * (1 + xi) ** 2 / 4; rx = (RO - 1) * (1 + xi) / 2
else:
    r = 1 + (RO - 1) * (1 + xi) / 2; rx = (RO - 1) / 2 * np.ones_like(xi)
# avoid singular map at xi=-1 for 'quad' (rx=0 there): use a blended map
if MAP == 'quad':
    al = 0.6; r = 1 + (RO - 1) * (al * (1 + xi) ** 2 / 4 + (1 - al) * (1 + xi) / 2); rx = (RO - 1) * (al * (1 + xi) / 2 + (1 - al) / 2)
Dr = np.diag(1 / rx) @ Dx; Drr = Dr @ Dr
th = 2 * np.pi * np.arange(NT) / NT; ms = np.fft.rfftfreq(NT, 1 / NT)   # m >= 0 (real fields)
Rg, Tg = np.meshgrid(r, th, indexing='ij')
t0 = time.time()
o = g['sample_chunked'](Rg.ravel() * np.cos(Tg.ravel()), Rg.ravel() * np.sin(Tg.ravel()), 400)
c_, s_ = np.cos(Tg), np.sin(Tg); H = {}
for k in range(-KO, KO + 1):
    P, Z, u, v, Zx, Zy = [np.asarray(q).reshape(Rg.shape) for q in o[k]]
    H[k] = (u * c_ + v * s_, -u * s_ + v * c_, Zx * c_ + Zy * s_, -Zx * s_ + Zy * c_)   # U_r, U_th, dr Om, (1/r) dth Om
print('orbit sampled on %dx%d Chebyshev x Fourier grid in %.0fs; T = %.4f, steps %d' % (NR + 1, NT, time.time() - t0, T, NS), flush=True)
def bg(t): return [sum((H[k][j] * np.exp(1j * k * Om * t)).real for k in H) for j in range(4)]
taper = np.where(r > RS, np.cos(np.pi / 2 * np.clip((r - RS) / (RO - RS), 0, 1)) ** 2, 1.0)[:, None] if os.environ.get('TAPER') else 1.0
sponge = np.where(r > RS, ((r - RS) / (RO - RS)) ** 2, 0.0)[:, None] * float(os.environ.get('SPONGE', 2.0))
# per-mode operators. interior rows 1..NR-1; boundary rows: index 0 = r=RO, NR = r=1
I = np.eye(NR + 1); Lap = {m: Drr + np.diag(1 / r) @ Dr - np.diag(m * m / r ** 2) for m in ms}
def dirichlet(A):
    A = A.copy(); A[0] = 0; A[0, 0] = 1; A[-1] = 0; A[-1, -1] = 1; return A
LUp = {m: lu_factor(dirichlet(Lap[m])) for m in ms}
def mk(c0):                                              # (c0/dt - nu Lap) solver + influence data
    LU, IM = {}, {}
    for m in ms:
        LU[m] = lu_factor(dirichlet(c0 * I / dt - nu * Lap[m]))
        b = np.zeros(NR + 1); b[-1] = 1; wh = lu_solve(LU[m], b); ph = lu_solve(LUp[m], np.r_[0, -wh[1:-1], 0])
        IM[m] = (wh, ph, (Dr @ ph)[-1])
    return LU, IM
S1, S2 = mk(1.0), mk(1.5)                                # backward Euler start, then SBDF2 (L-stable: no CN sawtooth)
def solve_mode(m, rhs, S):
    LU, IM = S; b = rhs.copy(); b[0] = 0; b[-1] = 0; wp = lu_solve(LU[m], b); pp = lu_solve(LUp[m], np.r_[0, -wp[1:-1], 0])
    wh, ph, dh = IM[m]; lam = -(Dr @ pp)[-1] / dh
    return wp + lam * wh, pp + lam * ph
def psi_of(wh_):                                         # spectral (r, m) vorticity -> psi with the two wall BCs
    out = np.zeros_like(wh_)
    for j, m in enumerate(ms):
        pp = lu_solve(LUp[m], np.r_[0, -wh_[1:-1, j], 0]); out[:, j] = pp
    return out
FILT = (ms <= 2 * NT // 6).astype(float)[None, :]
def N_of(wr, ps, t):
    Ur, Ut, Or, Ot = bg(t); Ur = Ur * taper; Ut = Ut * taper
    w = np.fft.irfft(wr, NT, axis=1); dwr = np.fft.irfft(Dr @ wr, NT, axis=1); dwt = np.fft.irfft(1j * ms * wr, NT, axis=1) / r[:, None]
    ur = np.fft.irfft(1j * ms * ps, NT, axis=1) / r[:, None]; ut = -np.fft.irfft(Dr @ ps, NT, axis=1)
    TT = os.environ.get('TERMS', 'ac')
    N = -sponge * w
    if 'a' in TT: N = N - (Ur * dwr + Ut * dwt)
    if 'c' in TT: N = N - (ur * Or + ut * Ot)
    return np.fft.rfft(N, axis=1) * FILT
def period_map(w0r, nper=1):
    wr = np.asarray(w0r, dtype=complex).copy(); ps = psi_of(wr); wold = Nold = None
    for n in range(NS * nper):
        Nn = N_of(wr, ps, n * dt)
        if wold is None: R, S = wr / dt + Nn, S1
        else: R, S = (2 * wr - 0.5 * wold) / dt + 2 * Nn - Nold, S2
        new = np.empty_like(wr); newp = np.empty_like(ps)
        for j, m in enumerate(ms): new[:, j], newp[:, j] = solve_mode(m, R[:, j], S)
        wold, Nold, wr, ps = wr, Nn, new, newp
    return wr
if __name__ == '__main__':
    shp = (NR + 1, len(ms)); nn = 2 * np.prod(shp)
    def mv(x):
        w0 = (x[:nn // 2] + 1j * x[nn // 2:]).reshape(shp); w0[:, 0] = w0[:, 0].real
        y = period_map(w0).ravel(); return np.r_[y.real, y.imag]
    if os.environ.get('DIAG'):
        Ur, Ut, Or, Ot = bg(0.0); print('wall |U|', abs(Ur[-1]).max(), abs(Ut[-1]).max(), 'max|Ur| by r', np.round(abs(Ur).max(1)[::6], 3), 'max|Ut|', np.round(abs(Ut).max(1)[::6], 3), 'r', np.round(r[::6], 2), 'dt', dt); sys.exit()
    if os.environ.get('GROW'):
        w0 = np.random.default_rng(0).standard_normal(shp) * np.exp(-np.arange(shp[1]) / 8.0)[None, :]; w0[0] = 0; w0[-1] = 0
        for p in range(int(os.environ.get('GP', 3))): w1 = period_map(w0); print('period %d growth %.3e' % (p, np.linalg.norm(w1) / np.linalg.norm(w0)), flush=True); w0 = w1
        A = abs(w0); i, j = np.unravel_index(A.argmax(), A.shape); print('peak at r=%.3f (idx %d) m=%d; radial profile' % (r[i], i, ms[j]), np.round(np.log10(A.max(1) + 1e-300)[::4], 1), 'm profile', np.round(np.log10(A.max(0) + 1e-300)[::6], 1))
        sys.exit()
    t1 = time.time(); x0 = np.random.default_rng(0).standard_normal(nn); mv(x0); print('one period: %.1fs' % (time.time() - t1), flush=True)
    vals = eigs(LinearOperator((nn, nn), matvec=mv, dtype=float), k=int(os.environ.get('NEV', 8)), which='LM', tol=1e-6, return_eigenvectors=False)
    vals = vals[np.argsort(-abs(vals))]
    print('multipliers:', ' '.join('%.4f%+.4fi(|%.4f|)' % (z.real, z.imag, abs(z)) for z in vals))
