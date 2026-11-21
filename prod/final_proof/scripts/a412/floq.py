"""447: scoping the Floquet / monodromy route.  Linearised vorticity equation about the converged orbit (gal + wake lift):
    d_t w + U(t).grad w + u(w).grad Om(t) = nu Lap w,   Lap psi = -w,  psi = psi_r = 0 on r = 1 (Thom wall vorticity),
on r in [1, RO] with a sponge on [RS, RO] (w, psi -> 0).  Polar grid, Fourier in theta, 2nd-order FD in a stretched s,
IMEX (AB2 advection, CN diffusion).  M = one-period map w(0) -> w(T).  Outputs: leading eigenvalues of M (Arnoldi),
and a randomized sketch of its singular values (effective rank).
usage: floq.py ORBIT SIZE LIFT_FINE  [env NR NT RO DT NEV NSK]"""
import os, sys, time, numpy as np
from scipy.linalg import solve_banded
from scipy.sparse.linalg import LinearOperator, eigs
orb, size, lf = sys.argv[1:4]
NR, NT = int(os.environ.get('NR', 140)), int(os.environ.get('NT', 160)); RO = float(os.environ.get('RO', 40)); RS = 0.75 * RO
nu = 0.04; KO = 4
os.environ.update(GAL_R='100', ORB=orb, SIZE=size, GAL_WAKELIFT_FINE=lf)
here = os.path.dirname(os.path.abspath(__file__))
g = {'__file__': os.path.join(here, 'w_s1.py')}; exec(open(os.path.join(here, 'w_s1.py')).read().split('F = sample_chunked')[0], g)
Om = float(np.load(orb)['x'][-1]); T = 2 * np.pi / Om
DT = float(os.environ.get('DT', 0.02)); NS = int(np.ceil(T / DT)); dt = T / NS
# grid: r = 1 + (RO-1)(e^{a s}-1)/(e^a-1), s in [0,1]
a = 4.0; s = np.linspace(0, 1, NR + 1); r = 1 + (RO - 1) * (np.exp(a * s) - 1) / (np.exp(a) - 1)
rs = (RO - 1) * a * np.exp(a * s) / (np.exp(a) - 1); rss = a * rs; hs = s[1] - s[0]
th = 2 * np.pi * np.arange(NT) / NT; mm = np.fft.rfftfreq(NT, 1 / NT)
ri = r[1:-1]; Rg, Tg = np.meshgrid(ri, th, indexing='ij')            # interior radii x theta
# orbit fields on the grid, harmonics |k| <= KO
t0 = time.time()
o = g['sample_chunked'](Rg.ravel() * np.cos(Tg.ravel()), Rg.ravel() * np.sin(Tg.ravel()), 400)
c_, s_ = np.cos(Tg), np.sin(Tg)
H = {}
for k in range(-KO, KO + 1):
    P, Z, u, v, Zx, Zy = [np.asarray(q).reshape(Rg.shape) for q in o[k]]
    H[k] = (u * c_ + v * s_, -u * s_ + v * c_, Zx * c_ + Zy * s_, -Zx * s_ + Zy * c_)   # U_r, U_th, dr Om, (1/r) dth Om
print('orbit sampled on %dx%d grid in %.0fs; T = %.4f, steps %d' % (NR - 1, NT, time.time() - t0, T, NS), flush=True)
def bg(t):
    return [sum((H[k][j] * np.exp(1j * k * Om * t)).real for k in H) for j in range(4)]
BG = [bg(i * dt) for i in range(NS)]                                   # precomputed per step (memory ~ NS*4*grid)
sponge = np.where(ri > RS, ((ri - RS) / (RO - RS)) ** 2, 0.0)[:, None] * 2.0
# radial operators in s (second-order central), for interior nodes 1..NR-1
def d1(f):  # f on all nodes (NR+1, ...) -> derivative at interior nodes
    return (f[2:] - f[:-2]) / (2 * hs) / rs[1:-1, None]
def lap_banded(m):
    """banded matrix (interior nodes) for f_rr + f_r/r - m^2/r^2 f with f = 0 at both ends."""
    A = 1 / (rs[1:-1] ** 2 * hs ** 2); B = -rss[1:-1] / rs[1:-1] ** 3 / (2 * hs) + 1 / (ri * rs[1:-1] * 2 * hs)
    lo, di, up = A - B, -2 * A - m ** 2 / ri ** 2, A + B
    ab = np.zeros((3, NR - 1)); ab[0, 1:] = up[:-1]; ab[1] = di; ab[2, :-1] = lo[1:]
    return ab, lo, up
LB = [lap_banded(m) for m in mm]
def poisson(wh):   # Lap psi = -w per mode, psi = 0 at both ends
    out = np.empty_like(wh)
    for j, m in enumerate(mm): out[:, j] = solve_banded((1, 1), LB[j][0], -wh[:, j])
    return out
CNL = []; CNR = []
for j, m in enumerate(mm):
    ab = LB[j][0].copy(); L = ab * (-0.5 * dt * nu); L[1] += 1; CNL.append(L)
def apply_lap(fh, wall):   # Lap of interior field with Dirichlet ends (wall value, 0)
    out = np.empty_like(fh)
    for j, m in enumerate(mm):
        ab, lo, up = LB[j]; f = fh[:, j]
        y = ab[1] * f; y[1:] += lo[1:] * f[:-1]; y[:-1] += up[:-1] * f[1:]; y[0] += lo[0] * wall[j]
        out[:, j] = y
    return out
def rhs_N(w, psih, n):
    """advection terms on the grid at step n: U.grad w + u(w).grad Om, plus sponge."""
    Ur, Ut, Omr, Omt = BG[n]
    wh = np.fft.rfft(w, axis=1)
    psi = np.fft.irfft(psih, NT, axis=1)
    wfull = np.vstack([np.zeros((1, NT)), w, np.zeros((1, NT))]); pfull = np.vstack([np.zeros((1, NT)), psi, np.zeros((1, NT))])
    wr = d1(wfull); wt = np.fft.irfft(1j * mm * wh, NT, axis=1) / ri[:, None]
    ur = np.fft.irfft(1j * mm * psih, NT, axis=1) / ri[:, None]; ut = -d1(pfull)
    return Ur * wr + Ut * wt + ur * Omr + ut * Omt + sponge * w
# influence matrix for the no-slip condition: wall vorticity chosen so that the new psi has psi_r(1) = 0
# (one-sided 2nd order with psi(1) = 0: 4 psi_1 - psi_2 = 0), fully implicit per mode
WH = []; PH = []
for j in range(len(mm)):
    b = np.zeros(NR - 1); b[0] = 0.5 * dt * nu * LB[j][1][0]
    wh_ = solve_banded((1, 1), CNL[j], b); ph_ = solve_banded((1, 1), LB[j][0], -wh_)
    WH.append(wh_); PH.append(4 * ph_[0] - ph_[1])
def period(w0, wall0=None):
    w = w0.reshape(NR - 1, NT).copy(); Nold = None; wall = np.zeros(len(mm), complex) if wall0 is None else wall0
    for n in range(NS):
        wh = np.fft.rfft(w, axis=1); psih = poisson(wh)
        N = rhs_N(w, psih, n); Nh = np.fft.rfft(N, axis=1)
        ex = Nh if Nold is None else 1.5 * Nh - 0.5 * Nold; Nold = Nh
        rhs = wh + 0.5 * dt * nu * apply_lap(wh, wall) - dt * ex
        new = np.empty_like(wh); wnew = np.empty(len(mm), complex)
        for j in range(len(mm)):
            wp = solve_banded((1, 1), CNL[j], rhs[:, j]); pp = solve_banded((1, 1), LB[j][0], -wp)
            al = -(4 * pp[0] - pp[1]) / PH[j]
            new[:, j] = wp + al * WH[j]; wnew[j] = al
        w = np.fft.irfft(new, NT, axis=1); wall = wnew
    return w.ravel()
n = (NR - 1) * NT
t0 = time.time(); rng = np.random.default_rng(1); v = rng.standard_normal(n); v /= np.linalg.norm(v)
Mv = period(v); print('one period: %.1fs  |Mv|/|v| = %.3e' % (time.time() - t0, np.linalg.norm(Mv)), flush=True)
NEV = int(os.environ.get('NEV', 10))
if NEV:
    A = LinearOperator((n, n), matvec=period, dtype=float)
    t0 = time.time(); ev = eigs(A, k=NEV, which='LM', tol=1e-6, return_eigenvectors=False)
    ev = ev[np.argsort(-abs(ev))]
    print('leading Floquet multipliers (%.0fs):' % (time.time() - t0)); [print('   %.5f %+.5fi  |mu| %.5f' % (z.real, z.imag, abs(z))) for z in ev]
NSK = int(os.environ.get('NSK', 0))
if NSK:
    G = rng.standard_normal((n, NSK)); Y = np.column_stack([period(G[:, i]) for i in range(NSK)])
    sv = np.linalg.svd(Y / np.sqrt(n), compute_uv=False)
    print('sketched singular values of M (normalised):', ' '.join('%.2e' % x for x in sv[:: max(1, NSK // 20)]))
    np.save(os.environ.get('SKOUT', '/tmp/floq_sv.npy'), sv)
