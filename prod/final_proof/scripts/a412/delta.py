"""511: hi-M correction field delta on r in [RA, RB], 128 < |m| <= MD, all k.
Conventions (probed): omega = -Lap psi, u_r = psi_th / r, u_th = -psi_r; f(theta) = sum_m c_m e^{i m theta}, d_t -> i k Om.
Stage 1 (sample): orbit residual and orbit fields on Chebyshev nodes -> /tmp/delta_s1.npz
Stage 2 (solve):  L0 = i k Om + d_x - nu Lap (uniform-stream Oseen, tridiagonal in m), delta_omega = -L0^-1 P_hi R; psi by Dirichlet Poisson;
                  cutoff chi(r) on [RA, RA+CW]; exact new residual R + L_full delta + N(delta); dual norms before/after. Sweeps re-use stage 1.
env: as yest, plus RA RB NR MD CW SWEEPS STAGE"""
import os, sys, numpy as np, time
__file__ = os.path.abspath(__file__)
src = open(os.path.join(os.path.dirname(__file__), 'yest.py')).read().split('rows = []')[0]
STAGE = os.environ.get('STAGE', 'sample,solve')
RA, RB = float(os.environ.get('RA', 40)), float(os.environ.get('RB', 60)); NR = int(os.environ.get('NR', 40))
MD = int(os.environ.get('MD', 256)); CW = float(os.environ.get('CW', 4)); SW = int(os.environ.get('SWEEPS', 3))
S1 = os.environ.get('S1', '/tmp/delta_s1.npz')
# Chebyshev-Lobatto nodes on [RA, RB], differentiation matrix, Clenshaw-Curtis weights
N = NR - 1; j = np.arange(NR); x = np.cos(np.pi * j / N); rn = RA + (RB - RA) * (1 - x) / 2   # increasing r
c = np.ones(NR); c[0] = c[-1] = 2; c *= (-1) ** j
X = np.tile(x, (NR, 1)).T; dX = X - X.T; Dx = np.outer(c, 1 / c) / (dX + np.eye(NR)); Dx -= np.diag(Dx.sum(1))
D1 = Dx * (-2 / (RB - RA))
def ccw(n):
    th_ = np.pi * np.arange(n + 1) / n; w = np.zeros(n + 1); v = np.ones(n - 1)
    if n % 2 == 0:
        w[0] = w[n] = 1 / (n ** 2 - 1)
        for k in range(1, n // 2): v -= 2 * np.cos(2 * k * th_[1:-1]) / (4 * k * k - 1)
        v -= np.cos(n * th_[1:-1]) / (n ** 2 - 1)
    else:
        w[0] = w[n] = 1 / n ** 2
        for k in range(1, (n - 1) // 2 + 1): v -= 2 * np.cos(2 * k * th_[1:-1]) / (4 * k * k - 1)
    w[1:-1] = 2 * v / n; return w
wr = ccw(N) * (RB - RA) / 2
if 'sample' in STAGE:
    exec(src)
    t0 = time.time(); RES = []; UR = []; UT = []; ZR = []; ZT = []
    for r in rn:
        F = fields_at(r)
        dZt = sum((1j * k * Om * F[k][0])[None, :] * np.exp(1j * k * Om * tt)[:, None] for k in F).real
        ur, ut, zr, zt = timeser(F, 1), timeser(F, 2), timeser(F, 3), timeser(F, 4)
        RES.append(dZt + ur * zr + ut * zt - nu * timeser(F, 5)); UR.append(ur); UT.append(ut); ZR.append(zr); ZT.append(zt)
        print('  sampled r=%.2f  %.0fs' % (r, time.time() - t0), flush=True)
    np.savez(S1, rn=rn, RES=np.array(RES), UR=np.array(UR), UT=np.array(UT), ZR=np.array(ZR), ZT=np.array(ZT), Om=Om, nu=nu, NTT=NTT, NTH=NTH)
if 'solve' not in STAGE: sys.exit()
import scipy.sparse as sp, scipy.sparse.linalg as spl
z = np.load(S1); RES, UR, UT, ZR, ZT = z['RES'], z['UR'], z['UT'], z['ZR'], z['ZT']; Om = float(z['Om']); nu = float(z['nu'])
NT, NH = RES.shape[1], RES.shape[2]; kf = np.fft.fftfreq(NT, 1 / NT); mf = np.fft.fftfreq(NH, 1 / NH); am = np.abs(mf)
r = rn[:, None, None]
hi = (am > 128) & (am <= MD)
def spec(A): return np.fft.fft(np.fft.fft(A, axis=1) / NT, axis=2) / NH          # (r, k, m)
def phys(C): return np.fft.ifft(np.fft.ifft(C, axis=2) * NH, axis=1).real * NT
def dual(Rh, sel):   # V'-norm (r/m)^2 weights, m >= 3; r-quadrature CC; returns sqrt
    wq = np.where(am >= 3, (rn[:, None] / np.maximum(am, 1)[None, :]) ** 2 / np.sqrt(1 - 4 / np.maximum(am, 3) ** 2), 0.0)   # (r, m)
    P2 = np.abs(Rh) ** 2 * 2 * np.pi * r * (wq[:, None, :] ** 2) * sel[None, None, :]
    return np.sqrt((P2.sum((1, 2)) * wr).sum())
def lowm(Rh): return np.sqrt(((np.abs(Rh[:, :, am <= 2]) ** 2).sum((1, 2)) * 2 * np.pi * rn * rn ** 4 * wr).sum())
I = np.eye(NR); Rr = np.diag(rn); Ri = np.diag(1 / rn); D2 = D1 @ D1
def L0_solve(rhs):   # rhs (r, k, m) on hi modes -> delta_omega; uniform-stream Oseen, tridiagonal in m within each sign chain
    out = np.zeros_like(rhs)
    for sgn in (1, -1):
        ms = sgn * np.arange(129, MD + 1); nm = len(ms); idx = [int(np.where(mf == m)[0][0]) for m in ms]
        for ik, k in enumerate(kf):
            if abs(k) > 10: continue
            b = rhs[:, ik, idx]
            if not np.any(b): continue
            blocks = {}
            for a, m in enumerate(ms):
                A = 1j * k * Om * I - nu * (D2 + Ri @ D1 - (m ** 2) * Ri @ Ri)
                blocks[(a, a)] = A
                for da, mm in ((-1, m - sgn), (1, m + sgn)):   # neighbours m-1 / m+1 in chain order
                    a2 = a + da
                    if 0 <= a2 < nm:
                        # [d_x f]_m = 1/2 d_r(f_{m-1} + f_{m+1}) - (1/2r)((m-1) f_{m-1} - (m+1) f_{m+1})
                        coef = -(mm) if mm == m - 1 else (mm)
                        blocks[(a, a2)] = 0.5 * D1 + 0.5 * coef * Ri if mm == m + 1 else 0.5 * D1 - 0.5 * mm * Ri
            Ab = sp.bmat([[sp.csr_matrix(blocks[(i_, j_)]) if (i_, j_) in blocks else None for j_ in range(nm)] for i_ in range(nm)], format='lil')
            bb = b.T.reshape(-1).astype(complex).copy()
            for a in range(nm):
                for e in (a * NR, a * NR + NR - 1):   # Dirichlet delta_omega = 0 at RA and RB
                    Ab.rows[e] = [e]; Ab.data[e] = [1.0]; bb[e] = 0
            sol = spl.spsolve(Ab.tocsc(), bb).reshape(nm, NR).T
            out[:, ik, idx] = sol
    return out
def poisson(W):   # Lap_m psi = -W, psi = 0 at RA, RB, per (k, m) with content
    P = np.zeros_like(W); nz = np.where(np.abs(W).sum(0) > 0)
    for ik, im in zip(*nz):
        m = mf[im]; A = (D2 + Ri @ D1 - m * m * Ri @ Ri).astype(complex); bb = -W[:, ik, im].astype(complex)
        A[0] = 0; A[0, 0] = 1; bb[0] = 0; A[-1] = 0; A[-1, -1] = 1; bb[-1] = 0
        P[:, ik, im] = np.linalg.solve(A, bb)
    return P
s = np.clip((rn - RA) / CW, 0, 1); chi = s ** 4 * (35 - 84 * s + 70 * s ** 2 - 20 * s ** 3)   # C^3 smoothstep
def fields(Psi):   # from psi spectrum (r,k,m): omega, u_r, u_th, omega_r, omega_th/r, Lap omega, d_t omega (physical)
    def dr(C): return np.einsum('ij,jkm->ikm', D1, C)
    im_ = 1j * mf[None, None, :]
    Pr = dr(Psi); Prr = dr(Pr); W = -(Prr + Pr / r - (mf ** 2)[None, None, :] * Psi / r ** 2)
    Wr = dr(W); Wrr = dr(Wr); LW = Wrr + Wr / r - (mf ** 2)[None, None, :] * W / r ** 2
    Wt = 1j * kf[None, :, None] * Om * W
    return [phys(q) for q in (W, im_ * Psi / r, -Pr, Wr, im_ * W / r, LW, Wt)]
R0 = spec(RES)
print('before: m-tail(129..%d) %.3e  m>%d %.3e  | [r in %.0f-%.0f]' % (MD, dual(R0, hi), MD, dual(R0, am > MD), RA, RB), flush=True)
Psi = np.zeros_like(R0)
for it in range(SW):
    Rcur = R0 if it == 0 else Rnew
    dW = L0_solve(-np.where(hi[None, None, :], Rcur, 0))
    Psi = Psi + poisson(dW)
    Pc = Psi * chi[:, None, None]
    W, ur, ut, wr_, wt, LW, Wt = fields(Pc)
    lin = Wt + UR * wr_ + UT * wt + ur * ZR + ut * ZT - nu * LW
    Rnew = spec(RES + lin + ur * wr_ + ut * wt)
    dR = Rnew - R0
    print('sweep %d: m-tail(129..%d) %.3e  spill m>%d %.3e  new in-band(3..128) %.3e  new low-m(<=2, r^2-wt) %.3e  |delta_psi|max %.2e  dpsi_r(RB) max %.2e'
          % (it + 1, MD, dual(Rnew, hi), MD, dual(Rnew, am > MD), dual(dR, (am >= 3) & (am <= 128)), lowm(dR), np.abs(Pc).max(), np.abs(np.einsum('j,jkm->km', D1[-1], Pc)).max()), flush=True)
np.savez('/tmp/delta_psi.npz', rn=rn, Psi=Pc, kf=kf, mf=mf)
