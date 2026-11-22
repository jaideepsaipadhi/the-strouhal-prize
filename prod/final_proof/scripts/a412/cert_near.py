"""464: near-field count with a closed radial tail.  Per m <= M_p: V_h = Delta_m^{-1} Pi_{H_m^perp}(P_n)  (H_m = harmonic span),
e := D-orthogonal complement, ||grad e|| <= C_h ||Lap e||, C_h = sqrt(b) (b-1) / (2(n+1)).  Three-way Young
(head A | V_h-tail and m>=M_p : B | e-parts : E):
   E:  nu >= (1+1/eta)(s_max+delta) C_h^2                                     (scalar)
   B:  nu D - (1+eta)[(1+1/eps) sbar + delta] G >= 0  on buckling modes k > K_m   (1-D matrices, m < M_p)
       nu (n'^2-1/4)/r^2 >= (1+eta)[(1+1/eps) sbar(r) + delta], n' = m-1           (pointwise, m >= M_p)
   A:  count eig of nu D - (1+eta)(1+eps) s  vs  G  below (1+eta) delta           (2-D dense)
usage: cert_near.py EPS ETA n [NV]"""
import os, sys, numpy as np
from numpy.polynomial import legendre as Lg
from scipy.linalg import eigh, cho_factor, cho_solve
EPS, ETA, n = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]); NV = int(sys.argv[4]) if len(sys.argv) > 4 else n + 400
B_, nu, DELTA = float(os.environ.get('BR', 14)), 0.04, float(os.environ.get('DELTA', 0.05)); Lr = B_ - 1; jac = Lr / 2
_sf = os.environ.get('CACHEDIR', '/tmp/certrun') + '/sgal_%g_220_328.npy' % B_
S = np.load(_sf) if os.path.exists(_sf) else np.zeros((220, 328)); z220, _ = Lg.leggauss(220); r220 = 1 + jac*(z220 + 1)
GUARD = 1.02; Sg = S * GUARD
if os.environ.get('SUPS'):                              # 465: rigorous cellwise envelope replaces the sampled field
    zs = np.load(os.environ['SUPS']); brs, senv = zs['br'], zs['senv']; nb = senv.shape[1]
    ic = np.clip(np.searchsorted(brs, r220, side='right') - 1, 0, len(brs) - 2)
    thg = 2 * np.pi * np.arange(S.shape[1]) / S.shape[1]; ib = (thg / (2 * np.pi) * nb).astype(int) % nb
    Sg = np.maximum(senv[ic][:, ib], senv[ic][:, (ib - 1) % nb])
    print('using rigorous envelope %s: s_max %.4f' % (os.environ['SUPS'], Sg.max()))
smax = Sg.max()
Ch = np.sqrt(B_) * Lr / (2 * (n + 1)); lhsE = (1 + 1/ETA) * (smax + DELTA) * Ch**2
print('C_h = %.5f ; E-condition: (1+1/eta)(smax+delta)C_h^2 = %.5f vs nu = %.3f -> %s' % (Ch, lhsE, nu, 'OK' if lhsE <= nu else 'FAIL'), flush=True)
cB = lambda sb: (1 + ETA) * ((1 + 1/EPS) * sb + DELTA)
# envelope of sbar: max over the cached nodes in a neighbourhood (prototype; interval version replaces this)
sb220 = Sg.max(1); sbenv = np.maximum.reduce([sb220, np.r_[sb220[1:], sb220[-1]], np.r_[sb220[0], sb220[:-1]]])
need = max(r220**2 * cB(sbenv) / nu) if not os.environ.get('SUPS') else max(brs[1:]**2 * cB(zs['sbar']) / nu); Mp = int(np.ceil(np.sqrt(need + 0.25))) + 1
i_ = np.argmax(r220**2 * cB(sbenv)); print('argmax r=%.3f sbenv=%.3f' % (r220[i_], sbenv[i_]))
print('pointwise tail: all m >= M_p = %d covered (max r^2 c(r)/nu = %.1f)' % (Mp, need), flush=True)
zq, wq = Lg.leggauss(NV + 200); r = 1 + jac*(zq + 1); W = wq * jac * r
def legvals(N, z):
    P = np.zeros((N + 2, len(z))); P[0] = 1; P[1] = z
    for k in range(1, N + 1): P[k + 1] = ((2*k + 1)*z*P[k] - k*P[k - 1]) / (k + 1)
    return P
Pq = legvals(NV + 2, zq); Phi = Pq[:NV] - Pq[2:NV + 2]; dPhi = -(2*np.arange(NV)[:, None] + 3) * Pq[1:NV + 1] / jac
sbq = np.interp(zq, z220, sbenv) if not os.environ.get('SUPS') else zs['sbar'][np.clip(np.searchsorted(brs, r, side='right') - 1, 0, len(brs) - 2)]; gq = Pq[:n + 1]
K1 = (dPhi * W) @ dPhi.T; K2 = (Phi * (W / r**2)) @ Phi.T
CELLQ = bool(os.environ.get('SUPS')) and os.environ.get('CELLQ', '1') == '1'
if CELLQ:                                              # 487: per-cell Gauss for integrals against the cell-constant envelope
    GC = int(os.environ.get('GC', 14)); zg, wg = Lg.leggauss(GC); bz = 2 * (brs - 1) / Lr - 1
    zc = np.concatenate([0.5*(bz[i+1]-bz[i])*zg + 0.5*(bz[i+1]+bz[i]) for i in range(len(bz)-1)])
    wc = np.concatenate([0.5*(bz[i+1]-bz[i])*wg for i in range(len(bz)-1)]); rc_ = 1 + jac*(zc + 1); Wc = wc * jac * rc_
    sbc = np.repeat(zs['sbar'], GC); Pc = legvals(NV + 2, zc); Phic = Pc[:NV] - Pc[2:NV + 2]; dPhic = -(2*np.arange(NV)[:, None] + 3) * Pc[1:NV + 1] / jac
    S1 = (dPhic * Wc * sbc) @ dPhic.T; S2 = (Phic * (Wc * sbc / rc_**2)) @ Phic.T
    print('per-cell quadrature: %d cells x %d nodes' % (len(bz) - 1, GC), flush=True)
else:
    S1 = (dPhi * W * sbq) @ dPhi.T; S2 = (Phi * (W * sbq / r**2)) @ Phi.T
P220 = legvals(NV + 2, z220); Phi220 = P220[:NV] - P220[2:NV + 2]; dPhi220 = -(2*np.arange(NV)[:, None] + 3) * P220[1:NV + 1] / jac
heads = {}
for m in range(Mp):
    H = np.vstack([np.ones_like(r), np.log(r)]) if m == 0 else np.vstack([(r / B_)**m, r**(-float(m))])
    Gh = (H * W) @ H.T; g = gq - ((gq * W) @ H.T) @ np.linalg.solve(Gh, H)          # Pi_H^perp P_j, j <= n
    Kst = K1 + m*m*K2; cf = cho_factor(Kst); F = (Phi * W) @ g.T; C = -cho_solve(cf, F)  # v_j = Phi^T C_j
    Dm = (g * W) @ g.T; Gm = -F.T @ C; Sm = C.T @ (S1 + m*m*S2) @ C
    Gm = 0.5*(Gm + Gm.T); Dm = 0.5*(Dm + Dm.T); Sm = 0.5*(Sm + Sm.T)
    dd, Ud = np.linalg.eigh(Dm); keep = dd > 1e-12 * dd.max(); R_ = Ud[:, keep] / np.sqrt(dd[keep])   # D-orthonormal span (drops r^m in P_n)
    Dm, Gm, Sm, C = R_.T @ Dm @ R_, R_.T @ Gm @ R_, R_.T @ Sm @ R_, C @ R_; Gm = 0.5*(Gm + Gm.T)
    th_, U = np.linalg.eigh(Gm); th_, U = th_[::-1], U[:, ::-1]; mu = 1 / th_; U = U / np.sqrt(th_); T = U.T @ (nu*Dm - (1 + ETA)*((1 + 1/EPS)*Sm + DELTA*Gm)) @ U
    lo, hi = 0, n + 1
    while lo < hi:                                     # smallest K with T[K:,K:] >= 0
        k = (lo + hi) // 2
        if np.linalg.eigvalsh(T[k:, k:])[0] >= 0: hi = k
        else: lo = k + 1
    K = lo
    if K: heads[m] = (C @ U[:, :K], mu[:K])            # Dirichlet-basis coeffs of head vectors (G-orthonormal), D = diag(mu)
    print('m=%2d K_m=%2d  tail min eig %.3e' % (m, K, np.linalg.eigvalsh(T[K:, K:])[0]), flush=True)
M = max(heads); ms = [k for k in range(-M, M + 1) if abs(k) in heads]
if CELLQ:
    senv = zs['senv']; nbn = senv.shape[1]; NT = 4 * (M + 2); nn = np.fft.fftfreq(NT, 1.0 / NT).astype(int)
    tb = 2 * np.pi * np.arange(nbn + 1) / nbn                      # exact Fourier coefficients of the step envelope (487)
    E = np.where(nn[:, None] == 0, (tb[1:] - tb[:-1])[None, :] / (2*np.pi),
                 (np.exp(-1j * np.outer(nn, tb[1:])) - np.exp(-1j * np.outer(nn, tb[:-1]))) / (-2j * np.pi * np.where(nn == 0, 1, nn))[:, None])
    shc = (senv * (1 + ETA) * (1 + EPS)) @ E.T                     # (cells, NT)
    sh = np.repeat(shc, GC, axis=0); W2 = Wc
    vr = {k: dPhic.T @ heads[abs(k)][0] for k in ms}; vt = {k: (Phic.T / rc_[:, None]) @ heads[abs(k)][0] for k in ms}
else:
    NT = S.shape[1]; sh = np.fft.fft(Sg * (1 + ETA) * (1 + EPS), axis=1) / NT
    W2 = Lg.leggauss(220)[1] * jac * r220
    vr = {k: dPhi220.T @ heads[abs(k)][0] for k in ms}; vt = {k: (Phi220.T / r220[:, None]) @ heads[abs(k)][0] for k in ms}
sizes = [heads[abs(k)][0].shape[1] for k in ms]; off = np.concatenate([[0], np.cumsum(sizes)]); N = off[-1]
A = np.zeros((N, N), complex)
for a, mm in enumerate(ms):
    sl = slice(off[a], off[a + 1]); A[sl, sl] += np.diag(nu * heads[abs(mm)][1])
    for c2, mp in enumerate(ms):
        sn = sh[:, (mp - mm) % NT]
        A[sl, off[c2]:off[c2 + 1]] -= (vr[mm].T*W2*sn) @ vr[mp] + mm*mp*(vt[mm].T*W2*sn) @ vt[mp]
A = 0.5*(A + A.conj().T); w = np.linalg.eigvalsh(A)
thr = (1 + ETA) * DELTA; cnt = int(np.sum(w < thr))
print('HEAD dim %d (|m|<=%d): #eig < (1+eta)delta=%.4f : N_bar = %d   (lowest %.4f, next %.4f)' % (N, M, thr, cnt, w[0], w[cnt]))
