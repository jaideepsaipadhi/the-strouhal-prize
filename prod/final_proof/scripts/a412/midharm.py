"""467: mid-field slow space uniform in CONTINUOUS time.  c_t = C0 + sum_{k>=1} 2 Re(C_k e^{ikt}) exactly (grad Om, U_x are
trig polynomials of degree K in t).  For a fixed P (rank R, from the union of slow spaces over NT phases):
   min_t lambda_min(Q c_t Q) >= min_j lambda_min(Q c_{t_j} Q) - (pi/NT) sum_k 2k ||Q C_k Q||_2      (Weyl + mean value)
usage: midharm.py X0 X1 XI [NT] [RANKS]"""
import os, sys, numpy as np
X0, X1, XI = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]); NTP = int(sys.argv[4]) if len(sys.argv) > 4 else 64
RANKS = [int(x) for x in (sys.argv[5] if len(sys.argv) > 5 else '40 48 64 80').split()]
ETA, DMID = float(os.environ.get('ETA', 0.02)), float(os.environ.get('DMID', 0.01)); WBS = int(os.environ.get('WBS', 0)); nu = 0.04; Y = 6 * np.sqrt(nu * X1); Lx, Ly = X1 - X0, 2 * Y
h = 0.25; nx, ny = int(Lx / h), int(Ly / h); xs = X0 + (np.arange(nx) + 0.5) * Lx / nx; ys = -Y + (np.arange(ny) + 0.5) * Ly / ny; dA = (Lx / nx) * (Ly / ny)
cache = os.environ.get('CACHEDIR', '/tmp') + '/midh_%g_%g.npz' % (X0, X1)
if os.path.exists(cache): z = np.load(cache); Gx, Gy, Ux, ks = z['Gx'], z['Gy'], z['Ux'], z['ks']
else:
    os.environ.setdefault('ORB', '/tmp/Lg6/orbit.npz'); os.environ.setdefault('SIZE', '6,10,128,10,G12:7,Z~40:48'); os.environ.setdefault('GAL_WAKELIFT_FINE', '/tmp/lift12p_fine.npz'); os.environ['GAL_R'] = '100'
    g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g); Smp = g['sample_chunked']
    XX, YY = np.meshgrid(xs, ys, indexing='ij'); o = Smp(XX.ravel(), YY.ravel(), 500); ks = np.array(sorted(k for k in o if k >= 0))
    Gx = np.array([o[k][4].reshape(nx, ny) for k in ks]); Gy = np.array([o[k][5].reshape(nx, ny) for k in ks]); Ux = np.array([o[k][2].reshape(nx, ny) for k in ks])
    np.savez(cache, Gx=Gx, Gy=Gy, Ux=Ux, ks=ks)
# field at time t: f(t) = f_0 + sum_{k>0} 2 Re(f_k e^{ikt})  (real field; o[-k] = conj o[k])
kx = np.arange(0, int(XI * Lx / np.pi) + 1); ky = np.arange(0, int(XI * Ly / np.pi) + 1)
pairs = [(k, l) for k in kx for l in ky if (k * np.pi / Lx) ** 2 + (l * np.pi / Ly) ** 2 <= XI ** 2]
cx = np.cos(np.outer(kx, np.pi * (xs - X0) / Lx)); cy = np.cos(np.outer(ky, np.pi * (ys + Y) / Ly))
Bas = np.array([np.outer(cx[k], cy[l]) for k, l in pairs]); Bas /= np.sqrt((Bas ** 2).sum((1, 2)) * dA)[:, None, None]
lam = np.array([(k * np.pi / Lx) ** 2 + (l * np.pi / Ly) ** 2 for k, l in pairs]); nb = len(pairs); Bf = Bas.reshape(nb, -1); del Bas
px, py = 2 * nx, 2 * ny; KX = np.fft.fftfreq(px, h) * 2 * np.pi; KY = np.fft.fftfreq(py, h) * 2 * np.pi; K2 = KX[:, None] ** 2 + KY[None, :] ** 2; K2[0, 0] = 1
UA = np.zeros((nb, nx * ny)); VA = np.zeros((nb, nx * ny))
XXg = np.repeat(xs[:, None], ny, 1)
if os.environ.get('ETAP'):                             # piecewise eta(x): "e1:xc:e2"  (phi' = eta(x))
    e1, xc, e2 = [float(v) for v in os.environ['ETAP'].split(':')]
    etax = np.where(XXg < xc, e1, e2); phi = np.where(XXg < xc, e1 * (XXg - X0), e1 * (xc - X0) + e2 * (XXg - xc))
else: etax = ETA * np.ones_like(XXg); phi = ETA * (XXg - X0)
rho = np.exp(-phi) if WBS else np.ones_like(XXg)   # weight (cap X = X1), q = rho w
for j in range(nb):
    W = np.fft.fft2(Bf[j].reshape(nx, ny) / rho, (px, py)) / K2; W[0, 0] = 0
    UA[j] = (rho * np.real(np.fft.ifft2(1j * KY[None, :] * W))[:nx, :ny]).ravel(); VA[j] = (rho * np.real(np.fft.ifft2(-1j * KX[:, None] * W))[:nx, :ny]).ravel()
def form(gx, gy, ux):                                  # complex-linear in the fields
    K = Bf @ (UA * gx.ravel() + VA * gy.ravel()).T * dA
    return (Bf * (etax.ravel() * ux.ravel())) @ Bf.T * dA + 0.5 * (K + K.T)
Ck = [form(Gx[i], Gy[i], Ux[i]) for i in range(len(ks))]
C0 = np.diag(nu * lam) + Ck[0].real
Ct = lambda t: C0 + sum(2 * (Ck[i] * np.exp(1j * ks[i] * t)).real for i in range(1, len(ks)))
ts = 2 * np.pi * np.arange(NTP) / NTP; SL = []; CT = []
for t in ts:
    C = 0.5 * (Ct(t) + Ct(t).T); CT.append(C); w, V = np.linalg.eigh(C); SL.append(V[:, w < DMID])
for d_ in [float(x) for x in os.environ.get('DLIST', '').split()]:
    cs = [int(np.sum(np.linalg.eigvalsh(C) < d_)) for C in CT]
    print('DMID=%g per-phase count min/max %d/%d' % (d_, min(cs), max(cs)), flush=True)
print('basis %d; per-phase counts (min/max over %d phases): %d / %d' % (nb, NTP, min(s.shape[1] for s in SL), max(s.shape[1] for s in SL)), flush=True)
Uu, sv, _ = np.linalg.svd(np.hstack(SL), full_matrices=False)
if os.environ.get('UNW'):                              # 472: unweighted form on the complement of the weighted slow space
    import copy
    etax[:] = 0; rho_ = np.ones_like(rho)
    UA2 = np.zeros_like(UA); VA2 = np.zeros_like(VA)
    for j in range(nb):
        W = np.fft.fft2(Bf[j].reshape(nx, ny), (px, py)) / K2; W[0, 0] = 0
        UA2[j] = np.real(np.fft.ifft2(1j * KY[None, :] * W))[:nx, :ny].ravel(); VA2[j] = np.real(np.fft.ifft2(-1j * KX[:, None] * W))[:nx, :ny].ravel()
    UA, VA = UA2, VA2
    Ck0 = [form(Gx[i], Gy[i], Ux[i]) for i in range(len(ks))]; C00 = np.diag(nu * lam) + Ck0[0].real
    for rk in RANKS:
        Qb = np.linalg.svd(np.eye(nb) - Uu[:, :rk] @ Uu[:, :rk].T)[0][:, :nb - rk]
        lm = min(np.linalg.eigvalsh(Qb.T @ (C00 + sum(2 * (Ck0[i] * np.exp(1j * ks[i] * t)).real for i in range(1, len(ks)))) @ Qb)[0] for t in ts)
        print('UNWEIGHTED form on complement of weighted slow space (rank %d): min over phases lambda_min = %.4f' % (rk, lm), flush=True)
    sys.exit()
for rk in RANKS:
    P = Uu[:, :rk]; Qb = np.linalg.svd(np.eye(nb) - P @ P.T)[0][:, :nb - rk]          # orthonormal basis of complement
    lmin = min(np.linalg.eigvalsh(Qb.T @ C @ Qb)[0] for C in CT)
    lip = sum(2 * ks[i] * np.linalg.norm(Qb.T @ Ck[i] @ Qb, 2) for i in range(1, len(ks)))
    print('rank %d: grid min %.4f, Lipschitz sum %.3f -> continuous-t bound %.4f (need >= %g)' % (rk, lmin, lip, lmin - np.pi / NTP * lip, DMID), flush=True)
