"""466: time-uniform mid-field comparison (no phase union).  |<u_w.gradOm(t), w>| <= int g |u_w||w| <= 1/2 int g (a|u_w|^2 + |w|^2/a),
g = sup_t |grad Om|, Ux_min = inf_t U_x  =>  c_t(w) >= nu|grad w|^2 + eta int Ux_min w^2 - 1/2 int g (a |u_w|^2 + |w|^2/a)  for all t.
(was 462: mid-field slow count.  On the rectangle R = [X0, X1] x [-Y, Y] (covering the wake strip |eta| <= 6 to X1),
Neumann cosine basis, comparison form (vorticity, unweighted approximation of the capped weight):
    c_t(w) = nu |grad w|^2 + eta int U_x w^2 + Re < BS(w) . grad Om(t), w >      (BS on the whole plane, w extended by 0)
count eigenvalues of c_t below DMID relative to |w|^2, for several phases t (the comparison must hold for all t).
usage: midcount.py X0 X1 KMAX_XI [ETA] [DMID]"""
import os, sys, numpy as np
from scipy.linalg import eigh
X0, X1, XI = float(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3])
ETA = float(sys.argv[4]) if len(sys.argv) > 4 else 0.02; DMID = float(sys.argv[5]) if len(sys.argv) > 5 else 0.01
nu = 0.04; Y = 6 * np.sqrt(nu * X1); Lx, Ly = X1 - X0, 2 * Y
h = 0.25; nx, ny = int(Lx / h), int(Ly / h); xs = X0 + (np.arange(nx) + 0.5) * Lx / nx; ys = -Y + (np.arange(ny) + 0.5) * Ly / ny
dA = (Lx / nx) * (Ly / ny)
cache = os.environ.get('CACHEDIR', '/tmp') + '/mid_%g_%g.npz' % (X0, X1)
if os.path.exists(cache): z = np.load(cache); Gx, Gy, Ux = z['Gx'], z['Gy'], z['Ux']
else:
    os.environ.setdefault('ORB', '/tmp/Lg6/orbit.npz'); os.environ.setdefault('SIZE', '6,10,128,10,G12:7,Z~40:48'); os.environ.setdefault('GAL_WAKELIFT_FINE', '/tmp/lift12p_fine.npz'); os.environ['GAL_R'] = '100'
    g = {'__file__': os.path.abspath('w_s1.py')}; exec(open('w_s1.py').read().split('F = sample_chunked')[0], g); Smp = g['sample_chunked']
    XX, YY = np.meshgrid(xs, ys, indexing='ij'); o = Smp(XX.ravel(), YY.ravel(), 500)
    ph = np.linspace(0, 2 * np.pi, 8, endpoint=False)
    F = lambda i, tt: sum((o[k][i] * np.exp(1j * k * tt)).real for k in o).reshape(nx, ny)
    Gx = np.array([F(4, t) for t in ph]); Gy = np.array([F(5, t) for t in ph]); Ux = np.array([F(2, t) for t in ph])
    np.savez(cache, Gx=Gx, Gy=Gy, Ux=Ux)
# Neumann basis cos(k pi (x-X0)/Lx) cos(l pi (y+Y)/Ly) with |xi| <= XI, L2-normalised on the grid
kx = np.arange(0, int(XI * Lx / np.pi) + 1); ky = np.arange(0, int(XI * Ly / np.pi) + 1)
pairs = [(k, l) for k in kx for l in ky if (k * np.pi / Lx) ** 2 + (l * np.pi / Ly) ** 2 <= XI ** 2]
cx = np.cos(np.outer(kx, np.pi * (xs - X0) / Lx)); cy = np.cos(np.outer(ky, np.pi * (ys + Y) / Ly))
Bas = np.array([np.outer(cx[k], cy[l]) for k, l in pairs]); Bas /= np.sqrt((Bas ** 2).sum((1, 2)) * dA)[:, None, None]
lam = np.array([(k * np.pi / Lx) ** 2 + (l * np.pi / Ly) ** 2 for k, l in pairs])
nb = len(pairs); print('basis %d, grid %dx%d, Y %.2f' % (nb, nx, ny, Y), flush=True)
# Biot-Savart on a zero-padded grid (whole-plane kernel via FFT, padding 2x)
px, py = 2 * nx, 2 * ny
KX = np.fft.fftfreq(px, h) * 2 * np.pi; KY = np.fft.fftfreq(py, h) * 2 * np.pi; K2 = KX[:, None] ** 2 + KY[None, :] ** 2; K2[0, 0] = 1
def bs(w):
    W = np.fft.fft2(w, (px, py)); psi = W / K2; psi[0, 0] = 0
    u = np.real(np.fft.ifft2(1j * KY[None, :] * psi))[:nx, :ny]; v = np.real(np.fft.ifft2(-1j * KX[:, None] * psi))[:nx, :ny]
    return u, v
Bf = Bas.reshape(nb, -1); del Bas
g = np.hypot(Gx, Gy).max(0).ravel() * float(os.environ.get('GFAC', 1.0)); umin = Ux.min(0).ravel()
U2 = np.zeros((nb, nb))
for j0 in range(0, nb, 64):
    uv = [bs(Bf[j].reshape(nx, ny)) for j in range(j0, min(nb, j0 + 64))]
    Uu_ = np.array([u.ravel() for u, v in uv]); Vv_ = np.array([v.ravel() for u, v in uv])
    if j0 == 0: UA, VA = Uu_, Vv_
    else: UA, VA = np.vstack([UA, Uu_]), np.vstack([VA, Vv_])
Gu = (UA * g) @ UA.T * dA + (VA * g) @ VA.T * dA; Gw = (Bf * g) @ Bf.T * dA; Ue = (Bf * (ETA * umin)) @ Bf.T * dA
for a in [float(x) for x in os.environ.get('ALPHAS', '0.1 0.2 0.3 0.5 1 2').split()]:
    C = np.diag(nu * lam) + Ue - 0.5 * (a * Gu + Gw / a); w = np.linalg.eigvalsh(0.5 * (C + C.T))
    print('alpha=%g: time-uniform count # eig < %g = %d  (lowest %.4f)' % (a, DMID, int(np.sum(w < DMID)), w[0]), flush=True)
