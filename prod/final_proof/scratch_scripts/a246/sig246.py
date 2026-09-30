"""sig246.py -- 246 (FLOAT, IND): signed vs absolute data-part bounds on the R=100 stand-in.
Fields on Cartesian grid, sources E = {x >= R0p, r <= RMAX}.  Compares at X:
  TRUE  V'  = (d_t Phi)*g2 - (d_y Phi)*g1          (signed, what f_r's data part is after IBP; x=R0p line term -> trace)
  NEW   B_g = |d_t Phi|*|g2| + |d_y Phi|*|g1|       (curl moved onto the kernel; keeps sign of q)
  OLD   B_q = |Phi|*|q|                             (227 route, integrand |q|)
  also  Phi*q (signed) for reference.  All reported as sqrt(X)*sup_y|.|  (f-units).
usage: python3 sig246.py ORBIT.npz R0p [X...]"""
import numpy as np, sys, os
from scipy.special import k0e, k1e
from scipy.interpolate import RegularGridInterpolator
from scipy.signal import fftconvolve
nu = float(os.environ.get('PPL_NU', 2/65)); a = 1/(2*nu)
z = np.load(sys.argv[1]); R0p = float(sys.argv[2]); Xs = [float(t) for t in sys.argv[3:]] or [60, 80, 95]
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.real(np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1)); dxi = lambda F: np.gradient(F, xi, axis=0, edge_order=2)
S, C = np.sin(T), np.cos(T)
dx = lambda F: (C*dxi(F) - S*dth(F))/r; dy = lambda F: (S*dxi(F) + C*dth(F))/r
P1, O1 = z['PS1'], z['OM1']; u1r, u1t = dth(P1)/r, -dxi(P1)/r; u1x, u1y = u1r*C - u1t*S, u1r*S + u1t*C
g1 = 2*np.real(np.conj(O1)*(-u1y)); g2 = 2*np.real(np.conj(O1)*u1x); q = dx(g2) - dy(g1)
RMAX = float(os.environ.get('RMAX', '98')); h = float(os.environ.get('H', '0.25'))
xs = np.arange(R0p, RMAX + 1e-9, h); YM = float(os.environ.get('YM', '40')); ys = np.arange(-YM, YM + 1e-9, h)
Xg, Yg = np.meshgrid(xs, ys, indexing='ij'); Rg = np.hypot(Xg, Yg); Tg = np.arctan2(Yg, Xg)
def interp(F):
    Fe = np.concatenate([F[:, -1:], F, F[:, :1]], axis=1); the = np.concatenate([[th[-1] - 2*np.pi], th, [th[0] + 2*np.pi]])
    I = RegularGridInterpolator((xi, the), Fe, bounds_error=False, fill_value=0.0)
    tt = np.mod(Tg - the[0], 2*np.pi) + the[0]
    out = I(np.stack([np.log(np.maximum(Rg, 1.0)), tt], -1)); out[Rg > RMAX] = 0; return out
G1, G2, Q = interp(g1), interp(g2), interp(q)
# kernels on offsets (t, y), cell-averaged by sub-sampling (4x4 near origin)
nt, ny = len(xs), len(ys)
tt = np.arange(-(nt-1), nt)*h; yy = np.arange(-(ny-1), ny)*h
Tt, Yy = np.meshgrid(tt, yy, indexing='ij')
def kern(t, y):
    rr = np.maximum(np.hypot(t, y), 1e-12); E = np.exp(a*(t - rr))/(2*np.pi*nu)
    Ph = E*k0e(a*rr); Py = -E*a*k1e(a*rr)*y/rr; Pt = E*a*(k0e(a*rr) - (t/rr)*k1e(a*rr)); return Ph, Py, Pt
def cellavg(ns):
    acc = [0, 0, 0]; off = (np.arange(ns) + 0.5)/ns - 0.5
    for o1 in off:
        for o2 in off:
            K = kern(Tt + o1*h, Yy + o2*h); acc = [acc[i] + np.abs(K[i]) if i < 0 else acc[i] + K[i] for i in range(3)]
    return [A/ns**2 for A in acc]
def cellabs(ns):
    acc = [0, 0, 0]; off = (np.arange(ns) + 0.5)/ns - 0.5
    for o1 in off:
        for o2 in off:
            K = kern(Tt + o1*h, Yy + o2*h); acc = [acc[i] + np.abs(K[i]) for i in range(3)]
    return [A/ns**2 for A in acc]
Ks, Ka = cellavg(2), cellabs(2)
near = np.hypot(Tt, Yy) < 3*h
Ks8, Ka8 = cellavg(8), cellabs(8)
for i in range(3): Ks[i][near] = Ks8[i][near]; Ka[i][near] = Ka8[i][near]
cv = lambda K, F: fftconvolve(F, K, mode='full')[nt-1:2*nt-1, ny-1:2*ny-1]*h*h
Vtrue = cv(Ks[2], G2) - cv(Ks[1], G1); Bg = cv(Ka[2], np.abs(G2)) + cv(Ka[1], np.abs(G1)); Bq = cv(Ka[0], np.abs(Q)); Vq = cv(Ks[0], Q)
Bg_t = cv(Ka[2], np.abs(G2)); Bg_y = cv(Ka[1], np.abs(G1))
print('R0p=%g RMAX=%g h=%g YM=%g ; f-units sqrt(X)*sup_y' % (R0p, RMAX, h, YM))
print('   X   | Phi*q signed | V\' signed | NEW |dPhi|*|g| (t-part, y-part) | OLD |Phi|*|q| | OLD/NEW | NEW/|V\'|')
for X in Xs:
    i = np.argmin(np.abs(xs - X)); s = np.sqrt(xs[i])
    v = [s*np.abs(F[i]).max() for F in (Vq, Vtrue, Bg, Bg_t, Bg_y, Bq)]
    print('%6.1f | %.4f | %.4f | %.4f (%.4f, %.4f) | %.4f | %.2f | %.2f' % (xs[i], v[0], v[1], v[2], v[3], v[4], v[5], v[5]/v[2], v[2]/max(v[1], 1e-30)))
print('data envelope along x: x | sup|g1| sup|g2| | int|g1|dy int|g2|dy | int g1 dy, int g2 dy (signed) | sup|q| int|q|dy')
for X in np.arange(R0p, RMAX, 10):
    i = np.argmin(np.abs(xs - X))
    print('%6.1f | %.4e %.4e | %.4e %.4e | %+.3e %+.3e | %.4e %.4e' % (xs[i], np.abs(G1[i]).max(), np.abs(G2[i]).max(), np.abs(G1[i]).sum()*h, np.abs(G2[i]).sum()*h, G1[i].sum()*h, G2[i].sum()*h, np.abs(Q[i]).max(), np.abs(Q[i]).sum()*h))
np.savez(os.environ.get('OUT', '/dev/null') if os.environ.get('OUT') else '/tmp/_x.npz', xs=xs, ys=ys, G1=G1, G2=G2, Q=Q)
