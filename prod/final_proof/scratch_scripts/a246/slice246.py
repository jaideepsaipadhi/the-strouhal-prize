"""slice246.py -- 246 §2-3 (FLOAT, IND on the R=100 stand-in): the slice-row bound (SR) for the data part u_q = Phi*(1_E q)
  |d_y^k u_q(X,y)| <= int_E min( m(X-s) S_k(s), Phi0(X-s) L_k(s) ) ds,   m(t)=1 (t>0), e^{t/nu} (t<0);  Phi0(t)=(2 pi nu)^-1 e^{at}K0(a|t|)
  S_k(s)=sup_y|d_y^k q(s,.)|, L_k(s)=int|d_y^k q(s,y)|dy.   tau-row: (1/2+D_p)u_q = Phi*(D_p q) + ((D_p+1/2)Phi)*q  (+ line term -> trace).
Compares, in f-units sqrt(X)(nu X)^{k/2}: TRUE (FFT convolution, signed), 2D |Phi|*|.| and SR.  usage: slice246.py ORBIT R0p X..."""
import numpy as np, sys, os
from scipy.special import k0e, k1e
from scipy.interpolate import RegularGridInterpolator
from scipy.signal import fftconvolve
nu = float(os.environ.get('PPL_NU', 2/65)); a = 1/(2*nu)
z = np.load(sys.argv[1]); R0p = float(sys.argv[2]); Xs = [float(t) for t in sys.argv[3:]] or [60, 80, 95]
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.real(np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1)); dxi = lambda F: np.gradient(F, xi, axis=0, edge_order=2)
S, C = np.sin(T), np.cos(T); X_, Y_ = r*C, r*S
dx = lambda F: (C*dxi(F) - S*dth(F))/r; dy = lambda F: (S*dxi(F) + C*dth(F))/r
Dp = lambda F: X_*dx(F) + 0.5*Y_*dy(F)
P1, O1 = z['PS1'], z['OM1']; u1r, u1t = dth(P1)/r, -dxi(P1)/r; u1x, u1y = u1r*C - u1t*S, u1r*S + u1t*C
g1 = 2*np.real(np.conj(O1)*(-u1y)); g2 = 2*np.real(np.conj(O1)*u1x); q = dx(g2) - dy(g1)
qs = [q]; 
for _ in range(3): qs.append(dy(qs[-1]))
qt = Dp(q)
RMAX = float(os.environ.get('RMAX', '98')); h = float(os.environ.get('H', '0.25')); YM = float(os.environ.get('YM', '40'))
xs = np.arange(R0p, RMAX + 1e-9, h); ys = np.arange(-YM, YM + 1e-9, h)
Xg, Yg = np.meshgrid(xs, ys, indexing='ij'); Rg = np.hypot(Xg, Yg); Tg = np.arctan2(Yg, Xg)
the = np.concatenate([[th[-1] - 2*np.pi], th, [th[0] + 2*np.pi]]); tt_ = np.mod(Tg - the[0], 2*np.pi) + the[0]
pts = np.stack([np.log(np.maximum(Rg, 1.0)), tt_], -1)
def interp(F):
    Fe = np.concatenate([F[:, -1:], F, F[:, :1]], axis=1)
    out = RegularGridInterpolator((xi, the), Fe, bounds_error=False, fill_value=0.0)(pts); out[Rg > RMAX] = 0; return out
Qk = [interp(F) for F in qs]; Qt = interp(qt)
nt, ny = len(xs), len(ys)
Tt, Yy = np.meshgrid(np.arange(-(nt-1), nt)*h, np.arange(-(ny-1), ny)*h, indexing='ij')
def kern(t, y):
    rr = np.maximum(np.hypot(t, y), 1e-12); E = np.exp(a*(t - rr))/(2*np.pi*nu)
    Ph = E*k0e(a*rr); Pt = E*a*(k0e(a*rr) - (t/rr)*k1e(a*rr)); Py = -E*a*k1e(a*rr)*y/rr
    return Ph, t*Pt + 0.5*y*Py + 0.5*Ph, Pt, Py   # Phi, (D_p + 1/2) Phi, d_t Phi, d_y Phi
def cell(ns, t, y):
    off = (np.arange(ns) + 0.5)/ns - 0.5; A = [0, 0, 0, 0]
    for o1 in off:
        for o2 in off:
            K = kern(t + o1*h, y + o2*h); A = [A[i] + K[i] for i in range(4)]
    return [x/ns**2 for x in A]
K = cell(2, Tt, Yy); nr = np.hypot(Tt, Yy) < 3*h; K8 = cell(8, Tt[nr], Yy[nr])
for i in range(4): K[i][nr] = K8[i]
cv = lambda Kk, F: fftconvolve(F, Kk, mode='full')[nt-1:2*nt-1, ny-1:2*ny-1]*h*h
# kernel slice rows (numerical on the same grid; Phi's are exact: m(t), Phi0(t))
tk = np.arange(-(nt-1), nt)*h
L1K = np.abs(K[1]).sum(1)*h; SupK = np.abs(K[1]).max(1)
m = np.where(tk > 0, 1.0, np.exp(np.minimum(tk, 0)/nu)); Phi0 = np.exp(a*(tk - np.abs(tk)))*k0e(a*np.maximum(np.abs(tk), h/4))/(2*np.pi*nu)
def SR(Fs, X, kern_rows=None):
    i = np.argmin(np.abs(xs - X)); Srow = np.abs(Fs).max(1); Lrow = np.abs(Fs).sum(1)*h; t = xs[i] - xs; j = np.round(t/h).astype(int) + nt - 1
    if kern_rows is None: v = np.minimum(m[j]*Srow, Phi0[j]*Lrow)
    else: v = np.minimum(kern_rows[0][j]*Srow, kern_rows[1][j]*Lrow)
    return v.sum()*h
print('R0p=%g RMAX=%g h=%g; f-units sqrt(X)(nu X)^{k/2} sup_y' % (R0p, RMAX, h))
print('row      X  | TRUE signed | 2D |Phi|*|.| | SR slice-row | SR/TRUE')
res = {}
for X in Xs:
    i = np.argmin(np.abs(xs - X)); sc = np.sqrt(xs[i])
    for kk in range(4):
        tr = np.abs(cv(K[0], Qk[kk])[i]).max(); ab = np.abs(cv(np.abs(K[0]), np.abs(Qk[kk]))[i]).max(); sr = SR(Qk[kk], X)
        f = sc*(nu*xs[i])**(kk/2); print('k=%d  %6.1f | %.4f | %.4f | %.4f | %.1f' % (kk, xs[i], f*tr, f*ab, f*sr, sr/tr))
    tr = np.abs((cv(K[0], Qt) + cv(K[1], Qk[0]))[i]).max()
    ab = np.abs(cv(np.abs(K[0]), np.abs(Qt))[i]).max() + np.abs(cv(np.abs(K[1]), np.abs(Qk[0]))[i]).max()
    sr = SR(Qt, X) + SR(Qk[0], X, (L1K, SupK))
    print('tau   %6.1f | %.4f | %.4f | %.4f | %.1f   [(D_p+1/2)Phi part of SR: %.4f]' % (xs[i], sc*tr, sc*ab, sc*sr, sr/tr, sc*SR(Qk[0], X, (L1K, SupK))))
# IBP-in-x form of the tau row: (1/2+D_p)u_q = (d_t Phi)*(x q) + 1/2 (d_y Phi)*(y q) - (3/2) Phi*q + ((D_p+1/2)Phi)*q  (+ line terms -> trace)
xq = Xg*Qk[0]; yq = Yg*Qk[0]
L1t, Supt = np.abs(K[2]).sum(1)*h, np.abs(K[2]).max(1); L1y, Supy = np.abs(K[3]).sum(1)*h, np.abs(K[3]).max(1)
print('tau-row, IBP in x (signed structure kept): TRUE | SR pieces [dtPhi*(xq), 1/2 dyPhi*(yq), 3/2 Phi*q, (Dp+1/2)Phi*q] | SR total | SR/TRUE')
for X in Xs:
    i = np.argmin(np.abs(xs - X)); sc = np.sqrt(xs[i])
    tr = np.abs((cv(K[0], Qt) + cv(K[1], Qk[0]))[i]).max()
    chk = np.abs((cv(K[2], xq) + 0.5*cv(K[3], yq) - 1.5*cv(K[0], Qk[0]) + cv(K[1], Qk[0]))[i]).max()
    p = [SR(xq, X, (L1t, Supt)), 0.5*SR(yq, X, (L1y, Supy)), 1.5*SR(Qk[0], X), SR(Qk[0], X, (L1K, SupK))]
    print('tau %6.1f | %.4f (IBP form signed %.4f) | %s | %.4f | %.1f' % (xs[i], sc*tr, sc*chk, ' '.join('%.4f' % (sc*v) for v in p), sc*sum(p), sum(p)/tr))
print('kernel slice L1 of d_t Phi at t=1,10,50,100,-1:', [round(float(L1t[np.argmin(np.abs(tk - t))]), 5) for t in (1, 10, 50, 100, -1)], ' t*L1:', [round(float(t*L1t[np.argmin(np.abs(tk - t))]), 4) for t in (10, 50)])
print('kernel (D_p+1/2)Phi slice L1 at t = 1, 10, 50, -1:', [round(float(L1K[np.argmin(np.abs(tk - t))]), 4) for t in (1, 10, 50, -1)])
print('slice flux int q dy / int|q| dy at x=50,70,90:', [('%.1e/%.1e' % (Qk[0][np.argmin(np.abs(xs-x))].sum()*h, np.abs(Qk[0][np.argmin(np.abs(xs-x))]).sum()*h)) for x in (50, 70, 90)])
