"""dp_parab.py -- 212 §1: delta_p = ||D_p g||_e/||g||_e with the PARABOLIC dilation D_p = x d_x + (y/2) d_y
(A_ROUND4 round 13), acting componentwise on CARTESIAN components of g = sum_{j=+-1} om_{-j} u_j^perp = 2Re(conj(om1) u1^perp).
Polar form: D_p = (1 - sin^2(th)/2) r d_r - (sin th cos th / 2) d_th.   FLOAT (IND).
usage: python3 dp_parab.py ORBIT.npz rmin rmax [--test]"""
import numpy as np, sys
z = np.load(sys.argv[1]); rmin = float(sys.argv[2]); rmax = float(sys.argv[3])
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.real_if_close(np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1))
dxi = lambda F: np.gradient(F, xi, axis=0, edge_order=2)
S, C = np.sin(T), np.cos(T)
Dp = lambda F: np.real((1 - S**2/2)*dxi(F) - (S*C/2)*dth(F))
Dr = lambda F: dxi(F)
x, y = r*C, r*S
if '--test' in sys.argv:   # D_p(x^a y^b) = (a + b/2) x^a y^b ; check on x*y^2/r^3-free monomial
    F = x*y**2; print('test rel err', np.abs(Dp(F)-2*F)[5:-5].max()/np.abs(F).max())
P1, O1 = z['PS1'], z['OM1']
ur, ut = dth(P1)/r, -dxi(P1)/r
ux, uy = ur*C - ut*S, ur*S + ut*C                # Cartesian velocity of harmonic 1
gx = 2*np.real(np.conj(O1)*(-uy)); gy = 2*np.real(np.conj(O1)*ux)   # u^perp = (-u_y, u_x)
W2 = (1+r)*(1+r-x); Wh2 = (1+r)*(1+np.tanh(r-x)); V = (1+r)**0.25
ew = np.minimum(W2**2, Wh2**2.5*V**2); import os
sec=float(os.environ.get('SECTOR','9'))
ang=np.abs(np.angle(np.exp(1j*T)))
m = ((r[:, 0] >= rmin) & (r[:, 0] <= rmax))[:, None] & (ang <= sec)
g = ew*np.hypot(gx, gy); dg = ew*np.hypot(Dp(gx), Dp(gy)); rg = ew*np.hypot(Dr(gx), Dr(gy))
G, DG, RG = g[m].max(), dg[m].max(), rg[m].max()
i = np.unravel_index(np.argmax(np.where(m, dg, 0)), dg.shape)
print('r[%5.1f,%5.1f] ||g||_e=%.4e ||D_p g||_e=%.4e delta_p=%7.3f | r d_r: %7.3f | argmax D_p g: r=%.1f th=%.2f'
      % (rmin, rmax, G, DG, DG/G, RG/G, r[i[0], 0], th[i[1]]))
