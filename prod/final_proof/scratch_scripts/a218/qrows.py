"""qrows.py -- 218 §2: IND ratios for the curl-data rows. q = curl g, g = 2Re(conj(om1) u1^perp) (Cartesian).
Prints, in the Round-8a weight e^{-1} = min(W^4, What^5 V^2): ||q||_e and the ratios
  dq  = ||(D_p+2) q||_e/||q||_e      (D_tau row, S = nu^{1/2} x^2 q, d_tau|_eta = D_p)
  dL  = ||(nu x d_y^2 + y/2 d_y + 1/2) q||_e/||q||_e   (D_L data row: L acting on S / x^2)
  dy, dyy = ||y d_y q||_e/||q||_e, ||nu x d_y^2 q||_e/||q||_e.   FLOAT (IND).
usage: SECTOR=0.5 python3 qrows.py ORBIT.npz rmin rmax"""
import numpy as np, sys, os
nu = float(os.environ.get('PPL_NU', 2/65))
z = np.load(sys.argv[1]); rmin, rmax = float(sys.argv[2]), float(sys.argv[3])
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.real(np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1))
dxi = lambda F: np.gradient(F, xi, axis=0, edge_order=2)
S, C = np.sin(T), np.cos(T)
dx = lambda F: (C*dxi(F) - S*dth(F))/r
dy = lambda F: (S*dxi(F) + C*dth(F))/r
Dp = lambda F: (1 - S**2/2)*dxi(F) - (S*C/2)*dth(F)
x, y = r*C, r*S
P1, O1 = z['PS1'], z['OM1']
ur, ut = dth(P1)/r, -dxi(P1)/r
ux, uy = ur*C - ut*S, ur*S + ut*C
gx = 2*np.real(np.conj(O1)*(-uy)); gy = 2*np.real(np.conj(O1)*ux)
q = dx(gy) - dy(gx)
W2 = (1+r)*(1+r-x); Wh2 = (1+r)*(1+np.tanh(r-x)); V = (1+r)**0.25
ew = np.minimum(W2**2, Wh2**2.5*V**2)
sec = float(os.environ.get('SECTOR', '9')); ang = np.abs(np.angle(np.exp(1j*T)))
m = ((r[:, 0] >= rmin) & (r[:, 0] <= rmax))[:, None] & (ang <= sec)
sup = lambda F: (ew*np.abs(F))[m].max()
qy = dy(q); qyy = dy(qy)
Q = sup(q)
out = dict(dq=sup(Dp(q)+2*q)/Q, dL=sup(nu*x*qyy + y*qy/2 + q/2)/Q, dy=sup(y*qy)/Q, dyy=sup(nu*x*qyy)/Q, dp=sup(Dp(q))/Q)
print('r[%5.1f,%5.1f] sec %.2f ||q||_e=%.3e ' % (rmin, rmax, sec, Q) + ' '.join('%s=%.3f' % kv for kv in out.items()))
