"""gamrows.py -- 227 §2: IND data-smoothness rows for the near part of d^k f0.
gamma_j := sup_{x>=xmin} (nu x)^{j/2} e_w |d_y^j q| / ||q||_e,  q = curl g (as 218 qrows.py), e_w = min(W^4, What^5 V^2).
Hypothesis used in 227: |d_y^j q| <= gamma_j (nu x)^{-j/2} e_w^{-1} ||q||_e.  FLOAT (IND).
usage: python3 gamrows.py ORBIT.npz xmin rmax"""
import numpy as np, sys, os
nu = float(os.environ.get('PPL_NU', 2/65))
z = np.load(sys.argv[1]); xmin, rmax = float(sys.argv[2]), float(sys.argv[3])
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.real(np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1))
dxi = lambda F: np.gradient(F, xi, axis=0, edge_order=2)
S, C = np.sin(T), np.cos(T)
dx = lambda F: (C*dxi(F) - S*dth(F))/r
dy = lambda F: (S*dxi(F) + C*dth(F))/r
x = r*C
P1, O1 = z['PS1'], z['OM1']
ur, ut = dth(P1)/r, -dxi(P1)/r
ux, uy = ur*C - ut*S, ur*S + ut*C
gx = 2*np.real(np.conj(O1)*(-uy)); gy = 2*np.real(np.conj(O1)*ux)
q = dx(gy) - dy(gx)
W2 = (1+r)*(1+r-x); Wh2 = (1+r)*(1+np.tanh(r-x)); V = (1+r)**0.25
ew = np.minimum(W2**2, Wh2**2.5*V**2)
m = (x >= xmin) & (r <= rmax) & (r >= 10)
Q = (ew*np.abs(q))[(r >= 10) & (r <= rmax) & (np.ones_like(x) > 0)].max()
out = []; F = q
for j in range(0, 4):
    out.append((nu*np.abs(x))**(j/2)*ew*np.abs(F)); F = dy(F)
print('x>=%5.1f r<=%5.1f ||q||_e=%.3e ' % (xmin, rmax, Q) + ' '.join('g%d=%.3f' % (j, o[m].max()/Q) for j, o in enumerate(out)))
