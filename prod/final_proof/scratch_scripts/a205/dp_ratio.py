"""dp_ratio.py -- 205 §3.1: delta_p = ||r d_r g||_e / ||g||_e for the k=0 Reynolds-stress flux g = 2 Re(conj(om1) u1^perp)
on rings r in [rmin, R] of an orbit dump, vs the product-rule bound. FLOAT (IND).  usage: python3 dp_ratio.py ORBIT.npz rmin"""
import numpy as np, sys
z = np.load(sys.argv[1]); rmin = float(sys.argv[2]); rmax = float(sys.argv[3]) if len(sys.argv) > 3 else 1e9
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1); dxi = lambda F: np.gradient(F, xi, axis=0)
P1, O1 = z['PS1'], z['OM1']
ur, ut = dth(P1)/r, -dxi(P1)/r                      # polar velocity components of harmonic 1
# g = omega u^perp summed over j = +-1 : 2 Re(conj(O1) * u1^perp); u^perp = (-u_t, u_r) in polar frame
g_r = 2*np.real(np.conj(O1)*(-ut)); g_t = 2*np.real(np.conj(O1)*ur)
Dg_r, Dg_t = dxi(g_r), dxi(g_t)                      # r d_r = d_xi (componentwise in the polar frame, rotation-free)
x = r*np.cos(T); W2 = (1+r)*(1+r-x); Wh2 = (1+r)*(1+np.tanh(r-x)); V = (1+r)**0.25
ew = np.minimum(W2**2, Wh2**2.5*V**2); m = (r[:, 0] >= rmin) & (r[:, 0] <= rmax)
G = (ew*np.hypot(g_r, g_t))[m].max(); DG = (ew*np.hypot(Dg_r, Dg_t))[m].max()
Du = np.sqrt(np.abs(dth(dxi(P1))/r)**2 + np.abs(dxi(dxi(P1))/r)**2)       # ~ |r d_r u1| (leading part)
prod = (ew*2*(np.abs(dxi(O1))*np.hypot(np.abs(ur), np.abs(ut)) + np.abs(O1)*Du))[m].max()
print('||g||_e = %.4e   ||r d_r g||_e = %.4e   delta_p = %.3f   product-rule bound / ||g||_e = %.1f' % (G, DG, DG/G, prod/G))
