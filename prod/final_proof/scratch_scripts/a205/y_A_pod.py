"""y_A_pod.py -- 205 §1 POD: interface rows for group A from an orbit dump db_orbit_R{R}_*_N{N}.npz
(keys xi=log r, th, PS0, OM0 [k=0 total], PS1, OM1 [k=1 complex], Om).  FLOAT (IND).  Prints, on rings r in [rmin, R]:
  k=0 (uncapped W^2=(1+r)(1+r-x)):  sup W|u0-e1|, sup W|om0|, and the same with capped What^2=(1+r)(1+tanh(r-x)) + ratio;
  k=1 (R-b weights, V=(1+r)^{1/4}): d1 = sup What^3 V|u1|, a1 = sup What^2 V|om1|, G1 = sup What^2 V|grad om1|,
      and the Reynolds-stress curl-data bound ||q||_e <= d_1 G_{-1} + d_{-1} G_1 = 2 d1 G1 (ASM/A_ROUND4 A2, constant 1),
      D_p versions (r d_r) of d1, G1 -> the D_p g row bound  ||r d_r g||_e <= 2(Dd1 a1' + d1 Da1) (see 205 §3.1).
usage: python3 y_A_pod.py ORBIT.npz [rmin]      e.g.  python3 y_A_pod.py /path/db_orbit_R200_h0.03_N256.npz 150"""
import numpy as np, sys
z = np.load(sys.argv[1]); rmin = float(sys.argv[2]) if len(sys.argv) > 2 else 0.75*np.exp(z['xi'][-1])
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th)
k = np.fft.fftfreq(N, 1.0/N)
def dth(F): return np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1)
def dr(F): return np.gradient(F, xi, axis=0)/r          # d/dr = (1/r) d/dxi
x = r*np.cos(T); W2 = (1+r)*(1+r-x); Wh2 = (1+r)*(1+np.tanh(r-x)); V = (1+r)**0.25
m = (r[:, 0] >= rmin)
def vel(P): return np.sqrt(np.abs(dth(P)/r)**2 + np.abs(dr(P))**2)
ps0p = z['PS0'] - r*np.sin(T)                           # perturbation of the uniform stream (convention check below)
u0 = vel(ps0p).real; om0 = np.abs(z['OM0'])
print('convention check: max|PS0 - r sin th| on outer ring / R =', np.abs(ps0p[-1]).max()/r[-1, 0])
for lab, WW in (('uncapped W', np.sqrt(W2)), ('capped What', np.sqrt(Wh2))):
    print(lab, ' sup W|u0-e1| = %.4e   sup W|om0| = %.4e' % ((WW*u0)[m].max(), (WW*om0)[m].max()))
print('sup W/What on the rings used = %.3f  (205 §4: <= 14.16 on r = R0)' % (np.sqrt(W2/Wh2)[m].max()))
P1, O1 = z['PS1'], z['OM1']; u1 = vel(P1); go1 = np.sqrt(np.abs(dr(O1))**2 + np.abs(dth(O1)/r)**2)
Wh = np.sqrt(Wh2); d1 = (Wh**3*V*u1)[m].max(); a1 = (Wh**2*V*np.abs(O1))[m].max(); G1 = (Wh**2*V*go1)[m].max()
Dd1 = (Wh**3*V*vel(r*dr(P1)))[m].max(); Da1 = (Wh**2*V*np.abs(r*dr(O1)))[m].max()
print('k=1: d1 %.4e  a1 %.4e  G1 %.4e  ->  ||q||_e <= 2 d1 G1 = %.4e' % (d1, a1, G1, 2*d1*G1))
print('D_p rows: sup What^3 V|D_p u1| %.4e, sup What^2 V|r d_r om1| %.4e' % (Dd1, Da1))
print('NOTE: rows are evaluated on the dump grid only (r <= R); the exterior sup over r >= R0 needs the Oseen-periodic',
      'extension (decay rate Im xi_1 ~ nu k^2 Om^2), i.e. the certificate rows, not this dump.')
