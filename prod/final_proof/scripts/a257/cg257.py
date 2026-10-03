# 257: weighted interior gradient constants for L = Ubar.grad - nu Lap (+ i Omega) via the EXACT Oseen fundamental solution
# Phi = (a/pi) e^{a x} K0(a r), a = 1/(2 nu), (d_x - nu Lap) Phi = delta.  Float quadrature (IND).
# For |k| <= K e^{-beta d}, |f| <= S e^{-beta d}, M := sup e^{beta d}|grad k| (finite a priori), delta := sup|Ubar - e1|:
#   M <= [K (I1 + I2 + Omega I3) + S I3] / (1 - delta I3),
#   I1 = int w |grad Phi| |-c_x + nu Lap c|, I2 = 2 nu int w |Hess Phi|_op |grad c|, I3 = int w |grad Phi| c,
#   z = p - q, c(z) = cutoff (=chi(q)), w(z) = exp(beta (ay |z_y| + tau max(0,-z_x)))  (d convex => d(p)-d(q) <= grad d(p).z exactly).
import numpy as np, sys
from scipy.special import k0e, k1e
nu = 2/65; a = 1/(2*nu)
def derivs(X, Y):
    r = np.hypot(X, Y); E = np.exp(-a*(r - X)) * a/np.pi
    K0 = k0e(a*r); K1 = k1e(a*r)
    F1 = -a*K1; F2 = a*a*(K0 + K1/(a*r))
    Px = E*(a*K0 + F1*X/r); Py = E*F1*Y/r
    Pxx = E*(a*a*K0 + 2*a*F1*X/r + F2*X*X/r**2 + F1*(1/r - X*X/r**3))
    Pxy = E*(a*F1*Y/r + F2*X*Y/r**2 - F1*X*Y/r**3)
    Pyy = E*(F2*Y*Y/r**2 + F1*(1/r - Y*Y/r**3))
    return E*K0, Px, Py, Pxx, Pxy, Pyy
def ramp(t):  # sin^2 ramp 0->1 on [0,1], with derivatives
    t = np.clip(t, 0, 1); return np.sin(np.pi*t/2)**2, np.pi/2*np.sin(np.pi*t), np.pi**2/2*np.cos(np.pi*t)
def cutoff(X, Y, Lb, hf, rho, fb, fy):
    # support z_x in [-hf, Lb], |z_y| <= rho; plateau z_x in [-hf*(1-ff), Lb*(1-fb)], |z_y| <= rho*(1-fy); forward ramp full hf (ff=1)
    rb = Lb*fb; ry = rho*fy
    # x part
    A = np.ones_like(X); Ax = np.zeros_like(X); Axx = np.zeros_like(X)
    m = X > Lb - rb; g, g1, g2 = ramp((Lb - X[m])/rb); A[m] = g; Ax[m] = -g1/rb; Axx[m] = g2/rb**2
    if hf > 0:
        m = X < 0; g, g1, g2 = ramp((X[m] + hf)/hf); A[m] = g; Ax[m] = g1/hf; Axx[m] = g2/hf**2
    B = np.ones_like(Y); By = np.zeros_like(Y); Byy = np.zeros_like(Y)
    ay = np.abs(Y); m = ay > rho - ry; g, g1, g2 = ramp((rho - ay[m])/ry); B[m] = g; By[m] = -np.sign(Y[m])*g1/ry; Byy[m] = g2/ry**2
    out = (X > Lb) | (X < -hf) | (ay > rho)
    for arr in (A, Ax, Axx): arr[out] = 0
    return A*B, Ax*B, A*By, Axx*B + A*Byy
def integrals(Lb, hf, rho, fb, fy, beta, ay, tau, n=1400):
    # polar grid (removes the 1/|z| singularity of grad Phi); exact over the rectangle bounding box
    Rm = np.hypot(max(Lb, hf), rho)
    xg, wg = np.polynomial.legendre.leggauss(n)
    # radial: split [0, Rm] into geometric panels for resolution near 0
    edges = np.concatenate([[0], Rm*np.geomspace(1e-5, 1, 40)])
    rr = []; wr = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        xs, ws = np.polynomial.legendre.leggauss(24); rr.append((hi-lo)/2*xs + (hi+lo)/2); wr.append((hi-lo)/2*ws)
    rr = np.concatenate(rr); wr = np.concatenate(wr)
    th = (np.arange(n) + 0.5)*2*np.pi/n; wt = 2*np.pi/n
    R, T = np.meshgrid(rr, th); WR = np.meshgrid(wr, th)[0]
    X = R*np.cos(T); Y = R*np.sin(T); dA = WR*R*wt
    c, cx, cy, lap = cutoff(X, Y, Lb, hf, rho, fb, fy)
    _, Px, Py, Pxx, Pxy, Pyy = derivs(X, Y)
    gP = np.hypot(Px, Py)
    tr = (Pxx + Pyy)/2; dd = np.sqrt(((Pxx - Pyy)/2)**2 + Pxy**2); Hop = np.abs(tr) + dd
    w = np.exp(beta*(ay*np.abs(Y) + tau*np.maximum(0, -X)))
    I1 = np.sum(w*gP*np.abs(-cx + nu*lap)*dA)
    I2 = np.sum(2*nu*w*Hop*np.hypot(cx, cy)*dA)
    I3 = np.sum(w*gP*c*dA)
    return I1, I2, I3
def selftest():
    # representation check on a smooth test function k: grad k(0) = int grad Phi(z) L0(chi k)(q) dq, q = -z
    Lb, hf, rho = 0.3, 0.1, 0.1; n = 1400
    Rm = np.hypot(Lb, rho); edges = np.concatenate([[0], Rm*np.geomspace(1e-5, 1, 40)])
    rr = []; wr = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        xs, ws = np.polynomial.legendre.leggauss(24); rr.append((hi-lo)/2*xs + (hi+lo)/2); wr.append((hi-lo)/2*ws)
    rr = np.concatenate(rr); wr = np.concatenate(wr)
    th = (np.arange(n)+0.5)*2*np.pi/n; R, T = np.meshgrid(rr, th); WR = np.meshgrid(wr, th)[0]
    X = R*np.cos(T); Y = R*np.sin(T); dA = WR*R*2*np.pi/n
    c, cx, cy, lap = cutoff(X, Y, Lb, hf, rho, 0.5, 0.5)
    qx, qy = -X, -Y
    k = np.sin(3*qx + .3)*np.cos(5*qy + .2); kx = 3*np.cos(3*qx+.3)*np.cos(5*qy+.2); ky = -5*np.sin(3*qx+.3)*np.sin(5*qy+.2)
    kl = -34*k
    # chi(q) = c(-q): d/dq = -d/dz
    chx, chy, chl = -cx, -cy, lap
    L0 = (c*kx + chx*k) - nu*(c*kl + 2*(chx*kx + chy*ky) + chl*k)
    _, Px, Py, *_ = derivs(X, Y)
    print('selftest grad k(0): quad', np.sum(Px*L0*dA), np.sum(Py*L0*dA), ' exact', 3*np.cos(.3)*np.cos(.2), -5*np.sin(.3)*np.sin(.2))
if __name__ == '__main__':
    selftest()
