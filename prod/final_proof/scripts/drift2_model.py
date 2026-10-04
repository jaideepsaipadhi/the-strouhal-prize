# 40_WALL_DRIFT2 §5: exact mode-by-mode evaluation of first and second order loop terms in the
# rotation-invariant shear model U = tau0 * y * e_theta (the j=0, m=0 part of the wall drift), tau0 = 1.
# FLOAT, INDICATIVE: measures how much of the 40 §4 bound is route cost.   Usage: python3 drift2_model.py [Omega] (~1 min)
import sys, math
import numpy as np
from scipy.special import kve, ive
nu = 2.0/65.0
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
def solve(n, kap, r, f):
    """whole-plane mode-n solve of (lam - nu Delta_n) u = f, f supported on r>=1 (grid r), lam = nu kap^2"""
    z = kap*r; iv_ = ive(n, z); kv_ = kve(n, z); a = kap.real
    h = np.diff(r); N = len(r)
    A = np.zeros(N, complex); B = np.zeros(N, complex)
    gI = iv_*f*r; gK = kv_*f*r
    for i in range(1, N):
        A[i] = A[i-1]*np.exp(-kap*h[i-1]) + h[i-1]/2*(gI[i-1]*np.exp(a*r[i-1] - kap*r[i]) + gI[i]*np.exp(a*r[i] - kap*r[i]))
    for i in range(N-2, -1, -1):
        B[i] = B[i+1]*np.exp(-kap*h[i]) + h[i]/2*(gK[i+1]*np.exp(-kap*(r[i+1] - r[i])) + gK[i])
    return (kv_*A + iv_*np.exp(-1j*kap.imag*r)*B)/nu
def slip(n, kap, r, w):
    beta = -np.trapezoid(w*r**(1 - n), r)
    return kap*kve(n, kap)/kve(n - 1, kap)*beta
def model(k, nlist):
    s = math.sqrt(k*OM/nu); kap = s*np.exp(1j*np.pi/4)
    y = np.concatenate([np.geomspace(1e-7, 1.0/s, 400), np.linspace(1.0/s, 60.0/s, 6000)[1:]])
    r = 1 + y
    out = []
    for n in nlist:
        g = kve(n, kap*r)/kve(n, kap)*np.exp(-kap*(r - 1))
        d = -1j*n*(y/r)*g                  # -P omega_L,  P w = (1/r) d_theta(U_theta w) = i n (y/r) w
        wd = solve(n, kap, r, d)
        a1 = slip(n, kap, r, wd)
        w2 = solve(n, kap, r, -1j*n*(y/r)*wd)   # G P G d   (sign irrelevant)
        a2 = slip(n, kap, r, w2)
        out.append((n, abs(a1), abs(a2)))
    return s, out
if __name__ == "__main__":
    print("Omega=%.2f, U = y e_theta (tau0 = 1).  |a1| = first-order loop gain, |a2| = second-order (G P G d) gain, per unit a'" % OM)
    for k in [287, 1000]:
        s, out = model(k, [1, 2, 4, 8, 16, 32, 48, 64, 96, 128, 192])
        KO = k*OM
        m1 = max(o[1] for o in out); m2 = max(o[2] for o in out)
        print(" k=%d s=%.1f   30's bound 4.36/(K Om) = %.4f" % (k, s, 4.36/KO))
        for n, a1, a2 in out: print("   n=%4d  |a1|=%.3e (x KOm = %.3f)   |a2|=%.3e (x (KOm)^2 = %.3f)" % (n, a1, a1*KO, a2, a2*KO**2))
        print("  sup_n: |a1| KOm = %.3f,  |a2| (KOm)^2 = %.3f   => model dq = %.3e tau0^2 ; ratio a2/a1^2 = %.2f" % (m1*KO, m2*KO**2, m2, m2/m1**2))
    # self-test of the whole-plane solver: phi = y^2 e^{-s y} (C^1 across r=1), f = (lam - nu Delta_n) phi
    s = math.sqrt(287*OM/nu); kap = s*np.exp(1j*np.pi/4)
    y = np.concatenate([np.geomspace(1e-7, 1.0/s, 400), np.linspace(1.0/s, 60.0/s, 6000)[1:]]); r = 1 + y
    for n in [1, 8, 64]:
        ph = y**2*np.exp(-s*y); p1 = (2*y - s*y*y)*np.exp(-s*y); p2 = (2 - 4*s*y + s*s*y*y)*np.exp(-s*y)
        f = nu*kap**2*ph - nu*(p2 + p1/r - n*n*ph/r**2)
        u = solve(n, kap, r, f)
        print("  solver self-test n=%d: max|u-phi|/max|phi| = %.2e" % (n, np.max(abs(u - ph))/np.max(abs(ph))))
