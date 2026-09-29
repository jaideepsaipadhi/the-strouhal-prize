"""(B1) THE ZERO-FREQUENCY CONVOLUTION ESTIMATE.

The k=0 mean-flow solve is bounded in the weighted-sup setting iff

    (*)   C := sup_x  W(x) * INT |grad E_0(x-y)| W(y)^{-2} dy   <   infinity,
          W(x) = (1 + lam r)^{1/2} (1 + lam s)^{1/2},   s = r - x_1,

with E_0 the STEADY (k=0) Oseen tensor. W^{-1} is the decay a wake-like field has; W^{-2} is what the
quadratic forcing u (x) u then has; grad E_0 is the solution operator in divergence form. Because the
far-field transfer already gives |E_k| <= |E_0| and |grad E_k| <= sqrt(2)|grad E_0| pointwise, (*) at
k = 0 is the UNIFORM-IN-k statement -- one integral serves the whole harmonic tower.

Everything is done at lam = 1: the scaling x -> x/lam carries the general case, and the weight was
defined with lam inside precisely so that it does.

WHAT IS BEING TESTED. A hand estimate on the wake axis at distance R says both halves of the integral
(near the source, and near the field point) contribute at order R^{-1/2}, so W*I = O(1) with NO
logarithm and NO margin. That is the borderline 2D signature, and it is exactly the kind of exponent
this project has got wrong twice before by hand, so it is checked against the closed-form tensor.

    saturating in R   -> (B1) closes in the sup-weight space already in use
    growing like ln R -> the sup-weight setting is dead for k=0 and the space must change
"""
import numpy as np
from scipy.special import k0e, k1e

TWO_PI = 2*np.pi

def _phi_derivs(x1, x2):
    """Second derivatives of Phi = (H + G)/(2 lam) at lam = 1, plus grad G.
    H = log r /(2pi),  G = e^{x1} K_0(r) /(2pi)."""
    r = np.hypot(x1, x2); r = np.maximum(r, 1e-300)
    K0 = k0e(r); K1 = k1e(r); e = np.exp(np.minimum(x1-r, 700.0))   # e^{x1}K_nu(r) = e^{x1-r} (e^r K_nu)
    # grad G
    G1 = (e*(K0 - K1*x1/r))/TWO_PI
    G2 = (-e*K1*x2/r)/TWO_PI
    # grad H
    H1 = x1/(TWO_PI*r*r); H2 = x2/(TWO_PI*r*r)
    return G1, G2, H1, H2

def gradE_abs(x1, x2, h=1e-4):
    """|grad E| (Frobenius over the 3 independent entries x 2 directions), by central differences on
    the closed form  E11 = G - d1 Phi,  E22 = d1 Phi,  E12 = -d2 Phi,  Phi = (H+G)/2  at lam = 1."""
    def entries(a, b):
        r = np.hypot(a, b); r = np.maximum(r, 1e-300)
        G = np.exp(np.minimum(a-r, 700.0))*k0e(r)/TWO_PI
        G1, G2, H1, H2 = _phi_derivs(a, b)
        P1 = 0.5*(H1 + G1); P2 = 0.5*(H2 + G2)
        return G - P1, P1, -P2                      # E11, E22, E12
    tot = 0.0
    for d in (0, 1):
        da = h if d == 0 else 0.0; db = h if d == 1 else 0.0
        ep = entries(x1+da, x2+db); em = entries(x1-da, x2-db)
        for p, m in zip(ep, em):
            tot = tot + ((p-m)/(2*h))**2
    return np.sqrt(tot)

BETA = 0.5   # exponent on (1+lam r); the (1+lam s) exponent is held at 1/2

def Winv2(y1, y2):
    r = np.hypot(y1, y2); s = r - y1
    return 1.0/(((1.0+r)**(2*BETA))*(1.0+s))

def W(x1, x2):
    r = np.hypot(x1, x2); s = r - x1
    return ((1.0+r)**BETA)*np.sqrt(1.0+s)

def graded(lo, hi, n):
    """log-graded nodes on [lo,hi] with trapezoid weights."""
    e = np.linspace(np.log(lo), np.log(hi), n); v = np.exp(e)
    w = np.gradient(v)
    return v, w

def I_at(x1, x2, T=None, delta=0.05, n=420):
    """INT |grad E(x-y)| W(y)^{-2} dy on a graded tensor grid in (y1, y2), excising |y-x| < delta
    (whose contribution is added analytically: |grad E| ~ 1/(2 pi |z|) there, giving delta*W(x)^{-2})."""
    R = np.hypot(x1, x2)
    if T is None: T = max(40.0, 12*R)
    a, wa = graded(1e-3, T, n)
    y1 = np.concatenate([-a[::-1], a]); w1 = np.concatenate([wa[::-1], wa])
    b, wb = graded(1e-3, T, n)
    y2 = np.concatenate([-b[::-1], b]); w2 = np.concatenate([wb[::-1], wb])
    Y1, Y2 = np.meshgrid(y1, y2, indexing='ij')
    Wt = w1[:, None]*w2[None, :]
    Z1 = x1 - Y1; Z2 = x2 - Y2
    d = np.hypot(Z1, Z2)
    g = np.where(d < delta, 0.0, gradE_abs(Z1, Z2))
    val = float(np.sum(g*Winv2(Y1, Y2)*Wt))
    return val + delta*Winv2(x1, x2)

def beta_scan():
    """IS beta = 1/2 FORCED? With W = (1+r)^beta (1+s)^{1/2} the wake-axis scaling argument gives
    W*I ~ R^{1/2 - beta}: bounded iff beta >= 1/2, and beta > 1/2 demands more decay than the Oseen
    kernel supplies, so beta = 1/2 is the UNIQUE admissible exponent and it sits exactly at the
    borderline. Tested here, since the same algebra has been got wrong by hand before."""
    global BETA
    print('W*I on the wake axis vs beta   (predicted growth R^{1/2-beta})')
    print('  beta     R=20      R=80     R=320    measured exponent   predicted')
    for b in (0.35, 0.50, 0.65):
        BETA = b; vals = []
        for R in (20.0, 80.0, 320.0):
            vals.append(W(R, 0.0)*I_at(R, 0.0))
        e = np.log(vals[2]/vals[0])/np.log(16.0)
        print('  %.2f  %8.4f  %8.4f  %8.4f        %+.3f            %+.3f'
              % (b, vals[0], vals[1], vals[2], e, 0.5-b))
    BETA = 0.5

if __name__ == '__main__':
    print('lam = 1.  x on the WAKE AXIS (s = 0), the worst direction.')
    print('   R        I(x)        W(x)      W*I      ratio')
    prev = None
    for R in (5.0, 20.0, 80.0, 320.0):
        I = I_at(R, 0.0); Wx = W(R, 0.0); v = Wx*I
        print('  %6.0f  %10.4e  %8.3f  %8.4f   %s'
              % (R, I, Wx, v, ('%.3f' % (v/prev)) if prev else '--'))
        prev = v
    print()
    print('CONTROL: same points, box T doubled (must not move if the tail is captured)')
    for R in (20.0, 80.0):
        I1 = I_at(R, 0.0); I2 = I_at(R, 0.0, T=max(40.0, 24*R))
        print('   R=%5.0f  W*I  %8.4f -> %8.4f   (%.2f%%)'
              % (R, W(R,0)*I1, W(R,0)*I2, 100*abs(I2-I1)/I1))
    print()
    print('OTHER DIRECTIONS at |x| = 80 (theta from the wake axis):')
    for frac in (0.0, 0.25, 0.5, 0.75, 1.0):
        th = np.pi*frac; x1 = 80*np.cos(th); x2 = 80*np.sin(th)
        I = I_at(x1, x2); print('   theta/pi = %.2f   W*I = %8.4f' % (frac, W(x1,x2)*I))
    print()
    beta_scan()
