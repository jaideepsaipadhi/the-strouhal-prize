"""322 probe B (IND): structure of the k=1 far field.
(1) forcing g(x) from INTERIOR sources [R0, X] (street a e^{-gam s}) at x > X: modulus, phase relative to e^{-i th s}, decay;
(2) exterior self-interaction of an induced (ungauged-smooth) field y = e^{-i th s} v(x), v = (X/x)^p on x >= X:
    |C (S - ell) y| / |th v|  (Born ratio; must be << 1 for a closed-form exterior ansatz)."""
import numpy as np, math, os
from base322 import M
k = 1; g = M.gam(k); t = M.th(k); nu = M.nu; R0 = M.R0
xi, wxi = M.xi, M.wxi
def QP(xr, xs, q):
    b2r, b2f = nu*xr, nu*xs
    Q = np.sqrt(2*np.pi*b2r)*np.exp(-b2r*q*q/2)*(.5+b2r*q*q/2); P = 2*np.sqrt(np.pi*b2f)*np.exp(-b2f*q*q)
    Pr = 2*np.sqrt(np.pi*b2r)*np.exp(-b2r*q*q); return Q, P, Pr
def ellC(x):
    ell = sum(wq*QP(x, x, q)[0]*QP(x, x, q)[2]*(1j*t/(t*t+q*q)) for q, wq in zip(xi, wxi)); return ell, M.Mk(k, x)/abs(ell)
def Sop(x, xs, f, theta):   # (S f)(x) = sum_xi Q x int 1/2 sgn(x-x') e^{-xi|x-x'|} e^{i theta (x'-x)} P f/x' dx'  (trapezoid on xs, x in xs)
    out = 0j
    for q, wq in zip(xi, wxi):
        Q, P, _ = QP(x, xs, q); ker = .5*np.sign(x-xs)*np.exp(-q*np.abs(x-xs)+1j*theta*(xs-x))
        out += wq*Q*x*np.trapezoid(ker*P*f/xs, xs)
    return out
# (1) far field of the interior street
for X in ([] if os.environ.get('XB') else [1500.0, 3000.0, 5000.0]):
    xs = np.linspace(R0, X, int((X-R0)/0.05)+1); f = 0.2228*np.exp(-g*(xs-R0))
    print(f"X={X:.0f}: interior street far field at x > X  (y-units, k=1, includes C(x))")
    for d in [0, 10, 100, 1000, 1e4]:
        x = X+d; ell, C = ellC(x)
        gx = -C*Sop(x, xs, f, t)
        print(f"   x-X={d:7.0f}  |g|={abs(gx):.3e}  phase(g)+th*(x-X)={(np.angle(gx)+t*(x-X)+np.pi)%(2*np.pi)-np.pi:+.3f}  |g|*(x-R0)={abs(gx)*(x-R0):.3e}")
# (2) Born ratio of exterior self-interaction for the induced field
import os
for X in [float(v) for v in os.environ.get('XB','1500,3000,5000').split(',')]:
    for p in [0.5, 1.0]:
        xs = X*np.exp(np.linspace(0, math.log(1e3), 40001)); v = (X/xs)**p
        rs = []
        for x in [X*1.5, X*3, X*10]:
            i = np.argmin(abs(xs-x)); x = xs[i]; ell, C = ellC(x)
            # gauged y = e^{-i th (x-R0)} v ; kernel phase e^{i th (x'-x)} cancels the carrier => theta=0 kernel on v, times e^{-i th (x-R0)}
            Sy = Sop(x, xs, v, 0.0); N = -C*(Sy - ell*v[i])
            rs.append(abs(N)/(abs(t)*v[i]))
        print(f"X={X:.0f} p={p}: Born ratio |C(S-ell)y|/(|th| |v|) at x=1.5X,3X,10X: " + ", ".join(f"{r:.3e}" for r in rs))
