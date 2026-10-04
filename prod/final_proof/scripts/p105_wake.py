"""105 sanity (float, INDICATIVE, ~seconds): size of the mean-wake coupling
w0 = sup_x W(x) * int |grad G(x-y)| * |vbar0(y)| / W(y) dy   (one flux monomial)
with the scalar steady Oseen kernel G = (2 pi nu)^-1 e^{a z1} K0(a|z|) as a proxy for 07's tensor,
far-wake deficit vbar0 = F/sqrt(4 pi nu y1) exp(-y2^2/(4 nu y1)) (y1>0), F = drag = 1.362.
Also: k != 0 accumulated-phase proxy  dU(R)/(nu k Omega)."""
import numpy as np
from scipy.special import k0e, k1e
nu = 2/65; a = 1/(2*nu); F = 1.362
def gradG(z1, z2):
    r = np.hypot(z1, z2); r = np.maximum(r, 1e-9)
    ex = np.exp(a*(z1 - r))          # e^{a z1} * e^{-a r}, K scaled
    K0, K1 = k0e(a*r), k1e(a*r)
    g1 = a*K0 - a*K1*z1/r; g2 = -a*K1*z2/r
    return np.hypot(g1, g2)*ex/(2*np.pi*nu)
def W(x1, x2):
    r = np.hypot(x1, x2); return np.sqrt((1+r)*(1+r-x1))
def vbar(y1, y2):
    out = np.zeros_like(y1); m = y1 > 1
    out[m] = F/np.sqrt(4*np.pi*nu*y1[m])*np.exp(-y2[m]**2/(4*nu*y1[m])); return out
R1 = 100.0
print("sup W|vbar0| on centreline:", F/np.sqrt(4*np.pi*nu))
for X in (200., 400., 1600., 6400.):
    # integrate over wake region y1 in [R1, X+30], |y2| <= 8 sqrt(nu y1) (vbar negligible outside)
    y1 = np.concatenate([np.linspace(R1, X-3, 4000), np.linspace(X-3, X+3, 4000)[1:]])
    tot = 0.0
    for i in range(len(y1)-1):
        ym = 0.5*(y1[i]+y1[i+1]); h = y1[i+1]-y1[i]
        w = 8*np.sqrt(nu*ym); y2 = np.linspace(-w, w, 401)
        Y1 = np.full_like(y2, ym)
        f = gradG(X-Y1, -y2)*vbar(Y1, y2)/W(Y1, y2)
        tot += h*np.trapezoid(f, y2)
    print(f"X={X:6.0f}: W(X)*int |gradG| |vbar0|/W = {W(np.array(X),np.array(0.)) * tot:.3f}")
Om = 0.48
for R in (100., 1000., 1e4):
    dU = F/np.sqrt(4*np.pi*nu*R)
    print(f"R={R:7.0f}: deficit {dU:.3f};  phase proxy dU/(nu k Om) at k=1,5,25: "
          + ", ".join(f"{dU/(nu*k*Om):.2f}" for k in (1,5,25)))
