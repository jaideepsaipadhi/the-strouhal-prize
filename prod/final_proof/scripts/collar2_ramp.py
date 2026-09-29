#!/usr/bin/env python3
"""87 -- k = 0 kernel constants on sub-regions of the collar, for the cutoff-placement lever (87 §3.3).  FLOAT, IND.
   Lam_R(k=0; r1, r2) = sup_{|x|>=100} W(x) || |E_0|_F(x-.) ||_{L2(r1<=|y|<=r2)}      (E_0 = 08's k = 0 Oseen tensor)
   Lam_h(r1, r2)      = sup_{|x|>=100} W(x) || 1/(2 pi |x-.|) ||_{L2(r1<=|y|<=r2)}   (Laplace gradient kernel, route (ii))
Same kernel and polar quadrature as a1_weak.py (66), whose Lambda_R(98,100) = 292.5 is reproduced as the check.
Run: python3 scripts/collar2_ramp.py > scripts/collar2_ramp.log   (~4-6 min)"""
import sys, time, json, math, numpy as np
from scipy.special import k0e, k1e
nu = 2/65; a = 1/(2*nu)
def W(x1, x2):
    r = np.hypot(x1, x2); return np.sqrt((1+r)*(1+r-x1))
def Ecomp(z1, z2):
    r = np.hypot(z1, z2); s = r - z1; x = a*r; c = z1/r; sn = z2/r
    e = np.exp(-a*s); E0 = k0e(x); E1 = k1e(x)
    g = e*E0; g1 = a*e*(E0 - c*E1); g2 = -a*e*sn*E1
    h1 = (c/r + g1)/(2*np.pi); h2 = (sn/r + g2)/(2*np.pi)
    return a*g/np.pi - h1, -h2, h1
def Efro(z1, z2):
    E11, E12, E22 = Ecomp(z1, z2); return np.sqrt(E11**2 + 2*E12**2 + E22**2)
def Lap(z1, z2):
    return 1/(2*np.pi*np.hypot(z1, z2))
def polar_int(x1, x2, fn, r1, r2, nrho=700, nphi=2400):
    R = np.hypot(x1, x2); lo = max(1e-7, R - r2 - 0.01); hi = R + r2 + 0.01
    rho = np.geomspace(lo, hi, nrho) if lo < 1 else np.linspace(lo, hi, nrho)
    ph = np.linspace(-np.pi, np.pi, nphi, endpoint=False)
    dr = np.gradient(rho); dph = ph[1] - ph[0]; tot = 0.0
    cp, sp = np.cos(ph), np.sin(ph)
    for i0 in range(0, len(rho), 50):
        Rh = rho[i0:i0+50, None]; z1 = Rh*cp; z2 = Rh*sp
        ry = np.hypot(x1 - z1, x2 - z2); ind = (ry >= r1) & (ry <= r2)
        if not ind.any(): continue
        F = np.zeros_like(z1); F[ind] = fn(z1[ind], z2[ind])**2
        tot += (F*(Rh*dr[i0:i0+50, None])).sum()*dph
    return tot
REG = [(98, 100), (98, 99), (99, 100), (99, 99.5), (99.5, 100), (99.5, 99.75), (99.75, 100), (99.75, 99.875), (99.875, 100)]
if __name__ == '__main__':
    t0 = time.time(); out = {}
    ths = sorted(set([round(x, 3) for x in np.linspace(0, math.pi, 13)] + [1.2, 1.3, 1.35, 1.41, 1.47, 1.55, 1.7]))
    print("collar2_ramp: k = 0 sub-collar kernel constants (FLOAT, IND). sup over x = (R cos th, R sin th), R in {100, 100.1}, th grid", ths)
    for (r1, r2) in REG:
        bestR = (0, None); bestH = (0, None)
        for R in (100.0, 100.1):
            for th in ths:
                x1, x2 = R*math.cos(th), R*math.sin(th); w = W(x1, x2)
                vR = w*math.sqrt(polar_int(x1, x2, Efro, r1, r2))
                if vR > bestR[0]: bestR = (vR, (R, th))
                if r2 <= 99.5 or (r1, r2) == (98, 99):
                    vH = w*math.sqrt(polar_int(x1, x2, Lap, r1, r2))
                    if vH > bestH[0]: bestH = (vH, (R, th))
        print(f"  [{r1}, {r2}]: Lam_R(0) = {bestR[0]:8.2f} at {bestR[1]};  Lam_h = {bestH[0]:7.2f} at {bestH[1]}   ({time.time()-t0:.0f}s)", flush=True)
        out[f"{r1}-{r2}"] = dict(LamR0=bestR[0], argR=bestR[1], Lamh=bestH[0], argh=bestH[1])
    json.dump(out, open(__file__.replace('.py', '.json'), 'w'), indent=1)
    print(f"done {time.time()-t0:.0f}s")
