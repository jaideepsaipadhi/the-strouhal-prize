import mpmath as mp, math, numpy as np, sys
mp.mp.dps = 40
a = mp.mpf(65)/4
def Ecomp(z1, z2):
    r = mp.sqrt(z1**2+z2**2); g = mp.e**(a*z1)*mp.besselk(0, a*r)
    h = lambda u, v: (mp.log(mp.sqrt(u*u+v*v)) + mp.e**(a*u)*mp.besselk(0, a*mp.sqrt(u*u+v*v)))/(2*mp.pi)
    d1h = mp.diff(lambda u: h(u, z2), z1); d2h = mp.diff(lambda v: h(z1, v), z2)
    return [a*g/mp.pi - d1h, -d2h, d1h]
def gradE(z1, z2):
    return [mp.diff(lambda u: Ecomp(u, z2)[i], z1) for i in range(3)] + [mp.diff(lambda v: Ecomp(z1, v)[i], z2) for i in range(3)]
for R, T in ((0.5, 0.3), (0.05, 2.0), (0.002, 1.0)):
    g = gradE(R*mp.cos(T), R*mp.sin(T)); fro = mp.sqrt(sum(x**2*w for x, w in zip(g, (1, 2, 1, 1, 2, 1))))
    print(R, T, "mpmath nu r |gradE|_F =", mp.nstr(2*R*fro/65, 8))
