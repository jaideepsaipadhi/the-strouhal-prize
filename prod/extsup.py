"""THE EXTERIOR FACTOR IN SUP NORM. In l^2 a Fourier multiplier has norm sup|m|; in SUP NORM it has
norm ||F^{-1}m||_{L^1} (Wiener algebra). The exterior Neumann-to-Dirichlet map is the multiplier
1/gam(xi_1), gam = sqrt(xi_1^2 + 2 i lam xi_1 + 2 lam i k Om), so

    ||A_ext^{-1}||_{inf->inf} = || F^{-1}[1/gam] ||_{L^1(dx_1)}   (finite: gam(0) != 0 for k>=1)

against the OLD l^2 value 1/|gam(0)| = 1/sqrt(2 lam k Om)."""
import numpy as np
lam, Om = 12.5, 0.4
print("   k   1/|gam(0)| (l^2)    ||F^{-1}[1/gam]||_{L^1} (sup)    ratio")
for k in (1,2,3,4):
    for (XI,NP) in ((4000.0, 1<<22),):
        xi = np.fft.fftfreq(NP, d=1.0/(2*XI))
        g  = np.sqrt(xi**2 + 2j*lam*xi + 2*lam*1j*k*Om + 0j)
        g  = np.where(g.real>=0, g, -g)
        ker = np.fft.fft(1.0/g)*(2*XI/NP)/(2*np.pi)
        dx  = np.pi/XI
        L1  = np.abs(ker).sum()*dx
        g0  = np.sqrt(2*lam*1j*k*Om+0j)
        print("   %d      %8.4f              %10.4f              %6.2f" % (k, 1/abs(g0), L1, L1*abs(g0)))
