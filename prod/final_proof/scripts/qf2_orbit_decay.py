#!/usr/bin/env python3
"""93 (QF v2) -- measured harmonic decay of the SANDBOX orbit (orbit65_N40_Np49_K3: spec_core collocation, x = [psi, om (NT,Nx,Np), D, Om, Re]).
FLOAT, IND.  Run: python3 scripts/qf2_orbit_decay.py > scripts/qf2_orbit_decay.log   (<5 s)
Reports per time harmonic k: max|om_k|, L2(r dr dth)-norm (CGL/trapezoid), and the Chebyshev (xi) / Fourier (phi) coefficient tails
(last-4 coefficient magnitude relative to max) -- the orbit is coarse (N40/Np49, unresolved per ledger v9), so these are LOWER bounds on the
real tails and only the time ratios rho_k = ||om_{k+1}||/||om_k|| are used by qf2_model."""
import numpy as np
x = np.load('/root/cyl/prod/orbit65_N40_Np49_K3.npy'); N, Np, K = 40, 49, 3; NT = 2*K+1; Nx = N+1
n = NT*Nx*Np; psi = x[:n].reshape(NT, Nx, Np); om = x[n:2*n].reshape(NT, Nx, Np); D, Om, Re = x[2*n:]
print(f"sandbox orbit: N={N} Np={Np} K={K}  Om={Om:.6f} St={Om/np.pi:.6f} Re={Re:g}")
L = np.log(100.); xc = np.cos(np.pi*np.arange(Nx)/N); xi = L*(1-xc)/2; r = np.exp(xi)
omk = np.fft.fft(om, axis=0)/NT
# CGL (Clenshaw-Curtis) weights in x, then dr = r dxi = r L/2 dx; area r dr dth
w = np.zeros(Nx); th = np.pi*np.arange(Nx)/N
for j in range(Nx):
    s = sum((2/(1-4*q*q))*np.cos(2*q*th[j]) for q in range(1, N//2+1)); w[j] = (1+s)*2/N
w[0] /= 2; w[-1] /= 2
wr = w*(L/2)*r*r
prev = None
for k in range(K+1):
    f = omk[k]; mx = np.abs(f).max(); l2 = np.sqrt((wr[:, None]*np.abs(f)**2).sum()*2*np.pi/Np)
    c = np.fft.fft(f, axis=1)/Np; cm = np.abs(c).max(0); cm = np.fft.fftshift(cm)
    ch = np.polynomial.chebyshev.chebfit(xc, f, N); chm = np.abs(ch).max(1)
    print(f"k={k}: max|om_k|={mx:.3e}  L2={l2:.3e}" + (f"  ratio={l2/prev:.3f}" if prev else "") +
          f"  | phi-Fourier tail (|m|~24)/max={max(cm[0],cm[-1])/cm.max():.1e}  xi-Cheb tail (n>=37)/max={chm[-4:].max()/chm.max():.1e}")
    prev = l2 if k else None
