"""372: Hermite-outer-zone prototype on EXACT Oseen far-field solutions (k=0 and k=1).
omega_k = -kappa_k (y/r) e^{x/2nu} K1(kappa_k r)  solves  ik Om w + d_x w - nu Lap w = 0  (exact; plus a K0 mode).
Per ring: L2-project omega onto (a) Fourier |m|<=M, (b) F_m0 + Hermite He_j(z)e^{-z^2/4}, z = sigma/(s sqrt(nu)), sigma = 2 sqrt(r) sin(theta/2).
Then PDE RESIDUAL of the projection (5-pt FD in r on smooth per-ring projections, FFT in theta), relative to sup|d_x omega|.
"""
import numpy as np, scipy.special as sp
from numpy.polynomial.hermite_e import hermevander
nu=2/65; Om=0.4392314457; NT=8192
th=np.linspace(-np.pi,np.pi,NT,endpoint=False); mfft=np.fft.fftfreq(NT,1/NT)
def exact(r,k):
    kap=np.sqrt(1+4j*nu*k*Om)/(2*nu); x=r*np.cos(th); y=r*np.sin(th)
    E=np.exp(x/(2*nu)-kap*r)
    w1=-kap*(y/r)*E*sp.kve(1,kap*r); w0=E*sp.kve(0,kap*r)
    return w1+0.3*w0
def basisF(M): return np.exp(1j*np.outer(th,np.arange(-M,M+1)))
def basisH(r,m0,n,s):
    z=2*np.sqrt(r)*np.sin(th/2)/(s*np.sqrt(nu))
    V=hermevander(z,n-1)*np.exp(-z**2/4)[:,None]
    return np.hstack([basisF(m0),V/np.linalg.norm(V,axis=0)])
def proj(B,f):
    c,*_=np.linalg.lstsq(B,f,rcond=None); return B@c
def dth(f,p): return np.fft.ifft((1j*mfft)**p*np.fft.fft(f))
def resid(r,k,mk):
    h=0.05; R=[r-2*h,r-h,r,r+h,r+2*h]; W=[mk(q,k) for q in R]
    wr=(W[0]-8*W[1]+8*W[3]-W[4])/(12*h); wrr=(-W[0]+16*W[1]-30*W[2]+16*W[3]-W[4])/(12*h*h); w=W[2]
    wx=np.cos(th)*wr-np.sin(th)/r*dth(w,1)
    lap=wrr+wr/r+dth(w,2)/r**2
    return 1j*k*Om*w+wx-nu*lap, wx
for k in (0,1):
    print(f"=== k={k}")
    for r in (60,150,300):
        Rex,wx=resid(r,k,lambda q,kk: exact(q,kk)); sc=np.abs(wx).max()
        line=f" r={r:3d} exact-resid {np.abs(Rex).max()/sc:.0e} |"
        for M in (64,128,256,400):
            Rr,_=resid(r,k,lambda q,kk,M=M: proj(basisF(M),exact(q,kk))); line+=f" F{M}({2*M+1}):{np.abs(Rr).max()/sc:.0e}"
        line+=" |"
        for m0,n in ((8,20),(8,30),(16,30),(8,40)):
            for s in (1.0,):
                Rr,_=resid(r,k,lambda q,kk: proj(basisH(q,m0,n,s),exact(q,kk))); line+=f" F{m0}+H{n}({2*m0+1+n}):{np.abs(Rr).max()/sc:.0e}"
        print(line)
