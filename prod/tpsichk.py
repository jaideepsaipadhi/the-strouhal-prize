"""CONVERGENCE OF T_psi in the two discretisations it uses: M (Fourier modes) and the r grid.
A computed operator norm is worth nothing until it holds still."""
import numpy as np
def T(Re,Rn,M,NR):
    lam=Re/4.0; ph=2*np.pi*np.arange(M)/M; m=np.fft.fftfreq(M,d=1.0/M); am=np.abs(m)
    sN=Rn*(1-np.cos(ph)); WN=np.sqrt(1+lam*Rn)*np.sqrt(1+lam*sN); invhat=np.fft.fft(1.0/WN)/M
    best=0.0; arg=None
    rs=np.concatenate([np.linspace(1.0,0.98*Rn,NR),np.linspace(0.98*Rn,Rn,NR//2)])
    for r in rs:
        with np.errstate(over='ignore',invalid='ignore'):
            g=np.where(am==0,np.log(r)/np.log(Rn),((r/Rn)**am-(r**(-am))/(Rn**am))/(1.0-Rn**(-2*am)))
        g=np.nan_to_num(g)
        v=np.sqrt(1+lam*r)*np.sqrt(1+lam*r*(1-np.cos(ph)))*np.real(np.fft.ifft(g*invhat*M))
        i=int(np.argmax(v))
        if v[i]>best: best=float(v[i]); arg=(r/Rn,ph[i])
    return best,arg
for Rn in (32.0,128.0):
    print("R_n = %.0f"%Rn,flush=True)
    for M in (2048,4096,8192,16384):
        b,a=T(58.0,Rn,M,300); print("   M=%6d NR=300  T_psi = %.6f  at r/R_n=%.3f th=%.3f"%(M,b,a[0],a[1]),flush=True)
    for NR in (150,300,600,1200):
        b,a=T(58.0,Rn,4096,NR); print("   M=  4096 NR=%4d  T_psi = %.6f  at r/R_n=%.3f th=%.3f"%(NR,b,a[0],a[1]),flush=True)
