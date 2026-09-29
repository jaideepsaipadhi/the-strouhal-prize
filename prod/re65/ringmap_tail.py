# ringmap_: phi-Fourier tail of g(phi)=(lamR)^2 exp(-lamR(1-cos th(phi))) e^{i m th}, th=phi-a sin phi
import numpy as np
lamR=1250.0; m=2
def g(phi,a): th=phi-a*np.sin(phi); return lamR**2*np.exp(-lamR*(1-np.cos(th))+1j*m*th)
def coeffs(a,N=2**16):
    p=2*np.pi*np.arange(N)/N; return np.fft.fft(g(p,a))/N
def tailrel(a,Np):   # max |c_n| beyond resolved band |n|>Np/2, relative to max|g|, and aliasing sum
    c=coeffs(a); n=np.fft.fftfreq(len(c),1/len(c)); t=np.abs(c[np.abs(n)>Np//2]).sum()
    return t/lamR**2
def stripbound(a,Np,ys=np.linspace(1e-3,1.5,600)):
    x=np.linspace(-np.pi,np.pi,20001); best=np.inf
    for y in ys:
        M=np.abs(g(x+1j*y,a)).max()/lamR**2
        n0=Np//2+1; b=2*M*np.exp(-n0*y)/(1-np.exp(-y))  # sum_{|n|>Np/2}|c_n| <= this (Cauchy on strip |Im|<y)
        best=min(best,b)
    return best
for a in [0.975,0.95,0.9,0.85,0.8]:
    print(a,[ (Np,'%.1e'%tailrel(a,Np),'%.1e'%stripbound(a,Np)) for Np in (63,79,95)])
def dtail(a,Np,j):  # truncation error of d^j/dth^j via phi-spectral: sup|Dth^j (g - P_Np g)| <= (1/(1-a))^j * sum |n|^j|c_n| (j<=1 exact; j=2 adds a*sin/(1-a cos)^3 * sum|n||c_n|)
    c=coeffs(a); n=np.fft.fftfreq(len(c),1/len(c)); s=np.abs(n)>Np//2
    t=[(np.abs(n[s])**k*np.abs(c[s])).sum() for k in (0,1,2)]
    J=1/(1-a); 
    e=[t[0],J*t[1],J**2*t[2]+a*J**3*t[1]][j]
    return e/lamR**2/(lamR**(j/2))   # scale: |d^j g/dth^j| ~ lamR^{j/2} max|g| (Gaussian width lamR^-1/2)
import warnings; warnings.filterwarnings('ignore')
for a in [0.975,0.95,0.9,0.85,0.8]:
    print(a,[(Np,['%.0e'%dtail(a,Np,j) for j in (0,1,2)]) for Np in (63,79,95)])
