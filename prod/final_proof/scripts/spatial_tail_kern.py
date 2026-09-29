# 37 §2: scaled frozen high-pass kernel constants (FLOAT, INDICATIVE).  < 60 s per mode.
# Scaled symbol (xi = Lambda*eta):  m(eta) = phi(eta) / (|eta|^2 + i s + i p eta_1),
#   p = |V|/(nu Lambda) (local Peclet at scale 1/Lambda),  s = Omega k/(nu Lambda^2).
# Low-pass psi(eta) = exp(-(|eta|^2/c)^n)  (entire; psi(0)=1 so phi=1-psi = O(|eta|^{2n}) at 0: m is
#   integrable at eta=0 even for s=p=0).  "Band" B := |eta| at which psi = 1e-16.
# Outputs (L^1 norms over R^2, scaled units):
#   f0 = ||K||_1, f1 = ||grad K||_1, f2 = || |z| grad K ||_1, fS = ||F^-1 psi||_1
import numpy as np, time, sys
def consts(p,s,c=1.0,n=2,N=2048,Lb=64.0):
    dz=Lb/N; z=(np.arange(N)-N//2)*dz
    eta=2*np.pi*np.fft.fftfreq(N,d=dz); E1,E2=np.meshgrid(eta,eta,indexing='ij')
    r2=E1**2+E2**2; ps=np.exp(-(r2/c)**n); ph=-np.expm1(-(r2/c)**n)
    den=r2+1j*s+1j*p*E1; den[0,0]=1.0
    m=ph/den; m[0,0]=0.0
    k=lambda mult: np.fft.fftshift(np.fft.ifft2(mult))/dz**2
    Z1,Z2=np.meshgrid(z,z,indexing='ij'); R=np.hypot(Z1,Z2); a=dz*dz
    K=k(m); f0=abs(K).sum()*a; del K
    g=np.hypot(abs(k(1j*E1*m)),abs(k(1j*E2*m)))
    f1=g.sum()*a; f2=(R*g).sum()*a
    fS=abs(k(ps.astype(complex))).sum()*a
    return f0,f1,f2,fS
def band(c,n): return np.sqrt(c*np.log(1e16)**(1.0/n))
if __name__=="__main__":
    t0=time.time(); mode=sys.argv[1] if len(sys.argv)>1 else "scan"
    if mode=="scan":
        print("#  c  n   B    f0     f1     f2     fS   | B*f1  B*sqrt(f2)   [p=0,s=0]")
        for n in [1,2,3]:
          for c in [0.5,1.0,2.0]:
            f=consts(0,0,c,n); B=band(c,n)
            print(f"{c:4.1f} {n} {B:5.2f} "+" ".join(f"{x:6.3f}" for x in f)+f" | {B*f[1]:6.2f} {B*np.sqrt(f[2]):6.2f}",flush=True)
        print("# box check c=1,n=2: Lb=64", ["%.4f"%x for x in consts(0,0,1,2)], " Lb=128,N=4096 skipped; Lb=96,N=3072:",["%.4f"%x for x in consts(0,0,1,2,N=3072,Lb=96)])
    else:
        c=float(sys.argv[2]); n=int(sys.argv[3])
        print(f"# table c={c} n={n} B={band(c,n):.3f}\n#   p    s     f0     f1     f2     fS")
        for s in [0.0,1.0,4.0]:
          for p in [0,1,2,4,8,16]:
            Lb=64.0+4*p; f=consts(p,s,c,n,N=2048,Lb=Lb)
            print(f"{p:5.1f} {s:4.1f} "+" ".join(f"{x:6.3f}" for x in f),flush=True)
    print("time %.1f"%(time.time()-t0))
