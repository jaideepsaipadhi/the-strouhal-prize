"""sigma(Re=46) vs R_n with the wake map, then the fit sigma = sigma_inf + A e^{-R_n/L}, L known."""
import numpy as np, sys, steadyom, hopfom, omann
a=omann.Ann(31,32,8.0,2.0/50.0,0.0); Z=np.zeros_like(a.R)
im=np.abs(a.assemble(np.ones_like(a.R),Z,Z,Z).imag).max()
print("REALNESS %.3e %s"%(im,"PASS" if im==0.0 else "FAIL"),flush=True)
L=109.7
out=[]
for Rn,Nt in ((8.0,64),(32.0,96),(128.0,128),(330.0,192)):
    Nr=int(np.log(Rn)/0.030)+1
    try:
        g,psi,om,D,le,vec=hopfom.hopf(Nr,Nt,Rn,46.0,nev=14)
        out.append((Rn,le.real,le.imag))
        print("  R_n=%6.1f Nr=%4d Nt=%4d a=%.3f  sigma=%+11.6f Omega=%+.6f St=%.4f C_D=%.4f  e^{-Rn/L}=%.3f"
              %(Rn,Nr,Nt,g.a,le.real,le.imag,abs(le.imag)/np.pi,D,np.exp(-Rn/L)),flush=True)
    except Exception as e:
        print("  R_n=%6.1f FAILED %s"%(Rn,repr(e)[:70]),flush=True)
if len(out)>=3:
    x=np.array([o[0] for o in out]); y=np.array([o[1] for o in out])
    E=np.exp(-x/L); M=np.vstack([np.ones_like(E),E]).T
    coef,*_=np.linalg.lstsq(M,y,rcond=None)
    print("\n  FIT sigma = sigma_inf + A e^{-R_n/L},  L = %.1f fixed"%L,flush=True)
    print("     sigma_inf = %+.6f   A = %+.6f   residuals %s"
          %(coef[0],coef[1],np.array2string(y-M@coef,precision=5)),flush=True)
