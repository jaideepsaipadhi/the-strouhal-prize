"""ITEM 4, FIXED-LADDER. a, Nt and dxi are chosen ONCE (from the wake criterion at the LARGEST R_n)
and held FIXED; ONLY R_n varies. That is what §43 said was missing -- the previous ladder varied
R_n, Nr, Nt and a together, so it could not isolate the e^{-R_n/L} dependence.
Fit sigma(R_n) = sigma_inf + A e^{-R_n/L} with L = 2 lam/Omega^2 known independently."""
import numpy as np, sys, steadyom, hopfom, omann
A_FIX=0.90; NT=160; DXI=0.030
g=omann.Ann(31,32,8.0,2.0/46.0,0.0,a=A_FIX); Z=np.zeros_like(g.R)
im=np.abs(g.assemble(np.ones_like(g.R),Z,Z,Z).imag).max()
print("REALNESS %.3e %s"%(im,"PASS" if im==0.0 else "FAIL"),flush=True)
if im!=0.0: sys.exit(1)
Re=46.0; lam=Re/4.0
print("FIXED: a=%.2f  Nt=%d  dxi=%.3f   (only R_n varies)"%(A_FIX,NT,DXI),flush=True)
out=[]
for Rn in (32.0,64.0,128.0,256.0):
    Nr=int(np.log(Rn)/DXI)+1
    try:
        a,psi,om,D,le,vec=hopfom.hopf(Nr,NT,Rn,Re,nev=14,a=A_FIX)
        out.append((Rn,le.real,le.imag))
        print("  R_n=%6.1f Nr=%4d  sigma=%+11.6f Omega=%+.6f St=%.4f C_D=%.4f"
              %(Rn,Nr,le.real,le.imag,abs(le.imag)/np.pi,D),flush=True)
    except Exception as e:
        print("  R_n=%6.1f FAILED %s"%(Rn,repr(e)[:70]),flush=True)
if len(out)>=3:
    x=np.array([o[0] for o in out]); y=np.array([o[1] for o in out])
    Om=np.mean([o[2] for o in out]); L=2*lam/Om**2
    E=np.exp(-x/L); M=np.vstack([np.ones_like(E),E]).T
    coef,res,*_=np.linalg.lstsq(M,y,rcond=None)
    print("\n  L = 2 lam/Omega^2 = %.1f   (Omega = %.4f)"%(L,Om),flush=True)
    print("  FIT sigma = sigma_inf + A e^{-R_n/L}:  sigma_inf = %+.6f  A = %+.6f"%(coef[0],coef[1]),flush=True)
    print("  residuals: %s"%np.array2string(y-M@coef,precision=6),flush=True)
