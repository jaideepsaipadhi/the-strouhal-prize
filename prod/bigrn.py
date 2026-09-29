"""Drag and sigma out to R_n ~ 3L = 330, now affordable on the log grid."""
import numpy as np, sys, steadyom, hopfom, omann
a=omann.Ann(31,32,8.0,2.0/50.0,0.0); Z=np.zeros_like(a.R)
im=np.abs(a.assemble(np.ones_like(a.R),Z,Z,Z).imag).max()
print("REALNESS max|Im J(lam_e=0)| = %.3e  %s"%(im,"PASS" if im==0.0 else "FAIL"),flush=True)
if im!=0.0: sys.exit(1)
print("\n=== C_D vs R_n, Re=50 (log grid; wall spacing lam*dxi held ~0.3) ===",flush=True)
for Rn in (8.0,32.0,128.0,330.0):
    Nr=int(np.log(Rn)/0.024)+1
    a,psi,om,D,h=steadyom.solve(Nr,96,Rn,50.0,verbose=False)
    print("   R_n=%6.1f Nr=%4d lam*dxi=%.3f  C_D = %.6f  |res|=%.1e"
          %(Rn,Nr,a.lam*a.dxi,D,h[-1]),flush=True)
print("\n=== sigma(Re=46) vs R_n, L = 109.7 ===",flush=True)
res=[]
for Rn in (8.0,32.0,128.0,330.0):
    Nr=int(np.log(Rn)/0.030)+1
    try:
        a,psi,om,D,le,vec=hopfom.hopf(Nr,96,Rn,46.0,nev=14)
        res.append((Rn,le))
        print("   R_n=%6.1f Nr=%4d  sigma=%+11.6f  Omega=%+.6f  St=%.4f  C_D=%.4f  e^{-Rn/L}=%.3f"
              %(Rn,Nr,le.real,le.imag,abs(le.imag)/np.pi,D,np.exp(-Rn/109.7)),flush=True)
    except Exception as e:
        print("   R_n=%6.1f FAILED %s"%(Rn,repr(e)[:70]),flush=True)
