"""sigma(Re) on the CORRECTED (real) operator. Realness invariant checked FIRST -- if it fails, stop."""
import numpy as np, sys, steadyom, hopfom, omann
a=omann.Ann(41,32,8.0,2.0/50.0,0.0); Z=np.zeros_like(a.R)
im=np.abs(a.assemble(np.ones_like(a.R),Z,Z,Z).imag).max()
print("REALNESS INVARIANT: max|Im J(lam_e=0)| = %.3e  -> %s"%(im,"PASS" if im==0.0 else "FAIL"),flush=True)
if im!=0.0: sys.exit(1)
Rn=float(sys.argv[1]); Nr=int(sys.argv[2]); Nt=int(sys.argv[3])
print("R_n=%g Nr=%d Nt=%d"%(Rn,Nr,Nt),flush=True)
res=[]
for Re in (40.0,46.0,52.0):
    a,psi,om,D,le,vec=hopfom.hopf(Nr,Nt,Rn,Re,nev=12)
    res.append((Re,le))
    print("  Re=%5.1f  sigma=%+11.6f  Omega=%+.6f  St=%.4f  C_D=%.4f"
          %(Re,le.real,le.imag,abs(le.imag)/np.pi,D),flush=True)
x=np.array([r[0] for r in res]); y=np.array([r[1].real for r in res]); p=np.polyfit(x,y,1)
print("  d sigma/d Re = %+.4e   %s"%(p[0],
      "Re_c = %.2f"%(-p[1]/p[0]) if y[0]*y[-1]<0 else "NO sign change"),flush=True)
