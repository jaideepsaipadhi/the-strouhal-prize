"""THE St ~ 0.145 BRANCH vs R_n, at fixed Re. Selection by ST_TARGET (never by growth).
Physical sigma(Re=46) ~ -0.005 (Re_c ~ 46.7). Does the branch extrapolate there?"""
import numpy as np, os, sys, steadyom, hopfom, omann
a=omann.Ann(41,32,8.0,2.0/50.0,0.0); Z=np.zeros_like(a.R)
im=np.abs(a.assemble(np.ones_like(a.R),Z,Z,Z).imag).max()
print("REALNESS INVARIANT max|Im J(lam_e=0)| = %.3e  %s"%(im,"PASS" if im==0.0 else "FAIL"),flush=True)
if im!=0.0: sys.exit(1)
Re=46.0
print("  Re=%g, branch tracked by ST_TARGET=%s"%(Re,os.environ.get('ST_TARGET','0.145')),flush=True)
out=[]
for Rn,Nr,Nt in ((8.0,121,64),(16.0,241,96),(32.0,481,96)):
    a,psi,om,D,le,vec=hopfom.hopf(Nr,Nt,Rn,Re,nev=14)
    out.append((Rn,le))
    print("   R_n=%5.1f  sigma=%+11.6f  Omega=%+.6f  St=%.4f  C_D=%.4f"
          %(Rn,le.real,le.imag,abs(le.imag)/np.pi,D),flush=True)
if len(out)==3:
    s=[o[1].real for o in out]
    d1=s[1]-s[0]; d2=s[2]-s[1]; rho=d2/d1 if d1 else float('nan')
    lim=s[2]+d2*rho/(1-rho) if abs(rho)<1 else float('nan')
    print("   drifts %+.5f, %+.5f  ratio %.3f  -> extrapolated sigma(inf) = %+.5f  (physical ~ -0.005)"
          %(d1,d2,rho,lim),flush=True)
