import numpy as np, sys, steadyom, hopfom, omann
a=omann.Ann(31,32,8.0,2.0/50.0,0.0); Z=np.zeros_like(a.R)
im=np.abs(a.assemble(np.ones_like(a.R),Z,Z,Z).imag).max()
print("REALNESS %.3e %s"%(im,"PASS" if im==0.0 else "FAIL"),flush=True)
print("=== sigma(Re=46) vs R_n on the log grid,  L = 109.7 ===",flush=True)
for Rn,Nt in ((8.0,96),(32.0,128),(128.0,192)):
    Nr=int(np.log(Rn)/0.030)+1
    try:
        a,psi,om,D,le,vec=hopfom.hopf(Nr,Nt,Rn,46.0,nev=14)
        print("   R_n=%6.1f Nr=%4d Nt=%4d  sigma=%+11.6f Omega=%+.6f St=%.4f C_D=%.4f  e^{-Rn/L}=%.3f"
              %(Rn,Nr,Nt,le.real,le.imag,abs(le.imag)/np.pi,D,np.exp(-Rn/109.7)),flush=True)
    except Exception as e:
        print("   R_n=%6.1f FAILED %s"%(Rn,repr(e)[:70]),flush=True)
