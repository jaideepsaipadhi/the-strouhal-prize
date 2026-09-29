#!/bin/bash
# THE DOMAIN-SIZE TEST FOR sigma. Is sigma>0 at Re=44 an artefact of R_n=8, or real?
#   cd /root/cyl/prod && nohup ./RUN_RC.sh > rc.log 2>&1 &   ;  tail -f rc.log
set -u; cd "$(dirname "$0")"
python3 - <<'PY'
import numpy as np, steadyom, hopfom
print("=== steady drag vs R_n (border + W.3 gate), Re=50 ===", flush=True)
for Rn,Nr,Nt in ((8.0,161,64),(16.0,321,96),(32.0,641,96)):
    a,psi,om,D,h=steadyom.solve(Nr,Nt,Rn,50.0,verbose=False)
    print("   R_n=%5.1f Nr=%4d Nt=%3d  lam*dr=%.3f   C_D = %.6f  |res|=%.1e"
          %(Rn,Nr,Nt,a.lam*a.dr,D,h[-1]),flush=True)
print("\n=== sigma(Re) vs R_n -- the domain-size test ===",flush=True)
for Rn,Nr,Nt in ((8.0,121,64),(16.0,241,96),(32.0,481,96)):
    print("  R_n = %.0f"%Rn,flush=True); res=[]
    for Re in (40.0,46.0,52.0):
        try:
            a,psi,om,D,le,vec=hopfom.hopf(Nr,Nt,Rn,Re,nev=10)
            res.append((Re,le))
            print("    Re=%5.1f  sigma=%+11.6f  Omega=%+.6f  St=%.4f  C_D=%.4f"
                  %(Re,le.real,le.imag,abs(le.imag)/np.pi,D),flush=True)
        except Exception as e:
            print("    Re=%5.1f  FAILED %s"%(Re,repr(e)[:70]),flush=True)
    if len(res)>=2:
        x=np.array([r[0] for r in res]); y=np.array([r[1].real for r in res])
        p=np.polyfit(x,y,1)
        msg="Re_c = %.2f"%(-p[1]/p[0]) if y[0]*y[-1]<0 else "NO sign change (sigma %s)"%("+" if y[0]>0 else "-")
        print("    -> d sigma/d Re = %+.4e   %s"%(p[0],msg),flush=True)
PY
