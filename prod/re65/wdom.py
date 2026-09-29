"""DOMAIN INDEPENDENCE AT R_n = 128 -- which sec-51 says is where the count must be READ, since the
proved transfer constant T_psi ~ 1 (not the borrowed 0.2718) makes the Rouche bound T_psi e^{-R_n/L}
= 0.838 at R_n=32 (slack 1.19x) but 0.494 at R_n=128 (slack 2.02x). Same box, same criterion.
Re = 52 (the N=0 side) and 58 (the N=1 side)."""
import numpy as np, steadyom, wbox
X0,X1,Y0,Y1 = 0.0,0.15,0.40,0.52
print("box: Re in (%.2f,%.2f), Im in (%.2f,%.2f)"%(X0,X1,Y0,Y1), flush=True)
for Re in (52.0,58.0):
    for Rn,Nr,Nt in ((32.0,60,48),(64.0,72,64),(128.0,84,80)):
        a,psi,om,D,h = steadyom.solve(Nr,Nt,Rn,Re,verbose=False,amap=0.85)
        J,B = wbox.build(a,psi,om)
        N,mx,ns,ok = wbox.count_box(J,B,X0,X1,Y0,Y1,nside=48,maxside=1536)
        print("   Re=%5.1f R_n=%6.1f  N = %-6s max|darg|=%.4f nside=%5d %-13s C_D=%.4f"
              %(Re,Rn,N,mx,ns,"CERTIFIED" if ok else "NOT CERTIFIED",D), flush=True)
    print(flush=True)
