"""VALIDATION: the winding number must reproduce what the eigensolver already found.
At R_n = 8, Re = 46 the eigensolver gives lam = +0.0719 + 0.4501i. So a small circle around that
point must return 1, and a circle around a point with no eigenvalue must return 0."""
import numpy as np, steadyom, winding
a,psi,om,D,h=steadyom.solve(70,64,8.0,46.0,verbose=False,amap=0.75)
print("steady ok, C_D=%.4f, |res|=%.1e"%(D,h[-1]),flush=True)
for ctr,rad,expect in ((0.072+0.450j,0.03,"1 (the known Hopf eigenvalue)"),
                       (0.072+0.450j,0.15,">=1"),
                       (0.60+0.45j ,0.10,"0 (empty region)"),
                       (0.30+1.60j ,0.10,"0 (empty region)")):
    w=winding.count(a,psi,om,ctr,rad,npts=64)
    print("  centre %+.3f%+.3fi  r=%.2f  ->  winding = %+.4f   expect %s"%(ctr.real,ctr.imag,rad,w,expect),flush=True)
