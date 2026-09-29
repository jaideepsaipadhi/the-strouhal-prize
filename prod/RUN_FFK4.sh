#!/bin/bash
# THE CONVERGENCE RUN for the repaired (C8-ff-K) majorant. ~40-90 min.
#
#   ./RUN_FFK4.sh
#
# What it must show, and what would invalidate the constant:
#  * the sup must be STABLE under nr, nphi AND Rbox -- this session found five separate defects that were
#    values read at the edge of a grid or sweep, so no number is believed until it survives a factor 2
#    in every discretisation parameter;
#  * the sup must be attained in the INTERIOR of the x-sweep, not at its first or last point;
#  * W*maj must be FLAT in x1 out to 1e7 (that flatness IS the repair -- the old majorant grew like
#    x1^0.074 and this is the check that the cancellation fixed it).
set -u
cd "$(dirname "$0")"
python3 - <<'PY'
import numpy as np, ffk_major4 as M
lam=12.5
xs=np.concatenate([-np.logspace(0,3,20),np.linspace(-0.95,-0.05,19),
                   np.linspace(0.05,0.95,19),np.logspace(0,7,43)])
x2s=(0.15,0.3,0.6,1.2,2.4)
print("=== resolution study at the point that attains the sup (k=0) ===")
mu=M.mu_of(lam,0.0)
for (nr,nph,fb) in ((500,200,5),(900,360,5),(1800,720,5),(900,360,10),(900,360,20)):
    r=np.hypot(1.0,0.6); W=np.sqrt(1+lam*r)*np.sqrt(1+lam*(r-1.0))
    print("   nr=%4d nphi=%4d Rbox=%2dx : W*maj = %.6f"
          % (nr,nph,fb,W*M.maj((1.0,0.6),lam,mu,fb*80.0,nr=nr,nphi=nph)))
print()
print("=== FLATNESS IN x1 (the repair itself), k=0, x2=0.6 ===")
for x1 in (1e0,1e1,1e2,1e3,1e4,1e5,1e6,1e7):
    r=np.hypot(x1,0.6); W=np.sqrt(1+lam*r)*np.sqrt(1+lam*(r-x1))
    print("   x1=%8.3g   W*maj = %.5f" % (x1, W*M.maj((x1,0.6),lam,mu,max(80.,5*x1),nr=900,nphi=360)))
print()
print("=== (C8-ff-K) over k, full sweep ===")
print("    kom     k    (C8-ff-K)    at (x1,x2)   interior?")
for k,kom in ((0,0.),(1,10.),(2,20.),(3,30.),(4,40.),(6,60.),(8,80.)):
    mu=M.mu_of(lam,kom); best,arg=0.,None
    for x2 in x2s:
        for x1 in xs:
            if np.hypot(x1,x2)<0.5: continue
            r=np.hypot(x1,x2); W=np.sqrt(1+lam*r)*np.sqrt(1+lam*(r-x1))
            v=W*M.maj((x1,x2),lam,mu,max(80.,5*abs(x1)),nr=900,nphi=360)
            if v>best: best,arg=v,(x1,x2)
    ok = (arg[0] not in (xs[0],xs[-1])) and (arg[1] not in (x2s[0],x2s[-1]))
    print("   %6.1f  %3d     %.5f    (%.3g,%.2f)   %s" % (kom,k,best,arg[0],arg[1],"yes" if ok else "NO -- EXTEND"))
PY
