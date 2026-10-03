# 293: flux split at LEVEL 2 (arb).  Same objects as a288/fluxgap.py.  k = k_perp + alpha G', L G' = 0.
#   |alpha| <= beta ||k||_w,  beta = eps0 T^w sqrt(psn)/(sqrt(pi)(1 - eps0 T^w))   (f(k) = -eps f(T0 phi), ||phi|| <= ||k||/q_e)
#   Q(k) = Q(k_perp) (needs <L k_perp, G'>_w = 0: the w-symmetry of L already cited for Q' = 2<k_t,-Lk>, 265 R1)
#   readouts: ||k|| <= c0 sqrt(Q/g), c0 = 1/(1 - beta||G'||);  ||k'|| <= (1 + beta||G''|| c0/sqrt g) * (old k' readout)
#   X-readout 1/g -> 1/g* = 1/g + ahat||G'|| (288 Lemma F), used in c_tau of m2;  g* = rate if symmetry is NOT granted (variant B)
import os, runpy, io, contextlib
from flint import arb
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    ns = runpy.run_path('/root/cyl/prod/final_proof/scripts/a288/fluxgap.py')
e0, T, g, psn, nG1, nG2, ahat, spi = ns['e0'], ns['T'], ns['g'], ns['psn'], ns['nG1'], ns['nG2'], ns['ahat'], ns['M'].spi
beta = e0*T*psn.sqrt()/(spi*(1-e0*T)); c0 = 1/(1-beta*nG1); F1 = 1+beta*nG2*c0/g.sqrt(); igs = 1/g+ahat*nG1
u = lambda x: float(arb(x.upper()).mid())
print('beta %.6f  beta||G\'|| %.6f  C0 %.6f  F1 %.6f  1/g %.6f -> 1/g* %.6f  g* %.6f' % (u(beta), u(beta*nG1), u(c0), u(F1), u(1/g), u(igs), float((1/igs).lower())))
