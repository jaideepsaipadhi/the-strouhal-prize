"""||M^{-1}|| IN THE CERTIFICATE'S OWN NORM X -- the item §51 named as the sharpest one open.

certom.py certified rho = 2.3e-8 and ||M^{-1}||_inf <= 1.28e4. That l^inf number is NOT the object the
analysis uses: X is the WEIGHTED SUP OF THE VELOCITY, W = (1+lam r)^{1/2}(1+lam s)^{1/2}, s = r(1-cos th).

THE IDENTITY THAT MAKES THIS FREE. If ||u||_X = max_i W_i |u_i| then, writing v = D_W u,
    ||B||_{X<-X} = || D_W B D_W^{-1} ||_inf          (weighted max row sum)
so the X-norm of the inverse is an ORDINARY l^inf norm of a diagonally rescaled Abar -- no new solve, and
the same sparse-residual certificate applies verbatim to the rescaled system.

THE ONE MODELLING CHOICE, STATED AS A CHOICE. The state is (psi, om, D) but X measures VELOCITY. With a
local length ell = r: u ~ psi/ell on the psi rows and u ~ om*ell on the om rows, so
    D_W = diag( W/r  on psi rows ,  W*r  on om rows ,  1 on the drag unknown ).
Any other consistent choice of ell shifts the two blocks against each other; the reported number is only
as meaningful as this choice, which is why it is written here rather than buried.

WHAT IS AND IS NOT COVERED: omann already carries the DRAG border (D unknown + drag row), so that border
is included. The HOPF 2x2 border in (mu, Om) is NOT in omann; §9 proved it rescales to diag(-1,1) with
norm exactly 1, so it multiplies what this script measures rather than changing it.

RUN:  cd /root/cyl/prod && SSRC_M0=40 python3 -u certx.py
READ: rho_W < 1 certifies; the number to carry forward is ||M^{-1}||_X. It must be N-STABLE over a factor
>= 2 in N (the §17 lesson) -- a value that grows like sqrt(N) is a discretisation artefact, not a norm.
"""
import os, time

def rho_and_norm(Mc, Abar, blk=512):
    """max row sum of |I - Abar M| + IEEE majorant, computed in ROW BLOCKS so only one dense n x n lives."""
    import numpy as np
    n = Mc.shape[0]
    s = int(np.diff(Mc.indptr).max()) + 1
    u = 2.0**-53; g = (s+1)*u/(1-(s+1)*u)
    aM = abs(Mc)
    rho = 0.0; nA = 0.0
    for i0 in range(0, n, blk):
        i1 = min(n, i0+blk)
        Ab = Abar[i0:i1]
        Rb = (Mc.T@Ab.T).T
        Rb[:, i0:i1] -= np.eye(i1-i0)
        bb = g*((aM.T@np.abs(Ab).T).T)
        rho = max(rho, float(np.max(np.sum(np.abs(Rb)+bb, axis=1))))
        nA  = max(nA,  float(np.max(np.sum(np.abs(Ab), axis=1))))
    return rho, nA
import numpy as np, steadyom, landau

Nr = int(os.environ.get('CNR', '60')); Nt = int(os.environ.get('CNT', '48'))
Rn = float(os.environ.get('CRN', '32.0')); Re = float(os.environ.get('CRE', '58.0'))
am = float(os.environ.get('CAMAP', '0.80')); OmG = float(os.environ.get('COM', '0.46'))

a, psi, om, D, h = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=am)
print("Nr=%d Nt=%d R_n=%.0f Re=%.1f  C_D=%.6f |res|=%.1e" % (Nr, Nt, Rn, Re, D, h[-1]), flush=True)
M = landau.Aop(a, psi, om, 1j*OmG).tocsc(); n = M.shape[0]

W = landau.Wgt(a); R = a.R
d = np.concatenate([(W/R).ravel(), (W*R).ravel(), [1.0]])
print("  weight range: psi rows %.3e..%.3e   om rows %.3e..%.3e"
      % (d[:a.n].min(), d[:a.n].max(), d[a.n:2*a.n].min(), d[a.n:2*a.n].max()), flush=True)

t = time.time(); Abar = np.linalg.inv(M.toarray()); print("  Abar in %.1f s" % (time.time()-t), flush=True)

# rescaled system:  Mw = D M D^{-1},  Abarw = D Abar D^{-1}
Aw = (d[:, None]*Abar)/d[None, :]
Mw = M.multiply(d[:, None]).multiply(1.0/d[None, :]).tocsc()

rho, nA = rho_and_norm(Mw, Aw)
print("  rho_W = %.4e" % rho, flush=True)
print("  ||Abar||_X = %.6e" % nA, flush=True)
if rho < 1:
    print("  *** ||M^{-1}||_X <= %.6e   CERTIFIED ***" % (nA/(1-rho)), flush=True)
else:
    print("  NOT CERTIFIED (rho_W >= 1)", flush=True)
