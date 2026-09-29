"""ITEM 4: SIMPLICITY AND TRANSVERSALITY, as two inner products.

lam_e enters A(lam_e) LINEARLY (the -lam_e om diagonal on interior omega rows only, with outer_q held
fixed), so A(lam_e) = A_0 - lam_e B with B the projector onto interior omega rows. Singularity of
A(lam_e) is then the ORDINARY generalised eigenproblem  A_0 x = lam_e B x.

  v = right eigenvector, W = LEFT eigenvector (W^* A_0 = lam_e W^* B).
  SIMPLICITY  <=>  <W, B v> != 0     (algebraic simplicity of the crossing eigenvalue)
  TRANSVERSALITY:  lam_e'(R) = <W, (dL/dR) v> / <W, B v>

dL/dR = -(2/R^2)Delta - (d_R U . grad) - (. grad) d_R U. The FIRST term is explicit; the base-flow terms
need d_R U from J_steady d_R U = (2/R^2) Delta U, one solve with the existing steady Jacobian. The
surrogate base flow here is R-INDEPENDENT, so only the explicit term is exercised -- that demonstrates
the machinery and gives the structure; the base-flow contribution needs the certified steady state."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, interior2d as I2

Nr,Nt,Rn,Re = 41,32,4.0,50.0
nu = 2.0/Re; n = Nr*Nt
A0,_,_,_ = I2.assemble(Nr,Nt,Rn,nu,0.0)
A1,_,_,_ = I2.assemble(Nr,Nt,Rn,nu,1.0)
B = (A0 - A1).toarray()                     # = +1 * (coefficient of lam_e), i.e. the B matrix
M0 = A0.toarray()
w, V = np.linalg.eig(np.linalg.solve(M0, B))     # solves (1/lam_e) eigenproblem
lam = 1.0/w
# pick the mode nearest i*0.4 with a physical Strouhal band
j = int(np.argmin(np.abs(lam - 1j*0.4)))
v = V[:,j]; le = lam[j]
# left eigenvector: eigenvector of the transpose
wL, VL = np.linalg.eig(np.linalg.solve(M0, B).T)
jL = int(np.argmin(np.abs(1.0/wL - le)))
W = VL[:,jL].conj()
v = v/np.linalg.norm(v); W = W/np.linalg.norm(W)
Bv = B @ v
pair = np.vdot(W, Bv)
print("  crossing eigenvalue nearest i*0.4 :  lam_e = %+.6f %+.6fi" % (le.real, le.imag))
print("  SIMPLICITY   <W, B v> = %.6e  (|.| = %.4e)   -> %s"
      % (pair.real, abs(pair), "SIMPLE" if abs(pair) > 1e-10 else "DEGENERATE -- not simple"))
# dL/dR, explicit part: nu = 2/R so dnu/dR = -2/R^2; the nu-carrying part of A is nu*Delta on om rows.
Anu1,_,_,_ = I2.assemble(Nr,Nt,Rn,1.0,0.0); Anu0,_,_,_ = I2.assemble(Nr,Nt,Rn,0.0,0.0)
DeltaOm = (Anu1 - Anu0).toarray()                    # = the Delta acting on the omega block
dLdR = (-2.0/Re**2)*DeltaOm
num = np.vdot(W, dLdR @ v)
print("  TRANSVERSALITY  <W, (dL/dR) v> = %.6e%+.6ei   (|.| = %.4e)" % (num.real, num.imag, abs(num)))
print("      -> dlam_e/dR = %+.6e %+.6ei   (EXPLICIT nu-part only; base-flow part needs d_R U)"
      % ((num/pair).real, (num/pair).imag))
print("      -> sigma' = %+.6e per unit Re   %s" % ((num/pair).real,
      "NONZERO -> transversality holds on this part" if abs((num/pair).real) > 1e-12 else "zero"))
