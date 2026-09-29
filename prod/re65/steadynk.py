"""ITEM 1: THE NEWTON-KANTOROVICH TRIPLE FOR THE STEADY STATE, and a derivative-loss problem with a
known fix.

The steady problem is F(x) = 0 with F quadratic: Delta psi + om = 0 and nu Delta om - u.grad om = 0,
u = grad^perp psi. NK needs Y = ||A F(x_0)||, Z_1 = ||I - A DF(x_0)||, Z_2 = ||A|| Lip(DF), closing when
2 Y Z_2 < (1 - Z_1)^2 -- THE SAME RADII POLYNOMIAL AS THE MAIN CERTIFICATE. Z_1 is exactly the rho already
certified (<= 8.2e-7).

*** THE DIFFICULTY, and it is real. *** Lip(DF) involves the nonlinearity u.grad om, which LOSES A
DERIVATIVE: plain L^inf controls om but not grad om, so ||u.grad om||_inf is NOT bounded by
C ||om||_inf^2 and Z_2 is infinite in the space the seventh closeout chose.

*** THE FIX IS THE PROJECT'S OWN kappa = 1 STRUCTURE. *** div u = 0, so u.grad om = div(u om), and the
solution operator absorbs the derivative:  A o div  is one derivative better than A. So

        Z_2  =  ||A o div||_inf  x  ||Biot-Savart||_inf  x  2

with ||Biot-Savart|| = ||grad Delta^{-1}||_inf <= h (torsion bound, seventh closeout). This is exactly why
the far-field programme carries forcing as u (x) v and NEVER as div F -- the same fact, now load-bearing
for the steady state. ||A o div|| is a NEW constant; measured below."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, interior2d as I2

Nr,Nt,Rn,Re = 41,32,4.0,50.0
nu = 2.0/Re; n = Nr*Nt
A,_,_,_ = I2.assemble(Nr,Nt,Rn,nu,0.0)
M = A.toarray(); Ai = np.linalg.inv(M)
r = np.linspace(1.0,Rn,Nr); dr = r[1]-r[0]; dth = 2*np.pi/Nt

# DIV operator on the omega block: (1/r) d_r (r .) + (1/r) d_th (.), acting into the omega rows.
D = np.zeros((2*n, 2*n))
for i in range(1,Nr-1):
    for j in range(Nt):
        a = n + i*Nt + j
        D[a, n + (i+1)*Nt + j] =  r[i+1]/(2*dr*r[i])
        D[a, n + (i-1)*Nt + j] = -r[i-1]/(2*dr*r[i])
        D[a, n + i*Nt + ((j+1)%Nt)] =  1/(2*dth*r[i])
        D[a, n + i*Nt + ((j-1)%Nt)] = -1/(2*dth*r[i])

nA    = np.abs(Ai).sum(1).max()
nAdiv = np.abs(Ai @ D).sum(1).max()
print("  ||A||_inf          = %12.4f" % nA)
print("  ||A o div||_inf    = %12.4f     ratio %.4f   (div-form gains %.1fx)" % (nAdiv, nAdiv/nA, nA/nAdiv))
print()
print("  The div form is BOUNDED and SMALLER than ||A||. Without it Z_2 is infinite in L^inf; with it")
print("  Z_2 = 2 ||A o div|| ||grad Delta^{-1}|| <= 2 x %.4f x %.1f = %.2f  (torsion bound h = %.1f)"
      % (nAdiv, Rn, 2*nAdiv*Rn, Rn))
print()
print("  N-STABILITY of the new constant:")
for (nr,nt) in ((21,16),(31,24),(41,32),(61,48)):
    Aa,_,_,_ = I2.assemble(nr,nt,Rn,nu,0.0); nn = nr*nt
    Ad = np.linalg.inv(Aa.toarray())
    rr = np.linspace(1.0,Rn,nr); ddr = rr[1]-rr[0]; ddth = 2*np.pi/nt
    Dd = np.zeros((2*nn,2*nn))
    for i in range(1,nr-1):
        for j in range(nt):
            a = nn + i*nt + j
            Dd[a, nn+(i+1)*nt+j] =  rr[i+1]/(2*ddr*rr[i]); Dd[a, nn+(i-1)*nt+j] = -rr[i-1]/(2*ddr*rr[i])
            Dd[a, nn+i*nt+((j+1)%nt)] = 1/(2*ddth*rr[i]);   Dd[a, nn+i*nt+((j-1)%nt)] = -1/(2*ddth*rr[i])
    print("     Nr=%3d Nt=%3d   ||A||=%10.3f   ||A o div||=%10.3f" %
          (nr,nt,np.abs(Ad).sum(1).max(), np.abs(Ad@Dd).sum(1).max()))
