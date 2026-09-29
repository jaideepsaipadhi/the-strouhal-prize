"""THE OWED TEST: the OVERSET block WITH the Biot-Savart production term active (Om_0 != 0).
The eleventh closeout's MMS ran at Om_0 = 0, isolating the coupling; interior2d validated the production
term separately. Neither covered the operator alone. This covers both at once.

Om_0(x,y) = A exp(-((x-x0)^2 + y^2)/w^2), analytic, so its gradient is exact in BOTH grids and the two
blocks see the SAME field -- no interpolation of the base flow, which would confound the test."""
import numpy as np, scipy.sparse.linalg as spla, overset as O, mmsovs as M

A0, x0, w0 = 1.7, 0.8, 1.1
def om0(x,y):   return A0*np.exp(-((x-x0)**2+y**2)/w0**2)
def om0x(x,y):  return om0(x,y)*(-2*(x-x0)/w0**2)
def om0y(x,y):  return om0(x,y)*(-2*y/w0**2)

def run(Nr,Nt,Nx,Ny,rho=2.0,rho_in=1.6,a=3.0,b=3.0,h=3.0,nu=0.04,lam_e=0.4j):
    ov = O.Overset(Nr,Nt,Nx,Ny,rho,rho_in,a,b,h,nu,lam_e)
    RA,TA = np.meshgrid(ov.r, ov.th, indexing='ij'); XA,YA = RA*np.cos(TA), RA*np.sin(TA)
    XB,YB = np.meshgrid(ov.x, ov.y, indexing='ij')
    RB = np.hypot(XB,YB); RBs = np.maximum(RB,1e-9); TB = np.arctan2(YB,XB)
    UrA,UtA = M.base(RA,TA); UrB,UtB = M.base(np.maximum(RBs,1.0),TB)
    U1B = UrB*np.cos(TB)-UtB*np.sin(TB); U2B = UrB*np.sin(TB)+UtB*np.cos(TB)
    # Om_0 derivatives: cartesian for B, polar for A -- both ANALYTIC and from the same field
    Ox, Oy = om0x(XB,YB), om0y(XB,YB)
    OrA = om0x(XA,YA)*np.cos(TA) + om0y(XA,YA)*np.sin(TA)
    OtA = RA*(-om0x(XA,YA)*np.sin(TA) + om0y(XA,YA)*np.cos(TA))
    Mx = ov.assemble(U1B,U2B,Ox,Oy,UrA,UtA,OrA,OtA)
    psA,omA,omrA,omtA,lomA,urA,utA,_,_ = M.fields(XA,YA)
    psB,omB,omrB,omtB,lomB,urB,utB,_,_ = M.fields(XB,YB)
    fA = nu*lomA - UrA*omrA - UtA*omtA/RA - (urA*OrA + utA*OtA/RA) - lam_e*omA
    cB,sB = np.cos(TB), np.sin(TB)
    omxB = omrB*cB - omtB*sB/RBs; omyB = omrB*sB + omtB*cB/RBs
    uxB  = urB*cB - utB*sB;       uyB  = urB*sB + utB*cB
    fB = nu*lomB - U1B*omxB - U2B*omyB - (uxB*Ox + uyB*Oy) - lam_e*omB
    xe = np.concatenate([psA.ravel(),omA.ravel(),psB.ravel(),omB.ravel()]).astype(complex)
    rhs = Mx @ xe
    nA,nB = ov.nA, ov.nB
    rA = rhs[:2*nA].reshape(2,Nr,Nt).copy(); rA[0,1:Nr-1,:]=0.0; rA[1,1:Nr-1,:]=fA[1:Nr-1,:]
    rB = rhs[2*nA:].reshape(2,Nx,Ny).copy()
    act = ~(ov.inactive|ov.hole); act[0,:]=act[-1,:]=act[:,0]=act[:,-1]=False
    rB[0][act]=0.0; rB[1][act]=fB[act]
    sol = spla.spsolve(Mx.tocsc(), np.concatenate([rA.ravel(), rB.ravel()]))
    eA = max(np.abs(sol[:nA]-psA.ravel()).max()/np.abs(psA).max(),
             np.abs(sol[nA:2*nA]-omA.ravel()).max()/np.abs(omA).max())
    m = act.ravel()
    eB = max(np.abs(sol[2*nA:2*nA+nB][m]-psB.ravel()[m]).max()/np.abs(psB[act]).max(),
             np.abs(sol[2*nA+nB:][m]-omB.ravel()[m]).max()/np.abs(omB[act]).max())
    return eA, eB

print("MMS, OVERSET block WITH the Biot-Savart production term (Om_0 != 0) -- the combined test")
prev=None
for (Nr,Nt,Nx,Ny) in ((25,32,41,41),(49,64,81,81),(97,128,161,161)):
    ea,eb = run(Nr,Nt,Nx,Ny); e=max(ea,eb)
    o = ("%.2f"%np.log2(prev/e)) if prev else " -- "
    print("   A:%3dx%3d  B:%3dx%3d    err_A %.3e   err_B %.3e   order %s"%(Nr,Nt,Nx,Ny,ea,eb,o))
    prev=e
