"""MMS for the OVERSET block. Manufactured psi vanishing to 2nd order at r=1 (no-slip exact), analytic
derivatives throughout. The question: does the overset coupling hold SECOND ORDER, i.e. is the cut cell
genuinely avoidable?"""
import numpy as np, scipy.sparse.linalg as spla, overset as O

def fields(x, y):
    r = np.hypot(x,y); s = r-1.0; E = np.exp(-s/2)
    th = np.arctan2(y,x)
    g   = s**2*E;            g1 = E*(2*s - s**2/2);  g2 = E*(2 - 2*s + s**2/4)
    g3  = E*(-3+1.5*s-s**2/8); g4 = E*(3 - s + s**2/16)
    A   =  np.cos(2*th)+0.5*np.sin(th); A1 = -2*np.sin(2*th)+0.5*np.cos(th)
    A2  = -4*np.cos(2*th)-0.5*np.sin(th); A3 = 8*np.sin(2*th)-0.5*np.cos(th)
    A4  = 16*np.cos(2*th)+0.5*np.sin(th)
    ps  = g*A
    P   = g2+g1/r;              Q  = g/r**2
    P1  = g3+g2/r-g1/r**2;      Q1 = g1/r**2-2*g/r**3
    P2  = g4+g3/r-2*g2/r**2+2*g1/r**3
    Q2  = g2/r**2-4*g1/r**3+6*g/r**4
    om   = -(P*A + Q*A2)
    om_r = -(P1*A + Q1*A2);  om_t = -(P*A1 + Q*A3)
    lom  = -((P2+P1/r)*A + (Q2+Q1/r+P/r**2)*A2 + (Q/r**2)*A4)
    ur = g*A1/r; ut = -g1*A                      # u_r, u_th
    return ps, om, om_r, om_t, lom, ur, ut, r, th

def base(r, th):
    """smooth surrogate base flow, no-slip at r=1, in POLAR components."""
    c,s = np.cos(th), np.sin(th)
    Ur = (1-1/r**2)*c; Ut = -(1+1/r**2)*s
    return Ur, Ut

def run(Nr,Nt,Nx,Ny,rho=2.0,rho_in=1.6,a=3.0,b=3.0,h=3.0,nu=0.04,lam_e=0.4j):
    ov = O.Overset(Nr,Nt,Nx,Ny,rho,rho_in,a,b,h,nu,lam_e)
    RA,TA = np.meshgrid(ov.r, ov.th, indexing='ij')
    XA,YA = RA*np.cos(TA), RA*np.sin(TA)
    XB,YB = np.meshgrid(ov.x, ov.y, indexing='ij')
    RB = np.hypot(XB,YB); RBs = np.where(RB<1e-9,1e-9,RB); TB = np.arctan2(YB,XB)
    UrA,UtA = base(RA,TA); UrB,UtB = base(np.maximum(RBs,1.0),TB)
    # Om_0 and its gradient, numerically, SHARED between matrix and exact-f (so the test measures the operator)
    def om0_polar(R,T):
        c,s = np.cos(T), np.sin(T)
        return np.zeros_like(R)                       # potential flow: Om_0 = 0 exactly
    Om0rA = np.zeros_like(RA); Om0tA = np.zeros_like(RA)
    Om0x  = np.zeros_like(XB); Om0y  = np.zeros_like(XB)
    # cartesian base velocity for block B
    U1B = UrB*np.cos(TB) - UtB*np.sin(TB); U2B = UrB*np.sin(TB) + UtB*np.cos(TB)
    M = ov.assemble(U1B,U2B,Om0x,Om0y,UrA,UtA,Om0rA,Om0tA)
    # exact solution on both grids
    psA,omA,omrA,omtA,lomA,urA,utA,_,_ = fields(XA,YA)
    psB,omB,omrB,omtB,lomB,urB,utB,_,_ = fields(XB,YB)
    fA = nu*lomA - UrA*omrA - UtA*omtA/RA - lam_e*omA
    # block B in cartesian: U.grad om = U1 d_x om + U2 d_y om ; convert from polar derivatives
    cB,sB = np.cos(TB), np.sin(TB)
    omxB = omrB*cB - omtB*sB/RBs; omyB = omrB*sB + omtB*cB/RBs
    fB = nu*lomB - U1B*omxB - U2B*omyB - lam_e*omB
    xe = np.concatenate([psA.ravel(), omA.ravel(), psB.ravel(), omB.ravel()]).astype(complex)
    rhs = M @ xe                                    # BC/interp/hole rows get the exact residual
    nA,nB = ov.nA, ov.nB
    # replace the genuine PDE rows by the manufactured source
    rhsA = rhs[:2*nA].reshape(2,Nr,Nt).copy()
    rhsA[0,1:Nr-1,:] = 0.0; rhsA[1,1:Nr-1,:] = fA[1:Nr-1,:]
    rhsB = rhs[2*nA:].reshape(2,Nx,Ny).copy()
    act = ~(ov.inactive | ov.hole); act[0,:]=act[-1,:]=act[:,0]=act[:,-1]=False
    rhsB[0][act] = 0.0; rhsB[1][act] = fB[act]
    rhs = np.concatenate([rhsA.ravel(), rhsB.ravel()])
    sol = spla.spsolve(M.tocsc(), rhs)
    eA = np.abs(sol[:nA]-psA.ravel()).max()/np.abs(psA).max()
    eoA= np.abs(sol[nA:2*nA]-omA.ravel()).max()/np.abs(omA).max()
    mB = act.ravel()
    eB = np.abs(sol[2*nA:2*nA+nB][mB]-psB.ravel()[mB]).max()/np.abs(psB[act]).max()
    eoB= np.abs(sol[2*nA+nB:][mB]-omB.ravel()[mB]).max()/np.abs(omB[act]).max()
    return max(eA,eoA), max(eB,eoB)

print("MMS, OVERSET block (annulus + rectangle, bilinear overlap, NO CUT CELLS)")
prev=None
for k,(Nr,Nt,Nx,Ny) in enumerate(((25,32,41,41),(49,64,81,81),(97,128,161,161))):
    ea,eb = run(Nr,Nt,Nx,Ny)
    e = max(ea,eb)
    o = ("%.2f"%np.log2(prev/e)) if prev else " -- "
    print("   A:%3dx%3d  B:%3dx%3d    err_A %.3e   err_B %.3e   order %s" % (Nr,Nt,Nx,Ny,ea,eb,o))
    prev=e
