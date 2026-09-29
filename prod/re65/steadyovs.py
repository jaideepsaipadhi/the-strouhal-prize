"""THE STEADY STATE ON THE OVERSET GEOMETRY. Newton, with overset.assemble AS THE JACOBIAN.

overset.assemble's omega row is  nu Delta om - U.grad om - u.grad Om_0 - lam_e om. Evaluated with U = the
CURRENT VELOCITY and Om_0 = the CURRENT VORTICITY, that IS the Newton Jacobian of the steady problem --
so the linear machinery already built is reused unchanged and nothing new is assembled."""
import numpy as np, scipy.sparse.linalg as spla, overset as O

def fields_from(ov, psA, psB):
    RA,TA = np.meshgrid(ov.r, ov.th, indexing='ij')
    dr,dth,dx,dy = ov.dr,ov.dth,ov.dx,ov.dy
    urA = (np.roll(psA,-1,1)-np.roll(psA,1,1))/(2*dth)/RA
    utA = -np.gradient(psA, ov.r, axis=0, edge_order=2)
    u1B =  np.gradient(psB, ov.y, axis=1, edge_order=2)
    u2B = -np.gradient(psB, ov.x, axis=0, edge_order=2)
    return urA, utA, u1B, u2B

def resid(ov, psA, omA, psB, omB, nu):
    RA,TA = np.meshgrid(ov.r, ov.th, indexing='ij')
    dr,dth,dx,dy = ov.dr,ov.dth,ov.dx,ov.dy
    urA,utA,u1B,u2B = fields_from(ov, psA, psB)
    lapA = lambda f: ((np.roll(f,-1,0)-2*f+np.roll(f,1,0))/dr**2
                      + (np.roll(f,-1,0)-np.roll(f,1,0))/(2*dr)/RA
                      + (np.roll(f,-1,1)-2*f+np.roll(f,1,1))/dth**2/RA**2)
    lapB = lambda f: ((np.roll(f,-1,0)-2*f+np.roll(f,1,0))/dx**2
                      + (np.roll(f,-1,1)-2*f+np.roll(f,1,1))/dy**2)
    dRA = lambda f: (np.roll(f,-1,0)-np.roll(f,1,0))/(2*dr)
    dTA = lambda f: (np.roll(f,-1,1)-np.roll(f,1,1))/(2*dth)
    dXB = lambda f: (np.roll(f,-1,0)-np.roll(f,1,0))/(2*dx)
    dYB = lambda f: (np.roll(f,-1,1)-np.roll(f,1,1))/(2*dy)
    FpA = lapA(psA) + omA
    FoA = nu*lapA(omA) - urA*dRA(omA) - utA*dTA(omA)/RA
    FpB = lapB(psB) + omB
    FoB = nu*lapB(omB) - u1B*dXB(omB) - u2B*dYB(omB)
    return FpA, FoA, FpB, FoB

def solve(Nr,Nt,Nx,Ny,rho=2.0,rho_in=1.6,a=3.0,b=3.0,h=3.0,Re=40.0,itmax=30,verbose=True,dtn=False):
    nu = 2.0/Re
    ov = O.Overset(Nr,Nt,Nx,Ny,rho,rho_in,a,b,h,nu,0.0)
    if dtn: ov.DTN = O.dtn_rows(ov, 1.0/(2*nu))
    RA,TA = np.meshgrid(ov.r, ov.th, indexing='ij'); XA,YA = RA*np.cos(TA), RA*np.sin(TA)
    XB,YB = np.meshgrid(ov.x, ov.y, indexing='ij')
    nA,nB = ov.nA, ov.nB
    psA = (RA - 1.0/RA)*np.sin(TA); omA = np.zeros_like(psA)
    RB = np.maximum(np.hypot(XB,YB),1.0)
    psB = (RB - 1.0/RB)*(YB/RB); omB = np.zeros_like(psB)
    act = ~(ov.inactive|ov.hole); act[0,:]=act[-1,:]=act[:,0]=act[:,-1]=False
    for it in range(itmax):
        urA,utA,u1B,u2B = fields_from(ov, psA, psB)
        Om0rA = np.gradient(omA, ov.r, axis=0, edge_order=2)
        Om0tA = (np.roll(omA,-1,1)-np.roll(omA,1,1))/(2*ov.dth)
        Ox = np.gradient(omB, ov.x, axis=0, edge_order=2)
        Oy = np.gradient(omB, ov.y, axis=1, edge_order=2)
        J = ov.assemble(u1B,u2B,Ox,Oy,urA,utA,Om0rA,Om0tA)
        FpA,FoA,FpB,FoB = resid(ov, psA, omA, psB, omB, nu)
        x = np.concatenate([psA.ravel(),omA.ravel(),psB.ravel(),omB.ravel()]).astype(complex)
        rhs = -(J @ x)                       # BC / interp / hole rows: drive their residual to zero
        rA = rhs[:2*nA].reshape(2,Nr,Nt); rB = rhs[2*nA:].reshape(2,Nx,Ny)
        rA[0,1:Nr-1,:] = -FpA[1:Nr-1,:]; rA[1,1:Nr-1,:] = -FoA[1:Nr-1,:]
        rB[0][act] = -FpB[act];          rB[1][act] = -FoB[act]
        rA[0,Nr-1,:] += 0.0
        # outer data on B. psi ~ y at infinity, so the psi rows are imposed on the DISTURBANCE psi - y:
        # row(psi') = 0  <=>  row(psi) = row(Y) with Y(x,y) = y. With Dirichlet rows row(Y) is just y.
        Y = np.zeros(N_ := 2*(nA+nB), dtype=complex)
        Y[2*nA:2*nA+nB] = np.broadcast_to(ov.y, (Nx,Ny)).ravel()
        rowY = J @ Y
        for i in (0,Nx-1):
            sl = slice(2*nA+i*Ny, 2*nA+(i+1)*Ny); rhs[sl] += rowY[sl]
        idx = 2*nA + np.arange(Nx)*Ny
        for j in (0,Ny-1):
            rhs[idx+j] += rowY[idx+j]
        d = spla.spsolve(J.tocsc(), rhs)
        step = np.abs(d).max()
        lm = 1.0 if it > 2 else 0.4
        psA = psA + lm*d[:nA].reshape(Nr,Nt).real;      omA = omA + lm*d[nA:2*nA].reshape(Nr,Nt).real
        psB = psB + lm*d[2*nA:2*nA+nB].reshape(Nx,Ny).real; omB = omB + lm*d[2*nA+nB:].reshape(Nx,Ny).real
        res = max(np.abs(FpA[1:Nr-1]).max(), np.abs(FoA[1:Nr-1]).max(),
                  np.abs(FpB[act]).max(), np.abs(FoB[act]).max())
        if verbose: print("    it %2d  ||step||=%.4e  ||F||=%.4e" % (it, step, res))
        if step < 1e-12: break
    th = ov.th; FD = -nu*np.trapezoid(np.r_[omA[0]*np.sin(th),0.0], np.r_[th,2*np.pi])
    return ov, psA, omA, psB, omB, step, FD

if __name__ == '__main__':
    for Re in (20.0, 40.0):
        print("  Re = %.0f" % Re)
        ov,psA,omA,psB,omB,step,FD = solve(41,48,61,61,Re=Re)
        print("    FINAL step = %.3e   %s   viscous drag = %+.4f" %
              (step, "MEETS Y < 5.1e-5" if step < 5.1e-5 else "MISSES", FD)); print()
