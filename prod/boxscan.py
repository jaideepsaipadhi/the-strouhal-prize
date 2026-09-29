"""THE REMAINING GAP: at what box size does R_c become physical?

R_c ~ 76 at +-3 radii against a physical ~46.7. The DtN fixed the STEADY state at that size (drag within
5-8% of the annulus at R_n=8) but NOT the eigenvalue -- which is the project's oldest diagnostic pattern,
"drag right, growth wrong", now quantified.

Each point: steady Newton with the DtN, the self-consistent eigenvalue by OVERLAP selection, sigma' by
the adjoint formula, then the one-point extrapolation R_c = Re - sigma/sigma'.
Resolution is grown with the box to keep dx from degrading too far; the LAST column reports dx so that
a domain trend is never confused with a resolution trend -- this session's recurring failure mode."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, overset as O, steadyovs as SO, hopfovs as H

def one(a,b,h,Nr,Nt,Nx,Ny,Re=50.0,rho=2.0,rho_in=1.6):
    nu=2.0/Re; lam=1.0/(2*nu)
    ov,psA,omA,psB,omB,step,FD = SO.solve(Nr,Nt,Nx,Ny,rho,rho_in,a,b,h,Re=Re,verbose=False,dtn=True)
    urA,utA,u1B,u2B = SO.fields_from(ov,psA,psB)
    OrA=np.gradient(omA,ov.r,axis=0,edge_order=2); OtA=(np.roll(omA,-1,1)-np.roll(omA,1,1))/(2*ov.dth)
    Ox=np.gradient(omB,ov.x,axis=0,edge_order=2);  Oy=np.gradient(omB,ov.y,axis=1,edge_order=2)
    bf=(u1B,u2B,Ox,Oy,urA,utA,OrA,OtA)
    d,act=H.masks(ov); B=sp.diags(d).tocsr(); N=len(d)
    le=0.0+0.60j; prev=None
    for it in range(14):
        ov.lam_e=le; ov.DTN=O.dtn_rows(ov,lam); J=ov.assemble(*bf)
        lu=spla.splu((J-le*B).tocsc())
        OP=spla.LinearOperator((N,N),matvec=lambda x: lu.solve(B@x),dtype=complex)
        vals,vecs=spla.eigs(OP,k=10,which='LM'); cand=le+1.0/vals
        if prev is None:
            ok=[i for i in range(len(cand)) if 0.08<=abs(cand[i].imag)/np.pi<=0.30]
            i=ok[int(np.argmax([cand[j].real for j in ok]))] if ok else int(np.argmin(np.abs(cand-le)))
        else:
            o=[abs(np.vdot(prev,vecs[:,j]))/(np.linalg.norm(prev)*np.linalg.norm(vecs[:,j])) for j in range(vecs.shape[1])]
            i=int(np.argmax(o))
        new=cand[i]; prev=vecs[:,i]; dl=abs(new-le); le=le+0.5*(new-le)
        if dl<1e-9: break
    lam_e=le; v=prev
    luT=spla.splu((J-le*B).T.tocsc())
    OPT=spla.LinearOperator((N,N),matvec=lambda x: B.T@luT.solve(x),dtype=complex)
    vT,wT=spla.eigs(OPT,k=10,which='LM'); leT=le+1.0/vT
    W=wT[:,int(np.argmin(np.abs(leT-lam_e)))].conj()
    pr=np.vdot(W,B@v); v=v/np.sqrt(abs(pr)); W=W/np.conj(pr/abs(pr))/np.sqrt(abs(pr))
    # sigma'
    ov.lam_e=0.0; ov.DTN=O.dtn_rows(ov,lam); J0=ov.assemble(*bf)
    RA,_=np.meshgrid(ov.r,ov.th,indexing='ij')
    lapA=lambda f:((np.roll(f,-1,0)-2*f+np.roll(f,1,0))/ov.dr**2+(np.roll(f,-1,0)-np.roll(f,1,0))/(2*ov.dr)/RA
                   +(np.roll(f,-1,1)-2*f+np.roll(f,1,1))/ov.dth**2/RA**2)
    lapB=lambda f:((np.roll(f,-1,0)-2*f+np.roll(f,1,0))/ov.dx**2+(np.roll(f,-1,1)-2*f+np.roll(f,1,1))/ov.dy**2)
    nA,nB=ov.nA,ov.nB
    rhs=np.zeros(N,complex); rhs[nA:2*nA]=((2.0/Re**2)*lapA(omA)).ravel(); rhs[2*nA+nB:]=((2.0/Re**2)*lapB(omB)).ravel(); rhs*=d
    dRx=spla.spsolve(J0.tocsc(),rhs)
    dpA,doA,dpB,doB=H.split(ov,dRx); vpA,voA,vpB,voB=H.split(ov,v)
    dRr=lambda f:(np.roll(f,-1,0)-np.roll(f,1,0))/(2*ov.dr); dTt=lambda f:(np.roll(f,-1,1)-np.roll(f,1,1))/(2*ov.dth)
    dXx=lambda f:(np.roll(f,-1,0)-np.roll(f,1,0))/(2*ov.dx); dYy=lambda f:(np.roll(f,-1,1)-np.roll(f,1,1))/(2*ov.dy)
    dur=dTt(dpA)/RA; dut=-dRr(dpA); du1=dYy(dpB); du2=-dXx(dpB)
    vur=dTt(vpA)/RA; vut=-dRr(vpA); vu1=dYy(vpB); vu2=-dXx(vpB)
    LA=(-(2.0/Re**2)*lapA(voA)-dur*dRr(voA)-dut*dTt(voA)/RA-vur*dRr(doA)-vut*dTt(doA)/RA)
    LB=(-(2.0/Re**2)*lapB(voB)-du1*dXx(voB)-du2*dYy(voB)-vu1*dXx(doB)-vu2*dYy(doB))
    dLv=np.zeros(N,complex); dLv[nA:2*nA]=LA.ravel(); dLv[2*nA+nB:]=LB.ravel(); dLv*=d
    spr=np.vdot(W,dLv).real
    Rc = Re - lam_e.real/spr if spr!=0 else np.nan
    return lam_e, spr, Rc, FD, ov.dx, N

if __name__ == '__main__':
    print("  domain scan at Re = 50 (a,b,h = upstream, downstream, half-height)")
    print("    a    b    h    grid(B)     sigma      St      sigma'      R_c      drag     dx     N")
    for (a,b,h,Nr,Nt,Nx,Ny) in ((3.,3.,3.,33,40,49,49),(4.,6.,4.,33,40,73,57),
                                (5.,9.,5.,33,40,97,65),(6.,14.,6.,33,40,129,73)):
        le,spr,Rc,FD,dx,N = one(a,b,h,Nr,Nt,Nx,Ny)
        print("  %4.0f %4.0f %4.0f   %3dx%3d   %+8.5f  %.4f  %+.4e  %7.2f  %+.4f  %.3f  %5d"
              % (a,b,h,Nx,Ny,le.real,le.imag/np.pi,spr,Rc,FD,dx,N))
    print("  (physical: R_c ~ 46.7, St ~ 0.12 at onset, total drag ~ 1.4 of which viscous ~ 0.6)")
