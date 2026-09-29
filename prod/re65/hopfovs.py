"""THE SELF-CONSISTENT HOPF MODE ON THE OVERSET GEOMETRY WITH THE EXACT DtN,
then Re(ell), then a and b.

THE SELECTION RULE, which is the whole fix: the iterate is chosen by EIGENVECTOR OVERLAP with the
previous one, NEVER by largest growth. run_hopf_e.py's docstring said so a dozen closeouts ago --
"selecting on growth is what let the mode jump branches in the earlier mean-flow test" -- and the
previous run ignored it and got a period-2 oscillation between two branches. Under-relaxation too.

Then the standard Hopf reduction. F(x) = L x + Q(x,x) with Q(x,x) = -u.grad om, so the symmetric
bilinear form is B(x,y) = -(u_x.grad om_y + u_y.grad om_x), and

    z_20 = (2 i Om - L)^{-1} B(v,v),        z_11 = -L^{-1} B(v, conj v),
    g_21 = <W, B(conj v, z_20) + 2 B(v, z_11)>,      ell_1 = Re(g_21)/2.

Both solves are A(lam_e) at lam_e = 2 i Om and lam_e = 0 -- THE SAME MATRIX FAMILY, with the DtN built
at that lam_e, which is the point of having the harmonic symbol."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, overset as O, steadyovs as SO

def masks(ov):
    Nr,Nt,Nx,Ny = ov.Nr,ov.Nt,ov.Nx,ov.Ny; nA,nB = ov.nA,ov.nB
    d = np.zeros(2*(nA+nB))
    for i in range(1,Nr-1):
        for j in range(Nt): d[nA+i*Nt+j] = 1.0
    act = ~(ov.inactive|ov.hole); act[0,:]=act[-1,:]=act[:,0]=act[:,-1]=False
    for i in range(Nx):
        for j in range(Ny):
            if act[i,j]: d[2*nA+nB+i*Ny+j] = 1.0
    return d, act

def split(ov, x):
    nA,nB = ov.nA,ov.nB
    return (x[:nA].reshape(ov.Nr,ov.Nt), x[nA:2*nA].reshape(ov.Nr,ov.Nt),
            x[2*nA:2*nA+nB].reshape(ov.Nx,ov.Ny), x[2*nA+nB:].reshape(ov.Nx,ov.Ny))

def Bform(ov, x, y, d):
    """B(x,y) = -(u_x.grad om_y + u_y.grad om_x), on the interior rows only."""
    RA,_ = np.meshgrid(ov.r, ov.th, indexing='ij')
    pxA,oxA,pxB,oxB = split(ov,x); pyA,oyA,pyB,oyB = split(ov,y)
    def uA(p):  return ((np.roll(p,-1,1)-np.roll(p,1,1))/(2*ov.dth)/RA,
                        -(np.roll(p,-1,0)-np.roll(p,1,0))/(2*ov.dr))
    def uB(p):  return ((np.roll(p,-1,1)-np.roll(p,1,1))/(2*ov.dy),
                        -(np.roll(p,-1,0)-np.roll(p,1,0))/(2*ov.dx))
    dRA=lambda f:(np.roll(f,-1,0)-np.roll(f,1,0))/(2*ov.dr)
    dTA=lambda f:(np.roll(f,-1,1)-np.roll(f,1,1))/(2*ov.dth)
    dXB=lambda f:(np.roll(f,-1,0)-np.roll(f,1,0))/(2*ov.dx)
    dYB=lambda f:(np.roll(f,-1,1)-np.roll(f,1,1))/(2*ov.dy)
    urx,utx = uA(pxA); ury,uty = uA(pyA)
    A_ = -(urx*dRA(oyA) + utx*dTA(oyA)/RA + ury*dRA(oxA) + uty*dTA(oxA)/RA)
    u1x,u2x = uB(pxB); u1y,u2y = uB(pyB)
    B_ = -(u1x*dXB(oyB) + u2x*dYB(oyB) + u1y*dXB(oxB) + u2y*dYB(oxB))
    out = np.zeros(2*(ov.nA+ov.nB), complex)
    out[ov.nA:2*ov.nA] = A_.ravel(); out[2*ov.nA+ov.nB:] = B_.ravel()
    return out*d

def run(Nr=33,Nt=40,Nx=49,Ny=49,Re=50.0,relax=0.5,itmax=25,tol=1e-9):
    nu=2.0/Re; lam=1.0/(2*nu)
    ov,psA,omA,psB,omB,step,FD = SO.solve(Nr,Nt,Nx,Ny,Re=Re,verbose=False,dtn=True)
    urA,utA,u1B,u2B = SO.fields_from(ov,psA,psB)
    OrA=np.gradient(omA,ov.r,axis=0,edge_order=2); OtA=(np.roll(omA,-1,1)-np.roll(omA,1,1))/(2*ov.dth)
    Ox=np.gradient(omB,ov.x,axis=0,edge_order=2);  Oy=np.gradient(omB,ov.y,axis=1,edge_order=2)
    bf = (u1B,u2B,Ox,Oy,urA,utA,OrA,OtA)
    d,act = masks(ov); B = sp.diags(d).tocsr(); N = len(d)
    print("  Re=%.0f  steady Newton %.1e  drag %+.4f  N=%d" % (Re,step,FD,N))
    le = 0.0+0.60j; prev=None
    for it in range(itmax):
        ov.lam_e = le; ov.DTN = O.dtn_rows(ov,lam)
        J = ov.assemble(*bf)
        lu = spla.splu((J-le*B).tocsc())
        OP = spla.LinearOperator((N,N),matvec=lambda x: lu.solve(B@x),dtype=complex)
        vals,vecs = spla.eigs(OP,k=10,which='LM')
        cand = le + 1.0/vals
        if prev is None:
            ok=[i for i in range(len(cand)) if 0.08 <= abs(cand[i].imag)/np.pi <= 0.30]
            i = ok[int(np.argmax([cand[j].real for j in ok]))] if ok else int(np.argmin(np.abs(cand-le)))
            ovl = 1.0
        else:
            o=[abs(np.vdot(prev,vecs[:,j]))/(np.linalg.norm(prev)*np.linalg.norm(vecs[:,j]))
               for j in range(vecs.shape[1])]
            i=int(np.argmax(o)); ovl=max(o)                       # OVERLAP, never growth
        new=cand[i]; prev=vecs[:,i]; dl=abs(new-le); le = le + relax*(new-le)
        print("     it %2d  lam_e = %+.6f %+.6fi  St=%.4f  |dlam|=%.2e  overlap %.4f"
              % (it,le.real,le.imag,le.imag/np.pi,dl,ovl))
        if dl<tol: break
    ov.lam_e=le; ov.DTN=O.dtn_rows(ov,lam); J=ov.assemble(*bf)
    lu=spla.splu((J-le*B).tocsc())
    OP=spla.LinearOperator((N,N),matvec=lambda x: lu.solve(B@x),dtype=complex)
    vals,vecs=spla.eigs(OP,k=10,which='LM'); cand=le+1.0/vals
    o=[abs(np.vdot(prev,vecs[:,j]))/(np.linalg.norm(prev)*np.linalg.norm(vecs[:,j])) for j in range(10)]
    i=int(np.argmax(o)); v=vecs[:,i]; lam_e=cand[i]
    luT=spla.splu((J-le*B).T.tocsc())
    OPT=spla.LinearOperator((N,N),matvec=lambda x: B.T@luT.solve(x),dtype=complex)
    vT,wT=spla.eigs(OPT,k=10,which='LM'); leT=le+1.0/vT
    iT=int(np.argmin(np.abs(leT-lam_e))); W=wT[:,iT].conj()
    Om=lam_e.imag
    pair=np.vdot(W,B@v); v=v/np.sqrt(abs(pair)); W=W/np.conj(pair/abs(pair))/np.sqrt(abs(pair))
    pair=np.vdot(W,B@v)
    print("   lam_e = %+.8f %+.8fi   St = %.4f   <W,Bv> = %.6f%+.6fi"
          % (lam_e.real,lam_e.imag,lam_e.imag/np.pi,pair.real,pair.imag))
    return ov,bf,J,B,d,act,v,W,lam_e,Om,lam,Re,FD

if __name__ == '__main__':
    run()
