# 113: full elliptic (Oseen-type, WITH pressure) per-harmonic exterior reference, MAC grid.  float, IND.
#   L_ref u = i k Om u + T u - nu Lap u + grad p,  div u = 0,  u = 0 on the window boundary
#   ref 'B' (111's):  T = ubar1 d1            ; perturbation B u = ubar2 d2 u + (u.grad) ubar
#   ref 'C':          T = ubar1 d1 + ubar2 d2 ; perturbation B u = (u.grad) ubar
#   ref 'A' (old):    T = d1                  ; perturbation B u = (ubar1-1) d1 u + ubar2 d2 u + (u.grad) ubar
# K = S B restricted to discretely divergence-free fields, S = velocity part of L_ref^{-1} (saddle solve).
# Norms: weighted L^2, weights M = cell area * w_c(x)^2 per component c (diagonal renorming D).
# Signed kernels throughout (no majorants); no marching (full 2-D elliptic solve).
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sla
nu=2/65; Om=0.436271; F=1.36; A=F/np.sqrt(4*np.pi*nu)

def ubar(x,y):
    r2=x*x+y*y; eta2=y*y/(4*nu*x); d=A/np.sqrt(x)*np.exp(-eta2)
    return 1-d+F*x/(2*np.pi*r2), -(y/(2*x))*d+F*y/(2*np.pi*r2)
def dubar(x,y,e=1e-5):
    a=ubar(x+e,y); b=ubar(x-e,y); c=ubar(x,y+e); d=ubar(x,y-e)
    return [[(a[i]-b[i])/(2*e),(c[i]-d[i])/(2*e)] for i in range(2)]  # [i][l]=d_l ubar_i

def tri(n,lo,di,up):
    return sp.diags([lo,di,up],[-1,0,1],shape=(n,n),format='csr')

class Grid:
    def __init__(s,x0,L,hx,Y,ny,hy0):
        s.nx=int(round(L/hx)); s.hx=L/s.nx; s.x0=x0; s.L=L
        s.xf=x0+s.hx*np.arange(1,s.nx); s.xc=x0+s.hx*(np.arange(s.nx)+0.5)
        # stretched y faces: y = Y sinh(b t)/sinh(b), t in [-1,1], centre spacing ~hy0
        t=np.linspace(-1,1,ny+1)
        lo,hi=1e-6,30.
        f=lambda b: Y*np.sinh(b*2/ny)/np.sinh(b)-hy0 if b>1e-6 else Y*2/ny-hy0
        if f(lo)<=0: bb=1e-6
        else:
            for _ in range(80):
                m=(lo+hi)/2
                if f(m)>0: lo=m
                else: hi=m
            bb=(lo+hi)/2
        s.yF=Y*np.sinh(bb*t)/np.sinh(bb) if bb>1e-5 else Y*t
        s.hy=np.diff(s.yF); s.yc=0.5*(s.yF[1:]+s.yF[:-1]); s.yf=s.yF[1:-1]
        s.dc=np.diff(s.yc); s.ny=ny
        nx,hx=s.nx,s.hx
        # x operators: faces (nx-1), centres (nx)
        s.D2xf=tri(nx-1,np.ones(nx-2),-2*np.ones(nx-1),np.ones(nx-2))/hx**2
        s.Dxf=tri(nx-1,-np.ones(nx-2),np.zeros(nx-1),np.ones(nx-2))/(2*hx)
        dd=-2*np.ones(nx); dd[0]=dd[-1]=-3
        s.D2xc=tri(nx,np.ones(nx-1),dd,np.ones(nx-1))/hx**2
        dd=np.zeros(nx); dd[0]=0.5/hx; dd[-1]=-0.5/hx
        s.Dxc=tri(nx,-np.ones(nx-1)/(2*hx),dd,np.ones(nx-1)/(2*hx))
        s.Dxdiv=sp.diags([-np.ones(nx-1),np.ones(nx-1)],[-1,0],shape=(nx,nx-1))/hx  # centre i: u_{i+1/2}-u_{i-1/2}
        s.Gx=sp.diags([-np.ones(nx-1),np.ones(nx-1)],[0,1],shape=(nx-1,nx))/hx
        # y operators, centres (ny) and interior faces (ny-1)
        hy,dc=s.hy,s.dc
        lo=np.zeros(ny); di=np.zeros(ny); up=np.zeros(ny)
        for j in range(ny):
            fl=1/(dc[j-1]) if j>0 else 2/hy[0]
            fr=1/(dc[j]) if j<ny-1 else 2/hy[-1]
            di[j]=-(fl+fr)/hy[j]
            if j>0: lo[j]=fl/hy[j]
            if j<ny-1: up[j]=fr/hy[j]
        s.D2yc=sp.diags([lo[1:],di,up[:-1]],[-1,0,1],format='csr')
        yc=s.yc; ygl=2*s.yF[0]-yc[0]; ygr=2*s.yF[-1]-yc[-1]
        ycm=np.r_[ygl,yc[:-1]]; ycp=np.r_[yc[1:],ygr]; den=ycp-ycm
        di=np.zeros(ny); di[0]=1/den[0]; di[-1]=-1/den[-1]  # ghost = -u
        s.Dyc=sp.diags([-1/den[1:],di,1/den[:-1]],[-1,0,1],format='csr')
        m=ny-1; lo=np.zeros(m); di=np.zeros(m); up=np.zeros(m)
        for j in range(m):  # face j+1 between cells j,j+1; control width dc[j]
            di[j]=-(1/hy[j]+1/hy[j+1])/dc[j]
            if j>0: lo[j]=1/hy[j]/dc[j]
            if j<m-1: up[j]=1/hy[j+1]/dc[j]
        s.D2yf=sp.diags([lo[1:],di,up[:-1]],[-1,0,1],format='csr')
        yf=s.yf; ym=np.r_[s.yF[0],yf[:-1]]; yp=np.r_[yf[1:],s.yF[-1]]; den=yp-ym
        s.Dyf=sp.diags([-1/den[1:],np.zeros(m),1/den[:-1]],[-1,0,1],format='csr')  # wall value 0
        s.Dydiv=sp.diags([-1/hy[1:],1/hy[:-1]],[-1,0],shape=(ny,ny-1))
        s.Gy=sp.diags([-1/dc,1/dc],[0,1],shape=(ny-1,ny))
        s.n1=(nx-1)*ny; s.n2=nx*(ny-1); s.np_=nx*ny
        K=sp.kron; I=sp.identity
        s.X1,s.Y1=np.meshgrid(s.xf,s.yc,indexing='ij'); s.X2,s.Y2=np.meshgrid(s.xc,s.yf,indexing='ij')
        s.Lap1=K(s.D2xf,I(ny))+K(I(nx-1),s.D2yc); s.Lap2=K(s.D2xc,I(ny-1))+K(I(nx),s.D2yf)
        s.D1_1=K(s.Dxf,I(ny)); s.D2_1=K(I(nx-1),s.Dyc); s.D1_2=K(s.Dxc,I(ny-1)); s.D2_2=K(I(nx),s.Dyf)
        s.Div=sp.hstack([K(s.Dxdiv,I(ny)),K(I(nx),s.Dydiv)]).tocsr()
        s.Grad=sp.vstack([K(s.Gx,I(ny)),K(I(nx),s.Gy)]).tocsr()
        s.area=np.r_[(hx*np.outer(np.ones(nx-1),hy)).ravel(),(hx*np.outer(np.ones(nx),dc)).ravel()]
        # interpolation u2 -> u1 points, u1 -> u2 points (4-point averages, zero walls)
        Ay=sp.diags([0.5*np.ones(ny-1),0.5*np.ones(ny-1)],[0,-1],shape=(ny,ny-1))   # faces->centres
        Ax=sp.diags([0.5*np.ones(nx-1),0.5*np.ones(nx-1)],[0,1],shape=(nx-1,nx))    # centres->faces
        s.I21=K(Ax,Ay).tocsr(); s.I12=K(Ax.T,Ay.T).tocsr()

def build(g,k,ref):
    lam=1j*k*Om; n1,n2=g.n1,g.n2
    U1a,U2a=ubar(g.X1,g.Y1); U1b,U2b=ubar(g.X2,g.Y2)
    da=dubar(g.X1,g.Y1); db=dubar(g.X2,g.Y2)
    dg=lambda v: sp.diags(v.ravel())
    if ref=='A': T1=g.D1_1; T2=g.D1_2
    elif ref=='B': T1=dg(U1a)@g.D1_1; T2=dg(U1b)@g.D1_2
    else: T1=dg(U1a)@g.D1_1+dg(U2a)@g.D2_1; T2=dg(U1b)@g.D1_2+dg(U2b)@g.D2_2
    L1=lam*sp.identity(n1)+T1-nu*g.Lap1; L2=lam*sp.identity(n2)+T2-nu*g.Lap2
    Z=None
    Sad=sp.bmat([[L1,None,g.Grad[:n1]],[None,L2,g.Grad[n1:]],[g.Div[:, :n1],g.Div[:,n1:],-1e-10*sp.identity(g.np_)]],format='csc')
    # perturbation B
    B11=dg(da[0][0]); B12=dg(da[0][1])@g.I21; B21=dg(db[1][0])@g.I12; B22=dg(db[1][1])
    if ref in 'AB': B11=B11+dg(U2a)@g.D2_1; B22=B22+dg(U2b)@g.D2_2
    if ref=='A': B11=B11+dg(U1a-1)@g.D1_1; B22=B22+dg(U1b-1)@g.D1_2
    Bm=sp.bmat([[B11,B12],[B21,B22]],format='csr')
    return Sad,Bm

class Kop:
    """K = S B P_M on weighted L^2; returns LinearOperators for M^{1/2} K^m P_M M^{-1/2}."""
    def __init__(s,g,k,ref,w1=None,w2=None):
        s.g=g; Sad,s.B=build(g,k,ref); s.n=g.n1+g.n2
        s.band(Sad)
        w1=np.ones(g.n1) if w1 is None else w1; w2=np.ones(g.n2) if w2 is None else w2
        s.set_w(w1,w2)
    def set_w(s,w1,w2):
        g=s.g; s.m=g.area*np.r_[w1,w2]**2; s.sq=np.sqrt(s.m)
        Pm=(g.Div@sp.diags(1/s.m)@g.Div.T).tocsc()
        Pm=Pm+sp.csc_matrix(([1.0],([0],[0])),shape=Pm.shape)  # pin constant nullspace
        s.plu=sla.splu(Pm)
    def P(s,u):  # M-orthogonal projection on div-free
        b=s.g.Div@u; q=s.plu.solve(np.ascontiguousarray(b.real))+1j*s.plu.solve(np.ascontiguousarray(b.imag)); return u-(s.g.Div.T@q)/s.m
    def PH(s,u): return s.P(u)  # self-adjoint in M-inner product -> in scaled coords symmetric
    def band(s,Sad):
        # column-interleaved ordering (p, u2, u1 per x-column) -> banded LU with partial pivoting (LAPACK zgbtrf)
        from scipy.linalg import lapack
        g=s.g; nx,ny,n1,n2=g.nx,g.ny,g.n1,g.n2; perm=[]
        for i in range(nx):
            perm+=list(n1+n2+i*ny+np.arange(ny)); perm+=list(n1+i*(ny-1)+np.arange(ny-1))
            if i<nx-1: perm+=list(i*ny+np.arange(ny))
        s.perm=np.array(perm); S=Sad.tocsr()[s.perm][:,s.perm].tocoo()
        r,c,v=S.row,S.col,S.data; kl=int((r-c).max()); ku=int((c-r).max()); N=S.shape[0]
        ab=np.zeros((2*kl+ku+1,N),complex); ab[kl+ku+r-c,c]=v
        s.lub,s.piv,info=lapack.zgbtrf(ab,kl,ku); assert info==0
        s.kl,s.ku,s.N=kl,ku,N; s.gbtrs=lapack.zgbtrs
    def _solve(s,rhs,trans):
        b=rhs[s.perm]; x,info=s.gbtrs(s.lub,s.kl,s.ku,b,s.piv,trans=trans)
        out=np.empty(s.N,complex); out[s.perm]=x; return out
    def S(s,f):
        return s._solve(np.r_[f,np.zeros(s.g.np_)]+0j,0)[:s.n]
    def SH(s,v):
        return s._solve(np.r_[v,np.zeros(s.g.np_)]+0j,2)[:s.n]
    def K(s,u): return s.S(s.B@u)
    def KH(s,v): return s.B.conj().T@s.SH(v)
    def op(s,mpow=1):
        sq=s.sq; n=s.n
        def mv(x):
            u=s.P(x/sq)
            for _ in range(mpow): u=s.K(u)
            return sq*u
        def rmv(y):
            # adjoint in l2 of (sq K^m P /sq): (1/sq) P^* (K^H)^m (sq y), P^* = M P M^{-1}
            v=sq*y
            for _ in range(mpow): v=s.KH(v)
            return (s.m*s.P(v/s.m))/sq
        return sla.LinearOperator((n,n),matvec=mv,rmatvec=rmv,dtype=complex)
    def norm(s,mpow=1,it=60,tol=1e-5,seed=0):
        """||M^{1/2}K^m P M^{-1/2}||_2 by Lanczos on A^H A (scipy eigsh on LinearOperator)."""
        op=s.op(mpow); n=s.n
        AhA=sla.LinearOperator((n,n),matvec=lambda x: op.rmatvec(op.matvec(x)),dtype=complex)
        v=sla.eigsh(AhA,k=1,which='LA',tol=tol,ncv=12,maxiter=it,return_eigenvectors=False)
        return float(np.sqrt(abs(v[0])))
    def rho(s,it=24,seed=0):
        """power iteration on K P (L^2 of area): geometric mean of last 6 ratios (estimate, not a bound)"""
        x=s.P(np.random.default_rng(seed).standard_normal(s.n)+0j); rs=[]
        nr=lambda u: np.sqrt(np.sum(s.g.area*np.abs(u)**2))
        x/=nr(x)
        for _ in range(it):
            y=s.K(x); r=nr(y); rs.append(r); x=y/r
        return float(np.exp(np.mean(np.log(rs[-6:]))))
