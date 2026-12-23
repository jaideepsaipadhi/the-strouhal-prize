"""894: reduced space with exactly separated harmonics.  Unknown: z = [z_0,...,z_K, Om], c_k = V_{k%2} z_k (complex), k=0 real-symmetric.
Residual: r_k = T^H R_k.  Stored as one real vector (re, im per k; Om last)."""
from common import *;from pc import PC
import scipy.linalg as sla
cl=lambda k: 2 if k==0 else k%2
class Space:
    def __init__(self,K,log=lambda *a:print(*a,flush=True)):
        self.K=K;self.S=SPEC%K;self.C=C=gc._core_for(self.S)
        R0=Reduced(SPEC%1,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda *a:None)     # W bases do not depend on K
        self.V=bases(R0);self.V[2]=conjV(self.V[0])[0];self.T=self.V;self.W=R0.W;self.o={s:offs(v) for s,v in self.V.items()}
        self.M,self.n=C.M,C.n;self.nm=2*C.M+1;self.R=C;self.dims=[self.o[cl(k)][-1] for k in range(K+1)];self.off=np.concatenate([[0],np.cumsum(self.dims)]);self.N=self.off[-1]
        self.grp={}
        for s in (0,1,2):
            g={}
            for j,v in enumerate(self.V[s]): g.setdefault(id(v),[]).append(j)
            self.grp[s]=[np.array(J) for J in g.values()]
    def mul(self,B,s,z):                                         # sum_j B_j z_j -> (nm,n)
        X=np.zeros((self.nm,self.n),complex);o=self.o[s]
        for J in self.grp[s]: X[:,J]=B[s][J[0]]@z[(o[J][None]+np.arange(B[s][J[0]].shape[1])[:,None])]
        return X
    def mulH(self,B,s,X):
        o=self.o[s];z=np.empty(o[-1],complex)
        for J in self.grp[s]: z[(o[J][None]+np.arange(B[s][J[0]].shape[1])[:,None])]=B[s][J[0]].conj().T@X[:,J]
        return z
    def coef(self,z):
        """z: (complex vector length N, Om) -> c array"""
        c=np.zeros((2*self.K+1,self.nm,self.n),complex)
        for k in range(self.K+1):
            X=self.mul(self.V,cl(k),z[self.off[k]:self.off[k+1]])
            if k: c[self.K+k]=X;c[self.K-k]=np.conj(X[::-1])
            else: c[self.K]=X
        return c
    def proj(self,c):
        return np.concatenate([self.mulH(self.V,cl(k),c[self.K+k]) for k in range(self.K+1)])
    def res(self,c):
        return np.concatenate([self.mulH(self.T,cl(k),c[self.K+k]) for k in range(self.K+1)])
    def sl(self,k): return slice(self.off[k],self.off[k+1])
    def J(self,xb,z,dOm=0.):
        """xb: packed base (gal layout)"""
        y,ph=gc.unpack_x(GJ.jac_action(xb,gc.pack_x(self.coef(z),dOm,self.S),self.S),self.S);return self.res(y),ph
    def JT(self,xb,w,ph=0.):
        """real transpose of (z,dOm) -> J(xb,z,dOm): returns (z-part, Om-part)"""
        import jt
        Yb=np.zeros((2*self.K+1,self.nm,self.n),complex)
        for k in range(self.K+1): Yb[self.K+k]=self.mul(self.T,cl(k),w[self.sl(k)])
        Z=GJ._zone(self.C);g=np.concatenate([GJ.pack_adjoint(Yb)[Z._rowmask],[ph]]);h=jt.jacT(xb,g,self.S)
        Cb=np.asarray(Z.unpack(h[:-1]/jt.mult(self.C)))
        z=np.concatenate([self.mulH(self.V,cl(k),Cb[self.K+k])*(2 if k else 1) for k in range(self.K+1)]);z[self.sl(0)]=z[self.sl(0)].real;return z,h[-1]
    def F(self,xb):
        y,ph=gc.unpack_x(gc.residual(xb,self.S),self.S);return self.res(y),ph
    def gram(self,kind='H1'):
        """per (parity,|m|) radial Gram; returns function z -> per-k quadratic form pieces.  H1: velocity H1;  S: <A y_i,A y_j>"""
        C=self.C;rq,wq=np.asarray(C.rq),np.asarray(C.wq);n=self.n;M=self.M;G=np.zeros((M+1,n,n))
        if kind=='L2':
            E=[np.asarray(C.basis.eval(rq,d)) for d in range(2)];W=(2*np.pi*wq*rq)[:,None]
            for m in range(M+1): t=m*E[0]/rq[:,None];G[m]=(t*W).T@t+(E[1]*W).T@E[1]
        elif kind=='H1':
            E=[np.asarray(C.basis.eval(rq,d)) for d in range(3)];W=(2*np.pi*wq*rq)[:,None];ir=(1/rq)[:,None];A=lambda a,b:(a*W).T@b
            for m in range(M+1):                                 # |u|^2+|grad u|^2, u=(im f/r,-f')
                ur=m*E[0]*ir;ut=E[1];dr=m*(E[1]*ir-E[0]*ir**2);dt=E[2];a=(m*ur-ut)*ir;b=(m*ut-ur)*ir   # |(d_th u_r-u_th)/r|, |(d_th u_th+u_r)/r|
                G[m]=A(ur,ur)+A(ut,ut)+A(dr,dr)+A(dt,dt)+A((m*m*E[0]*ir-E[1])*ir,(m*m*E[0]*ir-E[1])*ir)+A(m*(E[1]-E[0]*ir)*ir,m*(E[1]-E[0]*ir)*ir)
        elif kind=='W':                                          # |grad vorticity|^2 = |Laplacian u|^2
            E=[np.asarray(C.basis.eval(rq,d)) for d in range(4)];W=(2*np.pi*wq*rq)[:,None];ir=(1/rq)[:,None]
            for m in range(M+1):
                z=E[2]+E[1]*ir-m*m*E[0]*ir**2;z1=E[3]+E[2]*ir-E[1]*ir**2-m*m*E[1]*ir**2+2*m*m*E[0]*ir**3;t=m*z*ir;G[m]=(z1*W).T@z1+(t*W).T@t
        else:
            wq=wq*(rq<float(os.environ.get('RCUT','1e9')))        # RCUT: L2 forcing supported in r<RCUT
            for a in range(0,len(rq),16):
                r=rq[a:a+16];W=(2*np.pi*wq[a:a+16]*r)[:,None];Ar,At=C.test_fields(r)
                for m in range(M+1): G[m]+=((Ar[M+m].conj()*W).T@Ar[M+m]+(At[M+m].conj()*W).T@At[M+m]).real
        return .5*(G+G.transpose(0,2,1))
    def gapply(self,G,z):
        """complex-linear Gram on each harmonic (k>0 counted twice)"""
        out=np.empty(self.N,complex);am=np.abs(np.arange(-self.M,self.M+1))
        for k in range(self.K+1):
            X=self.mul(self.V,cl(k),z[self.sl(k)]);Y=np.einsum('mij,mj->mi',G[am],X,optimize=True);out[self.sl(k)]=self.mulH(self.V,cl(k),Y)*(2 if k else 1)
        return out
    def norm(self,G,z): return np.sqrt(abs(np.vdot(z,self.gapply(G,z)).real))

import scipy.sparse.linalg as spl
from concurrent.futures import ThreadPoolExecutor
class RGram:
    """sparse reduced Gram V^H diag_m(G[|m|]) V per class, with solves"""
    def __init__(self,S,G):
        am=np.abs(np.arange(-S.M,S.M+1));self.S=S;self.A={};self.lu={}
        for s in (0,1,2):
            o=S.o[s];r_,c_,v_=[],[],[]
            for j in range(S.n):
                for i in np.nonzero(np.abs(G[:,:,j]).max(0)>0)[0]:
                    B=(S.V[s][i].conj().T*G[am,i,j])@S.V[s][j];p,q=np.nonzero(abs(B)>0);r_.append(o[i]+p);c_.append(o[j]+q);v_.append(B[p,q])
            A=sp.csc_matrix((np.concatenate(v_),(np.concatenate(r_),np.concatenate(c_))),shape=(o[-1],o[-1]));A=(.5*(A+A.conj().T)).tocsc()
            d=1/np.sqrt(A.diagonal().real);self.A[s]=A;self.lu[s]=(d,spl.splu((sp.diags(d)@A@sp.diags(d)).tocsc(),permc_spec='MMD_AT_PLUS_A',diag_pivot_thresh=0.,options=dict(SymmetricMode=True)))
    def solve(self,z,nit=1):
        """(W G)^{-1} z with the k>0 weight 2"""
        S=self.S;o=np.empty_like(z)
        for k in range(S.K+1):
            d,lu=self.lu[cl(k)];b=z[S.sl(k)];f=lambda b:d*lu.solve(d*b);x=f(b)
            for _ in range(nit): x=x+f(b-self.A[cl(k)]@x)
            o[S.sl(k)]=x/(2 if k else 1)
        o[S.sl(0)]=o[S.sl(0)].real;return o
    def app(self,z):
        S=self.S;return np.concatenate([self.A[cl(k)]@z[S.sl(k)]*(2 if k else 1) for k in range(S.K+1)])
class Ctx:
    """operator context: base (c,Om), P (block inverses), H2/H1 Gram, bordered map B(z,om) = (P(Jz+om F_Om), phase)"""
    def __init__(self,K,c,Om,adj=False,refine=1,pcOm=None,log=lambda *a:print(*a,flush=True)):
        S=self.S=Space(K);self.K=K;R0=type('Q',(),dict(C=S.C,K=K,M=S.M,n=S.n,W=S.W))()
        self.P=PC(R0,orbit(1)[1] if pcOm is None else pcOm,list(range(K+1)),adj=adj,refine=refine,log=log);self.G1=S.gram();self.GS=S.gram('S');self.G=self.G1+self.GS
        self.w=np.repeat([1.]+[2.]*K,S.dims);self.ex=ThreadPoolExecutor(2);self.base(c,Om)
    def base(self,c,Om): self.c,self.Om=c,Om;self.x=gc.pack_x(c,Om,self.S.S)
    def Pinv(self,r):
        S=self.S;o=np.empty_like(r)
        def f(k): o[S.sl(k)]=self.P.solve(k,r[S.sl(k)])
        list(self.ex.map(f,range(self.K,-1,-1)));o[S.sl(0)]=o[S.sl(0)].real;return o
    def PinvH(self,r):
        S=self.S;o=np.empty_like(r)
        def f(k): o[S.sl(k)]=self.P.solveH(k,r[S.sl(k)])
        list(self.ex.map(f,range(self.K,-1,-1)));o[S.sl(0)]=o[S.sl(0)].real;return o
    def J(self,z,om=0.): return self.S.J(self.x,z,om)
    def ip(self,a,Gb): return np.vdot(a[0],Gb[0]).real+a[1]*Gb[1]
    def Gap(self,b): return (self.S.gapply(self.G,b[0]),b[1])
def gmres(op,ip,Gap,b,tol,maxit,log=print,add=lambda a,b,s:(a[0]+s*b[0],a[1]+s*b[1])):
    """GMRES in the inner product <a,b> = ip(a,Gap(b)); vectors are (z,om)"""
    Gb=Gap(b);be=np.sqrt(ip(b,Gb));Q=[add(b,b,1/be-1)];GQ=[add(Gb,Gb,1/be-1)];H=np.zeros((maxit+1,maxit));hist=[]
    for j in range(maxit):
        w=op(Q[j])
        for _ in range(2):
            for i in range(j+1): h=ip(w,GQ[i]);H[i,j]+=h;w=add(w,Q[i],-h)
        Gw=Gap(w);nw=np.sqrt(ip(w,Gw));H[j+1,j]=nw;Q.append(add(w,w,1/nw-1));GQ.append(add(Gw,Gw,1/nw-1))
        e=np.zeros(j+2);e[0]=be;y,*_=np.linalg.lstsq(H[:j+2,:j+1],e,rcond=None);r=np.linalg.norm(H[:j+2,:j+1]@y-e)/be;hist.append(r)
        if j%5==4 or r<tol: log('   gmres %d %.2e'%(j+1,r))
        if r<tol: break
    x=(np.zeros_like(b[0]),0.)
    for i in range(len(y)): x=add(x,Q[i],y[i])
    return x,H[:j+2,:j+1],Q,hist
