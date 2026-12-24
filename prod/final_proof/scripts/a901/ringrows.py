"""903 overlap, closure-row version: linearised problem on the thin ring 48-L<r<48, delta=(psi,psi_r)=0 at the inner circle, the solver's homogeneous rows A,B at r=48,
 mean flow of the orbit as coefficient, one harmonic k at a time.  Chebyshev(n) x Fourier(M).  Prints the gain |f|_2 -> |v|_2 (power iteration), and the same with Dirichlet at 48."""
import sys;sys.path.insert(0,'../a894')
from common import *
import scipy.linalg as sl, gal_bc as gb
L,M,n=float(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]);ks=[int(v) for v in sys.argv[4].split(',')];nu=.04;R=48.;N=2*M+1;ms=np.arange(-M,M+1)
z=np.load(OUT+'/orbit_s5.npz');Om=float(z['Om']);C=gc._core_for(SPEC%1);c0=padK(z['c'],0)[0];M0=C.M
j=np.arange(n);x=np.cos(np.pi*j/(n-1));cc=np.where((j==0)|(j==n-1),2.,1.)*(-1.)**j;X=x[:,None]-x[None];D=np.outer(cc,1/cc)/(X+np.eye(n));D-=np.diag(D.sum(1));D*=2/L;r=48-L/2+L/2*x   # r[0]=48, r[-1]=48-L
wq=np.array([(1-sum(2*np.cos(2*k*np.pi*i/(n-1))/(4*k*k-1)*(.5 if 2*k==n-1 else 1) for k in range(1,(n-1)//2+1)))*(1 if i in(0,n-1) else 2)/(n-1) for i in range(n)])*L/2
E=[np.asarray(C.basis.eval(r,d)).T for d in range(4)];m0=np.arange(-M0,M0+1)[:,None];p=[c0@e for e in E];ir=1/r
Ur=1j*m0*p[0]*ir;Ut=-p[1];w=-(p[2]+p[1]*ir-m0**2*p[0]*ir**2);wr=-(p[3]+p[2]*ir-p[1]*ir**2-m0**2*(p[1]*ir**2-2*p[0]*ir**3));wt=1j*m0*w*ir
idx=(ms[:,None]-ms[None])+M0;ok=abs(idx-M0)<=M0;idx=np.clip(idx,0,2*M0);T=lambda f,i:np.where(ok,f[:,i][idx],0)
I=np.eye(n);D2=D@D;D3=D2@D;D4=D2@D2
def diagm(f): return f                                                         # f(m,i): row coefficients over radial nodes
cl_=gb.Closure(M,R=48.,Re=50.,dtn='symbol')
def lin(k,dirichlet):
    A=np.zeros((n*N,n*N),complex)                                             # ordering (i radial, m)
    om0=lambda i:-(D2[i]+D[i]*ir[i])[None]+(ms**2*ir[i]**2)[:,None]*I[i]          # (m, radial col)
    om1=lambda i:-(D3[i]+D2[i]*ir[i]-D[i]*ir[i]**2)[None]+(ms**2)[:,None]*(D[i]*ir[i]**2-2*I[i]*ir[i]**3)
    om2=lambda i:-(D4[i]+D3[i]*ir[i]-2*D2[i]*ir[i]**2+2*D[i]*ir[i]**3)[None]+(ms**2)[:,None]*(D2[i]*ir[i]**2-4*D[i]*ir[i]**3+6*I[i]*ir[i]**4)
    B=A.reshape(n,N,n,N)
    for i in range(2,n-2):
        o,o1,o2=om0(i),om1(i),om2(i);q=1j*k*Om*o-nu*(o2+o1*ir[i]-(ms**2)[:,None]*ir[i]**2*o)
        for a in range(N): B[i,a,:,a]+=q[a]
        TT=[T(f,i) for f in (Ur,Ut,wr,wt)]
        for l in range(n): B[i,:,l,:]+=TT[0]*o1[:,l]+TT[1]*(1j*ms*ir[i]*o[:,l])+TT[2]*(1j*ms*ir[i]*I[i,l])-TT[3]*D[i,l]
    for a in range(N): B[n-1,a,n-1,a]=1;B[n-2,a,:,a]=D[n-1]
    if dirichlet:
        for a in range(N):
            B[0,a,0,a]=1;B[1,a,:,a]=D[0]
    else:
        Ad,Bd=cl_.dense_blocks(k,k*Om/k if k else 0.);dd=[I[0],D[0],D2[0],D3[0]]
        for l in range(n): B[0,:,l,:]=sum(Ad[d]*dd[d][l] for d in range(4))/R;B[1,:,l,:]=sum(Bd[d]*dd[d][l] for d in range(4))/R
    # m=0: azimuthal momentum (single-valued pressure) at nodes 1..n-3, psi=psi_r=0 inside, one condition at 48 (row B, or psi_r=0)
    a=M;keep=B[1,a].copy() if not dirichlet else np.zeros((n,N),complex)
    if dirichlet: keep[:,a]=D[0]
    B[:n-2,a]=0;B[0,a]=keep
    for i in range(1,n-2):
        o1=om1(i);Tr,Tw=T(Ur,i),T(w,i);B[i,a,:,a]+=1j*k*Om*(-D[i])+nu*o1[a]
        for l in range(n): B[i,a,l,:]+=Tr[a]*om0(i)[:,l]+Tw[a]*(1j*ms*ir[i]*I[i,l])
    return A
sw=np.sqrt(2*np.pi*r*wq);nf_=max(3,n//2);Pl=np.polynomial.legendre.legvander(x,nf_-1);Q=np.linalg.qr(sw[:,None]*Pl)[0]/sw[:,None]   # smooth L2-orthonormal force basis
def gain(A,k):
    sg=1 if k%2==0 else -1;pj=lambda f:[(f[0]+sg*f[0][:,::-1])/2,(f[1]-sg*f[1][:,::-1])/2]     # symmetry class psi(r,-th,t+T/2)=-psi
    sc=1/abs(A).max(1);lu=sl.lu_factor(A*sc[:,None],overwrite_a=True,check_finite=False);rng=np.random.default_rng(0);mm=ms[None]*1j
    def fwd(fr,ft,tr=0):                                                      # f (n,N) -> rhs
        q=(D@(r[:,None]*ft))*ir[:,None]-mm*ir[:,None]*fr;q[[0,1,n-2,n-1]]=0;q[:,M]=ft[:,M];q[[0,n-2,n-1],M]=0;return q.ravel()*sc
    def adj(y):
        q=(y.ravel()*sc).reshape(n,N).copy();e=q[:,M].copy();e[[0,n-2,n-1]]=0;q[[0,1,n-2,n-1]]=0;q[:,M]=0;ft=r[:,None]*(D.T@(ir[:,None]*q));fr=np.conj(-mm)*ir[:,None]*q;ft[:,M]+=e;return Q.T@fr,Q.T@ft
    f=pj([rng.normal(size=(nf_,N))+0j for _ in range(2)]);s=0
    for it in range(60):
        nf=np.sqrt(sum((abs(v)**2).sum() for v in f));f=[v/nf for v in f];psi=sl.lu_solve(lu,fwd(Q@f[0],Q@f[1]),check_finite=False).reshape(n,N)
        vr,vt=mm*ir[:,None]*psi*sw[:,None],-(D@psi)*sw[:,None];s0,s=s,np.sqrt((abs(vr)**2+abs(vt)**2).sum())
        y=np.conj(mm)*ir[:,None]*(vr*sw[:,None])-D.T@(vt*sw[:,None]);a=adj(sl.lu_solve(lu,y.ravel(),trans=2,check_finite=False));f=pj(list(a))
        if abs(s-s0)<1e-4*s: break
    i=np.argmax((abs(vr)**2+abs(vt)**2).sum(1));e=(abs(vr)**2+abs(vt)**2).sum(0);return s,it,ms[np.argmax(e)]
for k in ks:
    for di in (0,1): t0=time.time();g=gain(lin(k,di),k);print('L=%.1f M=%d n=%d k=%d %-9s gain |f|->|v| %.2f (its %d, peak m %d) %.0fs'%(L,M,n,k,'Dirichlet' if di else 'rows',*g,time.time()-t0),flush=True)
