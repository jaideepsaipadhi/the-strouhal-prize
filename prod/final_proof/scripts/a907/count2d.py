"""907: energy modes of the full time-periodic form on the disc 1<r<48 (fields no-slip at both circles, orbit symmetry class), harmonics |k|<=KH coupled through the real orbit.
 L u = Om u_tau + U.grad u + u.grad U - nu lap u.   sg=+1: Q(u) = <L u, J u>, J u = curl(psi + eps psi_x + eps' psi_t);  sg=-1: Q(z) = <L* z, J z>, J z = curl(psi - eps psi_x - eps' psi_t)  (forward certificates).
 eps = e1(x) s(r), eps' = eps/c(x), s=0 near the body.  Counts eigenvalues of Q against V = nu|grad u|^2 (+ c0|u_k|^2, k!=0) below eta.
 usage: count2d.py KH MX NSTEP eta E0 sg TAG   (E0 scales eps; 0 = plain)"""
import sys,ctypes;sys.path.insert(0,'../a894')
from common import *
import scipy.linalg as sl,scipy.fft as sf
from scipy.sparse.linalg import LinearOperator,eigsh
from scipy.interpolate import PchipInterpolator as PI
KH,MX,NEV=map(int,sys.argv[1:4]);eta,E0=map(float,sys.argv[4:6]);sg=int(sys.argv[6]);TAG=sys.argv[7] if len(sys.argv)>7 else 'x';NT=int(os.environ.get('NT','20'));NH=int(os.environ.get('NH','512'));QP=int(os.environ.get('QP','13'));WK=1
zz=np.load(OUT+'/orbit_K13.npz');K=13;c=zz['c'];c=c if c.shape[0]==27 else padK(c,13);Om=float(zz['Om']);nu=.04;C=gc._core_for(SPEC%1);M=C.M;nodes=np.asarray(C.basis.nodes);g,gw=np.polynomial.legendre.leggauss(QP)
rq=np.concatenate([(a+b)/2+(b-a)/2*g for a,b in zip(nodes[:-1],nodes[1:])]);wq=np.concatenate([(b-a)/2*gw for a,b in zip(nodes[:-1],nodes[1:])]);nq=len(rq);ir=1/rq
E=[np.asarray(C.basis.eval(rq,d)).T for d in range(4)];th=2*np.pi*np.arange(NH)/NH;ct,st_=np.cos(th)[:,None],np.sin(th)[:,None];X,Y=rq*ct,rq*st_;print('grid: %d radial nodes, NT %d NH %d -> %.1fM points'%(nq,NT,NH,NT*NH*nq/1e6),flush=True)
# ---- base flow on the grid (cartesian first derivatives of U)
mv=np.arange(-M,M+1);tau=2*np.pi*np.arange(NT)/NT
def grid(cm):                                                    # cm (2K+1,2M+1,nq) -> real field (NT,NH,nq)
    A=np.zeros((NT,NH,nq),complex);kk=np.arange(-K,K+1)%NT
    B=np.zeros((2*K+1,NH,nq),complex)
    np.add.at(B,(slice(None),mv%NH),cm);np.add.at(A,kk,B);return (sf.ifftn(A,axes=(0,1),workers=WK)*NT*NH).real
P=[np.einsum('kmj,jq->kmq',c,e,optimize=True) for e in E]
for q,b in enumerate((rq-2+1/rq,1-1/rq**2,2/rq**3,-6/rq**4)): P[q][K,M+1]+=b/2j;P[q][K,M-1]-=b/2j
im=1j*mv[None,:,None];pr=grid(P[1]);pt=grid(im*P[0]*ir);hrr=grid(P[2]);hrt=grid(im*(P[1]*ir-P[0]*ir**2));htt=grid((im**2*P[0]*ir**2+P[1]*ir))
zw=-(P[2]+P[1]*ir+im**2*P[0]*ir**2);zr=-(P[3]+P[2]*ir-P[1]*ir**2+im**2*(P[1]*ir**2-2*P[0]*ir**3));Wr_,Wt_=grid(zr),grid(im*zw*ir);del P,zw,zr
cs=lambda a,b:(a*ct-b*st_,a*st_+b*ct);px,py=cs(pr,pt);U,V=py,-px
hxx=ct**2*hrr-2*ct*st_*hrt+st_**2*htt;hyy=st_**2*hrr+2*ct*st_*hrt+ct**2*htt;hxy=ct*st_*(hrr-htt)+(ct**2-st_**2)*hrt;Ux,Uy,Vx,Vy=hxy,hyy,-hxx,-hxy;del pr,pt,hrr,hrt,htt,px,py
Wx,Wy=cs(Wr_,Wt_);del Wr_,Wt_
MEANK=int(os.environ.get('MEANK','-1'));st=0.
if MEANK>=0:                                                       # single harmonic MEANK of the time-mean flow; the street enters through its worst-case strain st
    mn=lambda a:np.broadcast_to(a.mean(0),a.shape).copy();S0=(Ux.mean(0),.5*(Uy+Vx).mean(0));st=np.hypot(Ux-S0[0],.5*(Uy+Vx)-S0[1]).max(0);U,V,Ux,Uy,Vx,Vy,Wx,Wy=[mn(a) for a in (U,V,Ux,Uy,Vx,Vy,Wx,Wy)];Om=Om*(MEANK/(1 if MEANK%2 else 2) if MEANK else 1)
# ---- multiplier
xt=np.array([-60,-10,0,3,5,8,10,13,17,22,28,35,42,60.]);e1=PI(xt,E0*np.array([.3,.3,.3,.25,.25,.28,.3,.4,.6,.8,1.,1.15,1.3,1.5]));ci=PI(xt,1/np.array([1,1,1,.8,.75,.69,.69,.73,.81,.82,.85,.87,.876,.88]))
R0,R1=float(os.environ.get('S0','1.3')),float(os.environ.get('S1','4.'));u_=np.clip((rq-R0)/(R1-R0),0,1);s=u_**3*(10-15*u_+6*u_**2);s1=30*u_**2*(1-u_)**2/(R1-R0);s2=60*u_*(1-u_)*(1-2*u_)/(R1-R0)**2
def eps_fields(f):                                                # f(x) s(r): value, x, y, laplacian, and hessian not needed
    a,a1,a2=f(X),f.derivative()(X),f.derivative(2)(X);return a*s,a1*s+a*s1*ct,a*s1*st_,a2*s+2*a1*s1*ct+a*(s2+s1*ir)
fe=e1;fp=PI(xt,e1(xt)*ci(xt));MAT=int(os.environ.get('MAT','0'))
if MAT:                                                          # J = 1 + sg eps(r)(d_t + U.grad) on the stream function: keeps no-slip by itself
    rt=np.array([1,1.5,2,3,5,10,17,28,48.]);et=E0*np.array([float(v) for v in os.environ.get('EPS','.1,.15,.2,.25,.3,.4,.6,.8,1.2').split(',')]);fr=PI(rt,et);e=fr(rq);er,err=fr.derivative()(rq),fr.derivative(2)(rq)
    p,px_,py_,pl=e*np.ones_like(X),er*ct,er*st_,(err+er*ir)*np.ones_like(X);b1,b2=e*U,e*V;b1x,b1y,b2x,b2y=e*Ux+U*px_,e*Uy+U*py_,e*Vx+V*px_,e*Vy+V*py_
    l1=-e*Wy+2*(px_*Ux+py_*Uy)+U*pl;l2=e*Wx+2*(px_*Vx+py_*Vy)+V*pl;divb=U*px_+V*py_
else:
    e,ex,ey,el=eps_fields(fe);p,px_,py_,pl=eps_fields(fp);b1,b2,b1x,b1y,b2x,b2y,l1,l2,divb=e,0.,ex,ey,0.,0.,el,0.,ex
del Wx,Wy

# ---- 8x8 coefficient matrix, F=[px,py,pxx,pxy,pyy,pt,ptx,pty] (pt = d/dt psi)
def L(**kw):
    n={'x':0,'y':1,'xx':2,'xy':3,'yy':4,'t':5,'tx':6,'ty':7};o=[0.]*8
    for a,v in kw.items(): o[n[a]]=v
    return o
if sg>0: N1=L(ty=1.,xy=U,yy=V,y=Ux,x=-Uy);N2=L(tx=-1.,xx=-U,xy=-V,y=Vx,x=-Vy)
else: N1=L(ty=-1.,xy=-U,yy=-V,y=Ux,x=-Vx);N2=L(tx=1.,xx=U,xy=V,y=Uy,x=-Vy)
J1=L(y=1.+sg*b2y,x=sg*b1y,xy=sg*b1,yy=sg*b2,t=sg*py_,ty=sg*p);J2=L(x=-1.-sg*b1x,y=-sg*b2x,xx=-sg*b1,xy=-sg*b2,t=-sg*px_,tx=-sg*p);w0=L(xx=-1.,yy=-1.)
wc=L(xx=-2*sg*b1x,xy=-2*sg*(b1y+b2x),yy=-2*sg*b2y,x=-sg*l1,y=-sg*l2,tx=-2*sg*px_,ty=-2*sg*py_,t=-sg*pl)
Q=np.zeros((8,8,NT,NH,nq),np.float32)
def add(a,b,f=1.):
    for i in range(8):
        if isinstance(a[i],float) and a[i]==0: continue
        for j in range(8):
            if isinstance(b[j],float) and b[j]==0: continue
            v=.5*f*a[i]*b[j];Q[i,j]+=v;Q[j,i]+=v
add(N1,J1);add(N2,J2);add(w0,w0,nu*(1-.5*sg*divb));add(w0,wc,nu)
if MEANK>=0: Q[0,0]-=st;Q[1,1]-=st
DEL=float(os.environ.get('DEL','0'))                              # keep DEL*eps|D_t z - S z|^2 in reserve (it controls |J z|): count Q - DEL int eps|D_t z - S z|^2
if DEL and MAT and sg<0:
    s12=.5*(Uy+Vx);r_=np.sqrt(DEL*p);D1_=L(ty=r_,xy=r_*U,yy=r_*V,y=-r_*Ux,x=r_*s12);D2_=L(tx=-r_,xx=-r_*U,xy=-r_*V,y=-r_*s12,x=r_*Vy);add(D1_,D1_,-1.);add(D2_,D2_,-1.)
# rotate to polar fields G=[pr,pt/r,prr,(pt/r)_r,ptt/r^2+pr/r,pt,ptr,ptth/r]
Tm=np.zeros((8,8,NH));cc,ss=ct[:,0],st_[:,0]
Tm[0,0],Tm[0,1],Tm[1,0],Tm[1,1]=cc,-ss,ss,cc;Tm[6,6],Tm[6,7],Tm[7,6],Tm[7,7]=cc,-ss,ss,cc;Tm[5,5]=1
Tm[2,2],Tm[2,3],Tm[2,4]=cc**2,-2*cc*ss,ss**2;Tm[4,2],Tm[4,3],Tm[4,4]=ss**2,2*cc*ss,cc**2;Tm[3,2],Tm[3,3],Tm[3,4]=cc*ss,cc**2-ss**2,-cc*ss
W=(wq*rq*2*np.pi/NH/NT);Qp=np.zeros((NT,NH,nq,36),np.float32)
for h in range(NH):
    q=np.einsum('ai,abtr,bj->ijtr',Tm[:,:,h],Q[:,:,:,h],Tm[:,:,h],optimize=True);n=0
    for i in range(8):
        for j in range(i,8): Qp[:,h,:,n]=q[i,j]*W;n+=1
del Q;lib=ctypes.CDLL('/tmp/w907/qk.so');Np=NT*NH*nq
def pt(F): O=np.empty_like(F);lib.qk(ctypes.c_size_t(Np),Qp.ctypes.data_as(ctypes.c_void_p),F.ctypes.data_as(ctypes.c_void_p),O.ctypes.data_as(ctypes.c_void_p));return O
# ---- V-orthonormal radial bases per m
bc_=np.array([np.asarray(C.basis.eval(np.array([r0]),d))[0] for r0 in (1.,float(nodes[-1])) for d in (0,1)]);N0=sl.null_space(bc_,rcond=1e-12);BF=[];Wr=2*np.pi*wq*rq
for m in range(MX+1):
    ur=m*E[0]*ir;ut=E[1];X_=[N0.T@v for v in (m*(E[1]*ir-E[0]*ir**2),E[2],(m*ur-ut)*ir,(m*ut-ur)*ir)];G=nu*sum((v*Wr)@v.T for v in X_);w_,Q_=np.linalg.eigh(G);k_=w_>1e-11*w_.max();BF.append((N0@Q_[:,k_]/np.sqrt(w_[k_])).T)
idx=[];o=0
for k in range(KH+1):
    for m in range(1 if k%2==0 else 0,MX+1):
        d=BF[m].shape[0]
        for part in ((0,) if k==0 else (0,1)): idx.append((k,m,part,o,d));o+=d
N=o;print('unknowns %d'%N,flush=True);RB=[[f@E[0]*ir,f@E[1],f@E[2],f@(E[1]*ir-E[0]*ir**2)] for f in BF]      # f/r, f', f'', (f/r)'
co=[[1.,m,1.,m,1.,1.,1.,m] for m in range(MX+1)]
KS=np.arange(KH+1);off={(k,m,pa):(o,d) for k,m,pa,o,d in idx};nk=np.where(KS==0,1.,2**-.5)
def fields(y):                                                      # -> (8,NT,NH,nq) polar fields ; trig: odd (k even) sin, even (k odd) cos
    A=np.zeros((8,NT,NH//2+1,nq),complex)
    for m in range(MX+1):
        d=BF[m].shape[0];f=np.zeros((KH+1,d),complex);odd=(KS%2==0)
        for k in KS:
            if (k,m,0) in off: o,_=off[k,m,0];f[k]=y[o:o+d]
            if (k,m,1) in off: o,_=off[k,m,1];f[k]+=1j*y[o:o+d]
        f*=(nk*(1. if m==0 else 2**.5))[:,None];a,b,c2,dd=[f@R for R in RB[m]];ik=1j*KS[:,None]*Om
        t0=np.where(odd,.5/1j,.5 if m else 1.)[:,None];t1=np.where(odd,m*.5,-m*.5/1j)[:,None];hp=(b,a,c2,dd,b*ir-m*m*a*ir,ik*(a*rq),ik*b,ik*a)
        for i in range(8):
            t=t1 if i in (1,3,7) else t0;A[i,:KH+1,m]+=hp[i]*t;A[i,-1:-KH-1:-1,m]+=np.conj(hp[i][1:])*t[1:]
    return sf.irfft(sf.ifft(A,axis=1,workers=WK)*NT,NH,axis=2,workers=WK)*NH
def fieldsT(G):
    A=sf.fft(sf.rfft(G,NH,axis=2,workers=WK),axis=1,workers=WK);y=np.zeros(N);neg=(-KS)%NT
    for m in range(MX+1):
        P_=A[:,KS,m];M_=np.conj(A[:,neg,m]);Cc=.5*(P_+M_);Ss=(M_-P_)/2j;odd=(KS%2==0)[None,:,None];T0=np.where(odd,Ss,Cc);T1=np.where(odd,m*Cc,-m*Ss);ra,rb,rc,rd=RB[m];w=(-1j*KS*Om)[:,None]
        s_=(T0[0]+ir*T0[4]+w*T0[6])@rb.T+(T1[1]-m*m*ir*T0[4]+w*rq*T0[5]+w*T1[7])@ra.T+T0[2]@rc.T+T1[3]@rd.T;s_*=(np.where(KS==0,1.,2**.5)*(1. if m==0 else 2**.5))[:,None]
        for k in KS:
            if (k,m,0) in off: o,d=off[k,m,0];y[o:o+d]=s_[k].real
            if (k,m,1) in off: o,d=off[k,m,1];y[o:o+d]=s_[k].imag
    return y
C0=float(os.environ.get('C0','0'));MS=[(R[1]*Wr)@R[1].T+m*m*(R[0]*Wr)@R[0].T for m,R in enumerate(RB)] if C0 else None      # -C0 sum_{k!=0}|z_k|^2
def mv_(y):
    y=np.asarray(y).ravel();o=fieldsT(pt(fields(y)))
    if C0:
        for k,m,part,a,d in idx:
            if k: o[a:a+d]-=C0*(MS[m]@y[a:a+d])
    return o
if __name__=='__main__':
    r=np.random.default_rng(0);a,b=r.normal(size=N),r.normal(size=N);t0=time.time();A=mv_(a);print('matvec %.2fs'%(time.time()-t0));Bv=mv_(b);print('symmetry %.1e'%(abs(b@A-a@Bv)/abs(b@A)));F=fields(a)
    wv=-(F[2]+F[4]);print('V-norm check: nu|vort|^2/|y|^2 = %.8f'%(nu*(wv**2*W).sum()/(a@a)),' transpose check %.1e'%abs((F*F).sum()/(a@fieldsT(F))-1),flush=True)
    # Lanczos with full reorthogonalisation; NEV = number of steps.  Counts Ritz values below eta; res = residual bound of each.
    t0=time.time();r=np.random.default_rng(5);q=r.normal(size=N);q/=np.linalg.norm(q);Qv=np.zeros((NEV+1,N),np.float32);Qv[0]=q;al,be=[],[]
    for j in range(NEV):
        w_=mv_(q);al.append(float(q@w_))
        for _ in range(2): w_=w_-Qv[:j+1].T@(Qv[:j+1]@w_.astype(np.float32)).astype(np.float64) if False else w_-(Qv[:j+1].T@(Qv[:j+1]@w_.astype(np.float32)))
        be.append(float(np.linalg.norm(w_)));q=w_/be[-1];Qv[j+1]=q
        if (j+1)%100==0 or j==NEV-1:
            lam,Z=sl.eigh_tridiagonal(al,be[:-1]);res=abs(be[-1]*Z[-1]);I=lam<eta+.25;print('step %d (%.0fs): Ritz < eta=%.2f: %d ; converged (res<.02): %d ; next above: %s'%(j+1,time.time()-t0,eta,(lam<eta).sum(),((lam<eta)&(res<.02)).sum(),' '.join('%.2f(%.0e)'%(l,e) for l,e in list(zip(lam[lam>=eta],res[lam>=eta]))[:4])),flush=True)
    I=np.nonzero(lam<eta+.1)[0];print('E0 %.2f sg %d eta %.2f'%(E0,sg,eta));print(' '.join('%.2f'%v for v in lam[I]));cen,sh,Y=[],[],[]
    for j in I:
        y=(Z[:,j].astype(np.float32)@Qv[:NEV]).astype(float);F=fields(y);d=(F[0]**2+F[1]**2)*W;cen.append((d*X).sum()/d.sum());h=np.zeros(KH+1)
        for k,m,part,o,dd in idx: h[k]+=(y[o:o+dd]**2).sum()
        sh.append(h/h.sum());Y.append(y.astype(np.float32))
    print('centre x: '+' '.join('%.0f'%v for v in cen));print('main harmonic: '+' '.join(str(int(h.argmax())) for h in sh));cc_=np.zeros((len(I),KH+1,2*M+1,C.n),complex)
    for i,y in enumerate(Y):
        y=y/np.linalg.norm(y)
        for k,m,part,o,d in idx:
            v=(y[o:o+d].astype(float)@BF[m])*(1j if part else 1.)*(1. if k==0 else 2**-.5)*(1. if m==0 else 2**.5);t=.5/1j if k%2==0 else (.5 if m else 1.);cc_[i,k,M+m]+=v*t
            if m: cc_[i,k,M-m]+=v*(-t if k%2==0 else t)
    np.savez('/tmp/w907/c2d_%s.npz'%TAG,lam=lam[I],c=cc_,cen=cen,sh=np.array(sh),eta=eta,C0=C0,Om=Om)
