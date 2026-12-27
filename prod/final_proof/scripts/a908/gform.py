"""908: the form <L* z, J z> of 907 (J = curl(psi - eps D_t psi)) on the WHOLE exterior 1<r<RM, nothing frozen: quintic splines in (ln r, xi), all harmonics |k|<=KH coupled through the computed flow (g6 orbit for r<48, outer solution base_e beyond).
 Counts the negative directions of  Q - DEL eps|D_t z - S z|^2 - eta nu|grad z|^2 - C0 sum_{k!=0}|z_k|^2  by block elimination in r (no iteration).
 env: PD=5 NQ=6 (this space), KB base harmonics, EPS table, RM; usage: gform.py KH nxi hs eta [store]        env g6"""
import sys,os;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
import numpy as np,time,scipy.linalg as sl
os.environ.setdefault('PD','5');os.environ.setdefault('NQ','6')
import osg2
from osg2 import *
from scipy.interpolate import PchipInterpolator as PI
nu=.04;log=lambda *a:print(*a,flush=True)
KH,nxi,hs,eta=int(sys.argv[1]),int(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4]);STORE=len(sys.argv)>5;KB=int(os.environ.get('KB','5'));RM=float(os.environ.get('RM','600'));DEL=float(os.environ.get('DEL','.2'));C0=float(os.environ.get('C0','.002'));NT=int(os.environ.get('NT','30'))
def hmax(r):
    """HMAX = number, or a profile 'r1:h1,r2:h2,...' (h1 for r<r1, h2 for r1<r<r2, ...)"""
    v=os.environ.get('HMAX','1e9')
    if ':' not in v: return float(v)
    for p in v.split(','):
        a,b=p.split(':')
        if r<float(a): return float(b)
    return 1e9
def knots():
    X=[1,1.5,2.5,4,10,20,48,100,200,400,600];Hh=[.09,.1,.18,.3,.5,.7,.9,1.1,1.6,2.8,4.];r=[float(os.environ.get('R0','1'))]
    gw=float(os.environ.get('GROW','1e9'))                                      # steps never grow by more than this factor (abrupt changes of the step excite node-to-node oscillations)
    while r[-1]<RM: h=min(hmax(r[-1]),hs*(np.interp(r[-1],X,Hh) if r[-1]<600 else r[-1]*float(os.environ.get('GEO','.12'))));r.append(r[-1]+(min(h,gw*(r[-1]-r[-2])) if len(r)>1 else h))
    if os.environ.get('RKFILE'): r=np.load(os.environ['RKFILE']);return r[:int(np.argmin(abs(r-RM)))+1]                 # knots of a common mesh, up to the knot nearest to RM
    r=np.array(r);r[-1]=RM;f=float(os.environ.get('FIXK','0'))
    if f: r=np.r_[r[r<f],f,r[r>f]]                                       # an extra knot at the end of the domain on which the stored modes were computed
    return r
rk=knots();ne=len(rk)-1;G=Outer(rk,[ne]*(KH+1),nxi=nxi,c0=2.8,Om=1.,log=log);nx=G.nx;H=2*KH+1;nb=nx*H
# ---- polar derivatives of the total stream function at the quadrature nodes, harmonics 0..KB: [psi_r, psi_t/r, psi_rr, (psi_t/r)_r, psi_tt/r^2+psi_r/r, W_r, W_t/r]
def base():
    r=G.r[:,0];th=G.th;nq,ns=th.shape;B=np.zeros((7,KB+1,nq,ns),complex);ni=int((r<48).sum())
    from common import gc,padK,SPEC,OUT
    zz=np.load(os.environ.get('ORB',OUT+'/orbit_K16.npz'));K=16;c=padK(zz['c'],K)[K:K+KB+1];Om=float(zz['Om']);C=gc._core_for(SPEC%1);M=C.M;m=np.arange(-M,M+1)
    for a in range(0,ni,64):
        rr=r[a:min(ni,a+64)];E=[np.asarray(C.basis.eval(rr,d)) for d in range(4)];P=[np.einsum('kmj,qj->kmq',c,e,optimize=True) for e in E]
        for q,b in enumerate((rr-2+1/rr,1-1/rr**2,2/rr**3,-6/rr**4)): P[q][0,M+1]+=b/2j;P[q][0,M-1]-=b/2j
        ir=1/rr;im=1j*m[None,:,None];zw=-(P[2]+P[1]*ir+im**2*P[0]*ir**2);zr=-(P[3]+P[2]*ir-P[1]*ir**2+im**2*(P[1]*ir**2-2*P[0]*ir**3));L=(P[1],im*P[0]*ir,P[2],im*(P[1]*ir-P[0]*ir**2),im**2*P[0]*ir**2+P[1]*ir,zr,im*zw*ir)
        for j in range(len(rr)):
            e=np.exp(1j*np.outer(m,th[a+j]))
            for i in range(7): B[i,:,a+j]=L[i][:,:,j]@e
    # exterior: splines of base_e (degree 7), same angular map
    PDk=osg2.PD;import base2;b=np.load('/tmp/w908/base_%s.npz'%os.environ.get('BASE','e'));p=int(b['tpd']);kn=np.log(b['rk']);n0=int(b['nxi']);tx=np.r_[[0.]*p,np.linspace(0,1,n0+1),[1.]*p];NXb=len(tx)-p-1;nxb=NXb-2;je=np.r_[-1,np.arange(nxb),-1];jo=np.r_[0,np.arange(nxb),nxb-1];off=0;rho=np.log(r[ni:]);X=G.xi;t=1/G.tx_[ni:];tr,txx,trx,trr=[a[ni:] for a in (G.tr_,G.txx_,G.trx_,G.trr_)];rn=r[ni:,None]
    for k in range(min(KB+1,len(b['nend'])) if ni<nq else 0):
        nk=int(b['nend'][k]);tt=np.r_[[kn[0]]*p,kn[:nk+1],[kn[nk]]*p];NRk=len(tt)-p-1;q=b['c'][off:off+NRk*nxb].reshape(NRk,nxb);off+=NRk*nxb;F=np.zeros((NRk,NXb),complex);j=je if k%2==0 else jo;ok=j>=0;F[:,ok]=q[:,j[ok]];S=BSpline(tt,F,p);ins=rho<=tt[-1];D={}
        for d1 in range(4):
            V=np.zeros((len(rho),NXb),complex);V[ins]=(S.derivative(d1) if d1 else S)(rho[ins]);Sx=BSpline(tx,V.T,p)
            for d2 in range(4-d1): D[d1,d2]=(Sx.derivative(d2) if d2 else Sx)(X).T
        def pol(P,Pr,Px,Prr,Prx,Pxx):
            pt=t*Px;pr=Pr-tr*pt;prr=Prr-2*tr*t*Prx+tr**2*t**2*Pxx+(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t)*Px;prt=t*Prx-tr*t**2*Pxx+(-t**2*trx+tr*t**3*txx)*Px;ptt=t*t*Pxx-t**3*txx*Px;return pr,pt,prr,prt,ptt
        pr,pt,prr,prt,ptt=pol(D[0,0],D[1,0],D[0,1],D[2,0],D[1,1],D[0,2]);sg=(k==0)
        B[0,k,ni:]=pr/rn+sg*np.sin(th[ni:]);B[1,k,ni:]=pt/rn+sg*np.cos(th[ni:]);B[2,k,ni:]=(prr-pr)/rn**2;B[3,k,ni:]=(prt-pt)/rn**2;B[4,k,ni:]=(ptt+pr)/rn**2
        w=-(prr+ptt)/rn**2;dxi=np.gradient(X)                       # gradient of the vorticity by second-order differences on the node grid (enters only the small viscous correction)
        wr=np.gradient(w,rho,axis=0);wx=np.gradient(w,X,axis=1);B[5,k,ni:]=(wr-tr*t*wx)/rn;B[6,k,ni:]=t*wx/rn
    return B,Om
def L(**kw):
    n={'x':0,'y':1,'xx':2,'xy':3,'yy':4,'t':5,'tx':6,'ty':7};o=[0.]*8
    for a,v in kw.items(): o[n[a]]=v
    return o
t0=time.time()
r_,th_,tx_,txx_,tr_,trx_,trr_=G.geo(G.rho,G.xi);G.tx_,G.txx_,G.tr_,G.trx_,G.trr_=tx_,txx_,tr_,trx_,trr_
BF,Om=base()
if os.environ.get("BF32"): BF=BF.astype(np.complex64)                              # only used in the matrix, not in residuals
log('base flow on %d x %d nodes, %d lines, block %d, unknowns %d (%.0fs)'%(BF.shape[2],BF.shape[3],G.NR,nb,G.NR*nb,time.time()-t0))
tau=2*np.pi*np.arange(NT)/NT;ph=np.exp(1j*np.outer(np.arange(KB+1),tau))*np.r_[1.,2*np.ones(KB)][:,None]
rt=[float(v) for v in os.environ.get('EPSR','1,1.5,2,3,5,10,17,28,48,100,200,400,600').split(',')];et=[float(v) for v in os.environ.get('EPS','.07,.2,.33,.45,.6,.8,1.3,2.4,4,6,9,14,18').split(',')];fe=PI(np.log(rt),et)
# time functions: 1, sqrt2 cos k tau, sqrt2 sin k tau (k=1..KH); derivative Om d/dtau
T0=np.ones((H,NT));T1=np.zeros((H,NT));hk=np.zeros(H,int)
for k in range(1,KH+1): T0[2*k-1],T0[2*k]=2**.5*np.cos(k*tau),2**.5*np.sin(k*tau);T1[2*k-1],T1[2*k]=-Om*k*T0[2*k],Om*k*T0[2*k-1];hk[2*k-1]=hk[2*k]=k
TT=[[np.einsum('at,bt->abt',a,b).reshape(H*H,NT).T/NT for b in (T0,T1)] for a in (T0,T1)]
ty=[0,0,0,0,0,1,1,1]
def coeff(e0,e1):
    """projected coefficient blocks Qhat[i][j] (points, H*H) in polar fields for quadrature lines of intervals e0..e1"""
    s=slice(e0*NQ,e1*NQ);r=G.r[s,0][:,None];th=G.th[s];ct,st=np.cos(th),np.sin(th);b=np.einsum('ikqs,kt->iqst',BF[:,:,s],ph,optimize=True).real;n=b.shape[1]*b.shape[2];b=b.reshape(7,n,NT);R=np.broadcast_to(r,th.shape).ravel()[:,None];c,s_=ct.ravel()[:,None],st.ravel()[:,None]
    pr,pt,hrr,hrt,htt,Wr,Wt=b;px,py=pr*c-pt*s_,pr*s_+pt*c;U,V=py,-px;hxx=c*c*hrr-2*c*s_*hrt+s_*s_*htt;hyy=s_*s_*hrr+2*c*s_*hrt+c*c*htt;hxy=c*s_*(hrr-htt)+(c*c-s_*s_)*hrt;Ux,Uy,Vx,Vy=hxy,hyy,-hxx,-hxy;Wx,Wy=Wr*c-Wt*s_,Wr*s_+Wt*c
    lr=np.log(R);e=fe(lr);er=fe.derivative()(lr)/R;err=(fe.derivative(2)(lr)-fe.derivative()(lr))/R**2;p,px_,py_,pl=e,er*c,er*s_,err+er/R;b1,b2=e*U,e*V;b1x,b1y,b2x,b2y=e*Ux+U*px_,e*Uy+U*py_,e*Vx+V*px_,e*Vy+V*py_;l1=-e*Wy+2*(px_*Ux+py_*Uy)+U*pl;l2=e*Wx+2*(px_*Vx+py_*Vy)+V*pl;divb=U*px_+V*py_;sg=-1
    N1=L(ty=-1.,xy=-U,yy=-V,y=Ux,x=-Vx);N2=L(tx=1.,xx=U,xy=V,y=Uy,x=-Vy);J1=L(y=1.+sg*b2y,x=sg*b1y,xy=sg*b1,yy=sg*b2,t=sg*py_,ty=sg*p);J2=L(x=-1.-sg*b1x,y=-sg*b2x,xx=-sg*b1,xy=-sg*b2,t=-sg*px_,tx=-sg*p);w0=L(xx=-1.,yy=-1.);wc=L(xx=-2*sg*b1x,xy=-2*sg*(b1y+b2x),yy=-2*sg*b2y,x=-sg*l1,y=-sg*l2,tx=-2*sg*px_,ty=-2*sg*py_,t=-sg*pl)
    Q=np.zeros((8,8,n,NT))
    def add(a,b_,f=1.):
        for i in range(8):
            if isinstance(a[i],float) and a[i]==0: continue
            for j in range(8):
                if isinstance(b_[j],float) and b_[j]==0: continue
                v=.5*f*a[i]*b_[j];Q[i,j]+=v;Q[j,i]+=v
    add(N1,J1);add(N2,J2);add(w0,w0,nu*(1-.5*sg*divb));add(w0,wc,nu)
    if DEL: s12=.5*(Uy+Vx);q=np.sqrt(DEL*p);D1=L(ty=q,xy=q*U,yy=q*V,y=-q*Ux,x=q*s12);D2=L(tx=-q,xx=-q*U,xy=-q*V,y=-q*s12,x=q*Vy);add(D1,D1,-1.);add(D2,D2,-1.)
    add(w0,w0,-eta*nu)
    # extra terms - (1/t) A(z) for the constants of 908 section 5-6 ("XT=type:t;..."): j2: |Jz|^2 over k!=0 ; mu: int |S||Jz|^2 ; m: |mean of A|^2, mf: |A|^2, A = (ubar-e1) x Jz + Jz x (ubar-e1) ; g: nu|grad z|^2 ; l2: |z|^2 over k!=0
    MF=[];mul=lambda v,l_:[0. if isinstance(x,float) and x==0 else v*x for x in l_];pls=lambda a_,b_:[x+y for x,y in zip(a_,b_)]
    for q_ in filter(None,os.environ.get('XT','').split(';')):
        ty_,tt_=q_.split(':');f_=1/float(tt_)
        if ty_=='j2': add(J1,J1,-f_);add(J2,J2,-f_);MF+=[(J1,f_),(J2,f_)]
        if ty_=='mu': q2=np.sqrt(np.sqrt(Ux**2+(.5*(Uy+Vx))**2));A1,A2=mul(q2,J1),mul(q2,J2);add(A1,A1,-f_);add(A2,A2,-f_)
        if ty_=='m': MF+=[(mul(2*(U-1),J1),-f_),(pls(mul(U-1,J2),mul(V,J1)),-2*f_),(mul(2*V,J2),-f_)]
        if ty_=='g': add(w0,w0,-f_*nu)
        if ty_=='mf': q2=np.sqrt(2*((U-1)**2+V**2));A1,A2=mul(q2,J1),mul(q2,J2);add(A1,A1,-f_);add(A2,A2,-f_);A1=mul(2**.5,pls(mul(U-1,J1),mul(V,J2)));add(A1,A1,-f_)
        if ty_=='l2': Z1,Z2=L(y=1.),L(x=-1.);add(Z1,Z1,-f_);add(Z2,Z2,-f_);MF+=[(Z1,f_),(Z2,f_)]
    c,s_=c[:,0],s_[:,0];Tm=np.zeros((8,8,n));Tm[0,0],Tm[0,1],Tm[1,0],Tm[1,1]=c,-s_,s_,c;Tm[6,6],Tm[6,7],Tm[7,6],Tm[7,7]=c,-s_,s_,c;Tm[5,5]=1;Tm[2,2],Tm[2,3],Tm[2,4]=c*c,-2*c*s_,s_*s_;Tm[4,2],Tm[4,3],Tm[4,4]=s_*s_,2*c*s_,c*c;Tm[3,2],Tm[3,3],Tm[3,4]=c*s_,c*c-s_*s_,-c*s_
    Q=np.einsum('ain,abnt->ibnt',Tm,Q,optimize=True);Q=np.einsum('ibnt,bjn->ijnt',Q,Tm,optimize=True);o=np.zeros((n,8,8,H*H))
    for i in range(8):
        for j in range(8): o[:,i,j]=Q[i,j]@TT[ty[i]][ty[j]]
    for l_,f_ in MF:
        la=np.einsum('ain,ant->int',Tm,np.array([np.broadcast_to(x,(n,NT)) for x in l_]),optimize=True);la=np.array([la[i]@((T0,T1)[ty[i]].T)/NT for i in range(8)]);o+=f_*np.einsum('ina,jnb->nijab',la,la,optimize=True).reshape(n,8,8,H*H)
    dg=np.array([a*H+a for a in range(1,H)],int);o[:,0,0][:,dg]-=C0;o[:,1,1][:,dg]-=C0;return o
def shapes(e0,e1):
    """polar fields of the local functions at the nodes: (cells-in-interval order) B[e][n] (q s, 8, 36)"""
    s=slice(e0*NQ,e1*NQ);m=e1-e0;t=1/G.tx_[s];tr,txx,trx,trr=[a[s] for a in (G.tr_,G.txx_,G.trx_,G.trr_)];ir=1/G.r[s];z=0*t;one=z+1
    # rows: polar field i as combination of (P,Pr,Px,Prr,Prx,Pxx)
    psr=[z,one,-tr*t,z,z,z];pst=[z,z,t,z,z,z];prr=[z,z,(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t),one,-2*tr*t,tr**2*t**2];prt=[z,z,(-t**2*trx+tr*t**3*txx),z,t,-tr*t**2];ptt=[z,z,-t**3*txx,z,z,t*t]
    A=np.array([[a*ir for a in psr],[a*ir for a in pst],[(a-b)*ir**2 for a,b in zip(prr,psr)],[(a-b)*ir**2 for a,b in zip(prt,pst)],[(a+b)*ir**2 for a,b in zip(ptt,psr)],[one,z,z,z,z,z],[a*ir for a in psr],[a*ir for a in pst]])   # (8,6,lines,ns)
    A=A.reshape(8,6,m,NQ,nxi,NQ).transpose(2,4,3,5,0,1);bt=G.B[:,e0:e1];Cc=G.C;dd=((0,0),(1,0),(0,1),(2,0),(1,1),(0,2));D=np.stack([np.einsum('mqi,nsj->mnqsij',bt[a],Cc[b],optimize=True) for a,b in dd],4);q=(PD+1)**2;D=D.reshape(m,nxi,NQ,NQ,6,q);return np.matmul(A,D).reshape(m,nxi,NQ*NQ,8,q)
jm=[G.je if k%2==0 else G.jo for k in hk]
def element(e0,e1):
    m=e1-e0;Qh=coeff(e0,e1).reshape(m,NQ,nxi,NQ,8,8,H*H).transpose(0,2,1,3,4,5,6).reshape(m,nxi,NQ*NQ,8,8*H*H);B=shapes(e0,e1);w=G.dA[e0*NQ:e1*NQ].reshape(m,NQ,nxi,NQ).transpose(0,2,1,3).reshape(m,nxi,NQ*NQ)*2;q=(PD+1)**2;out=np.zeros((m,nxi,q*H,q*H))
    for e in range(m):
        for n in range(nxi):
            b=B[e,n];Y=np.matmul(Qh[e,n].reshape(NQ*NQ,8,8,H*H).transpose(0,1,3,2).reshape(NQ*NQ,8*H*H,8),b).reshape(NQ*NQ,8,H*H,q)*w[e,n][:,None,None,None];M_=b.reshape(-1,q).T@Y.reshape(NQ*NQ*8,-1);out[e,n]=M_.reshape(q,H,H,q).transpose(0,1,3,2).reshape(q*H,q*H)
    return out
def cellidx(n):
    o=np.empty((PD+1,PD+1,H),int)
    for a in range(H):
        for j in range(PD+1): v=jm[a][n+j];o[:,j,a]=np.where(v>=0,np.arange(PD+1)*nb+v*H+a,-1)
    return o.ravel()
CI=[cellidx(n) for n in range(nxi)]
MEAN=int(os.environ.get('MEAN','0'))
def meanblock(e):
    """MEAN=1: the multiplier  J z = curl( psi - eps D_t psi + int eps'(s) <D_t psi>_theta ds ),  <> = angular mean.  Then J depends on z only (not on the gauge of psi) and J z = 0 on the wall also for fields with net swirl.
    Returns the added block of the form for radial interval e (local ordering i*nb+v*H+a), not symmetrised"""
    W=(PD+1)*nb;out=np.zeros((W,W));Bs=shapes(e,e+1)[0];jx=np.arange(PD+1);A_,B_=[],[]
    for q in range(NQ):
        l=e*NQ+q;r=G.r[l,0];th=G.th[l];lr=np.log(r);er=float(fe.derivative()(lr))/r;err=(float(fe.derivative(2)(lr))-float(fe.derivative()(lr)))/r**2;w=G.wx*G.tx_[l]
        F=np.zeros((2,8,len(th),(PD+1)*nx))                 # fields of (radial index i, angular dof v) on this line, for even / odd k
        for par,j in enumerate((G.je,G.jo)):
            for n in range(nxi):
                b=Bs[n].reshape(NQ,NQ,8,PD+1,PD+1)[q]                 # (s,8,i,j)
                for jj in jx:
                    v=j[n+jj]
                    if v>=0: F[par,:,n*NQ:(n+1)*NQ,v::nx]+=b[:,:,:,jj].transpose(1,0,2)
        b=np.einsum('iks,kt->ist',BF[:,:,l],ph).real;pr,pt,hrr,hrt,htt,_,_=b;c,s_=np.cos(th)[:,None],np.sin(th)[:,None]
        ur,ut=pt,-pr;urr,utr=hrt,-hrr                                     # u_r = psi_t/r, u_t = -psi_r and their r-derivatives
        # N.(sin,-cos) as a combination of the polar fields:  N = -D_t z + (grad U)^T z in Cartesian components, then rotated
        px,py=pr*c-pt*s_,pr*s_+pt*c;U,V=py,-px;hxx=c*c*hrr-2*c*s_*hrt+s_*s_*htt;hyy=s_*s_*hrr+2*c*s_*hrt+c*c*htt;hxy=c*s_*(hrr-htt)+(c*c-s_*s_)*hrt;Ux,Uy,Vx,Vy=hxy,hyy,-hxx,-hxy;N=np.zeros((8,len(th),NT));hx,hy=c+0*U,s_+0*U
        N[7]+=-hy;N[3]+=-U*hy;N[4]+=-V*hy;N[1]+=Ux*hy;N[0]+=-Vx*hy;N[6]+=-hx;N[2]+=-U*hx;N[3]+=-V*hx;N[1]+=-Uy*hx;N[0]+=Vy*hx
        c,s_=c[:,0],s_[:,0];Tm=np.zeros((8,8,len(th)));Tm[0,0],Tm[0,1],Tm[1,0],Tm[1,1]=c,-s_,s_,c;Tm[6,6],Tm[6,7],Tm[7,6],Tm[7,7]=c,-s_,s_,c;Tm[5,5]=1;Tm[2,2],Tm[2,3],Tm[2,4]=c*c,-2*c*s_,s_*s_;Tm[4,2],Tm[4,3],Tm[4,4]=s_*s_,2*c*s_,c*c;Tm[3,2],Tm[3,3],Tm[3,4]=c*s_,c*c-s_*s_,-c*s_;N=np.einsum('ais,ast->ist',Tm,N)
        al=np.zeros((NT,(PD+1)*nx,H));ar=al.copy();bt=al.copy();om=al.copy()
        for par in (0,1):
            f=F[par];wt=w[:,None];a0=(f[5]*wt).sum(0);a1=((ur*wt).T@f[0]+(ut*wt).T@f[1])/np.pi;a0/=np.pi;r0=(f[6]*wt).sum(0)/np.pi;r1=((ur*wt).T@f[2]+(urr*wt).T@f[0]+(ut*wt).T@f[3]+(utr*wt).T@f[1])/np.pi
            n0=2*sum((N[i]*wt).T@f[i] for i in range(5));n1=2*sum((N[i]*wt).T@f[i] for i in (5,6,7));o0=-2*((f[2]+f[4])*wt).sum(0)
            for a in range(H):
                if hk[a]%2!=par: continue
                al[:,:,a]=T1[a][:,None]*a0+T0[a][:,None]*a1;ar[:,:,a]=T1[a][:,None]*r0+T0[a][:,None]*r1;bt[:,:,a]=T0[a][:,None]*n0+T1[a][:,None]*n1;om[:,:,a]=T0[a][:,None]*o0
        al=.5*(al-np.roll(al,NT//2,0));ar=.5*(ar-np.roll(ar,NT//2,0));ww=G.wr[l]*r*r/NT;R=lambda x:x.reshape(NT,-1);A_+=[ww*R(er*bt-nu*(err+er/r)*om),-ww*nu*er*R(om)];B_+=[R(al),R(ar)]
    return np.concatenate(A_).T@np.concatenate(B_)
FIRST=[]
def eliminate(store=False,report=True):
    """block elimination line by line; returns per-line negative counts, smallest scaled pivots, line numbers, factors"""
    W=(PD+1)*nb;S=np.zeros((W,W));neg,mn,pos,fac=[],[],[],[];t0=time.time();CHK=4;NL=G.NR
    for e0 in range(0,ne,CHK):
        e1=min(ne,e0+CHK);E=element(e0,e1)
        for e in range(e0,e1):
            I=np.concatenate([(ix[:,None]*W+ix[None]).ravel()[np.outer(ix>=0,ix>=0).ravel()] for ix in CI]);Vv=np.concatenate([E[e-e0,n].ravel()[np.outer(ix>=0,ix>=0).ravel()] for n,ix in enumerate(CI)]);S+=np.bincount(I,Vv,W*W).reshape(W,W)
            if MEAN: Mb=meanblock(e);S+=.5*(Mb+Mb.T)
            for q in range(1 if e<ne-1 else PD+1):
                l=e+q
                if l<2: FIRST.append((l,S[:nb].copy()))
                if 2<=l<NL-2:                                       # zero data at both ends
                    P=.5*(S[:nb,:nb]+S[:nb,:nb].T);d=1/np.sqrt(abs(np.diag(P)));lam,V=np.linalg.eigh(P*d[:,None]*d);neg.append(int((lam<0).sum()));mn.append(abs(lam).min());pos.append(l);Z=V.T@(S[:nb,nb:]*d[:,None]);S[nb:,nb:]-=Z.T@(Z/lam[:,None])
                    if store: fac.append((l,(d[:,None]*V).astype(np.float32),lam.astype(np.float32),S[:nb,nb:].astype(np.float32)))
                S[:-nb,:-nb]=S[nb:,nb:].copy();S[-nb:]=0;S[:,-nb:]=0
        if report and e0%60==0: log('  r=%.1f  negative so far %d  (%.0fs)'%(rk[e1],sum(neg),time.time()-t0))
    return np.array(neg),np.array(mn),np.array(pos),fac,time.time()-t0
def solve(fac,b):
    b=b.reshape(G.NR,nb).astype(np.float32).copy();x=np.zeros((G.NR+PD,nb),np.float32);b=np.concatenate([b,np.zeros((PD,nb),np.float32)]);y=[]
    for l,V,lam,O in fac: t=V@((V.T@b[l])/lam);y.append(t);b[l+1:l+PD+1]-=(O.T@t).reshape(PD,nb)
    for (l,V,lam,O),t in zip(fac[::-1],y[::-1]): x[l]=t-V@((V.T@(O@x[l+1:l+PD+1].ravel()))/lam)
    return x[:G.NR].astype(float)
def vmats():
    from outres2 import lowmats
    return [lowmats(G,pr,[pr]) for pr in ((0,1) if KH else (0,))]
def vapply(VM,x):
    """V = nu int om om (both half planes; time functions orthonormal)"""
    from scipy.linalg.blas import dsbmv
    x=x.reshape(G.NR,nx,H);o=np.zeros_like(x)
    for a in range(H): kl,K_,M_=VM[hk[a]%2];o[:,:,a]=dsbmv(kl,2.,np.asfortranarray(K_),x[:,:,a].ravel(),lower=1).reshape(G.NR,nx)
    o[:2]=0;o[-2:]=0;return o
if __name__=='__main__':
    neg,mn,pos,fac,tt=eliminate(STORE);gr=np.array([G.t[i+1:i+PD+1].mean() for i in range(G.NR)]);rr=np.exp(gr[pos])
    log('KH %d nxi %d hs %g eta %g C0 %g DEL %g RM %g : NEGATIVE DIRECTIONS %d ; smallest scaled pivot %.3f ; by radius '%(KH,nxi,hs,eta,C0,DEL,RM,neg.sum(),mn.min())+' '.join('%g-%g:%d'%(a,b,neg[(rr>=a)&(rr<b)].sum()) for a,b in ((1,3),(3,10),(10,20),(20,48),(48,80),(80,150),(150,300),(300,600)))+'  (%.0fs)'%tt)
    if STORE:                                                       # eta = shift below the spectrum: Lanczos for the lowest eigenvalues lam of Q z = lam V z
        assert neg.sum()==0,'shift not below the spectrum';TAG,LMAX,NS=sys.argv[5],float(sys.argv[6]),int(sys.argv[7]);VM=vmats();rng=np.random.default_rng(1);q=rng.normal(size=(G.NR,nx,H));q[:2]=0;q[-2:]=0;q=solve(fac,vapply(VM,q)).reshape(q.shape);Vq=vapply(VM,q);n_=np.sqrt((q*Vq).sum());Qs=[(q/n_).astype(np.float32)];Vs=[(Vq/n_).astype(np.float32)];al,be=[],[];t0=time.time()
        for j in range(NS):
            w=solve(fac,Vs[-1].astype(float)).reshape(q.shape);al.append(float((w*Vs[-1]).sum()))
            for _ in range(2):
                c=np.array([float((v*w).sum()) for v in Vs]);w=w-np.tensordot(c,np.array(Qs) if len(Qs)<0 else 0,0) if False else w-sum(ci*qi for ci,qi in zip(c,Qs))
            Vw=vapply(VM,w);n_=np.sqrt((w*Vw).sum());be.append(n_);Qs.append((w/n_).astype(np.float32));Vs.append((Vw/n_).astype(np.float32))
            if j%20==19 or j==NS-1:
                th,Z=sl.eigh_tridiagonal(al,be[:-1]);lam=eta+1/th;res=abs(be[-1]*Z[-1])/th;I=[i for i in np.argsort(lam) if 0<th[i] and lam[i]<LMAX+.15];log('step %d: '%(j+1)+' '.join('%.2f(%.0e)'%(lam[i],res[i]) for i in I[:40])+' (%.0fs)'%(time.time()-t0))
        I=[i for i in I if lam[i]<LMAX];F=np.array([sum(Z[j,i]*Qs[j] for j in range(NS)) for i in I]);np.savez('/tmp/w908/gmodes_%s.npz'%TAG,lam=lam[I],res=res[I],c=F,rk=rk,nxi=nxi,PD=PD,KH=KH,c0=2.8,Om=Om,C0=C0,DEL=DEL)
        cen=[];sh=[]
        for f in F: e=(f*vapply(VM,f.astype(float)));cen.append(float((e.sum((1,2))*np.exp(gr)).sum()/e.sum()));h=e.sum((0,1));sh.append(int(np.argmax([h[hk==k].sum() for k in range(KH+1)])))
        log('modes below %.2f: %d'%(LMAX,len(I)));log('lam    '+' '.join('%.2f'%v for v in lam[I]));log('radius '+' '.join('%.0f'%v for v in cen));log('main k '+' '.join(map(str,sh)))
