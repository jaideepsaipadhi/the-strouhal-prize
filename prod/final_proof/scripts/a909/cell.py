"""909: a LOWER bound for condition (A) over ALL fields (not only splines), by Lemma H' (optimal cell bound).
 The form   Q(z) = <L* z, J z> - eta nu|grad z|^2 - C0 sum_{k!=0}|z_k|^2 - DEL eps|D_t z - S z|^2 ,   z = curl psi,  J z = curl(psi - eps D_t psi),
 is written per d rho d theta (rho = ln r) as u^T C(x) u with u = (psi_rr, psi_rt, psi_tt, psi_r, psi_t, psi) x time functions (harmonics |k| <= KH, everything coupled).
 On each cell the minimum over all u with prescribed polynomial moments is  m^T Gram(C~^{-1})^{-1} m ;  the moments are linear functions of data shared by neighbouring cells
 (interior moments of psi, edge moments of psi and its normal derivative, corner values).  The number of negative directions of the resulting finite form is an upper bound for that of Q.
 usage: cell.py KH s [hfac]          env: ETA DEL C0 RA RB HR HT EPS.. (see below)          env g6 + ORB, BASE"""
import os,sys,time;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,scipy.linalg as sl
from numpy.polynomial.legendre import leggauss,legvander
import flow
from flow import base,Om,KB
nu=.04;log=lambda *a:print(*a,flush=True);E_=lambda k,d:float(os.environ.get(k,d))
KPSI=E_('KPSI',1);ETA,DEL,C0=E_('ETA',.3),E_('DEL',.2),E_('C0',.002);NT=int(E_('NT',32))
E0,E1,EB,EK,Z0,ZL=[float(v) for v in os.environ.get('EPS','.08,.25,4,.5,.2,1.2').split(',')]
def eps(r,th):
    """eps = zeta(r) eps1(x,y), eps1 = E1 + E0 (x+q)/2, q = sqrt(x^2 + EB^2 + EK^2 y^2), zeta = 1-(1-Z0) exp(-((r-1)/ZL)^2)  ->  eps, eps_rho, eps_theta, r^2 Laplace eps.   About linear in x downstream, flat at the wall"""
    x,y=r*np.cos(th),r*np.sin(th);K2=EK**2;q=np.sqrt(x*x+EB**2+K2*y*y);e=E1+E0*(x+q)/2;ex=E0*(1+x/q)/2;ey=E0*K2*y/q/2;lap=E0/2*((1+K2)/q-(x*x+K2*K2*y*y)/q**3);g=(1-Z0)*np.exp(-((r-1)/ZL)**2);z=1-g;zr=g*2*(r-1)/ZL**2;zrr=g*(2/ZL**2-4*(r-1)**2/ZL**4)
    return z*e,r*zr*e+z*(ex*x+ey*y),z*(-ex*y+ey*x),r*r*(e*(zrr+zr/r)+2*zr*(ex*x+ey*y)/r+z*lap)
class Time:
    def __init__(s,KH):
        s.KH=KH;s.H=H=2*KH+1;tau=2*np.pi*np.arange(NT)/NT;s.ph=np.exp(1j*np.outer(np.arange(KB+1),tau))*np.r_[1.,2*np.ones(KB)][:,None];T0=np.ones((H,NT));T1=np.zeros((H,NT));hk=np.zeros(H,int)
        for k in range(1,KH+1): T0[2*k-1],T0[2*k]=2**.5*np.cos(k*tau),2**.5*np.sin(k*tau);T1[2*k-1],T1[2*k]=-Om*k*T0[2*k],Om*k*T0[2*k-1];hk[2*k-1]=hk[2*k]=k
        s.T=(T0,T1);s.hk=hk;s.TT=[[np.einsum('at,bt->abt',a,b).reshape(H*H,NT).T/NT for b in s.T] for a in s.T]
# extended fields: 0 psi_rr, 1 psi_rt, 2 psi_tt, 3 psi_r, 4 psi_t, 5 psi, 6 d_t psi_r, 7 d_t psi_t, 8 d_t psi     (r = rho, t = theta in the index names)
LOC=[0,1,2,3,4,5,3,4,5];TD=[0,0,0,0,0,0,1,1,1]
def cmat(TM,r,th,B):
    """C at points: r (n,), B (7,KB+1,n) complex -> (n, 6H, 6H) in ordering field*H + time"""
    n=len(r);H=TM.H;f=np.einsum('ikn,kt->int',B,TM.ph,optimize=True).real;pr,pt,hrr,hrt,htt,Wr,Wt=f;R=r[:,None];Ur,Ut=pt,-pr;Srr,Srt=hrt,.5*(htt-hrr);W=-hrr-htt;e,e1,et_,e2=[v[:,None] for v in eps(r,th)]
    q=np.zeros((9,9,n,NT));o=lambda v:v
    def L(**kw):
        N={'a':0,'b':1,'c':2,'p1':3,'p2':4,'psi':5,'p1t':6,'p2t':7,'psit':8};return {N[k]:v for k,v in kw.items()}
    def add(x,y,c):
        for i,a in x.items():
            for j,b in y.items(): v=.5*c*a*b;q[i,j]+=v;q[j,i]+=v
    H1,H2,H3=L(a=1.,p1=-1.),L(b=1.,p2=-1.),L(c=1.,p1=1.);w=nu/R**2
    add(H1,H1,(1-ETA)*w);add(H2,H2,2*(1-ETA)*w);add(H3,H3,(1-ETA)*w)
    Gr=L(p2t=1.,b=Ur/R,c=Ut/R,p2=-Ur/R-Srr,p1=Ut/R+Srt);Gt=L(p1t=-1.,a=-Ur/R,b=-Ut/R,p1=Ur/R-Srr,p2=Ut/R-Srt)
    add(Gr,Gr,e*(1-DEL));add(Gt,Gt,e*(1-DEL));add(L(p1=1.),L(p1=1.),-.25*e*W**2);add(L(p2=1.),L(p2=1.),-.25*e*W**2)
    add(L(p2=1.),L(p2=1.),Srr);add(L(p1=1.),L(p1=1.),-Srr);add(L(p1=1.),L(p2=1.),-2*Srt)
    ph=L(psit=1.,p1=Ur/R,p2=Ut/R);pht=L(p2t=1.,b=Ur/R,c=Ut/R,p2=-Ur/R-Srr,p1=Ut/R+Srt-.5*W);phr=L(p1t=1.,a=Ur/R,b=Ut/R,p1=Srr-Ur/R,p2=Srt+.5*W-Ut/R);Lam=L(a=1.,c=1.)
    add(ph,ph,-.5*e2);add(ph,L(p2=1.),-e1*W);add(ph,L(p1=1.),et_*W)
    add(Lam,L(a=2*e*Srr,p1=-4*e*Srr,c=-2*e*Srr,b=4*e*Srt,p2=-4*e*Srt),-w);add(Lam,L(p1=Wt*R,p2=-Wr*R),w*e*1.);add(Lam,phr,-2*w*e1);add(Lam,pht,-2*w*et_);add(Lam,ph,-w*e2);add(Lam,Lam,.5*w*(Ur*e1+Ut*et_)/R)
    C=np.zeros((n,6,H,6,H))
    for i in range(9):
        for j in range(9): C[:,LOC[i],:,LOC[j],:]+=(q[i,j]@TM.TT[TD[i]][TD[j]]).reshape(n,H,H)
    a=np.arange(1,H);C[:,3,a,3,a]-=C0;C[:,4,a,4,a]-=C0;return C.reshape(n,6*H,6*H)
class Leg:
    """orthonormal Legendre polynomials p_0..p_n on an interval of length h: end values ep, em; derivative matrix D (p_i' = sum D_il p_l)"""
    def __init__(s,n,h):
        i=np.arange(n+1);s.c=np.sqrt((2*i+1)/h);s.ep=s.c.copy();s.em=s.c*(-1.)**i;D=np.zeros((n+1,n+1))
        for a in range(n+1):
            for l in range(a-1,-1,-2): D[a,l]=2/h*np.sqrt((2*a+1)*(2*l+1))
        s.D=D;s.D2=D@D;s.n=n;s.h=h
    def at(s,x): return (legvander(x,s.n)*s.c).T              # x in [-1,1]
def sets(s): return [(s+3,s+1),(s+2,s+2),(s+1,s+3),(s+2,s+1),(s+1,s+2),(s+1,s+1)]             # numbers of (rho, theta) polynomials used for psi_rr, psi_rt, psi_tt, psi_r, psi_t, psi
def tmap(s,h1,h2):
    """projections of the six fields as linear functions of the data [I (s+1)^2 | A- D- A+ D+ (rho = const edges) | B- F- B+ F+ (theta = const) | c-- c-+ c+- c++ ]"""
    X,Y=Leg(s+2,h1),Leg(s+2,h2);m=s+1;nI=m*m;nd=nI+8*m+4;S=sets(s);I=lambda i,j:i*m+j;Am,Dm,Ap,Dp,Bm,Fm,Bp,Fp=[nI+q*m for q in range(8)];cc=nI+8*m;ex,ey=(X.em,X.ep),(Y.em,Y.ep);dx,dy=(X.D@X.em,X.D@X.ep),(Y.D@Y.em,Y.D@Y.ep);rows=[]
    T=np.zeros((S[0][0],S[0][1],nd))
    for i in range(S[0][0]):
        for j in range(S[0][1]):
            for sg,A,D,q in ((-1,Am,Dm,0),(1,Ap,Dp,1)): T[i,j,D+j]+=sg*ex[q][i];T[i,j,A+j]-=sg*dx[q][i]
            for l in range(min(i,m)): T[i,j,I(l,j)]+=X.D2[i,l]
    rows.append(T.reshape(-1,nd));T=np.zeros((S[1][0],S[1][1],nd))
    for i in range(S[1][0]):
        for j in range(S[1][1]):
            for p in (0,1):
                for q in (0,1): T[i,j,cc+2*p+q]+=(2*p-1)*(2*q-1)*ex[p][i]*ey[q][j]
            for p,A in ((0,Am),(1,Ap)): T[i,j,A:A+m]-=(2*p-1)*ex[p][i]*Y.D[j,:m]
            for q,Bb in ((0,Bm),(1,Bp)): T[i,j,Bb:Bb+m]-=(2*q-1)*ey[q][j]*X.D[i,:m]
            T[i,j,:nI]+=np.outer(X.D[i,:m],Y.D[j,:m]).ravel()
    rows.append(T.reshape(-1,nd));T=np.zeros((S[2][0],S[2][1],nd))
    for i in range(S[2][0]):
        for j in range(S[2][1]):
            for sg,Bb,F,q in ((-1,Bm,Fm,0),(1,Bp,Fp,1)): T[i,j,F+i]+=sg*ey[q][j];T[i,j,Bb+i]-=sg*dy[q][j]
            for l in range(min(j,m)): T[i,j,I(i,l)]+=Y.D2[j,l]
    rows.append(T.reshape(-1,nd));T=np.zeros((S[3][0],S[3][1],nd))
    for i in range(S[3][0]):
        for j in range(S[3][1]):
            T[i,j,Ap+j]+=ex[1][i];T[i,j,Am+j]-=ex[0][i]
            for l in range(min(i,m)): T[i,j,I(l,j)]-=X.D[i,l]
    rows.append(T.reshape(-1,nd));T=np.zeros((S[4][0],S[4][1],nd))
    for i in range(S[4][0]):
        for j in range(S[4][1]):
            T[i,j,Bp+i]+=ey[1][j];T[i,j,Bm+i]-=ey[0][j]
            for l in range(min(j,m)): T[i,j,I(i,l)]-=Y.D[j,l]
    rows.append(T.reshape(-1,nd));T=np.zeros((m,m,nd))
    for i in range(m):
        for j in range(m): T[i,j,I(i,j)]=1
    rows.append(T.reshape(-1,nd));return np.concatenate(rows)
gq=lambda q:1/(2*np.sqrt((q+1.)*(q+2.)))
class Cells:
    def __init__(s,KH,sd,ng=None): s.TM=Time(KH);s.H=s.TM.H;s.s=sd;s.ng=ng or sd+4;s.gx,s.gw=leggauss(s.ng);s.sets=sets(sd);s.nv=[a*b for a,b in s.sets];s.off=np.r_[0,np.cumsum(s.nv)];s.nd=(sd+1)**2+8*(sd+1)+4;s.mineig=1e9;s.where=None;s.interior_neg=0;s.caps=[]
    def strip(s,ra,rb,th):
        """all cells of the strip ra<r<rb with angular knots th: list of condensed matrices (data without the interior moments; ordering data*H+time)"""
        H=s.H;sd=s.s;ng=s.ng;x0,x1=np.log(ra),np.log(rb);h1=x1-x0;r=np.exp(x0+h1*(s.gx+1)/2);nc=len(th)-1;tq=np.concatenate([th[n]+(th[n+1]-th[n])*(s.gx+1)/2 for n in range(nc)]);B=base(r,tq);X=Leg(sd+2,h1);Vx=X.at(s.gx)*np.sqrt(s.gw*h1/2);out=[]
        for n in range(nc):
            h2=th[n+1]-th[n];Y=Leg(sd+2,h2);Vy=Y.at(s.gx)*np.sqrt(s.gw*h2/2);b=B[:,:,:,n*ng:(n+1)*ng].reshape(7,KB+1,-1);rr=np.repeat(r,ng);tt=np.tile(tq[n*ng:(n+1)*ng],ng);C=cmat(s.TM,rr,tt,b).reshape(-1,6,H,6,H);rc=np.sqrt(ra*rb)
            # penalties Theta (one number per field and time function): p1' and p2' (lower-order fields) are paid by the second derivatives, psi' by p
            dg=np.arange(H);g1,g0=gq(sd+1)**2,gq(sd)**2;cap=nu*(1-ETA)/rb**2/max(g1*h1*h1,g1*h2*h2,g0*(h1*h1+h2*h2)/2);sm=max(-np.linalg.eigvalsh(C[:,3:5,:,3:5].reshape(-1,2*H,2*H))[:,0].min(),1e-6);th_=min(max(np.sqrt(sm*cap),1.3*sm,.25*cap),.75*cap);Th=np.full(H,th_);ev_=eps(rr,tt);Wm=np.abs(np.einsum('kn,kt->nt',b[2]+b[4],s.TM.ph).real).max(1);Tp=(3*.5*max(ev_[3].max(),0)+KPSI*(Wm**2*(ev_[1]**2+ev_[2]**2)).max()/th_+1e-3)*(Om*s.TM.hk)**2+1e-6;s.caps.append((sm/cap,ra,th[n]))
            Ct=C.copy();ii=lambda f:(slice(None),f,dg,f,dg)
            Ct[ii(3)]+=Th;Ct[ii(4)]+=Th;Ct[ii(0)]-=Th*g1*h1*h1;Ct[ii(1)]-=Th*g0*(h2*h2+h1*h1);Ct[ii(2)]-=Th*g1*h2*h2
            Ct[ii(5)]+=Tp;Ct[ii(3)]-=Tp*g0*h1*h1;Ct[ii(4)]-=Tp*g0*h2*h2
            Ct=Ct.reshape(-1,6*H,6*H);sc=1/np.sqrt(abs(np.einsum('nii->ni',Ct)));ev,Q=np.linalg.eigh(Ct*sc[:,:,None]*sc[:,None]);me=ev[:,0].min()
            if me<s.mineig: s.mineig=me;s.where=(ra,th[n],sm,cap,Th[0])
            if me<=0: s.bad=getattr(s,'bad',0)+1;ev=np.where(ev>1e-6,ev,1e-6)
            Q=Q*sc[:,:,None];Z=np.matmul(Q/ev[:,None],Q.transpose(0,2,1)).reshape(-1,6,H,6,H)
            V=[np.einsum('iq,jp->ijqp',Vx[:a],Vy[:c]).reshape(a*c,-1) for a,c in s.sets];N=s.off[-1];Gm=np.zeros((N,H,N,H))
            for f in range(6):
                for g in range(f,6):
                    P=(V[f][:,None]*V[g][None]).reshape(-1,ng*ng);blk=(P@Z[:,f,:,g].reshape(ng*ng,-1)).reshape(s.nv[f],s.nv[g],H,H).transpose(0,2,1,3);Gm[s.off[f]:s.off[f+1],:,s.off[g]:s.off[g+1]]=blk
                    if g>f: Gm[s.off[g]:s.off[g+1],:,s.off[f]:s.off[f+1]]=blk.transpose(2,3,0,1)
            Gm=Gm.reshape(N*H,N*H);d=1/np.sqrt(np.diag(Gm));Lc=np.linalg.cholesky(Gm*d[:,None]*d);T=tmap(sd,h1,h2);TH=(T[:,None,:,None]*np.eye(H)[None,:,None]).reshape(N*H,s.nd*H);Yy=sl.solve_triangular(Lc,TH*d[:,None],lower=True,check_finite=False);F=Yy.T@Yy
            # finite corrections, diagonal in the time index
            def sub(f,a,c): A,Cc=s.sets[f];return np.array([s.off[f]+i*Cc+j for i in range(a) for j in range(c)])
            m=sd+1
            def cor(ix,w):
                t=T[ix];M=t.T@t
                for a in range(H): F[a::H,a::H]+=w[a]*M
            cor(sub(3,sd+2,m),-Th);cor(sub(4,m,sd+2),-Th);cor(sub(0,m,m),Th*g1*h1*h1);cor(sub(1,sd+2,sd),Th*g0*h2*h2);cor(sub(1,sd,sd+2),Th*g0*h1*h1);cor(sub(2,m,m),Th*g1*h2*h2);cor(sub(5,m,m),-Tp);cor(sub(3,sd,m),Tp*g0*h1*h1);cor(sub(4,m,sd),Tp*g0*h2*h2)
            nI=m*m*H;F,neg=condense(F,nI);s.interior_neg+=neg;out.append(F)
        return out
def condense(F,n):
    """eliminate the first n unknowns; returns the Schur complement and the number of negative pivots"""
    F=.5*(F+F.T);d=1/np.sqrt(abs(np.diag(F)[:n]));A=F[:n,:n]*d[:,None]*d;Bk=F[:n,n:]*d[:,None]
    try: L=np.linalg.cholesky(A);Y=sl.solve_triangular(L,Bk,lower=True,check_finite=False);return F[n:,n:]-Y.T@Y,0
    except np.linalg.LinAlgError:
        ev,Q=np.linalg.eigh(A);Y=Q.T@Bk;return F[n:,n:]-Y.T@(Y/ev[:,None]),int((ev<0).sum())
def restrict(m,coarse,fine):
    """edge moments on a coarse interval from those on its parts: matrix (m, m*len(fine))"""
    a,b=coarse;h=b-a;o=np.zeros((m,m*len(fine)));x,w=leggauss(m+1);Lc=Leg(m-1,h)
    for q,(c,d) in enumerate(fine): t=c+(d-c)*(x+1)/2;P=Lc.at(2*(t-a)/h-1);p=Leg(m-1,d-c).at(x)*np.sqrt(1)*w*(d-c)/2;o[:,q*m:(q+1)*m]=P@p.T
    return o
def run(CE,rk,thg,swirl=False,outer='D',report=True):
    """rk: radial knots; thg[j]: angular knots of strip j (rk[j],rk[j+1]).  Neighbouring grids must be nested.  outer: 'D' (zero data at the last line) or 'N' (free)"""
    H=CE.H;m=CE.s+1;hk=CE.TM.hk;ns=len(rk)-1;t0=time.time();neg=[0]*ns;lines=[]
    for j in range(ns+1):
        g=[thg[q] for q in (j-1,j) if 0<=q<ns];lines.append(max(g,key=len))
    S=None;low=1e9
    for j in range(ns):
        th=thg[j];nc=len(th)-1;cells=CE.strip(rk[j],rk[j+1],th)
        LI,LO=lines[j],lines[j+1];nL=2*m*(len(LI)-1)+len(LI);nR=2*m*(len(LO)-1)+len(LO);nY=2*m*(nc+1);N=nY+nL+nR;K=np.zeros((N*H,N*H))
        def edge(line,off,a,b):
            """data (A,D) of a cell edge [a,b] from the data on a line: list of (columns, matrix) and corner columns"""
            i0=int(np.argmin(abs(line-a)));i1=int(np.argmin(abs(line-b)));nseg=len(line)-1;R=restrict(m,(a,b),[(line[q],line[q+1]) for q in range(i0,i1)]) if i1>i0+1 else np.eye(m);cA=np.concatenate([off+2*m*q+np.arange(m) for q in range(i0,i1)]);cD=cA+m;return R,cA,cD,off+2*m*nseg+i0,off+2*m*nseg+i1
        for n in range(nc):
            Ra,a0,d0,cmm,cmp_=edge(LI,nY,th[n],th[n+1]);Rb,a1,d1,cpm,cpp=edge(LO,nY+nL,th[n],th[n+1]);b0=2*m*n+np.arange(m);b1=2*m*(n+1)+np.arange(m)
            cols=np.concatenate([a0,d0,a1,d1,b0,b0+m,b1,b1+m,[cmm,cmp_,cpm,cpp]]);Tm=sl.block_diag(Ra,Ra,Rb,Rb,np.eye(4*m),np.eye(4));F=cells[n]
            if Tm.shape[0]!=Tm.shape[1]: F=np.einsum('ip,iajb,jq->paqb',Tm,F.reshape(Tm.shape[0],H,Tm.shape[0],H),Tm,optimize=True).reshape(Tm.shape[1]*H,-1)
            ix=(cols[:,None]*H+np.arange(H)).ravel();K[np.ix_(ix,ix)]+=F
        if S is not None: K[nY*H:(nY+nL)*H,nY*H:(nY+nL)*H]+=S
        keep=np.ones((N,H),bool);od=hk%2==1
        keep[np.arange(m)][:,~od]=False;keep[np.ix_(np.arange(m),~od)]=False;keep[np.ix_(2*m*nc+np.arange(m),~od)]=False;keep[np.ix_(m+np.arange(m),od)]=False;keep[np.ix_(2*m*nc+m+np.arange(m),od)]=False        # psi odd: psi=0 at theta=0,pi ; psi even: psi_t=0
        for off,line in ((nY,LI),(nY+nL,LO)): c0=off+2*m*(len(line)-1);keep[c0,~od]=False;keep[c0+len(line)-1,~od]=False
        fl=keep.ravel().copy();iL=np.arange(nY*H,(nY+nL)*H);iR=np.arange((nY+nL)*H,N*H);iY=np.arange(nY*H)
        if j==0:
            if swirl:                                              # psi = c(t) on the wall for odd harmonics
                ho=np.where(od)[0];P=np.zeros((nL*H,len(ho)))
                for q,a in enumerate(ho):
                    for n in range(len(LI)-1): P[(2*m*n)*H+a,q]=np.sqrt(LI[n+1]-LI[n])
                    for n in range(len(LI)): P[(2*m*(len(LI)-1)+n)*H+a,q]=1
            else: P=np.zeros((nL*H,0))
            KL=P
        else: KL=np.eye(nL*H)[:,fl[iL]]
        yk=iY[fl[iY]];rkp=iR[fl[iR]];A=np.concatenate([yk,rkp]);M11=K[np.ix_(yk,yk)];kl=KL.shape[1];Kyl=K[np.ix_(yk,iL)]@KL if j==0 else K[np.ix_(yk,iL[fl[iL]])];Kll=KL.T@K[np.ix_(iL,iL)]@KL if j==0 else K[np.ix_(iL[fl[iL]],iL[fl[iL]])];Klr=KL.T@K[np.ix_(iL,rkp)] if j==0 else K[np.ix_(iL[fl[iL]],rkp)]
        ny=len(yk);F=np.block([[M11,Kyl,K[np.ix_(yk,rkp)]],[Kyl.T,Kll,Klr],[K[np.ix_(rkp,yk)],Klr.T,K[np.ix_(rkp,rkp)]]])
        last=j==ns-1
        if last and outer=='D': F=F[:ny+kl,:ny+kl]
        F,n1=condense(F,ny);nleft=kl if not last else F.shape[0];F,n2=condense(F,nleft);neg[j]=n1+n2
        if not last: S=np.zeros((nR*H,nR*H));S[np.ix_(rkp-(nY+nL)*H,rkp-(nY+nL)*H)]=F
        if report and (j%8==7 or last): log('  r=%.2f  negative so far %d  (cells: smallest eigenvalue of C~ %.3g at r=%.2f th=%.2f, strain %.3f, cap %.3g, Theta %.3g ; bad cells %d ; negative interior %d)  %.0fs'%(rk[j+1],sum(neg),CE.mineig,*CE.where,getattr(CE,'bad',0),CE.interior_neg,time.time()-t0))
    return neg
TX=[1,1.25,1.6,2,3,5,10,20,48,100,200,400,600,1500];TY=[float(v) for v in os.environ.get('HR','.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,4,5,6,8').split(',')];TT_=[float(v) for v in os.environ.get('HT','.45,.5,.6,.75,1.,1.3,1.6,2.0,2.4,3,3.5,4.5,5,7').split(',')]
def radial(ra,rb,hf):
    r=[ra]
    while r[-1]<rb: r.append(r[-1]+hf*np.interp(r[-1],TX,TY))
    r=np.array(r);n=len(r)-1;t=np.log(r/ra)*np.log(rb/ra)/np.log(r[-1]/ra);return ra*np.exp(t)
def angular(rk,hf):
    """nested angular grids: bisected in the wake (|y| < YW) where r dtheta exceeds the table, elsewhere allowed to be larger"""
    out=[];g=np.array([float(v) for v in os.environ.get('TH0','0,.35,.7,1.05,1.4,1.8,2.2,2.65,3.14159265358979').split(',')]);g[-1]=np.pi;YW=E_('YW',4.)
    for j in range(len(rk)-1):
        r=.5*(rk[j]+rk[j+1]);ht=hf*np.interp(r,TX,TT_)
        while True:
            y=r*np.sin(np.minimum(g[:-1],np.pi/2));h=r*np.diff(g);lim=ht*np.maximum(1,(y/YW)**1.0) if r>4 else np.full(len(h),ht*1.0);b=h>1.35*lim
            if not b.any(): break
            g=np.sort(np.r_[g,.5*(g[1:]+g[:-1])[b]])
        out.append(g.copy())
    return out
if __name__=='__main__':
    KH,sd=int(sys.argv[1]),int(sys.argv[2]);hf=float(sys.argv[3]) if len(sys.argv)>3 else 1.;RA,RB=E_('RA',1),E_('RB',48);rk=radial(RA,RB,hf);thg=angular(rk,hf);CE=Cells(KH,sd);log('KH %d (H=%d), degree s=%d, strips %d, cells %d, cells per strip %s'%(KH,CE.H,sd,len(rk)-1,sum(len(t)-1 for t in thg),' '.join(str(len(t)-1) for t in thg)))
    t=time.time();neg=run(CE,rk,thg,swirl=bool(int(os.environ.get('SWIRL','0'))),outer=os.environ.get('OUTER','D'));log('eta %g DEL %g C0 %g on %g<r<%g: AT MOST %d negative directions ; by strip %s ; smallest eigenvalue of C~ %.3g ; bad cells %d ; negative interior %d  (%.0fs)'%(ETA,DEL,C0,RA,RB,sum(neg)+CE.interior_neg,' '.join(map(str,neg)),CE.mineig,getattr(CE,'bad',0),CE.interior_neg,time.time()-t));c=sorted(CE.caps)[::-1];log('largest lower-order coefficient / cap (must stay below 1): '+' '.join('%.2f(r=%.1f,th=%.2f)'%v for v in c[:6]))
