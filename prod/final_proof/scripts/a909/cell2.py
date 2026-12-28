"""909: a LOWER bound for condition (A) over ALL fields (not only splines), by Lemma H' (optimal cell bound).
 The form Q of form.py is u^T C(x) u per d rho d theta (rho = ln r), u = (psi_rr, psi_rt, psi_tt, psi_r, psi_t, psi) x time functions.
 1. At every point the harmonics |k| > K1(r) are eliminated (their diagonal block is positive there, no mesh is needed for them).
 2. On each cell the minimum over all u with prescribed polynomial moments is  m^T Gram(C~^{-1})^{-1} m ;  the moments are linear functions of data shared by neighbouring cells
    (interior moments of psi, edge moments of psi and of its normal derivative, corner values).
 The number of negative directions of the resulting finite form is an upper bound for that of Q.
 usage: cell2.py s [hfac]          env: RA RB OUTER SWIRL ; K1 = "r:K,..." ; KM = "r:K,..." ; HR HT TH0 YW (mesh) ; the parameters of form.py ;   env g6 + ORB, BASE"""
import os,sys,time;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,scipy.linalg as sl
from numpy.polynomial.legendre import leggauss,legvander
import form
import tailk
from form import base,Om,KB,eps,eps2,cform,Modes,ETA,DEL,C0,GAM,AL,RAL
nu=.04;log=lambda *a:print(*a,flush=True);E_=lambda k,d:float(os.environ.get(k,d))
KPSI=E_('KPSI',1);TAILK=int(E_('TAILK',1));ONLY=int(os.environ['ONLY']) if os.environ.get('ONLY') else None;QF=int(E_('QF',2))
def epst(r,th): a=eps(r,th);return tuple(u+v for u,v in zip(a,eps2(r,th))) if AL else a                       # total weight seen by the steady harmonic
def prof(name,d):
    v=[p.split(':') for p in os.environ.get(name,d).split(',')];x=[(float(a),int(c)) for a,c in v]
    return lambda r: next((c for a,c in x if r<a),x[-1][1])
K1F=prof('K1','1.1:21,1.3:20,1.5:14,1.9:12,2.3:11,2.8:10,3.4:9,5:8,9:7,14:6,1e9:5');KMF=prof('KM','1.1:28,1.3:26,1.7:20,2.3:18,2.8:17,5.5:16,13:14,1e9:12')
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
    def __init__(s,sd,ng=None): s.md={};s.s=sd;s.hmin=1e9;s.hw=None;s.ng=ng or sd+4;s.gx,s.gw=leggauss(s.ng);s.sets=sets(sd);s.nv=[a*b for a,b in s.sets];s.off=np.r_[0,np.cumsum(s.nv)];s.nd=(sd+1)**2+8*(sd+1)+4;s.fun=None;s.nf=0;s.mineig=1e9;s.where=None;s.interior_neg=0;s.caps=[];s.fix=None;s.pen={};s.tmin=1e9;s.tw=(0,0);s.n0=0
    def strip(s,ra,rb,th,K1n=99):
        """all cells of the strip ra<r<rb with angular knots th: list of condensed matrices (data without the interior moments; ordering data*H+time)"""
        sd=s.s;ng=s.ng;K1=K1F(ra);KM=KMF(ra)
        if ONLY is not None: K1=KM=max(ONLY,1)
        m_=s.md.setdefault(KM,Modes(KM));H=2*K1+1;hk=m_.k[:H];s.H=H;x0,x1=np.log(ra),np.log(rb);h1=x1-x0;r=np.exp(x0+h1*(s.gx+1)/2);nc=len(th)-1;tq=np.concatenate([th[n]+(th[n+1]-th[n])*(s.gx+1)/2 for n in range(nc)]);B=base(r,tq);X=Leg(sd+2,h1);Vx=X.at(s.gx)*np.sqrt(s.gw*h1/2);out=[]
        for n in range(nc):
            h2=th[n+1]-th[n];Y=Leg(sd+2,h2);Vy=Y.at(s.gx)*np.sqrt(s.gw*h2/2);b=B[:,:,:,n*ng:(n+1)*ng].reshape(7,KB+1,-1);rr=np.repeat(r,ng);tt=np.tile(tq[n*ng:(n+1)*ng],ng);C,PM=s.low(m_,H if ONLY is None else m_.N,rr,tt,b,(ra,th[n]))
            if ONLY is not None: ik=np.where(m_.k==ONLY)[0];C=C[:,:,ik][:,:,:,:,ik];PM=[q[:,ik][:,:,:,ik] for q in PM];hk=m_.k[ik];H=s.H=len(ik)
            # penalties Theta (one number per field and time function): p1' and p2' (lower-order fields) are paid by the second derivatives, psi' by p
            dg=np.arange(H);g1,g0=gq(sd+1)**2,gq(sd)**2;cap=nu*(1-ETA)/rb**2/max(g1*h1*h1,g1*h2*h2,g0*(h1*h1+h2*h2)/2);pmin=lambda C:max(-np.linalg.eigvalsh(C[:,3:5,:,3:5].reshape(-1,2*H,2*H))[:,0].min(),1e-3*cap);thf=lambda sm:min(max(np.sqrt(sm*cap),1.3*sm,.25*cap),.75*cap);th_=thf(pmin(C));ev_=epst(rr,tt);Wm=np.abs(np.einsum('kn,kt->nt',b[2]+b[4],m_.ph).real).max(1);gf=gq(QF)**2;xf=.5*max(ev_[3].max(),0)+KPSI*(Wm**2*(ev_[1]**2+ev_[2]**2)).max()/max(th_,1e-30);hm=max(h1*h1,h2*h2);Tp=np.full(H,1e-3*cap/(g0*hm));cf=ev_[0].min()*(1-DEL)/(gf*hm);Tf=min(3*xf+.02*cf,.25*cf) if abs(np.array(ev_[1:])).max()>0 else 0.;kx=(round(ra,9),round(th[n],9));Tf=s.fix[kx][0] if s.fix else Tf;PM=[q.reshape(len(rr),H,6*H) for q in PM];Pf=np.matmul(PM[0].transpose(0,2,1),PM[0]);Pg=h1*h1*np.matmul(PM[1].transpose(0,2,1),PM[1])+h2*h2*np.matmul(PM[2].transpose(0,2,1),PM[2]);C=(C.reshape(-1,6*H,6*H)+Tf*(Pf-gf*Pg)).reshape(-1,6,H,6,H);sm=pmin(C);th_=thf(sm);Th=np.full(H,th_)*(hk<=K1n);s.fcap=max(getattr(s,'fcap',(0,)),(xf/cf,ra,th[n]));s.caps.append((sm/cap,ra,th[n]))
            ii=lambda f:(slice(None),f,dg,f,dg)
            def penal(C,T1,T2,Tp):
                """C~ : penalties T1 (psi_r), T2 (psi_t), Tp (psi) added, their price taken from the higher derivatives"""
                Ct=C.copy();Ct[ii(3)]+=T1-Tp*g0*h1*h1;Ct[ii(4)]+=T2-Tp*g0*h2*h2;Ct[ii(0)]-=T1*g1*h1*h1;Ct[ii(1)]-=T1*g0*h2*h2+T2*g0*h1*h1;Ct[ii(2)]-=T2*g1*h2*h2;Ct[ii(5)]+=Tp;return Ct
            T1,T2=Th,Th
            if ONLY is not None or (AL and rb>RAL*1.0001):                                                              # far out: search the two penalties (cells may be strongly anisotropic), on a part of the points
                Ca=C;C=C[::1 if H==1 else 5]
                cd=np.einsum('nfafa->nfa',C)[:,:3].min((0,2));sp=np.full(6,sm);sp[:3]=cd;sp[5]=np.einsum('nfafa->nfa',C)[:,5].max()+Tp[0];best=-9e9
                m1,m2=min(cd[0]/(g1*h1*h1),cd[1]/(g0*h2*h2)),min(cd[2]/(g1*h2*h2),cd[1]/(g0*h1*h1))
                un=nu*(1-ETA)/rb**2;L1=[0]+[c*un/(g1*h1*h1+g0*h2*h2) for c in (.1,.2,.35,.5,.7,.9)]+[c*m1 for c in (.02,.05,.1,.2,.35,.5,.7)];L2=[0]+[c*un/(g1*h2*h2+g0*h1*h1) for c in (.1,.2,.35,.5,.7,.9)]+[c*m2 for c in (.02,.05,.1,.2,.35,.5,.7)];prs=[(u,v) for u in L1 for v in L2 if u*g0*h2*h2+v*g0*h1*h1<.9*cd[1]]
                dq=np.repeat([un]*3+[max(sm,.05*cap)]*2+[Tp[0]],H)                                            # objective: largest t with C~ >= t diag(dq)  (computed from the inverse, so that the large size of eps does no harm)
                for u,v in prs:
                    Pn=penal(C,np.full(H,u),np.full(H,v),Tp).reshape(-1,6*H,6*H);sp_=1/np.sqrt(abs(np.einsum('nii->ni',Pn)));ev,Q=np.linalg.eigh(Pn*sp_[:,:,None]*sp_[:,None]);q=ev[:,0].min()
                    if q>0: Q=Q*(sp_*np.sqrt(dq))[:,:,None]/np.sqrt(ev)[:,None];q=1/np.linalg.norm(Q,2,(1,2)).max()**2
                    if q>best: best=q;T1,T2=np.full(H,u),np.full(H,v)
                C=Ca
            if s.fix: _,T1,T2,Tp=s.fix[kx]
            s.pen[kx]=(Tf,T1,T2,Tp)                                                               # penalties used (fix: penalties prescribed from outside)
            Ct=penal(C,T1,T2,Tp)
            Ct=Ct.reshape(-1,6*H,6*H);sc=1/np.sqrt(abs(np.einsum('nii->ni',Ct)));ev,Q=np.linalg.eigh(Ct*sc[:,:,None]*sc[:,None]);me=ev[:,0].min()
            if me<s.mineig: s.mineig=me;s.where=(ra,th[n],sm,cap,Th[0])
            if me<=0: s.bad=getattr(s,'bad',0)+1;s.bl=getattr(s,'bl',[])+[(ra,th[n],h2,me,sm,cap)];ev=np.where(ev>1e-6,ev,1e-6)
            Q=Q*sc[:,:,None];Z=np.matmul(Q/ev[:,None],Q.transpose(0,2,1)).reshape(-1,6,H,6,H)
            V=[np.einsum('iq,jp->ijqp',Vx[:a],Vy[:c]).reshape(a*c,-1) for a,c in s.sets];N=s.off[-1];Gm=np.zeros((N,H,N,H))
            for f in range(6):
                for g in range(f,6):
                    P=(V[f][:,None]*V[g][None]).reshape(-1,ng*ng);blk=(P@Z[:,f,:,g].reshape(ng*ng,-1)).reshape(s.nv[f],s.nv[g],H,H).transpose(0,2,1,3);Gm[s.off[f]:s.off[f+1],:,s.off[g]:s.off[g+1]]=blk
                    if g>f: Gm[s.off[g]:s.off[g+1],:,s.off[f]:s.off[f+1]]=blk.transpose(2,3,0,1)
            Gm=Gm.reshape(N*H,N*H);d=1/np.sqrt(np.diag(Gm));Lc=np.linalg.cholesky(Gm*d[:,None]*d);T=tmap(sd,h1,h2);TH=(T[:,None,:,None]*np.eye(H)[None,:,None]).reshape(N*H,s.nd*H);Yy=sl.solve_triangular(Lc,TH*d[:,None],lower=True,check_finite=False);F=Yy.T@Yy
            # price of the phi-penalty: - Tf |moments of phi|^2 ;  moments of phi = moments of (U_r psi_r + U_t psi_t)/r (free, conditional mean B m and covariance Sg given the data) + those of d_t psi (data)
            Dp=PM[0].reshape(-1,H,6,H)[0,:,5].copy();Q0=PM[0].reshape(-1,H,6,H).copy();Q0[:,:,5]=0;Q0=Q0.reshape(-1,H,6*H);nf=(QF+1)**2;Vf=np.einsum('iq,jp->ijqp',Vx[:QF+1],Vy[:QF+1]).reshape(nf,-1);ZP=np.matmul(Z.reshape(-1,6*H,6*H),Q0.transpose(0,2,1));ZF=np.matmul(Q0,ZP).reshape(-1,H*H);Gf=((Vf[:,None]*Vf[None]).reshape(-1,ng*ng)@ZF).reshape(nf,nf,H,H).transpose(0,2,1,3).reshape(nf*H,-1);ZP=ZP.reshape(-1,6,H,H);Gx=np.concatenate([((V[f][:,None]*Vf[None]).reshape(-1,ng*ng)@ZP[:,f].reshape(ng*ng,-1)).reshape(s.nv[f],nf,H,H).transpose(0,2,1,3).reshape(s.nv[f]*H,-1) for f in range(6)])
            Yf=sl.solve_triangular(Lc,Gx*d[:,None],lower=True,check_finite=False);Sg=Gf-Yf.T@Yf;T5=TH.reshape(N,H,-1)[s.off[5]:]
            if s.fun is not None:                                                            # linear functionals  int F_i . u  carried along as a border
                qw=np.outer(np.sqrt(s.gw*h1/2),np.sqrt(s.gw*h2/2)).ravel();Fu=s.fun(rr,tt,H);ZFu=np.matmul(Z.reshape(-1,6*H,6*H),Fu);Nff=np.einsum('g,gai,gaj->ij',qw**2,Fu,ZFu,optimize=True);ZF4=ZFu.reshape(-1,6,H*s.nf);GP=np.concatenate([((V[f]*qw)@ZF4[:,f]).reshape(s.nv[f]*H,s.nf) for f in range(6)]);GF=((Vf*qw)@np.matmul(Q0,ZFu).reshape(-1,H*s.nf)).reshape(nf*H,s.nf)
                Ys=sl.solve_triangular(Lc,GP*d[:,None],lower=True,check_finite=False);Yy=np.c_[Yy,Ys];F=Yy.T@Yy;F[-s.nf:,-s.nf:]-=Nff
            Wf=(Yf.T@Yy).reshape(nf,H,-1);nd_=TH.shape[1]
            for i_ in range(QF+1):
                for j_ in range(QF+1): Wf[i_*(QF+1)+j_][:,:nd_]+=Dp@T5[i_*(sd+1)+j_]
            Wf=Wf.reshape(nf*H,-1)
            if s.fun is not None: Wf[:,nd_:]-=GF
            Mf=np.eye(nf*H)-Tf*Sg;s.wood=min(getattr(s,'wood',1e9),np.linalg.eigvalsh(.5*(Mf+Mf.T))[0]);Yw=sl.solve_triangular(np.linalg.cholesky(.5*(Mf+Mf.T)),Wf,lower=True,check_finite=False);F-=Tf*Yw.T@Yw
            # finite corrections, diagonal in the time index
            def sub(f,a,c): A,Cc=s.sets[f];return np.array([s.off[f]+i*Cc+j for i in range(a) for j in range(c)])
            m=sd+1
            def cor(ix,w):
                t=T[ix];M=t.T@t
                for a in range(H): F[a:nd_:H,a:nd_:H]+=w[a]*M
            cor(sub(3,sd+2,m),-T1);cor(sub(4,m,sd+2),-T2);cor(sub(0,m,m),T1*g1*h1*h1);cor(sub(1,sd+2,sd),T1*g0*h2*h2);cor(sub(1,sd,sd+2),T2*g0*h1*h1);cor(sub(2,m,m),T2*g1*h2*h2);cor(sub(5,m,m),-Tp);cor(sub(3,sd,m),Tp*g0*h1*h1);cor(sub(4,m,sd),Tp*g0*h2*h2)
            nI=m*m*H;F,neg=condense(F,nI);s.interior_neg+=neg;out.append(F)
        return out
    def low(s,m_,H,rr,tt,b,wh):
        """form at the points, harmonics above K1 eliminated"""
        C,PM=cform(m_,rr,tt,b,maps=True);PM=[q[:,:H][:,:,:,:H] for q in PM];N=m_.N;n=len(rr);lo,hi=np.arange(H),np.arange(H,N)
        if TAILK and ONLY is None and m_.KM>0:                                            # (KM = 0: steady flow, steady harmonic only)   Lemma K: harmonics beyond KM, all at once
            p1,p2,dk=tailk.tail(tailk.maxima(b,m_.ph),m_.KM,rr);q=dk.min();top=np.where(m_.k>m_.KM-KB)[0]
            if q<s.tmin: s.tmin=q;s.tw=wh
            assert top.min()>=H,'KM must be at least K1+KB'
            for l in range(1,KB+1):
                top=np.where(m_.k>m_.KM-l)[0];a_=(p1[l-1]/rr**2)[:,None];b_=p2[l-1][:,None];ix=lambda f,g:(slice(None),f,top,g,top);C[ix(0,0)]-=a_;C[ix(2,2)]-=a_;C[ix(1,1)]-=2*a_;C[ix(3,3)]-=2*a_+b_;C[ix(4,4)]-=2*a_+b_
                for f,g,c in ((0,3,-1.),(2,3,1.),(1,4,-2.)): C[ix(f,g)]-=c*a_;C[ix(g,f)]-=c*a_
        if len(hi)==0: return C,PM
        A=C[:,:5][:,:,hi][:,:,:,:5][:,:,:,:,hi].reshape(n,5*len(hi),-1);Bh=C[:,:5][:,:,hi][:,:,:,:,lo].reshape(n,5*len(hi),-1);d=1/np.sqrt(abs(np.einsum('nii->ni',A)));A=A*d[:,:,None]*d[:,None]
        assert m_.tau[hi].max()==0 or abs(np.array(eps(rr,tt)[1:])).max()==0,'where eps is not constant, T must vanish on the harmonics that are eliminated (their psi enters)'
        try: L=np.linalg.cholesky(A)
        except np.linalg.LinAlgError: s.badh=getattr(s,'badh',0)+1;s.badw=wh;A=A+np.eye(5*len(hi))*(1e-3-min(np.linalg.eigvalsh(A)[:,0].min(),0));L=np.linalg.cholesky(A)
        Y=np.linalg.solve(L,Bh*d[:,:,None]);q=(L[:,np.arange(5*len(hi)),np.arange(5*len(hi))]**2).min()
        if q<s.hmin: s.hmin=q;s.hw=wh
        return C[:,:,:H][:,:,:,:,:H]-np.matmul(Y.transpose(0,2,1),Y).reshape(n,6,H,6,H),PM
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
def refine(S,Hn,g0,g1,m,nb=0):
    """pass a form on the line data of grid g0 (last nb unknowns: border) to the finer grid g1"""
    if len(g0)==len(g1): return S
    nc=len(g0)-1;nf=len(g1)-1;nR=2*m*nc+nc+1;P=np.zeros((nR,2*m*nf+nf+1))
    for n in range(nc):
        i0=int(np.argmin(abs(g1-g0[n])));i1=int(np.argmin(abs(g1-g0[n+1])));R_=restrict(m,(g0[n],g0[n+1]),[(g1[q],g1[q+1]) for q in range(i0,i1)]);cA=np.concatenate([2*m*q+np.arange(m) for q in range(i0,i1)]);P[np.ix_(2*m*n+np.arange(m),cA)]=R_;P[np.ix_(2*m*n+m+np.arange(m),cA+m)]=R_;P[2*m*nc+n,2*m*nf+i0]=1;P[2*m*nc+n+1,2*m*nf+i1]=1
    P=sl.block_diag(np.kron(P,np.eye(Hn)),np.eye(nb));return P.T@S@P
def run(CE,rk,thg,swirl=False,outer='D',report=True,left='W',S0=None):
    """rk: radial knots; thg[j]: angular knots of strip j.  Neighbouring grids must be nested.  outer: 'D' (zero data at the last line), 'N' (free) or 'K' (keep the last line);  left: 'W' (wall) or 'N' (free).
    With functionals (CE.fun) their CE.nf multipliers are carried as a border; the border matrix is returned"""
    m=CE.s+1;ns=len(rk)-1;t0=time.time();neg=[0]*ns;lines=[];Hs=[2*K1F(rk[j])+1 if ONLY is None else (2 if ONLY else 1) for j in range(ns)];nB=CE.nf
    for j in range(ns+1): lines.append(max([thg[q] for q in (j-1,j) if 0<=q<ns],key=len))
    S=None
    if S0 is not None: S,g0,H0=S0;assert H0==Hs[0];lines[0]=max([g0,thg[0]],key=len);S=refine(S,H0,g0,lines[0],m,nB)
    for j in range(ns):
        th=thg[j];nc=len(th)-1;last=j==ns-1;LI,LO=lines[j],th;K,fl,(nY,nL,nR,H)=assemble(CE,rk[j],rk[j+1],th,LI,LO,K1F(rk[j+1]) if j<ns-1 and ONLY is None else 99);N=nY+nL+nR;hk=np.array([0]+[k for k in range(1,K1F(rk[j])+1) for _ in (0,1)]) if ONLY is None else np.full(H,ONLY);od=hk%2==1;iB=np.arange(N*H,N*H+nB)
        if S is not None: iq=np.r_[np.arange(nY*H,(nY+nL)*H),iB];K[np.ix_(iq,iq)]+=S
        if last and outer=='N' and os.environ.get('CORNER'):                                       # Lemma 5: the region r > R contributes at least c psi(R,t1)^2
            from tail9 import corner
            ic=int(abs(LO*np.sqrt(rk[-1])-E_('CORNER',10)).argmin());cc=corner(rk[-1],LO[ic]);q=((nY+nL)+2*m*nc+ic)*H;K[q,q]+=cc;log('tail term %.3g psi^2 at the corner theta = %.4g (theta sqrt(R) = %.3g)'%(cc,LO[ic],LO[ic]*np.sqrt(rk[-1])))
        iY=np.where(fl[:nY*H])[0];iL=nY*H+np.where(fl[nY*H:(nY+nL)*H])[0];iR=(nY+nL)*H+np.where(fl[(nY+nL)*H:])[0]
        if j==0 and left=='W':
            ho=np.where(od&(form.table('TAU',form.TAU0,64)[hk]>0))[0] if swirl else []           # psi = c(t) on the wall for odd harmonics.  Gauge: psi -> 0 at infinity where tau_k > 0 ;  where tau_k = 0 the form does not see constants and psi = 0 on the wall
            nl=len(ho);P=np.zeros((N*H+nB,nl))
            for q,a in enumerate(ho):
                for n in range(len(LI)-1): P[(nY+2*m*n)*H+a,q]=np.sqrt(LI[n+1]-LI[n])
                for n in range(len(LI)): P[(nY+2*m*(len(LI)-1)+n)*H+a,q]=1
            ix=np.r_[iY,iR,iB];F=K[np.ix_(ix,ix)]
            if nl: KP=K@P;q=len(iY);KQ=KP[ix];F=np.block([[F[:q,:q],KQ[:q],F[:q,q:]],[KQ[:q].T,P.T@KP,KQ[q:].T],[F[q:,:q],KQ[q:],F[q:,q:]]])
        else: ix=np.r_[iY,iL,iR,iB];F=K[np.ix_(ix,ix)];nl=len(iL)
        del K;nr=len(iR);n1=len(iY)+nl
        if last and outer=='D': o=np.r_[np.arange(n1),np.arange(n1+nr,n1+nr+nB)];F=F[np.ix_(o,o)];nr=0
        # harmonics that the next strip does not carry end freely on this line
        Hn=Hs[j+1] if not last else ((2*K1F(rk[j+1])+1 if ONLY is None else H) if outer=='K' else 0);ir=(iR-(nY+nL)*H) if nr else np.zeros(0,int);fr=(ir%H)>=Hn;zz=np.diag(F)[n1:n1+nr]==0;keep=~(fr&zz);o=np.r_[np.arange(n1),n1+np.where(fr&keep)[0],n1+np.where(~fr)[0],np.arange(n1+nr,n1+nr+nB)];F=F[np.ix_(o,o)];F,q1=condense(F,len(iY));F,q2=condense(F,nl+int((fr&keep).sum()));neg[j]=q1+q2
        if not last or outer=='K': iq=ir[~fr];d_,a_=iq//H,iq%H;S=np.zeros((nR*Hn+nB,)*2);u=np.r_[d_*Hn+a_,nR*Hn+np.arange(nB)];S[np.ix_(u,u)]=F
        else: S=F
        if not last: S=refine(S,Hn,th,lines[j+1],m,nB)                                        # pass to the finer grid of the next strip
        if report and nB and not last and j%8==7: bb=S[-nB:,-nB:];wb=np.linalg.eigvalsh(2*(bb+bb.T)-np.diag(2/CE.fun.beta));log('    zero data on r=%.4g: %d negative directions left with the functionals ; border eigenvalues next to 0: %s'%(rk[j+1],sum(neg)+CE.interior_neg+CE.n0+(wb<0).sum()-nB,' '.join('%.3g'%v for v in wb[np.argsort(abs(wb))[:3]])))
        if report and (j%8==7 or last): log('  r=%.2f  negative so far %d  (C~: smallest scaled eigenvalue %.3g at r=%.2f th=%.2f ; eliminated harmonics: smallest pivot %.3g at r=%.2f th=%.2f ; bad cells %d, bad elimination %d, negative interior %d)  %.0fs'%(rk[j+1],sum(neg),CE.mineig,*CE.where[:2],CE.hmin,*(CE.hw or (0,0)),getattr(CE,'bad',0),getattr(CE,'badh',0),CE.interior_neg,time.time()-t0))
    return (neg,(S,thg[-1],Hn)) if outer=='K' else (neg,S)
def assemble(CE,ra,rb,th,LI,LO,K1n=99):
    """matrix of one strip on [Y (theta-edges) | inner line data on grid LI | outer line data on grid LO], symmetry conditions as a mask"""
    m=CE.s+1;nc=len(th)-1;cells=CE.strip(ra,rb,th,K1n);H=CE.H;hk=np.array([0]+[k for k in range(1,K1F(ra)+1) for _ in (0,1)]) if ONLY is None else np.full(H,ONLY);od=hk%2==1;nL=2*m*(len(LI)-1)+len(LI);nR=2*m*(len(LO)-1)+len(LO);nY=2*m*(nc+1);N=nY+nL+nR;nB=CE.nf;K=np.zeros((N*H+nB,N*H+nB))
    def edge(line,off,a,b):
        i0=int(np.argmin(abs(line-a)));i1=int(np.argmin(abs(line-b)));nseg=len(line)-1;R=restrict(m,(a,b),[(line[q],line[q+1]) for q in range(i0,i1)]) if i1>i0+1 else np.eye(m);cA=np.concatenate([off+2*m*q+np.arange(m) for q in range(i0,i1)]);return R,cA,cA+m,off+2*m*nseg+i0,off+2*m*nseg+i1
    for n in range(nc):
        Ra,a0,d0,cmm,cmp_=edge(LI,nY,th[n],th[n+1]);Rb,a1,d1,cpm,cpp=edge(LO,nY+nL,th[n],th[n+1]);b0=2*m*n+np.arange(m);b1=2*m*(n+1)+np.arange(m)
        cols=np.concatenate([a0,d0,a1,d1,b0,b0+m,b1,b1+m,[cmm,cmp_,cpm,cpp]]);Tm=sl.block_diag(Ra,Ra,Rb,Rb,np.eye(4*m),np.eye(4));F=cells[n]
        if Tm.shape[0]!=Tm.shape[1]: Q_=sl.block_diag(np.kron(Tm,np.eye(H)),np.eye(nB));F=Q_.T@F@Q_
        ix=np.r_[(cols[:,None]*H+np.arange(H)).ravel(),N*H+np.arange(nB)];K[np.ix_(ix,ix)]+=F
    keep=np.ones((N,H),bool);keep[np.ix_(np.arange(m),~od)]=False;keep[np.ix_(2*m*nc+np.arange(m),~od)]=False;keep[np.ix_(m+np.arange(m),od)]=False;keep[np.ix_(2*m*nc+m+np.arange(m),od)]=False
    for off,line in ((nY,LI),(nY+nL,LO)): c0=off+2*m*(len(line)-1);keep[c0,~od]=False;keep[c0+len(line)-1,~od]=False
    return K,keep.ravel(),(nY,nL,nR,H)
def run_in(CE,rk,thg,outer='N',report=True):
    """eliminate from the outside inwards; returns (negative counts, S on the first line with grid thg[0])"""
    ns=len(rk)-1;neg=[0]*ns;t0=time.time();lines=[max([thg[q] for q in (j-1,j) if 0<=q<ns],key=len) for j in range(ns+1)];S=None
    for j in range(ns-1,-1,-1):
        K,fl,(nY,nL,nR,H)=assemble(CE,rk[j],rk[j+1],thg[j],lines[j],lines[j+1] if j<ns-1 else thg[j])
        if S is not None: K[(nY+nL)*H:,(nY+nL)*H:]+=S
        iY=np.where(fl[:nY*H])[0];iL=nY*H+np.where(fl[nY*H:(nY+nL)*H])[0];iR=(nY+nL)*H+np.where(fl[(nY+nL)*H:])[0]
        if j==ns-1 and outer=='D': iR=iR[:0]
        ix=np.r_[iY,iR,iL];F,q=condense(K[np.ix_(ix,ix)],len(iY)+len(iR));neg[j]=q;S=np.zeros((nL*H,nL*H));il=iL-nY*H;S[np.ix_(il,il)]=F
        if report and (j%12==0): log('  inwards to r=%.4g  negative so far %d  (C~: smallest scaled eigenvalue %.3g at r=%.2f th=%.2f ; bad cells %d, negative interior %d)  %.0fs'%(rk[j],sum(neg),CE.mineig,*CE.where[:2],getattr(CE,'bad',0),CE.interior_neg,time.time()-t0))
    return neg,(S,lines[0],H)
TX=[1,1.25,1.6,2,3,5,10,20,48,100,200,400,600,1500,3000,E_('TXL',1e9)];TY=[float(v) for v in os.environ.get('HR','.2,.25,.35,.45,.7,1.1,1.6,2.2,2.8,3.5,4,5,6,8,600,2e8').split(',')];TT_=[float(v) for v in os.environ.get('HT','.45,.5,.6,.75,1.,1.3,1.6,2.0,2.4,3,3.5,4.5,5,7,10,6000').split(',')]
def radial(ra,rb,hf):
    r=[ra]
    while r[-1]<rb: r.append(r[-1]+hf*np.interp(r[-1],TX,TY))
    r=np.array(r);n=len(r)-1;t=np.log(r/ra)*np.log(rb/ra)/np.log(r[-1]/ra);return ra*np.exp(t)
def PSIH(r):
    """env PSIH: a number, or a profile 'r1:v1,r2:v2' (v1 up to r1, ...)"""
    for a in os.environ.get('PSIH','.35').split(','):
        a=a.split(':')
        if len(a)==1 or r<=float(a[0]): return float(a[-1])
    return float(a[-1])
def angular(rk,hf,g0=None):
    """nested angular grids: bisected in the wake (|y| < YW) where r dtheta exceeds the table, elsewhere allowed to be larger ; far out all lengths grow like sqrt(r)"""
    out=[];g=np.array([float(v) for v in os.environ.get('TH0','0,.35,.7,1.05,1.4,1.8,2.2,2.65,3.14159265358979').split(',')]) if g0 is None else np.array(g0);g[-1]=np.pi
    for j in range(len(rk)-1):
        r=.5*(rk[j]+rk[j+1]);ht=hf*(np.interp(r,TX,TT_) if r<600 else 4.5*np.sqrt(r/600));YW=E_('YW',4.)*max(1,np.sqrt(r/400))
        while True:
            y=r*np.sin(np.minimum(g[:-1],np.pi/2));h=r*np.diff(g);lim=ht*np.maximum(1,(y/YW)**1.0) if r>4 else np.full(len(h),ht*1.0);e2=np.maximum(epst(np.full(len(h),r),g[:-1])[3],epst(np.full(len(h),r),g[1:])[3]);b=h>1.35*lim
            ee=np.min([epst(np.full(len(h),r),g[:-1]+c*np.diff(g))[0] for c in (0,.5,1)],0);b|=np.diff(g)>np.sqrt(PSIH(r)*48*2*ee/np.maximum(1.5*e2,1e-6))
            if not b.any(): break
            g=np.sort(np.r_[g,.5*(g[1:]+g[:-1])[b]])
        out.append(g.copy())
    return out
if __name__=='__main__':
    sd=int(sys.argv[1]);hf=float(sys.argv[2]) if len(sys.argv)>2 else 1.;RA,RB=E_('RA',1),E_('RB',48);rk=radial(RA,RB,hf);thg=angular(rk,hf);CE=Cells(sd);log('degree s=%d, strips %d, cells %d ; cells per strip %s ; harmonics %s'%(sd,len(rk)-1,sum(len(t)-1 for t in thg),' '.join(str(len(t)-1) for t in thg),' '.join(str(K1F(r)) for r in rk[:-1])))
    if os.environ.get('INWARD'):
        t=time.time();neg,(S,g,H)=run_in(CE,rk,thg,outer=os.environ.get('OUTER','N'));log('INWARD: harmonic %s, %g<r<%g, outer %s: %d negative directions before the line r=%g ; by strip %s ; bad cells %d ; negative interior %d ; S on the line: %d of %d eigenvalues negative  (%.0fs)'%(ONLY,RA,RB,os.environ.get('OUTER','N'),sum(neg)+CE.interior_neg,RA,' '.join(map(str,neg)),getattr(CE,'bad',0),CE.interior_neg,int((np.linalg.eigvalsh(S)<-1e-9*abs(S).max()).sum()),len(S),time.time()-t));np.savez(os.environ['SAVE'],S=S,th=g,H=H,neg=sum(neg)+CE.interior_neg,r=RA)
        for v in getattr(CE,'bl',[])[::max(1,len(getattr(CE,'bl',[]))//12)]: log('   bad cell r=%.4g th=%.4f h2=%.4f  eigenvalue %.2g  strain part %.2g cap %.2g'%v)
        sys.exit()
    t=time.time();sw=bool(int(os.environ.get('SWIRL','1')));OUT=os.environ.get('OUTER','D');SV=os.environ.get('SAVE');LD=os.environ.get('LOAD');n0=0;S0=None
    if LD: q=np.load(LD);assert abs(q['r']-RA)<1e-9*RA;S0=(q['S'],q['th'],int(q['H']));n0=int(q['neg'])
    FN=os.environ.get('FUN');bd=None
    if FN:
        from modefun import ModeFun
        c0,c1=[float(v) for v in os.environ.get('FCUT','200,290').split(',')]
        if os.environ.get('MODES9'): from flow9 import ModeFun9;MF=ModeFun9(os.environ['MODES9'].split(','),FN,E_('BREL',.45),E_('BMARG',.029));c0,c1=np.exp(MF.a),np.exp(MF.b)
        else: MF=ModeFun(FN,E_('LMAX',.05),E_('BMARG',.05),(c0,c1),E_('BREL',.1))
        CE.fun=MF;CE.nf=MF.n;bd=-np.diag(1/(2*MF.beta))*1.;log('functionals: %d (cut-off %g-%g)'%(MF.n,c0,c1))
    CE.n0=n0
    neg,S=run(CE,rk,thg,swirl=sw,outer='K' if SV else OUT,left='S' if LD else 'W' if RA<1.0001 else 'N',S0=S0)
    if SV: (S,g,Hn)=S;np.savez(SV,S=S,th=g,H=Hn,neg=n0+sum(neg)+CE.interior_neg,r=RB,nB=CE.nf,beta=MF.beta if FN else np.zeros(0))
    log('eta %g DEL %g C0 %g GAM %g swirl %d on %g<r<%g (%s): AT MOST %d negative directions ; by strip %s ; bad cells %d ; bad elimination %d ; negative interior %d  (%.0fs)'%(ETA,DEL,C0,GAM,sw,RA,RB,'open: Schur complement stored' if SV else 'outer '+OUT,n0+sum(neg)+CE.interior_neg,' '.join(map(str,neg)),getattr(CE,'bad',0),getattr(CE,'badh',0),CE.interior_neg,time.time()-t))
    if FN and not SV: np.savez(os.environ.get('FIN','/tmp/w909/final_border.npz'),S=S,beta=MF.beta,lam=MF.lam,neg=n0+sum(neg)+CE.interior_neg);w=np.linalg.eigvalsh(.5*(S+S.T)*4+bd*4);log('WITH THE %d FUNCTIONALS: %d negative directions left (pivots %d + border %d - %d) ; border eigenvalues next to 0: %s'%(CE.nf,n0+sum(neg)+CE.interior_neg+(w<0).sum()-CE.nf,n0+sum(neg)+CE.interior_neg,(w<0).sum(),CE.nf,' '.join('%.2g'%v for v in w[np.argsort(abs(w))[:5]])))
    if TAILK: log('harmonics beyond KM (Lemma K): smallest d_k / (gamma_k k Om) = %.3f at r=%.2f th=%.2f  (must be positive)'%(CE.tmin,*CE.tw))
    c=sorted(CE.caps)[::-1];log('phi-penalty: needed/cap at most %.2f (r=%.1f th=%.2f) ; smallest Woodbury eigenvalue %.2g'%(*CE.fcap,CE.wood));log('largest lower-order coefficient / cap (must stay below 1): '+' '.join('%.2f(r=%.1f,th=%.2f)'%v for v in c[:6]))
