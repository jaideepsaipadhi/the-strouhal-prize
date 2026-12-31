"""914: guaranteed upper bound for the residual of the orbit, harmonics k >= 1 with r < R_k (Lemma 1 of 913) ; stage 1 (rg.c): the residual at m x m Gauss nodes per cell with a proved bound of the error of the interpolant ; stage 2: two integrations.
   usage: rig9.py KLIST   env FILES = orbit files A,F,D,E,T   ENDS = 'k:r,...'   MESH = master knots (npy)   M (nodes, 16)   RMAX   SO"""
import sys,os,time,ctypes,numpy as np
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)));import geo914
from numpy import longdouble as LD
from scipy.linalg import solveh_banded
log=lambda *a:print(*a,flush=True);nu=.04;PD=11;KM=int(os.environ.get('KM','17'));ETA,C0=.3,.002;U=2.**-53
m=int(os.environ.get('M','16'));RH=[4.,6.,10.,16.,24.];s_,w_=np.polynomial.legendre.leggauss(m)
LDB=bool(int(os.environ.get('LDB','0')));REAL=LD if LDB else float;UR_=5.5e-20 if LDB else 1.2e-16;so=ctypes.CDLL(os.environ.get('SO','/tmp/w914/rgl.so' if LDB else '/tmp/w914/rg.so'));P_=ctypes.c_void_p;ptr=lambda a:a.ctypes.data_as(P_)
def basis(t,p,j,u0,u1,s):
    """values at u0+(u1-u0)(1+s)/2 of the B-splines of degree p that do not vanish on [t_j,t_j+1] ; only additions, multiplications and divisions of positive numbers"""
    u0,u1=u0.astype(LD),u1.astype(LD);t=t.astype(LD);s=s.astype(LD);h=((u1-u0)/2)[:,None];N=[np.ones((len(j),len(s)),LD)];lf=[None]+[(u0-t[j+1-i])[:,None]+h*(1+s) for i in range(1,p+1)];rt=[None]+[(t[j+i]-u1)[:,None]+h*(1-s) for i in range(1,p+1)]
    for d in range(1,p+1):
        sv=0
        for r in range(d): x=N[r]/(rt[r+1]+lf[d-r]);N[r]=sv+rt[r+1]*x;sv=lf[d-r]*x
        N.append(sv)
    return np.stack(N,2)
def two_sum(a,b): s=a+b;v=s-a;return s,(a-(s-v))+(b-v)
def two_prod(a,b):
    f=LD(2.)**32+1;p=a*b;x=f*a;ah=x-(x-a);al=a-ah;x=f*b;bh=x-(x-b);bl=b-bh;return p,((ah*bh-p)+ah*bl+al*bh)+al*bl
def diffc(c,t,p):
    """coefficients of the derivative (axis 0) ; c = (sum of two extended numbers hi, lo ; bound e of the accumulated error): the relative error of one step is below 2^-118"""
    hi,lo,e=c;w=(t[p+1:-1]-t[1:-p-1]).astype(LD).reshape((-1,)+(1,)*(hi.ndim-1));a,b=two_sum(hi[1:],-hi[:-1]);b=b+(lo[1:]-lo[:-1]);a,q=two_prod(a,LD(p));b=q+b*p;q1=a/w;x,y=two_prod(q1,w);q2=(((a-x)-y)+b)/w;h,l=two_sum(q1,q2);return h,l,(p*(e[1:]+e[:-1])/w+(p*(abs(hi[1:])+abs(hi[:-1]))/w)*LD(2.)**-118)*(1+1e-12)
ch=np.cos(np.pi*(np.arange(12)+.5)/12);TC=np.array([(2-(p==0))/12*np.cos(p*np.pi*(np.arange(12)+.5)/12) for p in range(12)])           # Chebyshev coefficients from the values at the points ch
def lag(xn,x):
    """matrix of the Lagrange polynomials of the nodes xn at the points x"""
    W=np.array([1/np.prod(xn[a]-np.delete(xn,a)) for a in range(len(xn))]);d=x[:,None]-xn[None];e=abs(d)<1e-15;d=np.where(e,1.,d);L=(W/d)/(W/d).sum(1)[:,None];b=e.any(1);L[b]=e[b];return L
class Orbit:
    def __init__(s,files,kn,ends,nxm=104):
        """kn: edges (ln r) of the radial cells used here"""
        s.kn=kn;s.NE=len(kn)-1;s.nxi=nxm;s.G=[];s.w=0.;s.R=np.full(KM+1,1.)
        for k,r in ends.items(): s.R[k]=r
        for f in files: g=s.group(f);s.G.append(g);s.w+=g['w']
        nx=nxm;tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD].astype(LD)/nx;e=np.arange(nx);x0=e.astype(LD)/nx;x1=(e+1).astype(LD)/nx
        s.xg=((e[:,None]+(1+s_.astype(LD))/2)/nx).ravel().astype(REAL);s.Om=None;wz_=dict(np.load(os.environ['WAKE']));s.q=wz_['q'];s.wk=geo914.Wk(wz_)
        # E = 1 - x: Taylor coefficients at the nodes, majorants
        s.ET=np.zeros((nx*m,5),REAL);s.ET[:,0]=1-s.xg;s.ET[:,1]=-1;s.ME=np.zeros((nx,2,len(RH),5));xm=(np.arange(nx)+.5)/nx
        for i,R in enumerate(RH): s.ME[:,0,i,0]=1-xm+.5001/nx;s.ME[:,1,i,0]=1-xm+.5001/nx*(R+1/R)/2;s.ME[:,:,i,1]=1
    def group(s,f):
        """tables of one file (or of a dictionary with the same entries)"""
        kn,nxm=s.kn,s.nxi;z=np.load(f) if isinstance(f,str) else f;assert int(z['PD'])==PD and float(z['rc'])==-1.;nx=int(z['nxi']);assert nxm%nx==0;t=np.r_[[np.log(z['rk'][0])]*PD,np.log(z['rk']),[np.log(z['rk'][-1])]*PD];c=z['c'][0];NR=c.shape[0];ks=np.log(z['rk'])
        j=np.searchsorted(ks,kn[:-1],side='right')-1;ok=(j<len(ks)-1);ok[ok]&=(kn[1:][ok]<=ks[j[ok]+1]);assert np.all(kn[:-1][ok]>=ks[j[ok]]);cp=[a for a in range(c.shape[2]) if abs(c[:,:,a]).max()>0]
        last=int(np.where(abs(c).max((1,2))>0)[0].max());i0=np.where(ok&(j<=last),j,-1).astype(np.int32)                              # cell j carries the splines j..j+PD
        tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD].astype(LD);NX=nx+PD;D,DE=s.derivs(c,cp,t,nx);e_=np.where(i0>=0)[0];BR,XR=[],[]
        for d1 in range(5):
            td=t[d1:len(t)-d1] if d1 else t;pp=PD-d1;b=np.zeros((s.NE,m,pp+1),REAL);x=np.zeros((s.NE,12,pp+1))
            if len(e_): jt=j[e_]+pp;b[e_]=basis(td,pp,jt,kn[e_],kn[e_+1],s_);x[e_]=np.einsum('pq,eqi->epi',TC,basis(td,pp,jt,kn[e_],kn[e_+1],ch).astype(float))
            BR.append(b);XR.append(x)
        e=np.arange(nxm);jx=(e//(nxm//nx)).astype(np.int32);x0=e.astype(LD)*nx/nxm;x1=(e+1).astype(LD)*nx/nxm;BX=[np.ascontiguousarray(basis(tx[b:len(tx)-b] if b else tx,PD-b,jx+PD-b,x0,x1,s_).astype(REAL)) for b in range(5)];XX=[np.ascontiguousarray(np.einsum('pq,eqi->epi',TC,basis(tx[b:len(tx)-b] if b else tx,PD-b,jx+PD-b,x0,x1,ch).astype(float))) for b in range(5)]
        return dict(BX=BX,XX=XX,jx=jx,comp=np.array(cp,np.int32),i0=i0,NR=NR,NX=NX,D=D,DE=DE,BR=BR,XR=XR,t=t,ks=ks,w=float(z['w'][0]))
    def derivs(s,c,cp,t,nx):
        """Taylor-free derivative coefficients of all orders <= 4 (pairs of extended numbers) and the bounds of their errors"""
        NR=c.shape[0]
        tx=np.r_[[0]*PD,np.arange(nx+1),[nx]*PD].astype(LD);NX=nx+PD;n=nx+PD-2;je=np.r_[-1,np.arange(n),-1];jo=np.r_[0,np.arange(n),n-1];D={(a,b):[] for a in range(5) for b in range(5-a)};DE={q:[] for q in D}
        for a in cp:
            jj=je if ((a+1)//2)%2==0 else jo;F=np.zeros((NR,NX),LD);F[:,jj>=0]=c[:,jj[jj>=0],a];F=(F,0*F,0*F)
            for d1 in range(5):
                if d1: F=diffc(F,t[d1-1:len(t)-d1+1],PD-d1+1)
                H=F
                for d2 in range(5-d1):
                    if d2: H=tuple(v.T for v in diffc(tuple(v.T for v in H),tx[d2-1:len(tx)-d2+1],PD-d2+1))
                    D[d1,d2].append((H[0]*LD(nx)**d2).astype(REAL));DE[d1,d2].append((H[2].max(1)*LD(nx)**d2/UR_).astype(float))
        D={q:np.ascontiguousarray(np.stack(v)) for q,v in D.items()};DE={q:np.ascontiguousarray(np.stack(v)) for q,v in DE.items()};
        return D,DE
    def geometry(s,cache=None):
        if cache and os.path.exists(cache):
            z=np.load(cache)
            if 'q' in z.files and np.array_equal(z['q'],s.q) and len(z['kn'])>=len(s.kn) and np.all(z['kn'][:len(s.kn)]==s.kn) and int(z['m'])==m: s.T=[z[a][:s.NE].astype(REAL) if a[0]!='M' else z[a][:s.NE] for a in ('RT','EA','EL','SA','CA','MR','MA','S2','C2','XT','RHO','MX','MP')];return
        t0=time.time();RT,EA,EL,SA,CA,S2,C2=geo914.tables(s.kn,s_,s.nxi);MR,MA=geo914.majorants(s.kn,s.nxi,RH);XT,RHO=geo914.xtables(s.kn,s_,s.wk);MX,MP=geo914.xmajorants(s.kn,s.nxi,RH,s.wk,MR,MA);s.T=[a.astype(REAL) for a in (RT,EA,EL,SA,CA)]+[MR,MA]+[a.astype(REAL) for a in (S2,C2,XT,RHO)]+[MX,MP];log('geometry of %d radial cells (%.0fs)'%(s.NE,time.time()-t0))
        if cache: np.savez(cache,kn=s.kn,m=m,q=s.q,RT=RT,EA=EA,EL=EL,SA=SA,CA=CA,MR=MR,MA=MA,S2=S2,C2=C2,XT=XT,RHO=RHO,MX=MX,MP=MP)
    def stage1(s,ks,e0,e1,Om,NU=600.,KO=2*KM,FLAGS=0):
        """residual of the harmonics ks on the radial cells e0..e1"""
        n=e1-e0;c=slice(e0,e1);RT,EA,EL,SA,CA,MR,MA,S2,C2,XT,RHO,MX,MP=[np.ascontiguousarray(a[c]) for a in s.T];PQ=s.wk.PQ.astype(REAL);PQ=np.ascontiguousarray(PQ);gi,gd,keep=[],[],[]
        for g in s.G:
            q=[g['comp'],np.ascontiguousarray(g['i0'][c])]+[g['D'][a-b,b] for a in range(5) for b in range(a+1)]+[np.ascontiguousarray(v[c]) for v in g['BR']+g['XR']]+g['BX']+g['XX']+[g['jx']]+[g['DE'][a-b,b] for a in range(5) for b in range(a+1)];keep.append(q);gi+=[len(g['comp']),g['NR'],g['NX'],0];gd+=[v.ctypes.data for v in q]
        gi=np.array(gi,np.int64);gd=(P_*len(gd))(*gd);nk=len(ks);ko=np.array(ks,np.int32);M2=s.nxi*m;rl=np.exp(s.kn[e0:e1]);NG=n if 0 in ks else max(1,int((rl<max(s.R[k] for k in ks)*(1-1e-12)).sum()));gr=np.zeros((nk,NG*m,M2));gm=np.zeros_like(gr) if any(ks) else None;er=np.zeros((nk,n,s.nxi));out=np.zeros((KO+1,n,s.nxi))
        lw=np.ascontiguousarray(np.concatenate([lag(s_,-np.ones(1)),lag(s_,np.ones(1))])).astype(REAL);ax=np.zeros((nk,n*m,4));axe=np.zeros((nk,n,2));fc=np.array([next((e for e in range(n) if rl[e]>=s.R[k]*(1-1e-12)),-1) if k else -1 for k in ks],np.int32);fr=np.zeros((nk,m,M2));fi=np.zeros_like(fr);rh=np.array(RH);d=ctypes.c_double;i=ctypes.c_int
        so.rgblock(i(m),i(s.nxi),i(n),i(len(s.G)),ptr(gi),gd,ptr(s.xg),ptr(RT),ptr(XT),ptr(RHO),ptr(S2),ptr(C2),ptr(s.ET),ptr(PQ),ptr(MX),ptr(MP),ptr(s.ME),ptr(EA),ptr(EL),ptr(SA),ptr(CA),d(nu),d(Om),i(nk),ptr(ko),ptr(gr),ptr(gm) if gm is not None else P_(0),ptr(er),i(len(rh)),ptr(rh),ptr(MR),ptr(MA),d(NU),ptr(s.R),ptr(rl),ptr(out),ptr(fr),ptr(fi),ptr(fc),ptr(w_),i(KO),ptr(lw),ptr(ax),i(s.wk.nlow),ptr(axe),d(float(max(abs(lw[0]).sum(),abs(lw[1]).sum()))*(1+1e-9)),i(NG),i(FLAGS));s.axe=axe
        s.ax=ax[:,:,0::2]+1j*ax[:,:,1::2];return gr,gm,er,out,fr+1j*fi,fc
# ---- stage 2: Lemma 1 of 913 for one harmonic k >= 1
_LG=np.polynomial.legendre;IV=np.linalg.inv(_LG.legvander(s_,m-1))                                                     # nodal values -> Legendre coefficients
def antider(x,n):
    """matrix: nodal values -> n-fold antiderivative (zero of order n at -1) at the points x"""
    c=np.eye(m)
    for _ in range(n): c=_LG.legint(c,lbnd=-1)
    return _LG.legvander(x,m-1+n)@c@IV
MF=m+4;sf,wf=_LG.leggauss(MF);J2,J3=antider(sf,2),antider(sf,3);T1,T2,T3=[antider(np.ones(1),n)[0] for n in (1,2,3)];J2m=antider(s_,2);XF=lag(s_,sf);JX=antider(sf,1);J1F=(lambda A:A)(None)
IVf=np.linalg.inv(_LG.legvander(sf,MF-1));J1F=_LG.legvander(sf,MF)@_LG.legint(np.eye(MF),lbnd=-1)@IVf;LE=lag(s_,-np.ones(1))[0];TC_=(C0*ETA*nu)**-.25
def walld(O,k,a,b_):
    """psi_k differentiated a times in rho and b_ times in x, on the wall, at the angular nodes (all files that contain harmonic k)"""
    o=0.
    for G,sg in getattr(O,'GW',[(G,1.) for G in O.G]):
        if G['i0'][0]!=0: continue
        for ic,c in enumerate(G['comp']):
            if (c+1)//2==k: f=1. if k==0 else (2**-.5 if c%2 else -1j*2**-.5);o=o+sg*f*np.einsum('nsj,nj->ns',G['BX'][b_].astype(float),np.array([G['D'][a,b_][ic][0][G['jx'][n]:G['jx'][n]+PD+1-b_] for n in range(O.nxi)]).astype(float)).ravel()
    return o
W0F=[float(v) for v in os.environ.get('W0FAR','0,0').split(',')]                        # harmonic 0.  W0FAR not set (the flow, 914 and Section 10 of the paper): the usual norm, S_2 as a whole.  W0FAR = 250,0 (the solutions, 915 and Section 11): integrals from the outer end, S_2 without the part c cos theta.  Third case, not used in the end, 915 section 4: W0FAR = R_s , c_x :  int_{r>R_s} w_0 (zeta_xx^2 + zeta_xy^2) <= c_x ( .03 eta nu |grad z_s|^2 + int w_0 |grad phi|^2 )  (run xxy of 917) ; c_x = 0: the usual norm (only this one is used in 915) , but harmonic 0 is integrated from the outer end
def w0low(ra,rb,_t=[None]):
    """lower bound of w_0 = delta (p eps + eps_0) for ra < r < rb (table w0tab917.npy up to r = 10^4 ; beyond: 0.85 + delta eps_0 , increasing)"""
    if _t[0] is None: _t[0]=np.load(os.path.join(os.path.dirname(os.path.abspath(__file__)),'../a909/w0tab917.npy'))
    t=_t[0];far=lambda r:.85*(1-1e-9)+4.*((r/400.)**.8-1-.8*np.log(r/400.))
    if ra>=t[-1,1]*(1-1e-9): return far(ra)
    q=t[(t[:,0]<rb*(1-1e-12))&(t[:,1]>ra*(1+1e-12))];m=q[:,2].min();return min(m,far(t[-1,1])) if rb>t[-1,1] else m
def hardy0(kn):
    """constant C with  int w_0 f^2 dt <= C int w_0 f_t^2 dt (t = ln r > ln R_s , f -> 0 at infinity): 4 sup (int^t w_0)(int_t 1/w_0) , for the step function w_0low on the cells ; beyond the mesh w_0 grows at least like r^0.79"""
    w=np.array([w0low(np.exp(a),np.exp(b)) for a,b in zip(kn[:-1],kn[1:])]);h=np.diff(kn);A=np.cumsum(w*h);B=np.cumsum((h/w)[::-1])[::-1]+1/(.79*w[-1]);return 4*float((A*B).max())*1.0001,w
RPX=[float(v) for v in os.environ.get('RPX','0,0').split(',')]                       # harmonic 0: RPX = r_a , r_b : beyond r_b the whole of g is integrated twice in the angle (not only its projection on the radial splines) ; smooth transition from r_a on
def stage2(O,k,gk,er,ff,fc,Outer2,TF,AX,AE,QF=1.001):
    XG_=O.xg.astype(float)
    """gk: nodal values on the cells inside R_k ; er: rms bounds of the defect per cell ; ff: r f_{k,r} Theta_x at the nodes of the first cell outside ; Outer2: int_{r>R_k} |f_k|^2 dA ; TF: geometry tables at the nodes sf"""
    g_=next(g for g in O.G if any((c+1)//2==k for c in g['comp']));BXF=[b.astype(float) for b in g_['BX']];jx=g_['jx'];kn=O.kn;nx=O.nxi;hx=1/nx;E_=gk.shape[0]//m;h=np.diff(kn[:E_+1]);R=float(np.exp(kn[E_]));odd=k%2;M2=nx*m;wx=np.tile(w_,nx)*hx/2;i0=g_['i0'][:E_];assert abs(R-O.R[k])<1e-9*R and i0.min()>=0
    B0=g_['BR'][0][:E_].astype(float);hi=int(np.argmin(abs(g_['ks']-kn[E_])));lo=2;NR=g_['NR']
    if k==0 and hi==len(g_['ks'])-1: hi=NR                                   # harmonic 0: all splines up to the end of the mesh (R1 and its derivative are then small there)
    gk2=None;G1_=lambda e:gk[e*m:e*m+m]
    if k==0 and RPX[1]>0:
        # g = (1 - c) g + c g , c = 0 for r < r_a , 1 for r > r_b : the first part is split with P as in 913, the second one goes into R_2 with the nodal values
        u_=np.clip(((kn[:E_,None]+h[:,None]*(1+s_)/2).ravel()-np.log(RPX[0]))/np.log(RPX[1]/RPX[0]),0,1);c_=u_**6*(462-1980*u_+3465*u_**2-3080*u_**3+1386*u_**4-252*u_**5);c_=c_.reshape(E_,m)[:,:,None];gk2=lambda e:gk[e*m:e*m+m]*c_[e];G1_=lambda e:gk[e*m:e*m+m]*(1-c_[e])
    ab=np.zeros((PD+1,NR));b=np.zeros((NR,M2),complex)
    for e in range(E_):
        Bw=B0[e]*(w_*h[e]/2)[:,None];Q=Bw.T@B0[e];b[i0[e]:i0[e]+PD+1]+=Bw.T@G1_(e)
        for c in range(PD+1): ab[c,i0[e]:i0[e]+PD+1-c]+=np.diag(Q,-c)
    A=ab[:,lo:hi].copy()
    for c in range(1,PD+1): A[c,hi-lo-c:]=0
    p=np.zeros_like(b)
    if k or RPX[1]==0 or np.exp(kn[0])<RPX[1]*(1-1e-9): p[lo:hi]=solveh_banded(A,b[lo:hi],lower=True)                # (an annulus beyond r_b: everything is integrated in the angle, p = 0)
    del b
    pmax=abs(p).max();AXF=lambda e:XF@AX[e*m:e*m+m];tau=np.zeros(E_)                              # AX: data on the axis (theta = 0, pi)
    if odd: pm=p@wx;tau=np.array([abs(AX[e*m:e*m+m,1]-AX[e*m:e*m+m,0]-B0[e]@pm[i0[e]:i0[e]+PD+1]).max() for e in range(E_)])                           # mean of p over x minus its value from the axis data (zero for a Galerkin solution)
    # radial antiderivatives at the edges of the cells
    q1,q0=np.zeros((E_+1,M2),complex),np.zeros((E_+1,M2),complex);I1=np.zeros(M2);s0=np.zeros(M2,complex);s1=s0.copy();m0=m1=m2=0.;g1=lambda e:G1_(e)-B0[e]@p[i0[e]:i0[e]+PD+1]
    for e in range(E_):
        G=g1(e);H=h[e]/2;q1[e+1]=q1[e]+H*(T1@G);q0[e+1]=q0[e]+h[e]*q1[e]+H*H*(T2@G);I1+=H*(w_@abs(G));xi=H*(1+s_);rho=kn[e]+xi;v=q0[e]+np.outer(xi,q1[e])+H*H*(J2m@G);w=w_*H*np.exp(2*(rho-kn[E_]));s0+=w@v;s1+=(w*rho)@v;m0+=w.sum();m1+=w@rho;m2+=w@rho**2                 # the free linear function in R1: least squares with the weight r^2 of the norm
    be=(m0*s1-m1*s0)/(m0*m2-m1**2);al=(s0-be*m1)/m0
    OUT0=k==0 and W0F[0]>0 and (hi==NR or 0<RPX[1]<R/30)                                               # harmonic 0 on the whole mesh: integrals from the outer end (no terms on a circle there, and the rounding errors are relative to what lies outside)
    if OUT0:
        be,al=0.,0.;q1[E_]=0;q0[E_]=0;I1L=np.zeros(E_+1)
        for e in range(E_-1,-1,-1): G=g1(e);H=h[e]/2;m1_=H*(T1@G);q1[e]=q1[e+1]-m1_;q0[e]=q0[e+1]-h[e]*q1[e+1]+h[e]*m1_-H*H*(T2@G);I1L[e]=I1L[e+1]+(H*(w_@abs(G))).max()
    SL=np.zeros((E_+1,M2),complex)
    for e in range(E_-1,-1,-1): H=h[e]/2;SL[e]=SL[e+1]-(h[e]*(q0[e]-al-be*kn[e])+h[e]**2/2*(q1[e]-be)+H**3*(T3@g1(e)))
    e1=q1[E_]-be-(LE@ff if fc>=0 else 0.);e0=q0[E_]-al-be*kn[E_]
    if W0F[1]>0 and k==0: CH_,W0_=hardy0(kn[np.searchsorted(kn,np.log(W0F[0])-1e-9):E_+1]);W0_=np.r_[np.zeros(E_-len(W0_)),W0_]
    # angular antiderivatives of the coefficients of p at the fine nodes
    pc=p.reshape(NR,nx,m);tc=pc@w_*hx/2;D1=(pc@JX.T*hx/2+np.concatenate([np.zeros((NR,1)),np.cumsum(tc,1)[:,:-1]],1)[:,:,None]).reshape(NR,nx*MF)
    RT,EA,EL=TF;Bf=basis(g_['t'],PD,i0+PD,kn[:E_],kn[1:E_+1],sf).astype(float);xf=((np.arange(nx)[:,None]+(1+sf)/2)*hx).ravel();wxf=np.tile(wf,nx)*hx/2;cum=lambda f:(lambda v,t:((v@J1F.T)*hx/2+np.concatenate([np.zeros((MF,1),t.dtype),np.cumsum(t,1)[:,:-1]],1)[:,:,None]).reshape(MF,-1))(f.reshape(MF,nx,MF),f.reshape(MF,nx,MF)@wf*hx/2)
    if k<3: log('     circle r = %.0f: largest |e1| %.1e , |e0| %.1e'%(R,abs(e1).max(),abs(e0).max()))
    S=np.zeros(6);rr=[];r3=[];SN=[];AN=np.zeros((E_,MF));AS=np.zeros(E_);N1=k==0 and W0F[0]>0 and W0F[1]==0;KN=1. if k else 2**-.5                             # normalisation: 2|M|/sqrt(eta nu) for k>0 , sqrt2 |M|/sqrt(eta nu) for k=0
    for e in range(E_):
        H=h[e]/2;xi=H*(1+sf);G=g1(e);up=lambda f:(f.reshape(MF,nx,m)@XF.T).reshape(MF,-1);R1=up(q0[e]+np.outer(xi,q1[e])+H*H*(J2@G)-al-np.outer(kn[e]+xi,be));S1=up(SL[e]+np.outer(xi,q0[e]-al-be*kn[e])+np.outer(xi*xi/2,q1[e]-be)+H**3*(J3@G))
        a,bb,g=[RT[e,:,i:i+5] for i in (2,7,12)];E=(EA[e][:,:,None]*EL[e][:,None,:]).reshape(MF,-1);Sh,Ch=.5*(E-1/E),.5*(E+1/E);x=xf[None];g0,g1_,g2_,g3_=[g[:,i:i+1] for i in range(4)]
        # Taylor coefficients in rho of sinh(g x): s1 = g1 x C , s2 = g2 x C + (g1 x)^2 S/2 , s3 = g3 x C + g1 g2 x^2 S + (g1 x)^3 C/6
        u1,u2,u3=g1_*x,g2_*x,g3_*x;c1,c2,c3=u1*Ch,u2*Ch+u1**2/2*Sh,u3*Ch+u1*u2*Sh+u1**3/6*Ch;th=a[:,:1]*x+bb[:,:1]*Sh;tx=a[:,:1]+bb[:,:1]*g0*Ch;tr=a[:,1:2]*x+bb[:,1:2]*Sh+bb[:,:1]*c1;trr=2*(a[:,2:3]*x+bb[:,2:3]*Sh+bb[:,1:2]*c1+bb[:,:1]*c2);t3=6*(a[:,3:4]*x+bb[:,3:4]*Sh+bb[:,2:3]*c1+bb[:,1:2]*c2+bb[:,:1]*c3)
        an,at=1-tr**2,2*tr+trr;an1,at1=-2*tr*trr,2*trr+t3;a3n,a3t=an+an1-at*tr,at+at1+an*tr;D=Bf[e]@D1[i0[e]:i0[e]+PD+1];af=AXF(e)
        if gk2 is not None and c_[e].max()>0: pc_=gk2(e).reshape(m,nx,m);tc_=pc_@w_*hx/2;D=D+XF@(pc_@JX.T*hx/2+np.concatenate([np.zeros((m,1)),np.cumsum(tc_,1)[:,:-1]],1)[:,:,None]).reshape(m,nx*MF)
        if odd: D=D+af[:,:1]+((af[:,1]-af[:,0]-Bf[e]@pm[i0[e]:i0[e]+PD+1])[:,None])*x                      # D = A0 , A1 at theta = 0 , pi
        R2=cum(D*tx);tot=(D*tx)@wxf
        if odd: R2=R2-((R2*tx)@wxf/np.pi)[:,None]
        else: R2=R2+af[:,:1]+((af[:,1]-af[:,0]-tot)/np.pi)[:,None]*th                                       # R2 = A0 , A1 at theta = 0 , pi
        S2=cum(R2*tx)
        if not odd: S2=S2-((S2*tx)@wxf/np.pi)[:,None]
        if N1:
            # the part c(rho) cos theta of S_2 (and - c sin theta of R_2) is the pairing (pi/2) int c f_1 drho with zeta = f_1 sin theta + ... : split off and integrated in rho below (915, Lemma 2)
            cn=2/np.pi*((S2.real*np.cos(th)*tx)@wxf);AN[e]=cn*RT[e,:,1];AS[e]=H*(wf@(abs(S2).max(1)*RT[e,:,1]));S2=S2-cn[:,None]*np.cos(th);R2=R2+cn[:,None]*np.sin(th)
        iT=1/tx;Mnn=(R1-S1*an)*iT;Mtt=(R1*tr**2-S1*at*tr)*iT;Mnt=(R1*tr-.5*S1*(an*tr+at))*iT;r2=(RT[e,:,1]**2)[:,None];W=(wf*H)[:,None]*wxf[None];Hw=1. if k else r2*(1+kn[e]+xi)[:,None]**2;sq=lambda z:z.real**2+z.imag**2
        
        if W0F[1]>0 and k==0:
            # strong norm (915, Lemma 4): M : D^2 zeta with  a |D^2 zeta|^2 + b (zeta_xx^2 + zeta_xy^2) , V . grad zeta with the Hardy inequalities for zeta_x (weight b) and zeta_y
            sn,cs=np.sin(th),np.cos(th);Tnn,Ttt,Tnt=Mnn,Mtt+R2,Mnt+.5*S2;Txx=cs*cs*Tnn-2*cs*sn*Tnt+sn*sn*Ttt;Txy=cs*sn*(Tnn-Ttt)+(cs*cs-sn*sn)*Tnt;Tyy=sn*sn*Tnn+2*cs*sn*Tnt+cs*cs*Ttt;a_=.97*ETA*nu;b_=W0_[e]/W0F[1];ri=1/np.sqrt(r2);Vn=-S1*a3n*iT*ri;Vt=-S1*a3t*iT*ri+S2*ri;Vx,Vy=cs*Vn-sn*Vt,sn*Vn+cs*Vt;dA_=r2*tx*W
            m_=[(sq(Txx)/(a_+b_)*dA_).sum(),(4*sq(Txy)/(2*a_+b_)*dA_).sum(),(sq(Tyy)/a_*dA_).sum()];v_=[(sq(Vx)*r2/b_*dA_).sum(),(sq(Vy)*Hw*dA_).sum()] if b_>0 else [0.,((sq(Vx)+sq(Vy))*Hw*dA_).sum()];SN.append([2*q for q in m_]+[2*CH_*v_[0],8/a_*v_[1]])
        v=np.array([((sq(Mnn)+sq(Mtt+R2)+2*sq(Mnt+.5*S2))*r2*tx*W).sum(),(sq(S1)*(a3n**2+a3t**2)*iT*W*Hw).sum(),(sq(S2)*tx*W*Hw).sum(),((sq(Mnn)+sq(Mtt)+2*sq(Mnt))*r2*tx*W).sum(),((sq(R2)+.5*sq(S2))*r2*tx*W).sum(),0])
        if N1: v[2]=0.;v[5]=(sq(S2)*r2*tx*W).sum()              # S_2 without the part c cos theta: no logarithm is needed (915, Lemma 2)
        S+=v;rr.append(v[[0,3,4]]);r3.append(v[[1,5]] if N1 else v[[1,2]])
    E1=0.
    if N1:
        # A(rho) = int_rho^end c r drho ;  (pi/2) int c f_1 drho = (pi/2) int A g_1' drho , f_1 = r g_1 , and  int |D^2 zeta|^2 >= 2 pi int g_1'^2 drho  (half plane; g_1 = g_1' = 0 on the cylinder)
        Hc=h/2;It=Hc*(AN@wf);tl=np.concatenate([np.cumsum(It[::-1])[::-1],[0.]]);An=tl[:-1,None]-Hc[:,None]*(AN@J1F.T);eA=1e-11*float(AS.sum());rl_=np.exp(kn[:E_]);n1c=(np.pi/2)/(2*np.pi)**.5*2**.5/(ETA*nu)**.5
        E1=n1c*(float(((abs(An)+eA)**2@wf*Hc).sum())+(abs(tl[0])+eA)**2*float(kn[0]))**.5*QF;EDn=[1,1e2,1e3,3e3,1e4,3e4,1e5,3e5,1e6,1e7,1e8,1e9,3e9,1e10,1e12];log('      part n = 1: %.2e (rounding %.1e) ; momentum of the residual outside r: '%(E1,n1c*eA*float(kn[E_])**.5)+' '.join('%.0e:%.1e'%(a,tl[int(np.searchsorted(rl_,a*(1-1e-9)))]) for a in EDn[:-1] if a<rl_[-1])+' ; bound by radius '+' '.join('%.0e:%.1e'%(a,n1c*float(((An**2@wf*Hc)[(rl_>=a)&(rl_<b)]).sum())**.5) for a,b in zip(EDn[:-1],EDn[1:]) if a<rl_[-1]))
    # defect
    MA=O.T[6];it_=MA[:E_,:,:,0,1].max(2);pcl=np.array([abs(B0[e]@p[i0[e]:i0[e]+PD+1]).max() for e in range(E_)]);dd=er[:E_]+(1e-14*(pcl+np.array([abs(gk[e*m:e*m+m]).max() for e in range(E_)]))[:,None] if OUT0 else 1e-14*pmax)+tau[:,None];rR=float(kn[E_]);re_=np.exp(kn[1:E_+1])[:,None]
    if k==0: thm=np.empty((E_,nx));thm[:]=[RT[e,-1,2]*x1+RT[e,-1,7]*np.sinh(RT[e,-1,12]*x1) for e in range(E_) for x1 in [np.arange(1,nx+1)/nx]];wd=2*np.minimum(1.,4*(1.01*thm)**2)*(1+kn[1:E_+1])[:,None]**2*re_**2         # Hardy in rho and in theta
    else: wd=1.
    Dn=0.
    if k==0 and gk2 is not None:
        # cells with theta < 1 : zeta = theta zeta_theta(0) + int_0^theta (theta - s) zeta_thetatheta ds , |zeta_theta(0)| = r |z| on the axis (914, Lemma 4)
        inn=np.minimum(1.01*thm,9.)<1.;ed=dd*inn*hx;T1_=np.where(inn,1.01*thm,0.);T0_=np.concatenate([np.zeros((E_,1)),T1_[:,:-1]],1)*(.99/1.01);r_1=1+kn[1:E_+1];rr_=np.exp(kn[1:E_+1]);m1_=(ed*T1_).sum(1);cs1=np.cumsum((ed*T1_)[:,::-1],1)[:,::-1];cs0=np.cumsum(ed[:,::-1],1)[:,::-1];n1_=np.where(inn,cs1-T0_*cs0,0.);n2_=(n1_**2*np.maximum(T1_-T0_,0)).sum(1)
        Dn=(1.53*float((m1_**2*rr_**2*r_1**2*h).sum())**.5+float((n2_*rr_**2*(2**-.5+2*r_1)**2*h).sum())**.5)/2**.5*(1+1e-9)*1.01;ddo=np.where(inn,0.,dd)                       # (in units of the factor 2 2^(1/2) / (eta nu)^(1/2) below)
    else: ddo=dd
    D_=Dn+float((ddo**2*it_*wd*h[:,None]*hx).sum())**.5;Da=float((dd*h[:,None]*hx).sum())
    if k==0 and W0F[0]>0:
        rl_=np.exp(kn[:E_]);dr_=(ddo**2*it_*wd*h[:,None]*hx).sum(1);cd_=2*2**.5/(ETA*nu)**.5;Dr=lambda q:' '.join('%.0e:%.1e'%(a,cd_*q[(rl_>=a)&(rl_<b)].sum()**.5) for a,b in zip([1,1e3,1e4,1e5,1e6,1e7,1e8,1e9,3e9,1e10],[1e3,1e4,1e5,1e6,1e7,1e8,1e9,3e9,1e10,1e13]) if a<rl_[-1]);log('      defect by radius: theta > 1 '+Dr(dr_)+(' ; theta < 1 '+Dr((1.53*rr_*r_1*m1_)**2*h/2)+' ; '+Dr(n2_*rr_**2*(2**-.5+2*r_1)**2*h/2) if gk2 is not None else ''))
    N_=S[0]**.5*QF*2*KN/(ETA*nu)**.5;Tr=lambda q:2*TC_*q
    # rounding of the running integrals
    eR=4e-13*(I1.max()*rR+rR*np.max(abs(al)));eS=rR*eR;
    if OUT0: Lo=(kn[E_]-kn[:E_]);eR=4e-13*(I1L[:-1]*Lo+1e-300);eS=eR*Lo
    pc=np.array([abs(B0[e]@p[i0[e]:i0[e]+PD+1]).max()+(abs(gk2(e)).max() if gk2 is not None else 0.) for e in range(E_)]);pc=np.maximum(pc,0. if OUT0 else 1e-9*pmax);rnd=((3*(eR+eS)*it_.max(1)+4e-13*np.pi**2*3*(1+np.pi)*pc)**2*np.exp(2*kn[1:E_+1])*np.pi*h).sum()**.5;N_+=2*KN/(ETA*nu)**.5*3*rnd
    sw=0.
    if odd:
        z=lambda a,b_:walld(O,k,a,b_);r_,a_,b_,gg=[np.array(v,float) for v in geo914.wall()];x=XG_;S_,C_=np.sinh(gg[0]*x),np.cosh(gg[0]*x);tx=a_[0]+b_[0]*gg[0]*C_;tr=a_[1]*x+b_[1]*S_+b_[0]*gg[1]*x*C_
        wk=-nu*((tx*(2*z(2,0)-z(3,0))+3*tr*z(2,1))@wx);ts=abs((be@wx)+wk)+1e-13*(abs(be)@wx+abs(wk));sw=ts*2/C0**.5*(rR/np.pi)**.5                                      # normalisation of zeta: angular mean zero on the circle r = R
        log('     swirl: %.2e %+.2ei (wall) , sum %.1e'%(wk.real,wk.imag,ts))
    ge=geo914.edge(kn[E_]);S_,C_=np.sinh(ge[2][0]*XG_),np.cosh(ge[2][0]*XG_);tx=ge[0][0]+ge[1][0]*ge[2][0]*C_;th=ge[0][0]*XG_+ge[1][0]*S_;tr=ge[0][1]*XG_+ge[1][1]*S_+ge[1][0]*ge[2][1]*XG_*C_;end=Tr((2/3*(np.pi*R)**.5*(abs(e1@wx)+1e-13*(abs(e1)@wx)) if odd else 0.)+(abs(e1)*np.sqrt(R*th))@wx+(((abs(e0)**2)*(1+tr**2)*R/tx)@wx)**.5)*1.0001
    if k==0: end=(2*rR/(ETA*nu))**.5*R*((abs(e1)*np.sqrt(th))@wx+(((abs(e0)**2)*(1+tr**2)/tx)@wx)**.5)*1.0001;cE=2*2**.5/(ETA*nu)**.5;sE=S[1]**.5+S[2]**.5+S[5]**.5/3;cD=cE*D_;cE=cE*sE+E1;B_=cE*QF+cD;tot=N_+B_+end;Outer2=0.
    if k==0 and W0F[1]>0:
        SN=np.array(SN);rn_=2*KN/(ETA*nu)**.5*3*rnd/.97**.5;s_t=SN.sum(0);Ns=s_t[:3].sum()**.5*QF+rn_;Es=(s_t[3]**.5+s_t[4]**.5)*QF;tot=Ns+Es+cD/.97**.5+end/.97**.5;Rg=np.exp(kn[:E_]);ED=[float(v) for v in os.environ.get('RBINS','1,2,5,10,20,30,44,60,80,100,150,200,300,450,700,1000,2000,4000,8000,1e9').split(',')];MA2=O.T[6];dfr=2*2**.5/(.97*ETA*nu)**.5*(dd**2*it_*wd*h[:,None]*hx).sum(1)**.5
        log('strong norm for harmonic 0 (r > %g, c_x = %g, Hardy constant %.2f): bound %.3e = main part %.3e (rounding %.1e) + lower order %.1e (x: %.1e , y: %.1e) + defect %.1e + end %.1e'%(W0F[0],W0F[1],CH_,tot,Ns,rn_,Es,s_t[3]**.5,s_t[4]**.5,cD/.97**.5,end));log('      by radius: main xx|xy|yy , lower order x|y , defect: '+' '.join('%g:%s'%(lo,'|'.join('%.0e'%v for v in np.r_[(SN[(Rg>=lo)&(Rg<hi_)].sum(0))**.5,(dfr[(Rg>=lo)&(Rg<hi_)]**2).sum()**.5])) for lo,hi_ in zip(ED[:-1],ED[1:]) if ((Rg>=lo)&(Rg<hi_)).any()))
    if k: cE=2/C0**.5*(S[1]**.5+S[2]**.5);cD=2/C0**.5*(1+rR)*D_;B_=2/C0**.5*((S[1]**.5+S[2]**.5)*QF+(1+rR)*D_+Outer2**.5);tot=(N_**2+B_**2)**.5+end+sw
    log('k=%2d: guaranteed bound %.3e = main part %.3e (radial %.2e, angular %.2e) , E %.1e , defect %.1e , outside %.1e , end %.1e , swirl %.1e'%(k,tot,N_,S[3]**.5*2*KN/(ETA*nu)**.5,S[4]**.5*2*KN/(ETA*nu)**.5,cE,cD,2/C0**.5*Outer2**.5,end,sw));
    # error of the data on the axis: delta(rho) , paired with zeta_theta (even k) or zeta (odd k)
    AE=AE[:E_].max(1)
    if k==0: aer=2*1.53*(2/(ETA*nu))**.5*float((AE**2*re_[:,0]**2*(1+kn[1:E_+1])**2*h).sum())**.5
    elif odd: aer=2*2/C0**.5*(np.pi**.5+rR/np.pi**.5)*float((AE**2*h).sum())**.5
    else: aer=2*2*(1/(np.pi*C0)+TC_**2)**.5*float((AE**2*re_[:,0]*h).sum())**.5
    tot+=aer;log('      error of the data on the axis: %.1e'%aer)
    rr=np.array(rr)**.5*2*KN/(ETA*nu)**.5;Rg=np.exp(kn[:E_]);ED=[float(v) for v in os.environ.get('RBINS','1,2,5,10,20,30,44,60,80,100,150,200,300,450,700,1000,2000,4000,8000,1e9').split(',')];log('      main part by radius: '+' '.join('%g:%.1e(%.0e|%.0e)'%((lo,)+tuple((rr[(Rg>=lo)&(Rg<hi_)]**2).sum(0)**.5)) for lo,hi_ in zip(ED[:-1],ED[1:]) if ((Rg>=lo)&(Rg<hi_)).any()));r3=np.array(r3)**.5*(2/C0**.5 if k else 2*2**.5/(ETA*nu)**.5);log('      remainder E by radius (radial|angular): '+' '.join('%g:%.0e|%.0e'%((lo,)+tuple((r3[(Rg>=lo)&(Rg<hi_)]**2).sum(0)**.5)) for lo,hi_ in zip(ED[:-1],ED[1:]) if ((Rg>=lo)&(Rg<hi_)).any()) if k<3 else '');return tot
def outer_int(O,out,k,hb):
    """sum over the cells of int |f_k|^2 dA from the mean values of |r f_k|^2"""
    RTx=O.T[5][:,1,0];MA=O.T[6];x=MA[:,:,1,0,4];tx=RTx[:,2:3]+RTx[:,7:8]*RTx[:,12:13]*MA[:,:,1,0,0];return float((out[k]*tx*hb[:,None]/O.nxi).sum())
if __name__=='__main__':
    KS=[int(v) for v in sys.argv[1].split(',')];rk=np.load(os.environ['MESH']);RM=float(os.environ.get('RMAX','172'));kn=np.log(rk);kn=kn[:int(np.argmin(abs(rk-RM)))+1];ends={int(p.split(':')[0]):float(p.split(':')[1]) for p in os.environ['ENDS'].split(',')}
    for k in ends: ends[k]=float(rk[int(np.argmin(abs(rk-ends[k])))])
    t0=time.time();O=Orbit(os.environ['FILES'].split(','),kn,ends);O.geometry(os.environ.get('GEOC'));log('fields and geometry of %d radial cells (%.0fs)'%(O.NE,time.time()-t0));Om=float(os.environ.get('OM','0.38316070181439055'))+O.w;t0=time.time();gr,gm,er,out,ff,fc=O.stage1(KS,0,O.NE,Om);log('stage 1 (%.0fs) , Om %.13g'%(time.time()-t0,Om))
    for i,k in enumerate(KS): log('k=%d max|g| %.2e ; bound of the interpolation and rounding error (rms per cell): largest %.1e at r=%.1f, median %.1e'%(k,max(abs(gr[i]).max(),abs(gm[i]).max() if gm is not None else 0.),er[i].max(),np.exp(kn[np.unravel_index(er[i].argmax(),er[i].shape)[0]]),np.median(er[i])))
    if os.environ.get('SAVES1'): np.savez(os.environ['SAVES1'],gr=gr,gm=gm if gm is not None else 0,er=er,out=out,kn=kn)
    t0=time.time();TF=[a.astype(float) for a in geo914.tables(O.kn,sf,O.nxi)[:3]];log('geometry at the fine nodes (%.0fs)'%(time.time()-t0));tot=0.;hb=np.diff(O.kn)
    for i,k in enumerate(KS): t0=time.time();E_=int(np.argmin(abs(np.exp(O.kn)-O.R[k])));tot+=stage2(O,k,gr[i,:E_*m]+1j*gm[i,:E_*m] if k else gr[i,:E_*m],er[i],ff[i],fc[i],outer_int(O,out,k,hb),TF,O.ax[i],O.axe[i])**2;log('     (%.0fs)'%(time.time()-t0))
    hh=[k for k in range(1,2*KM+1) if k>KM];log('harmonics %d..%d (products only): '%(KM+1,2*KM)+' '.join('%d:%.1e'%(k,2/C0**.5*outer_int(O,out,k,hb)**.5) for k in hh));log('GUARANTEED BOUND for the harmonics %s: %.4e'%(KS,tot**.5))
