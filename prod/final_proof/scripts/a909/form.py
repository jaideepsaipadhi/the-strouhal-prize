"""909: the quadratic form of condition (A) at a point, all time harmonics |k| <= KM coupled.
   J z = z + gam Hz - T curl( eps D_t curl^{-1} T z ),   T = diag(tau_k),  (Hz)_k = -i sgn(k) g_k z_k   (T, g act on time harmonics only).
   With EPS0 a second term  - P0 curl( eps0 D_t P0 psi )  is added (P0: steady harmonic); the cells of cell2.py then use the phi of this term for r > RAL.
   Q = <L* z, J z> - eta nu|grad z|^2 - C0 sum_{k!=0}|z_k|^2 - DEL eps|D_t z_T - S z_T|^2
     = [ (1-eta) nu|grad z|^2 + z.Sz - C0|z|^2 ] + gam <-D_t z + (grad U)^T z, Hz> + E(z_T) - < [T, -U.grad + (grad U)^T] z , curl(eps phi_T) >,     phi_T = D_t psi_T
   E(z) = eps(1-DEL)|D_t z - S z|^2 - eps W^2|z|^2/4 - (Lap eps) phi^2/2 + W phi curl eps . grad psi
          - nu Lap psi { 2 eps S:grad^2 psi - eps curl W . grad psi + 2 grad eps . grad phi + phi Lap eps } + nu/2 (U.grad eps)(Lap psi)^2 .
   Density per d rho d theta; unknowns u = (psi_rr, psi_rt, psi_tt, psi_r, psi_t, psi) x time functions (1, sqrt2 cos k tau, sqrt2 sin k tau)."""
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np
if os.environ.get('FLOW9'): from flow9 import base9 as base,KB;Om=float(os.environ.get('OM9','0.3831607264698'))        # 915: the orbit of 914
else: from flow import base,Om,KB
nu=.04;E_=lambda k,d:float(os.environ.get(k,d));ETA,DEL,C0,GAM=E_('ETA',.3),E_('DEL',.2),E_('C0',.002),E_('GAM',1);CH=E_('CH',0);                    # CH: the reserve for the harmonic k is  C0 + CH gam_k k Om
GS,GX,GL,GW=[float(v) for v in os.environ.get('GPAR','.022,.7,2,4').split(',')]   # gam_k = min(GS k, GX) * ramp
E1,DE,XS,PP,EB,EK,EM,Z0,ZL=[float(v) for v in os.environ.get('EPS','.25,5,150,2.4,4,.5,0,.06,1.2').split(',')]
def _eps0(r,th):
    """eps = g(r) Z0 + (1-g(r)) f(X):  X = (1-EM)(x+q)/2 + EM r, q = sqrt(x^2 + EB^2 + EK^2 y^2), f = E1 + DE (1-(1-X/XS)_+^PP), g = exp(-((r-1)/ZL)^2)  ->  eps, eps_rho, eps_theta, r^2 Laplace eps.
    psi is normalised to vanish on the wall; eps is constant for large r (all harmonics k > 0), so that the form does not see the value of psi at infinity (net swirl)"""
    x,y=r*np.cos(th),r*np.sin(th);K2=EK**2;q=np.sqrt(x*x+EB**2+K2*y*y);c=(1-EM)/2;X=c*(x+q)+EM*r;Xx=c*(1+x/q)+EM*x/r;Xy=c*K2*y/q+EM*y/r;Xl=c*((1+K2)/q-(x*x+K2*K2*y*y)/q**3)+EM/r;s=np.clip(1-X/XS,0,None);f=E1+DE*(1-s**PP);f1=DE*PP/XS*s**(PP-1);f2=-DE*PP*(PP-1)/XS**2*np.where(s>0,np.maximum(s,1e-300)**(PP-2),0);ex,ey=f1*Xx,f1*Xy;lap=f1*Xl+f2*(Xx**2+Xy**2)
    g=np.exp(-((r-1)/ZL)**2);gr=-2*(r-1)/ZL**2*g;grr=(4*(r-1)**2/ZL**4-2/ZL**2)*g;d=Z0-f
    return f+g*d,r*gr*d+(1-g)*(ex*x+ey*y),(1-g)*(-ex*y+ey*x),r*r*((1-g)*lap-2*gr*(ex*x+ey*y)/r+d*(grr+gr/r))
KG,KP=[float(v) for v in os.environ.get('KGP','0,0').split(',')]                                  # 916: small parts of eps|G|^2 and eps|grad phi|^2 kept for the errors of the flow (formerr.py)
RESL=int(E_('RESL',0))                                                                   # reserve measured with D_t z - z.grad U = curl phi (1) or with D_t z - S z (0)
_epsn=_eps0
AL,RAL,PAL=[float(v) for v in os.environ.get('EPS0','0,300,.8').split(',')]           # second multiplier, steady harmonic only:  eps0 = AL (q^p - 1 - p ln q),  q = r/RAL > 1,  p = PAL
KA,KZ_,KE=[float(v) for v in os.environ.get('EPSK','0,0,0').split(',')]        # single harmonic k>0 of the steady outer region:  eps -> KE between r = KA and KZ_ (smooth step in ln r)
def eps(r,th):
    e=list(_epsn(r,th))
    if KA: L=np.log(KZ_/KA);x=np.clip(np.log(r/KA)/L,0,1);c=x**3*(10-15*x+6*x*x);c1=30*x*x*(1-x)**2/L;c2=60*x*(1-x)*(1-2*x)/L**2;d=KE-e[0];e=[e[0]+c*d,e[1]*(1-c)+c1*d,e[2]*(1-c),e[3]*(1-c)+c2*d-2*c1*e[1]]
    return tuple(e)
def eps2(r,th):
    """eps0 of the second multiplier  - P0 curl( eps0 D_t P0 psi ),  P0 = projection on the steady harmonic"""
    s=np.log(np.maximum(r/RAL,1.))*np.ones_like(th);q=np.exp(PAL*s);return AL*(q-1-PAL*s),AL*PAL*(q-1),0*s,np.where(s>0,AL*PAL**2*q,0.)
CHI=[float(v) for v in os.environ.get('CHI','0,0').split(',')]                              # switch for the exact divergence used in the tail lemma
TAU0='1,1,1,1,.66,.33,0'
def table(name,d,n):
    v=[float(a) for a in os.environ.get(name,d).split(',')];return np.array([v[min(k,len(v)-1)] for k in range(n+1)])
class Modes:
    """time functions |k|<=KM; tau (TAU) and g (GK) given for k = 0,1,2,... (last value repeated)"""
    def __init__(s,KM):
        s.KM=KM;s.N=N=2*KM+1;NT=2*KM+2*KB+8;s.NT=NT;t=2*np.pi*np.arange(NT)/NT;s.ph=np.exp(1j*np.outer(np.arange(KB+1),t))*np.r_[1.,2*np.ones(KB)][:,None];T0=np.ones((N,NT));s.k=np.zeros(N,int);D=np.zeros((N,N))
        for k in range(1,KM+1): T0[2*k-1],T0[2*k]=2**.5*np.cos(k*t),2**.5*np.sin(k*t);s.k[2*k-1]=s.k[2*k]=k;D[2*k,2*k-1]=-k*Om;D[2*k-1,2*k]=k*Om
        s.D=D;s.TT=np.einsum('at,bt->tab',T0,T0).reshape(NT,N*N)/NT;s.tau=table('TAU',TAU0,KM)[s.k];s.g=(np.minimum(GS*np.arange(KM+1),GX)*np.clip((np.arange(KM+1)-GL)/GW,0,1))[s.k];s.H=-D*(s.g/np.maximum(s.k*Om,1e-9))[None]
    def M(s,c): return (c@s.TT).reshape(len(c),s.N,s.N)
def cform(m,r,th,B,maps=False):
    n=len(r);N=m.N;I=np.eye(N);f=np.einsum('ikn,kt->int',B,m.ph,optimize=True).real;pr,pt,hrr,hrt,htt,Wr,Wt=f;R=r[:,None];Ur,Ut=pt/R,-pr/R;Srr,Srt=hrt,.5*(htt-hrr);W=-hrr-htt;e,er,et,el=[v[:,None,None] for v in eps(r,th)];w=(nu/r**2)[:,None,None]
    MUr,MUt,MSr,MSt,MW,Mhr,Mht=[m.M(a) for a in (Ur,Ut,Srr,Srt,W,hrr,htt)]
    F=lambda *q:[None if a is None else (np.broadcast_to(a,(n,N,N)) if np.ndim(a) else a) for a in q]           # linear map: six N x N blocks (None = 0)
    def mul(A,q): return [None if a is None else A@a for a in q]
    def plus(*Q):
        o=[]
        for i in range(6):
            t=[q[i] for q in Q if q[i] is not None];o.append(sum(t[1:],t[0]) if t else None)
        return o
    sc=lambda c,q:[None if a is None else c*a for a in q]
    C=np.zeros((n,6,N,6,N))
    def add(P,q,c=1.):
        """ + c * int P(u) q(u) dt , symmetrised """
        for i in range(6):
            if P[i] is None: continue
            Pt=np.swapaxes(P[i],-1,-2)
            for j in range(6):
                if q[j] is None: continue
                v=.5*c*(Pt@q[j]);C[:,i,:,j]+=v;C[:,j,:,i]+=np.swapaxes(v,-1,-2)
    J=np.broadcast_to(I,(n,N,N));o=None;H1,H2,H3=[J,o,o,-J,o,o],[o,J,o,o,-J,o],[o,o,J,J,o,o];p1,p2,ps=[o,o,o,J,o,o],[o,o,o,o,J,o],[o,o,o,o,o,J]
    add(H1,H1,(1-ETA)*w);add(H2,H2,2*(1-ETA)*w);add(H3,H3,(1-ETA)*w);add(p2,mul(MSr,p2));add(p1,mul(MSr,p1),-1.);add(p1,mul(MSt,p2),-2.);c0=np.diag(C0*(m.k>0)+CH*m.g*m.k*Om);add(p1,mul(c0,p1),-1.);add(p2,mul(c0,p2),-1.)
    UHr=plus(mul(MUr,H2),mul(MUt,H3));UHt=sc(-1.,plus(mul(MUr,H1),mul(MUt,H2)));gUr=plus(mul(MSr,p2),mul(Mhr,p1));gUt=plus(mul(Mht,p2),mul(MSr,p1))           # r (U.grad z), r (grad U)^T z
    Xr,Xt=plus(sc(-1.,UHr),gUr),plus(sc(-1.,UHt),gUt)
    if GAM: Hm=m.H;add(p2,mul(Hm.T@(-m.D),p2),GAM);add(p1,mul(Hm.T@(-m.D),p1),GAM);add(mul(Hm,p2),Xr,GAM);add(mul(Hm,p1),Xt,-GAM)
    out=[]
    def pair(tau,e,er,et,el):
        """contribution of  - T curl( eps D_t T psi ),  T = diag(tau)"""
        T=lambda q:[None if a is None else a*tau for a in q];TL=lambda q:[None if a is None else tau[:,None]*a for a in q]          # q(T u) ; T q(u)
        Gr=plus(mul(m.D,p2),UHr,sc(-1.,mul(MSr,p2)),mul(MSt,p1));Gt=plus(sc(-1.,mul(m.D,p1)),UHt,sc(-1.,mul(MSt,p2)),sc(-1.,mul(MSr,p1)));ph=plus(mul(m.D,ps),mul(MUr,p1),mul(MUt,p2));pht=plus(Gr,sc(-.5,mul(MW,p1)));phr=plus(sc(-1.,Gt),sc(.5,mul(MW,p2)))
        Gr,Gt,ph,pht,phr=[T(q) for q in (Gr,Gt,ph,pht,phr)];q1,q2=T(p1),T(p2);Lam=T([J,o,J,o,o,o]);dH=T(plus(H1,sc(-1.,H3)));h2=T(H2)
        d_=(DEL if RESL else 0)-KG;add(Gr,Gr,e*(1-DEL+d_));add(Gt,Gt,e*(1-DEL+d_));Wq1,Wq2=mul(MW,q1),mul(MW,q2);add(Wq1,Wq1,-.25*e);add(Wq2,Wq2,-.25*e);add(ph,ph,-.5*el);add(ph,Wq1,et);add(ph,Wq2,-er)
        add(Lam,plus(sc(2*e,mul(MSr,dH)),sc(4*e,mul(MSt,h2)),sc(-e,mul(m.M(R*Wt),q1)),sc(e,mul(m.M(R*Wr),q2)),sc(2*er,phr),sc(2*et,pht),sc(el,ph)),-w);add(Lam,mul(er*MUr+et*MUt,Lam),.5*w)
        Yr,Yt=plus(sc(e,pht),sc(et,ph)),sc(-1.,plus(sc(e,phr),sc(er,ph)))
        for X,Y in ((Xr,Yr),(Xt,Yt)): Rz=plus(TL(X),sc(-1.,T(X)));add(Rz,Y,-1.)
        if RESL or KP: d_=(DEL if RESL else 0)+KP;add(phr,phr,-d_*e);add(pht,pht,-d_*e)                                  # reserve DEL eps |D_t z_T - z_T.grad U|^2 = DEL eps |grad phi|^2
        return ph,phr,pht
    PH=pair(m.tau,e,er,et,el);PA=[(m.tau,PH,(e,er,et))]
    if AL and r.max()>RAL: e2_=[v[:,None,None] for v in eps2(r,th)];PH=pair((m.k==0)*1.,*e2_);PA.append(((m.k==0)*1.,PH,e2_[:3]))
    if CHI[1] and r.max()>CHI[0]:                                                     # an exact divergence, switched on between CHI[0] and CHI[1] (steady harmonic, steady flow):  subtracted:  d_x( chi (u1 psi_y^2 - eh W phi psi_y) ),  eh = eps + eps0
        L_=np.log(CHI[1]/CHI[0]);x=np.clip(np.log(r/CHI[0])/L_,0,1);ch=(x**3*(10-15*x+6*x*x))[:,None,None];cr=(30*x*x*(1-x)**2/L_)[:,None,None];fs=B[:,0].real[...,None,None];P0=(m.k==0)*1.;R_=r[:,None,None];c_,s_=np.cos(th)[:,None,None],np.sin(th)[:,None,None]
        T=lambda q:[None if a is None else a*P0 for a in q];eh,ehr,eht=[a+b for a,b in zip((e,er,et),e2_[:3])];Ws=-fs[2]-fs[4];f0,fr_,ft_=PH                                     # phi and its derivatives for the steady harmonic
        F_r=plus(sc((cr*Ws+ch*R_*fs[5])*eh+ch*Ws*ehr,f0),sc(ch*Ws*eh,fr_));F_t=plus(sc(ch*R_*fs[6]*eh+ch*Ws*eht,f0),sc(ch*Ws*eh,ft_));q1,q2=T(p1),T(p2)
        u1=c_*fs[1]+s_*fs[0]-1;S11=(c_*c_-s_*s_)*fs[3]-2*c_*s_*.5*(fs[4]-fs[2]);g_=plus(sc(s_,q1),sc(c_,q2))                                                                # g = r psi_y ;  U_r = Psi_t/r, U_t = -Psi_r
        h1_,h2_,h3_=T([J,o,o,o,o,o]),T([o,J,o,o,o,o]),T([o,o,J,o,o,o]);gr_=plus(sc(s_,h1_),sc(c_,h2_),sc(-1.,g_));gt_=plus(sc(c_,q1),sc(s_,h2_),sc(-s_,q2),sc(c_,h3_));gx=plus(sc(c_,gr_),sc(-s_,gt_))        # r^2 d_x psi_y
        add(g_,g_,-(ch*S11+cr*c_*u1/R_));add(g_,gx,-2*ch*u1/R_)
        add(plus(sc(c_,F_r),sc(-s_,F_t)),g_);add(sc(ch*Ws*eh,f0),gx)
    if maps in ('J','JC'):                                                            # the field J z = curl chi as linear maps: chi_rho, chi_theta  (n, N, 6, N) ; 'JC': and chi itself (right for the steady harmonic; for odd k the angular mean of 908, Lemma M', is left out)
        ch=[]
        for d,p_ in ((0,p1),(1,p2)):
            q=plus(p_,mul(Hm,p_) if GAM else [None]*6)
            for ta,(P0_,P1_,P2_),ev in PA: q=plus(q,[None if a is None else -ta[:,None]*a for a in plus(sc(ev[1+d],P0_),sc(ev[0],P1_ if d==0 else P2_))])
            ch.append(q)
        if maps=='JC':
            q=plus(ps,mul(Hm,ps) if GAM else [None]*6)
            for ta,(P0_,P1_,P2_),ev in PA: q=plus(q,[None if a is None else -ta[:,None]*a for a in sc(ev[0],P0_)])
            ch.append(q)
        return C,[np.stack([np.zeros((n,N,N)) if a is None else np.broadcast_to(a,(n,N,N)) for a in q],2) for q in ch]
    if maps: return C,[np.stack([np.zeros((n,N,N)) if a is None else np.broadcast_to(a,(n,N,N)) for a in q],2) for q in PH]          # phi, its rho- and theta-derivative as linear maps (n, N, 6, N)
    return C
if __name__=='__main__':
    # where is the form pointwise positive on the high harmonics  K1 < |k| <= KM ?  (then these harmonics can be eliminated at every point, without any mesh)
    KM=int(sys.argv[1]) if len(sys.argv)>1 else 20;m=Modes(KM);print('GAM %g  EPS %s  tau %s  g %s'%(GAM,os.environ.get('EPS','default'),m.tau[::2][:8],m.g[::2][:10]))
    for R in (1.001,1.05,1.1,1.25,1.5,2,2.5,3,4,5,6,8,10,13,17,22,30,48,70,100,150,200,300,400,600,800,1000):
        th=np.r_[np.linspace(.001,min(1.2,14/R),14),np.linspace(min(1.2,14/R),3.14,8)[1:]];B=base([R],th)[:,:,0];C=cform(m,np.full(len(th),R),th,B);need=[]
        for i in range(len(th)):
            c=C[i];ok=KM+1
            for K1 in range(KM-1,-1,-1):
                h=np.where(m.k>K1)[0];A=c[np.ix_(range(5),h,range(5),h)].reshape(5*len(h),-1);d=1/np.sqrt(abs(np.diag(A)));l=np.linalg.eigvalsh(A*d[:,None]*d)[0]
                if l<=1e-3: break
                ok=K1
            need.append(ok)
        ee=eps(np.full(3,R),np.array([0,1.57,3.14]));print('r=%7.2f eps(0,90,180 deg) %.2f %.2f %.2f  r^2 Lap eps %.2g %.2g %.2g ; smallest K1 by angle: '%(R,*ee[0],*ee[3])+' '.join(map(str,need)))
