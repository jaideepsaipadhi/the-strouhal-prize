"""917: the constants of the abstract part v = J z.  The quadratic form
     M(z) = |z|_+^2 + KS int v.S v - int ( Waa a^2 + Wbb b^2 + Wcc chi^2 + 2 Wac a chi + sum_k wt_k |v_k|^2 ) ,     v = curl chi ,  (a, b) = (chi_y, -chi_x) its steady part ,  v~ its oscillating part
     With XY = c2,r1 in the environment the term  - int_{r > r1} (weight of |grad phi_s|^2 in the reserve) (d_x d_y psi_s)^2 / c2  is added (for the test fields: a bound of d_1 sigma_1 by the strong norm) ; with XX = 1 also the same term with d_x^2 psi_s.
     ( for r > TH0 the part  2 S_12 psi_y d_x(eps phi)  of v.Sv is multiplied by th(r) = 1 - S5(ln(r/TH0)/ln(TH1/TH0)) : it is the only one that does not become small far out, and what is left out is small after an integration by parts )
 at a point, with the conventions of form.py, its change if the flow is replaced by polynomials, and majorants on complex ellipses.  Same interfaces as cform (form.py), form_err and form_val (formerr.py), so that cell3.py can be used for M (cellm.py).
 The coefficients of the reserve are  1-ETA (of nu|grad z|^2)  and  1-DEL (of eps|grad phi|^2) of the environment:  ETA=.7 DEL=.8 mean  eta = .3 , delta = .2 .  CELL: the data of the current cell:  P (4, n, n): Legendre coefficients in (rho, theta) of the weights Waa, Wbb, Wcc r^2, Wac r  (w917.py), box = (ln ra, h1, th0, h2), wt (for the harmonics k = 0..5, wt[0] = 0), pf (factor of the first eps-term) ; g, ch: growth of the polynomials and of the trigonometric functions on the ellipses (set by cellm.py)."""
import os,numpy as np
from form import Modes,base,Om,KB,nu,eps,eps2,E_,ETA,DEL,C0,CH,GAM,KP,AL,RAL,GX
from formerr import Q,unit
KS=E_('KS',0.);TH0,TH1=[float(v) for v in os.environ.get('THR','1e4,1e6').split(',')];XY,XYR=[float(v) for v in os.environ.get('XY','0,250').split(',')];XX=int(os.environ.get('XX','0'));ET,DL=1-ETA,1-DEL;CELL=dict(P=np.zeros((4,1,1)),box=(0.,1.,0.,1.),wt=np.zeros(6),pf=1.,en=1.,g=(1.,1.),ch=1.)
from numpy.polynomial.legendre import legvander
def weights(r,th):
    """Waa, Wbb, Wcc r^2, Wac r at points: per d rho d theta the form is  Waa (r a)^2 + Wbb (r b)^2 + (Wcc r^2) chi^2 + 2 (Wac r) (r a) chi"""
    P=CELL['P'];x0,h1,t0,h2=CELL['box'];n=P.shape[1];return np.einsum('kij,pi,pj->kp',P,legvander(2*(np.log(r)-x0)/h1-1,n-1),legvander(2*(th-t0)/h2-1,n-1))
def wmax():
    """bounds of the weights on the current ellipse"""
    P=abs(CELL['P']);i=np.arange(P.shape[1]);return np.einsum('kij,i,j->k',P,CELL['g'][0]**i,CELL['g'][1]**i)
def cform(m,r,th,B,maps=False):
    n=len(r);N=m.N;I=np.eye(N);f=np.einsum('ikn,kt->int',B,m.ph,optimize=True).real;pr,pt,hrr,hrt,htt=f[:5];R=r[:,None];Ur,Ut=pt/R,-pr/R;Srr,Srt=hrt,.5*(htt-hrr);W=-hrr-htt;w=(nu/r**2)[:,None,None];cl=CELL
    MUr,MUt,MSr,MSt,MW=[m.M(a) for a in (Ur,Ut,Srr,Srt,W)];o=None;J=np.broadcast_to(I,(n,N,N))
    def mul(A,q): return [None if a is None else A@a for a in q]
    def plus(*Q_):
        out=[]
        for i in range(6): t=[q[i] for q in Q_ if q[i] is not None];out.append(sum(t[1:],t[0]) if t else None)
        return out
    sc=lambda c,q:[None if a is None else c*a for a in q];C=np.zeros((n,6,N,6,N))
    def add(P,q,c=1.):
        for i in range(6):
            if P[i] is None: continue
            Pt=np.swapaxes(P[i],-1,-2)
            for j in range(6):
                if q[j] is None: continue
                v=.5*c*(Pt@q[j]);C[:,i,:,j]+=v;C[:,j,:,i]+=np.swapaxes(v,-1,-2)
    H1,H2,H3=[J,o,o,-J,o,o],[o,J,o,o,-J,o],[o,o,J,J,o,o];p1,p2,ps=[o,o,o,J,o,o],[o,o,o,o,J,o],[o,o,o,o,o,J];en=cl['en']
    add(H1,H1,ET*en*w);add(H2,H2,2*ET*en*w);add(H3,H3,ET*en*w);c0=np.diag((C0*en)*(m.k>0)+CH*m.g*m.k*Om);add(p1,mul(c0,p1));add(p2,mul(c0,p2))
    UHr=plus(mul(MUr,H2),mul(MUt,H3));UHt=sc(-1.,plus(mul(MUr,H1),mul(MUt,H2)));c1,c2,c3=p1,p2,ps
    if GAM: c1,c2=plus(p1,mul(m.H,p1)),plus(p2,mul(m.H,p2))
    P0=(m.k==0)*1.;two=AL and r.max()>RAL;PH=None
    Gr=plus(mul(m.D,p2),UHr,sc(-1.,mul(MSr,p2)),mul(MSt,p1));Gt=plus(sc(-1.,mul(m.D,p1)),UHt,sc(-1.,mul(MSt,p2)),sc(-1.,mul(MSr,p1)));ph=plus(mul(m.D,ps),mul(MUr,p1),mul(MUt,p2));pht=plus(Gr,sc(-.5,mul(MW,p1)));phr=plus(sc(-1.,Gt),sc(.5,mul(MW,p2)))
    for tau,ev,pf in [(m.tau,eps(r,th),cl['pf'])]+([(P0,eps2(r,th),1.)] if two else []):
        T=lambda q:[None if a is None else a*tau for a in q];TL=lambda q:[None if a is None else tau[:,None]*a for a in q];e,er,et=[v[:,None,None]*np.ones((n,1,1)) for v in ev[:3]];h,hr,ht=T(ph),T(phr),T(pht);add(hr,hr,(DL*pf-KP)*e);add(ht,ht,(DL*pf-KP)*e);PH=(h,hr,ht)
        c1=plus(c1,sc(-1.,TL(plus(sc(er,h),sc(e,hr)))));c2=plus(c2,sc(-1.,TL(plus(sc(et,h),sc(e,ht)))));c3=plus(c3,sc(-1.,TL(sc(e,h))))
    if KS: add(c2,mul(MSr,c2),KS);add(c1,mul(MSr,c1),-KS);add(c1,mul(MSt,c2),-2*KS)
    if KS and r.max()>TH0:                                                                # steady harmonic alone (N = 1)
        assert N==1;x=np.clip(np.log(r/TH0)/np.log(TH1/TH0),0,1);k_=(KS*x**3*(10-15*x+6*x*x))[:,None,None];s_,c_=np.sin(th)[:,None,None],np.cos(th)[:,None,None];S12=2*s_*c_*Srr[:,:1,None]+(c_*c_-s_*s_)*Srt[:,:1,None];gy=plus(sc(s_,p1),sc(c_,p2));dh=lambda q:sc(-1.,q);h1_=plus(c1,sc(-1.,p1));h2_=plus(c2,sc(-1.,p2));hx=plus(sc(-c_,h1_),sc(s_,h2_));add(gy,hx,-2*k_*S12)            # c = grad(psi - eps phi):  h_x = - (c - grad psi)_x
    S_=lambda q:[None if a is None else P0[:,None]*a for a in q];cs=[S_(q) for q in (c1,c2,c3)]
    if abs(cl['P']).max()>0:
        Wa,Wb,Wc,Wx=weights(r,th)[:,:,None,None];s_,c_=np.sin(th)[:,None,None],np.cos(th)[:,None,None];a_=plus(sc(s_,cs[0]),sc(c_,cs[1]));b_=plus(sc(-c_,cs[0]),sc(s_,cs[1]));add(a_,a_,-Wa);add(b_,b_,-Wb);add(cs[2],cs[2],-Wc);add(a_,cs[2],-2*Wx)
    if XY and r.min()>=XYR*(1-1e-9):
        s_,c_=np.sin(th)[:,None,None],np.cos(th)[:,None,None];T0=lambda q:[None if a is None else a*P0 for a in q];q1,q2,h1_,h2_,h3_=[T0(q) for q in (p1,p2,[J,o,o,o,o,o],[o,J,o,o,o,o],[o,o,J,o,o,o])];gy=plus(sc(s_,q1),sc(c_,q2));gr_=plus(sc(s_,h1_),sc(c_,h2_),sc(-1.,gy));gt_=plus(sc(c_,q1),sc(s_,h2_),sc(-s_,q2),sc(c_,h3_));gx=plus(sc(c_,gr_),sc(-s_,gt_));wx=DL*cl['pf']*eps(r,th)[0]*np.ones(n)+(DL*eps2(r,th)[0]*np.ones(n) if two else 0.);add(gx,gx,-(wx/XY/r**2)[:,None,None]);q0_=plus(sc(c_,q1),sc(-s_,q2)) if XX else None
        if XX: er_=plus(sc(c_,h1_),sc(-s_,h2_),sc(-1.,q0_));et_=plus(sc(-s_,q1),sc(c_,h2_),sc(-c_,q2),sc(-s_,h3_));gxx=plus(sc(c_,er_),sc(-s_,et_));add(gxx,gxx,-(wx/XY/r**2)[:,None,None])          # gx = r^2 d_x d_y psi
    if np.max(cl['wt'])>0 and N>1:
        w_=np.sqrt(np.asarray(cl['wt']))[m.k];O_=lambda q:[None if a is None else w_[:,None]*a for a in q]
        for q in (c1,c2): q=O_(q);add(q,q,-1.)
    if maps: return C,[np.stack([np.zeros((n,N,N)) if a is None else np.broadcast_to(a,(n,N,N)) for a in q],2) for q in PH]
    return C
def _maps(F,ep,ep2,DN,Q_=True):
    """bounds of the maps phi, phi_rho, phi_theta and c1, c2, c3 ; F(i): (bound, error) of the i-th field"""
    p1,p2,ps=unit(3),unit(4),unit(5);H1,H2,H3=unit(0)+p1,unit(1)+p2,unit(2)+p1;Ut,Ur=F(0),F(1);Sr,hr,ht=F(3),F(2),F(4);St=(.5*(hr[0]+ht[0]),.5*(hr[1]+ht[1]));W=(hr[0]+ht[0],hr[1]+ht[1]);g=1+GX if DN else 1.
    UHr=Ur*H2+Ut*H3;UHt=Ur*H1+Ut*H2;ph=DN*ps+Ur*p1+Ut*p2;pht=DN*p2+UHr+Sr*p2+St*p1+.5*(W*p1);phr=DN*p1+UHt+St*p2+Sr*p1+.5*(W*p2);c1,c2,c3=g*p1,g*p2,1.*ps
    for i,q in enumerate((ep,ep2)):
        if q is None: continue
        e0,er,et=q[:3];h=(ph,phr,pht) if i==0 else (Ur*p1+Ut*p2,UHt+St*p2+Sr*p1+.5*(W*p2),UHr+Sr*p2+St*p1+.5*(W*p1));c1=c1+er*h[0]+e0*h[1];c2=c2+et*h[0]+e0*h[2];c3=c3+e0*h[0]
    return ph,phr,pht,c1,c2,c3,Sr,St
def form_err(v,e,r0,ep,KF=0.,ep2=None,gm=GX,Tf=0.,h=(0.,0.),gf=0.,kq=1e-3,cr=None,sn=1.,comm=True):
    """form(true flow) >= form(polynomials) - sum E_ij |u_i||u_j|"""
    assert cr is None;E=np.zeros((6,6));F=lambda i:(v[i],e[i]);cl=CELL;DN=5*Om if comm else 0.;ph,phr,pht,c1,c2,c3,Sr,St=_maps(F,ep,ep2,DN)
    def lin(P,q,c=1.): M=np.outer(P.v,q.e)+np.outer(P.e,q.v)+np.outer(P.e,q.e);E[:]+=abs(c)*.5*(M+M.T)
    def quad(q,c): E[:]+=c*np.outer(q.e,q.e)
    for q,pf in ((ep,cl['pf']),(ep2,1.)):
        if q is None or DL*pf<=KP: continue
        for g in (phr,pht): quad(g,DL*pf*q[0]*(DL*pf/KP-1))
    if KS: lin(c2,Sr*c2,KS);lin(c1,Sr*c1,KS);lin(c1,St*c2,2*KS)
    if KS and r0>.9*TH0: g_=unit(3)+unit(4);lin(g_,(Sr[0]+St[0],Sr[1]+St[1])*(c1+c2+g_),2*KS)
    if abs(cl['P']).max()>0:
        g0=cl['g'];cl['g']=(1.,1.);W=wmax();cl['g']=g0;ab=c1+c2;lin(ab,ab,W[0]+W[1]);lin(c3,c3,W[2]);lin(ab,c3,2*W[3])
    if np.max(cl['wt'])>0 and comm: lin(c1,c1,np.max(cl['wt']));lin(c2,c2,np.max(cl['wt']))
    if Tf: quad(ph,Tf*(2/kq+1));quad(phr,Tf*gf*h[0]**2*(1+1/kq));quad(pht,Tf*gf*h[1]**2*(1+1/kq))
    return E
def form_val(v,w,ep,ep2=None,DN=5*Om,gm=GX,Tf=0.,h=(0.,0.),gf=0.,cr=None,comm=True):
    """upper bounds of the norms of the blocks of C~(x) (without the parts that do not depend on x) for complex x"""
    V=np.zeros((6,6));cl=CELL;DN=DN if comm else 0.;ph,phr,pht,c1,c2,c3,Sr,St=[q.v if isinstance(q,Q) else q[0] for q in _maps(lambda i:(v[i],0.),ep,ep2,DN)];e_=np.eye(6);H1,H2,H3=e_[0]+e_[3],e_[1]+e_[4],e_[2]+e_[3]
    def add(P,q,c): M=np.outer(P,q);V[:]+=abs(c)*.5*(M+M.T)
    for a,c in ((H1,1),(H2,2),(H3,1)): add(a,a,ET*cl['en']*c*w)
    for q,pf in ((ep,cl['pf']),(ep2,1.)):
        if q is None: continue
        add(phr,phr,DL*pf*q[0]);add(pht,pht,DL*pf*q[0])
    add(ph,ph,Tf);add(phr,phr,Tf*gf*h[0]**2);add(pht,pht,Tf*gf*h[1]**2)
    if KS: add(c2,c2,KS*Sr);add(c1,c1,KS*Sr);add(c1,c2,2*KS*St)
    if KS and w<nu/(.9*TH0)**2*4: g_=e_[3]+e_[4];add(g_,cl['ch']**4*(c1+c2+g_),8*KS*(Sr+St))              # 8: |S5| on the ellipses used (|Im x| < 1/2) is at most 4
    if abs(cl['P']).max()>0: W=wmax();ab=cl['ch']*(c1+c2);add(ab,ab,W[0]+W[1]);add(c3,c3,W[2]);add(ab,c3,2*W[3])
    if XY and w<=nu/(XYR*.95)**2: g_=e_[3]+e_[4];gx=cl['ch']**2*(e_[0]+2*e_[1]+e_[2]+2*g_);add(gx,gx,(DL*cl['pf']*ep[0]+(DL*ep2[0] if ep2 is not None else 0.))*(1+XX)/XY*w/nu)
    if np.max(cl['wt'])>0 and comm: add(c1,c1,np.max(cl['wt']));add(c2,c2,np.max(cl['wt']))
    return V
