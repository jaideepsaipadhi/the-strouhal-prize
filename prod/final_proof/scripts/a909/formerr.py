"""916: the price of replacing the flow by polynomials in the form of form.py.
 If the fields of the flow change by at most e (norms of multiplication operators in time), then at every point
    form(true flow) >= form(polynomials) - KG eps (|G_r|^2 + |G_t|^2) - KP eps |grad phi|^2 - KF |phi|^2 - sum_ij E_ij |u_i||u_j| .
 The first three terms are small parts of large positive terms: a product  2 a.da  of a large square with its error is estimated by  k|a|^2 + |da|^2/k , so that its price is quadratic in e.
 Every linear map u -> q(u) of form.py is represented by upper bounds of the norms of its six blocks (v) and of their errors (e)."""
import os,numpy as np
from form import ETA,DEL,C0,GX,Om,RESL,nu,KG,KP
class Q:
    def __init__(s,v=None,e=None): s.v=np.zeros(6) if v is None else np.asarray(v,float);s.e=np.zeros(6) if e is None else np.asarray(e,float)
    def __add__(s,o): return Q(s.v+o.v,s.e+o.e)
    def __rmul__(s,c):
        """c: number or (value, error)"""
        a,b=c if isinstance(c,tuple) else (c,0.);a=abs(a);return Q(a*s.v,a*s.e+b*(s.v+s.e))
def unit(i): v=np.zeros(6);v[i]=1;return Q(v)
def form_err(v,e,r0,ep,KF=0.,ep2=None,gm=GX,Tf=0.,h=(0.,0.),gf=0.,kq=1e-3,cr=None,sn=1.,comm=True):
    """v, e: bounds of  u_r/r, u_t/r, h_rr, h_rt, h_tt, r W_r, r W_t  and of their errors ; r0: smallest radius ; ep: (largest |eps|, |eps_r|, |eps_t|, |lap|) ; ep2: the same for the second multiplier ; KF: part of |phi|^2 that may be used ; Tf, h, gf: penalty of phi in the cell (its error, with the factor kq) ; cr: bound of the derivative of the switch of the exact divergence (None: not there), sn: bound of |sin theta| ; comm=False: steady flow and steady harmonic only, where the multipliers T commute with everything"""
    E=np.zeros((6,6));w=nu/r0**2
    def lin(P,q,c=1.):
        """c P.q : first order in the errors"""
        M=np.outer(P.v,q.e)+np.outer(P.e,q.v)+np.outer(P.e,q.e);E[:]+=abs(c)*.5*(M+M.T)
    def quad(q,c): E[:]+=c*np.outer(q.e,q.e)
    def bil(P,q,c):
        """c |P||q| with norms only (both given as vectors)"""
        M=np.outer(P,q);E[:]+=abs(c)*.5*(M+M.T)
    F=lambda i:(v[i],e[i]);Ut,Ur=F(0),F(1);Sr,hr,ht,Rr,Rt=F(3),F(2),F(4),F(5),F(6);St=(.5*(v[4]+v[2]),.5*(e[4]+e[2]));W=(v[2]+v[4],e[2]+e[4])                                     # u_r = Psi_theta/r , u_theta = - Psi_r
    p1,p2,ps=unit(3),unit(4),unit(5);H1,H2,H3=unit(0)+p1,unit(1)+p2,unit(2)+p1
    lin(p2,Sr*p2);lin(p1,Sr*p1);lin(p1,St*p2,2.)
    UHr=Ur*H2+Ut*H3;UHt=Ur*H1+Ut*H2;Xr=UHr+Sr*p2+hr*p1;Xt=UHt+ht*p2+Sr*p1;lin(gm*p2,Xr);lin(gm*p1,Xt)
    for q in (ep,ep2):
        if q is None: continue
        e0,er,et,el=q;Gr=UHr+Sr*p2+St*p1;Gt=UHt+St*p2+Sr*p1;dphi=Ur*p1+Ut*p2;pht=Gr+.5*(W*p1);phr=Gt+.5*(W*p2);Lam=unit(0)+unit(2);dH=H1+H3;d=DEL if RESL else 0.                # (the parts with d_t contain no flow)
        for g in (Gr,Gt): quad(g,e0*(1-DEL+d)*(1/KG-1))                                    # eps |G + dG|^2 >= (1-KG) eps |G|^2 - (1/KG-1) eps |dG|^2
        lin(W*p1,W*p1,.25*e0);lin(W*p2,W*p2,.25*e0)
        if RESL: [quad(g,DEL*e0*(1+2*DEL/KP)) for g in (phr,pht)]                             # - DEL eps |grad phi|^2 : half of KP
        # phi enters where eps varies: - el/2 |phi|^2 + phi (et W q1 - er W q2) - w el Lam phi ; Yr = eps pht + et phi , Yt = -(eps phr + er phi)
        if el+er+et>0:
            assert KF>0;quad(dphi,.5*el+el**2/KF);WQ=et*(W*p1)+er*(W*p2)+(w*el)*Lam;quad(WQ,2/KF);bil(dphi.e,WQ.v+WQ.e,1.)
        # viscous part
        lin(Lam,2*e0*(Sr*dH)+4*e0*(St*H2)+e0*(Rt*p1)+e0*(Rr*p2),w);bil(Lam.v,2*er*phr.e+2*et*pht.e,w);lin(Lam,er*(Ur*Lam)+et*(Ut*Lam),.5*w)
        # commutator with T : 2 |X| |Y|
        for X,g,ec in ((Xr,pht,et),(Xt,phr,er)) if comm else ():
            quad(X,2*e0/KP);bil(X.v+X.e,e0*g.e+ec*dphi.e,2.)
            if ec: quad(X,8*ec**2/KF)
    if cr is not None:                                                                           # the exact divergence of form.py (CHI) ; |chi| <= 1
        mu=lambda a,b:(a[0]*b[0],a[0]*b[1]+a[1]*b[0]+a[1]*b[1]);pl=lambda *q:(sum(a[0] for a in q),sum(a[1] for a in q));eh=[a+b for a,b in zip(ep,ep2)];g_=sn*p1+p2;gr_=sn*unit(0)+unit(1)+g_;gt_=p1+sn*unit(1)+sn*p2+unit(2);gx=gr_+sn*gt_;ph=Ur*p1+Ut*p2;pht=UHr+Sr*p2+St*p1+.5*(W*p1);phr=UHt+St*p2+Sr*p1+.5*(W*p2);u1=(0.,e[0]+e[1])
        Fr=pl(((cr*W[0]+Rr[0])*eh[0]+W[0]*eh[1],(cr*W[1]+Rr[1])*eh[0]+W[1]*eh[1]))*ph+((W[0]*eh[0],W[1]*eh[0])*phr);Ft=(Rt[0]*eh[0]+W[0]*eh[2],Rt[1]*eh[0]+W[1]*eh[2])*ph+(W[0]*eh[0],W[1]*eh[0])*pht
        S11=pl(Sr,St);bil(g_.v,g_.v,S11[1]+cr*u1[1]);bil(g_.v,gx.v,2*u1[1]);lin(g_,Fr+sn*Ft);lin((W[0]*eh[0],W[1]*eh[0])*ph,gx)
    if Tf:                                                                                       # Tf ( |phi|^2 - gf (h1^2 |phi_r|^2 + h2^2 |phi_t|^2) ) - Tf |Pi phi|^2
        quad(dphi,Tf*(2/kq+1));quad(phr,Tf*gf*h[0]**2*(1+1/kq));quad(pht,Tf*gf*h[1]**2*(1+1/kq))
    return E
def form_val(v,w,ep,ep2=None,DN=5*Om,gm=GX,Tf=0.,h=(0.,0.),gf=0.,cr=None,comm=True):
    """upper bounds V_ij of the norms of the blocks of the matrix C~(x) (without the parts that do not depend on x) for complex x, from bounds v of the fields, w of nu/r^2 and ep, ep2 of the weights there"""
    V=np.zeros((6,6));e_=np.eye(6);p1,p2,ps=e_[3],e_[4],e_[5];H1,H2,H3=e_[0]+p1,e_[1]+p2,e_[2]+p1
    def add(P,q,c): M=np.outer(P,q);V[:]+=abs(c)*.5*(M+M.T)
    Ut,Ur,hr,Sr,ht,Rr,Rt=v;St=.5*(hr+ht);W=hr+ht
    for a,c in ((H1,1),(H2,2),(H3,1)): add(a,a,(1-ETA)*c*w)
    add(p2,p2,Sr);add(p1,p1,Sr);add(p1,p2,2*St);UHr=Ur*H2+Ut*H3;UHt=Ur*H1+Ut*H2;Xr=UHr+Sr*p2+hr*p1;Xt=UHt+ht*p2+Sr*p1;add(p2,Xr,gm);add(p1,Xt,gm)
    for q,D in ((ep,DN),(ep2,0.)):
        if q is None: continue
        e0,er,et,el=q;Gr=D*p2+UHr+Sr*p2+St*p1;Gt=D*p1+UHt+St*p2+Sr*p1;ph=D*ps+Ur*p1+Ut*p2;pht=Gr+.5*W*p1;phr=Gt+.5*W*p2;Lam=e_[0]+e_[2];dH=H1+H3;d=DEL if RESL else 0.
        add(Gr,Gr,e0*(1-DEL+d));add(Gt,Gt,e0*(1-DEL+d));add(p1,p1,.25*e0*W*W);add(p2,p2,.25*e0*W*W);add(ph,ph,.5*el+Tf);add(ph,p1,et*W);add(ph,p2,er*W);add(Lam,2*e0*Sr*dH+4*e0*St*H2+e0*Rt*p1+e0*Rr*p2+2*er*phr+2*et*pht+el*ph,w);add(Lam,Lam,.5*w*(er*Ur+et*Ut))
        if comm: add(Xr,e0*pht+et*ph,2);add(Xt,e0*phr+er*ph,2)
        c=(d+KP)*e0;add(phr,phr,c+Tf*gf*h[0]**2);add(pht,pht,c+Tf*gf*h[1]**2)
    if cr is not None:
        eh=[a+b for a,b in zip(ep,ep2)];g_=p1+p2;gx=e_[0]+2*e_[1]+e_[2]+2*g_;ph=Ur*p1+Ut*p2;pht=UHr+Sr*p2+St*p1+.5*W*p1;phr=UHt+St*p2+Sr*p1+.5*W*p2;u1=Ur+Ut+(w/nu)**.5                       # u1 = (U_1 - 1)/r
        add(g_,g_,Sr+St+cr*u1);add(g_,gx,2*u1);add(g_,((cr*W+Rr+Rt)*eh[0]+W*(eh[1]+eh[2]))*ph+W*eh[0]*(phr+pht),1.);add(gx,W*eh[0]*ph,1.)
    return V
def diagonal(E,s):
    """sum E_ij |u_i||u_j| <= sum D_i |u_i|^2  with the scales s (any positive numbers)"""
    return E@s/s
