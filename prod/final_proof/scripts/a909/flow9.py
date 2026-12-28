"""915: the orbit of 914 at arbitrary points, in the format of flow.py :  base9(r, th) -> (7, KB+1, n, m) complex:
   Psi_r, Psi_th/r, Psi_rr, (Psi_th/r)_r, Psi_thth/r^2 + Psi_r/r, W_r, W_th/r      (W = - Laplace Psi, U = (Psi_th/r, -Psi_r))
 and the new (smooth) functionals in the format of modefun.py.       env FLOW9 = files (splines on the map RCMAP=-1; explicit tails of the harmonics 1-3 absorbed), WAKE9 = wake constants (explicit steady part with its switches)"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np
from scipy.interpolate import BSpline
MC1,MCA,MCD=2.2,100.,.02;nu=.04
def cmap2(rho): r=np.exp(rho);a=MCA;w=1/MC1**2+r*r/(4*(r+a));w1=r*r*(r+2*a)/(4*(r+a)**2);w2=r*r*(r*r+3*a*r+4*a*a)/(4*(r+a)**3);return w**-.5,-.5*w**-1.5*w1,.75*w**-2.5*w1**2-.5*w**-1.5*w2
def gsol(K):
    b=np.log(2*K*np.log(2*K*np.maximum(np.log(2*K),1)))
    for _ in range(80):
        db=(np.sinh(b)/b-K)/((b*np.cosh(b)-np.sinh(b))/b**2);b=b-db
        if abs(db).max()<1e-14: break
    return b
def fwd(rho,z):
    """Theta, Theta_x, Theta_xx, Theta_rho, Theta_rho x, Theta_rho rho at (rho[l], z[l,:])"""
    c,c1,c2=[v[:,None] for v in cmap2(rho)];d=MCD;K=(np.pi/c-(1-d))/d;g=gsol(K);G1=-np.pi*c1/c**2;G2=np.pi*(2*c1**2/c**3-c2/c**2);sh,ch=np.sinh(g),np.cosh(g);p1=(g*ch-sh)/g**2;p2=sh/g-2*(g*ch-sh)/g**3;g1=G1/(d*p1);g2=(G2/d-p2*g1**2)/p1
    S,H=np.sinh(g*z),np.cosh(g*z);q=S/g;N=g*z*H-S;qg=N/g**2;qgg=z*z*S/g-2*N/g**3;L=(1-d)*z+d*q;Lx=(1-d)+d*H;return c*L,c*Lx,c*d*g*S,c1*L+c*d*qg*g1,c1*Lx+c*d*z*S*g1,c2*L+2*c1*d*qg*g1+c*d*(qgg*g1**2+qg*g2)
def inv(rho,th):
    c=cmap2(rho)[0][:,None];d=MCD;g=gsol((np.pi/c-(1-d))/d);y=th/c;x=np.minimum(np.minimum(y/(1-d),np.arcsinh(g*y/d)/g),1.)
    for _ in range(60):
        dx=((1-d)*x+d*np.sinh(g*x)/g-y)/((1-d)+d*np.cosh(g*x));x=x-dx
        if abs(dx).max()<1e-15: break
    return np.clip(x,0,1)
class Spl:
    """tensor splines  c[i, line, j, component]  with the parity of the harmonics k_of[component]"""
    def __init__(s,c,rk,nxi,p,kof):
        s.p=p;s.n=c.shape[0];s.top=rk[-1];kn=np.log(rk);t=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];NX=nxi+p;nx=NX-2;s.tx=np.r_[[0.]*p,np.linspace(0,1,nxi+1),[1.]*p];s.NX=NX;F=np.zeros((c.shape[1],c.shape[0],c.shape[3],NX));je,jo=np.r_[-1,np.arange(nx),-1],np.r_[0,np.arange(nx),nx-1]
        for a,k in enumerate(kof): j=je if k%2==0 else jo;ok=j>=0;F[:,:,a,ok]=c[:,:,j[ok],a].transpose(1,0,2)
        s.B=[BSpline(t,F.reshape(c.shape[1],-1),p)];s.B+=[s.B[0].derivative(d) for d in (1,2)];s.sh=(c.shape[0],c.shape[3],NX);s.X=[BSpline(s.tx,np.eye(NX),p)];s.X+=[s.X[0].derivative(d) for d in (1,2)]
    def polar(s,rho,th,lap=False,val=False):
        """psi_r, psi_t, psi_rr, psi_rt, psi_tt (polar derivatives in rho = ln r, theta) : (5, fields, components, n, m) ; lap: only psi_rr + psi_tt"""
        x=inv(rho,th);_,tx,txx,tr,trx,trr=fwd(rho,x);t=1/tx;o=np.zeros((1 if lap else 5 if not val else 6,)+s.sh[:2]+th.shape)
        for l in np.where(np.exp(rho)<=s.top*(1+1e-12))[0]:
            R=[b(min(rho[l],b.t[-1])).reshape(s.sh) for b in s.B];X=[b(x[l]) for b in s.X];D=lambda a,b:R[a]@X[b].T;T,tt,Tr,Trx,Trr=t[l],txx[l],tr[l],trx[l],trr[l];P1=D(0,1)
            rr=D(2,0)-2*Tr*T*D(1,1)+(Tr*T)**2*D(0,2)+(-Tr**2*T**3*tt+(2*Tr*T*Trx-Trr)*T)*P1;ttv=T*T*D(0,2)-T**3*tt*P1
            if lap: o[0][:,:,l]=rr+ttv;continue
            pt=T*P1;o[0][:,:,l]=D(1,0)-Tr*pt;o[1][:,:,l]=pt;o[2][:,:,l]=rr;o[3][:,:,l]=T*D(1,1)-Tr*T*T*D(0,2)+(-T*T*Trx+Tr*T**3*tt)*P1;o[4][:,:,l]=ttv
            if val: o[5][:,:,l]=D(0,0)
        return o
KB=int(os.environ.get('KB','5'));_S=None;_W=None;_z=None;R1_=1000.                          # beyond R1_ the switches of the explicit part are 1
def _load():
    global _S,_W,_z
    if _S is None:
        _S=[]
        for f in os.environ['FLOW9'].split(','):
            z=np.load(f);c=z['c'][:1];m=min(c.shape[3],2*KB+1);kof=[(a+1)//2 for a in range(m)];_S.append((f,Spl(c[...,:m].astype(float),z['rk'],int(z['nxi']),int(z['PD']),kof)))
        sys.path.insert(0,HERE+'/../a908');from wakeorb import wake,_Part
        _z=dict(np.load(os.environ['WAKE9']));_W=wake(_z);nl=int(_z['nlow']);_z['parts']=[(_Part(_W,0,nl),float(_z['rm1']),float(_z['be1'])),(_Part(_W,nl+1,99),float(_z['rm']),float(_z['be']))]
def _cx(q):
    """(components, n, m), time functions 1, sqrt2 cos k tau, sqrt2 sin k tau -> complex harmonics 0..KB"""
    o=np.zeros((KB+1,)+q.shape[1:],complex);o[0]=q[0]
    for k in range(1,min(KB,(q.shape[0]-1)//2)+1): o[k]=(q[2*k-1]-1j*q[2*k])/2**.5
    return o
def _wake3(r,th):
    """explicit steady part (without y): Psi_rho, Psi_th, Psi_rho rho, Psi_rho th, Psi_thth and (W_r, W_th/r)"""
    R=np.broadcast_to(r[:,None],th.shape);S,T=np.sqrt(R)*np.cos(th/2),np.sqrt(R)*np.sin(th/2);d1=[(1,0),(0,1),(2,0),(1,1),(0,2)];d3=[(3,0),(1,2),(2,1),(0,3)];L=dict(zip(d1+d3,_W.Lall(S,T,d1+d3)));f={d:_W.P(S,T,*d)+L[d] for d in d1}
    fr=(S*f[1,0]+T*f[0,1])/2;ft=(-T*f[1,0]+S*f[0,1])/2;frr=(S*S*f[2,0]+2*S*T*f[1,1]+T*T*f[0,2])/4+fr/2;ftt=(T*T*f[2,0]-2*S*T*f[1,1]+S*S*f[0,2])/4-fr/2;frt=(-S*T*f[2,0]+(S*S-T*T)*f[1,1]+S*T*f[0,2])/4+ft/2
    La=L[2,0]+L[0,2];Ls=L[3,0]+L[1,2];Lt=L[2,1]+L[0,3];return fr,ft,frr,frt,ftt,-((S*Ls+T*Lt)/2-La)/(4*R*R),-(-T*Ls+S*Lt)/2/(4*R*R)
def _switched(rho,th,lap=False):
    """explicit steady part  ka1 Psi_low + ka2 Psi_high : polar derivatives (as Spl.polar) or only its Laplacian times r^2"""
    from scipy.special import erfc
    r=np.exp(rho);R=np.broadcast_to(r[:,None],th.shape);o=np.zeros((1 if lap else 5,)+th.shape)
    for W,rm,be in _z['parts']:
        i=np.where(rho>np.log(rm)-6.2/be)[0]
        if len(i)==0: continue
        x=be*(rho[i]-np.log(rm));k=(.5*erfc(-x))[:,None];k1=(be/np.pi**.5*np.exp(-x*x))[:,None];k2=-2*x[:,None]*be*k1;Ri,t=R[i],th[i];S,T=np.sqrt(Ri)*np.cos(t/2),np.sqrt(Ri)*np.sin(t/2);d=[(0,0),(1,0),(0,1),(2,0),(1,1),(0,2)];L=dict(zip(d,W.Lall(S,T,d)));f={q:W.P(S,T,*q)+L[q] for q in d}
        fr=(S*f[1,0]+T*f[0,1])/2;La=(L[2,0]+L[0,2])*Ri/4
        if lap: o[0][i]+=k2*f[0,0]+2*k1*fr+k*La;continue
        ft=(-T*f[1,0]+S*f[0,1])/2;frr=(S*S*f[2,0]+2*S*T*f[1,1]+T*T*f[0,2])/4+fr/2;frt=(-S*T*f[2,0]+(S*S-T*T)*f[1,1]+S*T*f[0,2])/4+ft/2;ftt=La-frr
        o[:,i]+=np.stack([k1*f[0,0]+k*fr,k*ft,k2*f[0,0]+2*k1*fr+k*frr,k1*ft+k*frt,k*ftt])
    return o
def base9(r,th):
    _load();r=np.asarray(r,float);th=np.asarray(th,float);th=np.broadcast_to(th,(len(r),th.shape[-1])).copy();rho=np.log(r);R=r[:,None];far=r>=R1_
    if far.any() and not far.all(): o=np.zeros((7,KB+1)+th.shape,complex);o[:,:,far]=base9(r[far],th[far]);o[:,:,~far]=base9(r[~far],th[~far]);return o
    P=np.zeros((5,KB+1)+th.shape,complex)
    def lp(ro,t):
        q=_cx(sum(s.polar(ro,t,lap=True)[0][0] for f,s in _S))
        if not far.any(): q[0]+=_switched(ro,t,True)[0]
        return q
    for f,s in _S: q=s.polar(rho,th)[:,0];P+=np.stack([_cx(q[a]) for a in range(5)])
    # vorticity gradient (without the base stream; beyond R1_ without the explicit part): differences of fourth order at fixed theta / rho
    h=1e-3;c=[(-2,1/12),(-1,-2/3),(1,2/3),(2,-1/12)];w=lambda ro,t:-lp(ro,t)/np.exp(2*ro)[:,None];Wr=sum(a*w(rho+j*h,th) for j,a in c)/h/R;da=np.minimum(2e-3*cmap2(rho)[0][:,None]*np.ones_like(th),np.maximum(np.pi-th,1e-9)/4);da=np.minimum(da,np.maximum(th,1e-9)/4);Wt=sum(a*w(rho,th+j*da) for j,a in c)/da/R
    i3,i5=R**-3.,R**-5.;s_,c_=np.sin(th),np.cos(th);b=(R-3*i3+2*i5,R+9*i3-10*i5,R-27*i3+50*i5);P[0,0]+=b[1]*s_;P[1,0]+=b[0]*c_;P[2,0]+=b[2]*s_;P[3,0]+=b[1]*c_;P[4,0]-=b[0]*s_;Wv=lambda q:(24*q**-5.-48*q**-7.);Wr[0]+=(-120*R**-6.+336*R**-8.)*s_;Wt[0]+=Wv(R)*c_/R
    if far.all(): q=_wake3(r,th);P[:,0]+=np.stack(q[:5]);Wr[0]+=q[5];Wt[0]+=q[6]
    else: P[:,0]+=_switched(rho,th)
    pr,pt,prr,prt,ptt=P;return np.stack([pr/R,pt/R,(prr-pr)/R**2,(prt-pt)/R**2,(ptt+pr)/R**2,Wr,Wt])
class ModeFun9:
    """functionals e_i(z) = nu int chi om_i om from the files MODES9 (harmonics 0-2 and 3-5, with the cut-off 'chi')"""
    def __init__(s,files,gfile,brel=.45,marg=.029):
        s.n=35;s.lam=np.load(gfile)['lam'][:35];s.beta=np.maximum(marg-s.lam*(1+brel),marg/2);s.S=[]
        for f in files:
            z=np.load(f);kof=[k for k in z['ks'] for _ in ((0,) if k==0 else (0,1))];s.S.append((np.array([0 if k==0 else 2*k-1+a for k in z['ks'] for a in ((0,) if k==0 else (0,1))]),Spl(z['c'][:35].astype(float),z['rk'],int(z['nxi']),int(z['PD']),kof)))
            if 'chi' in z.files: s.a,s.b=np.log(z['chi'])
        s.H=1+max(ix.max() for ix,_ in s.S)
    def chi(s,rho): x=np.clip((rho-s.a)/(s.b-s.a),0,1);return 1-x**3*(10-15*x+6*x*x)
    def __call__(s,rr,tt,H):
        r=np.unique(rr);n=len(r);th=tt.reshape(n,-1);rho=np.log(r);F=np.zeros((len(rr),6,H,s.n))
        if rho.min()>=s.b: return F.reshape(len(rr),6*H,s.n)
        L=np.zeros((s.n,s.H)+th.shape)
        for ix,S in s.S: L[:,ix]+=S.polar(rho,th,lap=True)[0]
        L=(L*(nu*s.chi(rho)/r**2)[:,None]).reshape(s.n,s.H,-1).transpose(2,1,0);h=min(H,s.H);F[:,0,:h]=L[:,:h];F[:,2,:h]=L[:,:h];return F.reshape(len(rr),6*H,s.n)
