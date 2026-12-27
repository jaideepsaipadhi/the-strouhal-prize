"""909: the computed base flow at arbitrary points.  base(r, th) with r: (n,), th: (n, m) or (m,) -> array (7, KB+1, n, m), complex:
   Psi_r, Psi_th/r, Psi_rr, (Psi_th/r)_r, Psi_thth/r^2 + Psi_r/r, W_r, W_th/r      (W = - Laplace Psi, U = (Psi_th/r, -Psi_r))
 r < 48: Fourier-spline orbit;  r > 48: outer spline solution.        env g6 + ORB, BASE"""
import os,sys
HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE+'/../a894');sys.path.insert(0,HERE+'/../a908');os.chdir(HERE+'/../a908')
os.environ.setdefault('PD','5');os.environ.setdefault('NQ','6')
import numpy as np
from scipy.interpolate import BSpline
from common import gc,padK,SPEC
KB=int(os.environ.get('KB','5'))
_z=np.load(os.environ['ORB']);_K=16;Om=float(_z['Om']);_c=padK(_z['c'],_K)[_K:_K+KB+1];_C=gc._core_for(SPEC%1);_M=_C.M;_m=np.arange(-_M,_M+1);MC=int(os.environ.get('MC','200'));_kp=abs(_m)<=MC
_b=np.load('/tmp/w908/base_%s.npz'%os.environ.get('BASE','p9'));_p=int(_b['tpd']);_kn=np.log(_b['rk']);_n0=int(_b['nxi']);_tx=np.r_[[0.]*_p,np.linspace(0,1,_n0+1),[1.]*_p];_NX=len(_tx)-_p-1;_nx=_NX-2;_S=[]
_je=np.r_[-1,np.arange(_nx),-1];_jo=np.r_[0,np.arange(_nx),_nx-1];_o=0
for _k in range(min(KB+1,len(_b['nend']))):
    _nk=int(_b['nend'][_k]);_tt=np.r_[[_kn[0]]*_p,_kn[:_nk+1],[_kn[_nk]]*_p];_NR=len(_tt)-_p-1;_q=_b['c'][_o:_o+_NR*_nx].reshape(_NR,_nx);_o+=_NR*_nx;_F=np.zeros((_NR,_NX),complex);_j=_je if _k%2==0 else _jo;_ok=_j>=0;_F[:,_ok]=_q[:,_j[_ok]];_S.append((_tt,_F))
def _inner(r,th):
    n,m=th.shape;B=np.zeros((7,KB+1,n,m),complex);E=[np.asarray(_C.basis.eval(r,d)) for d in range(4)];P=[np.einsum('kmj,qj->kmq',_c,e,optimize=True) for e in E]
    for q,b in enumerate((r-2+1/r,1-1/r**2,2/r**3,-6/r**4)): P[q][0,_M+1]+=b/2j;P[q][0,_M-1]-=b/2j
    P=[p[:,_kp] for p in P];mm=_m[_kp];ir=1/r;im=1j*mm[None,:,None];zw=-(P[2]+P[1]*ir+im**2*P[0]*ir**2);zr=-(P[3]+P[2]*ir-P[1]*ir**2+im**2*(P[1]*ir**2-2*P[0]*ir**3))
    L=np.array([P[1],im*P[0]*ir,P[2],im*(P[1]*ir-P[0]*ir**2),im**2*P[0]*ir**2+P[1]*ir,zr,im*zw*ir])
    for j in range(n): B[:,:,j]=np.einsum('ikm,ms->iks',L[:,:,:,j],np.exp(1j*np.outer(mm,th[j])),optimize=True)
    return B
def geo(rho,xi,c0=2.8):
    """angular map of the outer solver at points (rho[i], xi[i,j])"""
    r=np.exp(rho)[:,None];c=c0/np.sqrt(r);tg=np.pi/c;b=np.log(2*tg*np.log(2*tg*np.maximum(np.log(2*tg),1)))
    for _ in range(60):
        f=np.sinh(b)/b-tg;g1=(b*np.cosh(b)-np.sinh(b))/b**2;db=f/g1;b=b-db
        if abs(db).max()<1e-14: break
    sh,ch=np.sinh(b),np.cosh(b);g=sh/b;g1=(b*ch-sh)/b**2;g2=sh/b-2*ch/b**2+2*sh/b**3;b1=g/(2*g1);b2=b1*(g1**2-g*g2)/(2*g1**2)
    c1,c2=-c/2,c/4;z=xi;S,H=np.sinh(b*z),np.cosh(b*z);A=c/b;A1=c1/b-c*b1/b**2;A2=c2/b-2*c1*b1/b**2-c*b2/b**2+2*c*b1**2/b**3
    th=A*S;tx=c*H;txx=c*b*S;txxx=c*b*b*H;tr=A1*S+A*b1*z*H;trx=c1*H+c*b1*z*S;trr=A2*S+2*A1*b1*z*H+A*(b2*z*H+b1**2*z*z*S);return th,tx,txx,tr,trx,trr,A,b
_DS={}                                                                           # radial derivatives of the splines (cache)
def _outer(r,th):
    n,m=th.shape;rho=np.log(r);_,_,_,_,_,_,A,b=geo(rho,0*th);X=np.clip(np.arcsinh(th/A)/b,0,1);B=np.zeros((7,KB+1,n,m),complex);rn=r[:,None]
    def psi(k,rho,X,d1,d2):
        tt,F=_S[k]
        if rho>tt[-1]: return np.zeros(len(X),complex)
        if (k,d1) not in _DS: _DS[k,d1]=BSpline(tt,F,_p).derivative(d1) if d1 else BSpline(tt,F,_p)
        S=BSpline(_tx,_DS[k,d1](rho),_p);return (S.derivative(d2) if d2 else S)(X)
    # polar derivatives by the chain rule through theta = theta(rho, xi):  use second-order formulas for psi and a small centred difference for the vorticity gradient
    def polar(rho,X):
        th_,tx,txx,tr,trx,trr,_,_=geo(rho,X);t=1/tx;out=[]
        for k in range(min(KB+1,len(_S))):
            D={(a,c):np.array([psi(k,rho[i],X[i],a,c) for i in range(len(rho))]) for a in range(3) for c in range(3-a)}
            pt=t*D[0,1];pr=D[1,0]-tr*pt;prr=D[2,0]-2*tr*t*D[1,1]+tr**2*t**2*D[0,2]+(-tr**2*t**3*txx+(2*tr*t*trx-trr)*t)*D[0,1];prt=t*D[1,1]-tr*t**2*D[0,2]+(-t**2*trx+tr*t**3*txx)*D[0,1];ptt=t*t*D[0,2]-t**3*txx*D[0,1];out.append((pr,pt,prr,prt,ptt))
        return out
    P=polar(rho,X);dl=1e-4
    def xi_at(rho,th): _,_,_,_,_,_,A,b=geo(rho,0*th);return np.clip(np.arcsinh(th/A)/b,0,1)
    w=lambda P,r_:[-(p[2]+p[4])/r_**2 for p in P]
    wp,wm=w(polar(rho+dl,xi_at(rho+dl,th)),rn*np.exp(dl)),w(polar(rho-dl,xi_at(rho-dl,th)),rn*np.exp(-dl));da=1e-4/np.sqrt(rn)
    tp,tm=np.minimum(th+da,np.pi),np.maximum(th-da,0);wa,wb=w(polar(rho,xi_at(rho,tp)),rn),w(polar(rho,xi_at(rho,tm)),rn)
    for k,(pr,pt,prr,prt,ptt) in enumerate(P):
        sg=(k==0);B[0,k]=pr/rn+sg*np.sin(th);B[1,k]=pt/rn+sg*np.cos(th);B[2,k]=(prr-pr)/rn**2;B[3,k]=(prt-pt)/rn**2;B[4,k]=(ptt+pr)/rn**2;B[5,k]=(wp[k]-wm[k])/(2*dl)/rn;B[6,k]=(wa[k]-wb[k])/(tp-tm)/rn
    return B
_wk=None;RWK=float(os.environ.get('RWK','1e99'))                                  # RWK: from this radius on the steady part is the explicit wake (wake9.py, constants in wake_constants.npz)
def _wake(r,th):
    """steady part of the seven fields from the explicit expansion"""
    global _wk
    if _wk is None: import wake9;z=np.load(HERE+'/wake_constants.npz');q=z['q'];_wk=wake9.Wake(int(z['N']),q[0],{2:q[1],4:q[3]},{2:q[2],4:q[4]})
    R=np.broadcast_to(np.asarray(r,float)[:,None],th.shape);S,T=np.sqrt(R)*np.cos(th/2),np.sqrt(R)*np.sin(th/2);d1=[(1,0),(0,1),(2,0),(1,1),(0,2)];d3=[(3,0),(1,2),(2,1),(0,3)];L=dict(zip(d1+d3,_wk.Lall(S,T,d1+d3)));f={d:_wk.P(S,T,*d)+L[d] for d in d1}
    fr=(S*f[1,0]+T*f[0,1])/2;ft=(-T*f[1,0]+S*f[0,1])/2;frr=(S*S*f[2,0]+2*S*T*f[1,1]+T*T*f[0,2])/4+fr/2;ftt=(T*T*f[2,0]-2*S*T*f[1,1]+S*S*f[0,2])/4-fr/2;frt=(-S*T*f[2,0]+(S*S-T*T)*f[1,1]+S*T*f[0,2])/4+ft/2
    La=L[2,0]+L[0,2];Ls=L[3,0]+L[1,2];Lt=L[2,1]+L[0,3];return np.array([fr/R+np.sin(th),ft/R+np.cos(th),(frr-fr)/R**2,(frt-ft)/R**2,(ftt+fr)/R**2,-((S*Ls+T*Lt)/2-La)/(4*R*R),-(-T*Ls+S*Lt)/2/(4*R*R)])
def base(r,th):
    r=np.asarray(r,float);th=np.asarray(th,float);th=np.broadcast_to(th,(len(r),th.shape[-1]));i=r<48;B=np.zeros((7,KB+1)+th.shape,complex)
    if i.any(): B[:,:,i]=_inner(r[i],th[i])
    if (~i).any(): B[:,:,~i]=_outer(r[~i],th[~i])
    j=r>=RWK
    if j.any(): B[:,0,j]=_wake(r[j],th[j])
    return B
if __name__=='__main__':
    # check: the two representations against each other at r=46 (overlap 44..48), and strain / vorticity / speed maxima by radius
    r=np.array([45.,47.]);th=np.linspace(.01,3.1,200);a,b=_inner(r,np.broadcast_to(th,(2,200))),_outer(r,np.broadcast_to(th,(2,200)));print('overlap differences by field',' '.join('%.1e'%abs(a[i]-b[i]).max() for i in range(7)))
    tau=2*np.pi*np.arange(48)/48;ph=np.exp(1j*np.outer(np.arange(KB+1),tau))*np.r_[1.,2*np.ones(KB)][:,None]
    print('   r    |S|max  |W|max |U|max   |S|max of the mean flow ; speed amplitude of harmonics 1..5 ; strain amplitude of harmonics 1..5')
    for R in (1.0001,1.1,1.25,1.5,2,2.5,3,4,5,6,8,10,13,17,22,30,40,47.9,60,80,100,130,170,220,300,400,600,1000):
        th=np.r_[np.linspace(0,min(1,20/R),300),np.linspace(min(1,20/R),np.pi,200)];q=base([R],th)[:,:,0];f=np.einsum('iks,kt->ist',q,ph).real;srr,srt=f[3],.5*(f[4]-f[2]);S=np.sqrt(srr**2+srt**2);W=-f[2]-f[4];U=np.hypot(f[0],f[1]);S0=np.sqrt(abs(q[3,0])**2+abs(.5*(q[4,0]-q[2,0]))**2)
        print('%6.1f  %.4f  %.4f  %.3f   %.4f ; '%(R,S.max(),abs(W).max(),U.max(),S0.max())+' '.join('%.1e'%(2*np.sqrt(abs(q[0,k])**2+abs(q[1,k])**2).max()) for k in range(1,KB+1))+' ; '+' '.join('%.1e'%(2*np.sqrt(abs(q[3,k])**2+abs(.5*(q[4,k]-q[2,k]))**2).max()) for k in range(1,KB+1)))
