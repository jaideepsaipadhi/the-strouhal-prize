"""909, Lemma E: the far region r > R by hand.  Computes the constants K1..K12 of the proof at r = R, 10 R, ... from the explicit wake (wake9.py), and the resulting lower bound
   Q_{r>R}(psi) >= A a^2 + B b^2 - 2 C a b ,   a^2 = nu int |D^2 psi|^2 ,  b^2 = int eh |grad phi|^2 .          usage: tail9.py R"""
import os,sys;HERE=os.path.dirname(os.path.abspath(__file__));sys.path.insert(0,HERE)
import numpy as np,wake9
from numpy.polynomial.legendre import leggauss
nu,ETA,DEL=.04,.3,.2;AL,RAL=20.,400.;z=np.load(HERE+'/wake_constants.npz');q=z['q'];wk=wake9.Wake(int(z['N']),q[0],{2:q[1],4:q[3]},{2:q[2],4:q[4]});gx,gw=leggauss(24)
def eh(r): s=np.log(r/RAL);p=np.exp(.8*s);return 4.25+AL*(p-1-.8*s),AL*.8*(p-1)/r,AL*.64*p/r**2                 # eh, eh', Laplace eh   (r > 400)
def flow(r,th):
    """perturbation u = U - e1 of the uniform stream: u1, u2, their gradient, grad W   at (r, th)"""
    S,T=np.sqrt(r)*np.cos(th/2),np.sqrt(r)*np.sin(th/2);d1=[(1,0),(0,1),(2,0),(1,1),(0,2)];d3=[(3,0),(1,2),(2,1),(0,3)];L=dict(zip(d1+d3,wk.Lall(S[None],T[None],d1+d3)));f={d:(wk.P(S[None],T[None],*d)+L[d])[0] for d in d1};L={k:v[0] for k,v in L.items()}
    fr=(S*f[1,0]+T*f[0,1])/2;ft=(-T*f[1,0]+S*f[0,1])/2;frr=(S*S*f[2,0]+2*S*T*f[1,1]+T*T*f[0,2])/4+fr/2;ftt=(T*T*f[2,0]-2*S*T*f[1,1]+S*S*f[0,2])/4-fr/2;frt=(-S*T*f[2,0]+(S*S-T*T)*f[1,1]+S*T*f[0,2])/4+ft/2
    a,b,c=(frr-fr)/r**2,(frt-ft)/r**2,(ftt+fr)/r**2;C,Sn=np.cos(th),np.sin(th);pr,pt=fr/r,ft/r;pxx=C*C*a-2*C*Sn*b+Sn*Sn*c;pyy=Sn*Sn*a+2*C*Sn*b+C*C*c;pxy=C*Sn*(a-c)+(C*C-Sn*Sn)*b
    La=L[2,0]+L[0,2];Ls=L[3,0]+L[1,2];Lt=L[2,1]+L[0,3];Wr,Wt=-((S*Ls+T*Lt)/2-La)/(4*r*r),-(-T*Ls+S*Lt)/2/(4*r*r)
    return dict(W=-(a+c),u1=Sn*pr+C*pt,u2=-(C*pr-Sn*pt),u1x=pxy,u1y=pyy,u2x=-pxx,u2y=-pxy,Wx=C*Wr-Sn*Wt,Wy=Sn*Wr+C*Wt)
def consts(r):
    t0=1/np.sqrt(r);k=np.r_[0,np.arange(1,13)*.25*t0,np.pi*0+t0*3*1.3**np.arange(1,200)];k=np.r_[k[k<np.pi*.9],np.pi*.95,np.pi];th=np.concatenate([(p+q_)/2+(q_-p)/2*gx for p,q_ in zip(k[:-1],k[1:])]);w=np.concatenate([(q_-p)/2*gw for p,q_ in zip(k[:-1],k[1:])]);mn=np.minimum(th,np.pi-th)
    F=flow(r,th);x,y=r*np.cos(th),r*np.sin(th);rho=np.sqrt(x*x+y**(10/3));e,e1,e2=eh(r);I=lambda g:(g*mn*w).sum();s=np.hypot(F['u1x'],.5*(F['u1y']+F['u2x']));Sm=abs(F['u1y']+F['u2x']);K={}
    K['m']=abs(F['u1']).max();K['1']=(abs(F['u1'])*rho**.6).max()*r**-.4;K['2']=np.sqrt(r*r/e*I(Sm**2*rho**1.2));K['3']=np.sqrt(r*r*I(F['W']**2));K['3x']=np.sqrt(e*r**1.2*I(F['W']**2));K['3e']=e1*r*r/e*I(abs(F['W']));K['4']=np.sqrt(r*r*e*I(F['Wx']**2*rho**1.2));K['5']=r*r/e*I(abs(F['u1x']));K['6']=4*e*s.max();K['7']=np.sqrt(r*r*e*I(F['Wy']**2));K['8']=e*(abs(F['Wx'])*rho**.6).max()
    K['9']=1.01*e1;K['e1']=e1/np.sqrt(e);K['e2']=e2*r/np.sqrt(e);K['10']=np.sqrt(r*r*r**.8/e*I(F['u1y']**2));K['11']=r**.4*(abs(F['u2y'])*rho**.6).max();K['12']=r**.4*abs(F['u2']).max()/np.sqrt(nu);K['k']=np.sqrt(r**.8/e);K['P']=.5*r*r*e2/e
    # products with |psi_x| <= (|phi| + |u2 psi_y|)/(1-m): the parts with u2 psi_y
    K['s2']=(Sm*abs(F['u2'])*rho**1.2).max();K['s3']=np.sqrt(e)*(abs(F['W']*F['u2'])*rho**.6).max();K['s3e']=np.sqrt(r*r/e*I((e1*F['W']*F['u2'])**2*rho**1.2));K['s5']=2*(abs(F['u1x'])*F['u2']**2*rho**1.2).max();K['s7']=e*(abs(F['Wy']*F['u2'])*rho**.6).max();K['s10']=r**.4*(abs(F['u1y']*F['u2'])*rho**.6).max()
    return K
def bound(R,show=False):
    """lower bound of Lemma 5: returns the 2x2 matrix P and Db, Da:  Q >= (b,a) P (b,a)^T ,  (int r^.8 psi_xy^2)^(1/2) <= Db b + Da a"""
    T=[consts(R*10.**j) for j in range(0,7)]
    if show:
        print('constants at r = R, 10 R, 100 R, 1000 R (all must decrease):')
        for k in T[0]: v=[t[k] for t in T];print('  K_%-3s '%k+' '.join('%.3e'%a for a in v[:4])+('' if all(b<=a*(1+1e-9) for a,b in zip(v[:-1],v[1:])) else '   INCREASING'))
    K={k:max(t[k] for t in T) for k in T[0]};c=1/(1-K['m'])
    # D <= Db b + Da a + K11' G ,  G <= 5 (D + 3 a)
    al=c*(K['11']+c*K['s10']);Db=c*(K['k']+c*K['10']);Da=c*K['12'];f=1/(1-5*al);Gb,Ga=5*Db*f,5*(Da+3)*f;Db,Da=Db+al*Gb,Da+al*Ga
    M=np.zeros((2,2));v=lambda b,a:np.array([b,a]);G,D,bb,aa=v(Gb,Ga),v(Db,Da),v(1,0),v(0,1);add=lambda k,p,q_:M.__iadd__(k*.5*(np.outer(p,q_)+np.outer(q_,p)))
    add(2*K['1'],G,D);add(c*K['2'],bb,G);add(c*K['s2'],G,G);add(c*K['3'],bb,bb);add(c*K['3e'],bb,bb);add(K['3x'],bb,D);add(c*K['s3'],bb,G);add(c*K['s3e'],bb,G);add(K['4'],bb,G);add(2*c*c*K['5'],bb,bb);add(c*c*K['s5'],G,G);add(K['6'],aa,aa);s2n=np.sqrt(2*nu)
    add(s2n*c*K['7'],aa,bb);add(s2n*c*K['s7'],aa,G);add(s2n*K['8'],aa,G);add(2*s2n*K['e1'],aa,bb);add(s2n*K['e2'],aa,bb);add(K['9'],aa,aa)
    P=np.diag([1-DEL-K['P'],1-ETA])-M                                          # Q >= (b,a) P (b,a)^T
    if show: print('main part %.4f b^2 + %.4f a^2 ;  perturbation at most %.4f b^2 + %.4f a b + %.4f a^2 ;  so Q >= %.4f (a^2 + b^2)'%(1-DEL-K['P'],1-ETA,M[0,0],2*M[0,1],M[1,1],np.linalg.eigvalsh(P)[0]))
    return P,Db,Da,c
def corner(R,t1,P=None):
    """Q_{r>R} >= corner(R,t1) psi(R,t1)^2  (0 < t1 < pi/2).  Flux function S = y for y < y1 = R sin t1 and = y1 above, up to x = X0; then S = y1 min(1, y/Y(x)), Y = y1 (x/X0)^.6.  With s = curl S = (S_y, -S_x):
       int_circle psi_y S_theta d theta = - int s.grad psi_y <= K1^(1/2) (int r^.8 psi_xy^2)^(1/2) + K2^(1/2) |psi_yy|_2 ,  K1 = int S_y^2 r^-.8 , K2 = int S_x^2 ,   and   psi(R,t1) = int_0^t1 (R cos psi_y - R sin psi_x) d theta"""
    M,Db,Da,c=bound(R)[:4] if P is None else P;y1=R*np.sin(t1);e=eh(R)[0];best=0
    for lam in np.geomspace(.03,3,41):
        X0=max(lam*y1**(5/3),R);K1=y1*(5*(X0**.2-(R*np.cos(t1))**.2)+2.5*X0**.2);K2=.3*y1**3/X0
        vb=np.sqrt(K1)*Db+c*np.sqrt(2*R/e*R*(t1-np.sin(t1)*np.cos(t1))/2);va=np.sqrt(K1)*Da+np.sqrt(K2/nu);v=np.array([vb,va])*(1+1e-3);best=max(best,1/(v@np.linalg.solve(M,v)))
    return best
if __name__=='__main__':
    R=float(sys.argv[1]);P=bound(R,True)
    for t1 in (3/R**.5,10/R**.5,30/R**.5,100/R**.5,.01,.1,1.,1.4): print('theta = %.3g (theta sqrt(R) = %.3g): Q >= %.3g psi^2 ;  for psi = y this is %.4g'%(t1,t1*R**.5,corner(R,t1,P),corner(R,t1,P)*(R*np.sin(t1))**2))
