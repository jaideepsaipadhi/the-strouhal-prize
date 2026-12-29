"""916/917: the constants K1..K12 of tail9.py (909, Lemma 5, the region r > R) as upper bounds for all r >= R at once, from the majorants of maj17.py.
 On a circle  s = r^(1/2) cos(th/2) , t = r^(1/2) sin(th/2) , d th = 2 dt/s.  In the wake (t <= Z sqrt nu) min(th, pi-th) = th <= 2 q t/s , rho <= q2 r ;  outside it only the potential part is left: W = 0 , |u| <= c1/r , |grad u| <= c2/r^2 , rho^0.6 <= 1.001 r.
 usage: tail17.py WAKE R"""
import sys,os;import numpy as np
from maj17 import Maj,Lz,cc,eta,dlt
import tail9
nu=.04;ETA,DEL=.3,.2
def consts(zf,R):
    M=Maj(zf,R);t,s0=M.t,M.s0;q=1+(t[-1]/s0)**2;q2=(1+(4*t[-1]**2*q)**(5/3)*R**(-1/3))**.5;e,e1,e2=tail9.eh(R);c1,c2=M.pot(1),M.pot(2);h=R**-.5;u1,u2=Lz.dy(),Lz.dx()*-1;W=u2.dx()+u1.dy()*-1;E=lambda a,p:M.env(a,p)[0]
    # every function below is (its envelope) x s^-p ; s >= r^(1/2)/q^(1/2) ; the potential part is added
    g=lambda p:q**(p/2);U1=(E(u1,1)*g(1)+c1*h);U2=E(u2,2)*g(2)+c1;Uy=E(u1.dy(),2)*g(2)+c2*h*h*0+c2*h**2;Ux=E(u1.dx(),3)*g(3)+c2*h;Sm=E(u1.dy()+u2.dx(),2)*g(2)+2*c2*h**2;Sx=np.hypot(Ux*h,.5*Sm);w=E(W,2)*g(2);Wx=E(W.dx(),4)*g(4);Wy=E(W.dy(),3)*g(3)          # |u1| <= U1 r^-1/2 , |u2| <= U2/r , |d2 u1| <= Uy/r , |d1 u1| <= Ux r^-3/2 , |d2 u1 + d1 u2| <= Sm/r , |S| <= Sx/r , |W| <= w/r , |d1 W| <= Wx r^-2 , |d2 W| <= Wy r^-3/2
    J=lambda f:float((f*(4*q**1.5*t)*cc).sum())/R                                         # int_wake f(t) th d th <= J(f)
    r=R;p6=q2**.6;K={};mx=lambda f:float(np.max(f));re=r/e                                    # r/e, r^.8/e, e/r and e1 decrease or are bounded by their limits (checked below)
    K['m']=mx(U1)*h;K['1']=mx(U1)*p6*r**-.3+1.001*c1*r**-.4;K['2']=np.sqrt(J(Sm**2)*q2**1.2*r**1.2/e+(2*c2)**2*1.003*np.pi**2/2/e);K['3']=np.sqrt(J(w**2));K['3x']=np.sqrt(e*r**-.8*J(w**2));K['3e']=e1*r/e*J(w);K['4']=np.sqrt(e*r**-.8*J(Wx**2))*p6;K['5']=(J(Ux)*r**.5+c2*np.pi**2/2)/e;K['6']=4*e/r*max(mx(Sx),2**.5*c2/r);K['7']=np.sqrt(e/r*J(Wy**2));K['8']=e*r**-1.4*mx(Wx)*p6
    K['9']=1.01*e1;K['e1']=e1/np.sqrt(e);K['e2']=e2*r/np.sqrt(e);K['10']=np.sqrt(r**.8/e*(J(Uy**2)+c2**2/r**2*np.pi**2/2));K['11']=max(mx(Ux)*p6*r**-.5,1.001*c2*r**-.6);K['12']=mx(U2)*r**-.6/np.sqrt(nu);K['k']=np.sqrt(r**.8/e);K['P']=.5*r*r*e2/e
    K['s2']=max(mx(Sm*U2)*q2**1.2*r**-.8,2*c2*c1*1.003/r);K['s3']=np.sqrt(e)*mx(w*U2)*p6*r**-1.4;K['s3e']=np.sqrt(J((w*U2)**2)*q2**1.2/e*r**-.8)*e1;K['s5']=2*max(mx(Ux*U2**2)*q2**1.2*r**-2.3,c2*c1**2*1.003*r**-2.);K['s7']=e*mx(Wy*U2)*p6*r**-1.9;K['s10']=max(mx(Uy*U2)*p6*r**-1.,c2*c1*1.001*r**-1.6)
    z=R*np.geomspace(1,1e30,3001);a,b,c=tail9.eh(z)
    for n,f in (('r^.8/e',z**.8/a*(1+1e-3*0)),('r^1.2/e r^-..',z**.8/a),('e/r',a/z),('e1',b),('e2 r^2/e',z*z*c/a),('e1 r/e',b*z/a)):
        if not (np.diff(f)<=1e-12*f[1:]).all(): K.setdefault('inc',[]).append((n,float(f.max()/f[0])))
    return K
def bound(zf,R,show=False):
    K=consts(zf,R);up=max([1.]+[v for _,v in K.pop('inc',[])])
    # quantities that contain r^.8/e or e r^-.8 approach a limit: the factor up (largest ratio to the value at R) and 1.02 for the inverse quotient
    lim=float(np.sqrt(20*400**-.8/(tail9.eh(R)[0]*R**-.8)));K0=dict(K)
    for k in ('3x','4','s3','7','8','6'): K[k]*=max(lim,1)**2
    T9=tail9.consts;tail9.consts=lambda r:K
    try: P=tail9.bound(R)
    finally: tail9.consts=T9
    if show:
        T=[T9(R*10.**j) for j in range(7)]
        for k in K: v=max(t[k] for t in T);print('  K_%-3s %.4e   (computed at r = R .. 10^6 R: %.4e , ratio %.3f)'%(k,K[k],v,K[k]/max(v,1e-300)))
        print('factors',up,lim)
    return P
if __name__=='__main__':
    zf,R=sys.argv[1],float(sys.argv[2]);P=bound(zf,R,True);print('Q >= (b,a) P (b,a)^T , P =',P[0].round(5).tolist(),' smallest eigenvalue %.4f'%np.linalg.eigvalsh(P[0])[0],' Db, Da, c',P[1:]);P9=tail9.bound(R);print('floating  P =',P9[0].round(5).tolist())
    for t1 in (173/R**.5,1.05): print('corner term at th = %.4g: %.5g  (floating %.5g)'%(t1,tail9.corner(R,t1,P)*(R*np.sin(t1))**2,tail9.corner(R,t1,P9)*(R*np.sin(t1))**2))
