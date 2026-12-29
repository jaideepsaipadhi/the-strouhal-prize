"""917: majorants of the explicit steady wake for ALL r >= R at once (R >= R0 = 201,300, where the steady flow is the formula of 914 section 5).
 In parabolic coordinates x + i y = (s + i t)^2 the stream function is 2 s t + P + L ,  L = sum s^-n ln^j(s) l_nj(t) for 0 <= t <= Z sqrt(nu) , zero beyond.
 Every derivative of L with respect to x, y is a finite sum of terms  s^-a ln^b(s) c_ab(t)  (1/(s^2+t^2) is expanded in t^2/s^2 ; the rest is below 1e-40).  With its leading power a0,  s^a0 |sum| <= sum_ab sup_{s >= s0} s^(a0-a) ln^b(s) |c_ab(t)|.
 P is a sum of terms Re or Im of c zeta^-n (ln zeta - i pi/2)^j , zeta^2 = x + i y ;  d/dz = (1/(2 zeta)) d/dzeta , so its derivatives are bounded by powers of r and ln r in every direction.
 usage: maj17.py WAKE R      prints the constants"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a908')
import numpy as np;from far9 import *
from math import factorial
MT=8                                                                                      # terms of the expansion of 1/r
class Alg:
    """sums of  c s^i t^k h^m L_pq ,  h = 1/(4 r) ,  L_pq = d_s^p d_t^q L :  {(i,k,m,p,q): c}"""
    def __init__(a,d): a.d={k:v for k,v in d.items() if v}
    def __add__(a,b): d=dict(a.d);[d.__setitem__(k,d.get(k,0)+v) for k,v in b.d.items()];return Alg(d)
    def __mul__(a,c): return Alg({k:v*c for k,v in a.d.items()})
    def mono(a,i,k,m=0): return Alg({(I+i,K+k,M+m,p,q):v for (I,K,M,p,q),v in a.d.items()})
    def dx(a):
        o={}
        def ad(k,v): o[k]=o.get(k,0)+v
        for (i,k,m,p,q),v in a.d.items():
            if i: ad((i,k,m+1,p,q),2*i*v)
            if k: ad((i,k,m+1,p,q),-2*k*v)
            if m: ad((i+2,k,m+2,p,q),-16*m*v);ad((i,k+2,m+2,p,q),16*m*v)
            ad((i+1,k,m+1,p+1,q),2*v);ad((i,k+1,m+1,p,q+1),-2*v)
        return Alg(o)
    def dy(a):
        o={}
        def ad(k,v): o[k]=o.get(k,0)+v
        for (i,k,m,p,q),v in a.d.items():
            if i: ad((i-1,k+1,m+1,p,q),2*i*v)
            if k: ad((i+1,k-1,m+1,p,q),2*k*v)
            if m: ad((i+1,k+1,m+2,p,q),-32*m*v)
            ad((i,k+1,m+1,p+1,q),2*v);ad((i+1,k,m+1,p,q+1),2*v)
        return Alg(o)
Lz=Alg({(0,0,0,0,0):1})
class Maj:
    def __init__(M,zf,R):
        z=dict(np.load(zf));M.W,M.p0,M.Lf,_,_,_=build(z);M.R=float(R);M.s0=np.sqrt(M.R-float(tg[-1])**2);M.t=tg.astype(float);M.D={}
    def der(M,p,q):
        if (p,q) not in M.D: M.D[p,q]=M.Lf[q] if p==0 else M.der(p-1,q).ds()
        return M.D[p,q]
    def ser(M,a):
        """series {(power of 1/s, power of ln s): values on the grid of t}"""
        o={}
        for (i,k,m,p,q),v in a.d.items():
            for l in range(MT+1 if m else 1):                                             # h^m = (4 s^2)^-m (1 + t^2/s^2)^-m
                c=LD(v)*LD((-1)**l*factorial(m+l-1)//(factorial(l)*factorial(m-1)) if m else 1)/LD(4)**m*tg**(k+2*l)
                for (a_,b),w in M.der(p,q).d.items(): key=(a_-i+2*m+2*l,b);o[key]=o.get(key,0)+c*w
        return o
    def env(M,a,a0,s0=None):
        """bound of s^a0 |a| for all s >= s0, on the grid of t ; and the leading part alone"""
        s0=s0 or M.s0;o=0*M.t;l=0*M.t;ln=np.log(s0)
        for (p,b),w in M.ser(a).items():
            w=abs(w).astype(float);e=p-a0
            if e<=0 and (e<0 or b>0):
                assert w.max()<1e-9,('leading power',p,b,w.max());continue
            if e==0: l=l+w;o=o+w;continue
            sx=max(s0,np.exp(b/e));o=o+w*sx**-e*np.log(sx)**b
        return o,l
    def pot(M,d,r=None):
        """bound of  r^(d) |D^d P| (D^d: any derivative of order d with respect to x, y), for all radii >= r"""
        r=r or M.R;out=0.
        for kind,n,j,co in M.W.H:
            co=abs(-2*float(M.p0)/np.pi if (n,j)==(0,1) else float(co));T={(n,j):1.}         # terms zeta^-n l^j
            for _ in range(d):
                Q={}
                for (n_,j_),v in T.items():                                               # d/dz = (1/(2 zeta)) d/dzeta
                    Q[n_+2,j_]=Q.get((n_+2,j_),0)+.5*n_*v
                    if j_: Q[n_+2,j_-1]=Q.get((n_+2,j_-1),0)+.5*j_*v
                T=Q
            for (n_,j_),v in T.items():
                e=n_/2-d;l=np.hypot(.5*np.log(r),np.pi/2);assert e>0 or (e==0 and j_==0) or v==0,(n_,j_)
                if v: assert e==0 or l>j_/(2*e)*1. or j_==0;out+=co*v*r**-e*l**j_
        return out
cc=np.zeros(NG+1);th_=np.pi*np.arange(NG+1)/NG                                               # Clenshaw-Curtis weights on [0, Z sqrt nu]
for k_ in range(NG+1): cc[k_]=(1 if k_ in (0,NG) else 2)/NG*(1-sum((1 if 2*q==NG else 2)/(4*q*q-1)*np.cos(2*q*th_[k_]) for q in range(1,NG//2+1)))
cc=cc[::-1]*float(Z*sq)/2
eta,dlt=.3,.2;gg=(eta*float(nu))**-.5                                                       # |grad^2 psi|_2 <= gg y
def e0(r): v=np.maximum(np.asarray(r,float)/400,1);return 20*(v**.8-1-.8*np.log(v))
def e0p(r): v=np.maximum(np.asarray(r,float)/400,1);return 16*(v**.8-1)                      # r eps0'
def mbar(R,pm,r1=250.,XX=1e30,n=400001):
    """bounds m(x) y of the mean of psi_y over 0 < y < Y(x), Y = max(|x|,R)^(1/2): for x >= R (on a grid), for r1 < |x| < R, for |x| < r1.   pm: lower bound of p (Lemma 5) for r > r1"""
    E=lambda r:4.25*pm+e0(r);x=np.geomspace(R,XX,n);Y=x**.5;f1,f2=1/(Y*dlt*E(x)),1/(4*Y**3);up=lambda f:np.r_[np.cumsum((f[:-1]*np.diff(x))[::-1])[::-1],0.]+f[-1]*x[-1]*4         # upper sums (decreasing functions) ; beyond XX: they fall faster than x^-1.25
    m=(up(f1)**.5*2**.5+up(f2)**.5*gg)/2**.5;zz=np.linspace(r1,R,200001);m1=m[0]+((1/(dlt*E(zz[:-1])))@np.diff(zz)/R**.5)**.5;return x,m,m1,m1+R**-.25*(2*r1)**.5*gg/2
def farwake(M,show=False,pm=.67):
    """the wake term 2 d_1((1-K) (u1 a - u2 b)) , K = 1 for r < R , 0 for r > 3 R:  (tensor in L^2, force in L^1_x L^2_y) per unit of y"""
    R=M.R;u1,u2=Lz.dy(),Lz.dx()*-1;q=1+M.t[-1]**2/M.s0**2;E=lambda r:4.25*pm+e0(r);x,m,m1,m2=mbar(R,pm);kap=float((e0p(x)/E(x)).max());c1,c2=M.pot(1),M.pot(2);cu=M.env(u1,1)[0].max()+c1*R**-.5;c_2=M.env(u2,2)[0].max()+c1;assert (np.diff(E(x)/x)<=0).all()
    T=2*dlt**-.5*((1+kap)*(cu+c_2*R**-.5)*(E(R)/R)**.5+1.01*c_2/E(R)**.5)+2.02*c_2**2*2*np.log(R)/R*gg
    dK=1.875/np.log(3);A=2**.5*((4*cu**2/dlt)*(1/E(x[:-1]))@np.diff(np.log(x))+4*c1**2/dlt/E(R)*(2/R+2/R)+1/E(x[-1])*100)**.5
    I=lambda f,w:float(np.sqrt(4*q*((f*f*w)*cc).sum()));w1=M.env(u1,1)[0];wx=M.env(u1.dx(),3)[0];one=0*M.t+1;mx=np.maximum(2*M.t*q**.5,1);h=lambda w:(2*(I(wx,w)+dK*I(w1,w)),2*I(wx,w));a,b=h(one);k=int(np.searchsorted(x,3*R))
    dx=np.diff(x);f=m[:-1]*x[:-1]**-1.25;B1=a*(f[:k]@dx[:k])+b*(f[k:]@dx[k:]);a,b=h(mx);B2=((a*a-b*b)*(1/R-1/(3*R))+b*b/R)**.5*gg/2**.5
    ho=2*(c2+dK*c1);C=2*m[0]*ho*(np.pi/2)**.5*2*R**-.5+(2*np.pi/R)**.5*ho*m1+500*ho*(2/(3*R**3))**.5*m2+2**.5*ho*(4/R)**.5*gg/2**.5
    if show: print('far wake: tensor %.3f ; force: u1 psi_xy %.3f , wake %.3f + %.3f , potential part %.3f ; m(R) %.3f , %.3f , %.3f ; r E_r/E <= %.3f'%(T,A,B1,B2,C,m[0],m1,m2,kap))
    return T,A+B1+B2+C
def farwake12(M,show=False,pm=.67):
    """the same for the other component (1-K)(u1 b + u2 a) (e1 x e2 + e2 x e1):  tensor -(u1 psi_x) + u1 d_x(E phi) - u2 d_y(E phi) , and u2 psi_y as a force (d_2((1-K) u2 psi_y) , d_1((1-K) u2 psi_y))"""
    R=M.R;u1,u2=Lz.dy(),Lz.dx()*-1;q=1+M.t[-1]**2/M.s0**2;E=lambda r:4.25*pm+e0(r);x,m,m1,m2=mbar(R,pm);kap=float((e0p(x)/E(x)).max());c1,c2=M.pot(1),M.pot(2);cu=M.env(u1,1)[0].max()+c1*R**-.5;c_2=M.env(u2,2)[0].max()+c1;yu=M.env(u1.mono(1,1)*2,0)[0].max()+c1
    T=2**.5*dlt**-.5*((1+kap)*(cu+c_2*R**-.5)*(E(R)/R)**.5+1.01*(2*yu+c_2)/E(R)**.5)+1.5*c_2*cu*R**-.5*2*np.log(R)/R**.5*gg*0+2**.5*1.01*cu*R**-.5*c_2/R*2*np.log(R)*R**.0*gg          # last: u1 u2 psi_y in psi_x = (phi - u2 psi_y)/(1+u1), |psi_y / r|: logarithmic Hardy inequality
    dK=1.875/np.log(3);I=lambda f,w:float(np.sqrt(4*q*((f*f*w)*cc).sum()));one=0*M.t+1;mx=np.maximum(2*M.t*q**.5,1);F=[]
    for D,c in ((u2.dy(),3),(u2.dx(),4)):                                                 # |D u2| <= .. x^(-c/2) in the wake ; K' u2 <= dK/r |u2|
        w=M.env(D,c)[0]*R**(-(c-3)/2)+dK*M.env(u2,2)[0]*R**-.5;f=I(w,one)*(m[:-1]*x[:-1]**-1.25)@np.diff(x)+I(w,mx)*R**-.5*gg/2**.5
        ho=c2+dK*c1;C=2*m[0]*ho*(np.pi/2)**.5*2*R**-.5+(2*np.pi/R)**.5*ho*m1+500*ho*(2/(3*R**3))**.5*m2+2**.5*ho*(4/R)**.5*gg/2**.5
        o=c_2*(4/R)**.5*gg if c==3 else 2**.5*c_2*(4/R/(dlt*E(R)))**.5;F.append(f+C+o)
    if show: print('far wake, component 12: tensor %.3f (norm of the whole tensor) , forces %.3f %.3f ; |u1 y| <= %.3f'%(T,F[0],F[1],yu))
    return T,F[0],F[1]
def strain(M,show=False,pm=.99,dec=100.):
    """2 int (1-th) S12 psi_y d_x(E phi) <= C3 y^2 ,  th = 1 for r < R , 0 for r > dec R"""
    R=M.R;q=1+M.t[-1]**2/M.s0**2;S=(Lz.dy().dy()+Lz.dx().dx()*-1)*.5;yS=S.mono(1,1)*2;yS1=S.dx().mono(1,1)*2;x,m,m1,m2=mbar(R,.67);E=lambda r:4.25+e0(r);c2,c3=M.pot(2),M.pot(3);s1=M.env(yS,1)[0].max()+c2*R**-.5;dT=1.875/np.log(dec)
    i=2*s1*R**-.5*2*2**.5/dlt/pm;I=lambda f,w:float(np.sqrt(4*q*((f*f*w)*cc).sum()));f=M.env(yS1,3)[0]+dT*M.env(yS,1)[0];one=0*M.t+1;mx=np.maximum(2*M.t*q**.5,1)      # |y [..]| <= f(t) x^(-3/2) in the wake
    k1=I(f,one)*(((E(x)*x**-2.5*m*m)[:-1]@np.diff(x)))**.5;k2=I(f,mx)*(E(R)*R**-2.)**.5*gg/2**.5
    # potential part: |y S12|, |y d1 S12| <= c/r , c/r^2 ;  |psi_y| <= m + max(|y|,Y)^(1/2) N/2^(1/2)
    g=c3+dT*c2;r=np.geomspace(R,1e30,200001);k3=g*m2*(2*np.pi*(E(r)*r**-3)[:-1]@np.diff(r))**.5;k4=g*(E(R)/R**2)**.5*(4/R)**.5*R**.5*gg;ii=2*2*dlt**-.5/pm**.5*(k1+k2+k3+k4)
    if show: print('strain: %.4f + %.3f x ( %.4f + %.4f + %.4f + %.4f )'%(i,2*2*dlt**-.5/pm**.5,k1,k2,k3,k4))
    return i+ii
if __name__=='__main__':
    M=Maj(sys.argv[1],float(sys.argv[2]));R=M.R;t=M.t;q=float((1+M.t[-1]**2/M.s0**2))
    u1,u2=Lz.dy(),Lz.dx()*-1;S12=(u1.dy()+u2.dx())*.5;print('R = %.6g , s0 = %.5g'%(R,M.s0))
    for n,a,a0 in (('u1',u1,1),('u2',u2,2),('d1 u1',u1.dx(),3),('d2 u1',u1.dy(),2),('S12',S12,2),('y S12',S12.mono(1,1)*2,1),('y d1 S12',S12.dx().mono(1,1)*2,3),('W',(u2.dx()+u1.dy()*-1),2)):
        o,l=M.env(a,a0);I=lambda f:float(np.sqrt(4*(f*f*cc).sum()));print('%-9s s^%d |.|: max %.6g (leading %.6g) ; ( int_wake |.|^2 dy )^(1/2) x^%.2f: %.6g (leading %.6g)'%(n,a0,o.max(),l.max(),a0/2-.25,I(o)*q,I(l)))
    for d in (1,2,3): print('potential part: |D^%d P| r^%d <= %.6g'%(d,d,M.pot(d)))
    A=farwake(M,True);print('Lemma 9A: tensor %.3f y , force %.3f y'%A);farwake12(M,True);print('Lemma 7: C3 = %.3f'%strain(M,True))
