"""923: the angular map  Theta(rho,x) = C ((1-d) x + d sinh(g x)/g) , Theta(rho,1) = pi , C^-2 = 1/2.2^2 + r^2/(4(r+100)) , d = 0.02 , in ball arithmetic: bounds of the factors that connect derivatives in (rho,x) with derivatives in (rho,theta).
   k = 1/Theta_x , m = Theta_xx/Theta_x , H = Theta_rho/Theta_x , h1 = Theta_rho,x/Theta_x ;  for a function S(rho,x):
   S_t = k S_x , S_tt = k^2 (S_xx - m S_x) , S_rt = k (S_rho,x - H S_xx - (h1 - H m) S_x) , S_r = S_rho - H S_x , S_rr = S_rho,rho - 2 H S_rho,x + H^2 S_xx - h2 S_x , h2 = Theta_rho,rho/Theta_x - 2 H h1 + H^2 m ."""
import numpy as np
from flint import arb
def mag(v): return float(abs(v).upper())*(1+1e-15)
def geom(r):
    """C and g (balls)"""
    d=arb(2)/100;C_=1/(1/(arb(22)/10)**2+r*r/(4*(r+100))).sqrt();K=(arb.pi()/C_-(1-d))/d;f=lambda g:g.sinh()/g;m=arb(float((2*K).log().mid()));
    for _ in range(80): m=arb(float((m-(f(m)-K.mid())/(m.cosh()/m-m.sinh()/m**2)).mid()))
    w=float(K.rad())/float((m.cosh()/m-m.sinh()/m**2).mid())*1.01+1e-14
    while not f(arb(float(m.mid())-w))<K: w*=1.5                                             # f increases: the root lies in m +- w
    while not f(arb(float(m.mid())+w))>K: w*=1.5
    return C_,arb(float(m.mid()),w)
def factors(r,h,xs):
    """for the ring r .. r e^h and the x-intervals [xs[i],xs[i+1]]: arrays  k, Theta_x, m0 (value of m in the middle), |m-m0|, |H|, |h1-Hm|, |h2|, |m|"""
    R=arb(r)*(arb(h)/2).exp();R=arb(float(R.mid()),float(R.mid())*(np.exp(h/2)-1)*1.0001);C_,g=geom(R);d=arb(2)/100;S0,H0=g.sinh(),g.cosh();s1=H0/g-S0/g**2;s2=S0/g-2*H0/g**2+2*S0/g**3
    f=R*R*(R+200)/(8*(R+100)**2);C1=-C_**3*f;C2=-3*C_*C_*C1*f-C_**3*R*R*(R*R+300*R+40000)/(8*(R+100)**3);K1=-arb.pi()*C1/(d*C_**2);K2=-arb.pi()/d*(C2/C_**2-2*C1*C1/C_**3);g1=K1/s1;g2=(K2-s2*g1*g1)/s1;out=[];Cm,gm=geom(arb(float(r*np.exp(h/2))))
    for x0,x1 in zip(xs[:-1],xs[1:]):
        x=arb((x0+x1)/2,(x1-x0)/2*1.0002);S,H_=(g*x).sinh(),(g*x).cosh();Tx=C_*((1-d)+d*H_);Txx=C_*d*g*S;a0=(1-d)*x+d*S/g;a1=x*H_/g-S/g**2;a2=x*x*S/g-2*x*H_/g**2+2*S/g**3
        Tr=C1*a0+C_*d*g1*a1;Txr=C1*((1-d)+d*H_)+C_*d*g1*x*S;Trr=C2*a0+2*C1*d*g1*a1+C_*d*(g2*a1+g1*g1*a2);H=Tr/Tx;m=Txx/Tx;h1=Txr/Tx;xm=arb((x0+x1)/2);m0=float((d*gm*(gm*xm).sinh()/((1-d)+d*(gm*xm).cosh())).mid())
        out.append([mag(1/Tx),mag(Tx),m0,mag(m-m0),mag(H),mag(h1-H*m),mag(Trr/Tx-2*H*h1+H*H*m),mag(m)])
    return np.array(out).T
LD=np.longdouble
def point(u,x):
    """the same factors (signed) at the points rho = u , x (arrays that broadcast), extended precision: k, Theta_x, m, H, h1 - H m, h2"""
    r=np.exp(u);d=LD('0.02');pi=LD('3.14159265358979323846264338327950288');C=1/np.sqrt(1/LD('2.2')**2+r*r/(4*(r+100)));f=r*r*(r+200)/(8*(r+100)**2);C1=-C**3*f;C2=-3*C*C*C1*f-C**3*r*r*(r*r+300*r+40000)/(8*(r+100)**3)
    K=(pi/C-(1-d))/d;K1=-pi*C1/(d*C*C);K2=-pi/d*(C2/C**2-2*C1*C1/C**3);g=np.log(np.maximum(2*K,3));g=g+np.log(g)
    for _ in range(60): g=g-(np.sinh(g)/g-K)/(np.cosh(g)/g-np.sinh(g)/g**2)
    s1=np.cosh(g)/g-np.sinh(g)/g**2;s2=np.sinh(g)/g-2*np.cosh(g)/g**2+2*np.sinh(g)/g**3;g1=K1/s1;g2=(K2-s2*g1*g1)/s1;S,H_=np.sinh(g*x),np.cosh(g*x)
    Tx=C*((1-d)+d*H_);Txx=C*d*g*S;a0=(1-d)*x+d*S/g;a1=x*H_/g-S/g**2;a2=x*x*S/g-2*x*H_/g**2+2*S/g**3;Tr=C1*a0+C*d*g1*a1;Txr=C1*((1-d)+d*H_)+C*d*g1*x*S;Trr=C2*a0+2*C1*d*g1*a1+C*d*(g2*a1+g1*g1*a2);H=Tr/Tx;m=Txx/Tx;h1=Txr/Tx
    return 1/Tx,Tx,m,H,h1-H*m,Trr/Tx-2*H*h1+H*H*m
def dmat(s):
    """differentiation matrix of the nodes s"""
    n=len(s);W=np.array([1/np.prod(s[a]-np.delete(s,a)) for a in range(n)],LD);D=np.array([[W[b]/W[a]/(s[a]-s[b]) if a!=b else LD(0) for b in range(n)] for a in range(n)],LD);return D-np.diag(D.sum(1))
