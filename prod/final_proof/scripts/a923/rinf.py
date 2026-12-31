"""923: the region r > R_inf (Lemmas 12.7 and 13.3 of the paper) in ball arithmetic, for all r >= R at once.
 On r > R:  Q >= (b,a) P (b,a)^T ,  D := (int r^.8 psi_xy^2)^(1/2) <= Db b + Da a ,  N := (int rho^-1.2 psi_y^2)^(1/2) <= 5 D + 15 a ;  the corner constant ;  the strain term.
 Weights:  kR r^.8 <= eh <= Cr r^.8 , r eh' <= .8 Cr r^.8 , r^2 Lap eh = .64 Cr r^.8 ,  Cr = 20 * 400^-.8 , kR = eh(R) R^-.8  (eh r^-.8 increases for r > 522).
 In the wake (t <= 1.6): s^-2 <= q/r , min(theta, pi-theta) <= 2 t/s , d theta = 2 dt/s , rho <= q2 r .   Outside only the potential part is left: W = 0 , |u| <= c1/r , |grad u| <= c2/r^2 , rho^.6 <= 1.0001 r .
 usage: rinf.py DATA R [M]"""
import sys;from wakearb import *
A=arb;t0=time.time();R_=float(sys.argv[2]);w=Wake(np.load(sys.argv[1]),M=int(sys.argv[3]) if len(sys.argv)>3 else 1600).setR(R_);R=A(R_);q=A(w.q);ln=R.log()
eta,dl=A(3)/10,A(2)/10;Cr=20*(-A(8)/10*A(400).log()).exp();v=R/400;eR=A(17)/4+20*((A(8)/10*v.log()).exp()-1-A(8)/10*v.log());kR=eR*(-A(8)/10*ln).exp();Pw=lambda num,den:(A(num)/den*ln).exp()
q2=(1+(A(2)*T0*q)**(A(10)/3)*Pw(-1,3)).sqrt();print('Cr = %.6f , kR = %.6f , q2 = %.5f'%(f_(Cr),f_(kR),f_(q2)));c1,c2=A(w.pot(1)),A(w.pot(2));S,I=w.sup,w.int;pi=A.pi()
h=Pw(-1,2)
# integrals over the angle: int_wake f(t)^p s^-m  min d theta <= 4 q^(1+m/2) r^(-1-m/2) int f^p t dt
def J(a,p,pw,add=0):
    """bound of r^(1+p pw/2) int_wake (|a^w| + add r^(-pw/2))^p min(theta,pi-theta) d theta   (|a^w| <= E s^-pw ; add: the potential part)"""
    if p==1: return 4*q*(q**pw).sqrt()*A(I(a,pw,1,'t'))+4*A(add)*T0**2/2*q
    x=(4*q*q**pw*A(I(a,pw,2,'t'))).sqrt()+(4*q*T0**2/2).sqrt()*A(add);return x**2
SU=lambda a,pw,add=0:A(S(a,pw))*(q**pw).sqrt()+A(add)                                      # r^(pw/2) |a| in the wake
u1x,u1y,u2x,u2y=dx(u1),dy(u1),dx(u2),dy(u2);Sm=lin((1,u1y),(1,u2x));Wx,Wy=dx(W),dy(W);wd=pi**2/4   # int_0^pi min(theta,pi-theta) d theta = pi^2/4
U1=SU(u1,1,c1*h);U2=SU(u2,2,c1);U1x=SU(u1x,3,c2*h);U1y=SU(u1y,2,c2/R);SM=SU(Sm,2,2*c2/R);WW=SU(W,2);WX=SU(Wx,4);WY=SU(Wy,3)
m=U1*h;K={};p6=(q2.log()*A(6)/10).exp();p12=p6**2;mx=lambda a,b:a if a>=b else (b if b>=a else a.union(b));r2=A(2).sqrt();o6=A('1.0001')
sig=mx((U1x**2*Pw(-1,1)+(SM/2)**2).sqrt()/R,r2*c2/R**2)                                     # sigma = (S11^2+S12^2)^(1/2)
K['1']=mx(U1*p6*Pw(-3,10),o6*c1*Pw(-4,10))                                                 # sup |u1| rho^.6 r^-.4
K['2']=((J(Sm,2,2,2*c2/R)*p12*Pw(-6,10)+(2*c2)**2*o6**2*wd*Pw(-8,10))/kR).sqrt()            # ( r^2/eh int (2 S12)^2 rho^1.2 min )^(1/2)
K['3']=(J(W,2,2)/R).sqrt();K['3e']=A(8)/10*Cr/kR*J(W,1,2)/R;K['3x']=(Cr*J(W,2,2)/R).sqrt()
K['4']=(Cr*J(Wx,2,4)*p12*Pw(-1,1)).sqrt()                                                   # r^2 eh rho^1.2 r^(-1-4) = r^-1
K['5']=(J(u1x,1,3,c2*h)*Pw(-13,10)+c2*wd*Pw(-8,10))/kR                                      # r^2/eh int |S11| min
K['6']=4*Cr*sig*Pw(8,10);K['7']=(Cr*J(Wy,2,3)*Pw(-12,10)).sqrt()                            # r^2 eh r^(-1-3) = r^-1.2
K['8']=Cr*WX*p6*Pw(-6,10);K['9']=A(8)/10*Cr*Pw(-2,10)*(1+m+U2/R)
K['e1']=A(8)/10*Cr/kR.sqrt()*Pw(-6,10);K['e2']=A(64)/100*Cr/kR.sqrt()*Pw(-6,10);K['k']=1/kR.sqrt()
K['10']=((J(u1y,2,2,c2/R)/R+c2**2*wd/R**2)/kR).sqrt()                                       # r^2 r^.8/eh int u1y^2 min
K['11']=mx(U1x*p6*Pw(-1,2),o6*c2*Pw(-6,10));K['12']=U2*Pw(-6,10)/nu.sqrt();K['P']=A(32)/100*Cr/kR
K['s2']=mx(SM*U2*p12*Pw(-8,10),2*c2*c1*o6**2/R);K['s3']=Cr.sqrt()*WW*U2*p6*Pw(-1,1);K['s3e']=(A(64)/100*Cr*Cr/kR*J(W,2,2)*U2**2*p12*Pw(-20,10)/R).sqrt()
K['s5']=2*mx(U1x*U2**2*p12*Pw(-23,10),c2*c1**2*o6**2/R**2);K['s7']=Cr*WY*U2*p6*Pw(-11,10);K['s10']=mx(U1y*U2*p6*Pw(-1,1),c2*c1*o6*Pw(-16,10))
for k in K: K[k]=A(mag(K[k]))
print('constants: '+' , '.join('K_%s %.4g'%(k,f_(v)) for k,v in K.items()))
c=1/(1-m);al=c*(K['11']+c*K['s10']);Db=c*(K['k']+c*K['10']);Da=c*K['12'];f=1/(1-5*al);Gb,Ga=5*Db*f,5*(Da+3)*f;Db,Da=Db+al*Gb,Da+al*Ga
print('D <= %.5f b + %.3g a , N <= %.4f b + %.4f a'%(mag(Db),mag(Da),mag(Gb),mag(Ga)))
def form(L):
    """sum of k (p.x)(q.x) as (bb, ab, aa) , x = (b,a)"""
    o=[A(0)]*3
    for k,p,q_ in L: o[0]+=k*p[0]*q_[0];o[1]+=k*(p[0]*q_[1]+p[1]*q_[0]);o[2]+=k*p[1]*q_[1]
    return o
G,D,b,a=(Gb,Ga),(Db,Da),(A(1),A(0)),(A(0),A(1));s2=(2*nu).sqrt()
M=form([(2*K['1'],G,D),(c*K['2'],b,G),(c*K['s2'],G,G),(c*K['3'],b,b),(c*K['3e'],b,b),(K['3x'],b,D),(c*K['s3'],b,G),(c*K['s3e'],b,G),(K['4'],b,G),(2*c*c*K['5'],b,b),(c*c*K['s5'],G,G),(K['6'],a,a),(s2*c*K['7'],a,b),(s2*c*K['s7'],a,G),(s2*K['8'],a,G),(2*s2*K['e1'],a,b),(s2*K['e2'],a,b),(K['9'],a,a)])
P=[1-dl-K['P']-M[0],-M[1],1-eta-M[2]];lo=lambda v:float(v.lower())*(1-1e-15);print('Q >= %.5f b^2 - %.5f ab + %.5f a^2'%(lo(P[0]),mag(P[1]),lo(P[2])))
lam=A('0.073');print('Q >= .073 (a^2+b^2):',bool((P[0]-lam)*(P[2]-lam)*4>P[1]**2 and P[0]>lam));print('Q >= .143 b^2 - .411 ab + .675 a^2:',bool(P[0]>=A('.143') and -P[1]<=A('.411') and P[2]>=A('.675')))
def corner(P,th):
    """largest c with Q >= c psi(R,th)^2 , P = (bb, ab, aa) of a lower bound of Q ;   |psi(R,th)| <= v.(b,a) .  All integrals are over the half plane y > 0, as in the cells"""
    th=A(th);y1=R*th.sin();best=None
    for lam in np.geomspace(.03,3,81):
        X0=max(float(lam)*f_(y1)**(5/3),R_);X0=A(X0);K1=y1*(5*((X0.log()/5).exp()-((R*th.cos()).log()/5).exp())+A(5)/2*(X0.log()/5).exp());K2=A(3)/10*y1**3/X0
        # psi(R,th) = int R cos psi_y - int R sin psi_x , psi_x = (phi - u2 psi_y)/(1+u1) ;  int phi^2 dth <= int |grad phi|^2 <= b^2/eh(R) ,  int psi_y^2 dth <= 2 int |psi_y||d_r psi_y| dr dth <= 2.001 N |D^2 psi| , |D^2 psi| = a/nu^(1/2)
        si=((th-th.sin()*th.cos())/2).sqrt();eps=c*U2*si*(A('2.001')*5).sqrt()     # (N a)^(1/2) <= (N + a)/2
        vb=K1.sqrt()*Db+c*R*si/eR.sqrt()+eps*Gb/2;va=K1.sqrt()*Da+(K2/nu).sqrt()+eps*(Ga+1)/2
        det=P[0]*P[2]-P[1]**2/4;x=(vb*vb*P[2]-vb*va*P[1]+va*va*P[0])/det;g=1/x
        if best is None or g>best: best=g
    return best
def show(n,P,L):
    for th in (0.00546875,1.05): g=corner(P,th);print('  %s theta = %.6g: Q >= %.5g psi^2 = %.5g (psi/y1)^2 ; the program uses %s'%(n,th,lo(g),lo(g*(R*A(th).sin())**2),L.pop(0)))
show('(A)',P,['%.4g'%(1.41e-12/.7),'%.4g'%(4.92e-16/.3)]);Q3=lambda x,y:[A(x),A(0),A(y)]
show('strain',Q3('.17','.27'),['%.4g'%(3.44e-12/.7),'%.4g'%(1.21e-15/.3)]);show('groups',Q3('.199','.299'),['%.4g'%(3.98e-12/.7),'%.4g'%(1.4e-15/.3)]);show('xy',Q3('.0748','.008'),['%.4g'%(8.32e-13/.7),'%.4g'%(3.32e-16/.3)])
# the strain term of the form with kappa_S = .028, without 2 S12 psi_y d_x(eh phi)
ka=A(8)/10*Cr/kR;S11=SU(u1x,3,c2*h);sg=sig*R;k1=S11*p12*Pw(-3,10)                           # sup |S11| rho^1.2 in the wake
y0=A(99)/100*Pw(3,4);out=c2*(-A(2)/3*y0.log()).exp();KF=mx(S11*p6*Pw(-9,10),o6*c2/R)*Cr.sqrt()*Pw(4,10)      # |S11| rho^.6 eh^(1/2)
SE=Cr*sg*Pw(-2,10);SF=(SU(lin((1,u1x)),3,c2*h)*h+SM/2)                                      # sigma eh ; r sigma
Js=(4*q*T0**2/2)*SF**2+(r2*c2)**2*wd/R;K['sp']=(Js/R).sqrt();J1=(4*q*T0**2/2)*SF+r2*c2*wd;K['sq']=J1/kR*Pw(-8,10)   # ( r^2 int sigma^2 min )^(1/2) , r^2/eh int sigma min
F=(1+ka,A(0))
T=form([(k1,G,G),(11*out,G,G),(63*out,D,D),(c*K['2'],b,G),(c*K['s2'],G,G),(2*KF,G,F),(SE,F,F),(2*c*K['sp'],F,b),(2*c*c*K['sq'],b,b)])
# products of sigma with u2 psi_y: 2 sigma |F| |u2 psi_y| and 2 sigma (u2 psi_y)^2
g1=mx(SF*U2*p6*Pw(-14,10),r2*c2*c1*o6*Pw(-20,10))*Cr.sqrt()*Pw(4,10);g2=mx(SF*U2**2*p12*Pw(-18,10),r2*c2*c1**2*o6**2/R**2);X=form([(2*c*g1,F,G),(2*c*c*g2,G,G)]);T=[x+y for x,y in zip(T,X)]
kS=A(28)/1000;T=[kS*x for x in T];print('strain: sup |S11| rho^1.2 in the wake %.4g , outside r^2 |S11| <= %.4g , sigma eh <= %.4g ; .028 x strain <= %.5f b^2 + %.5f ab + %.5f a^2'%(mag(k1),mag(c2),mag(SE),mag(T[0]),mag(T[1]),mag(T[2])))
print('strain term <= .025 b^2 + .026 a^2:',bool((A('.025')-T[0])*(A('.026')-T[2])*4>T[1]**2 and A('.025')>T[0]),'(%.0fs)'%(time.time()-t0))
