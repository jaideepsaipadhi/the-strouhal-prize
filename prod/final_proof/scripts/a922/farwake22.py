"""922: the steady wake beyond R2: the numbers of the table of 922 section 3 (majorants for all r >= R2 at once, maj17.Maj), and the constants Ta, Tb, F1, F2, Sf of the wake terms with the factor 1 - K.
 All results are per unit of y = |z|_+ .     usage: farwake22.py WAKE [R2]"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
import numpy as np
from maj17 import Maj,Lz,cc,e0,e0p,farwake
M=Maj(sys.argv[1],float(sys.argv[2]) if len(sys.argv)>2 else 209999.);R=M.R;t=M.t;q=1+t[-1]**2/M.s0**2;h=R**-.5
eta,nu,dl=.3,.04,.2;gg=(eta*nu)**-.5;pm=.676;E=lambda r:4.25*pm+e0(r);Eu=lambda r:4.25+e0(r)              # w0 = dl E , eps + eps0 = Eu
u1,u2=Lz.dy(),Lz.dx()*-1;env=lambda a,p:M.env(a,p)[0];mx=np.maximum(2*t*q**.5,1)                                # |y| <= mx x^(1/2) or x^(1/2)
L1=lambda a,p:float(4*q*(env(a,p)@cc));L2=lambda a,p,w=1.:float((4*q*((env(a,p)**2*w)@cc))**.5)                 # int |a| dy x^((p-1)/2) ; (int w a^2 dy)^(1/2) x^((p-1/2)/2)
T=dict(u1=env(u1,1).max(),u1_2=L2(u1,1),d1u1_2=L2(u1.dx(),3),d2u1=env(u1.dy(),2).max(),u2=env(u2,2).max(),u2_2=L2(u2,2),yu1=env(u1.mono(1,1)*2,0).max(),g0=L1(u1,1),g1=L1(u1.dx(),3),g2=L1(u1.dy().dy(),3),I0=L2(u1,1,mx),I1=L2(u1.dy(),2,mx),I2=L2(u2,2,mx),P1=M.pot(1),P2=M.pot(2),P3=M.pot(3))
print('R2 = %.7g ; for x > 0 in the wake:'%R);print('  |u1| x^1/2 <= %(u1).4f , |u1(x,.)|_2 x^1/4 <= %(u1_2).4f , |d1 u1(x,.)|_2 x^5/4 <= %(d1u1_2).4f , |d2 u1| x <= %(d2u1).4f , |u2| x <= %(u2).4f , |u2(x,.)|_2 x^3/4 <= %(u2_2).4f , |y u1| <= %(yu1).4f'%T)
print('  |u1(x,.)|_1 <= %(g0).4f , |d1 u1(x,.)|_1 x <= %(g1).4f , |d2^2 u1(x,.)|_1 x <= %(g2).4f , with the weight max(|y|,x^1/2): u1 %(I0).4f , d2 u1 %(I1).4f x^-1/2 , u2 %(I2).4f x^-1/2'%T);print('  potential part: |u| r <= %(P1).4f , |grad u| r^2 <= %(P2).4f , |grad^2 u| r^3 <= %(P3).4f'%T)
S12=(u1.dy()+u2.dx())*.5;yS=S12.mono(1,1)*2;yS1=S12.dx().mono(1,1)*2                                            # y S12 , y d1 S12
print('  |y S12| x^1/2 <= %.4f , |y S12(x,.)|_2 x^1/4 <= %.4f , |y d1 S12(x,.)|_2 x^5/4 <= %.4f ; with the weight max(|y|,x^1/2): d1 u1 %.4f x^-1 , y S12 %.4f , y d1 S12 %.4f x^-1'%(env(yS,1).max(),L2(yS,1),L2(yS1,3),L2(u1.dx(),3,mx),L2(yS,1,mx),L2(yS1,3,mx)));print('  |d1 u1| x^3/2 <= %.4f ; |y| <= %.2f x^1/2'%(env(u1.dx(),3).max(),2*t[-1]*q**.5))
kap=float((e0p(np.geomspace(R,1e30,100001))/Eu(np.geomspace(R,1e30,100001))).max());dK=1.875/np.log(3)          # r (eps+eps0)'/(eps+eps0) ; |r K'|
# weights that decrease: r^.8/w0 , 1/w0
r8=R**.8/(dl*E(R));w0=dl*E(R);Dx=(2.)**.5                                                                      # (int w0 psi_xy^2)^(1/2) <= Dx y   (Lemma 14: 1.6 ; 2 is used)
G6=5*r8**.5*Dx+3*gg                                                                                          # ( int_{r>R} rho^-1.2 psi_y^2 )^(1/2) <= G6 y ; it bounds |psi_y/r|_2 and r^-0.6 psi_y
m0=(1/(.3*w0)*R**.5)**.5/1.*1+(1/(4*R**.5))**.5*gg                                                              # |m(R)| <= (int dx/(Y w0))^(1/2) + (int dx/(8 Y^3))^(1/2) gg
m0=(R**.5/(.3*w0))**.5+(1/(4*R**.5))**.5*gg
mp=(1/(2*R**.5*w0))**.5*Dx+gg/(2**1.5*R**.75)                                                                   # |m'|_2 on x > R
print('per unit of y: weighted norm of psi_y %.2f ; |m(R2)| <= %.4f ; |m\'|_2 <= %.3e'%(G6,m0,mp))
us=T['u1']*h+T['P1']/R;v2=(T['u2']+T['P1'])/R                                                                   # sup |u1| , sup |u2| for r > R
Ep=dl**-.5*(1+kap)                                                                                             # |E^(-1/2) grad(E phi)|_2 <= Ep y
sE=lambda c,p:c*R**-p*Eu(R)**.5                                                                                 # sup of c r^-p E^(1/2) (decreasing for p > .4)
phi_y=2*dl**-.5/Eu(R)**.5                                                                                      # |phi/y|_2 <= .. y
psix=lambda c:1.01*(c*phi_y)                                                                                   # c |phi/y|
Ta=2*(us*Eu(R)**.5*Ep+v2*Eu(R)**.5*Ep+1.01*((T['u2']+T['P1'])*phi_y+v2*(T['u2']+T['P1'])*G6))
Tb=2**.5*(us*Eu(R)**.5*Ep+v2*Eu(R)**.5*Ep+1.01*(T['yu1']+T['P1'])*phi_y+1.01*us*(T['u2']+T['P1'])*G6+ (T['u2_2']*m0*2**.5/R**.25*1.0+T['I2']*R**-.5*gg/2**.5))
A,B=farwake(M,False,pm);F1=B
# off-diagonal, potential part u2p psi_y as a force: d2((1-K) u2p psi_y) and d1(..)
from maj17 import mbar
x,m,m1,m2=mbar(R,pm);ho=T['P2']+dK*T['P1'];Cw=2*m[0]*ho*(np.pi/2)**.5*2*h+(2*np.pi/R)**.5*ho*m1+500*ho*(2/(3*R**3))**.5*m2+2**.5*ho*(4/R)**.5*gg/2**.5;F2=Cw+T['P1']*(4/R)**.5*max(gg,Dx/w0**.5)
# S: (a) mean part 2(1-K) u1w m(x) , low frequencies ; (b) rest 2(1-K) u1w (psi_y - m) ; (c) potential parts
N1=2*T['g0']*mp+2*(T['g1']+dK*T['g0'])*m0*R**-.5;C7=2*m0*R**.15*(T['g0']**1.3*T['g2']**.7*(1/.7+1/1.3))**.5/2      # |d1 H^| <= N1 , |H^|/2 <= C7 h^-0.7
N2=m0*T['g2']*h;hi=N2/N1;lo=(N1/C7)**(1/.3);Sa=(C7*lo**.3/.3+N1*np.log(hi/lo)+N2/hi)/np.pi                       # |H^|/2 <= N2 h^-2 for large h
nb=2*T['I0']*gg/2**.5;nby=2*(us*gg+(T['I1']+dK*T['I0']*h)*h*gg/2**.5);Sb=.5*(nb*nby)**.5
nc=2*T['P1']*G6;ncy=2*(T['P1']/R*gg+(T['P2']+dK*T['P1'])/R*G6);Sc=.5*(nc*ncy)**.5+(.25*nc*ncy)**.5
print('Ta = %.3f ; Tb = %.3f ; F1 = %.3f + %.3f ; F2 = %.3f'%(Ta,Tb,F1,F2,F2));print('S: mean part %.3f (|d1 H^| %.4f , h between %.2e and %.2e) ; rest %.3f (norms %.2f , %.3f) ; potential parts %.3f (%.1f , %.1e) ; together %.3f'%(Sa,N1,lo,hi,Sb,nb,nby,Sc,nc,ncy,Sa+Sb+Sc))
