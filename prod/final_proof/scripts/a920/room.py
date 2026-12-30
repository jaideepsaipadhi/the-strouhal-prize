"""920 section 6: the constant b if the t_j and 1/kappa_S are lowered to what the second program proves (or what the test fields allow).  Uses the formula of the first program (close18.py)."""
import sys; import os; A=os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','a909'); sys.path.insert(0,A); os.chdir(A)
import numpy as np, close18 as C
near=dict(a1=1.4e6,b1=1e5,d1=500,A2=750,MX=4.8e7*1.0752);ba=dict(end=800,side1=5.3,nuT=2.3);bb=dict(f2=4.9,side2=4.3,yA2=.135,Rt=.053,T12=9.);eta=dict(T11=24700,T11y=273,a=1.1e7,da=22,db=1.43,b=5.1e5)
def consts(fac,sc,ks=1.,P=.004,R=.1371,**k):
    T=dict(C.D0);T.update(oscT=.0123,oscF=.0037,uz=.135,u2z=.0027,umax=2.31,Xt=2905.5,Ce=22.1,E=12.05,z4=228.2,Dd=7.75e4,D=6.69,j2=32.3,KS=.028,R700=1400*1.0004,H=1.2,p1=.676,lam=.03,ca=1.265,CA=18.7,CB=2.07,NA=1.7,R=R,C3=.2,Ta=2.,Tb=1.5,fa=1.26,fb=.06)
    for f,s,D in zip(fac,sc,(near,ba,bb,eta)): T.update({q:f*s*v*(1+3*P) for q,v in D.items()})
    for q in ('Xt','Ce','E','D','Dd'): T[q]*=1+P
    for q in ('z4','R'): T[q]*=1+P/2
    T['KS']/=(1+3*P)*ks
    T.update(k);return T
def quick(T,Y=np.linspace(.78,.94,33)):
    B=[C.total(T,y) for y in Y];i=int(np.argmax(B));return B[i],Y[i]
F1=[1.0446**2,1.0005**2,1.0569**2,1.0004**2];F2=[1.0146,1.0004,1.0192,1.0003]
for n,f,s,k in (('first program, corrected',F1,(1,1,1,1),1.),('second program s=1',F2,(1,1,1,1),1.),('second, s=(.5,.52,.65,1), V 1',F2,(.5,.52,.65,1.),1.),('second, s=(.5,.52,.65,1), V .7',F2,(.5,.52,.65,1.),.7),('second, s=(.5,.52,.65,.85), V .7',F2,(.5,.52,.65,.85),.7),('test fields',F2,(.42,.48,.55,.46),.2)):
    b,y=quick(consts(f,s,k)); print('%-36s b = %.4g at y = %.3f , 4 b F = %.3f'%(n,b,y,4*b*2.04e-7))
