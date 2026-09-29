# mid_k0Fx_consts.py -- float evaluation (NOT interval) of the Green-correction constants
# T_A = sup_{|x|>=R} int_{|y|=R-1} Gam(x,y) (|gradPhi|+nu|hessPhi|)(x-y) ds_y
# T_B = sup_{|x|>=R} int_{|y|=R-1} Gam(x,y) |gradPhi|(x-y) ds_y
# Gam = (1+|z|/R)(1+d(z)), kernel magnitudes = HAND upper bounds (Bessel bounds (i) of mid_k0F_FNORM).
import numpy as np, sys
nu=0.04; a=1/(2*nu); Om=0.38249
def consts(k,R,NY=12000,NR=70,NT=121):
    kap=k*Om; beta=np.sqrt(a*a+1j*kap/nu); b=beta.real; dl=b-a; kp=abs(beta-a); B=abs(beta)
    Rb=R-1.0
    ph=np.linspace(0,2*np.pi,NY,endpoint=False); ds=2*np.pi*Rb/NY
    y1=Rb*np.cos(ph); y2=Rb*np.sin(ph)
    rs=R+np.concatenate([[0,0.25,0.5,1,2,4],np.geomspace(8,6000,NR)])
    th=np.concatenate([np.linspace(0,0.2,40),np.linspace(0.2,np.pi,NT)])
    TA=TB=0; argA=argB=None
    for r in rs:
        for t in th:
            x1=r*np.cos(t); x2=r*np.sin(t)
            z1=x1-y1; z2=x2-y2; rho=np.hypot(z1,z2); d=rho-z1
            tt=b*rho; E=np.exp(-a*d-dl*rho)*np.sqrt(np.pi/(2*tt))
            K0=E; K10=E/(2*tt); K1=E*(1+1/(2*tt))
            s=np.sqrt(2*d/rho)
            g1=a*K10+a*(d/rho)*K0+kp*K1+B*s*K1        # 2 pi nu |grad Phi| (split (ii))
            g2=(kp+a*s)**2*K0+2*a*B*K10+2*B/rho*K1     # 2 pi nu |hess Phi|
            Gam=(1+rho/R)*(1+d)
            ia=np.sum(Gam*(g1+nu*g2))*ds/(2*np.pi*nu); ib=np.sum(Gam*g1)*ds/(2*np.pi*nu)
            if ia>TA: TA,argA=ia,(r-R,t)
            if ib>TB: TB,argB=ib,(r-R,t)
    return dict(k=k,R=R,delta=dl,TA=TA,argA=argA,TB=TB,argB=argB)
if __name__=="__main__":
    for k,R in [(1,200),(2,200),(1,100)]:
        print(consts(k,R))
