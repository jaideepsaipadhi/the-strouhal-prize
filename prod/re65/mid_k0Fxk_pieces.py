# mid_k0Fxk_pieces.py -- FLOAT sups (R=200, k=1) of the monomial pieces P_j of T_A, T_B, and the
# resulting explicit bound  T(k) <= L0(k)*(P0 + rk*Pk + rb*Pb + rk^2*Pkk)   (Lemma M of mid_k0Fxk_KALL.md)
import numpy as np
nu=0.04; a=1/(2*nu); Om=0.38249; R=200.0; Rb=R-1
NY=12000; ph=np.linspace(0,2*np.pi,NY,endpoint=False); ds=2*np.pi*Rb/NY; y1=Rb*np.cos(ph); y2=Rb*np.sin(ph)
def par(k):
    be=np.sqrt(a*a+1j*k*Om/nu); b=be.real; return b,b-a,abs(be-a),abs(be)
b1,d1,kp1,B1=par(1)
P={}
grid=[(R+dr,t) for dr in (0,0.3,1.0,3.0,10,40) for t in np.linspace(0.0,3.1,156)]
for r,t in grid:
    z1=r*np.cos(t)-y1; z2=r*np.sin(t)-y2; rho=np.hypot(z1,z2); d=rho-z1
    tt=b1*rho; E=np.exp(-a*d-d1*rho)*np.sqrt(np.pi/(2*tt)); K0=E;K10=E/(2*tt);K1=E*(1+1/(2*tt)); s=np.sqrt(2*d/rho)
    G=(1+rho/R)*(1+d)/(2*np.pi*nu)*ds
    pcs={'B0':a*K10+a*d/rho*K0,'Bk':kp1*K1,'Bb':B1*s*K1,
         'A0':a*K10+a*d/rho*K0+nu*(a*s)**2*K0,'Ak':kp1*K1+nu*2*a*kp1*s*K0,'Ab':B1*s*K1+nu*(2*a*B1*K10+2*B1/rho*K1),'Akk':nu*kp1**2*K0,
         'TA':None}
    for n,v in pcs.items():
        if v is None: continue
        val=np.sum(G*v); P[n]=max(P.get(n,0),val)
print({n:round(v,5) for n,v in P.items()})
print("sumA",P['A0']+P['Ak']+P['Ab']+P['Akk'],"sumB(nu*)",nu*(P['B0']+P['Bk']+P['Bb']))
worstA=worstB=0
for k in list(range(2,400)):
    b,dl,kp,B=par(k); L0=np.sqrt(b1/b)*np.exp(-(dl-d1)); rk=kp/kp1; rb=B/B1
    TA=L0*(P['A0']+rk*P['Ak']+rb*P['Ab']+rk*rk*P['Akk']); TB=L0*(P['B0']+rk*P['Bk']+rb*P['Bb'])
    if k<=12 or k%50==0: print(k,round(TA,3),round(nu*TB,4))
    worstA=max(worstA,TA); worstB=max(worstB,TB)
print("max over 2..399: TA",worstA,"nuTB",nu*worstB)
