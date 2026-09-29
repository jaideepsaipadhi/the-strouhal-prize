# mid_k0Fxk_block.py -- FLOAT evaluation (not interval; x-sup sampled as in mid_k0Fx_consts) of
#  (1) Block majorant (Lemma B of mid_k0Fxk_KALL.md): T(kappa-block) <= T^(kp_hi,|beta|_hi,b_lo,delta_lo)
#  (2) Tail majorant (Lemma L): for k>=K, T_A(k) <= Psi_A(k), nu T_B(k) <= Psi_B(k), closed form x J-constants.
import numpy as np, sys
nu=0.04; a=1/(2*nu); R=200.0; Rb=R-1; eps=1/(2*a)
Om_lo,Om_hi=[float(v) for v in (sys.argv[1:3] if len(sys.argv)>2 else (0.38249,0.38249))]
NY=12000; ph=np.linspace(0,2*np.pi,NY,endpoint=False); ds=2*np.pi*Rb/NY; y1=Rb*np.cos(ph); y2=Rb*np.sin(ph)
grid=[(R+dr,t) for dr in (0,0.3,1.0,3.0,10,40) for t in np.linspace(0.0,3.1,156)]
def par(kap):
    be=np.sqrt(a*a+1j*kap/nu); b=be.real; return b,b-a,abs(be-a),abs(be)
def geo(r,t):
    z1=r*np.cos(t)-y1; z2=r*np.sin(t)-y2; rho=np.hypot(z1,z2); d=rho-z1
    return rho,d,np.sqrt(2*d/rho),(1+rho/R)*(1+d)*ds/(2*np.pi*nu)
G=[geo(r,t) for r,t in grid]
def That(kp,B,b,dl):
    TA=TB=0
    for rho,d,s,Gm in G:
        tt=b*rho; E=np.exp(-a*d-dl*rho)*np.sqrt(np.pi/(2*tt)); K0=E;K10=E/(2*tt);K1=E*(1+1/(2*tt))
        g1=a*K10+a*d/rho*K0+kp*K1+B*s*K1; g2=(kp+a*s)**2*K0+2*a*B*K10+2*B/rho*K1
        TA=max(TA,np.sum(Gm*(g1+nu*g2))); TB=max(TB,np.sum(Gm*g1))
    return TA,nu*TB
def block(k):
    blo,dlo,_,_=par(k*Om_lo); _,_,kph,Bh=par(k*Om_hi); return That(kph,Bh,blo,dlo)
print("k=1 block:",block(1))
K=int(sys.argv[3]) if len(sys.argv)>3 else 40
wA=wB=(0,0)
for k in range(2,K):
    TA,TB=block(k)
    if TA>wA[0]: wA=(TA,k)
    if TB>wB[0]: wB=(TB,k)
    if k<=6 or k%10==0: print(k,round(TA,3),round(TB,4))
print("blocks 2..%d: max TA %.3f at k=%d, max nuTB %.4f at k=%d"%(K-1,wA[0],wA[1],wB[0],wB[1]))
# tail constants J_w with delta_K/2 (Lemma L)
bK,dK,_,_=par(K*Om_lo)
J={'1':0,'s':0,'ss':0,'d':0}
for rho,d,s,Gm in G:
    w=np.exp(-a*d-dK*rho/2)*np.sqrt(np.pi/(2*rho))*Gm
    for n,v in (('1',1),('s',s),('ss',s*s),('d',d/rho)): J[n]=max(J[n],np.sum(w*v))
print("J(delta_K/2):",J)
def Psi(k):
    b,dl,_,_=par(k*Om_lo); r2=np.sqrt(2)
    pre=b**-0.5*np.exp(-dl/2); bh=par(k*Om_hi)[0]
    A=pre*((a*eps+(1+eps)*r2*bh+nu*(2*bh*bh+r2*a*bh/b+2*r2*bh*(1+eps)))*J['1']+((1+eps)*r2*bh+nu*2*r2*a*bh)*J['s']+nu*a*a*J['ss']+a*J['d'])
    B=nu*pre*((a*eps+(1+eps)*r2*bh)*J['1']+(1+eps)*r2*bh*J['s']+a*J['d'])
    return A,B
for k in (K,K+10,2*K,4*K,10*K): print("Psi",k,Psi(k))
# check monotone decrease of Psi beyond K on a long range (closed form; proved decreasing once delta large, see doc)
ks=np.arange(K,20000); v=np.array([Psi(k)[0] for k in ks]); print("Psi_A max over k>=K:",v.max(),"nonincreasing:",bool(np.all(np.diff(v)<=0)))
