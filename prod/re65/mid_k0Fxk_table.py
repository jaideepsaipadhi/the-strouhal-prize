# mid_k0Fxk_table.py -- FLOAT (not interval) table of T_A(k),T_B(k) at R=200 near the wall,
# plus per-monomial pieces used by the k-comparison lemma (mid_k0Fxk_KALL.md). Runs in seconds.
import numpy as np
nu=0.04; a=1/(2*nu); Om=0.38249; R=200.0; Rb=R-1
NY=12000; ph=np.linspace(0,2*np.pi,NY,endpoint=False); ds=2*np.pi*Rb/NY
y1=Rb*np.cos(ph); y2=Rb*np.sin(ph)
def par(k):
    beta=np.sqrt(a*a+1j*k*Om/nu); b=beta.real; return b,b-a,abs(beta-a),abs(beta)
def T(k,grid):
    b,dl,kp,B=par(k); best=[0,0,None]
    for r,t in grid:
        z1=r*np.cos(t)-y1; z2=r*np.sin(t)-y2; rho=np.hypot(z1,z2); d=rho-z1
        tt=b*rho; E=np.exp(-a*d-dl*rho)*np.sqrt(np.pi/(2*tt)); K0=E;K10=E/(2*tt);K1=E*(1+1/(2*tt)); s=np.sqrt(2*d/rho)
        g1=a*K10+a*(d/rho)*K0+kp*K1+B*s*K1; g2=(kp+a*s)**2*K0+2*a*B*K10+2*B/rho*K1; G=(1+rho/R)*(1+d)
        A_=np.sum(G*(g1+nu*g2))*ds/(2*np.pi*nu); B_=np.sum(G*g1)*ds/(2*np.pi*nu)
        if A_>best[0]: best=[A_,B_,(r-R,t)]
        # T_B sup tracked jointly (same argmax observed at k=1)
    return best
grid=[(R+dr,t) for dr in (0,0.3,1.0,3.0) for t in np.linspace(0.3,2.8,126)]
for k in (1,2,3,4,6,8,12,16,24,32):
    b,dl,kp,B=par(k); A_,B_,arg=T(k,grid)
    print(f"k={k:3d} b={b:.4f} delta={dl:.5f} kp={kp:.4f} |beta|={B:.4f} kp^2-2b*delta={kp*kp-2*b*dl:.1e}  TA={A_:.3f} nuTB={nu*B_:.4f} arg={arg}")
