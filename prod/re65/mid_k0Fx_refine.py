# refinement/convergence check of mid_k0Fx_consts near the maximiser (float)
import numpy as np, mid_k0Fx_consts as M
nu=M.nu
def at(k,R,r,t,NY):
    a=M.a; kap=k*M.Om; beta=np.sqrt(a*a+1j*kap/nu); b=beta.real; dl=b-a; kp=abs(beta-a); B=abs(beta)
    Rb=R-1; ph=np.linspace(0,2*np.pi,NY,endpoint=False); ds=2*np.pi*Rb/NY
    z1=r*np.cos(t)-Rb*np.cos(ph); z2=r*np.sin(t)-Rb*np.sin(ph); rho=np.hypot(z1,z2); d=rho-z1
    tt=b*rho; E=np.exp(-a*d-dl*rho)*np.sqrt(np.pi/(2*tt)); K0=E;K10=E/(2*tt);K1=E*(1+1/(2*tt)); s=np.sqrt(2*d/rho)
    g1=a*K10+a*(d/rho)*K0+kp*K1+B*s*K1; g2=(kp+a*s)**2*K0+2*a*B*K10+2*B/rho*K1; G=(1+rho/R)*(1+d)
    return np.sum(G*(g1+nu*g2))*ds/(2*np.pi*nu), np.sum(G*g1)*ds/(2*np.pi*nu)
for R in (200,100):
  best=(0,0,None)
  for r in R+np.array([0,0.1,0.3,0.6,1.0]):
    for t in np.linspace(0.9,2.2,261):
      A,B=at(1,R,r,t,40000)
      if A>best[0]: best=(A,B,(r-R,t))
  print(R,best, 'NY=80000 at argmax:',at(1,R,R+best[2][0],best[2][1],80000))
