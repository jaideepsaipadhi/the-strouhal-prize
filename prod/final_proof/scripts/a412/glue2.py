import numpy as np, sys
a=np.load(sys.argv[1]); b=np.load(sys.argv[2]); K=int(b['K']); M=int(b['M']); Om=float(b['Om']); R=48.; nu=0.04; U=1.0
dA=a['gA']-b['gA']; ks=np.arange(-K,K+1); ms=np.arange(-M,M+1)
NT=48; NTH=1024; th=2*np.pi*np.arange(NTH)/NTH; tt=2*np.pi/Om*np.arange(NT)/NT
for d in (4.,8.,12.):
  r=np.linspace(R-d,R,120); dr=r[1]-r[0]; x=(r-(R-d))/d; chi=x**3*(10-15*x+6*x**2)
  H2=0.0; W2=0.0; T2=0.0
  for it,t in enumerate(tt):
    P=np.zeros((len(r),NTH),complex); Pt=np.zeros_like(P)
    for i,k in enumerate(ks):
      e=np.exp(1j*k*Om*t)
      for j,m in enumerate(ms):
        g=dA[i,j]
        if abs(g)<1e-13: continue
        am=abs(m); prof=g*np.log(r/R) if am==0 else g/(2*am)*(r/R)**am
        f=np.outer(chi*prof,np.exp(1j*m*th))*e; P+=f; Pt+=1j*k*Om*f
    P=P.real; Pt=Pt.real
    Pr=np.gradient(P,r,axis=0); Pth=np.gradient(P,th,axis=1)
    adv=U*(np.cos(th)[None,:]*Pr-np.sin(th)[None,:]/r[:,None]*Pth)
    h=Pt+adv
    w=np.gradient(r[:,None]*Pr,r,axis=0)/r[:,None]+np.gradient(Pth,th,axis=1)/r[:,None]**2
    wt=(r*dr)[:,None]*(2*np.pi/NTH)
    H2+=(h**2*wt).sum()/NT; W2+=(nu*w)**2 .sum() if False else ((nu*w)**2*wt).sum()/NT; T2+=(Pt**2*wt).sum()/NT
  print('d=%4.0f  ||(d_t+U.grad)(chi dpsi)|| %.2e   (d_t part alone %.2e)  nu||omega_c|| %.2e   total %.2e'%(d,np.sqrt(H2),np.sqrt(T2),np.sqrt(W2),np.sqrt(H2)+np.sqrt(W2)))
