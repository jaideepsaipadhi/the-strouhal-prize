import numpy as np
a=np.load(''+__import__('sys').argv[1]); b=np.load(__import__('sys').argv[2]); K=int(b['K']); M=int(b['M']); Om=float(b['Om']); R=48.; nu=0.04; U=1.0
dA=a['gA']-b['gA']   # (2K+1, 2M+1), rows k=-K..K, cols m=-M..M
ks=np.arange(-K,K+1); ms=np.arange(-M,M+1)
for d in (2.,4.,8.,16.):
  r=np.linspace(R-d,R,400); dr=r[1]-r[0]; x=(r-(R-d))/d
  chi=x**3*(10-15*x+6*x**2); c1=np.gradient(chi,r); c2=np.gradient(c1,r)
  Su=St=Sw=0.0
  for i,k in enumerate(ks):
    for j,m in enumerate(ms):
      g=dA[i,j]
      if abs(g)<1e-14: continue
      am=abs(m)
      if am==0: p=g*np.log(r/R); pr=g/r; prr=-g/r**2
      else: p=g/(2*am)*(r/R)**am; pr=p*am/r; prr=p*am*(am-1)/r**2
      P=chi*p; Pr=c1*p+chi*pr; Prr=c2*p+2*c1*pr+chi*prr
      ur2=(am*P/r)**2*1.0; ut2=abs(Pr)**2           # velocity components magnitude^2 (|u_r|=|m psi/r|,|u_th|=|psi_r|)
      w=Prr+Pr/r-am**2*P/r**2                        # Laplacian of chi*delta psi (= omega_c)
      wgt=2*np.pi*r*dr
      Su+=np.sum((ur2+abs(ut2))*wgt); St+=(k*Om)**2*np.sum(abs(P)**2*wgt); Sw+=nu**2*np.sum(abs(w)**2*wgt)
  print('d=%4.0f  U|u_c| %.2e   kOm|chi dpsi| %.2e   nu|omega_c| %.2e   sum %.2e'%(d,U*np.sqrt(Su),np.sqrt(St),np.sqrt(Sw),U*np.sqrt(Su)+np.sqrt(St)+np.sqrt(Sw)))
print('largest |dA| entries (k,m):',sorted([(abs(dA[i,j]),ks[i],ms[j]) for i in range(len(ks)) for j in range(len(ms))],reverse=True)[:6])
