import sympy as sp, numpy as np
a,p=sp.symbols('a phi',real=True)
z=sp.symbols("z"); print(sp.expand(((1-a*(z+1/z)/2)**3)))
for R in [25,100]:
  A=1-0.25*R**-0.5; n=4096; ph=2*np.pi*np.arange(n)/n
  h=np.real(np.fft.fft(1/(1-A*np.cos(ph))**3))/n
  hs=np.abs(h[:n//2]); tot=hs[0]+2*hs[1:].sum()
  print(R,A,'1/Th3 l1 sum',tot,'1/delta^3',(1/(1-A))**3)
  for w in [10,30,60,100,150,200]:
    print('  w',w,'2*sum_{j>w}|h_j|/sum',2*hs[w+1:].sum()/tot)
  for rho in [1,1.1,1.2]:
    c1=3*A+.75*A**3;c2=1.5*A*A;c3=A**3/4
    print('  rho',rho,'iota_phi',(c1/rho+c2/rho**2+c3/rho**3)/2,'||Th3||',(1+A*rho)**3)
