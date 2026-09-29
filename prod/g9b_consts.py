# g9b: closed-form evaluation of the band-Schur closure (INDICATIVE inputs; no solve)
import numpy as np
U,Om,nu,bu,bk=1.18,0.38249,0.02,0.41,0.33
G0=nu*8.1**2; kK=12.8-U*8.1
for rm,gam,Y0w in [(0.5,2.5,25.4),(10,0.47,15.4),(20,0.31,14.5)]:
  Gam=G0+U*gam; sig=np.sqrt(gam**2+Gam/nu); Lam=gam+sig; cF=1+(U+2*nu*gam)/(2*nu*sig)
  A=(bu*Lam+bk)*cF; B=bu*np.sqrt(cF/nu)
  for tB in [0.5,1,3,10,30]:
    s=(-B+np.sqrt(B*B+4*A/tB))/(2*A); mu=1/s**2; k1=(Y0w+mu)/Om
    print(f"r-={rm:4} Lam={Lam:5.2f} cF={cF:5.2f} tB={tB:5} mu*={mu:9.1f} k1>={int(np.ceil(k1))}")
