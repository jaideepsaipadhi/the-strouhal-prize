# residual of the explicit wake far out: transverse integration.  E dsigma dtau = rho_0 dA ; m = int tau E dtau (force on the axis), Rh = int_tau^inf (t'-t) (E - m kappa) dt'
import sys,os;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908')
import numpy as np
from wakeorb import wake
nu=.04
for f in sys.argv[1:]:
    z=dict(np.load(f))
    for N in (8,10,12):
        z['N']=np.array(N);W=wake(z);x,w=np.polynomial.legendre.leggauss(60);t=.8*(x+1);wt=.8*w
        print(f.split('/')[-1],'N=%d'%N,'constants',len(z['q']))
        for r in (1000,2000,4000,8000,2e4,1e5,1e6):
            s=np.sqrt(r);E,big=W.residual(np.full(60,s),t);m=(wt*t)@E;K=np.exp(-t*t/nu)*t;K=K/((wt*t)@K);G=E-m*K;Rh=np.array([(wt*np.clip(t-a,0,None))@G for a in t]);w2=np.sqrt((wt*Rh**2)@(4*(r+t*t)));print('   r=%8g  max|E|/largest term %.1e ; axis force m %.2e ; r m %.1e ; (int Rh^2 4 r dtau)^1/2 %.2e'%(r,abs(E).max()/big.max(),m,r*m,w2))
