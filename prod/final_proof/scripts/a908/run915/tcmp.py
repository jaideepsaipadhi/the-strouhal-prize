import os,sys,time;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909');sys.path.insert(0,'/tmp/w915')
import resource
mod=sys.argv[1];C=__import__(mod);E_=C.E_;import numpy as np
rk,thg,A=C.setup(3,E_('RA',1),E_('RB',1));j=int(np.argmin(abs(np.log(rk/float(sys.argv[2])))));n=int(sys.argv[3]);A.reset();t=time.time();c=A.strip(rk[j],rk[j+1],thg[j][n:n+2],C.K1F(rk[j+1]))[0];print(mod,'%.1fs'%(time.time()-t),A.nbox,A.nch,'mem %.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6));np.save('/tmp/w915/tcmp_%s.npy'%mod,c)
