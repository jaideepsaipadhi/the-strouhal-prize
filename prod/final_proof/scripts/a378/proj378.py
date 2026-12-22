import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,time,resource
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
for nh,sh,m0 in [(int(a),float(b),int(c_)) for a,b,c_ in (p.split(':') for p in sys.argv[1:])]:
  t=time.time();R=Reduced(S,r_d=8.0,M_in=96,n=nh,s=sh,m0=m0,log=lambda m:None)
  y=R.red(x);xf=R.full(y);c,Om=gc.unpack_x(x,S);cf,_=gc.unpack_x(xf,S)
  K=(c.shape[0]-1)//2
  print('m0 %d n %d s %.2f  N_red %d  trunc %.1e  proj loss rel %.2e  max|dc| %.2e  per-k:'%(m0,nh,sh,R.N,max(R.trunc.values()),np.linalg.norm(xf-x)/np.linalg.norm(x),abs(cf-c).max()),
        [float('%.1e'%np.linalg.norm(cf[K+k]-c[K+k])) for k in range(0,K+1,2)],'%.0fs %.1fGB'%(time.time()-t,resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
