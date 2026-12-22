import os,sys; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np
S='6,10,176,10,G8:2:24:3,Z8.0:96';x=np.load('/tmp/R48M176d/orbit.npz')['x']
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:print(m,flush=True) if ('dim' in m or 'dumped' in m) else None);y=R.red(x)
R.build_pc(y);print('build done',flush=True)
