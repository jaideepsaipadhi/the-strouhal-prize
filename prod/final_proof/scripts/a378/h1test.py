import os,sys,time; os.environ.update(GAL_R='48',GAL_RE='50',GAL_BC_M0='DTN'); sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import numpy as np,h1gram
S='6,10,176,10,G8:2:24:3,Z8.0:96'
R=Reduced(S,r_d=8.0,M_in=96,n=40,s=1.2,m0=16,log=lambda m:None)
t=time.time();H=h1gram.H1Gram(R);print('built %.0fs'%(time.time()-t),flush=True)
# check Gx against direct field H1 on one random X (k=1 content)
rng=np.random.default_rng(0);v=rng.standard_normal(R.N);v[-1]=0
t=time.time();Gv=H.G_red(v);print('G_red apply %.1fs  vGv %.4e'%(time.time()-t,v@Gv),flush=True)
t=time.time();x,it=H.solve(Gv);print('PCG its',it,'rel err %.2e  %.0fs'%(np.linalg.norm(x-v)/np.linalg.norm(v),time.time()-t),flush=True)
ev=[np.linalg.eigvalsh(H.G[m][0])[[0,-1]] for m in (0,1,50,176)];print('G_m eig range',ev)
