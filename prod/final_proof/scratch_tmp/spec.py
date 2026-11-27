import os,sys,numpy as np
here='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'; sys.path.insert(0,here)
os.environ.update(GAL_R='48',ORB='/tmp/R48_1/orbit.npz',SIZE='6,10,128,10,G8:2:24:3,Z8.0:96',GAL_BC_G='/tmp/g48_sec.npz')
g={'__file__':os.path.join(here,'w_s1.py')}; exec(open(os.path.join(here,'w_s1.py')).read().split('F = sample_chunked')[0],g)
core,c_,mv=g['core'],g['c'],g['mv']
rq=np.array([12,20,28,36,44,47.]); ps=[np.tensordot(c_,core.basis.eval(rq,d),axes=([2],[1])) for d in range(4)]
ur,ut,z,z1=core._derive(ps,rq); E=(abs(z)**2).sum(0)  # (m,q)
am=abs(mv).astype(int)
for j,r in enumerate(rq):
  e=np.array([E[am==m,j].sum() for m in range(129)]); e=np.sqrt(e/e[:8].max())
  print('r=%g'%r,' '.join('%.1e'%e[m] for m in (16,32,48,64,80,96,112,128)))
