import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
np.set_printoptions(linewidth=250,precision=3,suppress=False)
from modefun import ModeFun
MF=ModeFun('/tmp/w908/gmodes_f5.npz',.05,.05,(3e3,1e4),.45)
for R in (5.,20.,74.,200.,600.):
    th=np.linspace(1.6,np.pi,41)[None];o=MF.fields(np.array([R]),th);w=(o['rr']+o['tt'])[:,0]/R**2
    for i in (0,1,3): print('r=%g mode %d k=0 omega(theta 1.6..pi):'%(R,i),' '.join('%.1e'%v for v in w[i,::2,0]))
    print('   psi mode 0:',' '.join('%.2e'%v for v in o['0'][0,0,::2,0]))
