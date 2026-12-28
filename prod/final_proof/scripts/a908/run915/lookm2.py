import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
from modefun import ModeFun
MF=ModeFun('/tmp/w908/gmodes_f5.npz',.05,.05,(3e3,1e4),.45)
for R in (600.,2000.,6000.):
    y=np.array([0,.05,.1,.2,.3,.5,.75,1,1.5,2,3,4,6,8,12,16,24,32,48,64,100])*2.8/np.sqrt(R)/3;y=np.r_[y[y<2.5],2.6,2.8,3.0,np.pi][None];o=MF.fields(np.array([R]),y);w=(o['rr']+o['tt'])[:,0]/R**2
    print('theta:',' '.join('%.3g'%v for v in y[0]))
    for i in (0,): print('r=%g mode %d k=0 omega*r:'%(R,i),' '.join('%.2e'%v for v in w[i,:,0]*R));print('   psi:',' '.join('%.3e'%v for v in o['0'][i,0,:,0]))
