import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
import flow,flow9
al=None
for R in (20.,1.2,2.,5.,60.,200.,600.,999.,1001.,3000.):
    th=np.array([.01,.05,.2,.5,1.,2.,3.])[None];a=flow.base([R],th)[:,:,0];b=flow9.base9([R],th)[:,:,0]
    if al is None: al=np.angle((b[0,1]*a[0,1].conj()).sum());print('phase',al,'from k=2:',np.angle((b[0,2]*a[0,2].conj()).sum()),2*al)
    ph=np.exp(1j*al*np.arange(a.shape[1]))[None,:,None];a=a*ph
    print('r=%g '%R+' | '.join(' '.join('%.0e/%.0e'%(abs(a[i,k]-b[i,k]).max(),abs(a[i,k]).max()) for k in (0,1,2,4)) for i in (0,1,2,5,6)))
