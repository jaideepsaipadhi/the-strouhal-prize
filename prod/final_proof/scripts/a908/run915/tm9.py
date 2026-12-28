# new functionals against the old ones: densities at some points
import os,sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
from modefun import ModeFun
from flow9 import ModeFun9
A=ModeFun('/tmp/w908/gmodes_f5.npz',.01,.05,(3e3,1e4),.45);B=ModeFun9(os.environ['MODES9'].split(','),os.environ['MODEG']);print(A.n,B.n,B.beta[:3])
for R in (1.3,5.,40.,300.,2000.):
    r=np.repeat([R,1.02*R],6);t=np.tile([.01,.1,.4,1.,2.,3.],2);a=A(r,t,11).reshape(12,6,11,35)[:,0];b=B(r,t,11).reshape(12,6,11,35)[:,0];print('r=%g'%R,' '.join('k%d %.1e/%.1e'%(k,abs(a[:,q]-b[:,q]).max(),abs(a[:,q]).max()) for k,q in ((0,slice(0,1)),(1,slice(1,3)),(2,slice(3,5)),(3,slice(5,7)),(5,slice(9,11)))))
