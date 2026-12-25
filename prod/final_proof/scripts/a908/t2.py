import sys;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
from common import *
from gamlin import *
C=gc._core_for(SPEC%10);t0=time.time();Ga=Gam(sys.argv[1],C.M,C.basis,10,log=lambda *a:print(*a,flush=True));m=np.arange(-C.M,C.M+1);nz=m!=0
import os
for n in sys.argv[2].split(','):
    f='/tmp/dir_%s.npz'%n
    if not os.path.exists(f): print('no',f);continue
    a=np.load(f);b=np.load('/tmp/dir_%s_T.npz'%n);t=time.time();gA,gB,x=Ga(a['c'],float(a['om']));o=[]
    for k in range(4): A,B=b['gA'][10+k],b['gB'][10+k];o.append('k%d A %.1e/%.1e B %.1e/%.1e'%(k,np.linalg.norm((gA[10+k]-A)[nz]),np.linalg.norm(A[nz]),np.linalg.norm(gB[10+k]-B),np.linalg.norm(B)))
    print(n,'(%d its %.0e, %.0fs) new-vs-W difference/size: '%(Ga.its,Ga.res,time.time()-t)+' | '.join(o),flush=True)
