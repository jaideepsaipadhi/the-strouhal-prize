import os,sys;os.environ.update(GAL_R='48',GAL_BC_M0='DTN',GAL_RE=sys.argv[1])
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a378')
from galred import *
import json
S='6,10,176,10,G8:2:24:3,Z8.0:96';z=np.load('/tmp/R48M176d/orbit.npz',allow_pickle=True);x=z['x']
if sys.argv[1]=='50':
    for k in z.files:
        if k!='x': print(k,str(z[k])[:900])
c,Om=gc.unpack_x(x,S);gc.set_phase_ref(S,c)
r=gc.residual(x,S);rc,rO=gc.unpack_x(r,S)
from gal_basis import *
ti=[int(t) for t in np.asarray(gc.get_core(S).basis.trace_idx)] if hasattr(gc,'get_core') else []
print('Re',sys.argv[1],'NU',gc.NU,'Om',Om,'|R|',np.linalg.norm(r))
a=np.linalg.norm(rc,axis=(0,1));o=np.argsort(-a)[:6];print(' top radial dofs',[(int(i),float('%.2e'%a[i])) for i in o]);
b=a.copy();b[o[:3]]=0;print(' without top3 radial rows',np.linalg.norm(b))
