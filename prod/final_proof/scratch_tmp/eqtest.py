import os, sys, numpy as np
os.environ['GAL_R']='30'; sys.path.insert(0,'.')
import gal_core as gc, gal_jac as gj
size=sys.argv[1]; C=gc._core_for(size); K,M,n=C.K,C.M,C.n
rng=np.random.default_rng(3); c=(rng.standard_normal((2*K+1,2*M+1,n))+1j*rng.standard_normal((2*K+1,2*M+1,n)))*1e-3; c=0.5*(c+np.conj(c[::-1,::-1]))
if C.zone is not None: c=c*C.zone.act[None]
v=c[::-1].copy()*0.7
out={}
for live in ('0','1'):
    os.environ['GAL_ENR_LIVE']=live; C.__dict__.pop('_tle_cache',None)
    out[live]=(C.residual(c,0.38), gj.jac_array(C,c,0.38,v))
print('residual live vs dense rel %.2e ; jac rel %.2e' % tuple(np.linalg.norm(out['1'][i]-out['0'][i])/np.linalg.norm(out['0'][i]) for i in (0,1)))
