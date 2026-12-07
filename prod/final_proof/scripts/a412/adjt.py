import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
rng=np.random.default_rng(5); x=rng.standard_normal(K_.n); y=rng.standard_normal(K_.n)
a=M(x)@y; b=x@MT(y); print('adjoint test %.6e %.6e rel %.2e'%(a,b,abs(a-b)/abs(a)),flush=True)
