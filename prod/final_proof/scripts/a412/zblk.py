import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load('/tmp/bestr_x.npy'); print('x (adjoint max):',bk(x))
y=M(x); print('M x:',bk(y),' |Mx|=%.2f'%np.linalg.norm(y))
