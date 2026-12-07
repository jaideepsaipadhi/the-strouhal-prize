import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load('/tmp/bestr_x.npy')
for nm_,q in [('Y',slice(0,2*F.nY)),('z0',sl['z0']),('F',sl['F'])]:
  u=np.zeros_like(x); u[q]=x[q]; y=M(u); print('from',nm_,'|u|=%.2f'%np.linalg.norm(u),'->',bk(y),flush=True)
