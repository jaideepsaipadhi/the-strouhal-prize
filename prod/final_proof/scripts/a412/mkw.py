import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
v1=np.load('/tmp/bestr_x.npy'); v1/=np.linalg.norm(v1); np.save('/tmp/w_v1.npy',DmT(v1)); np.save('/tmp/v1raw.npy',Di(v1)); print('ok')
