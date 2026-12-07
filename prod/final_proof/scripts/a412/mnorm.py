import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load('/tmp/mnorm_x.npy') if os.path.exists('/tmp/mnorm_x.npy') else np.load('/tmp/marnB.npy',allow_pickle=True).item()['V'][0]
for it in range(int(os.environ.get('NI','3'))):
  y=M(x); z=MT(y); print(it,'|Mx|=%.2f'%np.linalg.norm(y),' x:',bk(x),'\n   Mx:',bk(y),flush=True); x=z/np.linalg.norm(z); np.save('/tmp/mnorm_x.npy',x)
np.save('/tmp/mnorm_x.npy',x)
