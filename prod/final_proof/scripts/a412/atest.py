import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
print('r range',1/ri.max(),1/ri.min())
raw=np.load('/tmp/atest_raw.npy') if os.path.exists('/tmp/atest_raw.npy') else None
if raw is None:
  x=np.load('/tmp/bestr_x.npy'); u=np.zeros_like(x); u[:2*F.nY]=x[:2*F.nY]; raw=Di(u); np.save('/tmp/atest_raw.npy',raw)
rng=np.random.default_rng(3); rr=np.zeros_like(raw); rr[:2*F.nY]=Di(np.r_[rng.standard_normal(2*F.nY),np.zeros(len(raw)-2*F.nY)])[:2*F.nY]
for tag,v in (('max',raw),('rand',rr)):
  x=Dm(v); y=M(x); print(bk(y)); print('ALPHA',os.environ.get('ALPHA'),tag,'gain %.2f  Y->Y %.2f'%(np.linalg.norm(y)/np.linalg.norm(x),np.linalg.norm(y[:2*F.nY])/np.linalg.norm(x)),flush=True)
