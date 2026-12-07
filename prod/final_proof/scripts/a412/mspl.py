import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
raw=np.load('/tmp/atest_raw.npy')
for tag,ms in (('m0',[0]),('m1',[1]),('m2-4',[2,3,4]),('m5+',list(range(5,NM)))):
  v=raw.copy(); v[2*F.nY:]=0
  for part in (0,nm):
    Z=v[part:part+nm].reshape(NM,nb-1); keep=np.zeros(NM,bool); keep[ms]=True; Z[~keep]=0; v[part:part+nm]=Z.ravel()
  x=Dm(v); y=M(x); print(tag,'|x|=%.3f gain %.1f'%(np.linalg.norm(x),np.linalg.norm(y)/np.linalg.norm(x)),bk(y),flush=True)
