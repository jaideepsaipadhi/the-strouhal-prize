# 798a: is the amplified input channel near-harmonic (irrotational)? compare enstrophy/energy ratio of maximiser vs random
import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
def parts(raw):
  ev=en=0.0
  for part in (0,nm):
    Z=raw[part:part+nm].reshape(NM,nb-1)
    for m in range(NM):
      p=PIV[m]; idx=np.r_[0:p,p+1:nb]; c=np.zeros(nb); c[idx]=Z[m]; c[p]=SV[m][idx]@Z[m]
      Om=-(Bd[2]+ri[:,None]*Bd[1]-(m*m)*(ri**2)[:,None]*Bd[0]); w=(1.0 if m==0 else 2.0)
      ev+=w*np.sum(wq*(Om@c)**2); E=np.array(dm[oE+2*m*nb*nb:oE+2*m*nb*nb+nb*nb]).reshape(nb,nb); en+=w*c@E@c
  return ev,en
mx=np.load('/tmp/atest_raw.npy')
for x in [np.load(f) for f in ('/tmp/bestr_x.npy','/tmp/beste_x.npy','/tmp/besty_x.npy')]:
  u=np.zeros_like(x); u[:2*F.nY]=x[:2*F.nY]; r=Di(u); ev,en=parts(r); print('maximiser: enstrophy/energy = %.3e'%(ev/en))
rng=np.random.default_rng(0)
for _ in range(2):
  u=np.zeros(K_.n); u[:2*F.nY]=rng.standard_normal(2*F.nY); r=Di(u); ev,en=parts(r); print('random   : enstrophy/energy = %.3e'%(ev/en))
# smooth random: low radial modes
