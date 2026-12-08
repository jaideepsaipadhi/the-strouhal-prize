# 807: compare Schur maps Psi' (records slaved) for lagged vs inline closures on Y-only inputs
import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
import nkmf as K
nY=2*F.nY; V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); H=[]
for i in [int(s) for s in os.environ.get('VSET','1,2,3,4,5,6').split(',')]: H.append(np.load('/tmp/v%draw.npy'%i))
if os.environ.get('VSET') is None:
  for t in (0.792+0.099j,-0.738+0.625j): H.append(np.real(V[:,np.argmin(abs(mu-t))]))
out=[]
for h in H:
  h=K.Rp(h); h[nY:]=0; h/=np.linalg.norm(Dm(h)[:nY]); c=np.zeros(K_.n-nY)
  for it in range(25):
    y=F.Emv(np.r_[h[:nY],c]); cn=y[nY:]; dc=np.linalg.norm(cn-c)/(np.linalg.norm(cn)+1e-30); c=cn
    if dc<1e-4: break
  out.append(y[:nY]); print('done',len(out),'its',it,'dc %.1e'%dc,flush=True)
np.save('/tmp/psi_%s%s.npy'%(os.environ.get('INLINE','0'),os.environ.get('TAG','')),np.array(out))
