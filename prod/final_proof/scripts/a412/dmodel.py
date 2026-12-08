# 806: model-defect proxy Delta = E_lagged - E_inline on test directions; saves outputs
import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
import nkmf as K
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); H=[]
for i in range(1,7): H.append(np.load('/tmp/v%draw.npy'%i))
for t in (0.792+0.099j,0.584-0.569j,-0.738+0.625j,0.176-0.866j): H.append(np.real(V[:,np.argmin(abs(mu-t))]))
rng=np.random.default_rng(7)
for _ in range(3): H.append(Di(K.Rp(rng.standard_normal(K_.n))))
out=[]
for h in H:
  h=K.Rp(h); h=h/np.linalg.norm(Dm(h)); out.append(F.Emv(h)); print('done',len(out),flush=True)
np.save('/tmp/dm_%s.npy'%os.environ.get('INLINE','0'),np.array([np.array(H),np.array(out)]))
