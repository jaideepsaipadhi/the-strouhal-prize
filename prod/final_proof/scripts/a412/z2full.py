# 819b: power iteration for Z2_0 = sup_h |D2[h,h]|_D / |h|_D^2 (unpropagated z2 convention), using the hvp machinery
import os, numpy as np
os.environ['IW']='1'
exec(open('hvp.py').read())
_g={}; os.environ.setdefault('IT','0'); os.environ.setdefault('KK','1'); exec(open('nkwpow.py').read(),_g)
Dm_,Di_,DmT_,DiT_=_g['Dm'],_g['Di'],_g['DmT'],_g['DiT']; nY=2*F.nY; NT_=_g['K_'].n
def accof(x):
  ST=traj(x); acc=np.zeros((nb,NM),complex)
  for n in range(NST): Yt=jnp.asarray(0.5*(ST[n]+ST[n+1])); acc+=H*np.asarray(jbil(Yt,Yt))
  return acc
def Dpack(acc): return Dm_(np.r_[F.packY(acc),np.zeros(NT_-nY)])[:nY]
u=np.load(os.environ.get('U0','/tmp/hstar_v1.npy')) if os.path.exists(os.environ.get('U0','/tmp/hstar_v1.npy')) else np.random.default_rng(0).standard_normal(nY)
u/=np.linalg.norm(u)
for it in range(int(os.environ.get('NI','8'))):
  h=Di_(np.r_[u,np.zeros(NT_-nY)]); acc=accof(h); da=Dpack(acc); val=np.linalg.norm(da)
  c=F.unpackT_Y(DmT_(np.r_[da,np.zeros(NT_-nY)])[:nY]); cd={n:c for n in range(NST)}; LAMS[:]=[cd]
  g=hvp(h,0); G=DiT_(np.r_[g[:nY],np.zeros(NT_-nY)])[:nY]; u=G/np.linalg.norm(G)
  np.save('/tmp/z2full_u.npy',u); print('it %d  |D2[h,h]|_D/|h|^2 = %.4e'%(it,val),flush=True)
