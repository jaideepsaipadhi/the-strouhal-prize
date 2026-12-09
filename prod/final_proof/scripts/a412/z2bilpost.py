import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
from scipy.optimize import minimize
Z=np.load(('/tmp/z2bil_big.npz' if __import__('os').environ.get('BIG')=='1' else '/tmp/z2bil.npz'),allow_pickle=True); ACC=Z['ACC']; TOT=Z['TOT']; names=list(Z['names']); m=len(names)
sig=np.array([665.8,327.5,282.5,152.0,88.7,38.6]); nY=2*F.nY
DA=np.zeros((m,m,nY))
for a in range(m):
  for b in range(a,m):
    try: pk=F.packY(ACC[a,b])
    except Exception: pk=F.packY(ACC[a,b].T)
    DA[a,b]=DA[b,a]=Dm(np.r_[pk,np.zeros(K_.n-nY)])[:nY]
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); V2=np.load('/tmp/floqd2_vecs.npy'); mu2=np.load('/tmp/floqd2_vals.npy'); Bs=[]
for t in (1.0,0.792+0.099j,0.584-0.569j,0.176-0.866j): Bs.append(np.real(V[:,np.argmin(abs(mu-t))]))
for t in ((0.585,0.571,0.721,0.777,0.773,0.609) if __import__('os').environ.get('BIG')=='1' else (0.585,0.571,0.721)): Bs.append(np.real(V2[:,np.argmin(abs(abs(mu2)-t))]))
for i in ((1,2,3,4,5,6) if __import__('os').environ.get('BIG')=='1' else (1,3)): Bs.append(np.load('/tmp/v%draw.npy'%i))
XD=np.array([Dm(np.r_[(x/np.linalg.norm(x[:nY]))[:nY],np.zeros(K_.n-nY)])[:nY] for x in Bs]); GH=XD@XD.T
def hn2(c): return c@GH@c
def z2(c): return np.linalg.norm(np.einsum('a,b,abk->k',c,c,DA))/hn2(c)
def pj(c): return np.linalg.norm(np.einsum('a,b,abi->i',c,c,TOT)*sig)/hn2(c)
def ratio(c):
  d2=np.einsum('a,b,abk->k',c,c,DA); t=np.einsum('a,b,abi->i',c,c,TOT)*sig
  return np.linalg.norm(t)/np.linalg.norm(d2)
rng=np.random.default_rng(0); bz=bp=0
for k in range(int(os.environ.get('NR','20'))):
  c0=rng.standard_normal(m)
  r1=minimize(lambda c:-z2(c),c0,method='Nelder-Mead',options=dict(maxiter=1500)); bz=max(bz,-r1.fun)
  r2=minimize(lambda c:-pj(c),c0,method='Nelder-Mead',options=dict(maxiter=1500)); bp=max(bp,-r2.fun)
print('subspace sup |D2[h,h]|/|h|^2 = %.3e   sup |sigma-proj|/|h|^2 = %.3e   alpha2 = %.2f'%(bz,bp,bp/bz))
