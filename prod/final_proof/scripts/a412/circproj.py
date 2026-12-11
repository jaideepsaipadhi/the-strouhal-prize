import os,numpy as np, jax, jax.numpy as jnp
exec(open('gkl.py').read().split("ck='/tmp/gkl.npz'")[0])
Yr0=np.zeros((F.nb,F.NM))
Ybar=np.asarray(jax.grad(lambda yr: F.GRd_j(yr))(jnp.asarray(Yr0)))
lraw=np.zeros(K_.n); lraw[:2*F.nY]=F.packT_Y(Ybar.astype(complex)); lraw[2*F.nY:2*F.nY+F.N]=np.asarray(F.mOWN)-np.asarray(F.mANN)
rng=np.random.default_rng(3); v=rng.standard_normal(K_.n); Y,cc=F.unpack(v)
print('check ell: direct %.6e  via grad %.6e'%(float(F.GRd_j(Y.real))-float(F.mANN@cc['z0'])+float(F.mOWN@cc['z0']), lraw@v),flush=True)
g=DiT(lraw); g[_ex]=0; g=g-_Lq@(_Lq.T@g); gn=g/np.linalg.norm(g); np.save('/tmp/circ_g.npy',gn)
Pl=lambda w: w-gn*(gn@w)
G_=np.load('/tmp/gkl15.npz'); a=G_['al']; b=G_['be']; k=len(a); B=np.diag(a)+np.diag(b[:-1],1); U_,s,Wt=np.linalg.svd(B); R=Wt@G_['V'][:k]
for i in range(int(os.environ.get('NV','1'))):
  v=R[i]; pv=Pl(v); print('v%d |g.v| %.3f |Pv| %.3f'%(i+1,abs(gn@v),np.linalg.norm(pv)),flush=True)
  y=Af(pv/np.linalg.norm(pv)); print('v%d sigma %.1f  |A Pv|/|Pv| %.2f  |PAPv| %.2f'%(i+1,s[i],np.linalg.norm(y),np.linalg.norm(Pl(y))),flush=True)
