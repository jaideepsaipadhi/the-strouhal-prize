import os,numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('best.py').read().split("ck=os.environ.get('CK','/tmp/best_x.npy')")[0])
G=np.load('/tmp/gkl15.npz'); a=G['al']; b=G['be']; k=len(a); B=np.diag(a)+np.diag(b[:-1],1); U_,s,Wt=np.linalg.svd(B)
R=Wt@G['V'][:k]
def ell(vD):
  v=Di(vD); Y,c=F.unpack(v[:len(F.pack(*F.unpack(np.zeros(len(v)))))] if False else v) if False else (None,None)
  return None
n0=len(F.pack(F.unpackY(np.zeros(2*F.nY)), F.unpack(np.zeros(K_.n))[1])) if False else None
c=[]
for i in range(k):
  v=Di(R[i]); Y,cc=F.unpack(v); l=float(F.GRd_j(Y.real))-float(F.mANN@cc['z0'])+float(F.mOWN@cc['z0']); c.append(l)
c=np.array(c); print('sigma',np.round(s,1)); print('ell(v_i)',np.round(c,3))
# restricted: max ||S a|| over unit a with c.a=0 (Ritz block only)
Pq=np.eye(k)-np.outer(c,c)/(c@c); sv=np.linalg.svd(np.diag(s)@Pq,compute_uv=False); print('restricted top',np.round(sv[:6],1))
# representer norm: ell of D-unit random vectors for scale
rng=np.random.default_rng(0); L=[]
for _ in range(3):
  w=rng.standard_normal(K_.n); w/=np.linalg.norm(w); v=Di(w); Y,cc=F.unpack(v); L.append(float(F.GRd_j(Y.real))-float(F.mANN@cc['z0'])+float(F.mOWN@cc['z0']))
print('ell on random unit',np.round(L,4))
