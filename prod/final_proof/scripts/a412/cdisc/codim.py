import numpy as np, sys, os
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc'); __file__='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc/mT.py'; sys.argv=['mT.py','0','1']
exec(open(__file__).read().split("cnt=[0]")[0])
rng=np.random.default_rng(2); K=380; Z=np.zeros((K,nb,NM),complex)
for k in range(K):
  Y=Pf(rng.standard_normal(2*nr)); D.begin(Y); D.set(Y); D.step(5); Z[k]=D.get()
np.save('/tmp/codimZ.npy',Z)
for m in (0,1,2,5,20,60):
  s=np.linalg.svd(Z[:,:,m].T,compute_uv=False); print('m',m,'sv tail',np.array2string(s[-6:]/s[0],precision=2), ' count<1e-10:',(s/s[0]<1e-10).sum())
