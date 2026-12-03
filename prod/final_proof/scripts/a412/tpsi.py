import numpy as np, sys; sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
mode=sys.argv[1]; import cpladj as A
rng=np.random.default_rng(9)
if mode=='f': Y=A.fill_m(np.load('/tmp/tv.npy')); np.save('/tmp/psiF2.npy',A.psi_fwd_aa(Y,NP=30,tol=1e-11))
else: yb=np.load('/tmp/psiyb.npy'); np.save('/tmp/psiA2.npy',A.psi_adj_aa(yb,NP=30,tol=1e-11))
