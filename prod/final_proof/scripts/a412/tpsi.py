import numpy as np, sys; sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
mode=sys.argv[1]; import cpladj as A
rng=np.random.default_rng(9)
if mode=='f': Y=A.fill_m(np.load('/tmp/tv.npy')); np.save('/tmp/psiF.npy',A.psi_fwd(Y,NP=16,tol=1e-10))
else: yb=rng.standard_normal((A.nb,A.NM))+1j*rng.standard_normal((A.nb,A.NM)); np.save('/tmp/psiA.npy',A.psi_adj(yb,NP=16,tol=1e-10)); np.save('/tmp/psiyb.npy',yb)
