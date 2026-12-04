import numpy as np, sys, time
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412'); sys.argv=['x']; import floqc as F
F.DC.tables(F.NT,F.NT); n=len(F.Emv(np.zeros(337592))) if False else 337592
rng=np.random.default_rng(1); v=rng.standard_normal(n); w=rng.standard_normal(n)
t=time.time(); a=F.Emv(v)@w; print('fwd %.0fs'%(time.time()-t),flush=True)
t=time.time(); b=v@F.EmvT(w); print('adj %.0fs'%(time.time()-t))
print('<Ev,w> %.12e <v,ETw> %.12e rel %.2e'%(a,b,abs(a-b)/abs(a)))
