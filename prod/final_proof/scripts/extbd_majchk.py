# float sanity: Phi0 majorant >= |E|_F on |z|>=1 (random + structured samples). Not part of the proof (the proof is 08 §3 Lemma K0).
import numpy as np, extbd_float as F
rng=np.random.default_rng(1)
r=np.exp(rng.uniform(0,np.log(1e6),2_000_000)); th=np.concatenate([rng.uniform(0,np.pi,1_000_000), rng.exponential(1,1_000_000)*np.sqrt(1/(16.25*r[1_000_000:]))])
th=np.minimum(th,np.pi)
t,m,_,_=F.kern(r*np.cos(th),r*np.sin(th)); q=t/m
print("max true/maj =",q.max(), " at r,th", r[q.argmax()], th[q.argmax()])
