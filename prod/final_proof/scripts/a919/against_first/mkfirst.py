import sys;sys.path.insert(0,'/tmp/w919');sys.argv=['x','/tmp/w916/S5.npz'];import numpy as np
from first import last
r,n,W=[],[],[]
for i in range(1,5):
    s=np.load('/tmp/w916/S%d.npz'%i);S=s['S']+s['Sl'];N=len(S)-int(s['nB']);r.append(float(s['r']));n.append(int(s['count'])+int(s['neg']));W.append(S[N:N+35,N:N+35])
w,c,k=last('/tmp/w916/S5.npz',((173,1.41e-12),(1.05,4.92e-16)));r.append(np.inf);n.append(c+k);W.append(w)
np.savez_compressed('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a919/run/first.npz',r=r,n=n,W=np.array(W));print(r,n)
