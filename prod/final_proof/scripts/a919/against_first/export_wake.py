# one-time export of the explicit numbers of the flow of 914 (constants of the potential part of the wake) into a plain table
import sys;sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a908');sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a909')
import numpy as np
from wakeorb import wake
z=dict(np.load('/tmp/w914/ws27.npz'));W=wake(z);H=W.H
print(len(H));rows=[(0 if k=='re' else 1,n,j,c) for k,n,j,c in H]
for r in rows: print(r)
np.savez('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a919/wakepot.npz',kind=np.array([r[0] for r in rows]),n=np.array([r[1] for r in rows]),j=np.array([r[2] for r in rows]),co=np.array([r[3] for r in rows]),rm=np.array([z['rm1'],z['rm']]),be=np.array([z['be1'],z['be']]),nlow=int(z['nlow']))
