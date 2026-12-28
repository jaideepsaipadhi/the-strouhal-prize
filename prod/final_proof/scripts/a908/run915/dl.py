import numpy as np
W='/tmp/w915/';BET=np.load('/tmp/w909/cl_h.npz')['beta'][:35];SB=np.sqrt(BET);w=sum(np.load(W+f+'.npz')['w'][:35] for f in ('xA1','xF1','xD1','xE1'));print('d_i beta_i^(1/2):',np.round(w*SB,3),'norm',np.linalg.norm(w*SB))
q=np.load('/tmp/w915/xA5.npz');print('new d (A only)',np.round(q['w'][:35]*SB,3)[:8])
