R=$1; n=$2; for k in $3; do K1X=1e12:$k bash /tmp/w915/ctk.sh 3 a /tmp/w915/text.py $R $n 2>&1 | tail -3; done; python3 - $3 <<'F'
import numpy as np,sys
q=[np.load('/tmp/w915/text_%d.npy'%(2*int(h)+1)) for h in sys.argv[1:]];w=np.linalg.eigvalsh
for i in range(len(q)-1): x=q[i]-q[i+1];print('K1=%s (+ext) minus K1=%s'%(sys.argv[1+i],sys.argv[2+i]),'max diff',abs(x).max(),'of',abs(q[-1]).max(),'eig diff',w(x)[[0,-1]],'traces',np.trace(q[i]),np.trace(q[i+1]))
F
